package main

// The simulation engine: the grid, the animals, initialization, the main loop
// and reporting.

import (
	"fmt"

	// "golang.org/x/text/language"
	// "golang.org/x/text/message"
	"math"
	"math/rand/v2"

	"strconv"
	"strings"
)

type InitialCell struct {
	Row             int
	Col             int
	NumAnimals      int
	NumInfected     int
	MedianViralLoad float64
	SigmaViralLoad  float64
}

// UnmarshalText parses a string in the format "Row,Col,NumAnimals,NumInfected,MedianViralLoad,Sigma"
func (c *InitialCell) UnmarshalText(text []byte) error {
	parts := strings.Split(string(text), ",")
	if len(parts) != 6 {
		return fmt.Errorf("invalid InitialCell format; expected 6 comma-separated values")
	}
	for i, n := range []*int{&c.Row, &c.Col, &c.NumAnimals, &c.NumInfected} {
		v, err := strconv.Atoi(parts[i])
		if err != nil || v < 0 {
			return fmt.Errorf("%q is not a whole number that is zero or more", parts[i])
		}
		*n = v
	}
	var err error
	if c.MedianViralLoad, err = parseNumber(parts[4]); err != nil {
		return err
	}
	if c.SigmaViralLoad, err = parseNumber(parts[5]); err != nil {
		return err
	}
	return nil
}

// String formats the cell as a line of the configuration file.
func (c InitialCell) String() string {
	return fmt.Sprintf("init.cell %d,%d,%d,%d,%s,%s", c.Row, c.Col, c.NumAnimals, c.NumInfected,
		formatNumber(c.MedianViralLoad), formatNumber(c.SigmaViralLoad))
}

// SimParams are the overall simulation settings.
type SimParams struct {
	Title       string `cfg:"name" default:"fmd" help:"name of the simulation"`
	Description string `cfg:"description" default:"" help:"description of the simulation"`
	Samples     int    `cfg:"samples" default:"1" help:"number of times to draw the variables that have a distribution"`
	Runs        int    `cfg:"runs" default:"1" help:"number of times to run each sample"`
	Rows        int    `cfg:"rows" default:"10" help:"number of grid rows"`
	Cols        int    `cfg:"cols" default:"10" help:"number of grid columns"`
	Iterations  int    `cfg:"iterations" default:"365" help:"number of simulation iterations"`

	// Names of events, separated by spaces, in the order they run.
	BeforeEvents string `cfg:"before_events" default:"EventReport" help:"events to run once before the first iteration"`
	DuringEvents string `cfg:"during_events" default:"EventLeakVirionsFromAnimals EventVirionsIntoAnimals EventReport" help:"events to run in every iteration"`
	AfterEvents  string `cfg:"after_events" default:"" help:"events to run once after the last iteration"`
}

func (p *SimParams) Name() string { return "sim" }
func (p *SimParams) Params() any  { return p }

// RandomPopulation initializes a population of animals and infections. It is
// used if the configuration file sets any init.random variable, and then all
// of them must be set.
type RandomPopulation struct {
	PropCellsWithAnimals float64 `cfg:"prop_cells" help:"proportion of cells with animals"`
	MeanAnimals          float64 `cfg:"mean_animals" help:"mean animals in a cell with animals"`
	SdAnimals            float64 `cfg:"sd_animals" help:"sd of animals in a cell with animals"`
	RiskCellInfected     float64 `cfg:"risk_cell_infected" help:"risk that a cell with animals has infections"`
	RiskAnimalInfected   float64 `cfg:"risk_animal_infected" help:"risk that an animal in such a cell is infected"`
	MeanVirions          float64 `cfg:"mean_virions" help:"mean virions in an infected animal"`
	SdVirions            float64 `cfg:"sd_virions" help:"sd of virions in an infected animal"`
}

func (r *RandomPopulation) Name() string { return "init.random" }
func (r *RandomPopulation) Params() any  { return r }

// Parameters holds everything the configuration file sets.
type Parameters struct {
	Sim SimParams

	// Initialization: either InitialCells or Random.
	InitialCells []InitialCell
	Random       RandomPopulation
	UseRandom    bool

	Leak   LeakParams
	Infect InfectParams
	Die    DieParams

	// The events named in Sim.
	Before, During, After []Event
}

// Groups lists everything that owns configuration variables.
func (p *Parameters) Groups() []ParamGroup {
	return []ParamGroup{&p.Sim, &p.Random, &p.Leak, &p.Infect, &p.Die}
}

// Load sets the parameters from a configuration file, drawing the variables
// that have a distribution.
func (p *Parameters) Load(c *Config) error {
	if err := c.Apply(p.Groups()); err != nil {
		return err
	}
	if p.Sim.Samples < 1 || p.Sim.Runs < 1 {
		return fmt.Errorf("%s: sim.samples and sim.runs must be at least 1", c.Path)
	}
	p.InitialCells = c.InitialCells
	p.UseRandom = c.GroupUsed(&p.Random)
	if p.UseRandom {
		if missing := c.Missing(&p.Random); len(missing) > 0 {
			return fmt.Errorf("%s: init.random is used but these are not set: %s",
				c.Path, strings.Join(missing, ", "))
		}
	}
	var err error
	if p.Before, err = c.events("sim.before_events", p.Sim.BeforeEvents); err != nil {
		return err
	}
	if p.During, err = c.events("sim.during_events", p.Sim.DuringEvents); err != nil {
		return err
	}
	p.After, err = c.events("sim.after_events", p.Sim.AfterEvents)
	return err
}

type LogNormal struct {
	mu    float64
	sigma float64
}

func NewLogNormal(mean, sd float64) LogNormal {
	cv := sd / mean
	s2 := math.Log1p(cv * cv)
	return LogNormal{mu: math.Log(mean) - s2/2, sigma: math.Sqrt(s2)}
}

func (l LogNormal) Rand() float64 {
	return math.Exp(l.mu + l.sigma*rand.NormFloat64())
}

type Animal struct {
	Virions           uint32
	timeStepsInfected int
	recovering        bool
}

type Cell struct {
	Animals     []Animal
	FreeVirions uint32
}

type Simulation struct {
	Cells      []Cell
	Dead       []Animal
	Parameters Parameters
	Iteration  int
	Output     *Output // where EventReport writes
}

func NewSimulation(parameters Parameters) (*Simulation, error) {
	s := &Simulation{}
	s.Parameters = parameters
	s.Cells = make([]Cell, parameters.Sim.Rows*parameters.Sim.Cols)
	if len(parameters.InitialCells) == 0 && !parameters.UseRandom {
		return s, fmt.Errorf("either set init.cell or init.random: both unset")
	}
	if len(parameters.InitialCells) > 0 && parameters.UseRandom {
		return s, fmt.Errorf("either set init.cell or init.random, not both")
	}
	for _, i := range parameters.InitialCells {
		if err := s.SetInfectedAnimals(i); err != nil {
			return s, err
		}
	}
	if parameters.UseRandom {
		s.RandomlyPopulate(parameters.Random)
	}
	return s, nil
}

func (s *Simulation) Index(row int, col int) int {
	return row*s.Parameters.Sim.Cols + col
}

func (s *Simulation) SetInfectedAnimals(initial InitialCell) error {
	if initial.NumInfected > initial.NumAnimals {
		return fmt.Errorf("infected (%d) cannot be larger than count (%d)",
			initial.NumInfected, initial.NumAnimals)
	}
	if initial.Row < 0 || initial.Row >= s.Parameters.Sim.Rows ||
		initial.Col < 0 || initial.Col >= s.Parameters.Sim.Cols {
		return fmt.Errorf("cell (%d,%d) is outside the %dx%d grid",
			initial.Row, initial.Col, s.Parameters.Sim.Rows, s.Parameters.Sim.Cols)
	}
	animals := make([]Animal, initial.NumAnimals)
	mu := math.Log(initial.MedianViralLoad)
	for i := range initial.NumInfected {
		normalSample := (rand.NormFloat64() * initial.SigmaViralLoad) + mu
		animals[i].Virions = uint32(math.Exp(normalSample))
	}
	rand.Shuffle(len(animals), func(i, j int) {
		animals[i], animals[j] = animals[j], animals[i]
	})
	s.Cells[s.Index(initial.Row, initial.Col)].Animals = animals
	return nil
}

func (s *Simulation) RandomlyPopulate(r RandomPopulation) {
	lnAnimals := NewLogNormal(r.MeanAnimals, r.SdAnimals)
	lnVirions := NewLogNormal(r.MeanVirions, r.SdVirions)
	for i := range s.Cells {
		// Possibly put animals in a cell
		if rand.Float64() >= r.PropCellsWithAnimals {
			continue
		}
		// Populate animals
		numAnimals := uint32(lnAnimals.Rand())
		s.Cells[i].Animals = make([]Animal, numAnimals)
		// Possibly infect a cell
		if rand.Float64() >= r.RiskCellInfected {
			continue
		}
		for j := range s.Cells[i].Animals {
			// Possibly infect an animal
			if rand.Float64() >= r.RiskAnimalInfected {
				continue
			}
			numVirions := uint32(lnVirions.Rand())
			s.Cells[i].Animals[j].Virions = numVirions
		}
	}
}

func (s *Simulation) runEvents(events []Event) {
	for _, event := range events {
		event(s)
	}
}

// Run runs the before events once, the during events in every iteration, and
// then the after events once.
func (s *Simulation) Run() {
	s.runEvents(s.Parameters.Before)
	for range s.Parameters.Sim.Iterations {
		s.Iteration++
		s.runEvents(s.Parameters.During)
	}
	s.runEvents(s.Parameters.After)
}
