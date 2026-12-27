package main

// The simulation settings and the initial population, and loading them from the
// configuration file. Each event's variables are in events.go.

import (
	"fmt"
	"strconv"
	"strings"
)

// InitialCell is one init.cell line of the configuration file: the animals in
// a cell at the start. The virions of the infected ones are lognormal.
type InitialCell struct {
	Row             int
	Col             int
	NumAnimals      int
	NumInfected     int
	MedianViralLoad float64
	SigmaViralLoad  float64
	Line            int // in the configuration file
}

// parseInitialCell parses
// row,col,num_animals,num_infected,median_viral_load,sigma_viral_load.
func parseInitialCell(text string) (c InitialCell, err error) {
	parts := strings.Split(text, ",")
	if len(parts) != 6 {
		return c, fmt.Errorf("expected 6 comma-separated values, got %d", len(parts))
	}
	for i, n := range []*int{&c.Row, &c.Col, &c.NumAnimals, &c.NumInfected} {
		if *n, err = strconv.Atoi(parts[i]); err != nil || *n < 0 {
			return c, fmt.Errorf("%q is not a whole number that is zero or more", parts[i])
		}
	}
	if c.NumInfected > c.NumAnimals {
		return c, fmt.Errorf("infected (%d) cannot be larger than count (%d)", c.NumInfected, c.NumAnimals)
	}
	if c.MedianViralLoad, err = parseNumber(parts[4]); err != nil {
		return c, err
	}
	c.SigmaViralLoad, err = parseNumber(parts[5])
	return c, err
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
// that have a distribution, and checks them.
func (p *Parameters) Load(c *Config) error {
	if err := c.Apply(p.Groups()); err != nil {
		return err
	}
	if p.Sim.Samples < 1 || p.Sim.Runs < 1 || p.Sim.Rows < 1 || p.Sim.Cols < 1 {
		return fmt.Errorf("%s: sim.samples, sim.runs, sim.rows and sim.cols must be at least 1", c.Path)
	}
	if err := p.loadPopulation(c); err != nil {
		return err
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

// loadPopulation sets and checks how the population is initialized.
func (p *Parameters) loadPopulation(c *Config) error {
	p.InitialCells = c.InitialCells
	p.UseRandom = c.GroupUsed(&p.Random)
	if len(p.InitialCells) == 0 && !p.UseRandom {
		return fmt.Errorf("%s: either set init.cell or init.random: both unset", c.Path)
	}
	if len(p.InitialCells) > 0 && p.UseRandom {
		return fmt.Errorf("%s: either set init.cell or init.random, not both", c.Path)
	}
	if missing := c.Missing(&p.Random); p.UseRandom && len(missing) > 0 {
		return fmt.Errorf("%s: init.random is used but these are not set: %s",
			c.Path, strings.Join(missing, ", "))
	}
	lines := map[[2]int]int{} // the line that sets each cell
	for _, ic := range p.InitialCells {
		if ic.Row >= p.Sim.Rows || ic.Col >= p.Sim.Cols {
			return fmt.Errorf("%s:%d: cell (%d,%d) is outside the %dx%d grid",
				c.Path, ic.Line, ic.Row, ic.Col, p.Sim.Rows, p.Sim.Cols)
		}
		cell := [2]int{ic.Row, ic.Col}
		if line, dup := lines[cell]; dup {
			return fmt.Errorf("%s:%d: cell (%d,%d) is already set on line %d",
				c.Path, ic.Line, ic.Row, ic.Col, line)
		}
		lines[cell] = ic.Line
	}
	return nil
}
