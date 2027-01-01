package main

// The initial population: its configuration variables, checking them, and
// creating the animals. It is set either by init.cell lines or by the
// init.random variables.

import (
	"fmt"
	"math"
	"math/rand/v2"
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

// populate creates the initial population. Load has checked that the
// configuration sets either init.cell or init.random, not both.
func (s *Simulation) populate() {
	if s.Parameters.UseRandom {
		s.RandomlyPopulate(s.Parameters.Random)
		return
	}
	for _, ic := range s.Parameters.InitialCells {
		s.SetInfectedAnimals(ic)
	}
}

// SetInfectedAnimals puts animals, some of them infected, in one cell.
func (s *Simulation) SetInfectedAnimals(initial InitialCell) {
	animals := make([]Animal, initial.NumAnimals)
	lnVirions := LogNormal{mu: math.Log(initial.MedianViralLoad), sigma: initial.SigmaViralLoad}
	for i := range initial.NumInfected {
		animals[i].Virions = toAnimalVirions(lnVirions.Rand())
	}
	rand.Shuffle(len(animals), func(i, j int) {
		animals[i], animals[j] = animals[j], animals[i]
	})
	s.Cells[s.Index(initial.Row, initial.Col)].Animals = animals
}

// RandomlyPopulate puts animals, some of them infected, in randomly chosen
// cells.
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
			s.Cells[i].Animals[j].Virions = toAnimalVirions(lnVirions.Rand())
		}
	}
}
