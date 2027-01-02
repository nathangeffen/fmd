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
	HerdsPerCluster      float64 `cfg:"herds_per_cluster" default:"0" help:"mean herds in a cluster; 0 scatters them over the whole grid"`
	ClusterDensity       float64 `cfg:"cluster_density" default:"0.25" help:"proportion of the cells inside a cluster that hold a herd"`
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

// clusterCells returns the cells that hold a herd when init.random.
// herds_per_cluster asks for clustered placement, in no particular order.
//
// Cattle are not scattered evenly over a country; they sit in farming
// districts with empty ground between. On a coarse grid that hardly matters,
// since a quarter of the cells hold animals and a herd's neighbours are herds
// whatever the arrangement. On a fine grid it decides everything: spread to
// the eight neighbours has nowhere to go if the nearest other herd is
// fourteen cells away, and an outbreak dies in the herd it started in.
//
// A cluster is a disc holding herds_per_cluster herds at cluster_density, so
// its radius follows from the two and no distance is named anywhere. That is
// what carries a configuration between resolutions: a cluster is so many
// herds however large a cell is, where a cluster of so many kilometres would
// be a different shape on every grid.
func clusterCells(s *Simulation, r RandomPopulation) []int {
	want := int(float64(len(s.Cells)) * r.PropCellsWithAnimals)
	if want == 0 {
		return nil
	}
	density := min(max(r.ClusterDensity, r.PropCellsWithAnimals), 1)
	radius := math.Sqrt(r.HerdsPerCluster / (density * math.Pi))
	span := int(radius) + 1
	rows, cols := s.Parameters.Sim.Rows, s.Parameters.Sim.Cols

	taken := make(map[int]bool, want)
	cells := make([]int, 0, want)
	// Clusters are dropped one at a time until the grid holds the herds the
	// configuration asked for, so prop_cells still means what it always did.
	// Where two overlap, or one runs off the edge into the sea, it simply
	// holds fewer herds than its share.
	for len(cells) < want {
		cr, cc := rand.IntN(rows), rand.IntN(cols)
		for dr := -span; dr <= span; dr++ {
			for dc := -span; dc <= span; dc++ {
				row, col := cr+dr, cc+dc
				if row < 0 || row >= rows || col < 0 || col >= cols {
					continue // the grid does not wrap: beyond it is not farmland
				}
				if float64(dr*dr+dc*dc) > radius*radius || rand.Float64() >= density {
					continue
				}
				if i := s.Index(row, col); !taken[i] {
					taken[i] = true
					cells = append(cells, i)
					if len(cells) == want {
						return cells
					}
				}
			}
		}
	}
	return cells
}

// RandomlyPopulate puts animals, some of them infected, in randomly chosen
// cells: every cell on its own with init.random.prop_cells, or in clusters
// if init.random.herds_per_cluster asks for them.
func (s *Simulation) RandomlyPopulate(r RandomPopulation) {
	lnAnimals := NewLogNormal(r.MeanAnimals, r.SdAnimals)
	lnVirions := NewLogNormal(r.MeanVirions, r.SdVirions)
	cells := func(yield func(int) bool) {
		if r.HerdsPerCluster > 0 {
			for _, i := range clusterCells(s, r) {
				if !yield(i) {
					return
				}
			}
			return
		}
		for i := range s.Cells {
			// Possibly put animals in a cell
			if rand.Float64() < r.PropCellsWithAnimals && !yield(i) {
				return
			}
		}
	}
	for i := range cells {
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
