package main

// The simulation engine: the grid, the animals, the initial population and the
// main loop.

import (
	"math"
	"math/rand/v2"
)

type Animal struct {
	Virions           uint64
	timeStepsInfected int
	recovering        bool
}

type Cell struct {
	Animals     []Animal
	FreeVirions uint64
}

type Simulation struct {
	Cells      []Cell
	Dead       []Animal
	Parameters Parameters
	Iteration  int
	Output     *Output // where EventReport writes
}

// toVirions converts a number of virions to an integer, limiting it to the
// largest that fits.
func toVirions(v float64) uint64 {
	switch {
	case v >= math.MaxUint64:
		return math.MaxUint64
	case v > 0:
		return uint64(v)
	}
	return 0 // also for NaN
}

// roundRandomly rounds v up or down to a whole number of virions, so that the
// average is v: 0.7 becomes 1 in 70% of cases, otherwise 0.
func roundRandomly(v float64) uint64 {
	return toVirions(v + rand.Float64())
}

// NewSimulation returns a simulation with its initial population. The
// parameters must come from Load, which checks them.
func NewSimulation(parameters Parameters) *Simulation {
	s := &Simulation{
		Parameters: parameters,
		Cells:      make([]Cell, parameters.Sim.Rows*parameters.Sim.Cols),
	}
	for _, ic := range parameters.InitialCells {
		s.SetInfectedAnimals(ic)
	}
	if parameters.UseRandom {
		s.RandomlyPopulate(parameters.Random)
	}
	return s
}

func (s *Simulation) Index(row int, col int) int {
	return row*s.Parameters.Sim.Cols + col
}

// SetInfectedAnimals puts animals, some of them infected, in one cell.
func (s *Simulation) SetInfectedAnimals(initial InitialCell) {
	animals := make([]Animal, initial.NumAnimals)
	lnVirions := LogNormal{mu: math.Log(initial.MedianViralLoad), sigma: initial.SigmaViralLoad}
	for i := range initial.NumInfected {
		animals[i].Virions = toVirions(lnVirions.Rand())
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
			s.Cells[i].Animals[j].Virions = toVirions(lnVirions.Rand())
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
