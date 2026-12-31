package main

// The simulation engine: the grid, the animals and the main loop.

import (
	"math"
	"math/rand/v2"
)

type Animal struct {
	Virions           uint64
	timeStepsInfected int
	// immune is immunity, from 0, fully susceptible, to 1, immune, whether it
	// comes from recovering or from a vaccine. Clearing an infection sets it to
	// 1, EventImmunityWanes lowers it over time, and EventVaccinateAnimals
	// raises it as a vaccine takes effect.
	immune float64
	// vaccinated counts the time steps since the animal was vaccinated, while
	// its immunity is still building up. EventVaccinateAnimals sets it back to
	// 0 once the vaccine has taken full effect, so 0 means that nothing is
	// building up, not that the animal has never been vaccinated.
	vaccinated int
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
	// Vaccinating latches on when EventVaccinateAnimals first finds its
	// conditions met, so that a campaign does not stop if prevalence falls.
	Vaccinating bool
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
	s.populate()
	return s
}

func (s *Simulation) Index(row int, col int) int {
	return row*s.Parameters.Sim.Cols + col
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
