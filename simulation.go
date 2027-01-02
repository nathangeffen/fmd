package main

// The simulation engine: the grid, the animals and the main loop.

import (
	"math"
	"math/rand/v2"
)

// Animal is one head of cattle. A national herd is tens of millions of them,
// so every field is as small as it can be: the struct is 12 bytes rather than
// the 32 the obvious types would take, which is both memory and cache misses
// saved on the hot loops.
type Animal struct {
	// Virions is the animal's viral load, which grow.max_virions caps well
	// below what a uint32 holds. A cell's free virions are the loads of many
	// animals added up, so those stay a uint64.
	Virions uint32
	// immune is immunity, from 0, fully susceptible, to 1, immune, whether it
	// comes from recovering or from a vaccine. Clearing an infection sets it to
	// 1, EventImmunityWanes lowers it over time, and EventVaccinateAnimals
	// raises it as a vaccine takes effect. A float32 holds about seven digits,
	// far more than the precision of anything that sets it.
	immune float32
	// timeStepsInfected counts the time steps since the animal was infected,
	// up to grow.steps_to_stop. EventAnimalVirionsGrow advances it and tapers
	// its growth by it, and Animal.cleared puts it back to 0.
	timeStepsInfected uint16
	// vaccinated counts the time steps since the animal was vaccinated, while
	// its immunity is still building up. EventVaccinateAnimals sets it back to
	// 0 once the vaccine has taken full effect, so 0 means that nothing is
	// building up, not that the animal has never been vaccinated.
	vaccinated uint16
	// born is the iteration the animal was born on, plus one, so that the
	// zero value is an animal the simulation started with rather than one
	// born on iteration 0. Only EventAnimalsBirth sets it, and only
	// vaccinate.calf_steps reads it, through Animal.isCalf.
	//
	// It holds the iteration rather than an age so that nothing has to walk
	// the herd every step to add a day to each animal: on a national herd
	// that walk would cost as much as the waning event, and for a field only
	// one parameter looks at.
	born int32
}

// age is how many time steps old the animal is, or -1 for one the simulation
// started with, whose age the model is never told. Only vaccinate.calf_steps
// asks.
func (a *Animal) age(iteration int) int {
	if a.born <= 0 {
		return -1
	}
	return iteration - int(a.born-1)
}

type Cell struct {
	Animals     []Animal
	FreeVirions uint64
}

type Simulation struct {
	Cells      []Cell
	Parameters Parameters
	Iteration  int
	Output     *Output // where EventReport writes
	// iterating is true only while Run is inside the iteration loop, so that
	// EventReport can tell a report that sim.report_every may skip from one
	// run as a before or after event, which is always written.
	iterating bool
	// reported is the iteration of the last row EventReport wrote, plus one,
	// so that a simulation that has written nothing holds 0 here whatever its
	// iteration. It stops the same iteration being written twice.
	reported int
	// Vaccinating latches on when EventVaccinateAnimals first finds its
	// conditions met, so that a campaign does not stop if prevalence falls.
	Vaccinating bool
	// DeathsInfected and DeathsOther count the animals that have died since
	// the simulation began, split by whether the animal was infected at the
	// time. They are totals, not the deaths of one iteration: EventReport
	// writes them as they stand, so the deaths of an iteration are the
	// difference between two of its rows. EventAnimalsDie is the only thing
	// that raises them.
	//
	// The split is by the animal's state, not by what killed it: an infected
	// animal that would have died anyway still counts as a death of an
	// infected animal. Animals removed from the herd by slaughter are not
	// modelled at all, so they are in neither count.
	DeathsInfected uint64
	DeathsOther    uint64
	// Infections counts the animals infected since the simulation began, a
	// running total like the deaths, so an iteration's infections are the
	// difference between two rows. EventVirionsIntoAnimals is the only thing
	// that raises it, so it counts infections the model passed on and not the
	// ones the initial population was seeded with, and an animal infected,
	// recovered and infected again counts twice.
	Infections uint64
	// populated holds the cells with animals and infectious those with free
	// virions, so that an event visits only the cells that can be affected.
	// Most of a grid the size of a country holds nothing at all. Reach them
	// through populatedCells and infectiousCells, which build them if they
	// have not been built yet.
	populated  cellSet
	infectious cellSet
	indexed    bool
	// arrived and touched are EventVirionsToNeighbouringCells' workspace, kept
	// here so that it is allocated once for the simulation rather than in
	// every iteration. arrived has an entry per cell and is all zeroes between
	// events; touched lists the entries that are not, so that applying them
	// costs no more than the virions moved.
	arrived []uint64
	touched []int32
	// vaccineEligible holds, for each herd a campaign has reached, the
	// iteration it may be vaccinated again, which vaccinate.interval_steps
	// sets. Only a herd that has been vaccinated is in it, so it is as large
	// as the occupied cells rather than the grid: on a country-sized grid
	// that is a few tens of megabytes where an entry per cell would be
	// hundreds. A herd that is not in it has never been vaccinated.
	vaccineEligible map[int32]int
	// vaccineSalt picks which herds vaccinate.coverage leaves out, through
	// chosen, so that the same herds are left out all run and a different
	// set is left out in the next one. A programme misses a herd because it
	// is remote or has no dip tank, and those reasons do not resample.
	vaccineSalt uint64
}

// cellSet is a set of cells, which an event walks instead of the whole grid.
// It may hold a cell that has since gone quiet, and compact drops those; the
// bitset is what keeps a cell from being held twice, which would otherwise let
// an event act on the same animals twice. A bit per cell costs an eighth of
// what a bool per cell would, and does not pad Cell.
type cellSet struct {
	cells []int32  // the members, in no particular order
	in    []uint64 // one bit per cell: whether it is in cells
}

func newCellSet(cells int) cellSet {
	return cellSet{in: make([]uint64, (cells+63)/64)}
}

// add puts cell c in the set, unless it is already there.
func (set *cellSet) add(c int32) {
	word, bit := c/64, uint64(1)<<(c%64)
	if set.in[word]&bit != 0 {
		return
	}
	set.in[word] |= bit
	set.cells = append(set.cells, c)
}

// compact drops the cells that are no longer active. It is what keeps the set
// from growing towards the size of the grid as activity moves about.
func (set *cellSet) compact(active func(int32) bool) {
	kept := set.cells[:0]
	for _, c := range set.cells {
		if active(c) {
			kept = append(kept, c)
			continue
		}
		set.in[c/64] &^= uint64(1) << (c % 64)
	}
	set.cells = kept
}

// index builds both sets from the grid. NewSimulation does this, and so does
// the first use of either set in a simulation that was made some other way.
func (s *Simulation) index() {
	s.populated, s.infectious = newCellSet(len(s.Cells)), newCellSet(len(s.Cells))
	for c := range s.Cells {
		if len(s.Cells[c].Animals) > 0 {
			s.populated.add(int32(c))
		}
		if s.Cells[c].FreeVirions > 0 {
			s.infectious.add(int32(c))
		}
	}
	s.indexed = true
}

// populatedCells returns the cells that may hold animals, and infectiousCells
// those that may hold free virions. Either may name a cell that no longer
// does, so an event must still check what it finds. An event may add cells
// while it walks the slice returned: those are left to the next event, which
// is what keeps anything from being moved twice.
func (s *Simulation) populatedCells() []int32 {
	if !s.indexed {
		s.index()
	}
	return s.populated.cells
}

func (s *Simulation) infectiousCells() []int32 {
	if !s.indexed {
		s.index()
	}
	return s.infectious.cells
}

// compact drops the cells that have gone quiet from both sets. Run does this
// once an iteration: doing it as activity ends would mean every event knowing
// about the sets, and a stale cell costs only the check the event makes anyway.
func (s *Simulation) compact() {
	if !s.indexed {
		return
	}
	s.populated.compact(func(c int32) bool { return len(s.Cells[c].Animals) > 0 })
	s.infectious.compact(func(c int32) bool { return s.Cells[c].FreeVirions > 0 })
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

// cleared marks an animal that has no virions left. Whichever event took the
// last of them, the animal is no longer infected, and having been through the
// infection it is immune until EventImmunityWanes lowers that again.
func (animal *Animal) cleared() {
	animal.immune = 1
	animal.timeStepsInfected = 0
}

// toAnimalVirions is toVirions for the smaller count an animal carries.
func toAnimalVirions(v float64) uint32 {
	return uint32(min(toVirions(v), math.MaxUint32))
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
		Parameters:      parameters,
		Cells:           make([]Cell, parameters.Sim.Rows*parameters.Sim.Cols),
		vaccineEligible: map[int32]int{},
		vaccineSalt:     rand.Uint64(),
	}
	s.populate()
	s.index()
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
	s.iterating = true
	for range s.Parameters.Sim.Iterations {
		s.Iteration++
		s.compact()
		s.runEvents(s.Parameters.During)
	}
	s.iterating = false
	s.runEvents(s.Parameters.After)
}
