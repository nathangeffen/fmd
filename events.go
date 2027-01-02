package main

// The events, and what they need: their configuration variables (see ParamGroup
// in config.go) and the CSV output.

import (
	"encoding/csv"
	"fmt"
	"maps"
	"math"
	"math/rand/v2"
	"slices"
	"strconv"
	"strings"
)

// Event is one step of the simulation. The configuration variables
// sim.before_events, sim.during_events and sim.after_events say which events
// run, and when.
type Event func(s *Simulation)

// eventsByName holds every event that a configuration file can use. An event
// that is written but not in this map cannot be named in a configuration file.
var eventsByName = map[string]Event{
	"EventLeakVirionsFromAnimals":     EventLeakVirionsFromAnimals,
	"EventVirionsIntoAnimals":         EventVirionsIntoAnimals,
	"EventFreeVirionsDie":             EventFreeVirionsDie,
	"EventAnimalVirionsGrow":          EventAnimalVirionsGrow,
	"EventAnimalVirionsDie":           EventAnimalVirionsDie,
	"EventVirionsToNeighbouringCells": EventVirionsToNeighbouringCells,
	"EventAnimalsLongDistance":        EventAnimalsLongDistance,
	"EventAnimalsDie":                 EventAnimalsDie,
	"EventAnimalsBirth":               EventAnimalsBirth,
	"EventImmunityWanes":              EventImmunityWanes,
	"EventVaccinateAnimals":           EventVaccinateAnimals,
	"EventReport":                     EventReport,
}

// events returns the events in list, the value of the variable called name.
func (c *Config) events(name, list string) ([]Event, error) {
	var events []Event
	for _, e := range strings.Fields(list) {
		event, ok := eventsByName[e]
		if !ok {
			return nil, fmt.Errorf("%s:%d: %s: unknown event %s (use %s)", c.Path, c.Specs[name].Line,
				name, e, strings.Join(slices.Sorted(maps.Keys(eventsByName)), ", "))
		}
		events = append(events, event)
	}
	return events, nil
}

// proportionOf draws a proportion from ln and returns that many of n, rounded
// to a whole number of virions. The draw is clamped to 1, since a lognormal
// draw can exceed it, and the result to n, since the rounding can go up.
// Rounding randomly rather than down keeps the mean right and stops the last
// few virions of a dwindling population from surviving for ever.
func proportionOf[T ~uint32 | ~uint64](ln LogNormal, n T) T {
	return T(min(roundRandomly(min(ln.Rand(), 1)*float64(n)), uint64(n)))
}

// LeakParams are the variables of EventLeakVirionsFromAnimals.
type LeakParams struct {
	MeanProp    float64 `cfg:"mean_prop" default:"0.1" help:"mean proportion of virions shed from animal per time step"`
	SdProp      float64 `cfg:"sd_prop" default:"0.01" help:"sd of proportion of virions shed from animal per time step"`
	LatentSteps int     `cfg:"latent_steps" default:"0" help:"time steps after infection before an animal starts shedding; 0 for none"`
}

func (p *LeakParams) Name() string { return "leak" }
func (p *LeakParams) Params() any  { return p }

// EventLeakVirionsFromAnimals: an infected animal sheds virions into the free
// virions of the cell it is in, where EventVirionsIntoAnimals can infect the
// other animals there with them. The proportion shed is drawn for each animal
// from the lognormal with leak.mean_prop and leak.sd_prop. An animal with no
// virions is not infected and sheds nothing, and an animal that sheds the last
// of its own has cleared the infection: see Animal.cleared.
// leak.latent_steps holds an animal back from shedding for its first steps,
// while the virus multiplies inside it and nothing leaves. The load still
// grows, so the animal is more infectious when it does start. It counts as
// infected throughout, in the CSV as everywhere else: it is infected, just
// not yet infectious.
func EventLeakVirionsFromAnimals(s *Simulation) {
	p := &s.Parameters.Leak
	lnLeak := NewLogNormal(p.MeanProp, p.SdProp)
	latent := uint16(min(max(p.LatentSteps, 0), math.MaxUint16))
	for _, c := range s.populatedCells() {
		cell := &s.Cells[c]
		for i := range cell.Animals {
			animal := &cell.Animals[i]
			if animal.Virions == 0 || animal.timeStepsInfected < latent {
				continue
			}
			virions := proportionOf(lnLeak, animal.Virions)
			animal.Virions -= virions
			cell.FreeVirions += uint64(virions)
			if animal.Virions == 0 {
				animal.cleared() // it has shed the last of them
			}
		}
		if cell.FreeVirions > 0 {
			s.infectious.add(c)
		}
	}
}

// InfectParams are the variables of EventVirionsIntoAnimals.
type InfectParams struct {
	K               int     `cfg:"k" default:"100_000" help:"K for rational function implementation of virion infectiousness"`
	ImmuneThreshold float64 `cfg:"immune_threshold" default:"0" help:"immunity at or above which an animal cannot be infected at all; 0 for none"`
	MeanVirions     float64 `cfg:"mean_virions" default:"10_000" help:"mean virions in newly infected animal"`
	SdVirions       float64 `cfg:"sd_virions" default:"2_000" help:"sd of virions in newly infected animal"`
}

func (p *InfectParams) Name() string { return "infect" }
func (p *InfectParams) Params() any  { return p }

// EventVirionsIntoAnimals: the free virions of a cell infect the uninfected
// animals in it. An animal's risk of infection is V/(V+k), where V is the
// cell's free virions, so infect.k is the load at which an exposed animal runs
// a risk of a half, and the risk approaches 1 above it. A newly infected animal
// starts with a viral load drawn from the lognormal with infect.mean_virions
// and infect.sd_virions.
func EventVirionsIntoAnimals(s *Simulation) {
	p := &s.Parameters.Infect
	lnVirions := NewLogNormal(p.MeanVirions, p.SdVirions)
	threshold := p.ImmuneThreshold
	for _, c := range s.infectiousCells() {
		cell := &s.Cells[c]
		if cell.FreeVirions == 0 {
			continue
		}
		risk := float64(cell.FreeVirions) / (float64(cell.FreeVirions) + float64(p.K))
		for i := range cell.Animals {
			animal := &cell.Animals[i]
			if animal.Virions > 0 {
				continue
			}
			// Immunity at or above the threshold is sterilising: the animal
			// cannot be infected at all, however much virus is in its cell.
			if threshold > 0 && float64(animal.immune) >= threshold {
				continue
			}
			// Below it, immunity lowers the risk in proportion, so an animal
			// that is fully immune cannot be infected either way.
			if rand.Float64() < risk*(1-float64(animal.immune)) {
				animal.Virions = toAnimalVirions(lnVirions.Rand())
				s.Infections++
			}
		}
	}
}

// DieParams are the variables of EventFreeVirionsDie.
type DieParams struct {
	MeanProp float64 `cfg:"mean_prop" default:"0.1" help:"mean proportion of free virions that die per time step"`
	SdProp   float64 `cfg:"sd_prop" default:"0.01" help:"sd of proportion of free virions that die per time step"`
}

func (p *DieParams) Name() string { return "die" }
func (p *DieParams) Params() any  { return p }

// EventFreeVirionsDie: free virions in a cell die, a proportion of them drawn
// for each cell from the lognormal with die.mean_prop and die.sd_prop.
func EventFreeVirionsDie(s *Simulation) {
	p := &s.Parameters.Die
	lnDie := NewLogNormal(p.MeanProp, p.SdProp)
	for _, c := range s.infectiousCells() {
		cell := &s.Cells[c]
		if cell.FreeVirions == 0 {
			continue
		}
		cell.FreeVirions -= proportionOf(lnDie, cell.FreeVirions)
	}
}

// GrowParams are the variables of EventAnimalVirionsGrow.
type GrowParams struct {
	MeanProp    float64 `cfg:"mean_prop" default:"0.5" help:"mean proportion an infected animal's virions grow by per time step at a low viral load"`
	SdProp      float64 `cfg:"sd_prop" default:"0.1" help:"sd of proportion an infected animal's virions grow by per time step at a low viral load"`
	MaxVirions  float64 `cfg:"max_virions" default:"1_000_000_000" help:"most virions an animal can carry, at most 4294967295"`
	StepsToStop int     `cfg:"steps_to_stop" default:"0" help:"time steps over which an infection stops growing; 0 for growth that never stops"`
}

func (p *GrowParams) Name() string { return "grow" }
func (p *GrowParams) Params() any  { return p }

// EventAnimalVirionsGrow: the virions in an infected animal multiply
// logistically, by a proportion drawn for each animal from the lognormal with
// grow.mean_prop and grow.sd_prop. Growth slows as the animal fills up, and
// never takes it past grow.max_virions; an animal already over that, which only
// its initial viral load can do, shrinks towards it. An animal with no virions
// is not infected and gains none, and a grow.max_virions of 0 leaves room for
// no virion at all, so it clears every infected animal.
//
// Over grow.steps_to_stop time steps the growth an animal manages falls to
// nothing, as the virus runs out of cells to infect, leaving the steady
// clearance of EventAnimalVirionsDie to finish the infection. This is what
// gives an infection a course: the load climbs, peaks on about the step where
// growth no longer covers what clearance and shedding take, and then falls
// away. Without it the three are fixed proportions whose product decides
// everything, and that single number cannot be both above 1, so that a load
// rises, and below 1, so that the animal ever recovers.
//
// grow.steps_to_stop 0 switches this off: growth never slackens, as it did
// before the parameter existed, and every configuration written then behaves
// as it did. The count lives in Animal.timeStepsInfected, which this event
// advances and Animal.cleared puts back to 0, so an animal infected a second
// time starts its course afresh. The count runs on past grow.steps_to_stop,
// because leak.latent_steps reads it too; only the growth stops there. An
// event list without this event never advances it, so clearance is then flat
// and no animal ever comes out of its latent period.
func EventAnimalVirionsGrow(s *Simulation) {
	p := &s.Parameters.Grow
	lnGrow := NewLogNormal(p.MeanProp, p.SdProp)
	maxVirions := toAnimalVirions(p.MaxVirions)
	steps := uint16(min(max(p.StepsToStop, 0), math.MaxUint16))
	for _, c := range s.populatedCells() {
		cell := &s.Cells[c]
		for i := range cell.Animals {
			animal := &cell.Animals[i]
			if animal.Virions == 0 {
				continue
			}
			if maxVirions == 0 {
				animal.Virions = 0 // there is room for no virion at all
				animal.cleared()
				continue
			}
			if animal.timeStepsInfected < math.MaxUint16 {
				animal.timeStepsInfected++ // clamped, so a uint16 cannot wrap
			}
			// How much of its growth the infection has left, from all of it on
			// the step after infection to none once it has run its course.
			ramp := 1.0
			if steps > 0 {
				ramp = max(1-float64(animal.timeStepsInfected)/float64(steps), 0)
			}
			v := float64(animal.Virions)
			// Always rounding down would stop a small load from ever growing.
			grown := roundRandomly(v + ramp*lnGrow.Rand()*v*(1-v/p.MaxVirions))
			// A large draw can still overshoot the ceiling.
			animal.Virions = uint32(min(grown, uint64(maxVirions)))
		}
	}
}

// ClearParams are the variables of EventAnimalVirionsDie.
type ClearParams struct {
	MeanProp float64 `cfg:"mean_prop" default:"0.1" help:"mean proportion of an animal's virions cleared per time step"`
	SdProp   float64 `cfg:"sd_prop" default:"0.01" help:"sd of proportion of an animal's virions cleared per time step"`
}

func (p *ClearParams) Name() string { return "clear" }
func (p *ClearParams) Params() any  { return p }

// EventAnimalVirionsDie: an infected animal's immune system kills some of its
// virions, a proportion drawn for each animal from the lognormal with
// clear.mean_prop and clear.sd_prop. An animal left with none has cleared the
// infection: see Animal.cleared.
func EventAnimalVirionsDie(s *Simulation) {
	p := &s.Parameters.Clear
	lnClear := NewLogNormal(p.MeanProp, p.SdProp)
	for _, c := range s.populatedCells() {
		cell := &s.Cells[c]
		for i := range cell.Animals {
			animal := &cell.Animals[i]
			if animal.Virions == 0 {
				continue
			}
			animal.Virions -= proportionOf(lnClear, animal.Virions)
			if animal.Virions == 0 {
				animal.cleared()
			}
		}
	}
}

// SpreadParams are the variables of EventVirionsToNeighbouringCells.
type SpreadParams struct {
	MeanProp float64 `cfg:"mean_prop" default:"0.05" help:"mean proportion of a cell's free virions that move to its neighbours per time step"`
	SdProp   float64 `cfg:"sd_prop" default:"0.01" help:"sd of proportion of a cell's free virions that move to its neighbours per time step"`
}

func (p *SpreadParams) Name() string { return "spread" }
func (p *SpreadParams) Params() any  { return p }

// EventVirionsToNeighbouringCells: free virions move to the eight cells
// surrounding their own, a proportion drawn for each cell from the lognormal
// with spread.mean_prop and spread.sd_prop and divided equally between the
// eight. The grid does not wrap: beyond its edge is ocean or another country,
// so a cell on an edge loses the shares that have nowhere to go, and the virions
// in them leave the simulation. Every cell moves the virions it held at the
// start of the event, so none moves twice.
func EventVirionsToNeighbouringCells(s *Simulation) {
	p := &s.Parameters.Spread
	lnSpread := NewLogNormal(p.MeanProp, p.SdProp)
	rows, cols := s.Parameters.Sim.Rows, s.Parameters.Sim.Cols
	if len(s.arrived) != len(s.Cells) {
		s.arrived = make([]uint64, len(s.Cells))
	}
	s.touched = s.touched[:0] // s.arrived is all zeroes between events
	for _, c := range s.infectiousCells() {
		cell := &s.Cells[c]
		if cell.FreeVirions == 0 {
			continue
		}
		budget := proportionOf(lnSpread, cell.FreeVirions)
		share := float64(budget) / 8
		row, col := int(c)/cols, int(c)%cols
		for dRow := -1; dRow <= 1; dRow++ {
			for dCol := -1; dCol <= 1; dCol++ {
				if dRow == 0 && dCol == 0 {
					continue
				}
				// Rounding each share keeps the average right; the budget keeps
				// the total from exceeding what the cell has.
				moving := min(roundRandomly(share), budget)
				if moving == 0 {
					continue
				}
				budget -= moving
				cell.FreeVirions -= moving
				r, n := row+dRow, col+dCol
				if r < 0 || r >= rows || n < 0 || n >= cols {
					continue // off the grid, so the virions are lost
				}
				i := int32(s.Index(r, n))
				if s.arrived[i] == 0 { // not a destination of this event yet
					s.touched = append(s.touched, i)
				}
				s.arrived[i] += moving
			}
		}
	}
	for _, i := range s.touched {
		s.Cells[i].FreeVirions += s.arrived[i]
		s.arrived[i] = 0 // leave the workspace clear for the next event
		s.infectious.add(i)
	}
}

// TransportParams are the variables of EventAnimalsLongDistance.
type TransportParams struct {
	Risk       float64 `cfg:"risk" default:"0.001" help:"risk per time step that animals are moved from a cell to a distant one"`
	MaxAnimals int     `cfg:"max_animals" default:"10" help:"most animals moved at once; the number is uniform from 1 to this"`
}

func (p *TransportParams) Name() string { return "transport" }
func (p *TransportParams) Params() any  { return p }

// EventAnimalsLongDistance: animals are moved from one cell to another anywhere
// in the grid, as livestock are by their owners, carrying their infection with
// them. Each cell with animals runs transport.risk once per time step; the
// number moved is uniform from 1 to transport.max_animals, and no more than the
// cell holds; the animals are chosen at random; and the destination is any other
// cell that has animals, chosen uniformly. Free virions stay where they are.
// Nothing moves if no other cell has animals, or if transport.max_animals is 0.
// The animals that arrive in a cell cannot be moved on in the same event.
func EventAnimalsLongDistance(s *Simulation) {
	p := &s.Parameters.Transport
	if p.MaxAnimals < 1 {
		return
	}
	// Only a cell that really has animals can be a source or a destination, so
	// the cells that have gone quiet have to go before any is chosen. What is
	// left is fixed for the event: a cell emptied by the event is not skipped
	// as a source, and the arrivals do not make a new destination.
	if !s.indexed {
		s.index()
	}
	s.populated.compact(func(c int32) bool { return len(s.Cells[c].Animals) > 0 })
	populated := s.populated.cells
	if len(populated) < 2 {
		return // there is nowhere for animals to go
	}
	// The moves, applied once every cell has had its turn. There are few of
	// them, so they cost far less than an entry per cell would.
	type move struct {
		dest    int32
		animals []Animal
	}
	var moves []move
	for i, c := range populated {
		cell := &s.Cells[c]
		if rand.Float64() >= p.Risk {
			continue
		}
		// Every other populated cell is as likely a destination as any: draw
		// from the list with this cell left out.
		j := rand.IntN(len(populated) - 1)
		if j >= i {
			j++
		}
		n := min(1+rand.IntN(p.MaxAnimals), len(cell.Animals))
		// Choosing at random matters: an initial population is not shuffled, so
		// the infected animals of a cell can all be at the front.
		rand.Shuffle(len(cell.Animals), func(i, j int) {
			cell.Animals[i], cell.Animals[j] = cell.Animals[j], cell.Animals[i]
		})
		moves = append(moves, move{populated[j], slices.Clone(cell.Animals[:n])})
		cell.Animals = cell.Animals[n:]
	}
	for _, m := range moves {
		s.Cells[m.dest].Animals = append(s.Cells[m.dest].Animals, m.animals...)
		s.populated.add(m.dest)
	}
}

// DeathParams are the variables of EventAnimalsDie.
type DeathParams struct {
	Risk         float64 `cfg:"risk" default:"0.0005" help:"risk an animal dies per time step"`
	RiskInfected float64 `cfg:"risk_infected" default:"0.01" help:"additional risk an infected animal dies per time step"`
}

func (p *DeathParams) Name() string { return "death" }
func (p *DeathParams) Params() any  { return p }

// EventAnimalsDie: animals die, infected ones at death.risk_infected above the
// risk the rest run. The dead are removed from their cell, and the virions they
// carried become free virions of it: a carcass is infectious, and from there the
// other events spread and decay them as they do any other free virions. Nothing
// is kept of an animal once it dies but the count of its death, in
// s.DeathsInfected or s.DeathsOther.
//
// The risks are run as two independent chances rather than one: every animal
// runs death.risk, and an infected animal runs a further chance on top of it,
// the two together coming to the death.risk + death.risk_infected that an
// infected animal has always run. Each is then a skipper, which draws the gap
// to the next death instead of a number for every animal, and a day of deaths
// costs about ten thousand draws rather than twelve million. A skipper runs
// across the cells, not within one, since the animals are one long run of
// trials however they are divided up.
//
// The walk over the animals stays, because the event has to see which are
// infected and rebuild the cell without the dead.
// extraRisk is the chance an animal needs on top of risk for the two together
// to come to risk + more, which is what lets each of them be a skipper of its
// own. A risk of 1 leaves nothing for the second chance to add.
func extraRisk(risk, more float64) float64 {
	if risk >= 1 {
		return 0
	}
	return more / (1 - risk)
}

func EventAnimalsDie(s *Simulation) {
	p := &s.Parameters.Death
	base := newSkipper(p.Risk)
	extra := newSkipper(extraRisk(p.Risk, p.RiskInfected))
	for _, c := range s.populatedCells() {
		cell := &s.Cells[c]
		alive := cell.Animals[:0] // the survivors, in their original order
		for _, animal := range cell.Animals {
			dies := base.next()
			infected := animal.Virions > 0
			// Always taken for an infected animal, whatever the first chance
			// said, so that the two chances stay independent of each other.
			if infected && extra.next() {
				dies = true
			}
			if !dies {
				alive = append(alive, animal)
				continue
			}
			if infected {
				s.DeathsInfected++
				cell.FreeVirions += uint64(animal.Virions)
			} else {
				s.DeathsOther++
			}
		}
		cell.Animals = alive
		if cell.FreeVirions > 0 {
			s.infectious.add(c)
		}
	}
}

// BirthParams are the variables of EventAnimalsBirth.
type BirthParams struct {
	Risk             float64 `cfg:"risk" default:"0.0005" help:"risk an animal gives birth per time step"`
	SdRisk           float64 `cfg:"sd_risk" default:"0" help:"sd of that risk between cells and time steps; 0 for the same risk everywhere"`
	MaternalImmunity float64 `cfg:"maternal_immunity" default:"0.8" help:"proportion of its cell's mean immunity a calf is born with, from 0 to 1"`
}

func (p *BirthParams) Name() string { return "birth" }
func (p *BirthParams) Params() any  { return p }

// EventAnimalsBirth: animals give birth, adding animals to their own cell.
// There is no vertical transmission, so a calf is born with no virions, and
// the calves born in a time step cannot themselves give birth in it. A cell
// with no animals gains none: only EventAnimalsLongDistance can repopulate it.
//
// How many are born is drawn once for the cell, as birth.risk of the animals
// that were there before any calf was, rather than by a coin flip for each
// animal. That is a draw per cell instead of one per animal, which on a
// country-sized grid is 250,000 rather than twelve million, and it costs the
// event its walk over every animal as well. What it gives up is small: a cell
// of 48 at a risk of 0.0008 expects 0.0384 calves a day, and a binomial draw
// and a randomly rounded proportion differ there in the fourth decimal place
// of their variance. birth.sd_risk, 0 by default, spreads the rate between
// cells and time steps, which is a better likeness of herds that calve at
// different rates than coin flipping ever was.
//
// A calf is born with birth.maternal_immunity of the mean immunity of its
// cell, for the antibodies it takes from its dam's colostrum; at 0 it is born
// susceptible, as calves were before that parameter existed. Only a cell that
// has a calf is walked for its mean, which is a few per cent of them.
//
// The herd's mean stands in for its dams', since the model has no sex or age,
// and EventImmunityWanes then takes the calf's immunity away at the same rate
// as every other animal's. Real maternal antibody is gone in four to six
// months, so the model holds onto it several times too long.
func EventAnimalsBirth(s *Simulation) {
	p := &s.Parameters.Birth
	lnRisk := NewLogNormal(p.Risk, p.SdRisk)
	maternal := min(max(p.MaternalImmunity, 0), 1)
	for _, c := range s.populatedCells() {
		cell := &s.Cells[c]
		born := proportionOf(lnRisk, uint64(len(cell.Animals)))
		if born == 0 {
			continue
		}
		var immune float32
		if maternal > 0 {
			var total float64
			for _, animal := range cell.Animals {
				total += float64(animal.immune)
			}
			immune = float32(maternal * total / float64(len(cell.Animals)))
		}
		// Plus one, so that the zero value of the field stays "was here when
		// the simulation began" even for a calf born on iteration 0.
		bornAt := int32(min(s.Iteration+1, math.MaxInt32))
		for range born {
			cell.Animals = append(cell.Animals, Animal{immune: immune, born: bornAt})
		}
	}
}

// WaneParams are the variables of EventImmunityWanes.
type WaneParams struct {
	MeanProp float64 `cfg:"mean_prop" default:"0.005" help:"mean proportion of an animal's immunity lost per time step"`
	SdProp   float64 `cfg:"sd_prop" default:"0.001" help:"sd of proportion of an animal's immunity lost per time step"`
}

func (p *WaneParams) Name() string { return "wane" }
func (p *WaneParams) Params() any  { return p }

// EventImmunityWanes: an animal's immunity decays exponentially, by a
// proportion drawn for each animal from the lognormal with wane.mean_prop and
// wane.sd_prop, so that an animal that recovered or was vaccinated becomes
// susceptible again by degrees and EventVirionsIntoAnimals can infect it.
// Immunity wanes whether or not the animal is currently infected, and clearing
// an infection sets it back to 1, so exposure tops it up. The decay approaches
// 0 without reaching it: an animal with immunity 0.001 is all but susceptible.
// The proportion is drawn once per cell, so every animal in a cell wanes by
// the same amount on a given day. A draw per animal cost an exp for each of a
// country's cattle every day, which made this the most expensive event in the
// model, and it bought almost nothing: an animal's immunity after n days is a
// product of n independent draws, so with wane.sd_prop 0.001 on a mean of
// 0.005 two animals that cleared on the same day are about 1% apart after 100
// of them. The spread that matters is the one between cells and between days,
// and a draw per cell keeps that exactly.
func EventImmunityWanes(s *Simulation) {
	p := &s.Parameters.Wane
	if p.MeanProp == 0 {
		return // a mean of 0 makes every draw 0, so no immunity is lost
	}
	lnWane := NewLogNormal(p.MeanProp, p.SdProp)
	for _, c := range s.populatedCells() {
		cell := &s.Cells[c]
		if len(cell.Animals) == 0 {
			continue // a cell the set still names but that has gone quiet
		}
		prop := min(lnWane.Rand(), 1) // a lognormal draw can exceed 1
		left := 1 - prop
		for i := range cell.Animals {
			animal := &cell.Animals[i]
			// Immunity of 0 is not worth a test of its own: multiplying it
			// leaves it at 0, and nearly every animal has some to lose.
			animal.immune = float32(float64(animal.immune) * left)
		}
	}
}

// VaccinateParams are the variables of EventVaccinateAnimals.
type VaccinateParams struct {
	Risk            float64 `cfg:"risk" default:"0.01" help:"risk a cell with animals is vaccinated per time step, once vaccination has started"`
	StartIteration  int     `cfg:"start_iteration" default:"0" help:"iteration from which vaccination starts; 0 for no scheduled start"`
	StartPrevalence float64 `cfg:"start_prevalence" default:"0.2" help:"proportion of animals infected at which vaccination starts; above 1 for no prevalence trigger"`
	Efficacy        float64 `cfg:"efficacy" default:"0.9" help:"probability that a vaccination protects an animal at all, from 0 to 1"`
	StepsToImmunity int     `cfg:"steps_to_immunity" default:"14" help:"time steps a vaccinated animal takes to reach that immunity"`
	Coverage        float64 `cfg:"coverage" default:"1" help:"proportion of herds the campaign ever reaches; the rest are never vaccinated"`
	CalfSteps       int     `cfg:"calf_steps" default:"0" help:"age in time steps at which a calf gets its first dose, outside its herd's round; 0 for none"`
	IntervalSteps   float64 `cfg:"interval_steps" default:"0" help:"mean time steps before a herd may be vaccinated again; 0 for no limit"`
	SdIntervalSteps float64 `cfg:"sd_interval_steps" default:"0" help:"sd of that interval, drawn once per herd per round"`
}

func (p *VaccinateParams) Name() string { return "vaccinate" }
func (p *VaccinateParams) Params() any  { return p }

// vaccinate moves an animal one time step along its vaccine's build-up, raising
// its immunity towards vaccinate.efficacy. Immunity never falls here: an animal
// that is already better protected, by recovering or by an earlier vaccine,
// keeps what it has.
// vaccinate carries one animal a step further into the immunity a
// vaccination that took gives it, which is complete immunity. An animal whose
// vaccination did not take never gets here.
//
// A vaccine is all or nothing here, not a proportional shield: an animal
// either ends up protected or ends up as it was. That is what
// vaccinate.efficacy now means, and it is what Knight-Jones et al. (2014)
// measured, 63% of vaccinated animals protected against infection in the
// field. Read the same 63% as a shield that cuts each day's risk and it
// protects nobody: an animal in an infected cell meets a dose tens of times
// infect.k every day for weeks, so its daily risk is about 0.97, and cutting
// that to 0.36 still infects it within a fortnight with probability 1. A
// proportion of the animals protected outright is both the evidence and the
// only reading that survives that much exposure.
func (p *VaccinateParams) vaccinate(animal *Animal) {
	steps := min(max(p.StepsToImmunity, 1), math.MaxUint16)
	animal.vaccinated++
	target := 1.0
	if int(animal.vaccinated) >= steps {
		// The vaccine has taken full effect, so there is nothing left to build
		// up and EventImmunityWanes takes the immunity from here.
		animal.vaccinated = 0
	} else {
		target = float64(animal.vaccinated) / float64(steps)
	}
	animal.immune = max(animal.immune, float32(target))
}

// start reports whether a vaccination campaign should begin. Either trigger
// is enough: a scheduled rollout, or enough disease to be worth vaccinating
// against. A start_iteration of 0 switches the first off, and a
// start_prevalence above 1 the second, so both together mean never. Nothing is
// lost by 0 meaning off: a start_prevalence of 0 already starts a campaign on
// the first iteration, whether or not any animal is infected.
func (p *VaccinateParams) start(s *Simulation) bool {
	if p.StartIteration > 0 && s.Iteration >= p.StartIteration {
		return true
	}
	if p.StartPrevalence > 1 {
		return false
	}
	sum := s.Analyze()
	return sum.Animals > 0 &&
		float64(sum.AnimalsInfected)/float64(sum.Animals) >= p.StartPrevalence
}

// EventVaccinateAnimals: whole cells are vaccinated, and the immunity of
// vaccinated animals builds up over vaccinate.steps_to_immunity time steps.
//
// Vaccination starts on the first iteration that trips either of the triggers
// described by start, and then stays on even if prevalence falls again. Every
// animal of a chosen cell is vaccinated, infected ones included, and a cell can
// be chosen again, which starts its animals' immunity building afresh. Animals
// born after their cell was vaccinated are not vaccinated themselves.
func EventVaccinateAnimals(s *Simulation) {
	p := &s.Parameters.Vaccinate
	// Immunity keeps building up even after a campaign's conditions lapse.
	//
	// A calf's first dose is given here rather than in the loop below,
	// because this one already walks every animal and that one visits only
	// the herds whose round has come up. vaccinate.calf_steps is what a herd
	// round on its own cannot do: a herd is vaccinated every few months, so a
	// calf born just after a round waits the whole interval, and the herd
	// carries susceptible animals throughout.
	calfSteps := p.CalfSteps
	for _, c := range s.populatedCells() {
		// A calf in a herd the campaign never reaches is not vaccinated
		// either, and nor is one before the campaign has begun.
		calves := calfSteps > 0 && s.Vaccinating &&
			chosen(uint64(c), s.vaccineSalt, p.Coverage)
		for i := range s.Cells[c].Animals {
			animal := &s.Cells[c].Animals[i]
			if animal.vaccinated > 0 {
				p.vaccinate(animal)
				continue
			}
			// The day it comes of age, and that day only, so a calf gets one
			// dose and then waits for its herd's next round like the rest.
			if calves && animal.age(s.Iteration) == calfSteps &&
				rand.Float64() < p.Efficacy {
				animal.vaccinated = 0
				p.vaccinate(animal)
			}
		}
	}
	if !s.Vaccinating {
		if !p.start(s) {
			return
		}
		s.Vaccinating = true
	}
	// A campaign that comes round again draws its own interval for each herd,
	// so herds do not fall into step with one another.
	lnInterval := NewLogNormal(p.IntervalSteps, p.SdIntervalSteps)
	for _, c := range s.populatedCells() {
		cell := &s.Cells[c]
		if len(cell.Animals) == 0 || rand.Float64() >= p.Risk {
			continue
		}
		// vaccinate.coverage is a universal policy only partly carried out:
		// the herds it does not reach are the same ones all run, since a herd
		// is missed for reasons that do not change from one round to the next.
		if !chosen(uint64(c), s.vaccineSalt, p.Coverage) {
			continue
		}
		// A herd vaccinated recently is not vaccinated again. Without this a
		// campaign at the usual risk comes round every fifty days, which is
		// several times what any programme manages.
		if due, done := s.vaccineEligible[int32(c)]; done && s.Iteration < due {
			continue
		}
		if p.IntervalSteps > 0 {
			// At least a step, so that an interval that is on always does
			// something however small a draw comes out. Nothing is recorded
			// when it is off, which keeps the map empty in that case.
			gap := max(int(roundRandomly(lnInterval.Rand())), 1)
			s.vaccineEligible[int32(c)] = s.Iteration + gap
		}
		for i := range cell.Animals {
			animal := &cell.Animals[i]
			// Whether a dose takes is settled here, once, rather than every
			// step of the build-up. A dose that does not take changes
			// nothing at all, so an animal still building up immunity from an
			// earlier round does not lose it.
			if rand.Float64() >= p.Efficacy {
				continue
			}
			animal.vaccinated = 0 // a new vaccination starts its own build-up
			p.vaccinate(animal)
		}
	}
}

// Output writes the state of one simulation as CSV rows.
type Output struct {
	W      *csv.Writer
	Before []string // fields that start every row: sample, run
	After  []string // fields that end every row: the sampled variables
}

// outputFields are the names of the CSV fields, except for the sampled
// variables. They must match Output.Before followed by EventReport.
var outputFields = []string{
	"sample", "run",
	"iteration", "animals", "cells_infected", "animals_infected", "animal_vl", "free_vl",
	"mean_immunity", "animals_vaccinating", "animals_susceptible",
	"deaths_infected", "deaths_other",
	"infections",
}

// Summary is the state of a simulation, totalled over its cells.
type Summary struct {
	Animals            uint64
	CellsInfected      uint64 // cells with at least one infected animal
	AnimalsInfected    uint64
	AnimalViralLoad    uint64  // virions in animals
	FreeViralLoad      uint64  // virions free in cells
	Immunity           float64 // the animals' immunity, totalled
	AnimalsVaccinating uint64  // animals whose vaccine has yet to take full effect
	// AnimalsSusceptible is the animals that can still be infected: not
	// infected now, and with immunity below infect.immune_threshold, which is
	// the immunity that blocks infection outright. With no threshold set
	// nothing blocks it but complete immunity, so that is the mark instead.
	//
	// It is the pool everything else runs on, and the mean immunity cannot
	// stand in for it: a herd averaging 0.86 against a threshold of 0.8 may
	// be almost wholly protected or a third susceptible, and the two behave
	// nothing alike.
	AnimalsSusceptible uint64
}

// MeanImmunity is the immunity of the average animal, from 0 to 1.
func (sum Summary) MeanImmunity() float64 {
	if sum.Animals == 0 {
		return 0
	}
	return sum.Immunity / float64(sum.Animals)
}

// Analyze returns a summary of the current state of the simulation.
func (s *Simulation) Analyze() Summary {
	var sum Summary
	// The immunity at which an animal stops being susceptible at all.
	protected := s.Parameters.Infect.ImmuneThreshold
	if protected <= 0 {
		protected = 1
	}
	for _, c := range s.infectiousCells() {
		sum.FreeViralLoad += s.Cells[c].FreeVirions
	}
	for _, c := range s.populatedCells() {
		cell := &s.Cells[c]
		sum.Animals += uint64(len(cell.Animals))
		cellInfected := false
		for _, animal := range cell.Animals {
			sum.Immunity += float64(animal.immune)
			if animal.vaccinated > 0 {
				sum.AnimalsVaccinating++
			}
			if animal.Virions > 0 {
				sum.AnimalsInfected++
				sum.AnimalViralLoad += uint64(animal.Virions)
				cellInfected = true
			} else if float64(animal.immune) < protected {
				sum.AnimalsSusceptible++
			}
		}
		if cellInfected {
			sum.CellsInfected++
		}
	}
	return sum
}

// EventReport writes the current state of the simulation as a CSV row.
//
// Inside the iteration loop it writes one every sim.report_every iterations.
// Analysing the whole population costs about a tenth of an iteration on a
// country-sized grid, and a year of daily rows is more than most questions
// need.
//
// Run as a before or after event it always writes, since those are outside
// the loop: EventReport in sim.after_events gives the last iteration a row
// whatever report_every skipped. No iteration is written twice, so that after
// event adds nothing when report_every has already covered the last one.
func EventReport(s *Simulation) {
	if s.iterating && s.Iteration%max(s.Parameters.Sim.ReportEvery, 1) != 0 {
		return
	}
	if s.reported == s.Iteration+1 {
		return // already written, by an earlier EventReport of this iteration
	}
	s.reported = s.Iteration + 1
	sum := s.Analyze()
	values := []string{ // one per outputFields after sample and run, in order
		strconv.Itoa(s.Iteration),
		strconv.FormatUint(sum.Animals, 10),
		strconv.FormatUint(sum.CellsInfected, 10),
		strconv.FormatUint(sum.AnimalsInfected, 10),
		strconv.FormatUint(sum.AnimalViralLoad, 10),
		strconv.FormatUint(sum.FreeViralLoad, 10),
		formatRounded(sum.MeanImmunity()),
		strconv.FormatUint(sum.AnimalsVaccinating, 10),
		strconv.FormatUint(sum.AnimalsSusceptible, 10),
		strconv.FormatUint(s.DeathsInfected, 10),
		strconv.FormatUint(s.DeathsOther, 10),
		strconv.FormatUint(s.Infections, 10),
	}
	s.Output.W.Write(slices.Concat(s.Output.Before, values, s.Output.After))
}
