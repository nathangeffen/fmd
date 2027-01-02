package main

import (
	"math"
	"math/rand/v2"
	"slices"
	"testing"
)

func TestAnalyze(t *testing.T) {
	s := &Simulation{Cells: []Cell{
		{},
		{Animals: []Animal{{Virions: 5}, {immune: 0.5}, {Virions: 7, immune: 1}}, FreeVirions: 100},
		{Animals: []Animal{{immune: 0.25, vaccinated: 3}, {vaccinated: 1}}, FreeVirions: 20},
		{Animals: []Animal{{Virions: 1}}},
	}}
	// With no threshold set, every uninfected animal short of complete
	// immunity is susceptible: the two at 0.5 and 0.25, and the one at 0.
	want := Summary{Animals: 6, CellsInfected: 2, AnimalsInfected: 3, AnimalViralLoad: 13,
		FreeViralLoad: 120, Immunity: 1.75, AnimalsVaccinating: 2, AnimalsSusceptible: 3}
	if got := s.Analyze(); got != want {
		t.Errorf("got %+v, want %+v", got, want)
	}
	// A threshold of 0.4 protects the animal at 0.5, leaving two susceptible.
	s.Parameters.Infect.ImmuneThreshold = 0.4
	want.AnimalsSusceptible = 2
	if got := s.Analyze(); got != want {
		t.Errorf("with a threshold of 0.4 got %+v, want %+v", got, want)
	}
	// Six animals share 1.75 immunity between them.
	if got := want.MeanImmunity(); math.Abs(got-0.2916666666666667) > 1e-12 {
		t.Errorf("mean immunity is %g, want 1.75/6", got)
	}
	if got := (Summary{}).MeanImmunity(); got != 0 {
		t.Errorf("an empty simulation has mean immunity %g, want 0", got)
	}
}

func TestLeakConservesVirions(t *testing.T) {
	s := &Simulation{Cells: []Cell{
		{Animals: []Animal{{Virions: 10_000}, {}, {Virions: 1}}, FreeVirions: 50},
		{Animals: []Animal{{Virions: 777}}},
	}}
	// The large sd makes some draws exceed 1, which must not leak too much.
	s.Parameters.Leak = LeakParams{MeanProp: 0.3, SdProp: 0.5}
	totals := func() (totals [2]uint64) {
		for i, cell := range s.Cells {
			totals[i] = cell.FreeVirions
			for _, a := range cell.Animals {
				totals[i] += uint64(a.Virions)
			}
		}
		return totals
	}
	want := totals()
	for i := range 100 {
		free := s.Cells[0].FreeVirions
		EventLeakVirionsFromAnimals(s)
		if got := totals(); got != want {
			t.Fatalf("after leak %d the cells have %v virions, want %v", i+1, got, want)
		}
		if s.Cells[0].FreeVirions < free {
			t.Fatalf("free virions fell from %d to %d", free, s.Cells[0].FreeVirions)
		}
		if s.Cells[0].Animals[1].Virions != 0 {
			t.Fatal("the uninfected animal gained virions")
		}
	}
	if s.Cells[0].FreeVirions == 50 {
		t.Error("nothing leaked")
	}
}

func TestLeakProportion(t *testing.T) {
	leak := func(prop float64) (animal uint32, free uint64) {
		s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: 1000}}}}}
		s.Parameters.Leak = LeakParams{MeanProp: prop}
		EventLeakVirionsFromAnimals(s)
		return s.Cells[0].Animals[0].Virions, s.Cells[0].FreeVirions
	}
	if animal, free := leak(0); animal != 1000 || free != 0 {
		t.Errorf("proportion 0: animal has %d and cell %d, want 1000 and 0", animal, free)
	}
	// Random rounding can move the result by one.
	if _, free := leak(0.25); free < 249 || free > 251 {
		t.Errorf("proportion 0.25: %d leaked, want about 250", free)
	}
	if animal, free := leak(2); animal != 0 || free != 1000 {
		t.Errorf("proportion over 1: animal has %d and cell %d, want 0 and 1000", animal, free)
	}
}

func TestFreeVirionsDieProportion(t *testing.T) {
	die := func(prop float64) uint64 {
		s := &Simulation{Cells: []Cell{{FreeVirions: 1000}}}
		s.Parameters.Die = DieParams{MeanProp: prop}
		EventFreeVirionsDie(s)
		return s.Cells[0].FreeVirions
	}
	if free := die(0); free != 1000 {
		t.Errorf("proportion 0: %d free virions left, want 1000", free)
	}
	// Random rounding can move the result by one.
	if free := die(0.25); free < 749 || free > 751 {
		t.Errorf("proportion 0.25: %d free virions left, want about 750", free)
	}
	if free := die(2); free != 0 {
		t.Errorf("proportion over 1: %d free virions left, want 0", free)
	}
}

func TestFreeVirionsDieLeavesAnimalsAlone(t *testing.T) {
	s := &Simulation{Cells: []Cell{
		{Animals: []Animal{{Virions: 10_000}, {}}, FreeVirions: 5000},
		{Animals: []Animal{{Virions: 777}}},
	}}
	// The large sd makes some draws exceed 1, which must not kill too many.
	s.Parameters.Die = DieParams{MeanProp: 0.3, SdProp: 0.5}
	for i := range 100 {
		free := s.Cells[0].FreeVirions
		EventFreeVirionsDie(s)
		if got := s.Cells[0].FreeVirions; got > free {
			t.Fatalf("after death %d the free virions rose from %d to %d", i+1, free, got)
		}
	}
	if s.Cells[0].FreeVirions == 5000 {
		t.Error("nothing died")
	}
	if a := s.Cells[0].Animals; a[0].Virions != 10_000 || a[1].Virions != 0 {
		t.Errorf("the animals have %d and %d virions, want 10000 and 0", a[0].Virions, a[1].Virions)
	}
	if v := s.Cells[1].Animals[0].Virions; v != 777 {
		t.Errorf("the animal in the cell with no free virions has %d, want 777", v)
	}
}

// growOnce returns the virions of one animal after one growth event.
func growOnce(start uint32, p GrowParams) uint32 {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: start}}}}}
	s.Parameters.Grow = p
	EventAnimalVirionsGrow(s)
	return s.Cells[0].Animals[0].Virions
}

func TestGrowLogistic(t *testing.T) {
	const max = 1_000_000
	for _, tt := range []struct {
		name       string
		start      uint32
		prop       float64
		lo, hi     uint32
		wantExact  bool
		wantResult uint32
	}{
		{name: "no growth", start: 1000, prop: 0, wantExact: true, wantResult: 1000},
		// Far below the ceiling the growth is about 1+prop.
		{name: "well below the ceiling", start: 1000, prop: 0.5, lo: 1494, hi: 1500},
		// Half way up, logistic growth is halved: 1 + 0.5*0.5.
		{name: "half way up", start: max / 2, prop: 0.5, lo: 624_000, hi: 625_000},
		{name: "at the ceiling", start: max, prop: 0.5, wantExact: true, wantResult: max},
		// Above the ceiling the growth term is negative, so it shrinks.
		{name: "above the ceiling", start: 2 * max, prop: 0.5, lo: 0, hi: max},
		{name: "uninfected", start: 0, prop: 0.5, wantExact: true, wantResult: 0},
	} {
		t.Run(tt.name, func(t *testing.T) {
			got := growOnce(tt.start, GrowParams{MeanProp: tt.prop, MaxVirions: max})
			if tt.wantExact {
				if got != tt.wantResult {
					t.Errorf("got %d virions, want %d", got, tt.wantResult)
				}
			} else if got < tt.lo || got > tt.hi {
				t.Errorf("got %d virions, want %d to %d", got, tt.lo, tt.hi)
			}
		})
	}
}

// A small load must grow despite the rounding to whole virions.
func TestGrowSmallLoad(t *testing.T) {
	p := GrowParams{MeanProp: 0.1, MaxVirions: 1_000_000}
	grown := 0
	for range 1000 {
		if growOnce(1, p) > 1 {
			grown++
		}
	}
	// Each animal grows to 1.1, so it rounds up about a tenth of the time.
	if grown < 60 || grown > 140 {
		t.Errorf("%d of 1000 animals with one virion grew, want about 100", grown)
	}
}

// Repeated growth must approach the ceiling without ever passing it.
func TestGrowNeverExceedsMax(t *testing.T) {
	const max = 10_000
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: 1}, {Virions: max / 2}, {}}}}}
	// The large sd makes some draws far exceed the mean.
	s.Parameters.Grow = GrowParams{MeanProp: 1, SdProp: 2, MaxVirions: max}
	for i := range 100 {
		EventAnimalVirionsGrow(s)
		for j, a := range s.Cells[0].Animals {
			if a.Virions > max {
				t.Fatalf("after growth %d animal %d has %d virions, want at most %d", i+1, j, a.Virions, max)
			}
		}
	}
	if v := s.Cells[0].Animals[0].Virions; v < max/2 {
		t.Errorf("the animal that started with one virion has %d, want it near %d", v, max)
	}
	if v := s.Cells[0].Animals[2].Virions; v != 0 {
		t.Errorf("the uninfected animal has %d virions, want 0", v)
	}
}

// Clearing every infected animal is the documented meaning of a ceiling of 0.
func TestGrowZeroMaxClears(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: 1000}}}}}
	s.Parameters.Grow = GrowParams{MeanProp: 0.5, MaxVirions: 0}
	EventAnimalVirionsGrow(s)
	if a := s.Cells[0].Animals[0]; a.Virions != 0 || a.immune != 1 {
		t.Errorf("got %d virions and immunity %g, want 0 and 1", a.Virions, a.immune)
	}
}

// An animal that sheds its last virions has recovered, exactly as one whose
// immune system kills them has, and must not be left susceptible again.
func TestLeakingEverythingClears(t *testing.T) {
	const n = 1000
	animals := make([]Animal, n)
	for i := range animals {
		animals[i].Virions = 1
	}
	s := &Simulation{Cells: []Cell{{Animals: animals}}}
	// A proportion of 1 sheds everything, so every animal sheds its last virion.
	s.Parameters.Leak = LeakParams{MeanProp: 1}
	EventLeakVirionsFromAnimals(s)
	for i, a := range s.Cells[0].Animals {
		if a.Virions != 0 {
			t.Fatalf("animal %d still has %d virions", i, a.Virions)
		}
		if a.immune != 1 {
			t.Fatalf("animal %d shed everything and has immunity %g, want 1", i, a.immune)
		}
	}
	if got := s.Cells[0].FreeVirions; got != n {
		t.Errorf("the cell has %d free virions, want %d", got, n)
	}
}

// An animal that sheds only some of its virions is still infected.
func TestLeakingSomeDoesNotClear(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: 1_000_000}}}}}
	s.Parameters.Leak = LeakParams{MeanProp: 0.5}
	EventLeakVirionsFromAnimals(s)
	if a := s.Cells[0].Animals[0]; a.Virions == 0 || a.immune != 0 {
		t.Errorf("the animal has %d virions and immunity %g, want some virions and 0",
			a.Virions, a.immune)
	}
}

// With grow.steps_to_stop unset, growth never slackens and the counter is
// never touched: every configuration written before the parameter existed
// behaves as it did.
// An animal sheds nothing until its infection is leak.latent_steps old, and
// then sheds as usual.
func TestLeakLatentSteps(t *testing.T) {
	const latent = 3
	for age := range uint16(6) {
		s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: 10_000, timeStepsInfected: age}}}}}
		s.Parameters.Leak = LeakParams{MeanProp: 0.1, LatentSteps: latent}
		EventLeakVirionsFromAnimals(s)
		shed := s.Cells[0].FreeVirions
		if age < latent {
			if shed != 0 {
				t.Errorf("an animal infected %d steps ago shed %d virions, want none", age, shed)
			}
			continue
		}
		if shed < 900 || shed > 1100 {
			t.Errorf("an animal infected %d steps ago shed %d virions, want about 1000", age, shed)
		}
	}
}

// A latent animal leaves its cell out of the infectious set, so nothing it
// has not shed can infect anything.
func TestLeakLatentCellNotInfectious(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: 10_000}}}}}
	s.Parameters.Leak = LeakParams{MeanProp: 0.1, LatentSteps: 2}
	EventLeakVirionsFromAnimals(s)
	if n := len(s.infectiousCells()); n != 0 {
		t.Errorf("%d cells are infectious, want none while the animal is latent", n)
	}
	if v := s.Cells[0].Animals[0].Virions; v != 10_000 {
		t.Errorf("the latent animal has %d virions, want its load untouched at 10000", v)
	}
}

// The default of 0 sheds from the first step, as the model did before the
// parameter existed.
func TestLeakWithoutLatentShedsAtOnce(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: 10_000}}}}}
	s.Parameters.Leak = LeakParams{MeanProp: 0.1}
	EventLeakVirionsFromAnimals(s)
	if shed := s.Cells[0].FreeVirions; shed < 900 || shed > 1100 {
		t.Errorf("shed %d virions on the first step, want about 1000", shed)
	}
}

func TestGrowWithoutStepsToStopIsFlat(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: 1000}}}}}
	s.Parameters.Grow = GrowParams{MeanProp: 1, MaxVirions: 1e9}
	var last uint32 = 1000
	for i := range 10 {
		EventAnimalVirionsGrow(s)
		got := s.Cells[0].Animals[0].Virions
		// Growth is a steady doubling, never tapering off. Random rounding
		// moves each step by up to a virion, so compare the ratio.
		if ratio := float64(got) / float64(last); ratio < 1.99 || ratio > 2.01 {
			t.Fatalf("growth %d multiplied %d virions by %g, want 2", i+1, last, ratio)
		}
		last = got
		// The counter still runs, because leak.latent_steps reads it; it is
		// only the taper that grow.steps_to_stop 0 switches off.
		if n := s.Cells[0].Animals[0].timeStepsInfected; int(n) != i+1 {
			t.Fatalf("the counter is %d after %d steps, want %d", n, i+1, i+1)
		}
	}
}

// Growth falls away in equal steps and then stops altogether.
func TestGrowStepsToStopTapers(t *testing.T) {
	const steps = 4
	// A ceiling far above the load, so only the taper slows the growth.
	p := GrowParams{MeanProp: 1, MaxVirions: 1e18, StepsToStop: steps}
	// On step n of 4 the growth left is 1 - n/4, so the load is multiplied by
	// 1.75, then 1.5, then 1.25, then 1: the last is no growth at all.
	for n, want := range []float64{1.75, 1.5, 1.25, 1, 1} {
		s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: 1_000_000}}}}}
		s.Parameters.Grow = p
		for range n + 1 {
			EventAnimalVirionsGrow(s)
		}
		got := float64(s.Cells[0].Animals[0].Virions)
		var product float64 = 1_000_000
		for i := range n + 1 {
			product *= 1 + max(0, 1-float64(i+1)/steps)
		}
		if got < product*0.999 || got > product*1.001 {
			t.Errorf("after %d steps the animal has %g virions, want about %g (step %d multiplies by %g)",
				n+1, got, product, n+1, want)
		}
	}
}

// The counter runs on past grow.steps_to_stop, because leak.latent_steps
// reads it, but growth stays off once it is there.
func TestGrowStepsToStopClamps(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: 1_000_000}}}}}
	s.Parameters.Grow = GrowParams{MeanProp: 1, MaxVirions: 1e18, StepsToStop: 3}
	for range 1000 {
		EventAnimalVirionsGrow(s)
	}
	if got := s.Cells[0].Animals[0].timeStepsInfected; got != 1000 {
		t.Errorf("the counter is %d after 1000 steps, want 1000", got)
	}
	// Three steps of growth by 2/3, 1/3 and 0, and nothing after. Random
	// rounding can move the result by a virion or two.
	want := 1_000_000 * (5.0 / 3) * (4.0 / 3)
	if got := float64(s.Cells[0].Animals[0].Virions); got < want-5 || got > want+5 {
		t.Errorf("the animal has %g virions, want about %g", got, want)
	}
}

// However long an animal stays infected the counter stops short of wrapping,
// which would put a long infection back into its latent period.
func TestGrowCounterDoesNotWrap(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: 1000, timeStepsInfected: math.MaxUint16 - 2}}}}}
	s.Parameters.Grow = GrowParams{MeanProp: 1, MaxVirions: 1e18, StepsToStop: 3}
	for range 10 {
		EventAnimalVirionsGrow(s)
	}
	if got := s.Cells[0].Animals[0].timeStepsInfected; got != math.MaxUint16 {
		t.Errorf("the counter is %d, want it held at %d", got, uint16(math.MaxUint16))
	}
}

// An animal infected a second time runs its course again from the start.
func TestGrowStepsToStopResetsOnClearing(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: 1000}}}}}
	s.Parameters.Grow = GrowParams{MeanProp: 1, MaxVirions: 1e18, StepsToStop: 4}
	s.Parameters.Clear = ClearParams{MeanProp: 1} // clears at the first chance
	EventAnimalVirionsGrow(s)
	if got := s.Cells[0].Animals[0].timeStepsInfected; got != 1 {
		t.Fatalf("the counter is %d, want 1", got)
	}
	EventAnimalVirionsDie(s)
	if a := s.Cells[0].Animals[0]; a.Virions != 0 || a.timeStepsInfected != 0 {
		t.Fatalf("the animal has %d virions and a counter of %d, want 0 and 0",
			a.Virions, a.timeStepsInfected)
	}
	s.Cells[0].Animals[0] = Animal{Virions: 1000} // infected afresh
	EventAnimalVirionsGrow(s)
	if got := s.Cells[0].Animals[0].Virions; got < 1740 || got > 1760 {
		t.Errorf("the animal has %d virions, want about 1750: the full growth again", got)
	}
}

// What the parameter is for: a load that climbs to a peak and is then cleared,
// which fixed proportions cannot produce.
func TestInfectionRisesThenClears(t *testing.T) {
	const runs = 50
	var peakDays, durations int
	for range runs {
		s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: 100}}}}}
		s.Parameters.Grow = GrowParams{MeanProp: 50, SdProp: 10, MaxVirions: 1e9, StepsToStop: 8}
		// A tight sd: a draw of 1 or more would clear the animal on the first
		// step, before its load had risen at all, which is a real possibility
		// in the model but not what this test is about.
		s.Parameters.Clear = ClearParams{MeanProp: 0.85, SdProp: 0.02}
		s.Parameters.Leak = LeakParams{MeanProp: 0.1, SdProp: 0.01}
		var peak uint32
		var peakDay, day int
		for day = 1; day <= 200; day++ {
			EventAnimalVirionsGrow(s)
			EventAnimalVirionsDie(s)
			EventLeakVirionsFromAnimals(s)
			v := s.Cells[0].Animals[0].Virions
			if v > peak {
				peak, peakDay = v, day
			}
			if v == 0 {
				break
			}
		}
		if peakDay < 2 {
			t.Fatalf("the load peaked on day %d at %d virions: it never rose", peakDay, peak)
		}
		if peak <= 100 {
			t.Fatalf("the load peaked at %d virions, no more than it started with", peak)
		}
		if s.Cells[0].Animals[0].Virions != 0 {
			t.Fatalf("still infected after 200 days with %d virions", s.Cells[0].Animals[0].Virions)
		}
		if a := s.Cells[0].Animals[0]; a.immune != 1 {
			t.Fatalf("the recovered animal has immunity %g, want 1", a.immune)
		}
		peakDays += peakDay
		durations += day
	}
	// The mean peak falls around day 6 and clearance around day 14. These are
	// wide bounds: the point is the shape, not the exact days.
	if mean := float64(peakDays) / runs; mean < 3 || mean > 10 {
		t.Errorf("the load peaks on day %.1f on average, want the rise to take a few days", mean)
	}
	if mean := float64(durations) / runs; mean < 8 || mean > 25 {
		t.Errorf("infections last %.1f days on average, want about a fortnight", mean)
	}
}

// clearOnce returns one animal after one clearing event.
func clearOnce(start uint32, prop float64) Animal {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{Virions: start, timeStepsInfected: 4}}}}}
	s.Parameters.Clear = ClearParams{MeanProp: prop}
	EventAnimalVirionsDie(s)
	return s.Cells[0].Animals[0]
}

func TestAnimalVirionsDieProportion(t *testing.T) {
	if a := clearOnce(1000, 0); a.Virions != 1000 {
		t.Errorf("proportion 0: %d virions left, want 1000", a.Virions)
	}
	// Random rounding can move the result by one.
	if a := clearOnce(1000, 0.25); a.Virions < 749 || a.Virions > 751 {
		t.Errorf("proportion 0.25: %d virions left, want about 750", a.Virions)
	}
	if a := clearOnce(1000, 2); a.Virions != 0 {
		t.Errorf("proportion over 1: %d virions left, want 0", a.Virions)
	}
}

// An animal that loses its last virion has immune; one that keeps any has not.
func TestAnimalVirionsDieRecovery(t *testing.T) {
	if a := clearOnce(1000, 2); a.immune != 1 || a.timeStepsInfected != 0 {
		t.Errorf("a cleared animal has immune %g and %d time steps infected, want 1 and 0",
			a.immune, a.timeStepsInfected)
	}
	if a := clearOnce(1000, 0.25); a.immune != 0 || a.timeStepsInfected != 4 {
		t.Errorf("a still infected animal has immune %g and %d time steps infected, want 0 and 4",
			a.immune, a.timeStepsInfected)
	}
}

func TestAnimalVirionsDieLeavesTheCellAlone(t *testing.T) {
	s := &Simulation{Cells: []Cell{
		{Animals: []Animal{{Virions: 10_000}, {}}, FreeVirions: 5000},
	}}
	// The large sd makes some draws exceed 1, which must not clear too much.
	s.Parameters.Clear = ClearParams{MeanProp: 0.3, SdProp: 0.5}
	for i := range 100 {
		virions := s.Cells[0].Animals[0].Virions
		EventAnimalVirionsDie(s)
		if got := s.Cells[0].Animals[0].Virions; got > virions {
			t.Fatalf("after clearing %d the animal's virions rose from %d to %d", i+1, virions, got)
		}
	}
	if a := s.Cells[0].Animals[0]; a.Virions != 0 || a.immune != 1 {
		t.Errorf("after 100 clearings the animal has %d virions and immune %g, want 0 and 1",
			a.Virions, a.immune)
	}
	if free := s.Cells[0].FreeVirions; free != 5000 {
		t.Errorf("the cell has %d free virions, want 5000: clearing does not shed them", free)
	}
	if a := s.Cells[0].Animals[1]; a.Virions != 0 || a.immune != 0 {
		t.Errorf("the uninfected animal has %d virions and immune %g, want 0 and 0",
			a.Virions, a.immune)
	}
}

// A immune animal cannot be infected, however many free virions there are.
func TestRecoveredAnimalsAreImmune(t *testing.T) {
	const n = 1000
	animals := make([]Animal, n)
	for i := range animals {
		animals[i].immune = 1
	}
	s := &Simulation{Cells: []Cell{{Animals: animals, FreeVirions: 1_000_000}}}
	s.Parameters.Infect = InfectParams{K: 0, MeanVirions: 1000} // risk 1 without immunity
	EventVirionsIntoAnimals(s)
	if got := s.Analyze().AnimalsInfected; got != 0 {
		t.Errorf("%d immune animals were infected, want 0", got)
	}
}

// spreadGrid returns a simulation whose grid has free virions in one cell.
func spreadGrid(rows, cols, row, col int, virions uint64, prop float64) *Simulation {
	s := &Simulation{Cells: make([]Cell, rows*cols)}
	s.Parameters.Sim.Rows, s.Parameters.Sim.Cols = rows, cols
	s.Parameters.Spread = SpreadParams{MeanProp: prop}
	s.Cells[s.Index(row, col)].FreeVirions = virions
	return s
}

// freeVirions totals the free virions of the grid.
func freeVirions(s *Simulation) (total uint64) {
	for _, cell := range s.Cells {
		total += cell.FreeVirions
	}
	return total
}

// A cell away from the edges loses nothing off the grid, so the total holds.
func TestSpreadConservesVirionsInTheMiddle(t *testing.T) {
	s := spreadGrid(5, 5, 2, 2, 100_000, 0.3)
	// The large sd makes some draws exceed 1, which must not move too much.
	s.Parameters.Spread.SdProp = 0.5
	for i := range 20 {
		EventVirionsToNeighbouringCells(s)
		// By the third event the virions have reached the edge and can be lost.
		if i < 2 {
			if got := freeVirions(s); got != 100_000 {
				t.Fatalf("after event %d the grid holds %d virions, want 100000", i+1, got)
			}
		}
	}
	if got := freeVirions(s); got == 0 || got > 100_000 {
		t.Errorf("the grid holds %d virions, want some but fewer than 100000", got)
	}
}

func TestSpreadReachesTheEightNeighbours(t *testing.T) {
	s := spreadGrid(5, 5, 2, 2, 800_000, 0.8)
	EventVirionsToNeighbouringCells(s)
	for row := range 5 {
		for col := range 5 {
			got := s.Cells[s.Index(row, col)].FreeVirions
			neighbour := row >= 1 && row <= 3 && col >= 1 && col <= 3
			switch {
			case row == 2 && col == 2:
				continue // the source, checked below
			case neighbour && got == 0:
				t.Errorf("neighbouring cell (%d,%d) got no virions", row, col)
			case !neighbour && got != 0:
				t.Errorf("cell (%d,%d) is not a neighbour but got %d virions", row, col, got)
			}
		}
	}
	// 80% of 800000 leaves, in eight shares of about 80000.
	if got := s.Cells[s.Index(2, 2)].FreeVirions; got < 159_000 || got > 161_000 {
		t.Errorf("the source kept %d virions, want about 160000", got)
	}
	if got := s.Cells[s.Index(1, 1)].FreeVirions; got < 79_000 || got > 81_000 {
		t.Errorf("a neighbour got %d virions, want about 80000", got)
	}
}

// A corner has three neighbours, so five of its eight shares are lost.
func TestSpreadLosesVirionsOffTheGrid(t *testing.T) {
	s := spreadGrid(5, 5, 0, 0, 800_000, 0.8)
	EventVirionsToNeighbouringCells(s)
	if got := freeVirions(s); got < 399_000 || got > 401_000 {
		t.Errorf("the grid holds %d virions, want about 400000: five shares are lost", got)
	}
	if got := s.Cells[s.Index(0, 0)].FreeVirions; got < 159_000 || got > 161_000 {
		t.Errorf("the corner kept %d virions, want about 160000: it loses every share", got)
	}
}

// A one-cell grid has no neighbours at all, so everything that moves is lost.
func TestSpreadOneCellGrid(t *testing.T) {
	s := spreadGrid(1, 1, 0, 0, 1000, 1)
	EventVirionsToNeighbouringCells(s)
	if got := s.Cells[0].FreeVirions; got != 0 {
		t.Errorf("the only cell has %d virions, want 0", got)
	}
}

func TestSpreadNothingMovesAtZero(t *testing.T) {
	s := spreadGrid(3, 3, 1, 1, 1000, 0)
	EventVirionsToNeighbouringCells(s)
	if got := s.Cells[s.Index(1, 1)].FreeVirions; got != 1000 {
		t.Errorf("the source has %d virions, want 1000", got)
	}
	if got := freeVirions(s); got != 1000 {
		t.Errorf("the grid holds %d virions, want 1000", got)
	}
}

// Virions that arrive in a cell must not move on in the same event.
func TestSpreadMovesOnlyOnce(t *testing.T) {
	s := spreadGrid(3, 3, 0, 0, 800_000, 1)
	EventVirionsToNeighbouringCells(s)
	// Everything leaves (0,0); its three neighbours each get an eighth, and
	// nothing they received may travel on to the cells beyond them.
	if got := s.Cells[s.Index(2, 2)].FreeVirions; got != 0 {
		t.Errorf("the far corner got %d virions in one event, want 0", got)
	}
	if got := s.Cells[s.Index(0, 1)].FreeVirions; got < 99_000 || got > 101_000 {
		t.Errorf("a neighbour has %d virions, want about 100000", got)
	}
}

// Spreading is about free virions and leaves those inside animals alone.
func TestSpreadLeavesAnimalsAlone(t *testing.T) {
	s := spreadGrid(3, 3, 1, 1, 1000, 0.5)
	s.Cells[s.Index(1, 1)].Animals = []Animal{{Virions: 5000}}
	EventVirionsToNeighbouringCells(s)
	if got := s.Cells[s.Index(1, 1)].Animals[0].Virions; got != 5000 {
		t.Errorf("the animal has %d virions, want 5000", got)
	}
}

// transportGrid returns a one-row grid whose cells hold the given animals.
func transportGrid(counts []int, p TransportParams) *Simulation {
	s := &Simulation{Cells: make([]Cell, len(counts))}
	s.Parameters.Sim.Rows, s.Parameters.Sim.Cols = 1, len(counts)
	s.Parameters.Transport = p
	for i, n := range counts {
		s.Cells[i].Animals = make([]Animal, n)
	}
	return s
}

// animalCounts is the number of animals in each cell.
func animalCounts(s *Simulation) []int {
	counts := make([]int, len(s.Cells))
	for i, cell := range s.Cells {
		counts[i] = len(cell.Animals)
	}
	return counts
}

func TestTransportNothingMoves(t *testing.T) {
	for _, tt := range []struct {
		name   string
		counts []int
		p      TransportParams
	}{
		{"no risk", []int{10, 10}, TransportParams{Risk: 0, MaxAnimals: 5}},
		{"no animals may move", []int{10, 10}, TransportParams{Risk: 1, MaxAnimals: 0}},
		{"one populated cell", []int{10, 0, 0}, TransportParams{Risk: 1, MaxAnimals: 5}},
		{"one cell", []int{10}, TransportParams{Risk: 1, MaxAnimals: 5}},
	} {
		t.Run(tt.name, func(t *testing.T) {
			s := transportGrid(tt.counts, tt.p)
			EventAnimalsLongDistance(s)
			if got := animalCounts(s); !slices.Equal(got, tt.counts) {
				t.Errorf("the cells hold %v animals, want %v", got, tt.counts)
			}
		})
	}
}

// At risk 1 every populated cell sends 1 to max_animals animals, and the empty
// cells neither send nor receive.
func TestTransportMovesWithinTheLimit(t *testing.T) {
	const max = 4
	for range 100 {
		s := transportGrid([]int{20, 0, 20, 20}, TransportParams{Risk: 1, MaxAnimals: max})
		EventAnimalsLongDistance(s)
		counts := animalCounts(s)
		if total := counts[0] + counts[1] + counts[2] + counts[3]; total != 60 {
			t.Fatalf("the grid holds %d animals, want 60", total)
		}
		if counts[1] != 0 {
			t.Fatalf("the empty cell received %d animals, want 0", counts[1])
		}
		// Each cell sends 1 to max and receives at most max from each of the
		// other two.
		for i, n := range counts {
			if i == 1 {
				continue
			}
			if n < 20-max || n > 20-1+2*max {
				t.Fatalf("cell %d holds %d animals, want %d to %d", i, n, 20-max, 20-1+2*max)
			}
		}
	}
}

// A cell cannot send more animals than it has.
func TestTransportSmallCell(t *testing.T) {
	for range 100 {
		s := transportGrid([]int{1, 50}, TransportParams{Risk: 1, MaxAnimals: 20})
		EventAnimalsLongDistance(s)
		if counts := animalCounts(s); counts[0] < 0 || counts[0]+counts[1] != 51 {
			t.Fatalf("the cells hold %v animals, want 51 in all", counts)
		}
	}
}

// Moved animals carry their infection, immunity and infection clock with them.
func TestTransportCarriesInfection(t *testing.T) {
	s := transportGrid([]int{3, 3}, TransportParams{Risk: 1, MaxAnimals: 3})
	for i := range s.Cells[0].Animals {
		s.Cells[0].Animals[i] = Animal{Virions: 500, immune: 0.5, timeStepsInfected: 2}
	}
	EventAnimalsLongDistance(s)
	moved := 0
	for _, cell := range s.Cells {
		for _, a := range cell.Animals {
			if a.Virions == 0 {
				continue
			}
			if a.Virions != 500 || a.immune != 0.5 || a.timeStepsInfected != 2 {
				t.Fatalf("an animal has %+v, want 500 virions, 0.5 immune and 2 time steps", a)
			}
		}
	}
	for _, a := range s.Cells[1].Animals {
		if a.Virions == 500 {
			moved++
		}
	}
	if moved == 0 {
		t.Error("no infected animal reached the other cell")
	}
	if got := s.Analyze().AnimalViralLoad; got != 1500 {
		t.Errorf("the grid holds %d virions, want 1500", got)
	}
}

// The animals that move are drawn from the whole cell, not just its first ones.
func TestTransportChoosesAnimalsAtRandom(t *testing.T) {
	// The infected animals are all at the back of the source cell.
	const n, infected = 100, 50
	moved, movedInfected := 0, 0
	for range 200 {
		s := transportGrid([]int{n, 1}, TransportParams{Risk: 1, MaxAnimals: 10})
		for i := n - infected; i < n; i++ {
			s.Cells[0].Animals[i].Virions = 1000
		}
		EventAnimalsLongDistance(s)
		for _, a := range s.Cells[1].Animals {
			moved++
			if a.Virions > 0 {
				movedInfected++
			}
		}
	}
	// Half the cell is infected, so about half of those moved should be.
	if prop := float64(movedInfected) / float64(moved); prop < 0.4 || prop > 0.6 {
		t.Errorf("%.2f of the moved animals were infected, want about 0.5", prop)
	}
}

// Destinations must be spread over the other populated cells.
func TestTransportDestinationsAreUniform(t *testing.T) {
	const cells, events = 5, 2000
	received := make([]int, cells)
	for range events {
		s := transportGrid([]int{20, 20, 20, 20, 20}, TransportParams{Risk: 1, MaxAnimals: 1})
		counts := animalCounts(s)
		EventAnimalsLongDistance(s)
		for i, after := range animalCounts(s) {
			// Every cell sends exactly one, so anything above that arrived.
			received[i] += after - (counts[i] - 1)
		}
	}
	// Each cell receives from the four others with risk 1/4, so about 2000.
	for i, n := range received {
		if n < 1800 || n > 2200 {
			t.Errorf("cell %d received %d animals, want about %d", i, n, events)
		}
	}
}

// A cell never sends animals to itself: with two populated cells and one animal
// each, both animals must swap cells.
func TestTransportNeverSendsToItself(t *testing.T) {
	for range 100 {
		s := transportGrid([]int{1, 1}, TransportParams{Risk: 1, MaxAnimals: 1})
		s.Cells[0].Animals[0].Virions = 1000
		EventAnimalsLongDistance(s)
		if len(s.Cells[0].Animals) != 1 || len(s.Cells[1].Animals) != 1 {
			t.Fatalf("the cells hold %v animals, want one each", animalCounts(s))
		}
		if s.Cells[0].Animals[0].Virions != 0 || s.Cells[1].Animals[0].Virions != 1000 {
			t.Fatal("the animals did not swap cells")
		}
	}
}

// An animal moved into a cell must not be moved on in the same event.
func TestTransportMovesOnlyOnce(t *testing.T) {
	// Only the first cell has animals to send; the other two can only receive.
	for range 200 {
		s := transportGrid([]int{10, 10, 10}, TransportParams{Risk: 1, MaxAnimals: 10})
		for i := range s.Cells[0].Animals {
			s.Cells[0].Animals[i].Virions = 1000
		}
		EventAnimalsLongDistance(s)
		// The infected animals all started in cell 0, so they can be in at
		// most one other cell: two hops would need a second move.
		cellsWithInfected := 0
		for _, cell := range s.Cells {
			for _, a := range cell.Animals {
				if a.Virions > 0 {
					cellsWithInfected++
					break
				}
			}
		}
		if cellsWithInfected > 2 {
			t.Fatalf("infected animals are in %d cells, want at most 2", cellsWithInfected)
		}
	}
}

func TestAnimalsDieAllOrNone(t *testing.T) {
	for _, tt := range []struct {
		name           string
		p              DeathParams
		wantAlive      int
		wantFree       uint64
		wantInfected   uint64 // deaths of infected animals
		wantUninfected uint64 // deaths of the rest
	}{
		{"nobody dies", DeathParams{}, 3, 100, 0, 0},
		{"everybody dies", DeathParams{Risk: 1}, 0, 100 + 1000 + 2000, 2, 1},
		// Only the infected run the extra risk.
		{"only the infected die", DeathParams{RiskInfected: 1}, 1, 100 + 1000 + 2000, 2, 0},
	} {
		t.Run(tt.name, func(t *testing.T) {
			s := &Simulation{Cells: []Cell{{
				Animals:     []Animal{{Virions: 1000}, {immune: 1}, {Virions: 2000}},
				FreeVirions: 100,
			}}}
			s.Parameters.Death = tt.p
			EventAnimalsDie(s)
			if got := len(s.Cells[0].Animals); got != tt.wantAlive {
				t.Errorf("%d animals are alive, want %d", got, tt.wantAlive)
			}
			// The virions of the dead become free virions of their cell.
			if got := s.Cells[0].FreeVirions; got != tt.wantFree {
				t.Errorf("the cell has %d free virions, want %d", got, tt.wantFree)
			}
			if s.DeathsInfected != tt.wantInfected || s.DeathsOther != tt.wantUninfected {
				t.Errorf("%d infected and %d other animals died, want %d and %d",
					s.DeathsInfected, s.DeathsOther, tt.wantInfected, tt.wantUninfected)
			}
		})
	}
}

// The risks must be the background one, plus the extra one for the infected.
func TestAnimalsDieRisks(t *testing.T) {
	const n = 100_000
	infected := make([]Animal, n)
	for i := range infected {
		infected[i].Virions = 1000
	}
	s := &Simulation{Cells: []Cell{{Animals: infected}, {Animals: make([]Animal, n)}}}
	s.Parameters.Death = DeathParams{Risk: 0.1, RiskInfected: 0.2}
	EventAnimalsDie(s)
	// The standard errors are about 0.0015 and 0.001.
	for i, want := range []float64{0.3, 0.1} {
		if prop := 1 - float64(len(s.Cells[i].Animals))/n; prop < want-0.01 || prop > want+0.01 {
			t.Errorf("%g of the animals in cell %d died, want about %g", prop, i, want)
		}
	}
}

// The survivors keep their order, and nothing of the dead is kept.
func TestAnimalsDieKeepState(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{
		{Virions: 1000, timeStepsInfected: 3}, // infected, dies
		{immune: 1},                           // immune, lives
		{Virions: 2000, timeStepsInfected: 5}, // infected, dies
		{immune: 0.5},                         // lives
	}}}}
	s.Parameters.Death = DeathParams{RiskInfected: 1}
	EventAnimalsDie(s)
	want := []Animal{{immune: 1}, {immune: 0.5}}
	if got := s.Cells[0].Animals; !slices.Equal(got, want) {
		t.Errorf("the survivors are %+v, want %+v", got, want)
	}
}

// The counts are of every death of the simulation so far, over all its cells.
func TestAnimalsDieCountsAccumulate(t *testing.T) {
	const n = 1000
	infected := make([]Animal, n)
	for i := range infected {
		infected[i].Virions = 1000
	}
	s := &Simulation{Cells: []Cell{{Animals: infected}, {Animals: make([]Animal, n)}}}
	s.Parameters.Death = DeathParams{Risk: 0.2, RiskInfected: 0.8}
	var alive int
	for range 3 { // about half the uninfected animals survive three rounds
		EventAnimalsDie(s)
		alive = len(s.Cells[0].Animals) + len(s.Cells[1].Animals)
		if got := s.DeathsInfected + s.DeathsOther; got != uint64(2*n-alive) {
			t.Fatalf("%d deaths counted with %d of %d animals left", got, alive, 2*n)
		}
	}
	// Every infected animal runs a risk of 1, so all of them died at once.
	if s.DeathsInfected != n {
		t.Errorf("%d infected animals died, want all %d", s.DeathsInfected, n)
	}
	if s.DeathsOther == 0 || s.DeathsOther == n {
		t.Errorf("%d uninfected animals died, want some but not all", s.DeathsOther)
	}
}

// Deaths in one cell must not touch another.
func TestAnimalsDieCellByCell(t *testing.T) {
	s := &Simulation{Cells: []Cell{
		{Animals: []Animal{{Virions: 1000}}},
		{Animals: []Animal{{}}, FreeVirions: 50},
	}}
	s.Parameters.Death = DeathParams{RiskInfected: 1}
	EventAnimalsDie(s)
	if got := len(s.Cells[0].Animals); got != 0 {
		t.Errorf("the infected cell has %d animals, want 0", got)
	}
	if got := s.Cells[0].FreeVirions; got != 1000 {
		t.Errorf("the infected cell has %d free virions, want 1000", got)
	}
	if got := len(s.Cells[1].Animals); got != 1 {
		t.Errorf("the other cell has %d animals, want 1", got)
	}
	if got := s.Cells[1].FreeVirions; got != 50 {
		t.Errorf("the other cell has %d free virions, want 50", got)
	}
}

func TestAnimalsBirthNoneOrAll(t *testing.T) {
	for _, tt := range []struct {
		name string
		risk float64
		want int
	}{
		{"no births", 0, 3},
		{"every animal gives birth", 1, 6},
	} {
		t.Run(tt.name, func(t *testing.T) {
			s := &Simulation{Cells: []Cell{
				{Animals: []Animal{{Virions: 1000}, {immune: 1}, {}}},
				{}, // empty, and must stay empty
			}}
			s.Parameters.Birth = BirthParams{Risk: tt.risk}
			EventAnimalsBirth(s)
			if got := len(s.Cells[0].Animals); got != tt.want {
				t.Errorf("the cell has %d animals, want %d", got, tt.want)
			}
			if got := len(s.Cells[1].Animals); got != 0 {
				t.Errorf("the empty cell has %d animals, want 0", got)
			}
		})
	}
}

// The young are born uninfected, susceptible and with no infection clock, from
// infected and immune dams alike.
func TestAnimalsBirthYoungAreSusceptible(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{
		{Virions: 1000, timeStepsInfected: 4},
		{immune: 1},
	}}}}
	s.Parameters.Birth = BirthParams{Risk: 1}
	EventAnimalsBirth(s)
	young := s.Cells[0].Animals[2:]
	// born is the iteration plus one, so a calf born on iteration 0 holds 1.
	if want := []Animal{{born: 1}, {born: 1}}; !slices.Equal(young, want) {
		t.Errorf("the young are %+v, want %+v", young, want)
	}
	// The dams are unchanged, and still at the front.
	if a := s.Cells[0].Animals[0]; a.Virions != 1000 || a.timeStepsInfected != 4 {
		t.Errorf("the infected dam is %+v, want it unchanged", a)
	}
	if a := s.Cells[0].Animals[1]; a.immune != 1 {
		t.Errorf("the immune dam is %+v, want it unchanged", a)
	}
}

func TestAnimalsBirthRisk(t *testing.T) {
	const n = 100_000
	s := &Simulation{Cells: []Cell{{Animals: make([]Animal, n)}}}
	s.Parameters.Birth = BirthParams{Risk: 0.1}
	EventAnimalsBirth(s)
	// The count is drawn once for the cell, so with no sd it is exact but for
	// the rounding.
	if prop := float64(len(s.Cells[0].Animals)-n) / n; prop < 0.09 || prop > 0.11 {
		t.Errorf("%g of the animals gave birth, want about 0.1", prop)
	}
}

// At risk 1 a herd exactly doubles: the young may not breed in the same event.
func TestAnimalsBirthYoungDoNotBreed(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: make([]Animal, 50)}}}
	s.Parameters.Birth = BirthParams{Risk: 1}
	for i := range 5 {
		EventAnimalsBirth(s)
		if want := 50 << (i + 1); len(s.Cells[0].Animals) != want {
			t.Fatalf("after event %d the cell has %d animals, want %d",
				i+1, len(s.Cells[0].Animals), want)
		}
	}
}

// waneOnce returns one animal's immunity after one waning event.
func waneOnce(immune float32, prop float64) float32 {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{immune: immune}}}}}
	s.Parameters.Wane = WaneParams{MeanProp: prop}
	EventImmunityWanes(s)
	return s.Cells[0].Animals[0].immune
}

func TestImmunityWanesByProportion(t *testing.T) {
	for _, tt := range []struct{ immune, prop, want float64 }{
		{1, 0, 1}, // nothing wanes
		{1, 0.25, 0.75},
		{0.5, 0.25, 0.375},
		{1, 1, 0},    // a proportion of 1 clears it
		{1, 2, 0},    // and so does one over 1
		{0, 0.25, 0}, // an animal with no immunity has none to lose
	} {
		// Immunity is a float32, so about seven digits is all it can hold.
		if got := waneOnce(float32(tt.immune), tt.prop); math.Abs(float64(got)-tt.want) > 1e-6 {
			t.Errorf("immunity %g waning by %g gave %g, want %g",
				tt.immune, tt.prop, got, tt.want)
		}
	}
}

// Immunity decays exponentially and stays in [0, 1].
func TestImmunityWanesExponentially(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{immune: 1}, {immune: 1, Virions: 500}}}}}
	// The large sd makes some draws exceed 1, which must not take it below 0.
	s.Parameters.Wane = WaneParams{MeanProp: 0.1, SdProp: 0.5}
	previous := float32(1)
	for i := range 50 {
		EventImmunityWanes(s)
		got := s.Cells[0].Animals[0].immune
		if got < 0 || got > 1 {
			t.Fatalf("after event %d immunity is %g, want it within [0, 1]", i+1, got)
		}
		if got > previous {
			t.Fatalf("after event %d immunity rose from %g to %g", i+1, previous, got)
		}
		previous = got
	}
	if previous == 1 {
		t.Error("immunity did not wane at all")
	}
	// An infected animal's immunity wanes too.
	if got := s.Cells[0].Animals[1].immune; got == 1 {
		t.Error("the infected animal's immunity did not wane")
	}
}

// With no variation the decay is exactly (1 - mean_prop) per time step.
func TestImmunityWanesAtTheRightRate(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{immune: 1}}}}}
	s.Parameters.Wane = WaneParams{MeanProp: 0.1}
	for i := range 50 {
		EventImmunityWanes(s)
		want := math.Pow(0.9, float64(i+1))
		if got := s.Cells[0].Animals[0].immune; math.Abs(float64(got)-want) > 1e-6 {
			t.Fatalf("after event %d immunity is %g, want %g", i+1, got, want)
		}
	}
}

// The proportion is drawn once per cell, so a cell's animals stay together
// while different cells drift apart.
func TestImmunityWanesByCell(t *testing.T) {
	const cells, perCell = 20, 50
	s := &Simulation{Cells: make([]Cell, cells)}
	for c := range s.Cells {
		s.Cells[c].Animals = make([]Animal, perCell)
		for i := range s.Cells[c].Animals {
			s.Cells[c].Animals[i].immune = 1
		}
	}
	s.Parameters.Wane = WaneParams{MeanProp: 0.1, SdProp: 0.03}
	EventImmunityWanes(s)
	seen := make(map[float32]bool, cells)
	for c := range s.Cells {
		first := s.Cells[c].Animals[0].immune
		for i, animal := range s.Cells[c].Animals {
			if animal.immune != first {
				t.Fatalf("cell %d animal %d has immunity %g, want %g like the rest of its cell",
					c, i, animal.immune, first)
			}
		}
		seen[first] = true
	}
	// Twenty draws from a lognormal are not going to agree, so anything much
	// below twenty distinct values means the draw is not per cell.
	if len(seen) < cells-1 {
		t.Errorf("%d cells waned by %d different proportions, want about %d",
			cells, len(seen), cells)
	}
}

// Once immunity has waned, the animal can be infected again.
func TestWaningRestoresSusceptibility(t *testing.T) {
	const n = 1000
	animals := make([]Animal, n)
	for i := range animals {
		animals[i].immune = 1
	}
	s := &Simulation{Cells: []Cell{{Animals: animals, FreeVirions: 1_000_000}}}
	s.Parameters.Infect = InfectParams{K: 0, MeanVirions: 1000} // risk 1 without immunity
	s.Parameters.Wane = WaneParams{MeanProp: 0.5}
	EventVirionsIntoAnimals(s)
	if got := s.Analyze().AnimalsInfected; got != 0 {
		t.Fatalf("%d immune animals were infected, want 0", got)
	}
	// Immunity halves each time. It never quite reaches 0, so it needs enough
	// halvings that no animal of the thousand escapes infection.
	for range 60 {
		EventImmunityWanes(s)
	}
	EventVirionsIntoAnimals(s)
	if got := s.Analyze().AnimalsInfected; got != n {
		t.Errorf("%d of %d animals with waned immunity were infected, want all", got, n)
	}
}

// vaccinateGrid returns a grid of cells with the given numbers of animals.
func vaccinateGrid(counts []int, p VaccinateParams) *Simulation {
	// These tests are about everything in a campaign but its reach, so the
	// campaign reaches every herd. The tests that are about its reach build
	// their simulation with vaccinationSim and set Coverage themselves.
	if p.Coverage == 0 {
		p.Coverage = 1
	}
	s := &Simulation{Cells: make([]Cell, len(counts)), vaccineEligible: map[int32]int{}}
	s.Parameters.Sim.Rows, s.Parameters.Sim.Cols = 1, len(counts)
	s.Parameters.Vaccinate = p
	for i, n := range counts {
		s.Cells[i].Animals = make([]Animal, n)
	}
	return s
}

// Immunity must build up in equal steps and stop at the efficacy.
func TestVaccinationBuildsUpImmunity(t *testing.T) {
	s := vaccinateGrid([]int{1}, VaccinateParams{Risk: 1, Efficacy: 1, StepsToImmunity: 4})
	for i, want := range []float64{0.25, 0.5, 0.75, 1, 1} {
		EventVaccinateAnimals(s)
		s.Parameters.Vaccinate.Risk = 0 // vaccinate once, then only build up
		if got := s.Cells[0].Animals[0].immune; math.Abs(float64(got)-want) > 1e-6 {
			t.Fatalf("after event %d immunity is %g, want %g", i+1, got, want)
		}
	}
	// The counter is back to 0 once the vaccine has taken full effect.
	if got := s.Cells[0].Animals[0].vaccinated; got != 0 {
		t.Errorf("the counter is %d, want 0 once immunity is complete", got)
	}
}

// A vaccine takes effect at once if it needs no time to build up.
func TestVaccinationWithoutDelay(t *testing.T) {
	for _, steps := range []int{0, 1} {
		s := vaccinateGrid([]int{1}, VaccinateParams{Risk: 1, Efficacy: 1, StepsToImmunity: steps})
		EventVaccinateAnimals(s)
		if got := s.Cells[0].Animals[0].immune; got != 1 {
			t.Errorf("with %d steps to immunity the animal's immunity is %g, want 1", steps, got)
		}
	}
}

// Vaccination never lowers the immunity an animal already has.
func TestVaccinationDoesNotLowerImmunity(t *testing.T) {
	s := vaccinateGrid([]int{2}, VaccinateParams{Risk: 1, Efficacy: 1, StepsToImmunity: 10})
	s.Cells[0].Animals[0].immune = 1 // recovered, so already fully protected
	EventVaccinateAnimals(s)
	if got := s.Cells[0].Animals[0].immune; got != 1 {
		t.Errorf("the recovered animal's immunity is %g, want 1", got)
	}
	if got := s.Cells[0].Animals[1].immune; math.Abs(float64(got)-0.1) > 1e-6 {
		t.Errorf("the other animal's immunity is %g, want 0.1", got)
	}
}

// Whole cells are vaccinated, and empty cells are left alone.
func TestVaccinationTakesWholeCells(t *testing.T) {
	s := vaccinateGrid([]int{5, 0, 5}, VaccinateParams{Risk: 1, Efficacy: 1, StepsToImmunity: 1})
	EventVaccinateAnimals(s)
	for c, cell := range s.Cells {
		for i, a := range cell.Animals {
			if a.immune != 1 {
				t.Errorf("animal %d of cell %d has immunity %g, want 1", i, c, a.immune)
			}
		}
	}
	if len(s.Cells[1].Animals) != 0 {
		t.Error("the empty cell gained animals")
	}
}

func TestVaccinationStartIteration(t *testing.T) {
	s := vaccinateGrid([]int{10}, VaccinateParams{Risk: 1, Efficacy: 1, StepsToImmunity: 1,
		StartIteration: 3, StartPrevalence: 2}) // 2 means no prevalence trigger
	for s.Iteration = range 3 {
		EventVaccinateAnimals(s)
		if s.Vaccinating || s.Cells[0].Animals[0].immune != 0 {
			t.Fatalf("iteration %d vaccinated, want none before iteration 3", s.Iteration)
		}
	}
	s.Iteration = 3
	EventVaccinateAnimals(s)
	if !s.Vaccinating || s.Cells[0].Animals[0].immune != 1 {
		t.Error("iteration 3 did not vaccinate")
	}
}

func TestVaccinationStartPrevalence(t *testing.T) {
	s := vaccinateGrid([]int{10}, VaccinateParams{Risk: 1, Efficacy: 1, StepsToImmunity: 1,
		StartPrevalence: 0.5}) // start_iteration 0 means no scheduled start
	EventVaccinateAnimals(s)
	if s.Vaccinating {
		t.Fatal("vaccination started with no animal infected")
	}
	for i := range 4 { // 40% infected, still below the threshold
		s.Cells[0].Animals[i].Virions = 1000
	}
	EventVaccinateAnimals(s)
	if s.Vaccinating {
		t.Fatal("vaccination started at 40% prevalence, want it at 50%")
	}
	s.Cells[0].Animals[4].Virions = 1000
	EventVaccinateAnimals(s)
	if !s.Vaccinating {
		t.Fatal("vaccination did not start at 50% prevalence")
	}
	// Once started it latches on, even though prevalence falls back to 0.
	for i := range s.Cells[0].Animals {
		s.Cells[0].Animals[i] = Animal{}
	}
	EventVaccinateAnimals(s)
	if !s.Vaccinating || s.Cells[0].Animals[0].immune != 1 {
		t.Error("vaccination stopped when prevalence fell")
	}
}

// Either trigger on its own is enough to start a campaign, and with both of
// them switched off no campaign ever starts.
func TestVaccinationStartsOnEitherTrigger(t *testing.T) {
	for _, tc := range []struct {
		name  string
		p     VaccinateParams
		start bool
	}{
		{"the iteration alone", VaccinateParams{StartIteration: 2, StartPrevalence: 2}, true},
		{"the prevalence alone", VaccinateParams{StartPrevalence: 0.1}, true},
		{"whichever comes first", VaccinateParams{StartIteration: 2, StartPrevalence: 0.9}, true},
		{"neither", VaccinateParams{StartPrevalence: 2}, false},
	} {
		tc.p.Risk, tc.p.Efficacy, tc.p.StepsToImmunity = 1, 1, 1
		s := vaccinateGrid([]int{10}, tc.p)
		s.Cells[0].Animals[0].Virions = 1000 // 10% infected, short of 0.9
		s.Iteration = 2                      // and far enough on for iteration 2
		EventVaccinateAnimals(s)
		if s.Vaccinating != tc.start {
			t.Errorf("with %s vaccination started: %t, want %t", tc.name, s.Vaccinating, tc.start)
		}
	}
}

// An animal keeps building immunity even if the campaign's conditions lapse.
func TestVaccinationBuildsUpAfterStarting(t *testing.T) {
	s := vaccinateGrid([]int{1}, VaccinateParams{Risk: 1, Efficacy: 1, StepsToImmunity: 4})
	EventVaccinateAnimals(s)
	s.Parameters.Vaccinate.Risk = 0 // no more cells are chosen
	for range 3 {
		EventVaccinateAnimals(s)
	}
	if got := s.Cells[0].Animals[0].immune; got != 1 {
		t.Errorf("immunity is %g, want 1: the build-up must continue", got)
	}
}

// Vaccination and waning work on the same immunity, so a vaccine protects
// against infection exactly as recovering does.
func TestVaccinatedAnimalsResistInfection(t *testing.T) {
	const n = 1000
	s := vaccinateGrid([]int{n}, VaccinateParams{Risk: 1, Efficacy: 1, StepsToImmunity: 1})
	s.Parameters.Infect = InfectParams{K: 0, MeanVirions: 1000} // risk 1 without immunity
	s.Cells[0].FreeVirions = 1_000_000
	EventVaccinateAnimals(s)
	EventVirionsIntoAnimals(s)
	if got := s.Analyze().AnimalsInfected; got != 0 {
		t.Errorf("%d vaccinated animals were infected, want 0", got)
	}
	s.Parameters.Wane = WaneParams{MeanProp: 0.5}
	for range 60 { // enough halvings that immunity cannot protect any of them
		EventImmunityWanes(s)
	}
	EventVirionsIntoAnimals(s)
	if got := s.Analyze().AnimalsInfected; got != n {
		t.Errorf("%d of %d animals infected once the vaccine wore off, want all", got, n)
	}
}

func TestNoFreeVirionsNoInfections(t *testing.T) {
	s := &Simulation{Cells: []Cell{
		{Animals: make([]Animal, 1000)},
		{FreeVirions: 1_000_000}, // must not reach the other cell
	}}
	s.Parameters.Infect = InfectParams{K: 0, MeanVirions: 1000}
	EventVirionsIntoAnimals(s)
	if n := s.Analyze().AnimalsInfected; n != 0 {
		t.Errorf("%d animals infected, want 0", n)
	}
}

func TestInfection(t *testing.T) {
	animals := make([]Animal, 100)
	animals[3].Virions = 42
	s := &Simulation{Cells: []Cell{{Animals: animals, FreeVirions: 10}}}
	// With K 0 the risk is 1.
	s.Parameters.Infect = InfectParams{K: 0, MeanVirions: 1000.5}
	EventVirionsIntoAnimals(s)
	for i, a := range s.Cells[0].Animals {
		want := uint32(1000)
		if i == 3 {
			want = 42 // already infected, so unchanged
		}
		if a.Virions != want {
			t.Errorf("animal %d has %d virions, want %d", i, a.Virions, want)
		}
	}
}

func TestInfectionRisk(t *testing.T) {
	const n = 100_000
	s := &Simulation{Cells: []Cell{{Animals: make([]Animal, n), FreeVirions: 1000}}}
	s.Parameters.Infect = InfectParams{K: 3000, MeanVirions: 1000}
	EventVirionsIntoAnimals(s)
	// The risk is 1000/(1000+3000); the standard error is about 0.0014.
	prop := float64(s.Analyze().AnimalsInfected) / n
	if prop < 0.24 || prop > 0.26 {
		t.Errorf("proportion infected is %g, want about 0.25", prop)
	}
}

// TestAnimalsBirthMaternalImmunity checks that a calf is born with its share
// of the mean immunity of the cell it is born into.
func TestAnimalsBirthMaternalImmunity(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{
		{immune: 1}, {immune: 0.5}, {}, // a mean of 0.5
	}}}}
	s.Parameters.Birth = BirthParams{Risk: 1, MaternalImmunity: 0.8}
	EventAnimalsBirth(s)
	young := s.Cells[0].Animals[3:]
	if len(young) != 3 {
		t.Fatalf("%d calves were born, want 3", len(young))
	}
	for i, calf := range young {
		// 0.8 of the mean of 0.5, and the dams' own immunity is untouched.
		if want := float32(0.4); calf != (Animal{immune: want, born: 1}) {
			t.Errorf("calf %d is %+v, want immunity %g and nothing else", i, calf, want)
		}
	}
	if a := s.Cells[0].Animals[0]; a.immune != 1 {
		t.Errorf("the first dam is %+v, want her immunity unchanged", a)
	}
}

// TestAnimalsBirthMaternalImmunityExcludesCalves checks that the mean is of
// the herd as it was, so the calves of one time step do not lower each
// other's share of it.
func TestAnimalsBirthMaternalImmunityExcludesCalves(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: []Animal{{immune: 1}, {immune: 1}}}}}
	s.Parameters.Birth = BirthParams{Risk: 1, MaternalImmunity: 1}
	EventAnimalsBirth(s)
	for i, animal := range s.Cells[0].Animals {
		if animal.immune != 1 {
			t.Errorf("animal %d has immunity %g, want 1", i, animal.immune)
		}
	}
}

// TestAnimalsBirthSdRiskSpreads checks that birth.sd_risk varies the number
// born between cells, and that the mean stays where birth.risk puts it.
func TestAnimalsBirthSdRiskSpreads(t *testing.T) {
	const cells, animals = 2_000, 100
	s := &Simulation{Cells: make([]Cell, cells)}
	for i := range s.Cells {
		s.Cells[i].Animals = make([]Animal, animals)
	}
	s.Parameters.Birth = BirthParams{Risk: 0.1, SdRisk: 0.05}
	EventAnimalsBirth(s)
	born, counts := 0, map[int]int{}
	for _, cell := range s.Cells {
		counts[len(cell.Animals)-animals]++
		born += len(cell.Animals) - animals
	}
	if len(counts) < 3 {
		t.Errorf("the cells gave birth %v, want a spread of counts", counts)
	}
	// The standard error of the mean is about 0.0001.
	if prop := float64(born) / (cells * animals); prop < 0.095 || prop > 0.105 {
		t.Errorf("%g of the animals gave birth, want about 0.1", prop)
	}
}

// vaccinationSim is a simulation of cells each holding one animal, ready for
// a campaign that has already started.
func vaccinationSim(cells int, p VaccinateParams) *Simulation {
	s := &Simulation{Cells: make([]Cell, cells), Vaccinating: true,
		vaccineEligible: map[int32]int{}, vaccineSalt: rand.Uint64()}
	s.Parameters.Sim.Rows, s.Parameters.Sim.Cols = 1, cells
	s.Parameters.Vaccinate = p
	for i := range s.Cells {
		s.Cells[i].Animals = []Animal{{}}
	}
	return s
}

// vaccinated counts the cells holding an animal with any immunity.
func vaccinated(s *Simulation) int {
	n := 0
	for i := range s.Cells {
		if s.Cells[i].Animals[0].immune > 0 {
			n++
		}
	}
	return n
}

// vaccinate.coverage leaves herds out of the campaign for good, so running
// for long enough does not eventually reach them.
func TestVaccinateCoverage(t *testing.T) {
	const cells = 4000
	for _, coverage := range []float64{0, 0.25, 0.75, 1} {
		s := vaccinationSim(cells, VaccinateParams{
			Risk: 1, Efficacy: 1, StepsToImmunity: 1, Coverage: coverage,
		})
		for range 50 {
			EventVaccinateAnimals(s)
			s.Iteration++
		}
		got := float64(vaccinated(s)) / cells
		if got < coverage-0.05 || got > coverage+0.05 {
			t.Errorf("coverage %.2f vaccinated %.3f of the herds", coverage, got)
		}
	}
}

// The herds coverage leaves out are the same ones every round, so a herd that
// is missed once is missed for the whole run.
func TestVaccinateCoverageExcludesPermanently(t *testing.T) {
	const cells = 2000
	s := vaccinationSim(cells, VaccinateParams{
		Risk: 1, Efficacy: 1, StepsToImmunity: 1, Coverage: 0.5,
	})
	EventVaccinateAnimals(s)
	first := map[int]bool{}
	for i := range s.Cells {
		if s.Cells[i].Animals[0].immune > 0 {
			first[i] = true
		}
	}
	// Clear the immunity and run many more rounds. A herd left out stays out.
	for i := range s.Cells {
		s.Cells[i].Animals[0] = Animal{}
	}
	for range 30 {
		s.Iteration++
		EventVaccinateAnimals(s)
	}
	for i := range s.Cells {
		if got := s.Cells[i].Animals[0].immune > 0; got != first[i] {
			t.Fatalf("cell %d was vaccinated %v in the first round and %v later", i, first[i], got)
		}
	}
}

// vaccinate.interval_steps keeps a campaign from coming round again too soon.
func TestVaccinateInterval(t *testing.T) {
	const cells, interval = 500, 40
	for _, tt := range []struct {
		name     string
		interval float64
		want     int // rounds a herd gets in 200 steps
	}{
		{"no interval", 0, 200},
		// Rounds fall on iterations 0, 40, 80, 120 and 160; the next would be
		// on 200, which is past the end.
		{"forty steps", interval, 200 / interval},
	} {
		t.Run(tt.name, func(t *testing.T) {
			s := vaccinationSim(cells, VaccinateParams{
				Risk: 1, Efficacy: 1, StepsToImmunity: 1, Coverage: 1,
				IntervalSteps: tt.interval,
			})
			rounds := 0
			for range 200 {
				// A round is visible as the cell's animal being built up from
				// nothing again, so clear it and see if it comes back.
				s.Cells[0].Animals[0] = Animal{}
				EventVaccinateAnimals(s)
				if s.Cells[0].Animals[0].immune > 0 {
					rounds++
				}
				s.Iteration++
			}
			if rounds != tt.want {
				t.Errorf("a herd was vaccinated %d times in 200 steps, want %d", rounds, tt.want)
			}
		})
	}
}

// The interval is drawn per herd per round, so herds do not fall into step.
func TestVaccinateIntervalIsDrawn(t *testing.T) {
	const cells = 2000
	s := vaccinationSim(cells, VaccinateParams{
		Risk: 1, Efficacy: 1, StepsToImmunity: 1, Coverage: 1,
		IntervalSteps: 100, SdIntervalSteps: 25,
	})
	EventVaccinateAnimals(s)
	if len(s.vaccineEligible) != cells {
		t.Fatalf("%d herds have an eligibility date, want %d", len(s.vaccineEligible), cells)
	}
	seen := map[int]bool{}
	for _, due := range s.vaccineEligible {
		seen[due] = true
	}
	if len(seen) < 20 {
		t.Errorf("only %d distinct intervals were drawn over %d herds", len(seen), cells)
	}
}

// With the interval off nothing is recorded, so the map stays empty however
// long a campaign runs.
func TestVaccinateWithoutIntervalStoresNothing(t *testing.T) {
	s := vaccinationSim(100, VaccinateParams{
		Risk: 1, Efficacy: 1, StepsToImmunity: 1, Coverage: 1,
	})
	for range 20 {
		EventVaccinateAnimals(s)
		s.Iteration++
	}
	if len(s.vaccineEligible) != 0 {
		t.Errorf("%d herds have an eligibility date, want none", len(s.vaccineEligible))
	}
}

// vaccinate.efficacy is the proportion of animals a vaccination protects, not
// the immunity each of them reaches. An animal it protects ends up completely
// immune; the rest are left exactly as they were.
func TestVaccinateEfficacyIsAllOrNothing(t *testing.T) {
	const animals = 5000
	for _, efficacy := range []float64{0, 0.25, 0.63, 1} {
		s := vaccinateGrid([]int{animals}, VaccinateParams{
			Risk: 1, Efficacy: efficacy, StepsToImmunity: 1, Coverage: 1,
		})
		EventVaccinateAnimals(s)
		protected := 0
		for _, animal := range s.Cells[0].Animals {
			switch animal.immune {
			case 1:
				protected++
			case 0: // the dose did not take, and nothing about it changed
			default:
				t.Fatalf("an animal's immunity is %g, want 0 or 1", animal.immune)
			}
		}
		if got := float64(protected) / animals; math.Abs(got-efficacy) > 0.03 {
			t.Errorf("efficacy %.2f protected %.3f of the animals", efficacy, got)
		}
	}
}

// A dose that does not take leaves an animal building up immunity from an
// earlier one alone, rather than stopping it part way.
func TestVaccinateFailedDoseChangesNothing(t *testing.T) {
	s := vaccinateGrid([]int{1}, VaccinateParams{
		Risk: 1, Efficacy: 1, StepsToImmunity: 10, Coverage: 1,
	})
	EventVaccinateAnimals(s) // immunity 0.1, still building
	before := s.Cells[0].Animals[0]
	s.Parameters.Vaccinate.Efficacy = 0 // every later dose fails
	for range 5 {
		EventVaccinateAnimals(s)
	}
	if got := s.Cells[0].Animals[0].immune; got <= before.immune {
		t.Errorf("immunity is %g after five failed doses, want it still building from %g",
			got, before.immune)
	}
}

// An animal protected by a vaccination is immune for as long as waning takes
// to carry it back under infect.immune_threshold, and is susceptible on
// either side of that.
func TestVaccinateProtectionLastsUntilImmunityWanes(t *testing.T) {
	s := vaccinateGrid([]int{1}, VaccinateParams{
		Risk: 1, Efficacy: 1, StepsToImmunity: 7, Coverage: 1,
	})
	s.Parameters.Wane.MeanProp = 0.0013
	s.Parameters.Infect.ImmuneThreshold = 0.8
	protected := func() bool {
		return float64(s.Cells[0].Animals[0].immune) >= s.Parameters.Infect.ImmuneThreshold
	}
	first, last := -1, -1
	for day := range 400 {
		EventVaccinateAnimals(s)
		s.Parameters.Vaccinate.Risk = 0 // vaccinate once, then only wane
		EventImmunityWanes(s)
		if protected() {
			if first < 0 {
				first = day
			}
			last = day
		}
	}
	if first < 3 || first > 8 {
		t.Errorf("protection began on day %d, want it during the build-up", first)
	}
	// 1 wanes to 0.8 in ln(0.8)/ln(0.9987) days, about 172, after the build-up.
	if last < 165 || last > 190 {
		t.Errorf("protection ended on day %d, want about 179", last)
	}
}

// A calf records the iteration it was born on; an animal the simulation
// started with has no age at all.
func TestBirthRecordsAge(t *testing.T) {
	s := &Simulation{Cells: []Cell{{Animals: make([]Animal, 200)}}}
	s.Parameters.Sim.Rows, s.Parameters.Sim.Cols = 1, 1
	s.Parameters.Birth.Risk = 1 // every animal calves, so the cell doubles
	s.Iteration = 40
	EventAnimalsBirth(s)
	founders, calves := 0, 0
	for _, animal := range s.Cells[0].Animals {
		switch animal.age(s.Iteration) {
		case -1:
			founders++
		case 0:
			calves++
		default:
			t.Fatalf("an animal is %d steps old, want -1 or 0", animal.age(s.Iteration))
		}
	}
	if founders != 200 || calves != 200 {
		t.Errorf("%d founders and %d calves, want 200 of each", founders, calves)
	}
	// A calf born on iteration 40 is 10 steps old on iteration 50.
	if got := s.Cells[0].Animals[200].age(50); got != 10 {
		t.Errorf("the calf is %d steps old on iteration 50, want 10", got)
	}
}

// A calf is vaccinated the day it reaches vaccinate.calf_steps, and on no
// other day.
func TestVaccinateCalvesAtTheirAge(t *testing.T) {
	const calfSteps = 120
	s := vaccinateGrid([]int{5}, VaccinateParams{
		Risk: 0, Efficacy: 1, StepsToImmunity: 1, Coverage: 1, CalfSteps: calfSteps,
	})
	s.Vaccinating = true
	s.Iteration = 500
	// Calves of five different ages, one of them exactly of age.
	for i, age := range []int{0, calfSteps - 1, calfSteps, calfSteps + 1, 400} {
		s.Cells[0].Animals[i].born = int32(s.Iteration - age + 1)
	}
	EventVaccinateAnimals(s)
	for i, want := range []bool{false, false, true, false, false} {
		if got := s.Cells[0].Animals[i].immune > 0; got != want {
			t.Errorf("the calf of age %d was vaccinated %v, want %v",
				s.Iteration-int(s.Cells[0].Animals[i].born-1), got, want)
		}
	}
	// An animal the simulation started with is never a calf.
	s2 := vaccinateGrid([]int{100}, VaccinateParams{
		Risk: 0, Efficacy: 1, StepsToImmunity: 1, Coverage: 1, CalfSteps: calfSteps,
	})
	s2.Vaccinating = true
	for s2.Iteration = range 300 {
		EventVaccinateAnimals(s2)
	}
	for _, animal := range s2.Cells[0].Animals {
		if animal.immune > 0 {
			t.Fatal("an animal the simulation started with was vaccinated as a calf")
		}
	}
}

// Calf vaccination waits for the campaign, keeps to the herds coverage
// reaches, and does nothing at all when calf_steps is 0.
func TestVaccinateCalvesFollowTheCampaign(t *testing.T) {
	newborn := func(s *Simulation) {
		for c := range s.Cells {
			for i := range s.Cells[c].Animals {
				s.Cells[c].Animals[i].born = int32(s.Iteration + 1)
			}
		}
	}
	t.Run("not before the campaign starts", func(t *testing.T) {
		s := vaccinateGrid([]int{50}, VaccinateParams{
			Risk: 0, Efficacy: 1, StepsToImmunity: 1, Coverage: 1, CalfSteps: 10,
			StartPrevalence: 2, // and start_iteration 0, so no campaign ever
		})
		newborn(s)
		for s.Iteration = range 20 {
			EventVaccinateAnimals(s)
		}
		if vaccinated(s) != 0 {
			t.Error("calves were vaccinated with no campaign running")
		}
	})
	t.Run("only in the herds coverage reaches", func(t *testing.T) {
		const cells = 3000
		s := vaccinationSim(cells, VaccinateParams{
			Risk: 0, Efficacy: 1, StepsToImmunity: 1, Coverage: 0.5, CalfSteps: 10,
		})
		newborn(s)
		for s.Iteration = range 20 {
			EventVaccinateAnimals(s)
		}
		if got := float64(vaccinated(s)) / cells; got < 0.45 || got > 0.55 {
			t.Errorf("%.3f of the calves were vaccinated, want about 0.5", got)
		}
	})
	t.Run("off when calf_steps is 0", func(t *testing.T) {
		s := vaccinateGrid([]int{50}, VaccinateParams{
			Risk: 0, Efficacy: 1, StepsToImmunity: 1, Coverage: 1, CalfSteps: 0,
		})
		s.Vaccinating = true
		newborn(s)
		for s.Iteration = range 30 {
			EventVaccinateAnimals(s)
		}
		if vaccinated(s) != 0 {
			t.Error("calves were vaccinated with calf_steps 0")
		}
	})
}

// Simulation.Infections is a running total of the animals the model has
// infected, and counts an animal again if it is reinfected.
func TestInfectionsAreCounted(t *testing.T) {
	const animals = 500
	s := &Simulation{Cells: []Cell{{Animals: make([]Animal, animals), FreeVirions: 1 << 20}}}
	s.Parameters.Sim.Rows, s.Parameters.Sim.Cols = 1, 1
	s.Parameters.Infect = InfectParams{K: 1, MeanVirions: 1000}
	EventVirionsIntoAnimals(s)
	if s.Infections != animals {
		t.Fatalf("%d infections, want %d", s.Infections, animals)
	}
	// Clearing them and infecting again counts them a second time.
	for i := range s.Cells[0].Animals {
		s.Cells[0].Animals[i] = Animal{}
	}
	EventVirionsIntoAnimals(s)
	if s.Infections != 2*animals {
		t.Errorf("%d infections after a second round, want %d", s.Infections, 2*animals)
	}
	// An animal that is already infected is not counted again.
	EventVirionsIntoAnimals(s)
	if s.Infections != 2*animals {
		t.Errorf("%d infections, want the already infected not counted again", s.Infections)
	}
}
