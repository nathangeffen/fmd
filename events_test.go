package main

import "testing"

func TestAnalyze(t *testing.T) {
	s := &Simulation{Cells: []Cell{
		{},
		{Animals: []Animal{{Virions: 5}, {}, {Virions: 7}}, FreeVirions: 100},
		{Animals: []Animal{{}, {}}, FreeVirions: 20},
		{Animals: []Animal{{Virions: 1}}},
	}}
	want := Summary{Animals: 6, CellsInfected: 2, AnimalsInfected: 3, AnimalViralLoad: 13, FreeViralLoad: 120}
	if got := s.Analyze(); got != want {
		t.Errorf("got %+v, want %+v", got, want)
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
				totals[i] += a.Virions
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
	leak := func(prop float64) (animal, free uint64) {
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
		want := uint64(1000)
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
