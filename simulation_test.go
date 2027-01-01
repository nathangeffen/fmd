package main

import (
	"bytes"
	"encoding/csv"
	"fmt"
	"math"
	"slices"
	"strconv"
	"testing"
)

func TestToVirions(t *testing.T) {
	for _, tt := range []struct {
		v    float64
		want uint64
	}{
		{0, 0}, {-5, 0}, {0.9, 0}, {1, 1}, {1234.9, 1234},
		{math.MaxUint64, math.MaxUint64}, {1e30, math.MaxUint64},
		{math.Inf(1), math.MaxUint64}, {math.Inf(-1), 0}, {math.NaN(), 0},
	} {
		if got := toVirions(tt.v); got != tt.want {
			t.Errorf("toVirions(%g) = %d, want %d", tt.v, got, tt.want)
		}
	}
}

func TestRoundRandomly(t *testing.T) {
	const n = 100_000
	var sum uint64
	for range n {
		v := roundRandomly(3.7)
		if v != 3 && v != 4 {
			t.Fatalf("roundRandomly(3.7) = %d, want 3 or 4", v)
		}
		sum += v
	}
	// The standard error is about 0.0015.
	if mean := float64(sum) / n; math.Abs(mean-3.7) > 0.015 {
		t.Errorf("the average of roundRandomly(3.7) is %g", mean)
	}
	for range 100 {
		if v := roundRandomly(5); v != 5 {
			t.Fatalf("roundRandomly(5) = %d", v)
		}
	}
}

func TestRunOrder(t *testing.T) {
	var got []string
	record := func(name string) Event {
		return func(s *Simulation) { got = append(got, name+strconv.Itoa(s.Iteration)) }
	}
	s := &Simulation{}
	s.Parameters.Sim.Iterations = 2
	s.Parameters.Before = []Event{record("before")}
	s.Parameters.During = []Event{record("first"), record("second")}
	s.Parameters.After = []Event{record("after")}
	s.Run()
	want := []string{"before0", "first1", "second1", "first2", "second2", "after2"}
	if !slices.Equal(got, want) {
		t.Errorf("got %v, want %v", got, want)
	}
}

// TestSimulate runs a small simulation from its configuration to its CSV rows.
func TestSimulate(t *testing.T) {
	// The default events include deaths and births. Both are switched off, so
	// that the number of animals stays where the initial population puts it.
	c := mustRead(t, `sim.rows 2
sim.cols 3
sim.iterations 5
leak.mean_prop 0.05 0.2 uniform
death.risk 0
death.risk_infected 0
birth.risk 0
init.cell 0,0,10,2,1000,0.5
init.cell 1,2,20,0,0,0
`)
	p := new(Parameters)
	if err := p.Load(c); err != nil {
		t.Fatal(err)
	}
	rows, err := csv.NewReader(bytes.NewReader(simulate(c, job{sample: 3, run: 4, parameters: p}))).ReadAll()
	if err != nil {
		t.Fatal(err)
	}
	if len(rows) != 6 { // one before the first iteration and one in each
		t.Fatalf("got %d rows, want 6", len(rows))
	}
	for i, row := range rows {
		if len(row) != len(outputFields)+1 { // and leak.mean_prop
			t.Fatalf("row %d has %d fields, want %d", i, len(row), len(outputFields)+1)
		}
		// sample, run, iteration, animals
		if want := []string{"3", "4", strconv.Itoa(i), "30"}; !slices.Equal(row[:4], want) {
			t.Errorf("row %d starts with %v, want %v", i, row[:4], want)
		}
		if want := formatRounded(p.Leak.MeanProp); row[len(row)-1] != want {
			t.Errorf("row %d ends with %s, want %s", i, row[len(row)-1], want)
		}
	}
	// cells_infected, animals_infected
	if want := []string{"1", "2"}; !slices.Equal(rows[0][4:6], want) {
		t.Errorf("got %v infected cells and animals at the start, want %v", rows[0][4:6], want)
	}
}

// TestReportEvery checks which iterations get a row when sim.report_every
// skips some of them and EventReport is also an after event.
func TestReportEvery(t *testing.T) {
	tests := []struct {
		iterations, every int
		after             string
		want              []string // the iteration column of each row
	}{
		{10, 1, "", []string{"0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10"}},
		{10, 3, "", []string{"0", "3", "6", "9"}},                  // 10 is skipped
		{10, 3, "EventReport", []string{"0", "3", "6", "9", "10"}}, // and then written
		{9, 3, "EventReport", []string{"0", "3", "6", "9"}},        // 9 is not written twice
		{10, 20, "EventReport", []string{"0", "10"}},               // the ends only
	}
	for _, tt := range tests {
		c := mustRead(t, fmt.Sprintf(`sim.rows 2
sim.cols 2
sim.iterations %d
sim.report_every %d
sim.after_events %s
init.cell 0,0,10,1,1000,0.5
`, tt.iterations, tt.every, tt.after))
		p := new(Parameters)
		if err := p.Load(c); err != nil {
			t.Fatal(err)
		}
		rows, err := csv.NewReader(bytes.NewReader(simulate(c, job{parameters: p}))).ReadAll()
		if err != nil {
			t.Fatal(err)
		}
		var got []string
		for _, row := range rows {
			got = append(got, row[2]) // the iteration column
		}
		if !slices.Equal(got, tt.want) {
			t.Errorf("%d iterations reported every %d with after_events %q gave rows %v, want %v",
				tt.iterations, tt.every, tt.after, got, tt.want)
		}
	}
}
