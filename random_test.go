package main

import (
	"math"
	"testing"
)

// The generator cannot be seeded, so tests that depend on chance use many draws
// and tolerances of many standard errors.

func TestNewLogNormal(t *testing.T) {
	for _, tt := range []struct{ mean, sd float64 }{
		{0.1, 0.01}, {10000, 2000}, {5, 20}, {3, 0},
	} {
		l := NewLogNormal(tt.mean, tt.sd)
		// The standard formulas for the mean and sd of a lognormal.
		s2 := l.sigma * l.sigma
		mean := math.Exp(l.mu + s2/2)
		sd := mean * math.Sqrt(math.Expm1(s2))
		if math.Abs(mean-tt.mean) > 1e-9*tt.mean || math.Abs(sd-tt.sd) > 1e-9*tt.mean {
			t.Errorf("NewLogNormal(%g, %g) has mean %g and sd %g", tt.mean, tt.sd, mean, sd)
		}
	}
}

func TestNewLogNormalZeroMean(t *testing.T) {
	l := NewLogNormal(0, 5)
	for range 100 {
		if v := l.Rand(); v != 0 {
			t.Fatalf("got %g, want 0", v)
		}
	}
}

func TestLogNormalFromInterval(t *testing.T) {
	const n = 100_000
	l := LogNormalFromInterval(2, 50)
	below, above := 0, 0
	for range n {
		switch v := l.Rand(); {
		case v < 2:
			below++
		case v > 50:
			above++
		}
	}
	// 2.5% should fall on each side; the standard error is about 0.05%.
	for side, count := range map[string]int{"below": below, "above": above} {
		if prop := float64(count) / n; math.Abs(prop-0.025) > 0.005 {
			t.Errorf("%.2f%% of draws are %s the interval, want about 2.5%%", 100*prop, side)
		}
	}
}

// TestSkipperRisk checks that skipping to the next success gives the same
// proportion of successes as a draw for every trial would.
func TestSkipperRisk(t *testing.T) {
	const n = 200_000
	for _, risk := range []float64{0, 0.0008, 0.1, 0.5, 1, 2, -1} {
		s := newSkipper(risk)
		hits := 0
		for range n {
			if s.next() {
				hits++
			}
		}
		want := min(max(risk, 0), 1) // the risk is clamped
		// The largest standard error here is about 0.0011.
		if got := float64(hits) / n; math.Abs(got-want) > 0.005 {
			t.Errorf("a risk of %g succeeded %g of the time, want %g", risk, got, want)
		}
	}
}

// TestSkipperGapsVary checks that the gaps are drawn rather than fixed, and
// that a success can come at once.
func TestSkipperGapsVary(t *testing.T) {
	s := newSkipper(0.01)
	gaps, gap, immediate := map[int]int{}, 0, 0
	for range 100_000 {
		if s.next() {
			gaps[gap]++
			if gap == 0 {
				immediate++
			}
			gap = 0
			continue
		}
		gap++
	}
	if len(gaps) < 50 {
		t.Errorf("the gaps took %d different lengths, want many", len(gaps))
	}
	if immediate == 0 {
		t.Error("no success followed another at once, and about 1 in 100 should")
	}
}

// TestExtraRisk checks that the two chances an infected animal runs come to
// the risk it ran when there was only one.
func TestExtraRisk(t *testing.T) {
	for _, tt := range []struct{ risk, more, want float64 }{
		{0.1, 0.2, 0.3},
		{0, 0.5, 0.5},
		{0.0008, 0.002, 0.0028},
		{1, 0.5, 1}, // nothing is left for the second chance to add
	} {
		extra := extraRisk(tt.risk, tt.more)
		if got := tt.risk + (1-tt.risk)*extra; math.Abs(got-tt.want) > 1e-12 {
			t.Errorf("a risk of %g and a further %g come to %g, want %g",
				tt.risk, tt.more, got, tt.want)
		}
	}
}
