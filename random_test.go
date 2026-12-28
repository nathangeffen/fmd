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
