package main

import (
	"math"
	"math/rand/v2"
)

// LogNormal is a lognormal distribution. mu and sigma are the mean and standard
// deviation of the logarithm, so the median is exp(mu).
type LogNormal struct {
	mu    float64
	sigma float64
}

// NewLogNormal returns the lognormal distribution with the given mean and
// standard deviation. If the mean is 0, every draw is 0.
func NewLogNormal(mean, sd float64) LogNormal {
	if mean == 0 {
		return LogNormal{mu: math.Inf(-1)}
	}
	cv := sd / mean
	s2 := math.Log1p(cv * cv)
	return LogNormal{mu: math.Log(mean) - s2/2, sigma: math.Sqrt(s2)}
}

// LogNormalFromInterval returns the lognormal distribution with 95% of its
// values between lo and hi, which must be above 0.
func LogNormalFromInterval(lo, hi float64) LogNormal {
	return LogNormal{
		mu:    (math.Log(lo) + math.Log(hi)) / 2,
		sigma: (math.Log(hi) - math.Log(lo)) / 3.92,
	}
}

// Rand returns a random draw.
func (l LogNormal) Rand() float64 {
	return math.Exp(l.mu + l.sigma*rand.NormFloat64())
}
