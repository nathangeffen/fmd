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

// skipper draws how many trials to pass over before the next one succeeds,
// when every trial succeeds with the same probability. The gaps between the
// successes of independent trials are geometrically distributed, so a single
// draw covers a whole run of failures: at a risk of 0.0008 it passes over
// 1,250 trials on average rather than drawing for each of them. A run of
// trials taken this way has exactly the distribution of the same trials taken
// one at a time, so it is the same model, not an approximation of it.
//
// It is worth it only where the risk is the same for every trial and most of
// the draws would say no. EventAnimalsDie uses it for twelve million animals
// a day, of which about ten thousand die.
type skipper struct {
	logq float64 // log(1 - risk), which is negative, or 0 if none
	left int     // trials still to pass over before the next success
	none bool    // a risk of 0: no trial ever succeeds
}

// newSkipper returns a skipper for trials that succeed with probability risk,
// which is clamped to between 0 and 1.
func newSkipper(risk float64) skipper {
	risk = min(max(risk, 0), 1)
	if risk == 0 {
		return skipper{none: true}
	}
	s := skipper{logq: math.Log(1 - risk)}
	s.left = s.gap()
	return s
}

// gap draws the number of trials to pass over before the next success. At a
// risk of 1, log(1-risk) is -Inf and the gap is always 0, so every trial
// succeeds.
func (s *skipper) gap() int {
	// 1 - rand is above 0, so its logarithm is finite. The cap matters only
	// for a risk so small that no population could reach the next success.
	return int(min(math.Log(1-rand.Float64())/s.logq, math.MaxInt32))
}

// next reports whether this trial succeeds, and moves on to the next one.
func (s *skipper) next() bool {
	switch {
	case s.none:
		return false
	case s.left > 0:
		s.left--
		return false
	}
	s.left = s.gap()
	return true
}

// mixedHash scrambles a value into a well spread uint64. It is splitmix64's
// finalizer, which is cheap and mixes every input bit into every output one.
//
// It is here so that a cell can be given a fixed, random-looking membership
// of something without a bit being stored for it. A grid the size of a
// country has a hundred million cells, so a byte apiece is a hundred
// megabytes, and Cell is exactly 32 bytes: a field added to it pads the
// struct to 40 and costs 800 MB.
func mixedHash(value uint64) uint64 {
	value ^= value >> 30
	value *= 0xbf58476d1ce4e5b9
	value ^= value >> 27
	value *= 0x94d049bb133111eb
	value ^= value >> 31
	return value
}

// chosen is true for a proportion of the values, the same ones every time for
// a given salt. A proportion of 1 takes everything and 0 nothing.
func chosen(value uint64, salt uint64, proportion float64) bool {
	if proportion >= 1 {
		return true
	}
	if proportion <= 0 {
		return false
	}
	// The top 53 bits make a float64 in [0,1) exactly, as rand.Float64 does.
	return float64(mixedHash(value^salt)>>11)/(1<<53) < proportion
}
