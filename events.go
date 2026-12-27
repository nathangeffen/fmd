package main

// The events, and what they need: their configuration variables (see ParamGroup
// in config.go) and the CSV output.

import (
	"encoding/csv"
	"fmt"
	"maps"
	"math/rand/v2"
	"slices"
	"strconv"
	"strings"
)

// Event is one step of the simulation. The configuration variables
// sim.before_events, sim.during_events and sim.after_events say which events
// run, and when.
type Event func(s *Simulation)

// eventsByName holds every event that a configuration file can use.
//
// Still to be written:
//
//	EventFreeVirionsDie (see below)
//	AnimalVirionsGrow
//	AnimalVirionsDie
//	VirionsToNeighbouringCells
//	VirionsLongDistance
//	AnimalsDie
//	AnimalsBirth
//	Spread to neighbouring cells
//	Transport spread
//	Deaths
//	Increase animal viral load
//	Reduce animal viral load
//	Cure animals
//	Reduce free cell virions
var eventsByName = map[string]Event{
	"EventLeakVirionsFromAnimals": EventLeakVirionsFromAnimals,
	"EventVirionsIntoAnimals":     EventVirionsIntoAnimals,
	"EventReport":                 EventReport,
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

// LeakParams are the variables of EventLeakVirionsFromAnimals.
type LeakParams struct {
	MeanProp float64 `cfg:"mean_prop" default:"0.1" help:"mean proportion of virions shed from animal per time step"`
	SdProp   float64 `cfg:"sd_prop" default:"0.01" help:"sd of proportion of virions shed from animal per time step"`
}

func (p *LeakParams) Name() string { return "leak" }
func (p *LeakParams) Params() any  { return p }

// EventLeakVirionsFromAnimals: infected animals shed virions into their cell.
func EventLeakVirionsFromAnimals(s *Simulation) {
	p := &s.Parameters.Leak
	lnLeak := NewLogNormal(p.MeanProp, p.SdProp)
	for c := range s.Cells {
		cell := &s.Cells[c]
		for i := 0; i < len(cell.Animals); i++ {
			if cell.Animals[i].Virions == 0 {
				continue
			}
			prop := min(lnLeak.Rand(), 1) // a lognormal draw can exceed 1
			virions := toVirions(prop * float64(cell.Animals[i].Virions))
			virions = min(virions, cell.Animals[i].Virions) // float64 can round up
			cell.Animals[i].Virions -= virions
			cell.FreeVirions += virions
		}
	}
}

// InfectParams are the variables of EventVirionsIntoAnimals.
type InfectParams struct {
	K           int     `cfg:"k" default:"100_000" help:"K for rational function implementation of virion infectiousness"`
	MeanVirions float64 `cfg:"mean_virions" default:"10_000" help:"mean virions in newly infected animal"`
	SdVirions   float64 `cfg:"sd_virions" default:"2_000" help:"sd of virions in newly infected animal"`
}

func (p *InfectParams) Name() string { return "infect" }
func (p *InfectParams) Params() any  { return p }

// EventVirionsIntoAnimals: free virions in a cell infect uninfected animals.
func EventVirionsIntoAnimals(s *Simulation) {
	p := &s.Parameters.Infect
	lnVirions := NewLogNormal(p.MeanVirions, p.SdVirions)
	for c := range s.Cells {
		cell := &s.Cells[c]
		if cell.FreeVirions == 0 {
			continue
		}
		risk := float64(cell.FreeVirions) / (float64(cell.FreeVirions) + float64(p.K))
		for i := 0; i < len(cell.Animals); i++ {
			if cell.Animals[i].Virions == 0 {
				if rand.Float64() < risk {
					cell.Animals[i].Virions = toVirions(lnVirions.Rand())
				}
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

// EventFreeVirionsDie: free virions in a cell die. Not implemented yet, so it is
// not in eventsByName, but its variables can already be set.
func EventFreeVirionsDie(s *Simulation) {}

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
}

// Analyze returns the number of animals, cells with infected animals and infected
// animals, and the total virions in animals and free in cells.
func (s *Simulation) Analyze() (uint64, uint64, uint64, uint64, uint64) {
	var animals uint64
	var animalsInfected uint64
	var animalViralLoad uint64
	var freeViralLoad uint64
	var cellsInfectedAnimals uint64
	for _, cell := range s.Cells {
		freeViralLoad += uint64(cell.FreeVirions)
		animals += uint64(len(cell.Animals))
		cellInfected := false
		for _, animal := range cell.Animals {
			if animal.Virions > 0 {
				animalsInfected++
				animalViralLoad += uint64(animal.Virions)
				cellInfected = true
			}
		}
		if cellInfected {
			cellsInfectedAnimals++
		}
	}
	return animals, cellsInfectedAnimals, animalsInfected, animalViralLoad, freeViralLoad
}

// EventReport writes the current state of the simulation as a CSV row.
func EventReport(s *Simulation) {
	o := s.Output
	animals, cellsInfected, animalsInfected, animalViralLoad, freeViralLoad := s.Analyze()
	row := append([]string{}, o.Before...)
	row = append(row, strconv.Itoa(s.Iteration))
	for _, n := range []uint64{animals, cellsInfected, animalsInfected, animalViralLoad, freeViralLoad} {
		row = append(row, strconv.FormatUint(n, 10))
	}
	o.W.Write(append(row, o.After...))
}
