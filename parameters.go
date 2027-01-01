package main

// The simulation settings, and loading all the parameters from the configuration
// file. The initial population's variables are in population.go and each event's
// are in events.go.

import (
	"fmt"
	"math"
)

// SimParams are the overall simulation settings.
type SimParams struct {
	Title       string `cfg:"name" default:"fmd" help:"name of the simulation"`
	Description string `cfg:"description" default:"" help:"description of the simulation"`
	Samples     int    `cfg:"samples" default:"1" help:"number of times to draw the variables that have a distribution"`
	Runs        int    `cfg:"runs" default:"1" help:"number of times to run each sample"`
	Rows        int    `cfg:"rows" default:"10" help:"number of grid rows"`
	Cols        int    `cfg:"cols" default:"10" help:"number of grid columns"`
	Iterations  int    `cfg:"iterations" default:"365" help:"number of simulation iterations"`
	ReportEvery int    `cfg:"report_every" default:"1" help:"iterations between reports inside the loop; 1 for one every iteration"`

	// Names of events, separated by spaces, in the order they run.
	BeforeEvents string `cfg:"before_events" default:"EventReport" help:"events to run once before the first iteration"`
	DuringEvents string `cfg:"during_events" default:"EventAnimalVirionsGrow EventAnimalVirionsDie EventLeakVirionsFromAnimals EventVirionsToNeighbouringCells EventAnimalsLongDistance EventVirionsIntoAnimals EventAnimalsDie EventAnimalsBirth EventImmunityWanes EventVaccinateAnimals EventFreeVirionsDie EventReport" help:"events to run in every iteration"`
	AfterEvents  string `cfg:"after_events" default:"" help:"events to run once after the last iteration"`
}

func (p *SimParams) Name() string { return "sim" }
func (p *SimParams) Params() any  { return p }

// Parameters holds everything the configuration file sets.
type Parameters struct {
	Sim SimParams

	// Initialization: either InitialCells or Random.
	InitialCells []InitialCell
	Random       RandomPopulation
	UseRandom    bool

	Leak      LeakParams
	Infect    InfectParams
	Die       DieParams
	Grow      GrowParams
	Clear     ClearParams
	Spread    SpreadParams
	Transport TransportParams
	Death     DeathParams
	Birth     BirthParams
	Wane      WaneParams
	Vaccinate VaccinateParams

	// The events named in Sim.
	Before, During, After []Event
}

// Groups lists everything that owns configuration variables.
func (p *Parameters) Groups() []ParamGroup {
	return []ParamGroup{&p.Sim, &p.Random, &p.Leak, &p.Infect, &p.Die, &p.Grow, &p.Clear,
		&p.Spread, &p.Transport, &p.Death, &p.Birth, &p.Wane, &p.Vaccinate}
}

// Load sets the parameters from a configuration file, drawing the variables
// that have a distribution, and checks them.
func (p *Parameters) Load(c *Config) error {
	if err := c.Apply(p.Groups()); err != nil {
		return err
	}
	if p.Sim.Samples < 1 || p.Sim.Runs < 1 || p.Sim.Rows < 1 || p.Sim.Cols < 1 || p.Sim.ReportEvery < 1 {
		return fmt.Errorf("%s: sim.samples, sim.runs, sim.rows, sim.cols and sim.report_every must be at least 1", c.Path)
	}
	// An animal's viral load is a uint32, which is ample for a real one: it
	// would be a silent cap rather than a model if the ceiling went past it.
	if p.Grow.MaxVirions > math.MaxUint32 {
		return fmt.Errorf("%s: grow.max_virions is %s, more than the %d an animal can carry",
			c.Path, formatNumber(p.Grow.MaxVirions), uint64(math.MaxUint32))
	}
	if err := p.loadPopulation(c); err != nil {
		return err
	}
	var err error
	if p.Before, err = c.events("sim.before_events", p.Sim.BeforeEvents); err != nil {
		return err
	}
	if p.During, err = c.events("sim.during_events", p.Sim.DuringEvents); err != nil {
		return err
	}
	p.After, err = c.events("sim.after_events", p.Sim.AfterEvents)
	return err
}
