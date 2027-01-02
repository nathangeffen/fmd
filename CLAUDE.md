Simulation of foot and mouth disease epidemic
=============================================

Skeleton of the code done by hand by Nathan.

Claude must discuss and clear all changes with Nathan before making them.

What it models
--------------

An agent-based simulation of foot and mouth disease in cattle, on a
rectangular grid. A time step is a day. Animals are individuals, infection is
carried by counts of virions rather than by a compartment label, and an
epidemic emerges from events applied to every animal and cell in turn.

The grid does not wrap: beyond an edge is ocean or another country, so virions
that spread off the edge are lost.

The code is one `main` package, Go 1.2x, no dependencies but `go-arg`.

Running it: `go run . quick.conf`, which writes CSV to stdout, the
configuration and start time first as `#` comments.

The files
---------

| file | what is in it |
| --- | --- |
| `simulation.go` | `Animal`, `Cell`, `Simulation`, the cell index, the main loop |
| `events.go` | every event, its parameter group, and the CSV output |
| `config.go` | parsing a configuration file into `Spec`s, and applying them by reflection |
| `parameters.go` | `Parameters`, which groups own variables, and loading and checking them |
| `population.go` | the initial population, from `init.cell` lines or `init.random`, scattered or in clusters |
| `random.go` | `LogNormal` |
| `main.go` | the worker pool: one worker per CPU over sample x run jobs |
| `plot_curves.py` | epidemic curves from the CSV, with pandas and matplotlib |
| `show.sh` | run a configuration, plot it and open the plot |
| `fmd-review-by-claude-20270102.pdf` | a literature review of FMD: the source of every citation below |

The state
---------

`Animal` is 16 bytes, because a national herd is tens of millions of them:
a `uint32` viral load, `float32` immunity from 0 to 1, two `uint16` counters,
one for the time steps since infection and one for the time steps since
vaccination, and an `int32` holding the iteration the animal was born on,
plus one, so that the zero value is an animal the simulation started with.
It holds a birthday rather than an age so that nothing has to walk the herd
every step to add a day to each animal: on a country-sized grid that walk
would cost about what the waning event does, for a field only
`vaccinate.calf_steps` reads. A `Cell` is a slice of animals and a `uint64` count of free
virions, which is the loads of many animals added up.

`Simulation` holds the cells, the parameters, the iteration, and two sets of
cell indices: `populated`, the cells with animals, and `infectious`, those
with free virions. They are not the same cells, since a carcass or a
neighbouring cell can leave virus where no animal stands. An event walks the
set it needs through `populatedCells` or `infectiousCells` rather than the
whole grid, which is what makes a country-sized grid affordable. Either set
may name a cell that has gone quiet, so an event still checks what it finds;
`Run` compacts both once an iteration.

The events
----------

An event is a `func(*Simulation)`. Which events run, and in what order, is
configuration, not code: `sim.before_events`, `sim.during_events` and
`sim.after_events` name them, and `eventsByName` is the only place an event
becomes usable from a configuration file.

| event | what it does | group |
| --- | --- | --- |
| `EventAnimalVirionsGrow` | an infected animal's load grows logistically, the growth tapering to nothing over `grow.steps_to_stop` steps | `grow` |
| `EventAnimalVirionsDie` | the animal clears a proportion of its load | `clear` |
| `EventLeakVirionsFromAnimals` | an infected animal sheds into its cell's free virions, once its infection is `leak.latent_steps` old | `leak` |
| `EventVirionsToNeighbouringCells` | free virions move to the eight neighbours, and off the edge are lost | `spread` |
| `EventAnimalsLongDistance` | animals are moved to another cell with animals, anywhere on the grid | `transport` |
| `EventVirionsIntoAnimals` | free virions infect susceptible animals at risk V/(V+k), scaled by what is left of their immunity, unless that immunity is at or above `infect.immune_threshold`, which blocks infection outright | `infect` |
| `EventAnimalsDie` | animals die, the infected at a higher risk, and a carcass's virions are left in the cell | `death` |
| `EventAnimalsBirth` | a count of calves is drawn per cell, each born uninfected and with `birth.maternal_immunity` of its cell's mean immunity | `birth` |
| `EventImmunityWanes` | immunity decays exponentially, by a proportion drawn once per cell | `wane` |
| `EventVaccinateAnimals` | whole herds are vaccinated, immunity building over several steps, no oftener than `vaccinate.interval_steps` and never outside the `vaccinate.coverage` the campaign reaches | `vaccinate` |
| `EventFreeVirionsDie` | free virions in a cell decay | `die` |
| `EventReport` | writes a CSV row, every `sim.report_every` iterations | |

The course of an infection is the three within-host events together. Growth,
clearance and shedding are proportions of the current load, so their product
decides everything; a single constant cannot be both above 1, so that a load
rises after infection, and below 1, so that the animal ever recovers. That is
what `grow.steps_to_stop` is for: growth tapers, clearance does not, and the
load peaks where one stops covering the other. With `grow.steps_to_stop` 0 the
taper is off and growth never slackens.

An animal whose virions reach zero has recovered: `Animal.cleared` sets
immunity to 1 and resets the infection counter, and every event that can empty
an animal calls it. Immunity then wanes, so the model is SIRS.

`infect.immune_threshold` is what lets an epidemic end. Immunity that only
scales the daily risk is leaky, and against a cell whose virions saturate
`infect.k` a herd at 95% immunity is still reinfected every few weeks, so
prevalence settles on a plateau instead of falling. Immunity at or above the
threshold blocks infection outright, and an outbreak burns out and may return
as a second wave once immunity has waned past it.

A vaccine is all or nothing for the same reason. `vaccinate.efficacy` is the
probability that a dose protects an animal, not the immunity it reaches: a
dose that takes carries the animal to complete immunity over
`vaccinate.steps_to_immunity`, and one that does not leaves it exactly as it
was. That is what Knight-Jones et al. (2014) measured, 63% of vaccinated
animals protected against infection in the field. Read as a shield that cuts
each day's risk by 63% instead, the same figure protects nobody: free virions
in an infected cell run 14 to 39 times `infect.k`, so an unprotected animal's
daily risk is about 0.97, and cutting it to 0.36 still infects the animal
within a fortnight with probability 1. Measured on `quick.conf`, a leaky
vaccine at 63% changed deaths by 0.4% against no vaccination at all, where a
sterilising one at 85% cut them by 42%.

How long a vaccination protects an animal is therefore not a parameter but a
consequence: immunity of 1 waning at `wane.mean_prop` takes
ln(`infect.immune_threshold`)/ln(1-`wane.mean_prop`) steps to fall back
through the threshold, which on the configurations' values is about 172 days.
With the build-up before it, an animal is susceptible for most of a week,
then completely immune for about six months, and then abruptly no better
protected than a leaky vaccine would leave it, which is to say not at all.
Lengthening that means moving the threshold or the waning rate, and both of
them belong to immunity from infection as much as to immunity from a
vaccine.

A vaccination campaign is described by four numbers that do separate jobs.
`vaccinate.risk` is how quickly the campaign reaches a herd that is due;
`vaccinate.interval_steps` is how long before it is due again, drawn per herd
per round so that herds do not fall into step, and 0 for no limit;
`vaccinate.calf_steps` is the age at which a calf gets a dose of its own,
outside its herd's round, and 0 leaves calves to wait for one.
`vaccinate.coverage` is the proportion of herds the campaign ever reaches,
and 0 reaches none, which is how a run with no vaccination is configured
without changing the event list. Without an interval a campaign at the usual
risk comes round every fifty days, several times what any programme manages;
with `risk` 0.05 and `interval_steps` 182 a herd is done about twice a year,
and with `risk` 0.002 and no interval about half the herds get nothing in a
year.

The herds left out by `vaccinate.coverage` are the same ones all run. A
programme misses a herd because it is remote, or communal, or has no dip
tank, and those reasons do not resample every six months; the fixed pockets
of susceptible cattle that result are the point of the parameter. Which herds
are left out is a hash of the cell index against a salt drawn once per run,
so nothing is stored: `Cell` is exactly 32 bytes, and a field added to it
pads the struct to 40, which is 800 MB on a hundred-million-cell grid. The
eligibility dates that `interval_steps` needs are in a map that holds only
the herds a campaign has reached, so it is as large as the occupied cells
rather than the grid.

`leak.latent_steps` keeps a freshly infected animal from shedding while the
virus multiplies inside it. Its load still grows, so it sheds more once it
starts, and it counts as infected throughout, in the CSV as everywhere else:
it is infected, just not yet infectious. The counter it reads,
`Animal.timeStepsInfected`, is advanced by `EventAnimalVirionsGrow`, so an
event list without that event leaves every animal latent for ever.

`grow.steps_to_stop`, `leak.latent_steps` and `infect.k` have to move
together. The first sets both how long an animal is infectious and how high
its load climbs; the second decides how much of that course is spent
shedding; and the third is measured against what is shed. On
the current settings an animal climbs for four days, sheds for five from day
three, and is clear by day nine. Change one of the three alone and the
epidemic goes out or never ends.

Configuration
-------------

A line is `name value` or `name lo hi dist`, where `dist` is `uniform`,
`normal` or `lognormal` and, for the last two, `lo` and `hi` are a 95%
interval. A variable with a distribution is drawn once per sample, and each
sample is run `sim.runs` times. Only `sim` variables cannot be drawn. Negative
numbers are rejected everywhere.

A parameter group implements `ParamGroup` and its fields carry `cfg`,
`default` and `help` tags; `params()` finds them by reflection, so adding a
variable means adding a field and nothing else. `Groups()` lists every group.

The population comes from either `init.cell` lines or the `init.random`
variables, never both and never neither. An `init.random` variable with a
default is optional; the rest must all be set.

`init.random.herds_per_cluster` puts the herds in farming districts rather
than scattering them over the whole grid, which is what the fine grid needs
to work at all. Scattered at `sa-160m.conf`'s five thousandths, a herd's
nearest neighbour is fourteen cells away, so spread to the eight neighbours
reaches nothing and an outbreak dies where it started; clustered, it runs
cell to cell inside a district and waits on `transport` to reach the next
one. A cluster is a disc holding that many herds at `cluster_density`, so its
radius follows from the two and no distance is named: a cluster is so many
herds whatever a cell measures, where a cluster of so many kilometres would
be a different shape on every grid. 0 keeps the old uniform scattering, which
is what the coarse configurations use, since at a quarter of cells occupied a
herd's neighbours are herds however they are arranged.

The examples: `quick.conf` is the one to try things on, South Africa at
1.5 km shrunk to a 300x300 grid and run twelve times, which takes well under
a minute; `sweep.conf` is a 50x50 grid with every drawable parameter given an
interval, 30 samples of 10 runs; `sa-1500m.conf` is South Africa at 1.5 km
with 12 million cattle; and `sa-160m.conf` is the same country at 160 m,
which needs about 4.2 GB per worker and will not run on a small machine.

Output
------

`sim.report_every` sets how many iterations pass between rows inside the
loop. Analysing the whole population costs about a tenth of an iteration on a
country-sized grid, so reporting weekly saves about 8%; the bigger gain is an
output a twentieth of the size. `EventReport` in `sim.after_events` writes the
last iteration's row, which the interval would otherwise skip, and writes
nothing when that row is already there.

One CSV row per report: `sample`, `run`, `iteration`, `animals`,
`cells_infected`, `animals_infected`, `animal_vl`, `free_vl`,
`mean_immunity`, `animals_vaccinating`, `animals_susceptible`,
`deaths_infected`, `deaths_other`, `infections`, then a column per drawn
variable. `animals_susceptible` is the animals that can still be infected:
not infected now, and with immunity below `infect.immune_threshold`, or below
1 where no threshold is set. It is the pool the epidemic runs on, and
`mean_immunity` cannot stand in for it, since a herd averaging 0.86 against a
threshold of 0.8 may be almost wholly protected or a third susceptible. The two death columns and
`infections` are running totals, so an iteration's deaths or infections are
the difference between two rows. `animals_infected` is how many are infected
at that moment and `infections` how many have ever been, so comparing two
interventions is a job for `infections`: prevalence at a weekly report misses
everything between the reports, and deaths only count the infections that
happened to kill.

Plotting
--------

`./show.sh quick.conf` does the whole round trip: it builds the binary, runs
the configuration, plots the result and opens it in whatever the desktop
prefers, leaving `output-quick.csv` and `output-quick.png` behind. It takes
`--log`, and `--no-show` to write the files and open nothing. It works from
any directory.

Underneath it, `python3 plot_curves.py output.csv -o curves.png` draws infected animals
and infected cells against the day, every run faintly and the median over
them solid, with `--log` for logarithmic axes. It reads the simulator's
output as it stands: the configuration block is skipped as comments, and the
runs may be in any order, since the workers write them as they finish. It
needs `python3-pandas` and `python3-matplotlib`, and uses matplotlib's Agg
backend, so it wants no display.

Analysis belongs in Python, not in the Go. The CSV is the interface between
the two, and should stay that way.

Conventions worth keeping
-------------------------

- A lognormal draw can exceed 1, so a proportion is clamped before use.
  `proportionOf` does the clamping, the scaling and the rounding in one place.
- `roundRandomly` rounds up or down so that the mean is exact. Rounding down
  would leave the last few virions of a dying population alive for ever.
- A risk that is the same for every animal and answers no nearly every time is
  run with `skipper`, which draws the gap to the next yes rather than a number
  for each animal. The gaps between successes of independent trials are
  geometric, so it is the same distribution and not an approximation of it.
  `EventAnimalsDie` uses it; births do not need it, since a count per cell
  saves the walk over the animals as well.
- Arrivals accumulate in a side buffer and are applied after the main loop, so
  nothing moves twice and visit order does not matter.
- Per-simulation workspaces are allocated once, not per iteration. An
  allocation per cell per iteration is fatal on a large grid.
- Events see cells in activity order, not grid order, so runs are not
  reproducible draw for draw.

Testing
-------

`go test ./...`, and `gofmt -l .` and `go vet ./...` clean. The tests are
stochastic, so run them at `-count=25` or more before believing them: several
flaky tests have only shown up that way.

Known simplifications
---------------------

- Every animal in a cell loses the same proportion of its immunity on a
  given day, because the proportion is drawn once per cell rather than once
  per animal. Over a few days the difference between two per-animal
  trajectories is already under a percent, and the draw was the most
  expensive thing in the model.
- A calf gets one dose at `vaccinate.calf_steps` and then waits for its
  herd's rounds like everything else, where a real programme often gives a
  calf a second dose a few weeks after the first. The model has nowhere to
  record that a first dose has been given.
- The cattle the simulation starts with have no age, so none of them is ever
  a calf. `vaccinate.calf_steps` reaches only the animals born during a run.
- Cattle leave the herd only by dying. There is no slaughter, so `death.risk`
  has to stand in for offtake as well if a herd is to stay the same size.
- Vaccine-derived immunity wanes at the same rate as immunity from infection,
  which is about three times too slow.
- A calf takes its maternal immunity from its cell's mean, which stands in
  for its dam's, and then loses it at the rate every other animal does. Real
  maternal antibody is gone several times sooner.
- Clusters are placed uniformly over the grid, so farming districts are
  evenly spread even though the herds within them are not. The Karoo still
  carries as many districts as KwaZulu-Natal, and the sea carries some too.
- `spread.mean_prop` cannot be carried between resolutions: diffusion goes as
  the proportion times the square of the cell size, and the eight-neighbour
  kernel cannot spread virus fast enough across the ground on a fine grid.
- Animals within a cell mix freely, and a cell's animals are one pool rather
  than separate herds.
- A national epidemic here infects a far larger share of the herd than any
  recorded one: the peak is around a fifth of all cattle at once, where the
  United Kingdom in 2001 lost some 2,026 premises out of roughly 190,000.
  Under-reporting cannot account for two orders of magnitude, so the virus
  moves between cells too readily. That is `spread.mean_prop` and
  `transport.risk`, and it is not yet addressed.
- The population starts with no immunity anywhere, which suits an
  introduction into a clean country better than it suits South Africa, where
  the disease has been circulating since 2021.
- Nothing is calibrated against data, and it is not meant to be calibrated
  against South Africa's reported outbreak counts, which undercount: state
  surveillance is weak, so the model should if anything run more severe than
  what the official figures show. Every parameter is a reasoned guess.
- Every citation in this file and in the configurations comes from
  `fmd-review-by-claude-20270102.pdf`, which is in this directory. Read it
  before changing a parameter that cites a source, and before adding a
  citation of your own. Its own summaries were taken largely from abstracts
  rather than full papers, and it is selective rather than systematic, so
  check the paper before leaning on a number.
