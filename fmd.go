package main

import (
	"fmt"
	"github.com/alexflint/go-arg"
	// "golang.org/x/text/language"
	// "golang.org/x/text/message"
	"math"
	"math/rand/v2"
	// "os"
	"strconv"
	"strings"
)

type InitialCell struct {
	Row             int
	Col             int
	NumAnimals      int
	NumInfected     int
	MedianViralLoad float64
	SigmaViralLoad  float64
}

// UnmarshalText parses a string in the format "Row,Col,NumAnimals,NumInfected,MedianViralLoad,Sigma"
func (c *InitialCell) UnmarshalText(text []byte) error {
	parts := strings.Split(string(text), ",")
	if len(parts) != 6 {
		return fmt.Errorf("invalid InitialCell format; expected 6 comma-separated values")
	}
	var err error
	if c.Row, err = strconv.Atoi(parts[0]); err != nil {
		return err
	}
	if c.Col, err = strconv.Atoi(parts[1]); err != nil {
		return err
	}
	if c.NumAnimals, err = strconv.Atoi(parts[2]); err != nil {
		return err
	}
	if c.NumInfected, err = strconv.Atoi(parts[3]); err != nil {
		return err
	}
	if c.MedianViralLoad, err = strconv.ParseFloat(parts[4], 64); err != nil {
		return err
	}
	if c.SigmaViralLoad, err = strconv.ParseFloat(parts[5], 64); err != nil {
		return err
	}
	return nil
}

type RandomPopulation struct {
	PropCellsWithAnimals float64
	MeanAnimals          float64
	SdAnimals            float64
	RiskCellInfected     float64
	RiskAnimalInfected   float64
	MeanVirions          float64
	SdVirions            float64
}

func (r *RandomPopulation) UnmarshalText(text []byte) error {
	parts := strings.Split(string(text), ",")
	if len(parts) != 7 {
		return fmt.Errorf("invalid RandomPopulation format; expected 7 comma-separated values")
	}
	var err error
	if r.PropCellsWithAnimals, err = strconv.ParseFloat(parts[0], 64); err != nil {
		return err
	}
	if r.MeanAnimals, err = strconv.ParseFloat(parts[1], 64); err != nil {
		return err
	}
	if r.SdAnimals, err = strconv.ParseFloat(parts[2], 64); err != nil {
		return err
	}
	if r.RiskCellInfected, err = strconv.ParseFloat(parts[3], 64); err != nil {
		return err
	}
	if r.RiskAnimalInfected, err = strconv.ParseFloat(parts[4], 64); err != nil {
		return err
	}
	if r.MeanVirions, err = strconv.ParseFloat(parts[5], 64); err != nil {
		return err
	}
	if r.SdVirions, err = strconv.ParseFloat(parts[6], 64); err != nil {
		return err
	}
	return nil
}

type Parameters struct {
	Rows       int `arg:"--rows" default:"10" help:"number of grid rows"`
	Cols       int `arg:"--cols" default:"10" help:"number of grid columns"`
	Iterations int `arg:"--iterations" default:"365" help:"number of simulation iterations"`

	// Initialization parameters
	// Either set InitialCells or RandomPopulation.
	InitialCells     []InitialCell     `arg:"-i,--initialcells" help:"special initial cells with animals, infections and viral loads"`
	RandomPopulation *RandomPopulation `arg:"-P,--randompopulation" help:"initialize a population of animals and infections"`

	// EventVirionsIntoAnimals
	KVirions            int     `arg:"--kvirions" default:"100_000" help:"K for rational function implentation of virion infectiousness"`
	MeanInfectedVirions float64 `arg:"--meaninfectedvirions" default:"10_000" help:"mean virions in newly infected animal"`
	SdInfectedVirions   float64 `arg:"--sdinfectedvirions" default:"2_000" help:"sd of virions in newly infected animal"`

	// EventVirionsFromAnimals
	MeanPropFromAnimal float64 `arg:"--meanpropfromanimal" default:"0.1" help:"mean proportion of virons shed from animal per time step"`
	SdPropFromAnimal   float64 `arg:"--sdpropfromanimal" default:"0.01" help:"sd of mean proportion of virons shed from animal per time step"`
	// EventFreeVirionsDie
	MeanPropVirionsDie float64 `arg:"--meanpropvirionsdie" default:"0.1" help:"mean proportion of virons that die per time step"`
	SdPropVirionsDie   float64 `arg:"--sdpropvirionsdie" default:"0.01" help:"sd of mean proportion of virons that die per time step"`
}

type LogNormal struct {
	mu    float64
	sigma float64
}

func NewLogNormal(mean, sd float64) LogNormal {
	cv := sd / mean
	s2 := math.Log1p(cv * cv)
	return LogNormal{mu: math.Log(mean) - s2/2, sigma: math.Sqrt(s2)}
}

func (l LogNormal) Rand() float64 {
	return math.Exp(l.mu + l.sigma*rand.NormFloat64())
}

type Animal struct {
	Virions           uint32
	timeStepsInfected int
	recovering        bool
}

type Cell struct {
	Animals     []Animal
	FreeVirions uint32
}

type Simulation struct {
	Cells      []Cell
	Dead       []Animal
	Parameters Parameters
	Iteration  int
}

func NewSimulation(parameters Parameters) (Simulation, error) {
	var s Simulation
	s.Parameters = parameters
	s.Cells = make([]Cell, parameters.Rows*parameters.Cols)
	if len(parameters.InitialCells) == 0 && parameters.RandomPopulation == nil {
		return s, fmt.Errorf("Either set InitialCells or RandomPopulation. Both unset.")
	}
	if len(parameters.InitialCells) > 0 && parameters.RandomPopulation != nil {
		return s, fmt.Errorf("Either set InitialCells or RandomPopulation, not both.")
	}
	for _, i := range parameters.InitialCells {
		println("InitialCells")
		s.SetInfectedAnimals(i)
	}
	if parameters.RandomPopulation != nil {
		println("RandomPopulation")
		s.RandomlyPopulate(*parameters.RandomPopulation)
	}
	return s, nil
}

func (s Simulation) Index(row int, col int) int {
	return row*s.Parameters.Cols + col
}

func (s Simulation) SetInfectedAnimals(initial InitialCell) error {
	if initial.NumInfected <= initial.NumAnimals {
		return fmt.Errorf("infected (%d) cannot be larger than count (%d)",
			initial.NumAnimals, initial.NumInfected)
	}
	animals := make([]Animal, initial.NumAnimals)
	mu := math.Log(initial.MedianViralLoad)
	for i := range len(animals) {
		normalSample := (rand.NormFloat64() * initial.SigmaViralLoad) + mu
		animals[i].Virions = uint32(math.Exp(normalSample))
	}
	rand.Shuffle(len(animals), func(i, j int) {
		animals[i], animals[j] = animals[j], animals[i]
	})
	s.Cells[s.Index(initial.Row, initial.Col)].Animals = animals
	return nil
}

func (s Simulation) RandomlyPopulate(r RandomPopulation) {
	lnAnimals := NewLogNormal(r.MeanAnimals, r.SdAnimals)
	lnVirions := NewLogNormal(r.MeanVirions, r.SdVirions)
	for i := range s.Cells {
		// Possibly put animals in a cell
		if rand.Float64() >= r.PropCellsWithAnimals {
			continue
		}
		// Populate animals
		numAnimals := uint32(lnAnimals.Rand())
		s.Cells[i].Animals = make([]Animal, numAnimals)
		// Possibly infect a cell
		if rand.Float64() >= r.RiskCellInfected {
			continue
		}
		for j := range s.Cells[i].Animals {
			// Possibly infect an animal
			if rand.Float64() >= r.RiskAnimalInfected {
				continue
			}
			numVirions := uint32(lnVirions.Rand())
			s.Cells[i].Animals[j].Virions = numVirions
		}
	}
}

func (s Simulation) Analyze() (uint64, uint64, uint64, uint64, uint64) {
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
		if cellInfected == true {
			cellsInfectedAnimals++
		}
	}
	return animals, cellsInfectedAnimals, animalsInfected, animalViralLoad, freeViralLoad
}

func (s Simulation) EventReport() {
	animals, cellsInfected, animalsInfected, animalViralLoad, freeViralLoad := s.Analyze()
	fmt.Printf("%d: Animals: %d Cells infected: %d Animals infected: %d: Animal vl: %d Free vl: %d\n",
		s.Iteration, animals, cellsInfected, animalsInfected, animalViralLoad, freeViralLoad)
}

func (s Simulation) EventLeakVirionsFromAnimals() {
	lnLeak := NewLogNormal(s.Parameters.MeanPropFromAnimal, s.Parameters.SdPropFromAnimal)
	for _, cell := range s.Cells {
		for i := 0; i < len(cell.Animals); i++ {
			if cell.Animals[i].Virions == 0 {
				continue
			}
			prop := lnLeak.Rand()
			virions := uint32(prop * float64(cell.Animals[i].Virions))
			cell.Animals[i].Virions -= virions
			cell.FreeVirions += virions
		}
	}
}

func (s Simulation) EventVirionsIntoAnimals() {
	lnVirions := NewLogNormal(s.Parameters.MeanInfectedVirions, s.Parameters.SdInfectedVirions)
	for _, cell := range s.Cells {
		if cell.FreeVirions == 0 {
			continue
		}
		risk := float64(cell.FreeVirions) / (float64(cell.FreeVirions) + float64(s.Parameters.KVirions))
		for i := 0; i < len(cell.Animals); i++ {
			if cell.Animals[i].Virions == 0 {
				if rand.Float64() < risk {
					cell.Animals[i].Virions = uint32(lnVirions.Rand())
				}
			}
		}
	}
}

func (s Simulation) Run() {
	s.EventReport()
	for range s.Parameters.Iterations {
		s.Iteration++
		s.EventLeakVirionsFromAnimals()
		s.EventVirionsIntoAnimals()
		// s.EventFreeVirionsDie()
		// s.AnimalVirionsGrow()
		// s.AnimalVirionsDie()
		// s.VirionsToNeighbouringCells()
		// s.VirionsLongDistance()
		// s.AnimalsDie()
		// s.AnimalsBirth()
		// Spread to neihbouring cells
		// Transport spread
		// Deaths
		// Increase animal viral load
		// Reduce animal viral load
		// Cure animals
		// Reduce free cell virions
		s.EventReport()
	}
}

func main() {
	var parameters Parameters
	println("Parsing parms")
	arg.MustParse(&parameters)
	fmt.Printf("Creating sim, %+v\n", parameters)
	s, err := NewSimulation(parameters)
	if err != nil {
		fmt.Printf("%v\n", err)
		return
	}
	println("Running sim")
	s.Run()
}
