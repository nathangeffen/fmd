package main

import (
	"bytes"
	"encoding/csv"
	"fmt"
	"os"
	"runtime"
	"slices"
	"strconv"
	"sync"
	"time"

	"github.com/alexflint/go-arg"
)

type Args struct {
	Config string `arg:"positional,required" help:"configuration file"`
}

func fatal(err error) {
	fmt.Fprintln(os.Stderr, err)
	os.Exit(1)
}

func main() {
	var args Args
	arg.MustParse(&args)
	config, err := ReadConfig(args.Config)
	if err != nil {
		fatal(err)
	}
	if err := runAll(config); err != nil {
		fatal(err)
	}
}

// job is one simulation: one run of one sample.
type job struct {
	sample, run int // numbered from 1
	parameters  *Parameters
}

// writeHeader writes the start time and the configuration as comments, then the
// CSV header row, to stdout.
func writeHeader(config *Config, groups []ParamGroup, startTime string) error {
	if _, err := fmt.Printf("# start_time %s\n", startTime); err != nil {
		return err
	}
	if err := config.WriteComments(os.Stdout, groups); err != nil {
		return err
	}
	sampledNames, _ := config.Sampled(groups)
	w := csv.NewWriter(os.Stdout)
	w.Write(slices.Concat(outputFields, sampledNames))
	w.Flush()
	return w.Error()
}

// runAll draws sim.samples samples and runs each of them sim.runs times in a
// pool of one worker per CPU, writing the results to stdout as CSV. The rows of
// one simulation are written together, but the simulations are in no fixed
// order.
func runAll(config *Config) error {
	startTime := time.Now().Format("2006-01-02_15:04:05")

	// Check the configuration before writing anything. These draws are not used.
	var settings Parameters
	if err := settings.Load(config); err != nil {
		return err
	}
	if _, err := NewSimulation(settings); err != nil {
		return err
	}
	if err := writeHeader(config, settings.Groups(), startTime); err != nil {
		return err
	}

	var mu sync.Mutex // guards stdout
	jobs := make(chan job)
	var wg sync.WaitGroup
	for range runtime.GOMAXPROCS(0) {
		wg.Go(func() {
			for j := range jobs {
				rows, err := simulate(config, j)
				mu.Lock()
				if err == nil {
					_, err = os.Stdout.Write(rows)
				}
				if err != nil {
					fatal(err)
				}
				mu.Unlock()
			}
		})
	}
	for sample := range settings.Sim.Samples {
		parameters := new(Parameters)
		if err := parameters.Load(config); err != nil {
			return err
		}
		for run := range settings.Sim.Runs {
			jobs <- job{sample: sample + 1, run: run + 1, parameters: parameters}
		}
	}
	close(jobs)
	wg.Wait()
	return nil
}

// simulate runs one simulation and returns its CSV rows.
func simulate(config *Config, j job) ([]byte, error) {
	// NewSimulation copies the parameters, so runs of a sample share nothing
	// that changes.
	s, err := NewSimulation(*j.parameters)
	if err != nil {
		return nil, err
	}
	_, sampledValues := config.Sampled(j.parameters.Groups())
	var buf bytes.Buffer
	s.Output = &Output{
		W:      csv.NewWriter(&buf),
		Before: []string{strconv.Itoa(j.sample), strconv.Itoa(j.run)},
		After:  sampledValues,
	}
	s.Run()
	s.Output.W.Flush()
	return buf.Bytes(), s.Output.W.Error()
}
