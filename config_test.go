package main

import (
	"bytes"
	"os"
	"path/filepath"
	"reflect"
	"strings"
	"testing"
)

// minimalPopulation is the least a configuration must set to be loadable.
const minimalPopulation = "init.cell 0,0,10,1,1000,0.5\n"

// readString parses text as a configuration file.
func readString(t *testing.T, text string) (*Config, error) {
	t.Helper()
	path := filepath.Join(t.TempDir(), "test.conf")
	if err := os.WriteFile(path, []byte(text), 0o600); err != nil {
		t.Fatal(err)
	}
	return ReadConfig(path)
}

// mustRead is readString for text that must be valid.
func mustRead(t *testing.T, text string) *Config {
	t.Helper()
	c, err := readString(t, text)
	if err != nil {
		t.Fatal(err)
	}
	return c
}

// mustLoad returns the parameters set by text, which must be valid.
func mustLoad(t *testing.T, text string) *Parameters {
	t.Helper()
	p := new(Parameters)
	if err := p.Load(mustRead(t, text)); err != nil {
		t.Fatal(err)
	}
	return p
}

// checkError checks that err is an error that contains want.
func checkError(t *testing.T, err error, want string) {
	t.Helper()
	if err == nil {
		t.Fatalf("got no error, want one containing %q", want)
	}
	if !strings.Contains(err.Error(), want) {
		t.Errorf("got error %q, want one containing %q", err, want)
	}
}

func TestParseNumber(t *testing.T) {
	for text, want := range map[string]float64{
		"0": 0, "12": 12, "0.25": 0.25, "100_000": 100000, "1e3": 1000,
	} {
		if got, err := parseNumber(text); err != nil || got != want {
			t.Errorf("parseNumber(%q) = %g, %v; want %g", text, got, err, want)
		}
	}
	for _, text := range []string{"", "abc", "-1", "NaN", "Inf", "1e999", "1,000"} {
		if got, err := parseNumber(text); err == nil {
			t.Errorf("parseNumber(%q) = %g, want an error", text, got)
		}
	}
}

func TestParseSpec(t *testing.T) {
	for _, tt := range []struct {
		name, text string
		want       Spec
	}{
		{"leak.mean_prop", "0.1", Spec{Value: 0.1}},
		{"leak.mean_prop", "0 1 uniform", Spec{Lo: 0, Hi: 1, Dist: "uniform"}},
		{"leak.mean_prop", "0 1 normal", Spec{Lo: 0, Hi: 1, Dist: "normal"}},
		{"leak.mean_prop", "0.1 1 lognormal", Spec{Lo: 0.1, Hi: 1, Dist: "lognormal"}},
		{"sim.name", "Two words", Spec{IsText: true, Text: "Two words"}},
		{"sim.after_events", "", Spec{IsText: true}},
	} {
		if got, err := parseSpec(tt.name, tt.text); err != nil || got != tt.want {
			t.Errorf("parseSpec(%q, %q) = %+v, %v; want %+v", tt.name, tt.text, got, err, tt.want)
		}
	}
}

func TestParseSpecErrors(t *testing.T) {
	for _, tt := range []struct{ text, want string }{
		{"", "got 1 fields"},
		{"1 2", "got 3 fields"},
		{"1 2 uniform 3", "got 5 fields"},
		{"x", "bad value"},
		{"x 2 uniform", "bad lo"},
		{"1 x uniform", "bad hi"},
		{"1 2 poisson", "unknown distribution"},
		{"2 1 uniform", "is greater than hi"},
		{"0 1 lognormal", "lognormal needs lo > 0"},
	} {
		t.Run(tt.text, func(t *testing.T) {
			_, err := parseSpec("leak.mean_prop", tt.text)
			checkError(t, err, tt.want)
		})
	}
}

func TestReadConfig(t *testing.T) {
	c := mustRead(t, `# a comment

sim.name   My simulation   # another comment
  sim.rows 5
init.cell 0,1,10,2,1000,0.5
init.cell 1,1,20,0,0,0
`)
	want := map[string]Spec{
		"sim.name": {IsText: true, Text: "My simulation", Line: 3},
		"sim.rows": {Value: 5, Line: 4},
	}
	if !reflect.DeepEqual(c.Specs, want) {
		t.Errorf("got specs %+v, want %+v", c.Specs, want)
	}
	if len(c.InitialCells) != 2 || c.InitialCells[0].Line != 5 || c.InitialCells[1].Line != 6 {
		t.Errorf("got initial cells %+v, want two, from lines 5 and 6", c.InitialCells)
	}
}

func TestReadConfigErrors(t *testing.T) {
	for _, tt := range []struct{ name, text, want string }{
		{"duplicate", "sim.rows 5\n\nsim.rows 6\n", ":3: sim.rows is already set on line 1"},
		{"bad value", "\nsim.rows x\n", ":2: sim.rows: bad value"},
		{"bad cell", "init.cell 1,2\n", ":1: init.cell: expected 6"},
		{"spaces in cell", "init.cell 0, 0,1,1,1,1\n", ":1: init.cell takes one"},
	} {
		t.Run(tt.name, func(t *testing.T) {
			_, err := readString(t, tt.text)
			checkError(t, err, tt.want)
		})
	}
	if _, err := ReadConfig(filepath.Join(t.TempDir(), "missing.conf")); err == nil {
		t.Error("got no error for a missing file")
	}
}

func TestLoadDefaultsAndOverrides(t *testing.T) {
	p := mustLoad(t, minimalPopulation+"sim.rows 7\ninfect.k 50_000\n")
	if p.Sim.Rows != 7 || p.Infect.K != 50000 {
		t.Errorf("got rows %d and k %d, want 7 and 50000", p.Sim.Rows, p.Infect.K)
	}
	if p.Sim.Cols != 10 || p.Sim.Title != "fmd" || p.Leak.MeanProp != 0.1 {
		t.Errorf("got cols %d, name %q and leak.mean_prop %g, want the defaults 10, fmd and 0.1",
			p.Sim.Cols, p.Sim.Title, p.Leak.MeanProp)
	}
	if len(p.Before) != 1 || len(p.During) != 12 || len(p.After) != 0 {
		t.Errorf("got %d before, %d during and %d after events, want 1, 12 and 0",
			len(p.Before), len(p.During), len(p.After))
	}
}

func TestLoadDrawsFromDistribution(t *testing.T) {
	c := mustRead(t, minimalPopulation+"leak.mean_prop 0.2 0.3 uniform\n")
	for range 100 {
		var p Parameters
		if err := p.Load(c); err != nil {
			t.Fatal(err)
		}
		if p.Leak.MeanProp < 0.2 || p.Leak.MeanProp > 0.3 {
			t.Fatalf("got leak.mean_prop %g, want a value from 0.2 to 0.3", p.Leak.MeanProp)
		}
		names, values := c.Sampled(p.Groups())
		if !reflect.DeepEqual(names, []string{"leak.mean_prop"}) ||
			!reflect.DeepEqual(values, []string{formatRounded(p.Leak.MeanProp)}) {
			t.Fatalf("Sampled() = %v, %v; want leak.mean_prop, %g", names, values, p.Leak.MeanProp)
		}
	}
}

func TestLoadErrors(t *testing.T) {
	for _, tt := range []struct{ name, line, want string }{
		{"unknown variable", "leak.nonsense 1", ":2: unknown variable leak.nonsense"},
		{"sim distribution", "sim.rows 1 5 uniform", ":2: sim.rows cannot have a distribution"},
		{"fractional int", "sim.rows 1.5", ":2: sim.rows must be a whole number"},
		{"unknown event", "sim.during_events EventReport EventNonsense", ":2: sim.during_events: unknown event EventNonsense"},
		{"zero rows", "sim.rows 0", "must be at least 1"},
		{"zero runs", "sim.runs 0", "must be at least 1"},
	} {
		t.Run(tt.name, func(t *testing.T) {
			var p Parameters
			checkError(t, p.Load(mustRead(t, minimalPopulation+tt.line+"\n")), tt.want)
		})
	}
}

// Uncommenting what WriteComments writes must give an equivalent configuration.
func TestWriteCommentsRoundTrip(t *testing.T) {
	uncomment := func(c *Config) string {
		var buf bytes.Buffer
		if err := c.WriteComments(&buf, new(Parameters).Groups()); err != nil {
			t.Fatal(err)
		}
		var lines []string
		for line := range strings.Lines(buf.String()) {
			text, ok := strings.CutPrefix(line, "# ")
			if !ok {
				t.Fatalf("line %q does not start with \"# \"", line)
			}
			lines = append(lines, text)
		}
		return strings.Join(lines, "")
	}
	c := mustRead(t, `sim.name Round trip
sim.rows 5
sim.after_events
leak.mean_prop 0.05 0.2 lognormal
infect.k 1_000
init.cell 0,1,10,2,1000,0.5
init.cell 1,1,20,0,0,0
`)
	text := uncomment(c)
	again := mustRead(t, text)
	for name, want := range c.Specs {
		got := again.Specs[name]
		got.Line, want.Line = 0, 0
		if got != want {
			t.Errorf("%s: got %+v, want %+v", name, got, want)
		}
	}
	if len(again.InitialCells) != len(c.InitialCells) {
		t.Fatalf("got %d initial cells, want %d", len(again.InitialCells), len(c.InitialCells))
	}
	for i, want := range c.InitialCells {
		got := again.InitialCells[i]
		got.Line, want.Line = 0, 0
		if got != want {
			t.Errorf("init.cell %d: got %+v, want %+v", i, got, want)
		}
	}
	// The second time includes the defaults, so nothing may change at all.
	if text2 := uncomment(again); text2 != text {
		t.Errorf("second round trip gave\n%s\nwant\n%s", text2, text)
	}
}

func TestExampleConfigLoads(t *testing.T) {
	c, err := ReadConfig("example1.conf")
	if err != nil {
		t.Fatal(err)
	}
	if err := new(Parameters).Load(c); err != nil {
		t.Fatal(err)
	}
}

// Numbers in the CSV are rounded to three decimal places, or to three
// significant digits when that would lose a small rate altogether.
func TestFormatRounded(t *testing.T) {
	tests := []struct {
		v    float64
		want string
	}{
		{0, "0"},
		{0.5883187349452544, "0.588"},
		{1.0 / 3, "0.333"},
		{0.1, "0.1"},
		{0.0008, "0.0008"},          // three places would round this up
		{0.0001, "0.0001"},          // and this away altogether
		{0.00083712649, "0.000837"}, // three significant digits, not three places
		{0.0000123456, "1.23e-05"},  // still a number the parser reads back
		{1.5, "1.5"},
		{48, "48"},
		{47.318294857, "47.318"},
		{1e9, "1000000000"}, // no trailing .000
	}
	for _, tt := range tests {
		if got := formatRounded(tt.v); got != tt.want {
			t.Errorf("formatRounded(%v) = %q, want %q", tt.v, got, tt.want)
		}
		if _, err := parseNumber(formatRounded(tt.v)); err != nil {
			t.Errorf("formatRounded(%v) = %q, which does not parse: %v", tt.v, formatRounded(tt.v), err)
		}
	}
}
