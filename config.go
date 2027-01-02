package main

import (
	"fmt"
	"io"
	"math"
	"math/rand/v2"
	"os"
	"reflect"
	"strconv"
	"strings"
)

// ParamGroup is anything that owns configuration variables: the simulation
// settings, the initial population, and each event. Its variables are the
// fields of the struct that Params points to that carry a cfg tag. Their names
// in the configuration file are Name() + "." + the tag, e.g. leak.mean_prop.
// A field may carry a default tag; one without a default is required whenever
// its group is used.
type ParamGroup interface {
	Name() string
	Params() any
}

// Spec is one line of the configuration file: name value, or name lo hi dist.
type Spec struct {
	IsText bool // true for the textParams, which only use Text
	Text   string
	Value  float64
	Lo     float64
	Hi     float64
	Dist   string // "" when the line gives a value
	Line   int    // 0 for a default
}

// textParams are the variables whose value is text rather than a number. The
// value is the rest of the line, so it may contain spaces, or be empty.
var textParams = map[string]bool{
	"sim.name":          true,
	"sim.description":   true,
	"sim.before_events": true,
	"sim.during_events": true,
	"sim.after_events":  true,
}

var distributions = map[string]bool{
	"uniform":   true,
	"normal":    true,
	"lognormal": true,
}

// Draw returns the spec's value or, if it has a distribution, a random draw
// from it. For normal and lognormal, lo and hi are read as a 95% interval (on
// the log scale for lognormal). Normal draws below zero are redrawn.
func (sp Spec) Draw() float64 {
	switch sp.Dist {
	case "":
		return sp.Value
	case "uniform":
		return sp.Lo + rand.Float64()*(sp.Hi-sp.Lo)
	case "normal":
		mean := (sp.Lo + sp.Hi) / 2
		sd := (sp.Hi - sp.Lo) / 3.92
		for {
			// lo >= 0, so at most about 1 draw in 40 is below zero.
			if v := mean + sd*rand.NormFloat64(); v >= 0 {
				return v
			}
		}
	case "lognormal":
		return LogNormalFromInterval(sp.Lo, sp.Hi).Rand()
	}
	panic("unknown distribution " + sp.Dist) // parseSpec rejects these
}

// String formats the spec as it appears in a configuration file, after the name.
func (sp Spec) String() string {
	switch {
	case sp.IsText:
		return sp.Text
	case sp.Dist != "":
		return formatNumber(sp.Lo) + " " + formatNumber(sp.Hi) + " " + sp.Dist
	}
	return formatNumber(sp.Value)
}

// Config is the parsed configuration file.
type Config struct {
	Path         string
	Specs        map[string]Spec
	InitialCells []InitialCell
}

// parseNumber parses a number, which may contain underscores. No variable makes
// sense below zero, so negative numbers are errors, as are NaN and infinity.
func parseNumber(s string) (float64, error) {
	v, err := strconv.ParseFloat(strings.ReplaceAll(s, "_", ""), 64)
	if err != nil || math.IsNaN(v) || math.IsInf(v, 0) || v < 0 {
		return 0, fmt.Errorf("%q is not a number that is zero or more", s)
	}
	return v, nil
}

func formatNumber(v float64) string {
	return strconv.FormatFloat(v, 'f', -1, 64)
}

// formatRounded formats v for the CSV, where a number is read rather than
// parsed and the sixteen digits of a draw are noise. Three decimal places are
// enough for a number above 1, but a rate can be far smaller than that, and
// three places would turn death.risk of 0.0008 into 0.001 and
// vaccinate.start_prevalence of 0.0001 into nothing at all. So a number below
// 1 gets three significant digits instead, and trailing zeroes are dropped.
//
// Echoing a configuration back uses formatNumber, not this: there the exact
// value is the point, and WriteComments has to round trip.
func formatRounded(v float64) string {
	format, precision := byte('f'), 3
	if v != 0 && math.Abs(v) < 1 {
		format, precision = 'g', 3 // three significant digits, not three places
	}
	s := strconv.FormatFloat(v, format, precision, 64)
	if strings.ContainsRune(s, '.') && !strings.ContainsAny(s, "eE") {
		s = strings.TrimSuffix(strings.TrimRight(s, "0"), ".")
	}
	return s
}

// parseSpec parses what follows the name of a variable: value, or lo hi dist.
func parseSpec(name, text string) (sp Spec, err error) {
	if textParams[name] {
		return Spec{IsText: true, Text: text}, nil
	}
	f := strings.Fields(text)
	switch len(f) {
	case 1:
		if sp.Value, err = parseNumber(f[0]); err != nil {
			return sp, fmt.Errorf("%s: bad value: %v", name, err)
		}
	case 3:
		if sp.Lo, err = parseNumber(f[0]); err != nil {
			return sp, fmt.Errorf("%s: bad lo: %v", name, err)
		}
		if sp.Hi, err = parseNumber(f[1]); err != nil {
			return sp, fmt.Errorf("%s: bad hi: %v", name, err)
		}
		sp.Dist = f[2]
		if !distributions[sp.Dist] {
			return sp, fmt.Errorf("%s: unknown distribution %q (use uniform, normal or lognormal)", name, sp.Dist)
		}
		if sp.Lo > sp.Hi {
			return sp, fmt.Errorf("%s: lo (%g) is greater than hi (%g)", name, sp.Lo, sp.Hi)
		}
		if sp.Dist == "lognormal" && sp.Lo == 0 {
			return sp, fmt.Errorf("%s: lognormal needs lo > 0", name)
		}
	default:
		return sp, fmt.Errorf("%s: expected 'name value' or 'name lo hi dist', got %d fields", name, len(f)+1)
	}
	return sp, nil
}

// ReadConfig parses a configuration file. Blank lines and anything after a #
// are ignored. Each other line is either
//
//	name value
//	name lo hi dist
//	init.cell row,col,num_animals,num_infected,median_viral_load,sigma_viral_load
//
// init.cell may appear any number of times; every other name at most once.
func ReadConfig(path string) (*Config, error) {
	data, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}
	c := &Config{Path: path, Specs: map[string]Spec{}}
	for i, line := range strings.Split(string(data), "\n") {
		n := i + 1
		fail := func(format string, a ...any) (*Config, error) {
			return nil, fmt.Errorf("%s:%d: %s", path, n, fmt.Sprintf(format, a...))
		}
		if j := strings.IndexByte(line, '#'); j >= 0 {
			line = line[:j]
		}
		f := strings.Fields(line)
		if len(f) == 0 {
			continue
		}
		name := f[0]
		if name == "init.cell" {
			if len(f) != 2 {
				return fail("init.cell takes one comma-separated value")
			}
			ic, err := parseInitialCell(f[1])
			if err != nil {
				return fail("init.cell: %v", err)
			}
			ic.Line = n
			c.InitialCells = append(c.InitialCells, ic)
			continue
		}
		if prev, dup := c.Specs[name]; dup {
			return fail("%s is already set on line %d", name, prev.Line)
		}
		sp, err := parseSpec(name, strings.TrimSpace(strings.TrimSpace(line)[len(name):]))
		if err != nil {
			return fail("%v", err)
		}
		sp.Line = n
		c.Specs[name] = sp
	}
	return c, nil
}

// param is one configuration variable: a field of a ParamGroup's struct.
type param struct {
	name       string
	field      reflect.Value
	def        string
	hasDefault bool
}

// params returns every configuration variable of the groups, in order.
func params(groups ...ParamGroup) []param {
	var ps []param
	for _, g := range groups {
		v := reflect.ValueOf(g.Params()).Elem()
		for i := range v.NumField() {
			tag := v.Type().Field(i).Tag
			if name := tag.Get("cfg"); name != "" {
				def, ok := tag.Lookup("default")
				ps = append(ps, param{g.Name() + "." + name, v.Field(i), def, ok})
			}
		}
	}
	return ps
}

// spec returns the setting for p: the one in the configuration file or, failing
// that, its default. The second result is false if there is neither.
func (c *Config) spec(p param) (Spec, bool) {
	if sp, ok := c.Specs[p.name]; ok || !p.hasDefault {
		return sp, ok
	}
	sp, err := parseSpec(p.name, p.def)
	if err != nil {
		panic("bad default tag: " + err.Error()) // a mistake in the code
	}
	return sp, true
}

// set sets p's field from sp, drawing from its distribution if it has one.
// Draws for a whole number variable are rounded.
func (p param) set(sp Spec) error {
	switch p.field.Kind() {
	case reflect.String:
		p.field.SetString(sp.Text)
	case reflect.Int:
		v := sp.Draw()
		if sp.Dist == "" && v != math.Trunc(v) {
			return fmt.Errorf("%s must be a whole number, got %g", p.name, v)
		}
		p.field.SetInt(int64(math.Round(v)))
	case reflect.Float64:
		p.field.SetFloat(sp.Draw())
	default:
		return fmt.Errorf("%s: unsupported field type %s", p.name, p.field.Kind())
	}
	return nil
}

// checkNames returns an error for the first variable in the configuration file
// that is not one of ps.
func (c *Config) checkNames(ps []param) error {
	known := map[string]bool{}
	for _, p := range ps {
		known[p.name] = true
	}
	first, line := "", 0
	for name, sp := range c.Specs {
		if !known[name] && (first == "" || sp.Line < line) {
			first, line = name, sp.Line
		}
	}
	if first != "" {
		return fmt.Errorf("%s:%d: unknown variable %s", c.Path, line, first)
	}
	return nil
}

// Apply sets every variable of the groups: from the configuration file if it
// is there (drawing from its distribution if it has one), otherwise from its
// default. A variable in the file that no group has is an error, and so is a
// distribution for a sim variable.
func (c *Config) Apply(groups []ParamGroup) error {
	ps := params(groups...)
	if err := c.checkNames(ps); err != nil {
		return err
	}
	for _, p := range ps {
		sp, ok := c.spec(p)
		if !ok {
			continue
		}
		if sp.Dist != "" && strings.HasPrefix(p.name, "sim.") {
			return fmt.Errorf("%s:%d: %s cannot have a distribution", c.Path, sp.Line, p.name)
		}
		if err := p.set(sp); err != nil {
			return fmt.Errorf("%s:%d: %v", c.Path, sp.Line, err)
		}
	}
	return nil
}

// Sampled returns the names and current values of the variables of the groups
// that have a distribution in the configuration file.
func (c *Config) Sampled(groups []ParamGroup) (names, values []string) {
	for _, p := range params(groups...) {
		if c.Specs[p.name].Dist == "" {
			continue
		}
		names = append(names, p.name)
		if p.field.Kind() == reflect.Int {
			values = append(values, strconv.FormatInt(p.field.Int(), 10))
		} else {
			values = append(values, formatRounded(p.field.Float()))
		}
	}
	return names, values
}

// GroupUsed reports whether the configuration file sets any variable of g.
func (c *Config) GroupUsed(g ParamGroup) bool {
	prefix := g.Name() + "."
	for name := range c.Specs {
		if strings.HasPrefix(name, prefix) {
			return true
		}
	}
	return false
}

// Missing returns the variables of g that have no default and that the
// configuration file does not set.
// Missing returns the variables of the group that the configuration does not
// set. A variable with a default is not among them: a default is what makes a
// variable optional, which is how a group can gain one without every
// configuration written before it stopping to work.
func (c *Config) Missing(g ParamGroup) []string {
	var missing []string
	for _, p := range params(g) {
		if _, ok := c.spec(p); !ok && !p.hasDefault {
			missing = append(missing, p.name)
		}
	}
	return missing
}

// WriteComments writes the configuration as comments: "# " followed by a line
// in configuration file format, for every variable that c sets or that has a
// default, and for every init.cell. Removing the "# " gives a configuration
// file equivalent to c.
func (c *Config) WriteComments(w io.Writer, groups []ParamGroup) error {
	for _, p := range params(groups...) {
		if sp, ok := c.spec(p); ok {
			if _, err := fmt.Fprintln(w, strings.TrimSpace("# "+p.name+" "+sp.String())); err != nil {
				return err
			}
		}
	}
	for _, ic := range c.InitialCells {
		if _, err := fmt.Fprintf(w, "# %s\n", ic); err != nil {
			return err
		}
	}
	return nil
}
