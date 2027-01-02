package main

import "testing"

func TestParseInitialCell(t *testing.T) {
	got, err := parseInitialCell("1,2,30,4,10_000,0.5")
	want := InitialCell{Row: 1, Col: 2, NumAnimals: 30, NumInfected: 4,
		MedianViralLoad: 10000, SigmaViralLoad: 0.5}
	if err != nil || got != want {
		t.Errorf("got %+v, %v; want %+v", got, err, want)
	}
	for _, tt := range []struct{ text, want string }{
		{"1,2,3", "expected 6"},
		{"1,2,3,4,5,6,7", "expected 6"},
		{"-1,2,30,4,1000,0.5", "not a whole number"},
		{"1,2,3.5,1,1000,0.5", "not a whole number"},
		{"1,2,3,4,1000,0.5", "cannot be larger"},
		{"1,2,30,4,x,0.5", "not a number"},
		{"1,2,30,4,1000,-1", "not a number"},
	} {
		t.Run(tt.text, func(t *testing.T) {
			_, err := parseInitialCell(tt.text)
			checkError(t, err, tt.want)
		})
	}
}

func TestLoadPopulationErrors(t *testing.T) {
	for _, tt := range []struct{ name, text, want string }{
		{"neither", "sim.rows 5\n", "both unset"},
		{"both", minimalPopulation + "init.random.prop_cells 0.5\n", "not both"},
		{"partial random", "init.random.prop_cells 0.5\n", "not set: init.random.mean_animals"},
		{"row outside", "sim.rows 5\ninit.cell 5,0,1,0,0,0\n", ":2: cell (5,0) is outside"},
		{"col outside", "sim.cols 5\ninit.cell 0,5,1,0,0,0\n", ":2: cell (0,5) is outside"},
		{"duplicate", "init.cell 1,1,1,0,0,0\ninit.cell 1,1,2,0,0,0\n", ":2: cell (1,1) is already set on line 1"},
	} {
		t.Run(tt.name, func(t *testing.T) {
			var p Parameters
			checkError(t, p.Load(mustRead(t, tt.text)), tt.want)
		})
	}
}

func TestSetInfectedAnimals(t *testing.T) {
	// Not square, so that mixing up rows and columns shows.
	s := NewSimulation(*mustLoad(t, "sim.rows 3\nsim.cols 5\ninit.cell 1,2,30,4,1000,0\n"))
	if len(s.Cells) != 15 {
		t.Fatalf("got %d cells, want 15", len(s.Cells))
	}
	const target = 1*5 + 2
	for i, cell := range s.Cells {
		want := 0
		if i == target {
			want = 30
		}
		if len(cell.Animals) != want {
			t.Errorf("cell %d has %d animals, want %d", i, len(cell.Animals), want)
		}
	}
	infected := 0
	for _, a := range s.Cells[target].Animals {
		if a.Virions == 0 {
			continue
		}
		infected++
		// Sigma is 0, so all have the median, give or take floating point.
		if a.Virions < 999 || a.Virions > 1000 {
			t.Errorf("infected animal has %d virions, want 1000", a.Virions)
		}
	}
	if infected != 4 {
		t.Errorf("got %d infected animals, want 4", infected)
	}
}

func TestRandomlyPopulate(t *testing.T) {
	const cells = 12
	for _, tt := range []struct {
		name                          string
		propCells, riskCell, riskAnim float64
		populated, infected           bool
	}{
		{"no cells", 0, 1, 1, false, false},
		{"no infected cells", 1, 0, 1, true, false},
		{"no infected animals", 1, 1, 0, true, false},
		{"everything", 1, 1, 1, true, true},
	} {
		t.Run(tt.name, func(t *testing.T) {
			s := &Simulation{Cells: make([]Cell, cells)}
			s.RandomlyPopulate(RandomPopulation{
				PropCellsWithAnimals: tt.propCells,
				MeanAnimals:          20.5, // between whole numbers, so rounding down gives 20
				RiskCellInfected:     tt.riskCell,
				RiskAnimalInfected:   tt.riskAnim,
				MeanVirions:          1000.5,
			})
			var want Summary
			if tt.populated {
				want.Animals = cells * 20
				// Nothing sets a threshold here, so an uninfected animal with
				// no immunity at all is susceptible.
				want.AnimalsSusceptible = cells * 20
			}
			if tt.infected {
				want.CellsInfected = cells
				want.AnimalsInfected = cells * 20
				want.AnimalViralLoad = cells * 20 * 1000
				want.AnimalsSusceptible = 0 // all of them are infected
			}
			if got := s.Analyze(); got != want {
				t.Errorf("got %+v, want %+v", got, want)
			}
		})
	}
}

// gridSim is a simulation of rows x cols empty cells, which the clustering
// tests populate.
func gridSim(rows, cols int) *Simulation {
	s := &Simulation{Cells: make([]Cell, rows*cols)}
	s.Parameters.Sim.Rows, s.Parameters.Sim.Cols = rows, cols
	return s
}

// occupiedNeighbours is the mean number of a populated cell's eight
// neighbours that are populated too, which is what decides whether virus
// spreading to them has anywhere to go.
func occupiedNeighbours(s *Simulation) (mean float64, populated int) {
	rows, cols := s.Parameters.Sim.Rows, s.Parameters.Sim.Cols
	total := 0
	for row := range rows {
		for col := range cols {
			if len(s.Cells[s.Index(row, col)].Animals) == 0 {
				continue
			}
			populated++
			for dr := -1; dr <= 1; dr++ {
				for dc := -1; dc <= 1; dc++ {
					r, c := row+dr, col+dc
					if (dr == 0 && dc == 0) || r < 0 || r >= rows || c < 0 || c >= cols {
						continue
					}
					if len(s.Cells[s.Index(r, c)].Animals) > 0 {
						total++
					}
				}
			}
		}
	}
	if populated == 0 {
		return 0, 0
	}
	return float64(total) / float64(populated), populated
}

// Clustering is the whole point: herds land next to other herds, where
// scattering them over the grid leaves each one alone.
func TestRandomlyPopulateClusters(t *testing.T) {
	const rows, cols, prop = 300, 300, 0.02
	base := RandomPopulation{PropCellsWithAnimals: prop, MeanAnimals: 20.5, ClusterDensity: 0.25}

	scattered := gridSim(rows, cols)
	scattered.RandomlyPopulate(base)
	loose, looseCells := occupiedNeighbours(scattered)

	clustered := gridSim(rows, cols)
	r := base
	r.HerdsPerCluster = 100
	clustered.RandomlyPopulate(r)
	tight, tightCells := occupiedNeighbours(clustered)

	// Scattered, a neighbour is populated with probability prop, so 8 * 0.02.
	if loose > 0.5 {
		t.Errorf("scattered herds have %.2f populated neighbours, want about %.2f", loose, 8*prop)
	}
	// Clustered, a neighbour is populated with about cluster_density.
	if tight < 1 {
		t.Errorf("clustered herds have %.2f populated neighbours, want about %.2f", tight, 8*0.25)
	}
	// Either way the grid holds the herds prop_cells asked for.
	want := rows * cols * prop
	for _, got := range []int{looseCells, tightCells} {
		if float64(got) < want*0.8 || float64(got) > want*1.2 {
			t.Errorf("%d cells are populated, want about %.0f", got, want)
		}
	}
}

// herds_per_cluster 0 leaves placement as it was before clusters existed.
func TestRandomlyPopulateWithoutClustersIsScattered(t *testing.T) {
	const rows, cols, prop = 200, 200, 0.05
	s := gridSim(rows, cols)
	s.RandomlyPopulate(RandomPopulation{
		PropCellsWithAnimals: prop, MeanAnimals: 20.5, ClusterDensity: 0.25,
	})
	mean, populated := occupiedNeighbours(s)
	if mean > 8*prop*2 {
		t.Errorf("herds have %.2f populated neighbours, want about %.2f", mean, 8*prop)
	}
	if want := rows * cols * prop; float64(populated) < want*0.8 || float64(populated) > want*1.2 {
		t.Errorf("%d cells are populated, want about %.0f", populated, want)
	}
}

// A cluster holds about herds_per_cluster herds, so asking for larger ones
// gives fewer, larger patches rather than more herds.
func TestRandomlyPopulateClusterSize(t *testing.T) {
	const rows, cols, prop = 400, 400, 0.02
	small, large := gridSim(rows, cols), gridSim(rows, cols)
	r := RandomPopulation{PropCellsWithAnimals: prop, MeanAnimals: 20.5, ClusterDensity: 0.25}
	r.HerdsPerCluster = 25
	small.RandomlyPopulate(r)
	r.HerdsPerCluster = 400
	large.RandomlyPopulate(r)

	_, smallCells := occupiedNeighbours(small)
	_, largeCells := occupiedNeighbours(large)
	want := rows * cols * prop
	for name, got := range map[string]int{"small": smallCells, "large": largeCells} {
		if float64(got) < want*0.8 || float64(got) > want*1.2 {
			t.Errorf("%s clusters populated %d cells, want about %.0f", name, got, want)
		}
	}
}
