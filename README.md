# PDC-CCP

SmogCast, Phase 1: a 48-hour PM2.5 smog forecast for a 120 km x 120 km area around Lahore.
CC425 Parallel and Distributed Computing, Complex Computing Problem 1 (Fall 2026).

Phase 1 is the analysis and a correct, measured **serial** program. OpenMP, MPI and CUDA versions come in Phase 2.

## 1. What is in this repository

| Path | Contents |
|---|---|
| `01_Problem_Analysis.pdf` | problem, stakeholders, requirements, conflicts, acceptance criteria, assumptions, open questions with sensitivity tests |
| `02_Decomposition_Design.pdf` | dependency analysis, double buffering, halo width, reductions, partition diagram, Foster's four steps, OpenMP/MPI/CUDA plans, rejected alternatives |
| `03_Serial_Baseline/` | the serial C program, tests, configuration, our synthetic data generator, sample output, scripts |
| `04_Baseline_Performance.pdf` | platform, timing method, timings (minimum and average), profile, performance model, Amdahl bound, predicted speedups |
| `Contribution_Log.pdf` | blank template; the group fills it in |
| `docs/` | markdown sources of the PDFs and the scripts that build them |

Inside `03_Serial_Baseline/`:

| Path | Contents |
|---|---|
| `src/smogcast.h` | shared types and function declarations |
| `src/model.c` | grid storage, time-step rule, boundary fill, the stencil `step()` |
| `src/stats.c` | hourly district statistics and top-20 hotspots |
| `src/io.c` | configuration file and input CSV loading, with input checks |
| `src/forecast.c` | the time loop: fill halo, step, swap, hourly reductions |
| `src/generator.c`, `src/gen_data.c` | our synthetic input generator and its command-line program |
| `src/serial.c` | the main program: load, run, write outputs and timings |
| `tests/test_smogcast.c` | 230 checks, mostly hand-computed cases |
| `config/tier_S.cfg`, `tier_M.cfg` | the two Phase 1 tiers; `tier_L.cfg` is used only to test the performance model |
| `run.sh` | build, test, generate inputs, run S and M, compare with `sample_output/` |
| `bench.sh`, `sensitivity.sh` | timing runs and assumption-sensitivity runs |
| `sample_output/` | reference outputs of tiers S and M (member 0) |
| `results/` | raw timing CSVs, profiler output, sensitivity results |

## 2. Build and run

Requirements: a C11 compiler (`cc`, `gcc` or `clang`), `make`, a POSIX shell. No libraries beyond the C standard library and `libm`.

```
cd 03_Serial_Baseline
make                                  # builds bin/serial and bin/gen_data
make test                             # runs the tests: expect "230 checks, 0 failures"
./bin/gen_data config/tier_S.cfg      # writes the synthetic inputs to data/S
./bin/serial config/tier_S.cfg        # runs 48 hours, writes out/S/ and prints a summary
```

Use `config/tier_M.cfg` for the 250 m tier (about 1.1 s on an Apple M2).

Outputs (in `out/<tier>/`):

| File | Contents |
|---|---|
| `hourly_stats.csv` | for each hour 1..48 and each district 0..8 plus `all`: mean, max, population-weighted exposure, cell count, cells above 150 and above 250 µg/m³ |
| `hotspots.csv` | for each hour the 20 highest cells: rank, row, column, x and y in km, value |
| `final_field.csv` | the concentration field after 48 hours (ny rows of nx values, south row first) |
| `summary.txt` | grid, time step, cell updates, field checksum and the timings of that run |

## 3. Reproduce every reported result

```
cd 03_Serial_Baseline
./run.sh                 # clean build, tests, inputs, tiers S and M; checks the outputs
                         # are byte-identical to sample_output/ (exit code 0 if so)
./bench.sh S 10          # 10 timed runs -> results/timings_S.csv, prints minimum and average
./bench.sh M 10
./bin/gen_data config/tier_L.cfg && ./bench.sh L 3   # model check, about 2 minutes
./sensitivity.sh         # results/sensitivity_S.csv and results/exceedance_S.csv
```

To rebuild the PDFs (needs Python 3 with `reportlab`, `matplotlib` and `numpy`, and the macOS Arial and Menlo fonts). `figures.py` reads `data/S` and the timing results, so run `run.sh` first:

```
(cd 03_Serial_Baseline && ./run.sh)
python docs/figures.py
python docs/build_pdfs.py
```

Timings depend on the machine and its load; the outputs do not (fixed seed, no `-ffast-math`). The timings inside `sample_output/*/summary.txt` come from one single run straight after a clean build (a cold run), so they are slower than the benchmark numbers in `04_Baseline_Performance.pdf`, which come from `results/*.csv`.

## 4. The model in one paragraph

Each cell holds a PM2.5 concentration C. Every time step, every cell is updated from its old value and its four side neighbours: `C_new = C + dt * [K * (up + down + left + right - 4C) / dx² - A - λC + S]`, where A is first-order upwind advection by the hourly wind (u, v), K = 50 m²/s, λ = 1/86,400 s⁻¹ and S the emission. The new values go to a second grid, and the two grids are swapped after each step. The time step is the largest `3600/n` (n whole) that satisfies `dt ≤ 0.9 / ((|u|max + |v|max)/dx + 4K/dx²)` with |u|, |v| ≤ 3 m/s. Every simulated hour the program computes the district statistics and the top-20 hotspots.

## 5. Data statement

- **The input data are synthetic and made by our own generator** (`src/generator.c`, seed 2026 in the config files). The course handout says the instructor supplies a generator and a reference output; we did not have them. The instructor said in class to use a supplied dataset if one is available and otherwise to create our own, so we did.
- Our program **has not been checked against the instructor's reference test.** When the instructor's data arrive, they replace ours: only `load_inputs()` in `src/io.c` reads input files, and it expects five CSV files (`emission.csv`, `population.csv`, `districts.csv`, `wind.csv`, `east_inflow.csv`; formats in the header of `src/generator.c`).
- The generator makes: emissions from roads, an industrial area, brick kilns and the city; a population grid; 9 districts; hourly winds for 32 ensemble members (member 0 unperturbed, members 1-31 with a random wind error); and a time-varying crop-burning band entering across the eastern boundary. Phase 1 runs member 0 only.
- No real personal, patient, student or citizen data are used anywhere.
- Generated inputs and outputs (`data/`, `out/`, `bin/`) are not stored in the repository; `run.sh` re-creates them.

## 6. Tests

`make test` runs `tests/test_smogcast.c` (230 checks). The expected numbers were worked out by hand and are written in the test comments.

| Test | What it proves |
|---|---|
| steps per hour for tiers S, M, L, XL | the time-step rule gives 25, 109, 320, 800 steps per hour (the work table) |
| time step obeys the stability limit | the chosen dt is stable and is the largest such dt |
| boundary fill | only the halo changes; the east edge gets the inflow |
| diffusion of a spike | 3 x 3 grid: centre 100 becomes 80, side neighbours 5, corners 0 |
| upwind east, west and north winds | each wind direction uses the correct upwind neighbour (10, 18, 28 and 12, 22, 32) |
| decay and source | 100 becomes 101 with λ = 10⁻⁴ s⁻¹, S = 0.02, dt = 100 s |
| uniform field without wind stays uniform | 200 steps of a flat 60 field change nothing |
| step does not write the current grid | double buffering: the old grid is untouched |
| stability and non-negativity | 500 steps of a rough field with the strongest winds stay between 0 and the starting maximum |
| too large a step is detected | 3 times the allowed dt goes negative, so the previous test can fail |
| district statistics, exposure, thresholds | hand-computed means, maxima, exposure and strict "above" counts; the halo is ignored |
| top-20 hotspots and tie rule | highest first; equal values ordered by row, then column |
| CSV and config reading | exact shapes accepted; missing, short, long, non-numeric, unknown or out-of-range input rejected |
| input checks | winds above 3 m/s, unknown districts, negative emissions rejected |
| generator | same seed gives identical files; inputs valid for all 32 members; burning inflow varies by hour |
| whole forecast, clean air | with no sources every hourly statistic stays exactly 60 |
| whole forecast, two hours by hand | a 3-cell row through 6 steps with a wind change at hour 1 matches the fractions worked by hand |
| whole forecast, hourly east inflow | the inflow of hour 1 (150) is used in hour 1: the mean goes from 60 to exactly 90 |

## 7. AI assistance disclosure

The instructor said in class that any AI tool may be used; the course rules ask us to disclose it here. An AI assistant (Anthropic's Claude) was used in this phase, under the students' direction. It was asked to:

- read the two course handouts and list the Phase 1 deliverables and marking points;
- write the serial C program, its tests (test first), the Makefile and the scripts;
- write our own synthetic data generator, because no instructor dataset was available;
- run the builds, tests, timings, profiler and sensitivity runs reported in the documents;
- draft the three PDF reports, this README, the contribution-log template and the figures;
- write private study notes to prepare the group for the viva.

The students are responsible for every submitted line and must review the code and documents before submission; each member must be able to explain all of it in the viva. The group records its own AI use in the AI section of `Contribution_Log.pdf`.

## 8. References

1. CC425 course team, *SmogCast: Phase-wise Student Guidelines* and *CC425 PDC Complex Computing Problems, Fall 2026* (course handouts; not included in this repository).
2. I. Foster, *Designing and Building Parallel Programs*, Addison-Wesley, 1995, chapter 2 (partitioning, communication, agglomeration, mapping).
3. G. M. Amdahl, "Validity of the single processor approach to achieving large scale computing capabilities", *AFIPS Conference Proceedings* 30, 1967.
4. R. J. LeVeque, *Finite Volume Methods for Hyperbolic Problems*, Cambridge University Press, 2002 (first-order upwind method and its stability).
5. G. L. Steele Jr. et al., "Fast splittable pseudorandom number generators" (SplitMix64), *OOPSLA* 2014; used in `src/generator.c`.
6. Apple, *Apple M2 chip* product information (100 GB/s unified memory bandwidth), apple.com newsroom, June 2022.
7. Tools: Apple clang 16, GNU make, macOS `sample`; Python with reportlab, matplotlib and numpy for the PDFs only.
