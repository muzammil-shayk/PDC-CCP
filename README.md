# PDC-CCP

SmogCast, Phase 1: a 48-hour PM2.5 smog forecast for a 120 km x 120 km area around Lahore.
CC425 Parallel and Distributed Computing, Complex Computing Problem 1 (Fall 2026).

Phase 1 is the analysis and a correct, measured **serial** program. OpenMP, MPI and CUDA versions come in Phase 2.

## 1. What is in this repository

| Path | Contents |
|---|---|
| `01_Problem_Analysis.pdf` | problem, dataset, stakeholders, requirements, conflicts, acceptance criteria, assumptions, open questions with sensitivity tests |
| `02_Decomposition_Design.pdf` | dependency analysis, double buffering, halo width, reductions, partition diagram, Foster's four steps, OpenMP/MPI/CUDA plans, parallel input reading, rejected alternatives |
| `03_Serial_Baseline/` | the serial C++17 program, tests, configuration, the instructor's dataset generator, sample output, scripts |
| `04_Baseline_Performance.pdf` | platform, timing method, timings (minimum and average), profile, a memory-layout finding, performance model, Amdahl bound, predicted speedups |
| `Contribution_Log.pdf` | blank template; the group fills it in (see section 7) |
| `docs/` | markdown sources of the PDFs and the scripts that build them |

Inside `03_Serial_Baseline/`:

| Path | Contents |
|---|---|
| `src/smogcast.hpp` | shared types (`Grid`, `Config`, `Inputs`, ...) and function declarations |
| `src/model.cpp` | grid storage, time-step rule, halo fill, the stencil `step()` |
| `src/stats.cpp` | hourly district statistics, top-20 hotspots, the 3 x 3 district map |
| `src/io.cpp` | configuration file and input CSV loading, with input checks |
| `src/forecast.cpp` | the time loop: (halo), step, swap, hourly reductions |
| `src/serial.cpp` | the main program: load, run, write outputs and timings |
| `dataset/generate_smogcast_dataset.py` | the instructor's generator, copied unchanged from the dataset guide (only a header comment added) |
| `dataset/make_dataset.py` | runs that generator for another grid size without editing it |
| `dataset/SHA256SUMS` | checksums of the tier S and M inputs our results used |
| `dataset/test_make_dataset.py` | tests of the wrapper (same output as the original script at 64 x 64) |
| `tests/test_smogcast.cpp` | 316 checks, mostly hand-computed cases |
| `config/tier_S.cfg`, `tier_M.cfg` | the two Phase 1 tiers; `tier_L.cfg` is used only to test the performance model |
| `run.sh` | build, test, make the dataset if missing, check its checksums, run S and M, compare with `sample_output/` |
| `bench.sh`, `sensitivity.sh` | timing runs and assumption-sensitivity runs |
| `tools/stencil_sweep.cpp` | the memory-layout experiment of `04_Baseline_Performance.pdf`, section 4 |
| `sample_output/` | reference outputs of tiers S and M |
| `results/` | raw timing CSVs, the tier L prediction, profiler output, sensitivity and layout results, generator times, machine state (`hardware.txt`), the mutation check |

## 2. Build and run

Requirements: a C++17 compiler (`c++`, `g++` or `clang++`), `make`, a POSIX shell, and Python 3 (standard library only) for the dataset generator.

**Languages.** The forecast program, its tests and the layout tool are C++17 (plain structs, `std::vector`, `std::string` and free functions; C `printf`-style output so the files keep exactly the same text). Python is used only where it is needed: the instructor's dataset generator (`dataset/generate_smogcast_dataset.py`, kept unchanged), its small wrapper `dataset/make_dataset.py` and the wrapper's test. `docs/figures.py` and `docs/build_pdfs.py` are optional tools that only rebuild the PDF reports; the program never needs them.

```
cd 03_Serial_Baseline
make                                            # builds bin/serial
make test                                       # runs the tests: expect "316 checks, 0 failures"
python3 dataset/make_dataset.py 64 64 data/S    # the instructor's dataset at 64 x 64
./bin/serial config/tier_S.cfg                  # runs 48 hours, writes out/S/ and prints a summary
```

For tier M use `python3 dataset/make_dataset.py 256 256 data/M` (about 12 s, 127 MB) and `config/tier_M.cfg` (about 0.65 s on an Apple M2).

**Size limits.** The program refuses a configuration with `nx` or `ny` above 4,096, `hours` above 240, `hours * nx * ny` above 150,000,000 cell-hours (the input arrays need 24 bytes per cell-hour, so 3.6 GB) or `top_k` above 1,000, and prints the limits. Without them a mistyped value (say `hours = 1000000000`) would make the program fill terabytes of memory until the system stops it. Every size we use fits with room to spare: the largest, 1,024 x 1,024 cells for 48 hours, is 50,331,648 cell-hours (1.2 GB).

Outputs (in `out/<tier>/`):

| File | Contents |
|---|---|
| `hourly_stats.csv` | for each hour 1..48 and each district 0..8 plus `all`: mean, max, population-weighted exposure, cell count, cells above 150 and above 250 µg/m³ |
| `hotspots.csv` | for each hour the 20 highest cells: rank, row, column, x and y in km, value |
| `final_field.csv` | the concentration field after 48 hours (ny rows of nx values, file row 0 first) |
| `summary.txt` | grid, time step, wind maxima, cell updates, field checksum and the timings of that run |

## 3. Reproduce every reported result

```
cd 03_Serial_Baseline
./run.sh                 # clean build, tests, dataset (if missing) + checksum check, tiers S and M;
                         # checks the outputs are byte-identical to sample_output/ (exit code 0 if so)
./bench.sh S 10          # 10 timed runs -> results/timings_S.csv, prints minimum and average
./bench.sh M 10
python3 dataset/make_dataset.py 512 512 data/L && ./bench.sh L 3    # model check
./sensitivity.sh         # results/sensitivity.csv
make bin/stencil_sweep && bin/stencil_sweep 512   # layout experiment, see 04_Baseline_Performance.pdf section 4
```

To rebuild the PDFs (optional tooling, not part of the program; needs Python 3 with `reportlab`, `matplotlib` and `numpy`, and the macOS Arial and Menlo fonts). `figures.py` reads `data/S` and the results, so run `run.sh` first:

```
(cd 03_Serial_Baseline && ./run.sh)
python docs/figures.py
python docs/build_pdfs.py
```

Timings depend on the machine and its load; the outputs do not (fixed seed, no `-ffast-math`). The timings inside `sample_output/*/summary.txt` come from one single run straight after a clean build (a cold run), so they are slower than the benchmark numbers in `04_Baseline_Performance.pdf`, which come from `results/*.csv`.

## 4. The model in one paragraph

Each cell holds a PM2.5 concentration C. Every time step, every cell is updated from its old value and its four side neighbours: `C_new = C + dt * [K * (up + down + left + right - 4C) / dx² - A - λC + S]`, where A is first-order upwind advection using that cell's wind (u, v) for the current hour, K = 50 m²/s, λ = 1/86,400 s⁻¹ and S the emission (the file's hourly value / 3600). The new values go to a second grid, and the two grids are swapped after each step. The time step is the largest `3600/n` (n whole) that satisfies `dt ≤ 0.9 / ((|u|max + |v|max)/dx + 4K/dx²)`, with the largest |u| and |v| found in the data. The halo around the grid keeps each edge cell's starting value (fixed boundary). Every simulated hour the program computes the district statistics and the top-20 hotspots.

## 5. Data statement

- **The input data come from the instructor's dataset generator.** `dataset/generate_smogcast_dataset.py` is the program printed in the instructor's *SmogCast Synthetic Dataset Generation Guide* (section 3), copied without changing a line; we only added a header comment saying where it comes from. Seed 42, 48 hours, Python standard library only.
- **Exact configuration.** The guide's default is 64 x 64 (our tier S). For other sizes the guide says to edit `ROWS` and `COLS`; instead of editing the file, `dataset/make_dataset.py ROWS COLS OUTPUT_DIR` replaces exactly those two lines and the output folder in memory and runs the rest unchanged. Tier S: `64 64 data/S`; tier M: `256 256 data/M`; tier L (model check): `512 512 data/L`. A test checks that the wrapper's 64 x 64 files are byte-identical to running the guide's script directly. We generated the data with Python 3.14.2.
- **Same input for everyone.** `dataset/SHA256SUMS` holds the SHA-256 checksums of the tier S and M files our results used; `run.sh` stops if the regenerated files differ. The generated files themselves (8 MB for S, 127 MB for M) are not stored in the repository; anyone can recreate them with the commands above. The guide asks each group to submit the generator, the exact configuration and the input files or an agreed reference to them; this section and the checksums are that reference.
- **What the files contain and what we use.** `initial_conditions.csv` (starting PM2.5 per cell) and `hourly_forcing.csv` (per hour and cell: emission in µg/m³ per hour, wind u and v, temperature, relative humidity) are both used; temperature and humidity are checked but not used by the model equation. `metadata.json` is not read. The dataset has no district map, no population grid, no ensemble members and no boundary inflow; our choices for these are listed in `01_Problem_Analysis.pdf`, section 5 (9 districts as 3 x 3 blocks, the same population in every cell, one forecast run, fixed boundary values).
- The data are synthetic and "Lahore-inspired", not measured air quality. No real personal, patient, student or citizen data are used anywhere.
- Our program **has not been checked against an instructor reference output**, because none has been supplied.
- Generated inputs and outputs (`data/`, `out/`, `bin/`) are not stored in the repository; `run.sh` re-creates them.

## 6. Tests

`make test` runs `tests/test_smogcast.cpp` (316 checks); `run.sh` also runs `dataset/test_make_dataset.py` (3 tests). The expected numbers were worked out by hand and are written in the test comments. After the tests passed, each input check and guard was broken on purpose in a scratch copy (43 single changes) to confirm that a test fails; 43 of 43 were caught (`results/mutation_check.txt`). An earlier gap (removing only the row half or only the column half of the initial-field order check was not caught) is closed: two test files now each break only one of the two rules.

| Test | What it proves |
|---|---|
| steps per hour, handout table | with 3 m/s winds the rule gives the handout's 25, 109, 320, 800 steps per hour |
| steps per hour, our tiers | with the data's winds: 12 per hour at 1,875 m, 49 at 468.75 m (48 if the largest u were 0.001 m/s lower) |
| time step obeys the stability limit | the chosen dt is stable and is the largest such dt |
| halo from edges | each halo cell gets its edge cell's value; the interior is untouched |
| diffusion of a spike | 3 x 3 grid: centre 100 becomes 80, side neighbours 5, corners 0 |
| upwind, both signs and both directions | each wind direction uses the correct upwind neighbour (10, 18, 28 and 12, 22, 32) |
| each cell uses its own wind | a row with winds +2, -2, +2 gives 10, 22, 28; the wind array is read row by row |
| decay and source | 100 becomes 101 with λ = 10⁻⁴ s⁻¹, S = 0.02, dt = 100 s |
| uniform field without wind stays uniform | 200 steps of a flat 60 field change nothing |
| step does not write the current grid or the halo | double buffering: the old grid and the next grid's halo are untouched |
| stability and non-negativity | 500 steps of a rough field with strong winds stay between 0 and the starting maximum |
| too large a step is detected | 3 times the allowed dt goes negative, so the previous test can fail |
| district statistics, exposure, thresholds | hand-computed means, maxima, exposure and strict "above" counts; with 1 person per cell the exposure equals the mean |
| top-20 hotspots and tie rule | highest first; equal values ordered by row, then column; asking for 0 or fewer does nothing |
| 3 x 3 district blocks | 64 rows split 22 / 21 / 21; district sizes 484, 462, 441 cells |
| reading the initial field | the guide's layout with Windows or Unix line ends is read exactly; wrong header, missing, extra, out-of-order or short rows, NaN, negative values and wrong separators are rejected |
| reading the hourly forcing | emission divided by 3600; every hour and cell lands in the right place; bad order, negative emission, NaN, wind above 30 m/s, impossible temperature or humidity, short, long, missing or extra rows rejected |
| configuration | keys read, defaults kept; unknown keys, unknown boundary rules and impossible sizes rejected |
| size limits | sizes S, M, L and 1,024 x 1,024 accepted; each limit accepted at its value and rejected one above (`hours = 1000000000` too); an impossible array size returns an error instead of crashing |
| loading both files | wind maxima found over all hours and cells (including negative winds); missing files rejected |
| whole forecast, flat field | with no sources every hourly statistic stays exactly 60 |
| whole forecast, two hours by hand | a 3-cell row with a wind change at hour 1 matches the fractions worked by hand (mean 2150/27, then 51520/729) |
| whole forecast, hourly emission | hour 1's emission is used in hour 1: the mean goes from 50 to exactly 86 |
| fixed vs zero-gradient boundary | with a source in the edge cell, one hour gives mean 90 (fixed) and 100 (zero-gradient), both worked by hand |

## 7. AI assistance disclosure

The instructor said in class that any AI tool may be used; the course rules ask us to disclose it here. An AI assistant (Anthropic's Claude) was used in this phase, under the students' direction. It was asked to:

- read the course handouts and the dataset guide, and list the Phase 1 deliverables and marking points;
- copy the instructor's generator from the dataset guide and write the small wrapper that runs it at other grid sizes;
- write the serial program, its tests (test first), the Makefile and the scripts (first in C, then ported to C++17 with byte-identical outputs and the same 294 checks; later 22 checks were added for the size limits, the hotspot guard and the order check, now 316);
- run the builds, tests, timings, profiler, sensitivity runs and the memory-layout experiment reported in the documents;
- draft the three PDF reports, this README, the contribution-log template and the figures;
- write private study notes to prepare the group for the viva.

The students are responsible for every submitted line and must review the code and documents before submission; each member must be able to explain all of it in the viva. The group records its own AI use in the AI section of `Contribution_Log.pdf`.

**Filling in `Contribution_Log.pdf`.** Either edit `docs/src/Contribution_Log.md` and rebuild the PDFs as in section 3 (`python docs/build_pdfs.py`, in a Python virtual environment with `reportlab`, `matplotlib` and `numpy`; it needs the macOS Arial and Menlo fonts, see `FONT_DIR` in that script), or write the same tables in Word and export the PDF over the old one. The log must match the Git history, and the marking rubric (A2.3) checks that **every member has commits** in this repository, so each member commits their own work under their own Git account.

## 8. References

1. CC425 course team, *SmogCast: Phase-wise Student Guidelines*, *CC425 PDC Complex Computing Problems, Fall 2026* and *SmogCast Synthetic Dataset Generation Guide* (course handouts; not included in this repository, except the generator program quoted from the last one).
2. I. Foster, *Designing and Building Parallel Programs*, Addison-Wesley, 1995, chapter 2 (partitioning, communication, agglomeration, mapping).
3. G. M. Amdahl, "Validity of the single processor approach to achieving large scale computing capabilities", *AFIPS Conference Proceedings* 30, 1967.
4. R. J. LeVeque, *Finite Volume Methods for Hyperbolic Problems*, Cambridge University Press, 2002 (first-order upwind method and its stability).
5. Tools: Apple clang 16, GNU make, macOS `sample`, Python 3 (dataset generator); Python with reportlab, matplotlib and numpy for the PDFs only.
