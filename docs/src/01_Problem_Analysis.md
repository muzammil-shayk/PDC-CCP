# 01 Problem Analysis: SmogCast Phase 1

CC425 Parallel and Distributed Computing, Complex Computing Problem 1. Activity A1.1.

## 1. The problem in our own words

Lahore gets heavy winter smog. The city's air-quality cell receives a 48-hour weather forecast at 6 pm and must publish an advisory by 8 pm: how bad PM2.5 will be in each of 9 districts, where the worst spots are, and whether schools in each district should close. The computer run, its post-processing and its output must finish within 60 minutes, so people have one hour to check the result.

SmogCast is the program that makes this forecast. It covers a 120 km x 120 km square around Lahore and splits it into square cells. Each cell holds one number: the PM2.5 concentration in µg/m³. Every time step, each cell's new value is computed from its old value and its four side neighbours (a 5-point stencil). Four physical effects are included:

| Effect | What it means | Term in the update |
|---|---|---|
| Advection | the wind carries smog downwind | `A` (first-order upwind, using the cell's own wind) |
| Diffusion | smog spreads to nearby cells | `K (sum of 4 neighbours - 4 C) / dx²` |
| Decay | particles settle or wash out over time | `- λ C` |
| Emission | traffic and industry add smog | `+ S` |

The update for one cell and one step is:

```
C_new(i,j) = C(i,j) + dt * [ K * (C(i+1,j) + C(i-1,j) + C(i,j+1) + C(i,j-1) - 4 C(i,j)) / dx²
                             - A(i,j) - λ * C(i,j) + S(i,j) ]
```

The time step `dt` must be small enough for the method to stay stable: `dt ≤ 0.9 / ((|u|max + |v|max)/dx + 4K/dx²)` with `K = 50 m²/s`, rounded down so that a whole number of steps fills one hour.

**The input data.** The instructor's *Synthetic Dataset Generation Guide* supplies a Python generator (standard library only, random seed 42). We use it unchanged (`03_Serial_Baseline/dataset/`). For an R x C grid it writes three files:

| File | Contents |
|---|---|
| `initial_conditions.csv` | `row,col,pm25_ug_m3`: the PM2.5 field at the start, one row per cell |
| `hourly_forcing.csv` | `hour,row,col,emission_ug_m3_h,wind_u_m_s,wind_v_m_s,temperature_c,relative_humidity_pct`: one row per hour and cell, 48 hours |
| `metadata.json` | grid size, hours, units, seed |

The data are synthetic and "Lahore-inspired", not measurements. The wind changes from cell to cell and from hour to hour. The guide itself says that the update model, time step, grid resolution, boundary conditions and tolerance must be specified separately; the course handout gives the stencil, K and the time-step rule, and section 5 records our choices for the rest.

![Figure 1. The instructor's dataset at 64 x 64 (tier S) and our result: the starting PM2.5, the emission in hour 8 (the morning traffic peak), our 9 districts (assumption A10), and the field after 48 hours.](inputs_S.png)

**Output, every simulated hour (48 hours):** for each district the mean and maximum concentration, the population-weighted exposure, and the number of cells above 150 and above 250 µg/m³; for the whole area the same numbers plus the 20 worst cells (hotspots). The handout also asks for a probability map from an ensemble of 16 or more forecasts; this dataset has a single forecast (section 6).

**Project objective:** find which grid resolution, ensemble size and computing platform give a forecast that is correct, useful and on time, and defend that choice with measurements. Phase 1 builds and measures the correct serial program that every parallel version will be checked against.

## 2. Problem sizes (the work table)

The guide offers four grid sizes (64, 256, 512 and 1,024 cells a side). We keep the handout's 120 km domain, so the cell size is dx = 120,000 m / N. Steps per hour = the smallest whole number n with 3600/n ≤ dt_max, where dt_max uses the largest |u| and |v| actually present in the data (computed by `steps_per_hour` in `src/model.cpp`, checked by unit tests).

| Tier | Grid | dx | Max u, v (m/s) | dt_max (s) | dt used (s) | Steps per hour |
|---|---|---|---|---|---|---|
| S | 64 x 64 | 1,875 m | 3.398, 1.797 | 318.30 | 300.00 | 12 |
| M | 256 x 256 | 468.75 m | 3.399, 1.800 | 74.99 | 73.47 | 49 |
| L | 512 x 512 | 234.375 m | 3.400, 1.800 | 34.85 | 34.62 | 104 |
| XL | 1,024 x 1,024 | 117.19 m | 3.4, 1.8 (bound) | 15.27 | 15.25 | 236 |

| Tier | Steps in 48 h | Cell updates | Rows in the forcing file | One field (doubles, with halo) |
|---|---|---|---|---|
| S | 576 | 2.36e6 | 196,608 | 0.035 MB |
| M | 2,352 | 1.54e8 | 3,145,728 | 0.53 MB |
| L | 4,992 | 1.31e9 | 12,582,912 | 2.1 MB |
| XL | 11,328 | 1.19e10 | 50,331,648 | 8.4 MB |

S and M are the tiers Phase 1 requires; L is used only to check our performance model. "1.54e8" means 1.54 x 10^8. Tier XL was not generated: its forcing file would hold about 50 million rows (about 2 GB); its wind maxima are the upper bounds of the generator's formulas (2.5 + 0.5 + 0.2 + 0.2 = 3.4 m/s for u, 1.0 + 0.4 + 0.2 + 0.2 = 1.8 m/s for v).

**Differences from the handout's table.** The handout's table (120 x 120 at 1 km up to 2,400 x 2,400 at 50 m) belongs to a different generator and no longer matches our tiers. Three differences matter:

- The grid sizes now come from the dataset guide, so the cell sizes are 1,875 m, 468.75 m, 234.4 m and 117.2 m, not 1 km, 250 m, 100 m and 50 m.
- The handout assumes |u|, |v| ≤ 3 m/s. In this dataset u reaches 3.40 m/s, above that limit, while v stays at or below 1.80 m/s. Using the handout's 3 + 3 m/s would still be stable here (6 > 5.2), but it would rest on an assumption the data break, and it would take more steps than needed (14 instead of 12 per hour for S, 55 instead of 49 for M). We use the real maxima.
- Tier M sits on a knife edge: with |u|max = 3.399 the rule gives 3600/74.99 = 48.006, so 49 steps per hour; had the largest u been 3.398, it would give 47.998, so 48 steps. A test (`test_steps_per_hour_for_our_tiers_and_data_winds`) documents this.

The handout's point still holds: halving dx multiplies the work by more than 4 (S to M: 16 times the cells, 4.1 times the steps, 65 times the updates), because dt shrinks too.

## 3. Stakeholders, needs and conflicts

| Stakeholder | What they need | Conflicts with |
|---|---|---|
| Air-quality cell (client) | A forecast that is on time, defensible and states its uncertainty | Budget: more members and finer cells cost more computer time |
| School Education Department | A clear yes/no per district by 8 pm; every false alarm costs a school day | Health side, which prefers caution |
| Hospitals and health department | Early warning; hotspots near clinics and schools | Coarse grids that blur hotspots |
| Citizens (public app) | Simple, honest maps; never a false "all clear" | Officials who want one single number |
| Industry and traffic police | Emission curbs only when the evidence is strong | Precautionary closures |
| University computing centre | Jobs within the node-hour cap; GPU only 30 minutes of the window | Every request for more resolution or members |
| Course team (us) | A design we can build, test and explain in a viva | Wish for the biggest, finest run |

**The main conflicts, with numbers.**

1. **Timeliness vs resolution vs members (R1, R2, R3, R6).** Measured serial time for one 48-hour run on our laptop: 0.65 s at tier M and 5.78 s at tier L (document 04). The client wants 100 m or finer near schools; none of the guide's sizes reaches that over 120 km (1,024 cells gives 117 m). A 1,200 x 1,200 grid (100 m) is predicted to take 31 to 41 s per run and a 2,400 x 2,400 grid (50 m) 4 to 6 minutes (document 04, section 5). With 16 members at 50 m that is 66 to 92 minutes serially, over the 60-minute window; at 100 m, 32 members take 17 to 22 minutes. Something has to give: fewer members, a coarser grid, a nested grid, or parallel hardware.
2. **Schools vs health.** A low threshold or a low probability cut-off closes schools more often (more false alarms); a high one risks a hazardous day with schools open. The client example thresholds are 150 and 250 µg/m³, but nobody has said what probability should trigger a closure.
3. **Citizens vs officials.** A single number hides uncertainty; a probability map is honest but harder to read.
4. **Industry vs precaution.** Curbs need hotspot evidence, which needs fine resolution, which needs more computing.
5. **GPU window vs run window.** The GPU is guaranteed for only 30 of the 60 minutes, so a GPU-only plan must fit in 30 minutes or fall back to the CPU.
6. **Reading the input is now a cost of its own.** The forcing file is large (126 MB at tier M, 508 MB at tier L, about 2 GB at XL) and parsing it takes 73% of the tier M run (document 04). A plan that only speeds up the stencil cannot meet a tight deadline.

## 4. Requirements and measurable acceptance criteria

| Req. | Requirement | Acceptance criterion (how we test it) |
|---|---|---|
| R1 | Timeliness | Wall-clock time from the start of input reading to the last output file is at most 60 minutes on the course platform. Measured with the program's own monotonic timer over at least 3 runs; the **slowest** run must pass, because a deadline must hold every day, not only on a good day. |
| R2 | Resolution | District statistics from a grid of 250 m or finer; hotspots near schools from 100 m or finer (a 1,200 x 1,200 grid, or a nested fine grid over the city core). The required Phase 1 tiers (1,875 m and 468.75 m) do not meet R2; they are for correctness and cost. |
| R3 | Uncertainty | At least 16 ensemble members. For each cell and threshold, the probability of exceedance = (members above the threshold) / (number of members), in steps of 1/16 or finer. Needs ensemble inputs, which this dataset does not contain (section 6). |
| R4 | Correctness | (a) The serial program passes all hand-computed tests (README section 6) and keeps every value ≥ 0. (b) Each parallel version matches the serial final field within a relative error of 10^-10 per cell (proposed; to be justified with measured round-off in Phase 2). (c) Threshold counts must match exactly, except cells whose serial value is within 10^-6 µg/m³ of a threshold; those are listed separately as "borderline" and counted with the serial value. |
| R5 | Outputs | Every hour 1..48: one row per district plus one for the whole area (mean, max, exposure, cells above 150, cells above 250) and 20 hotspot rows. A 1 km exceedance map for the public app (Phase 2/3, needs the ensemble). |
| R6 | Resources | Total CPU node-hours within the cap (value not yet given); GPU use at most 30 minutes per forecast. Logged per run. |
| R7 | Communication | A two-page advisory brief with the uncertainty shown (Phase 3). |
| R8 | Input integrity | The program refuses an input file with a wrong header, missing, extra or out-of-order rows, non-numbers, NaN, or out-of-range values, and names the file and row. The inputs used for our results are byte-identical to the generator's output (SHA-256 sums in `dataset/SHA256SUMS`, checked by `run.sh`). |

## 5. Assumptions and why they are reasonable

Where neither the handout nor the dataset guide gives the information, we made a choice, recorded it and, where cheap, measured how much it matters (section 6).

| No. | Assumption | Why it is reasonable |
|---|---|---|
| A1 | **Input data come from the instructor's generator**, copied unchanged from the dataset guide (seed 42). Sizes other than 64 x 64 are made by a small wrapper that only replaces the guide's `ROWS`, `COLS` and output folder, as the guide instructs. Tier S = 64 x 64, tier M = 256 x 256 (the guide's "Small" and "Medium"). | The instructor said in class to use a supplied dataset when one is available. A test checks that the wrapper's 64 x 64 output is byte-identical to running the guide's script directly. |
| A2 | The domain stays 120 km x 120 km, so dx = 120,000 / N metres. | The guide leaves the resolution open; the handout fixes the domain size. |
| A3 | File row r is grid row r + 1 and file column c is grid column c + 1. A positive u blows towards higher column numbers ("east"), a positive v towards higher row numbers ("north"). | The guide calls u the horizontal and v the vertical component. In this dataset u and v are always positive (u 1.60 to 3.40, v 0.20 to 1.80 m/s), so the upwind cell is always the west and the south neighbour; the code still handles both signs (tested). |
| A4 | The time step uses the largest absolute values of u and v found in the forcing file, over all cells and hours. | The rule needs the maxima; the data exceed the handout's 3 m/s for u (section 2). One dt for the whole run keeps every hour on a whole number of steps. |
| A5 | Emissions are given per hour; the model term S is per second, so S = emission / 3600. Hour h's emission and winds apply to every step inside hour h (the file's hour 0 is the first hour after 6 pm). | Units must match `dt` in seconds. The guide gives one record per hour. |
| A6 | **Temperature and relative humidity are read and range-checked, but the model does not use them.** | The handout's update equation has no temperature or humidity term, and the guide says the specification must define how they are used; ours does not. They are ready for a model that needs them. |
| A7 | The initial field is the file's `initial_conditions.csv` (27.5 to 142.6 µg/m³ at tier S). | Supplied by the dataset. |
| A8 | **Boundary: fixed value (Dirichlet).** The halo cell next to each edge cell holds that edge cell's initial value for the whole run. | Neither document gives a boundary rule. A fixed value is the simplest rule and keeps the clean outside air the data start with. We also ran a zero-gradient rule (the halo copies the current edge cell every step); section 6 shows the difference. |
| A9 | Decay rate λ = 1/86,400 s^-1 (an e-folding lifetime of one day). | Not given. Fine particles stay airborne for days in calm winter air; one day is a cautious middle value. Section 6 shows how much it matters. |
| A10 | **Districts are 9 blocks of the grid, 3 x 3.** Each band holds 3 x row / N rows (integer division): 22, 21 and 21 rows at N = 64. | The dataset has no district map. Blocks are simple, cover every cell once, and are the same rule at every grid size. |
| A11 | **Population is the same in every cell (1 per cell)**, so the population-weighted exposure equals the plain mean. | The dataset has no population grid. The exposure column is kept so that a real population grid can replace ours without code changes; until then it carries no extra information, and we say so. |
| A12 | One forecast run, no ensemble members. | The dataset contains a single set of winds. |
| A13 | "Above a threshold" means strictly greater (C > 150). | Needed so serial and parallel versions count the same way. |
| A14 | Input ranges accepted: emission ≥ 0, u and v between -30 and 30 m/s, temperature -40 to 60 °C, humidity 0 to 100 %, initial PM2.5 ≥ 0. | Wide enough for any real weather; a corrupt value (for example 3,000 m/s) would otherwise silently force thousands of steps per hour. |
| A15 | All values are 64-bit doubles. | Gives a clean serial reference for Phase 2 comparisons. |

**A property of the dataset we noticed.** The generator places its pollution hotspots at fixed cell numbers (for example row 30, column 48), not at fixed kilometres, and its smooth patterns also use cell numbers. A bigger grid is therefore not a finer view of the same city: at 256 x 256 the polluted area sits in the first 70 or so rows and columns, the south-west corner of the domain. Tiers S and M are good for correctness and timing, but their forecasts should not be compared as "the same day at two resolutions".

## 6. Open questions and how sensitive the answer is

The client has not said how accurate the forecast must be, how many members are needed, or whether a nested grid is acceptable. We tested how much our own assumptions move the answer with `03_Serial_Baseline/sensitivity.sh` (all numbers from that run, `results/sensitivity.csv`). "Base" is the fixed boundary with λ = 1/(1 day); each other row changes one setting. "Peak mean" is the highest hourly whole-area mean over the 48 hours; "top district" the highest hourly district mean; "top cell" the highest single cell; "districts > 150" the number of district-hours with a mean above 150; "max change" the largest difference of any final-field cell from the base run.

| Tier | Setting | Mean, hour 48 | Peak mean | Top district | Top cell | Districts > 150 | Max change |
|---|---|---|---|---|---|---|---|
| S | base | 48.37 | 66.32 | 98.85 | 137.87 | 0 | 0 |
| S | zero-gradient | 46.49 | 72.08 | 98.86 | 137.87 | 0 | 13.14 |
| S | λ = 0 | 58.47 | 80.86 | 124.55 | 155.82 | 0 | 27.82 |
| S | λ = 1/(2 days) | 53.05 | 73.00 | 108.30 | 140.73 | 0 | 12.35 |
| S | λ = 1/(12 h) | 40.76 | 60.70 | 94.88 | 132.32 | 0 | 17.88 |
| M | base | 39.92 | 47.53 | 53.83 | 123.95 | 0 | 0 |
| M | zero-gradient | 39.66 | 53.31 | 58.00 | 123.95 | 0 | 14.47 |
| M | λ = 0 | 48.38 | 58.53 | 72.41 | 129.18 | 0 | 24.21 |
| M | λ = 1/(2 days) | 43.85 | 52.53 | 61.90 | 126.54 | 0 | 10.66 |
| M | λ = 1/(12 h) | 33.55 | 39.47 | 51.95 | 118.94 | 0 | 15.06 |

All values in µg/m³. What this tells us:

- **With this dataset no district ever reaches 150 µg/m³**, under any setting we tried: the school-closure decision is "no" in all 9 x 48 = 432 district-hours. The highest single cells are in the first hour (the starting hotspots), which then spread and fade. Only with no decay at all do some cells pass 150 (50 cell-hours at tier S). So the threshold outputs are tested by hand-computed cases (README section 6), not exercised by the real data.
- **The boundary rule matters about as much as the decay rate.** Switching to zero-gradient raises the peak whole-area mean by 5.8 µg/m³ at both tiers (S: 66.3 to 72.1; M: 47.5 to 53.3) and moves some final cells by 13 to 14 µg/m³. Changing the lifetime from 1 day to 12 hours lowers the peak mean by 5.6 (S) and 8.1 (M). Because the wind always comes from the west and south at about 2.5 m/s, air crosses the 120 km domain in about 13 hours, so whatever the boundary feeds in fills a large part of the map by hour 48.
- **No decay** changes the answer most (final cells by up to 28 µg/m³).

| Open question | Our working answer | How sensitive |
|---|---|---|
| Boundary rule | Fixed (initial edge values) | Peak mean ±5.8 µg/m³; final cells up to 14 µg/m³ |
| Decay rate λ | 1-day lifetime | Peak mean 60.7 to 80.9 µg/m³ (S) across the range tried |
| Districts and population | 3 x 3 blocks, uniform population | Exposure equals the mean until real data arrive |
| Ensemble members (R3) | None in this dataset; ask the instructor whether members will be supplied or whether we should perturb the winds ourselves | Decides whether R3 can be met at all |
| Required accuracy | Proposed: district means within ±10% of a reference | Unknown until a reference exists |
| Instructor's reference output | Not received; our sample outputs are reproducible from the fixed seed | Baseline must be re-checked when received |
| Course platform: cores, GPU model, node-hour cap | Unknown | Changes every platform prediction in document 04 |
| Probability that triggers a school closure | 0.5 proposed | Changes the false-alarm rate directly |

## 7. The trade-off space

The decision has three knobs: **resolution** (the grid size), **ensemble size** (1, 16, 32) and **platform** (serial, OpenMP, MPI, CUDA, or a mix). Work grows with cells x steps x members, and steps grow as the cells shrink. Measured serial times per run on our laptop: tier S 0.036 s, tier M 0.65 s, tier L 5.78 s. Two findings shape the plan:

1. At tiers S and M, **reading the CSV input takes most of the time** (85% and 73%), so a parallel stencil alone cannot give a large speedup (Amdahl, document 04). Input reading must be part of the parallel design, or the input must be converted once to a faster format.
2. At fine grids the stencil takes over again: at 50 m (2,400 x 2,400) one run is predicted at 4 to 6 minutes, so 16 members serially would miss the 60-minute window.

Phase 2 and 3 will measure how far parallel versions move these numbers, and Phase 3 will recommend one configuration, including a case where we should **not** parallelise (the 64 x 64 quick-look run already takes 0.036 s).
