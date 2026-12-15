# 01 Problem Analysis: SmogCast Phase 1

CC425 Parallel and Distributed Computing, Complex Computing Problem 1. Activity A1.1.

## 1. The problem in our own words

Lahore gets heavy winter smog. The city's air-quality cell receives a 48-hour wind forecast at 6 pm and must publish an advisory by 8 pm: how bad PM2.5 will be in each of 9 districts, where the worst spots are, and whether schools in each district should close. The computer run, its post-processing and its output must finish within 60 minutes, so people have one hour to check the result.

SmogCast is the program that makes this forecast. It covers a 120 km x 120 km square around Lahore and splits it into square cells. Each cell holds one number: the PM2.5 concentration in µg/m³. Every time step, each cell's new value is computed from its old value and its four side neighbours (a 5-point stencil). Four physical effects are included:

| Effect | What it means | Term in the update |
|---|---|---|
| Advection | the wind carries smog downwind | `A` (first-order upwind) |
| Diffusion | smog spreads to nearby cells | `K (sum of 4 neighbours - 4 C) / dx²` |
| Decay | particles settle or wash out over time | `- λ C` |
| Emission | traffic, factories and brick kilns add smog | `+ S` |

Smog from crop burning east of the city enters across the eastern edge, so the boundary inflow is part of the problem. The update for one cell and one step is:

```
C_new(i,j) = C(i,j) + dt * [ K * (C(i+1,j) + C(i-1,j) + C(i,j+1) + C(i,j-1) - 4 C(i,j)) / dx²
                             - A(i,j) - λ * C(i,j) + S(i,j) ]
```

The time step `dt` must be small enough for the method to stay stable: `dt ≤ 0.9 / ((|u|max + |v|max)/dx + 4K/dx²)` with `|u|, |v| ≤ 3 m/s` and `K = 50 m²/s`, rounded down so that a whole number of steps fills one hour.

**Output, every simulated hour (48 hours):** for each district the mean and maximum concentration, the population-weighted exposure, and the number of cells above 150 and above 250 µg/m³; for the whole area the same numbers plus the 20 worst cells (hotspots). Later phases add a probability map from an ensemble of 16 or more forecasts.

**Project objective:** find which grid resolution, ensemble size and computing platform give a forecast that is correct, useful and on time, and defend that choice with measurements. Phase 1 builds and measures the correct serial program that every parallel version will be checked against.

## 2. Problem sizes (the work table, checked)

We recomputed the instructor's table with our own code (`steps_per_hour` in `src/model.c`, checked by a unit test). Steps per hour = the smallest whole number n with 3600/n ≤ dt_max.

| Tier | dx | Grid | dt_max (s) | dt used (s) | Steps/h | Steps, 48 h | Updates | Field |
|---|---|---|---|---|---|---|---|---|
| S | 1 km | 120 x 120 | 145.16 | 144 | 25 | 1,200 | 1.73e7 | 0.115 MB |
| M | 250 m | 480 x 480 | 33.09 | 33.03 | 109 | 5,232 | 1.21e9 | 1.84 MB |
| L | 100 m | 1200 x 1200 | 11.25 | 11.25 | 320 | 15,360 | 2.21e10 | 11.5 MB |
| XL | 50 m | 2400 x 2400 | 4.50 | 4.5 | 800 | 38,400 | 2.21e11 | 46.1 MB |

"Updates" = cell updates for one ensemble member (1.73e7 means 1.73 x 10^7). "Field" = memory for one grid of doubles.

All four rows match the instructor's table. Going from 100 m to 50 m multiplies the work by 10, not 4: there are 4 times more cells and each hour needs 2.5 times more steps, because `dt` shrinks too.

## 3. Stakeholders, needs and conflicts

| Stakeholder | What they need | Conflicts with |
|---|---|---|
| Air-quality cell (client) | A forecast that is on time, defensible and states its uncertainty | Budget: more members and finer cells cost more computer time |
| School Education Department | A clear yes/no per district by 8 pm; every false alarm costs a school day | Health side, which prefers caution |
| Hospitals and health department | Early warning; hotspots near clinics and schools | Coarse grids that blur hotspots |
| Citizens (public app) | Simple, honest maps; never a false "all clear" | Officials who want one single number |
| Industry, brick kilns, traffic police | Emission curbs only when the evidence is strong | Precautionary closures |
| University computing centre | Jobs within the node-hour cap; GPU only 30 minutes of the window | Every request for more resolution or members |
| Course team (us) | A design we can build, test and explain in a viva | Wish for the biggest, finest run |

**The main conflicts, with numbers.**

1. **Timeliness vs resolution vs members (R1, R2, R3, R6).** Our measured serial time for one 48-hour member on this laptop is 1.13 s at tier M and 35.8 s at tier L (see 04_Baseline_Performance). Tier XL needs 10 times the work of L; our model predicts about 6 minutes per member (not measured). 32 XL members would then take about 3 hours serially, far over the 60-minute window. Something has to give: fewer members, a coarser grid, a nested grid, or parallel hardware.
2. **Schools vs health.** A low threshold or a low probability cut-off closes schools more often (more false alarms); a high one risks a hazardous day with schools open. The client example thresholds are 150 and 250 µg/m³, but nobody has said what probability should trigger a closure.
3. **Citizens vs officials.** A single number hides uncertainty; a probability map is honest but harder to read.
4. **Industry vs precaution.** Curbs need hotspot evidence, which needs fine resolution, which needs more computing.
5. **GPU window vs run window.** The GPU is guaranteed for only 30 of the 60 minutes, so a GPU-only plan must fit in 30 minutes or fall back to the CPU.

## 4. Requirements and measurable acceptance criteria

| Req. | Requirement | Acceptance criterion (how we test it) |
|---|---|---|
| R1 | Timeliness | Wall-clock time from the start of input reading to the last output file is at most 60 minutes on the course platform. Measured with the program's own monotonic timer over at least 3 runs; the **slowest** run must pass, because a deadline must hold every day, not only on a good day. |
| R2 | Resolution | District statistics come from a grid of 250 m or finer (tier M or finer). Hotspots near schools come from 100 m or finer (tier L, or a nested fine grid over the city core). |
| R3 | Uncertainty | At least 16 ensemble members. For each cell and threshold, the probability of exceedance = (members above the threshold) / (number of members), reported in steps of 1/16 or finer. |
| R4 | Correctness | (a) The serial program passes all hand-computed tests (section 6 of the README) and keeps every value ≥ 0. (b) Each parallel version matches the serial final field within a relative error of 10^-10 per cell (proposed; to be justified with measured round-off in Phase 2). (c) Threshold counts must match exactly, except cells whose serial value is within 10^-6 µg/m³ of a threshold; those are listed separately as "borderline" and counted with the serial value. |
| R5 | Outputs | Every hour 1..48: one row per district plus one for the whole area (mean, max, exposure, cells above 150, cells above 250) and 20 hotspot rows. A 1 km exceedance map for the public app (Phase 2/3, needs the ensemble). |
| R6 | Resources | Total CPU node-hours within the cap (value not yet given); GPU use at most 30 minutes per forecast. Logged per run. |
| R7 | Communication | A two-page advisory brief with the uncertainty shown (Phase 3). |

## 5. Assumptions and why they are reasonable

Where the client gave no information we made a choice, recorded it and, where cheap, measured how much it matters (section 6).

| No. | Assumption | Why it is reasonable |
|---|---|---|
| A1 | **Input data come from our own synthetic generator** (`src/generator.c`, fixed seed 2026), because the instructor's generator and reference output were not available to us. It has **not** been checked against the instructor's reference test. Input loading (`src/io.c`) is separate, so the instructor's files can replace ours. | The instructor said in class to use a supplied dataset if one is available and otherwise to create our own. A fixed seed makes every run repeatable. |
| A2 | Wind is the same over the whole area within each hour and changes hourly (u, v per hour per member). | The brief says "hourly winds". A uniform wind keeps the upwind rule easy to check by hand. If the instructor supplies wind grids, only the loader and `step()` change. |
| A3 | Decay rate λ = 1/86,400 s^-1 (an e-folding lifetime of one day). | Fine particles stay airborne for days in calm winter air; one day is a cautious middle value. Section 6 shows the answer is very sensitive to λ, so this is our top open question. |
| A4 | The initial field is 60 µg/m³ everywhere at 6 pm. | No starting analysis is supplied. 60 µg/m³ is a typical clean-day winter background for the region. Section 6 shows a change of ±20 changes the result very little. |
| A5 | Boundaries: the west, north and south edges hold 60 µg/m³; the east edge holds 60 plus a time-varying crop-burning band (strongest at 8 pm, 45-95 km north). The same fixed value is used whether air flows in or out. | The brief says burning smog enters from the east. A fixed edge value is the simplest rule; on an outflow edge the upwind term never reads it, and diffusion across the edge is small (at 1 km, K/dx² = 5 x 10^-5 s^-1 is 60 times smaller than u/dx = 3 x 10^-3 s^-1 at 3 m/s). |
| A6 | Emissions are constant in time; only the boundary burning changes hourly. | Keeps the generator small. Daily traffic cycles can be added later without changing the parallel design. |
| A7 | "Above a threshold" means strictly greater (C > 150). | Needed so serial and parallel versions count the same way; a value of exactly 150 is not counted. |
| A8 | Districts are the 9 regions closest to 9 fixed centre points (a centre district plus 8 around it). | The brief gives no map; this gives 9 connected districts of realistic shape. |
| A9 | Member 0 is the unperturbed "control" forecast; members 1-31 add a smooth random wind error of about 0.6 m/s. Phase 1 runs member 0 only. | A control run is standard practice. Running all members is the ensemble work of Phase 2. |
| A10 | Wind values above 3 m/s are rejected when the input is read. | The time-step rule assumes ≤ 3 m/s; a faster wind would silently make the run unstable. |
| A11 | All values are 64-bit doubles. | Gives a clean serial reference for Phase 2 comparisons. |

## 6. Open questions and how sensitive the answer is

The client has not said how accurate the forecast must be, whether 16 or 32 members are needed, or whether a nested grid is acceptable. We tested how much our own assumptions move the answer with `03_Serial_Baseline/sensitivity.sh` (tier S, 1 km; all numbers below are from that real run). The decision-like measure is **district-hours above 150**: the number of (district, hour) pairs, out of 9 x 48 = 432, whose district mean is above 150 µg/m³.

| Changed setting | Value | Peak whole-area mean (µg/m³) | Peak mean, district 1 | District-hours above 150 |
|---|---|---|---|---|
| decay λ | 0 (no decay) | 122.5 | 201.7 | 92 |
| decay λ | 1/(2 days) | 96.1 | 189.5 | 50 |
| decay λ | 1/(1 day), our choice | 82.2 | 179.2 | 25 |
| decay λ | 1/(12 hours) | 63.7 | 162.4 | 6 |
| background | 40 | 81.0 | 179.2 | 24 |
| background | 80 | 83.9 | 179.2 | 26 |
| wind member | 0 to 31 (32 runs) | 76.3 to 93.2 | 158.0 to 202.5 | 3 to 39 |

What this tells us:

- **λ matters most.** Changing the lifetime from 1 day to 12 hours cuts the district-hours above 150 from 25 to 6. The client (or the instructor's model) must fix λ before any advice is trusted.
- **The starting/background value hardly matters** (24 to 26).
- **Wind uncertainty matters a lot**: one member gives 3 district-hours, another 39. A single forecast is not enough; this supports R3.
- **16 vs 32 members.** We computed, for every district-hour, the share of members whose district mean is above 150, once with members 0-15 and once with all 32. The largest difference is 0.22 (district 0, hour 39: 0.75 with 16 members, 0.53 with 32). With a "close if probability ≥ 0.5" rule, 7 of the 432 district-hours (all in the central district 0) give a different decision. So 32 members change some decisions; whether that is worth twice the computing is a trade-off for Phase 3.

| Open question | Our working answer | How sensitive |
|---|---|---|
| Required accuracy | Proposed: forecast district means within ±10% of a 32-member reference | Unknown until real observations exist |
| 16 or 32 members | Start with 16 (minimum of R3), test 32 in Phase 3 | 7 of 432 decisions change (above) |
| Nested fine grid acceptable? | Assume yes for hotspots near schools | To be costed in Phase 3 |
| Decay rate λ | 1 day lifetime | Very sensitive (92 / 50 / 25 / 6) |
| Instructor data format and reference output | Our CSV files, loader kept separate | Baseline must be re-checked when received |
| Course platform: cores, GPU model, node-hour cap | Unknown | Changes every platform prediction in document 04 |
| Probability that triggers a school closure | 0.5 proposed | Changes the false-alarm rate directly |

## 7. The trade-off space

The decision has three knobs: **resolution** (S, M, L, XL), **ensemble size** (1, 16, 32) and **platform** (serial, OpenMP, MPI, CUDA, or a mix). Work grows with cells x steps x members, and steps grow as the cells shrink. Measured serial times on our laptop per member: tier M 1.13 s, tier L 35.8 s. So 16 members at tier L take about 9.5 minutes and 32 about 19 minutes serially here, while tier XL is predicted at about 6 minutes per member, so 16 XL members would need about 94 minutes serially, over the limit. Phase 2 and 3 will measure how far parallel versions move these numbers, and Phase 3 will recommend one configuration, including a case where we should **not** parallelise (the 1 km quick-look run already takes 0.02 s).
