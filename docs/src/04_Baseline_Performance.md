# 04 Baseline Performance: SmogCast Phase 1

CC425 Parallel and Distributed Computing, Complex Computing Problem 1. Activities A1.3 (methodology) and A1.4 (characterisation).

Every number in this document comes from a real run of `03_Serial_Baseline` on the machine below, on 18 December 2026. The raw data are in `03_Serial_Baseline/results/`. Input data come from **the instructor's dataset generator** (guide script unchanged, seed 42) at 64 x 64 (tier S), 256 x 256 (tier M) and, as a model check only, 512 x 512 (tier L). The program has not been checked against an instructor reference output, because none has been supplied.

## 1. Platform

| Item | Value |
|---|---|
| Computer | MacBook Air (Mac14,2) with Apple M2 chip, fan-less (long runs may slow down when it gets hot) |
| CPU cores | 8: 4 performance cores + 4 efficiency cores |
| Caches | L1 data 128 KiB per performance core; L2 16 MiB shared by the performance cores (4 MiB for the efficiency cores); cache line 128 bytes |
| Memory | 8 GB unified memory |
| GPU | Apple integrated GPU, not used (no CUDA; CUDA work needs the course platform) |
| Operating system | macOS 27.3 |
| Compiler | Apple clang 16.0.0 (clang-1600.0.26.3), target arm64-apple-darwin |
| Flags | `-O2 -std=c11 -Wall -Wextra -Wpedantic` (no `-ffast-math`, so results are exactly repeatable) |
| Vectorisation | the compiler reports the inner cell loop of `step()` as vectorised, 2 doubles at a time (`-Rpass=loop-vectorize`; report stored in `results/hardware.txt`) |
| Dataset generator | Python 3.14.2 (standard library only) |

## 2. Measurement method

- **Program and input.** `bin/serial config/tier_S.cfg` and `config/tier_M.cfg` (the two tiers Phase 1 requires), one 48-hour forecast each. Inputs are made beforehand by `dataset/make_dataset.py` (S: 0.78 s, M: 12.3 s, L: 50.3 s of Python, timed again later; `results/generator_times.txt`); generating the data is **not** part of the timed forecast. `run.sh` checks the inputs against the SHA-256 sums in `dataset/SHA256SUMS`, so every timed run read identical files. Tier L (`config/tier_L.cfg`) is used only to test our performance model.
- **Timer.** `clock_gettime(CLOCK_MONOTONIC)`, wall-clock time. Its reported resolution on this machine is 1,000 ns (1 µs; `clock_getres`, stored in `results/hardware.txt`); our shortest timed part (the tier S stencil, 2.36 ms) is about 2,400 times longer, so the resolution is good enough.
- **Timed regions** are measured inside the program, so process start-up is not counted (see the table below).
- **Repetitions.** `bench.sh` runs each tier 10 times back to back and keeps every run, including the first. We report both the **minimum** and the **average**, because the two course documents ask for different things: the rubric asks for the minimum (the least disturbed run), the guideline asks for the average (what a user should expect).
- **Conditions.** Laptop on **battery power** (the power mode can change clock speeds), other programs open in the background. For the 10-run timings both were noted at the time but **not stored** (`pmset` showed battery power; load average about 1.8 to 2.3). For the later re-runs in section 4 they are stored: battery power and a load average of 2.0 to 2.3 (`results/hardware.txt`, `results/layout_L_oneblock.txt`). The first run was slower for tier S (2.3 times the minimum, almost all of it in reading the input: 0.074 s against 0.029 s) and for tier M (6% slower), but not for tier L. Our guess is that the input file was not yet in the operating system's cache; we did not measure the cause. From run 2 on, the slowest and fastest runs differ by 1.2% (S), 2.2% (M) and 2.8% (L).

| Timed part | What it covers |
|---|---|
| load | reading the configuration and the two input CSV files, with all checks |
| stencil | all time steps, including the pointer swap |
| stats | the 48 hourly reductions (district statistics and top-20 hotspots) |
| write | writing the four output files |
| total | from the start of `main` to the end of writing |

## 3. Results

| Tier | Part | Minimum (s) | Average (s) | Runs |
|---|---|---|---|---|
| S | load | 0.029028 | 0.033731 | 10 |
| S | stencil | 0.002360 | 0.002413 | 10 |
| S | stats | 0.001208 | 0.001214 | 10 |
| S | write | 0.001591 | 0.001629 | 10 |
| S | **total** | **0.034259** | **0.038997** | 10 |
| M | load | 0.473943 | 0.486745 | 10 |
| M | stencil | 0.146510 | 0.147119 | 10 |
| M | stats | 0.013586 | 0.013699 | 10 |
| M | write | 0.010961 | 0.011337 | 10 |
| M | **total** | **0.646714** | **0.658970** | 10 |
| L (model check) | load | 1.909947 | 1.930953 | 10 |
| L (model check) | stencil | 3.682739 | 3.726695 | 10 |
| L (model check) | stats | 0.051935 | 0.052242 | 10 |
| L (model check) | write | 0.039891 | 0.040870 | 10 |
| L (model check) | **total** | **5.710226** | **5.751199** | 10 |

Tier S, run by run (seconds, total): 0.0798, 0.0345, 0.0344, 0.0344, 0.0347, 0.0346, 0.0346, 0.0344, 0.0343, 0.0343.

![Figure 1. Where the time goes in the fastest run of each tier.](timing.png)

**Correctness of the timed program.** The program passes all 294 checks of `make test` (hand-computed cases, input-checking cases, sanity and stability tests), and `run.sh` reproduces the committed sample outputs byte for byte from a clean build. Tier M result: final field minimum 28.50, maximum 53.80, mean 39.92 µg/m³ (it started at 19.0 to 143.7, mean 37.11).

![Figure 2. Tier M hourly output: district means and district maxima.](hourly_M.png)

## 4. Profile: where the time goes

We used two independent methods.

**In-code timers** (fastest run): tier S: load 84.7%, stencil 7.0%, statistics 3.5%, writing 4.7%. Tier M: load 73.3%, stencil 22.7%, statistics 2.1%, writing 1.8%. Tier L: load 33.9%, stencil 64.5%, statistics 0.9%, writing 0.7%.

**The macOS profiler** `sample` (one sample per millisecond, attached to a tier M run 39 ms after it started; trimmed output in `results/profile_M_sample.txt`): of 528 samples, 376 (71.2%) were in `load_inputs()`, of which 245 in text-to-number conversion (239 inside `strtod`, the C library's converter, and the rest in its helper routine) and 93 in `getline` (reading lines); 133 (25.2%) in `step()`; 9 (1.7%) in the hourly statistics; 10 (1.9%) in `fprintf`. The timers of that same run gave load 76.8%; the profiler missed the first 39 ms, all of it loading, which explains most of the gap. Both methods agree.

**Bottleneck 1 at tiers S and M: turning text into numbers.** Reading takes about 148 ns per CSV row (8 numbers), or 267 MB of text per second; almost half of all tier M samples are inside `strtod`. The stencil, the classic bottleneck of this kind of program, is only the second-largest part at these sizes. The input format is now a performance decision.

**Bottleneck 2 at tier L: the stencil, and a surprise.** The tier L stencil cost 2.81 ns per cell update, 2.96 times the tier M rate, although its working set (cur + next + S + u + v = 10.0 MiB) fits in the 16 MiB L2 cache. We tested the cause with a small benchmark that times `step()` alone (`tools/stencil_sweep.c`, results in `results/stencil_sweep.csv`):

| Grid | Working set (MiB) | ns per update, grids from two `calloc` calls (as in the program) | ns per update, both grids in one block | Distance between the two grids (separate calls) |
|---|---|---|---|---|
| 256 | 2.52 | 0.950 | 0.948 | 540,672 B |
| 448 | 7.68 | 0.945 | 0.946 | 1,622,016 B |
| 512 | 10.03 | 2.848 | 0.950 | 4,210,688 B (4 MiB + 16 KiB) |
| 576 | 12.69 | 2.574 | 0.958 | 4,210,688 B |
| 640 | 15.66 | 2.567 | 0.970 | 4,210,688 B |
| 768 | 22.55 | 0.975 | 0.962 | 8,404,992 B |
| 1,024 | 40.06 | 1.485 | 2.434 | 12,599,296 B |

What the experiment shows, and what it rules out:

- It is **not cache capacity**: 768 x 768 (22.6 MiB, larger than L2) runs at full speed.
- It is **not heat or run length**: in the sweep, the 512 x 512 run with one block (0.95 ns) came straight after the slow 512 x 512 run with two `calloc` calls (2.85 ns), on an equally warm chip; and all 10 tier L runs were equally slow (stencil 3.68 to 3.87 s), from the first run on.
- It is **not a power-of-two grid size**: 511 x 511 (2.84 ns) and 513 x 513 (2.82 ns) are just as slow with two `calloc` calls, and 0.94 and 0.97 ns with one block (`results/stencil_sweep_511_513.csv`, a later run that repeated 512 x 512 too: 2.85 and 0.95 ns again). It is **not denormal numbers** either: the values stay near 50, far from the tiny numbers that slow floating-point hardware down. Moving S, u and v further apart in a throw-away variant of the benchmark changed nothing (that result is quoted, not stored).
- It **depends on where the memory allocator puts the two grids**: in every slow case the two grids were exactly 4 MiB + 16 KiB apart. Putting both grids in one block restored 0.95 ns at 512, 576 and 640. In the real program a scratch build with that one change ran the tier L stencil in 1.247, 1.248 and 1.250 s (three runs), against 3.60 to 3.69 s for the unchanged program run in turn with it, with a byte-identical final field (`results/layout_L_oneblock.txt`).
- We have **not identified the hardware mechanism**. It is some conflict between addresses (for example, the store to `next` and the loads from `cur` landing in the same cache sets), but at 1,024 x 1,024 the one-block layout was the slower one, so the rule is not simply "one block is always better".

We **kept the measured program unchanged** so that the baseline numbers stay what we measured; changing the allocation is a Phase 3 optimisation candidate. Every parallel version at tier L must report its grid layout, or a "speedup" might really be this layout effect.

## 5. Performance model

**Work.** Cell updates = nx x ny x steps per hour x 48 (document 01, section 2). Each update is about 20 floating-point operations. Input rows = nx x ny x 49 (the initial field plus 48 hours).

**Memory traffic.** Per update the stencil reads the old value (its neighbours are reused from cache), reads S, u and v, and writes the new value: 40 bytes, or 48 if writing first loads the cache line. At tier M that is 42-51 GB/s (served by the cache); at tier L, 14-17 GB/s.

**Communication.** None in the serial program. For the parallel versions, document 02 estimates halo messages of 2-4 KB per process per step (MPI) and one barrier per step (OpenMP).

**Time model.** t = (input rows) x t_row + (cell updates) x t_update + (cells x 48) x t_stats + cells x t_write, with rates from the tier M minimum: t_row = 147.6 ns, t_update = 0.9505 ns, t_stats = 4.319 ns, t_write = 167.3 ns.

**Prediction against measurement.** For tier S this is a consistency check (we had seen the S times). For tier L the prediction was written to `results/prediction_L.txt` before tier L was ever timed:

| Predicted quantity | Predicted | Measured (minimum) | Error |
|---|---|---|---|
| Tier S load (S times already seen) | 0.0296 s | 0.0290 s | +2.0% |
| Tier S stencil (S times already seen) | 0.0022 s | 0.0024 s | -5.0% |
| Tier S total (S times already seen) | 0.0334 s | 0.0343 s | -2.5% |
| Tier L load (written before the L run) | 1.896 s | 1.910 s | -0.7% |
| Tier L stencil (written before the L run) | 1.244 s | 3.683 s | **-66%** |
| Tier L total (written before the L run) | 3.238 s | 5.710 s | **-43%** |

The input model held: reading cost the same per row at all three tiers (144.6, 147.6 and 148.7 ns). The stencil prediction failed: the measured tier L stencil took 2.96 times the prediction. The model assumed that a working set that fits in the L2 cache runs at the tier M rate; section 4 shows the real cause was the grids' placement in memory, not the cache size. We report this because it taught us the most: a model that only counts cell updates misses effects of memory layout, and a prediction has to be checked by running it. With the one-block layout (scratch build, section 4) the tier L stencil took 1.25 s at best, 0.2% above the prediction (`results/layout_L_oneblock.txt`).

**Predictions for grids we did not run** (not measurements). Stencil rates from the sweep: 0.95 ns when nothing interferes, 1.49-2.43 ns at 1,024 x 1,024 (larger than L2, layout-dependent).

| Grid | dx | Input rows | Predicted load | Predicted stencil | Predicted total |
|---|---|---|---|---|---|
| 1,024 x 1,024 (XL) | 117 m | 51.4 million | 7.6 s | 17.6 to 28.9 s | 25.6 to 36.9 s |
| 1,200 x 1,200 | 100 m | 70.6 million | 10.4 s | 19.0 to 48.6 s | 29.9 to 59.6 s |
| 2,400 x 2,400 | 50 m | 282 million | 41.7 s | 193 to 495 s | 237 to 539 s |

The input sizes also matter: the 1,024 x 1,024 forcing file would be about 2 GB of text and about 1.2 GB in memory.

## 6. Amdahl's law: the serial-fraction bound

Amdahl's law: with a fraction f of the time that cannot run in parallel, the speedup on p cores is at most S(p) = 1 / (f + (1 - f) / p), and never more than 1 / f.

The stencil and the hourly reductions can be parallelised (document 02). If **reading inputs and writing outputs** stay serial, as in the simplest plan where one process reads and writes the files, then from the fastest runs:

| Tier | Serial part (load + write) | f | Bound p = 4 | Bound p = 8 | Bound p = infinity |
|---|---|---|---|---|---|
| S | 0.029028 + 0.001591 s | 0.894 | 1.09 | 1.10 | 1.12 |
| M | 0.473943 + 0.010961 s | 0.750 | 1.23 | 1.28 | 1.33 |
| L | 1.909947 + 0.039891 s | 0.341 | 1.98 | 2.36 | 2.93 |

**This is the main lesson of the baseline.** Even with infinitely many cores, a tier M forecast could become at most 1.33 times faster if the input is read serially. If input reading is also parallelised (document 02, section 7.4), only writing stays serial: f = 0.017 at tier M, and the bounds become 3.81 (p = 4), 7.15 (p = 8) and 59 (p = infinity).

Amdahl assumes every core is equally fast and the parallel part scales perfectly. Neither is true here: 4 of our 8 cores are slower efficiency cores, and reading a file is limited by storage and memory, not only by cores. The real speedups will be lower than these bounds.

## 7. Predicted speedups (to be tested in Phase 2)

Each prediction says what would prove it wrong.

| ID | Platform and setting | Prediction | Why | Wrong if |
|---|---|---|---|---|
| P1 | OpenMP, 8 threads, tier M, stencil and reductions parallel, input serial; whole program | 1.15 to 1.28 x | Amdahl bound 1.28 (f = 0.75) | above 1.28 (our timing is wrong) or below 1.1 |
| P2 | OpenMP, 8 threads, tier M, stencil time only | 2.5 to 4.5 x | 7.8 µs of work per thread per step against a 1-2 µs barrier; 4 cores are slower | below 2.5 (a design or code problem) |
| P3 | OpenMP, 4 threads, tier M, input reading split into byte ranges; load time only | 2.5 to 3.5 x | rows are independent; text parsing is CPU work | below 2 (then reading the bytes, not parsing them, is the limit) |
| P4 | OpenMP, 8 threads, tier S, whole program | below 1.1 x | bound 1.10; 0.5 µs of work per thread per step, less than one barrier | 1.1 x or more |
| P5 | MPI, 4 processes, tier M, row bands; stencil time only | 2.0 to 3.5 x | halo exchange 13-64% of each rank's stencil time | below 2.0 |
| P6 | MPI, 4 processes, tier L, row bands; stencil time only | 3.0 to 3.8 x, measured against the layout-fixed serial stencil (about 1.25 s) | halo cost 10-50 ms against about 0.3 s of work per rank (1.25 s / 4, one-block layout; about 0.9 s with the measured layout, see document 02) | above 4 x would mean the layout effect, not MPI, is being measured |
| P7 | CUDA, tier L, fields kept on the GPU | stencil time = 10.5 MB per step x 4,992 steps / (0.6 x GPU bandwidth); for a 300 GB/s GPU about 0.29 s, 4.3 x faster than the layout-fixed CPU stencil | the stencil streams memory; GPUs have more bandwidth | off by more than 2 x on the course GPU |
| P8 | Any platform, tier S | do not parallelise | 0.034 s serial already; overheads would dominate | a parallel S run is clearly faster end to end |

The course platform (core count, GPU model, node-hour cap) has not been announced; P7 is written as a formula so it can be checked once it is.

## 8. What this means for the 60-minute deadline (R1)

Serial times per forecast on this laptop: tier M 0.65 s, tier L 5.71 s (measured); 1,024 x 1,024 about 26 to 37 s, 100 m about 30 to 60 s, 50 m about 4 to 9 minutes (predicted). One forecast fits the window at every resolution. The deadline becomes hard only with an ensemble at fine resolution: 16 members at 50 m would take 63 to 144 minutes serially, which misses it. Parallel versions in Phase 2 must therefore speed up both the stencil and the input reading, and the 64 x 64 quick-look run should stay serial.

## 9. How to reproduce

```
cd 03_Serial_Baseline
./run.sh            # build, test, make the dataset if missing, run S and M, compare
./bench.sh S 10     # timings -> results/timings_S.csv
./bench.sh M 10     # timings -> results/timings_M.csv
python3 dataset/make_dataset.py 512 512 data/L    # about 50 s, 508 MB forcing file
./bench.sh L 10     # model check, about 1 minute
./sensitivity.sh    # assumption sensitivity (document 01)
make bin/stencil_sweep && bin/stencil_sweep 512 separate && bin/stencil_sweep 512 oneblock
```
