# 04 Baseline Performance: SmogCast Phase 1

CC425 Parallel and Distributed Computing, Complex Computing Problem 1. Activities A1.3 (methodology) and A1.4 (characterisation).

Every number in this document comes from a real run of the C++17 program in `03_Serial_Baseline` on the machine below, on 21 December 2026. (The program was first written in C; it was ported to C++17 with byte-identical outputs and the same 294 test checks, and every measurement here was redone with the C++ build. Later the same day size limits for the configuration and 22 more test checks were added; outputs stayed byte-identical and a tier M spot check gave the same timings, `results/limits_spot_check_M.txt`.) The raw data are in `03_Serial_Baseline/results/`. Input data come from **the instructor's dataset generator** (guide script unchanged, seed 42) at 64 x 64 (tier S), 256 x 256 (tier M) and, as a model check only, 512 x 512 (tier L). The program has not been checked against an instructor reference output, because none has been supplied.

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
| Language and flags | C++17; `c++ -O2 -std=c++17 -Wall -Wextra -Wpedantic` (no `-ffast-math`, so results are exactly repeatable) |
| Vectorisation | the compiler reports the inner cell loop of `step()` (`src/model.cpp`, line 42) as vectorised, 2 doubles at a time (`-Rpass=loop-vectorize`; report stored in `results/hardware.txt`) |
| Dataset generator | Python 3.14.2 (standard library only) |

## 2. Measurement method

- **Program and input.** `bin/serial config/tier_S.cfg` and `config/tier_M.cfg` (the two tiers Phase 1 requires), one 48-hour forecast each. Inputs are made beforehand by `dataset/make_dataset.py` (S: 0.78 s, M: 12.3 s, L: 50.3 s of Python, timed on 18 December; the generator did not change in the port; `results/generator_times.txt`); generating the data is **not** part of the timed forecast. `run.sh` checks the inputs against the SHA-256 sums in `dataset/SHA256SUMS`, so every timed run read identical files. Tier L (`config/tier_L.cfg`) is used only to test our performance model.
- **Timer.** `std::chrono::steady_clock`, a monotonic wall-clock timer. On this machine the smallest step between two readings is 41 ns (`results/hardware.txt`); our shortest timed part (the tier S stencil, 2.37 ms) is about 58,000 times longer, so the resolution is good enough.
- **Timed regions** are measured inside the program, so process start-up is not counted (see the table below).
- **Repetitions.** `bench.sh` runs tiers S and M 10 times each, back to back, and keeps every run, including the first. Tier L, which only tests the model, was run 3 times. We report both the **minimum** and the **average**, because the two course documents ask for different things: the rubric asks for the minimum (the least disturbed run), the guideline asks for the average (what a user should expect).
- **Conditions.** Laptop on **battery power** (the power mode can change clock speeds), other programs open in the background; load average 1.85 just before the timings (both stored in `results/hardware.txt`). The first run was slower for tier S (1.53 times the minimum; reading the input took 0.048 s against 0.030 s) and for tier M (37% slower), and 2.4% slower for tier L. Our guess is that the input file was not yet in the operating system's cache; we did not measure the cause. From run 2 on, the slowest and fastest runs differ by 66% (S), 12.8% (M) and 0.6% (L, 3 runs). The tier S spread comes from a few disturbed runs (run 5 was slower in every part, the stencil included), so the background load was not steady during these runs; this is one reason we also report the minimum.

| Timed part | What it covers |
|---|---|
| load | reading the configuration and the two input CSV files, with all checks |
| stencil | all time steps, including the swap of the two grids |
| stats | the 48 hourly reductions (district statistics and top-20 hotspots) |
| write | writing the four output files |
| total | from the start of `main` to the end of writing |

## 3. Results

| Tier | Part | Minimum (s) | Average (s) | Runs |
|---|---|---|---|---|
| S | load | 0.030072 | 0.036339 | 10 |
| S | stencil | 0.002366 | 0.002922 | 10 |
| S | stats | 0.001243 | 0.001484 | 10 |
| S | write | 0.001646 | 0.002009 | 10 |
| S | **total** | **0.035502** | **0.042772** | 10 |
| M | load | 0.477529 | 0.517480 | 10 |
| M | stencil | 0.146834 | 0.149766 | 10 |
| M | stats | 0.013715 | 0.013971 | 10 |
| M | write | 0.011048 | 0.011549 | 10 |
| M | **total** | **0.650241** | **0.692843** | 10 |
| L (model check) | load | 1.923063 | 1.985881 | 3 |
| L (model check) | stencil | 3.740844 | 3.755975 | 3 |
| L (model check) | stats | 0.052200 | 0.052547 | 3 |
| L (model check) | write | 0.041235 | 0.041949 | 3 |
| L (model check) | **total** | **5.779422** | **5.836847** | 3 |

Tier S, run by run (seconds, total): 0.0543, 0.0422, 0.0407, 0.0447, 0.0590, 0.0387, 0.0383, 0.0385, 0.0358, 0.0355.

**C and C++ run at the same speed.** On the same day, tier M runs alternating between the old C build and the C++ build gave totals of 0.656 to 0.693 s (C) and 0.655 to 0.665 s (C++), with identical outputs (`results/c_vs_cpp.txt`). Reading the CSV lines with C's `getline` instead of `std::ifstream` matters: a scratch build that read the lines with `std::getline` on an `std::ifstream` took 0.738 to 0.745 s to load tier M, against 0.475 to 0.478 s (`results/reader_choice_M.txt`), so the program keeps the C stdio reader.

![Figure 1. Where the time goes in the fastest run of each tier.](timing.png)

**Correctness of the timed program.** The program passes all 316 checks of `make test` (hand-computed cases, input-checking cases, sanity and stability tests), and `run.sh` reproduces the committed sample outputs byte for byte from a clean build. Tier M result: final field minimum 28.50, maximum 53.80, mean 39.92 µg/m³ (it started at 19.0 to 143.7, mean 37.11).

![Figure 2. Tier M hourly output: district means and district maxima.](hourly_M.png)

## 4. Profile: where the time goes

We used two independent methods.

**In-code timers** (fastest run): tier S: load 84.7%, stencil 6.9%, statistics 3.6%, writing 4.8%. Tier M: load 73.4%, stencil 22.7%, statistics 2.1%, writing 1.7%. Tier L: load 33.3%, stencil 65.1%, statistics 0.9%, writing 0.7%.

**The macOS profiler** `sample` (one sample per millisecond, attached to a tier M run; its first sample came 78 ms after the program started; trimmed output in `results/profile_M_sample.txt`): of 515 samples, 356 (69.1%) were in `load_inputs()`, of which 235 in text-to-number conversion (`strtod`, the C library's converter, and its helper routines) and 88 in `getline` (reading lines); 139 (27.0%) in `step()`; 9 (1.7%) in the hourly statistics; 10 (1.9%) in `fprintf`. The timers of that same run gave load 76.2%. The profiler missed the first 78 ms, all of it loading; without them the timers give 73.6%, so about 4.5 points of the gap are not explained. Both methods agree on the order: reading first, the stencil second.

**Bottleneck 1 at tiers S and M: turning text into numbers.** Reading takes about 149 ns per CSV row (8 numbers), or 265 MB of text per second; almost half of all tier M samples are inside `strtod`. The stencil, the classic bottleneck of this kind of program, is only the second-largest part at these sizes. The input format is now a performance decision.

**Bottleneck 2 at tier L: the stencil, and a surprise.** The tier L stencil cost 2.86 ns per cell update, 3.0 times the tier M rate, although its working set (cur + next + S + u + v = 10.0 MiB) fits in the 16 MiB L2 cache. We tested the cause with a small benchmark that times `step()` alone (`tools/stencil_sweep.cpp`, results in `results/stencil_sweep.csv`). It makes the two grids exactly as the program does (two `std::vector` blocks from `grid_alloc()`), and can also allocate a 4 MiB "spacer" between them, which moves `next` further away in memory without changing the code or the data:

| Grid | Working set (MiB) | ns per update, as allocated by the program | Distance between the grids | ns per update, with a 4 MiB spacer | Distance, with spacer |
|---|---|---|---|---|---|
| 256 | 2.52 | 0.970 | 540,672 B | 0.946 | 540,672 B |
| 448 | 7.68 | 0.947 | 1,622,016 B | 0.943 | 1,622,016 B |
| 511 | 9.99 | 2.822 | 4,210,688 B | 0.942 | 8,404,992 B |
| 512 | 10.03 | 2.843 | 4,210,688 B | 0.949 | 8,404,992 B |
| 513 | 10.07 | 2.888 | 4,210,688 B | 0.971 | 8,404,992 B |
| 576 | 12.69 | 2.634 | 4,210,688 B | 0.960 | 8,404,992 B |
| 640 | 15.66 | 2.639 | 4,210,688 B | 0.972 | 8,404,992 B |
| 768 | 22.55 | 0.971 | 8,404,992 B | 1.061 | 12,599,296 B |
| 1,024 | 40.06 | 1.481 | 12,599,296 B | 1.004 | 16,793,600 B |

(4,210,688 B is 4 MiB + 16 KiB; 8,404,992 B is 8 MiB + 16 KiB.) What the experiment shows, and what it rules out:

- It is **not cache capacity**: 768 x 768 (22.6 MiB, larger than L2) runs at full speed, and so does 1,024 x 1,024 (40 MiB) with the spacer.
- It is **not heat or run length**: each spacer run came straight after the slow run of the same size, on an equally warm chip, and all three tier L runs were equally slow (stencil 3.74 to 3.77 s).
- It is **not a power-of-two grid size**: 511 x 511 and 513 x 513 are just as slow as 512 x 512. It is **not denormal numbers** either: the values stay near 50, far from the tiny numbers that slow floating-point hardware down.
- It is **not caused by the C++ port**: the old C build, whose two `calloc` calls placed the grids 4 MiB + 16 KiB apart too, was just as slow at 511 to 513 on the same day (2.83 to 2.86 ns against 2.84 to 2.92 ns for C++; `results/c_vs_cpp.txt`).
- It **depends on where the memory allocator puts the two grids**: every slow size had the grids exactly 4 MiB + 16 KiB apart, and moving `next` to 8 MiB + 16 KiB restored about 0.95 ns. At 1,024 x 1,024, 12 MiB + 16 KiB apart gave 1.48 ns and 16 MiB + 16 KiB gave 1.00 ns.
- **In the real program**, the spacer did not move the grids (the allocator put it somewhere else; we did not investigate why; `results/layout_L_spacer.txt`), so we tested the layout directly with two scratch builds that differ only in where the grids live. With both grids in **one** `std::vector` (directly after each other, 2,113,568 B apart) the tier L stencil took 1.245, 1.246 and 1.248 s (0.95 ns per update); with two separate blocks (4 MiB + 16 KiB apart) it took 3.80 to 3.84 s, and the unchanged program 3.75 to 3.82 s, run in turn. The final field was byte-identical in all three (`results/layout_L_oneblock.txt`).
- We have **not identified the hardware mechanism**. It is some conflict between addresses (for example, the stores to `next` and the loads from `cur` landing in the same cache sets), and the rule is not simply "power-of-two distances are bad": 8 MiB + 16 KiB and 16 MiB + 16 KiB were fast.

We **kept the measured program unchanged** so that the baseline numbers stay what we measured; putting both grids in one block is a Phase 3 optimisation candidate. Every parallel version at tier L must report its grid layout, or a "speedup" might really be this layout effect.

## 5. Performance model

**Work.** Cell updates = nx x ny x steps per hour x 48 (document 01, section 2). Each update is about 20 floating-point operations. Input rows = nx x ny x 49 (the initial field plus 48 hours).

**Memory traffic.** Per update the stencil reads the old value (its neighbours are reused from cache), reads S, u and v, and writes the new value: 40 bytes, or 48 if writing first loads the cache line. At tier M that is 42-50 GB/s (served by the cache); at tier L, 14-17 GB/s.

**Communication.** None in the serial program. For the parallel versions, document 02 estimates halo messages of 2-4 KB per process per step (MPI) and one barrier per step (OpenMP).

**Time model.** t = (input rows) x t_row + (cell updates) x t_update + (cells x 48) x t_stats + cells x t_write, with rates from the tier M minimum: t_row = 148.7 ns, t_update = 0.9526 ns, t_stats = 4.360 ns, t_write = 168.6 ns.

**Prediction against measurement.** For tier S this is a consistency check (we had seen the S times). For tier L the prediction was written to `results/prediction_L.txt` before the C++ program was first timed at tier L (it is not blind to the layout effect: the earlier C build had already shown it, and the file says so):

| Predicted quantity | Predicted | Measured (minimum) | Error |
|---|---|---|---|
| Tier S load (S times already seen) | 0.0298 s | 0.0301 s | -0.8% |
| Tier S stencil (S times already seen) | 0.0022 s | 0.0024 s | -5.0% |
| Tier S total (S times already seen) | 0.0336 s | 0.0355 s | -5.2% |
| Tier L load (written before the L run) | 1.910 s | 1.923 s | -0.7% |
| Tier L stencil (written before the L run) | 1.247 s | 3.741 s | **-67%** |
| Tier L total (written before the L run) | 3.256 s | 5.779 s | **-44%** |

The input model held: reading cost the same per row at all three tiers (149.8, 148.7 and 149.7 ns). The stencil prediction failed: the measured tier L stencil took 3.0 times the prediction. The model assumed that a working set that fits in the L2 cache runs at the tier M rate; section 4 shows the real cause was the grids' placement in memory, not the cache size. We report this because it taught us the most: a model that only counts cell updates misses effects of memory layout, and a prediction has to be checked by running it. With the one-block layout (scratch build, section 4) the tier L stencil took 1.245 s at best, 0.1% below the prediction (`results/layout_L_oneblock.txt`).

**Predictions for grids we did not run** (not measurements). Stencil rates from the sweep at 1,024 x 1,024, the largest grid we measured (larger than L2, layout-dependent): 1.00 to 1.48 ns per update. Using them for the two larger grids assumes they behave like 1,024 x 1,024.

| Grid | dx | Input rows | Predicted load | Predicted stencil | Predicted total |
|---|---|---|---|---|---|
| 1,024 x 1,024 (XL) | 117 m | 51.4 million | 7.6 s | 11.9 to 17.6 s | 20.0 to 25.6 s |
| 1,200 x 1,200 | 100 m | 70.6 million | 10.5 s | 20.1 to 29.6 s | 31.1 to 40.6 s |
| 2,400 x 2,400 | 50 m | 282 million | 42.0 s | 204 to 301 s | 248 to 346 s |

The input sizes also matter: the 1,024 x 1,024 forcing file would be about 2 GB of text and about 1.2 GB in memory.

## 6. Amdahl's law: the serial-fraction bound

Amdahl's law: with a fraction f of the time that cannot run in parallel, the speedup on p cores is at most S(p) = 1 / (f + (1 - f) / p), and never more than 1 / f.

The stencil and the hourly reductions can be parallelised (document 02). If **reading inputs and writing outputs** stay serial, as in the simplest plan where one process reads and writes the files, then from the fastest run of each tier (f = (load + write) / total of that one run):

| Tier | Serial part (load + write) | f | Bound p = 4 | Bound p = 8 | Bound p = infinity |
|---|---|---|---|---|---|
| S | 0.030072 + 0.001710 s | 0.895 | 1.09 | 1.10 | 1.12 |
| M | 0.477529 + 0.011245 s | 0.752 | 1.23 | 1.28 | 1.33 |
| L | 1.923063 + 0.041235 s | 0.340 | 1.98 | 2.37 | 2.94 |

**This is the main lesson of the baseline.** Even with infinitely many cores, a tier M forecast could become at most 1.33 times faster if the input is read serially. If input reading is also parallelised (document 02, section 7.4), only writing stays serial: f = 0.017 at tier M, and the bounds become 3.80 (p = 4), 7.14 (p = 8) and 58 (p = infinity).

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
| P6 | MPI, 4 processes, tier L, row bands; stencil time only | 3.0 to 3.8 x, measured against the layout-fixed serial stencil (about 1.25 s) | halo cost 10-50 ms against about 0.3 s of work per rank (1.245 s / 4, one-block layout; about 0.9 s with the measured layout, see document 02) | above 4 x would mean the layout effect, not MPI, is being measured |
| P7 | CUDA, tier L, fields kept on the GPU | stencil time = 10.5 MB per step x 4,992 steps / (0.6 x GPU bandwidth); for a 300 GB/s GPU about 0.29 s, 4.3 x faster than the layout-fixed CPU stencil | the stencil streams memory; GPUs have more bandwidth | off by more than 2 x on the course GPU |
| P8 | Any platform, tier S | do not parallelise | 0.036 s serial already; overheads would dominate | a parallel S run is clearly faster end to end |

The course platform (core count, GPU model, node-hour cap) has not been announced; P7 is written as a formula so it can be checked once it is.

## 8. What this means for the 60-minute deadline (R1)

Serial times per forecast on this laptop: tier M 0.65 s, tier L 5.78 s (measured); 1,024 x 1,024 about 20 to 26 s, 100 m about 31 to 41 s, 50 m about 4 to 6 minutes (predicted). One forecast fits the window at every resolution. The deadline becomes hard only with an ensemble at fine resolution: 16 members at 50 m would take 66 to 92 minutes serially, which misses it. Parallel versions in Phase 2 must therefore speed up both the stencil and the input reading, and the 64 x 64 quick-look run should stay serial.

## 9. How to reproduce

```
cd 03_Serial_Baseline
./run.sh            # build, test, make the dataset if missing, run S and M, compare
./bench.sh S 10     # timings -> results/timings_S.csv
./bench.sh M 10     # timings -> results/timings_M.csv
python3 dataset/make_dataset.py 512 512 data/L    # about 50 s, 508 MB forcing file
./bench.sh L 3      # model check, about 20 s
./sensitivity.sh    # assumption sensitivity (document 01)
make bin/stencil_sweep && bin/stencil_sweep 512 && bin/stencil_sweep 512 4096
```
