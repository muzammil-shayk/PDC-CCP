# 04 Baseline Performance: SmogCast Phase 1

CC425 Parallel and Distributed Computing, Complex Computing Problem 1. Activities A1.3 (methodology) and A1.4 (characterisation).

Every number in this document comes from a real run of `03_Serial_Baseline` on the machine below, on 15 December 2026. The raw data are in `03_Serial_Baseline/results/`. Input data come from **our own synthetic generator** (fixed seed 2026), not the instructor's generator, and the program has not been checked against the instructor's reference output (see document 01, assumption A1).

## 1. Platform

| Item | Value |
|---|---|
| Computer | MacBook Air (Mac14,2) with Apple M2 chip, fan-less (long runs may slow down when it gets hot) |
| CPU cores | 8: 4 performance cores + 4 efficiency cores |
| Caches | L1 data 128 KB per performance core; L2 16 MB shared by the performance cores (4 MB for the efficiency cores); cache line 128 bytes |
| Memory | 8 GB unified memory |
| GPU | Apple integrated GPU, not used (no CUDA; CUDA work needs the course platform) |
| Operating system | macOS 27.2.1 |
| Compiler | Apple clang 16.0.0 (clang-1600.0.26.3), target arm64-apple-darwin |
| Flags | `-O2 -std=c11 -Wall -Wextra -Wpedantic` (no `-ffast-math`, so results are exactly repeatable) |
| Vectorisation | the compiler reports the inner cell loop of `step()` as vectorised, 2 doubles at a time (`-Rpass=loop-vectorize`) |

## 2. Measurement method

- **Program and input.** `bin/serial config/tier_S.cfg` and `config/tier_M.cfg` (the two tiers Phase 1 requires), one ensemble member (member 0, the control run), 48 simulated hours. Inputs are made beforehand by `bin/gen_data` with seed 2026. Tier L (`config/tier_L.cfg`) was run 3 times only to test our performance model; it is not part of the required baseline.
- **Timer.** `clock_gettime(CLOCK_MONOTONIC)`, wall-clock time. Its reported resolution on this machine is 1,000 ns (1 µs); our shortest timed part (input loading for tier S, 0.96 ms) is almost 1,000 times longer, so the resolution is good enough.
- **Timed regions** are measured inside the program, so process start-up is not counted (see the table below).
- **Repetitions.** `bench.sh` runs each tier 10 times back to back (tier L: 3 times) and keeps every run, including the first. We report both the **minimum** and the **average**, because the two course documents ask for different things: the rubric asks for the minimum (the least disturbed run), the guideline asks for the average (what a user should expect). Run 1 is often slower (probably cold caches and the CPU raising its clock speed; we did not measure the cause), which is why the two differ, most visibly for tier S.
- **Conditions.** Laptop on mains power (checked with `pmset` after the runs), other programs running in the background (load average about 3 during the runs). The spread between runs is small (below 2% for tier M), but a quieter machine could be a little faster.

| Timed part | What it covers |
|---|---|
| load | reading the configuration and the five input CSV files |
| stencil | all time steps, including the halo fill and the pointer swap |
| stats | the 48 hourly reductions (district statistics and top-20 hotspots) |
| write | writing the four output files |
| total | from the start of `main` to the end of writing |

## 3. Results

| Tier | Part | Minimum (s) | Average (s) | Runs |
|---|---|---|---|---|
| S | load | 0.000960 | 0.001085 | 10 |
| S | stencil | 0.014436 | 0.015375 | 10 |
| S | stats | 0.003271 | 0.003494 | 10 |
| S | write | 0.003657 | 0.003824 | 10 |
| S | **total** | **0.022374** | **0.023803** | 10 |
| M | load | 0.011380 | 0.011472 | 10 |
| M | stencil | 1.028079 | 1.031879 | 10 |
| M | stats | 0.047595 | 0.047820 | 10 |
| M | write | 0.044483 | 0.045306 | 10 |
| M | **total** | **1.132888** | **1.136748** | 10 |
| L (model check) | load | 0.071451 | 0.075061 | 3 |
| L (model check) | stencil | 35.161727 | 35.441186 | 3 |
| L (model check) | stats | 0.292921 | 0.294045 | 3 |
| L (model check) | write | 0.274613 | 0.279204 | 3 |
| L (model check) | **total** | **35.804414** | **36.091318** | 3 |

Tier S, run by run (seconds, total): 0.0324, 0.0254, 0.0230, 0.0224, 0.0224, 0.0224, 0.0225, 0.0225, 0.0224, 0.0227. The first runs are slower; from run 4 on, the runs agree within 1.3%.

![Figure 1. Where the time goes in the fastest run of each tier.](timing.png)

**Correctness of the timed program.** The program passes all 230 checks of `make test` (hand-computed cases, sanity and stability tests; 4 checks were added after the timing runs and only test the forecast loop, the program code has not changed since), and `run.sh` reproduces the committed sample outputs byte for byte. Tier M sample result (member 0): final field minimum 30.63, maximum 280.16, mean 79.00 µg/m³.

![Figure 2. Tier M hourly output: district means and the number of cells above 150 µg/m³.](hourly_M.png)

## 4. Profile: where the time goes

We used two independent methods.

**In-code timers** (fastest tier M run): stencil 90.7%, hourly statistics 4.2%, writing outputs 3.9%, loading inputs 1.0%.

**The macOS profiler** `sample` (one sample per millisecond; trimmed output in `results/profile_M_sample.txt`): out of 496 samples, 435 (87.7%) were in `step()`, 18 (3.6%) in `district_stats()`, 2 in `top_hotspots()` and 40 (8.1%) in `fprintf` and the number formatting under it. Both methods agree that the stencil dominates. The output share differs (3.9% vs 8.1%) because of how the profile was taken: `sample` attached to one tier M process part-way through its 1.1 s run and recorded its last ~0.5 s (496 samples x 1 ms) until it exited. That window contains the whole output phase (about 45 ms, matching the 40 samples) but only part of the stencil phase, so output looks bigger. The in-code timers cover the whole run and give the correct shares.

**Hotspot.** The stencil update `step()` is the bottleneck: about 9 of every 10 seconds. Inside it, each cell does about 20 floating-point operations (including two divisions by dx, which a later optimisation could replace by multiplications) and moves 24-32 bytes.

**Second finding: the time per cell update depends on the tier.**

| Tier | Cell updates | Stencil time, minimum (s) | Time per update (ns) | Grids touched each step (cur + next + S) |
|---|---|---|---|---|
| S | 17,280,000 | 0.014436 | 0.835 | 0.35 MB |
| M | 1,205,452,800 | 1.028079 | 0.853 | 5.5 MB |
| L | 22,118,400,000 | 35.161727 | 1.590 | 34.6 MB |

S and M cost the same per update. Tier L costs 1.86 times more per update. The three arrays a step touches fit in the 16 MB L2 cache at tiers S and M but not at tier L, so at L every step must stream them from main memory. Our explanation is that tier L is limited by memory bandwidth rather than by arithmetic; Phase 3 should confirm it (for example with cache blocking, which should help only if this explanation is right).

## 5. Performance model

**Work.** cell updates = nx x ny x steps per hour x 48 (document 01, section 2). Each update is about 20 floating-point operations.

**Memory traffic.** Per update the stencil reads the old value (its neighbours are reused from cache), reads S, and writes the new value: 24 bytes, or 32 bytes if writing first loads the cache line. Measured at tier L, where the data come from main memory: 24-32 B / 1.590 ns = **15-20 GB/s** achieved by one core.

**Communication.** None in the serial program. For the parallel versions, document 02 estimates halo messages of 3.8-7.7 KB per process per step (MPI) and one barrier per step (OpenMP).

**Time model.** t = (cell updates) x t_update + (cells x 48) x t_stats + t_io, with t_update = 0.835 ns (measured on S), t_stats = 4.73 ns per cell per hour (measured on S: 0.003271 s / (14,400 x 48)).

**Prediction against measurement.** We fixed the model on tier S and computed the other tiers from the S rates alone. For tier M this is a consistency check, not a blind prediction: we had already seen tier M times during development. For tier L the prediction was written down before tier L was ever run:

| Predicted quantity | Predicted | Measured (minimum) | Error |
|---|---|---|---|
| Tier M stencil (from the S rate 0.835 ns; M times already seen) | 1.007 s | 1.028 s | -2.0% |
| Tier M hourly statistics (from the S rate; M times already seen) | 0.0523 s | 0.0476 s | +9.9% |
| Tier L stencil (from the M rate 0.853 ns, written down before the L run) | 18.86 s | 35.16 s | **-46%** |

The two tier M checks are within 10%. The tier L prediction failed: the measured time is 1.86 times the prediction. We report this honestly because it taught us the most: a model that only counts cell updates is right only while the data fit in the cache. The corrected model uses two rates: **0.85 ns per update when cur + next + S fit in the 16 MB L2 cache, 1.59 ns when they do not.**

Using the corrected model (a prediction, not a measurement): tier XL = 2.21 x 10^11 updates x 1.59 ns = about **352 s (5.9 minutes) per member** serially on this laptop.

## 6. Amdahl's law: the serial-fraction bound

Amdahl's law: with a fraction f of the time that cannot run in parallel, the speedup on p cores is at most S(p) = 1 / (f + (1 - f) / p), and never more than 1 / f.

The stencil and the hourly reductions can be parallelised (document 02). We count **reading inputs and writing outputs** as the serial part, because in our plan one process reads and writes the files. From the fastest runs:

| Tier | Serial part (load + write) | f | Bound p = 4 | Bound p = 8 | Bound p = infinity |
|---|---|---|---|---|---|
| S | 0.000960 + 0.003657 s | 0.206 | 2.47 | 3.27 | 4.85 |
| M | 0.011380 + 0.044483 s | 0.0493 | 3.48 | 5.95 | 20.3 |
| L | 0.071451 + 0.274613 s | 0.00967 | 3.89 | 7.49 | 103 |

Amdahl assumes every core is equally fast and the parallel part scales perfectly. Neither is true here: 4 of our 8 cores are slower efficiency cores, and at tier L memory bandwidth, not core count, is likely to be the limit (section 4). The real speedups will be lower than these bounds.

## 7. Predicted speedups (to be tested in Phase 2)

Each prediction says what would prove it wrong.

| ID | Platform and setting | Prediction | Why | Wrong if |
|---|---|---|---|---|
| P1 | OpenMP, 8 threads, tier M, whole program | 3.0 to 5.0 x | Amdahl bound 5.95; 4 cores are slower; about 5% barrier overhead | below 3.0 (a design or code problem) or above 5.95 (our timing is wrong) |
| P2 | OpenMP, 4 threads, tier M | 2.8 to 3.5 x | Amdahl bound 3.48 on 4 fast cores | below 2.8 |
| P3 | OpenMP, 8 threads, tier S | below 2 x | about 1.5 µs of work per thread per step, about the cost of one barrier; f = 0.21 | 2 x or more: then tier S is worth parallelising after all |
| P4 | OpenMP, 8 threads, tier L | 3 to 5 x | memory bandwidth: one core already uses 15-20 GB/s; the chip's published peak is 100 GB/s | above 5 x (then L was not bandwidth-limited) |
| P5 | MPI, 4 processes, tier M, row bands | 2.8 to 3.5 x | Amdahl 3.48; halo cost 0.01-0.05 s per forecast | below 2.8 (halo or start-up costs underestimated) |
| P6 | MPI, ensemble-parallel, 16 members on 4 processes | 3.6 to 4.0 x faster than 16 serial runs | members need no messages | below 3.6 |
| P7 | CUDA, tier L, data kept on the GPU | stencil time = 46 MB per step x 15,360 steps / (0.6 x GPU bandwidth); for a 300 GB/s GPU: about 3.9 s, about 9 x faster than our 35.2 s | the stencil streams memory; GPUs have more bandwidth | off by more than 2 x on the course GPU |
| P8 | Any platform, tier S | do not parallelise | 0.022 s serial already; overheads would dominate | a parallel S run is clearly faster end to end |

The course platform (core count, GPU model, node-hour cap) has not been announced; P7 is written as a formula so it can be checked once it is.

## 8. What this means for the 60-minute deadline (R1)

Serial times per member on this laptop: tier M 1.13 s, tier L 35.8 s (measured); tier XL about 352 s (predicted). For an ensemble run serially: 16 members at L take about 9.5 minutes, 32 members about 19 minutes; 16 members at XL about 94 minutes, which misses the deadline. Parallel versions in Phase 2 must therefore target tier XL (or a nested fine grid), and the 1 km quick-look run should stay serial.

## 9. How to reproduce

```
cd 03_Serial_Baseline
./run.sh            # build, test, generate, run S and M, compare
./bench.sh S 10     # timings -> results/timings_S.csv
./bench.sh M 10     # timings -> results/timings_M.csv
./bin/gen_data config/tier_L.cfg
./bench.sh L 3      # model check, about 2 minutes
./sensitivity.sh    # assumption sensitivity (document 01)
```
