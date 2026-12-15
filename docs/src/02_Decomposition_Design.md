# 02 Decomposition Design: SmogCast Phase 1

CC425 Parallel and Distributed Computing, Complex Computing Problem 1. Activity A1.2.

This document explains which parts of SmogCast can run at the same time, what workers must share, and how we plan to use OpenMP, MPI and CUDA in Phase 2. We have not yet written MPI or CUDA code, so those plans are reasoned guesses; Phase 2 will record what changed and why. All cost numbers come from our measured serial baseline (document 04): one cell update takes about **0.85 ns** when the grids fit in the cache (tiers S and M) and about **1.59 ns** when they do not (tier L).

## 1. Dependency analysis

The program has five kinds of work. For each we ask: what does it read, what does it write, and does it need the result of another piece of work?

| Work | Reads | Writes | Depends on | Can run in parallel? |
|---|---|---|---|---|
| Cell update in one step (the stencil) | old C of the cell and its 4 side neighbours, S, wind | new C of that cell only | the whole previous step | **Yes**: all cells of one step are independent of each other |
| One time step after another | the full field of the previous step | the full new field | the previous step | **No**: step n+1 needs every neighbour from step n (true dependence in time) |
| Boundary (halo) fill before a step | the hour's inflow values | the halo ring | the hour number | Yes, but it is tiny (4 x 120 to 4 x 2,400 values) |
| Hourly reductions (district mean, max, exposure, counts, top-20) | the field at the end of the hour | about 70 numbers + 20 hotspots | the last step of the hour | **Yes**, as a reduction: sums, maxima and counts can be combined in any grouping |
| Ensemble members | their own wind | their own field | nothing | **Yes**: members are fully independent |

**Evidence that cells in one step are independent.** In `step()` (file `src/model.c`) every write goes to `next` and every read comes from `cur`; the test `test_step_does_not_write_current_grid` checks that the old grid is unchanged after a step. So any order of cells, or any split of cells between workers, gives exactly the same new values.

**Why steps cannot overlap.** The new value of cell (i, j) at step n+1 uses cell (i+1, j) at step n. Information moves one cell per step, so after k steps a cell has been influenced by every cell up to k cells away. A worker therefore cannot run ahead of its neighbours by more than its halo allows (see section 3).

## 2. Why double buffering (current_grid and next_grid)

We keep two full grids. Every step reads only `cur` and writes only `next`; then the two pointers are swapped (no copying):

```
for each step:
    fill the halo of cur
    for every cell (i, j):  next(i,j) = update using cur(i,j) and its 4 neighbours
    swap(cur, next)          -- 2 pointer assignments, no data copied
```

**Why an in-place update is unsafe.** With one grid, a cell would read some neighbours that were already updated in this step and some that were not. We worked a small example by hand: a 3 x 3 grid, all zeros except 100 in the centre, no wind, K dt / dx² = 0.05.

| Cell | Correct (two grids) | In-place, rows bottom to top, left to right |
|---|---|---|
| centre | 80 | 80.5 (it read two neighbours that had already become 5) |
| right-hand cell of the bottom row | 0 | 0.25 (it read its left neighbour, already updated to 5) |

The in-place answer depends on the loop order, so it is a different (and wrong) method. In parallel it is worse: the result depends on which thread happens to run first, so two runs can give different answers. This is a race condition. Double buffering removes it, at the cost of one extra grid of memory (1.84 MB at tier M, 11.5 MB at tier L).

## 3. Halo width

A halo (ghost cell) is a copy of a value owned by a neighbouring worker, kept next to the worker's own block so its edge cells can be updated.

- **Width 1.** The diffusion term reads only the 4 side neighbours and the first-order upwind term reads one cell upwind. Nothing reaches 2 cells away, so a halo of **one cell** is enough. Our serial grid already stores this ring (row 0, row ny+1, column 0, column nx+1), which is exactly the halo layout an MPI block will use.
- **No corner exchange.** The 5-point stencil never reads diagonal neighbours, so with 2D blocks only the 4 side strips need to be exchanged, never the corner cells.
- **Every step.** Because the halo is 1 wide, neighbours must swap halos once per time step (5,232 times for one tier M forecast).
- **Wider halo, considered.** A halo of width k lets workers exchange only every k steps, at the cost of recomputing a strip of k cells of the neighbour's area. We keep width 1 for Phase 2 and will test wider halos in Phase 3 only if message latency turns out to dominate.

## 4. Hourly reductions

After the last step of each hour we reduce 230,400 (tier M) cell values to a few numbers per district:

- sum of C, number of cells, sum of population, sum of population x C (for the means and exposure), the maximum, and two threshold counts. All of these are **associative**: partial results from different workers can be added (or max-ed) together in any grouping.
- **Top-20 hotspots**: each worker finds its own top 20; the final top 20 must be among those candidates, so a merge of P x 20 candidates gives the answer. Our tie rule (equal values: lower row first, then lower column) makes the result the same whatever the split.
- **Floating-point note.** Adding the same numbers in a different order can change the last bits of a sum. Parallel district means may therefore differ from serial in the last digits (for 230,400 terms the worst case is about 230,400 x 1.1 x 10^-16 = 2.6 x 10^-11 relative); Phase 2 must set and justify the tolerance (document 01, R4).
- **Cost.** Measured: about 4.3 ns per cell per hour for all reductions together, versus about 93 ns per cell per hour for the 109 stencil steps of tier M. Reductions are about 4% of the run, so they matter less than the stencil but must still be parallel to keep the serial fraction low.

## 5. Grid partitioning (diagram)

We store the grid row by row (C order), so a row is contiguous in memory. That is why we prefer **row bands** for OpenMP and for 1D MPI: a halo row is one contiguous block of memory that can be sent without packing, while a halo column is spread out (one value every 482 doubles at tier M) and must be packed first.

![Figure 1. (a) the 5-point stencil; (b) OpenMP row bands; (c) MPI 2 x 2 blocks with a 1-cell halo; (d) CUDA thread blocks of 16 x 16 cells.](partition.png 80)

## 6. Foster's four steps applied to SmogCast

| Foster step | What it means | Our design |
|---|---|---|
| 1. Partitioning | Split the work into the smallest sensible tasks | Domain: one task per cell per time step (230,400 tasks per step at tier M). Functional: stencil, boundary fill, reductions, output. Ensemble: one task per member. |
| 2. Communication | Find which tasks need data from others | Each cell task needs its 4 side neighbours from the previous step (local, regular, every step). Reductions need every cell once per hour (global, 48 times). Members need nothing from each other until the final probability count. |
| 3. Agglomeration | Group small tasks into larger ones to cut overhead | One cell takes about 0.85 ns, far less than any scheduling or messaging cost, so cells are grouped: whole row bands per thread, whole blocks per MPI process, 16 x 16 tiles per CUDA block. Members can be grouped per process. |
| 4. Mapping | Assign the groups to processors | OpenMP: one row band per core. MPI: one block (or one group of members) per process, neighbours placed on the same node where possible. CUDA: one thread per cell, tiles scheduled by the GPU. |

## 7. Platform strategies with cost estimates

Estimates use our measured numbers: 0.85 ns per cell update in cache, 1.59 ns from main memory, 4.3 ns per cell per hour for reductions.

### 7.1 OpenMP (shared memory, one computer)

- **Work split.** `#pragma omp parallel for schedule(static)` over the row loop `i` of `step()`: each thread gets a band of whole rows. The halo fill and the pointer swap stay outside the parallel loop.
- **Granularity.** Tier M with 8 threads: 60 rows x 480 cells = 28,800 cells per thread per step, about 24 µs of work. A barrier costs roughly 1-2 µs, so overhead is about 5%. Tier S with 8 threads: 15 rows x 120 cells = 1,800 cells, about 1.5 µs of work, as small as the barrier itself, so **tier S should stay serial**.
- **Communication.** None explicit; threads share the grids. Neighbouring bands read each other's edge rows from shared memory (cache traffic only).
- **Synchronization.** One implicit barrier at the end of each step's parallel loop (5,232 per tier M forecast), so no thread starts step n+1 before all of step n is written. Hourly reductions: per-thread arrays of district sums, counts and maxima, combined after the loop (or the `reduction` clause for arrays), plus per-thread top-20 lists merged by one thread.
- **Watch-outs.** Our Mac has 4 fast and 4 slow cores; equal static bands make the fast threads wait for the slow ones. We will compare `static`, `dynamic` with chunks of rows, and 4 vs 8 threads.

### 7.2 MPI (separate processes, messages)

- **Work split.** Row bands (1D) or 2D blocks. Each process holds its own block plus a 1-cell halo. Rank 0 reads the inputs and sends each rank its part of S, population and districts (once); winds and inflow are tiny and broadcast.
- **Communication per step.** Row bands, 4 ranks, tier M: an inner rank sends 2 rows x 480 x 8 B = 7.7 KB and receives the same. 2 x 2 blocks: each rank has 2 neighbours and sends 2 x 240 x 8 B = 3.8 KB. With 16 ranks, row bands still send 7.7 KB each but 4 x 4 blocks send only 4 x 120 x 8 B = 3.8 KB per rank: blocks scale better.
- **Cost estimate.** 5,232 steps x 2 exchanges. With a latency of about 1-5 µs per message inside one computer, halo exchange costs about 0.01-0.05 s per forecast, against about 0.26 s of stencil work per rank with 4 ranks at tier M (5-20% overhead).
- **Synchronization.** `MPI_Sendrecv` with the upper and lower neighbour (paired, so it cannot deadlock), or `MPI_Isend`/`MPI_Irecv` plus `MPI_Waitall`. Hourly: `MPI_Allreduce` with `MPI_SUM` and `MPI_MAX` on about 70 numbers, and `MPI_Gather` of each rank's top 20 to rank 0 (48 times per forecast).
- **Edge case.** 480 rows over 7 ranks does not divide evenly: the first 480 mod 7 = 4 ranks get one extra row. Phase 2 must test such counts.

### 7.3 CUDA (GPU)

- **Work split.** A 2D kernel, one thread per cell, blocks of 16 x 16 threads (Figure 1d). Tier L has 1.44 million cells = 5,625 blocks per step.
- **Memory and transfers.** `cur`, `next`, S and the district/population arrays stay on the GPU for the whole run (about 52 MB at tier L). Only the hour's wind (2 numbers) and inflow (1,200 numbers) go in per hour. Copying the field to the CPU every step would move 11.5 MB x 15,360 steps = 177 GB, far more than the computation needs, so it is rejected.
- **Granularity.** One kernel launch per step (about 5 µs launch cost x 15,360 = 0.08 s for tier L) against an estimated 0.15-0.25 ms of work per step on a GPU with 200-300 GB/s of memory bandwidth (46 MB moved per step). Tier S (14,400 cells) is too small to fill a GPU: the launches would cost more than the work, so the S quick-look run should stay on the CPU.
- **Synchronization.** The end of a kernel is a global barrier; swapping `cur` and `next` is a host-side pointer swap. Hourly reductions: a reduction kernel with shared-memory partial sums per block, or (first version) copy the field to the host once per hour: 11.5 MB x 48 = 0.55 GB per forecast, about 0.05 s at 12 GB/s.
- **Course GPU unknown.** We have no NVIDIA GPU on our development Mac; the strategy must be tested on the course platform.

## 8. Ensemble-parallel versus domain decomposition

| | Ensemble-parallel (one member per worker) | Domain decomposition (one block per worker) |
|---|---|---|
| Communication | None during the run; one count of exceedances at the end | A halo exchange every step, a reduction every hour |
| Code change | Small: run the serial code per member | Larger: halos, ranks, reductions |
| Memory per worker | A full grid (35 MB at L, 138 MB at XL) | Only its block |
| Most workers useful | 16 or 32 (the number of members) | Many (limited by halo cost) |
| Time for one member | Unchanged (35.8 s at L serial) | Shorter |
| Best when | Many members and enough memory per worker | One big member, or more workers than members |

Our plan: ensemble-parallel across MPI processes or nodes (it is almost free of communication) and domain decomposition with OpenMP inside each process when a single member is too slow, for example tier XL. Phase 2 will implement the required domain decomposition for each platform; Phase 3 will compare both.

## 9. Rejected alternatives

| Alternative | Why we rejected it |
|---|---|
| In-place update (one grid) | Changes the method and creates races (section 2, hand-computed example). |
| One task per cell (fine-grained OpenMP tasks or `schedule(dynamic, 1)`) | Scheduling one cell costs far more than its 0.85 ns of work; neighbouring threads would also write the same 128-byte cache lines (false sharing). |
| Column bands for MPI | Halo columns are not contiguous in our row-major layout and would need packing every step; row bands do the same job without packing. |
| Copying the field between CPU and GPU every step | 177 GB of transfers per tier L forecast; the GPU would wait on the bus. |
| Wider halo (k > 1) now | Fewer messages but extra recomputation and more complex code; postponed to Phase 3 and only if measured message latency is the bottleneck. |
