# 02 Decomposition Design: SmogCast Phase 1

CC425 Parallel and Distributed Computing, Complex Computing Problem 1. Activity A1.2.

This document explains which parts of SmogCast can run at the same time, what workers must share, and how we plan to use OpenMP, MPI and CUDA in Phase 2. We have not yet written MPI or CUDA code, so those plans are reasoned estimates; Phase 2 will record what changed and why. All cost numbers come from our measured serial baseline on the instructor's dataset (document 04): one cell update takes about **0.95 ns** (tier M; 1.00 ns at tier S), the hourly reductions about **4.4 ns per cell per hour**, and reading the input CSV about **149 ns per row**.

## 1. Dependency analysis

The program has six kinds of work. For each we ask: what does it read, what does it write, and does it need the result of another piece of work?

| Work | Reads | Writes | Depends on | Can run in parallel? |
|---|---|---|---|---|
| Reading the input files | 2 CSV files (3.2 million rows at tier M) | the initial field and, per hour and cell, S, u and v | nothing | **Yes, with care**: rows are independent, but a text file must be split at line ends (section 7.4) |
| Cell update in one step (the stencil) | old C of the cell and its 4 side neighbours; the cell's own S, u, v for this hour | new C of that cell only | the whole previous step | **Yes**: all cells of one step are independent of each other |
| One time step after another | the full field of the previous step | the full new field | the previous step | **No**: step n+1 needs every neighbour from step n (true dependence in time) |
| Boundary (halo) fill | edge cells | the halo ring | the boundary rule | Fixed rule: done once at the start. Zero-gradient: before every step, tiny (4 x 256 values at tier M) |
| Hourly reductions (district mean, max, exposure, counts, top-20) | the field at the end of the hour | about 70 numbers + 20 hotspots | the last step of the hour | **Yes**, as a reduction: sums, maxima and counts can be combined in any grouping |
| Ensemble members (later phases) | their own inputs | their own field | nothing | **Yes**: members are fully independent. This dataset has only one member. |

**Evidence that cells in one step are independent.** In `step()` (file `src/model.cpp`) every write goes to `next` and every read comes from `cur`; the test `test_step_does_not_write_current_grid_or_next_halo` checks that the old grid is unchanged after a step and that the halo of `next` is never written. So any order of cells, or any split of cells between workers, gives exactly the same new values. The wind is now different in every cell, but it is an input that is only read, so it adds no dependence.

**Why steps cannot overlap.** The new value of cell (i, j) at step n+1 uses cell (i+1, j) at step n. Information moves one cell per step, so after k steps a cell has been influenced by every cell up to k cells away. A worker therefore cannot run ahead of its neighbours by more than its halo allows (see section 3).

## 2. Why double buffering (current_grid and next_grid)

We keep two full grids. Every step reads only `cur` and writes only `next`; then the two grids are swapped with `std::swap`, which only exchanges the two `std::vector`s' internal pointers (no copying):

```
for each step:
    (zero-gradient boundary only: fill the halo of cur from its edge cells)
    for every cell (i, j):  next(i,j) = update using cur(i,j), its 4 neighbours, S, u, v
    std::swap(cur, next)     -- exchanges the storage of the two grids, no data copied
```

**Why an in-place update is unsafe.** With one grid, a cell would read some neighbours that were already updated in this step and some that were not. We worked a small example by hand: a 3 x 3 grid, all zeros except 100 in the centre, no wind, K dt / dx² = 0.05.

| Cell | Correct (two grids) | In-place, rows bottom to top, left to right |
|---|---|---|
| centre | 80 | 80.5 (it read two neighbours that had already become 5) |
| right-hand cell of the bottom row | 0 | 0.25 (it read its left neighbour, already updated to 5) |

The in-place answer depends on the loop order, so it is a different (and wrong) method. In parallel it is worse: the result depends on which thread happens to run first, so two runs can give different answers. This is a race condition. Double buffering removes it, at the cost of one extra grid of memory (0.53 MB at tier M, 2.1 MB at tier L).

**A detail of our fixed boundary.** Because `step()` never writes a halo, the halo values set at the start stay in both grids for the whole run. The fixed boundary therefore costs nothing per step. With the zero-gradient rule the halo of `cur` is refilled before every step.

## 3. Halo width

A halo (ghost cell) is a copy of a value owned by a neighbouring worker, kept next to the worker's own block so its edge cells can be updated.

- **Width 1.** The diffusion term reads only the 4 side neighbours and the first-order upwind term reads one cell upwind. Nothing reaches 2 cells away, so a halo of **one cell** is enough. Our serial grid already stores this ring (row 0, row ny+1, column 0, column nx+1), which is exactly the halo layout an MPI block will use.
- **Only C needs a halo.** S, u and v are read only at the cell itself, so a worker needs them only for its own cells, never its neighbours'.
- **No corner exchange.** The 5-point stencil never reads diagonal neighbours, so with 2D blocks only the 4 side strips need to be exchanged, never the corner cells.
- **Every step.** Because the halo is 1 wide, neighbours must swap halos once per time step (2,352 times for one tier M forecast).
- **Physical edges.** Only workers that touch the edge of the domain apply the boundary rule; inner edges get their halo from a neighbour.
- **Wider halo, considered.** A halo of width k lets workers exchange only every k steps, at the cost of recomputing a strip of k cells of the neighbour's area. We keep width 1 for Phase 2 and will test wider halos in Phase 3 only if message latency turns out to dominate.

## 4. Hourly reductions

After the last step of each hour we reduce 65,536 (tier M) cell values to a few numbers per district:

- sum of C, number of cells, sum of population, sum of population x C (for the means and exposure), the maximum, and two threshold counts. All of these are **associative**: partial results from different workers can be added (or max-ed) together in any grouping.
- **Top-20 hotspots**: each worker finds its own top 20; the final top 20 must be among those candidates, so a merge of P x 20 candidates gives the answer. Our tie rule (equal values: lower row first, then lower column) makes the result the same whatever the split.
- **Floating-point note.** Adding the same numbers in a different order can change the last bits of a sum. Parallel district means may therefore differ from serial in the last digits (for 65,536 terms the worst case is about 65,536 x 1.11 x 10^-16 = 7.3 x 10^-12 relative); Phase 2 must set and justify the tolerance (document 01, R4).
- **Cost.** Measured: about 4.4 ns per cell per hour for all reductions together, against about 47 ns per cell per hour for the 49 stencil steps of tier M (49 x 0.95 ns). Reductions are 2.1% of the tier M run, so they matter less than the stencil, but they must still be parallel to keep the serial part small.

## 5. Grid partitioning (diagram)

We store the grid row by row (row-major order), so a row is contiguous in memory. That is why we prefer **row bands** for OpenMP and for 1D MPI: a halo row is one contiguous block of memory that can be sent without packing, while a halo column is spread out (one value every 258 doubles at tier M) and must be packed first.

![Figure 1. (a) the 5-point stencil; (b) OpenMP row bands; (c) MPI 2 x 2 blocks with a 1-cell halo; (d) CUDA thread blocks of 16 x 16 cells. Tier M (256 x 256) shown.](partition.png 80)

## 6. Foster's four steps applied to SmogCast

| Foster step | What it means | Our design |
|---|---|---|
| 1. Partitioning | Split the work into the smallest sensible tasks | Domain: one task per cell per time step (65,536 tasks per step at tier M). Functional: input reading, stencil, boundary fill, reductions, output. Data: the input file split into row ranges. Ensemble: one task per member, when members exist. |
| 2. Communication | Find which tasks need data from others | Each cell task needs its 4 side neighbours from the previous step (local, regular, every step). Reductions need every cell once per hour (global, 48 times). Input rows must reach the worker that owns those cells. |
| 3. Agglomeration | Group small tasks into larger ones to cut overhead | One cell takes about 0.95 ns, far less than any scheduling or messaging cost, so cells are grouped: whole row bands per thread, whole blocks per MPI process, 16 x 16 tiles per CUDA block. Input rows are grouped into large byte ranges, one per thread. |
| 4. Mapping | Assign the groups to processors | OpenMP: one row band per core. MPI: one block per process, neighbours placed on the same node where possible. CUDA: one thread per cell, tiles scheduled by the GPU. |

## 7. Platform strategies with cost estimates

Estimates use our measured numbers: 0.95 ns per cell update, 4.4 ns per cell per hour for reductions, 149 ns per input row.

### 7.1 OpenMP (shared memory, one computer)

- **Work split.** `#pragma omp parallel for schedule(static)` over the row loop `i` of `step()`: each thread gets a band of whole rows. The swap of the two grids stays outside the parallel loop.
- **Granularity.** Tier M with 8 threads: 32 rows x 256 cells = 8,192 cells per thread per step, about 7.8 µs of work. A barrier costs roughly 1-2 µs, so overhead is 13-26%: tier M is small for 8 threads. Tier S with 8 threads: 8 rows x 64 cells = 512 cells, about 0.5 µs of work, less than one barrier, so **tier S should stay serial**.
- **Communication.** None explicit; threads share the grids. Neighbouring bands read each other's edge rows from shared memory (cache traffic only).
- **Synchronization.** One implicit barrier at the end of each step's parallel loop (2,352 per tier M forecast), so no thread starts step n+1 before all of step n is written. Hourly reductions: per-thread arrays of district sums, counts and maxima, combined after the loop (or the `reduction` clause for arrays), plus per-thread top-20 lists merged by one thread.
- **Watch-outs.** Our Mac has 4 fast and 4 slow cores; equal static bands make the fast threads wait for the slow ones. We will compare `static`, `dynamic` with chunks of rows, and 4 vs 8 threads. Input reading must be parallel too (7.4), or the whole-program speedup stays below 1.3 (document 04, section 6).

### 7.2 MPI (separate processes, messages)

- **Work split.** Row bands (1D) or 2D blocks. Each process holds its own block plus a 1-cell halo, and only its own cells' S, u and v.
- **Communication per step.** Row bands, 4 ranks, tier M: an inner rank sends 2 rows x 256 x 8 B = 4 KB and receives the same. 2 x 2 blocks: each rank has 2 neighbours and sends 2 x 128 x 8 B = 2 KB. With 16 ranks, row bands still send 4 KB each but 4 x 4 blocks send only 4 x 64 x 8 B = 2 KB per rank: blocks scale better.
- **Cost estimate.** 2,352 steps x 2 exchanges. With a latency of about 1-5 µs per message inside one computer, halo exchange costs about 5-24 ms per forecast, against about 37 ms of stencil work per rank with 4 ranks at tier M: 13-64% overhead. **Domain decomposition with MPI is marginal at tier M**; it pays off only at larger grids (tier L: 4,992 exchanges, about 10-50 ms, against about 0.9 s of stencil per rank with the measured memory layout, 3.74 s / 4; about 0.3 s with the one-block layout of document 04, section 4).
- **Inputs.** The forcing is 75 MB of doubles at tier M (302 MB at L). Either rank 0 reads everything and sends each rank its rows (`MPI_Scatterv`, once per hour of data), or the CSV is converted once to a binary file so each rank can read its own block directly.
- **Synchronization.** `MPI_Sendrecv` with the upper and lower neighbour (paired, so it cannot deadlock), or `MPI_Isend`/`MPI_Irecv` plus `MPI_Waitall`. Hourly: `MPI_Allreduce` with `MPI_SUM` and `MPI_MAX` on about 70 numbers, and `MPI_Gather` of each rank's top 20 to rank 0 (48 times per forecast).
- **Edge case.** 256 rows over 7 ranks does not divide evenly: the first 256 mod 7 = 4 ranks get 37 rows, the other 3 get 36. Phase 2 must test such counts.

### 7.3 CUDA (GPU)

- **Work split.** A 2D kernel, one thread per cell, blocks of 16 x 16 threads (Figure 1d). Tier L has 262,144 cells = 1,024 blocks per step.
- **Memory and transfers.** `cur`, `next` and the district/population arrays stay on the GPU for the whole run. The hour's S, u and v (3 x 2.1 MB at tier L) are copied in once per simulated hour, 302 MB in total, about 0.03 s at 12 GB/s. Copying the field to the CPU every step would move 2.1 MB x 4,992 steps = 10.5 GB, far more than needed, so it is rejected.
- **Granularity.** One kernel launch per step (about 5 µs launch cost x 4,992 = 0.025 s for tier L) against about 10.5 MB read and written per step (cur, next, S, u, v), about 0.06 ms on a GPU that reaches 180 GB/s. Tier S (4,096 cells) is far too small to fill a GPU: the launches would cost more than the work.
- **Synchronization.** The end of a kernel is a global barrier; swapping `cur` and `next` is a host-side pointer swap. Hourly reductions: a reduction kernel with shared-memory partial sums per block, or (first version) copy the field to the host once per hour: 2.1 MB x 48 = 101 MB per forecast at tier L.
- **The CPU still reads the CSV.** At tier L reading takes 1.9 s, more than our predicted GPU stencil time, so the input format matters as much as the kernel.
- **Course GPU unknown.** We have no NVIDIA GPU on our development Mac; the strategy must be tested on the course platform.

### 7.4 Parallel input reading (new, because of this dataset)

The forcing file is ordered by hour, then row, then column, and every row carries its own hour, row and column numbers. A thread can therefore start at any byte offset, skip to the next line end, and know exactly which array entries its rows fill; all rows can be parsed independently. Plan: split the file into P byte ranges, one per thread, each thread parses its own range and checks its own rows; the order check becomes "each row's numbers match the position it fills, and every position is filled exactly once". Alternative: convert the CSV once into a binary file (one double per value), which removes text parsing from every later run. Both are Phase 2/3 work and both must keep the input checks.

## 8. Ensemble-parallel versus domain decomposition

| | Ensemble-parallel (one member per worker) | Domain decomposition (one block per worker) |
|---|---|---|
| Communication | None during the run; one count of exceedances at the end | A halo exchange every step, a reduction every hour |
| Code change | Small: run the serial code per member | Larger: halos, ranks, reductions |
| Memory per worker | A full grid plus that member's forcing (78 MB at M, 313 MB at L, 1.25 GB at XL) | Only its block |
| Most workers useful | The number of members | Many (limited by halo cost) |
| Time for one member | Unchanged (5.78 s at L serial) | Shorter |
| Usable with this dataset | No: it has one member | Yes |

Our plan: domain decomposition for Phase 2 (the only option this dataset allows), with input reading included. If ensemble inputs are supplied later, members across MPI processes or nodes (almost free of communication) and domain decomposition with OpenMP inside each process when a single member is too slow.

## 9. Rejected alternatives

| Alternative | Why we rejected it |
|---|---|
| In-place update (one grid) | Changes the method and creates races (section 2, hand-computed example). |
| One task per cell (fine-grained OpenMP tasks or `schedule(dynamic, 1)`) | Scheduling one cell costs far more than its 0.95 ns of work; neighbouring threads would also write the same 128-byte cache lines (false sharing). |
| Column bands for MPI | Halo columns are not contiguous in our row-major layout and would need packing every step; row bands do the same job without packing. |
| Copying the field between CPU and GPU every step | 10.5 GB of transfers per tier L forecast; the GPU would wait on the bus. |
| Parallelising only the stencil | At tier M the input reading is 73% of the run, so the whole program could never become more than 1.33 times faster (document 04). |
| Wider halo (k > 1) now | Fewer messages but extra recomputation and more complex code; postponed to Phase 3 and only if measured message latency is the bottleneck. |
