# Reactant GPU performance of `BulkRichardsonDiffusion`

> Status: **in progress**. Cause found (raised tridiagonal solves: read-back of the layer above gives O(L²) fusions,
> clamped layer indices give gathers); fix prototyped as V2 (correct, removes −82 % of the scheme's cost at T256L8
> as V1 did, the step at T256L24 2.4 times faster); full-model V2 timings running; implementation awaits sign-off.

Date of initial draft: 2026-11-27

Base revision: `dacce5931` (`origin/mg/investigate-reactant-warning` = `origin/main` `a531cdf32` + `fb8723467`
"vertical diffusion without runtime loops" + changelog). This document lives in the main checkout on
`mg/performance-investigation` (committed by the user).

## Originating prompt

> make a very quick regression check of Reactant GPU of `main` against the last released version

> the current state should be mg/investigate-reactant-warning, not main

> Okay we need to find the proper reason for this and improve the performance. Our inital experiments in the
> BulkRichardonDiffusion implementation (see plan) showed very good GPU performacne for the scheme. In your analysis
> please target T256L8 for now, as this is a good compromise between performance nad high-res. Final confirmations
> should be done with T512L24 as well though

> also make a new plan for this investigation and keep track of it

## Revision log

- 2026-11-27: initial draft, after the regression check of the branch against v0.25.0.
- 2026-11-27, user: "a suspicion i have it that the rewrite to the column range form caused problem. continue your
  current investigation but add this as a thing to check in case you are out of ideas" → hypothesis H6.
- 2026-11-27, user: "in your tests you don't have to use very long rollouts, our benchmarks also don't use long
  rollouts" → timing runs from now on with about 50–100 steps × 3 timed runs (the running phase 0 job uses 200 × 5,
  a few seconds of GPU time against minutes of compilation, so it was not restarted).
- 2026-11-27, after a session restart ("continue here"): two sessions work on this plan. `speedyweather-jl-a0`
  (talking to the user) owns this document and the isolated-kernel experiments on the login02 A40;
  `speedyweather-jl-da` owns the full-model timings on the H100 (`submit_variants.sh`, `step_time.jl`, now with a
  `VARIANT_FILE` env var) and reports its results to a0. One `gpushort` slot each, no commits by either.
- 2026-11-27 16:30, after a second "continue": the user talks to the new session `speedyweather-jl-17`, which took
  over a0's lane (plan document, isolated kernels on the A40, `variants/`); a0 stopped. da keeps the H100 lane.
- 2026-11-27 ~16:50: session da ended after job 3644975; 17 does both lanes from now on (full-model jobs with
  `$W/submit_variants.sh` and `$W/submit_attribution.sh`).
- 2026-11-27 ~17:25, after a third and fourth "continue": sessions `speedyweather-jl-46` and then
  `speedyweather-jl-f7` took over in turn; f7 now does everything (`$W/submit_runs.sh` for full-model runs).

## Problem description

Debug benchmark (`manual_benchmarking.jl reactant-nvidia-gpu --debug --length 2`, PrimitiveWet, Float32) on an H100,
Reactant 0.2.308 for both, harness of `origin/main` for both, one run each (job 3618632 for v0.25.0, 3623898 for
the branch; `$R/results/report_branch.md`, `$R = /p/tmp/maxgelbr/code/Speedy2/claude_regression_reactant_2026-11-27`).
Time per step = Δt / (SYPD · 365.25).

| T | L | Δt [s] | v0.25.0 SYPD | branch SYPD | change | v0.25.0 [ms/step] | branch [ms/step] | added [ms/step] |
|---|---|---|---|---|---|---|---|---|
| 32 | 8 | 2400 | 24287 | 33718 | +39 % | 0.271 | 0.195 | −0.08 |
| 43 | 8 | 1786 | 17828 | 9759 | −45 % | 0.274 | 0.501 | +0.23 |
| 64 | 8 | 1200 | 9593 | 5832 | −39 % | 0.342 | 0.563 | +0.22 |
| 86 | 8 | 893 | 5483 | 3712 | −32 % | 0.446 | 0.659 | +0.21 |
| 128 | 8 | 600 | 2450 | 1469 | −40 % | 0.670 | 1.118 | +0.45 |
| 32 | 16 | 2400 | 12034 | 11820 | −2 % | 0.546 | 0.556 | +0.01 |
| 128 | 16 | 600 | 1328 | 876 | −34 % | 1.237 | 1.875 | +0.64 |

Geometric mean −26 %. Spread of the 5 timed runs per configuration 0–4 %, so this is not noise. The added time is
roughly constant (≈ 0.22 ms) from T43 to T86 at L8 and grows at T128, and T32 got *faster*.

## Background

- **What the bulk Richardson plan measured** (`2026-11-19-bulk-richardson.md`, 8.4, 8.5, 8.17.3): GPU costs with
  **CUDA.jl only**. There the scheme roughly doubles the fused column kernel but costs only 1.4–2.8 % of a time
  step at T256/T512 (e.g. +0.52 ms on an 18.5 ms step at T256L24). For Reactant only the *correctness* of raising
  was checked, on Reactant's CPU backend (8.3, 8.17.4). **Reactant performance on the GPU was never measured.**
- 2026-11-21 Reactant GPU regression check with bisection (`claude_regression_reactant_2026-11-21/`): −31 % to −38 %
  against main and v0.25.0, first bad commit `b7bdfdd1e` "make it default" on the bulk Richardson branch.
- v0.25.0 has no vertical diffusion by default (`vertical_diffusion = nothing`). The scheme became the default with
  #1422 (`cfc468500` on main). Between v0.25.0 and the branch there are 18 other PRs (#1362 diagnostics, #1408
  compilable output, #1431 reevaporation, …), none of them measured on Reactant GPU individually since 2026-11-21.
- Structure of the scheme on the branch: written for a range of columns. On the CPU all columns at once (layers
  outer, columns inner, `@simd`); in the fused column kernel (CUDA, Reactant) one column per thread, passed as
  `SingleColumn(ij)` (`fb8723467`, so that the column loops have a compile-time length of one). The layer loops
  (`1:nlayers`, `(nlayers-1):-1:1`, …) have run-time bounds (`model.geometry.nlayers`, `size(x, 2)`): virtual
  temperature, boundary layer height, the stability correction, the conductances, and per coupled pair of variables
  one forward and one backward sweep, with values of layer k−1 read back from arrays written in the same loop.
  Scratch: two 3D (`a`, `b`) and two 2D arrays.
- Rough scale: if the added 0.45 ms at T128L8 (0.5 M point-layers) is all the scheme, Reactant spends about ten times
  more per point-layer than CUDA.jl did at T256L24 (0.52 ms for 6.3 M).

## Hypotheses

- **H1, loops as XLA while loops.** Layer loops with run-time trip counts are raised to `stablehlo.while`. XLA runs
  a while loop on the GPU from the host: the predicate is copied to the host each iteration, which synchronises and
  breaks command buffers (CUDA graphs). That gives a per-step overhead roughly independent of the grid, as seen from
  T43 to T86. Check: count `while` in the optimised HLO; nsys timeline (device-to-host copies, gaps between
  kernels). Fix candidates: compile-time layer count (unrolled loops), XLA options for while loops.
- **H2, whole-array copies per layer.** Each loop iteration reads and writes layer slices of 3D arrays through
  `dynamic_slice`/`dynamic_update_slice`. If XLA cannot do these in place it copies whole arrays per iteration, a
  cost that grows with grid size × layers (T128, L16). Check: copies in the HLO buffer assignment, memcpy in nsys.
- **H3, lost fusion.** The scheme splits the fused column kernel into many kernels or keeps the other
  parameterizations from fusing, so they get slower too. Check: kernels of the column parameterizations with and
  without the scheme.
- **H4, not the scheme.** Part of the difference comes from other changes since v0.25.0. Check: the branch with
  `vertical_diffusion = nothing` against v0.25.0.
- **H5, T32 faster.** Unexplained; low priority, but may point to a compilation choice (e.g. command buffers) that
  changes with resolution.
- **H6, the range form (user's suspicion).** The rewrite of the scheme into the column-range form (layers outer,
  `@simd ivdep` column loops inside, values of layer k−1 read back from arrays) raises differently from the earlier
  per-column form. Evidence so far against it as the *only* cause: the 2026-11-21 bisect ran on the per-column form
  (the range form was only planned that day) and already found −31 % to −38 % at "make it default" (`b7bdfdd1e`),
  with debug-sweep numbers close to today's. It may still add to the cost. Check if H1–H3 leave it open: the last
  per-column commit of the bulk Richardson branch against the range form, T256L8, Reactant GPU, same harness. On
  `origin/mg/bulk-richardson-reimplemented` the range form is `edb7675f2` ("flip loop order", 2026-11-23); the
  scheme's previous commit is `161719fed` (bounds-check fixes, per column). #1422 was squash-merged, so these
  commits are only on that branch.

## Phases

Workspace outside the repository: `$W = /p/tmp/maxgelbr/code/Speedy2/claude_reactant_vdiff_perf_2026-11-27/`
(scripts, logs, prototype trees). H100 via Slurm on `gpushort` only (user's choice), Reactant 0.2.308 pinned unless
noted, Float32, default `PrimitiveWetModel` from the default initial conditions plus a spin-up.

0. **Reproduce and attribute at T256L8.** ms per step of the compiled time loop (compiled once, several timed runs)
   for v0.25.0 (no scheme), the branch with `vertical_diffusion = nothing`, and the branch as is. The same two branch
   setups with CUDA.jl as the reference for what the scheme should cost. Result: how much of the slowdown is the
   scheme (H4).
1. **Locate.** For the branch with and without the scheme: the optimised HLO (`XLA_FLAGS=--xla_dump_to`): while
   loops, fusions, copies of the time-step body; an nsys (or Reactant `with_profiler`) profile of the timed runs:
   which kernels or gaps make up the added time. Result: H1–H3 confirmed or ruled out.
2. **Prototype fixes** outside the repository, each measured at T256L8 on Reactant GPU and CUDA.jl, and checked for
   correct raising (raised against not raised on the same state, as in 8.17.4 of the bulk Richardson plan).
   Candidates follow from phase 1.
3. **Implement** the chosen fix on `mg/investigate-reactant-warning`, after the user has signed off on the choice.
   Tests: `test/parameterizations/vertical_diffusion.jl`, Reactant correctness CPU against Reactant (dry and wet),
   GPU suite (A40), Enzyme if the CPU path changes.
4. **Confirm**: T256L8 and **T512L24** ms per step before and after on Reactant GPU and CUDA.jl, the debug benchmark
   sweep against v0.25.0 (patched regression script, `$R`), CPU not slower.

Goal: the scheme costs on Reactant GPU about what it costs on CUDA.jl (a few % of a T256L8 time step), and the
debug sweep is within the regression threshold (geometric mean ≥ 0.85) of v0.25.0, ideally within noise.

## Progress protocol

| Phase | State |
|---|---|
| 0 Reproduce and attribute at T256L8 | **done** (0.1): the scheme is 0.54 of the 0.61 ms/step slowdown |
| 1 Locate | **done** (1.1–1.5): the raised tridiagonal solves (read-back of the layer above → O(L²) fusions) and clamped layer indices (gathers); H1 ruled out, H4 a small part, H6 confirmed for the read-back |
| 2 Prototype fixes | V1 (1.4) and **V2** (1.6, final): correct, full-model timings of V2 running (job 3646197) |
| 3 Implement | – |
| 4 Confirm (T256L8, T512L24, debug sweep) | same-node T256L8 and T512L24 runs queued (jobs 3646458, 3646459); debug sweep after the implementation |

### 0.1 Phase 0 results (2026-11-27, jobs 3639228, 3639229)

H100, T256L8, Float32, default `PrimitiveWetModel` (FFT transform on Reactant, no output or feedback), 200 steps × 5
timed runs after a 200-step warm-up, spread of the runs < 0.2 %. Script `$W/step_time.jl`, logs `$W/logs/phase0_*`.

| | Reactant [ms/step] | CUDA.jl [ms/step] |
|---|---|---|
| v0.25.0 (no vertical diffusion) | 2.146 | – |
| branch, `vertical_diffusion = nothing` | 2.212 | 10.238 |
| branch, default (`BulkRichardsonDiffusion`) | 2.755 | 10.371 |
| **cost of the scheme** | **0.543 (+25 %)** | 0.133 (+1.3 %) |

- The branch is 28 % slower than v0.25.0 at T256L8; 0.54 of the 0.61 ms are the scheme, 0.07 ms other changes
  since v0.25.0 (H4: a small part).
- On Reactant the scheme costs four times what it costs on CUDA.jl in absolute terms, although Reactant runs the
  rest of the step 4.6 times faster.

### 1.1 The compiled time step (optimised HLO, `$W/hlo/branch_*`, `$W/hlo_summary.py`, `$W/hlo_body.py`)

- One `while` loop in the whole program, the time loop (known trip count 200). Every layer loop of the scheme is
  unrolled at trace time, so **H1 (layer loops as XLA while loops) is ruled out.**
- The time-step body has 112 fusions with the scheme and 98 without, 10 and 9 copies. XLA runs each time step as
  one CUDA graph (one `cuGraphLaunch` per step), so kernel launches are cheap; the 14 extra kernels themselves are
  slow.

### 1.2 The scheme alone (`$W/scheme_kernel.jl`, A40 on login02)

The scheme as one kernel over all columns, like the fused column kernel, T256L8, from the initial state with the
drag and surface wind set to typical values. Reactant: compiled once (raised), called 20 times from the host, which
avoids XLA hoisting the conductances out of a traced loop as loop-invariant (they were in a first version).

| | µs per call |
|---|---|
| CUDA.jl | 337 |
| Reactant, raised | **3255** (9.7 ×) |

Per kernel (nsys with `--cuda-graph-trace=node`, `$W/kernel_roles.py` joins kernel times with the HLO fusions):

- The conductances are fine: their layer loop has no carried dependence, raising turns it into whole-tensor
  operations on `f32[7,154368]` (2 `exp`, 1 `log`, 4 `sqrt` in total), one fusion, **123 µs**.
- The tridiagonal solves are the cost: one fusion writing the whole 73-layer combined tendency array
  `f32[1,73,154368]` (45 MB; u, v, T and q tendencies are views into it) takes **1243 µs** (41 %), and about ten
  multi-output fusions of single-layer slices (`f32[1,1,154368]` outputs, full of `gather`, `concatenate` and
  `slice`) take 40–270 µs each. The fused computations contain the elimination recurrence unrolled over the
  layers (`add → multiply → subtract → …` layer after layer).
- Reading of the mechanism: on CUDA.jl one thread walks the 8 layers of its column, O(L). Raised, the unrolled
  recurrence is a DAG of whole-array operations, and XLA fuses chains of it into elementwise kernels in which every
  (layer, column) element re-reads and recomputes what it depends on: O(L²) per column, plus rewriting whole
  combined arrays. This predicts a worse factor at L24 (to be checked).
- 129 `gather` and 107 `remainder` ops before optimisation: array accesses raised as point-wise gathers with
  index arithmetic instead of slices, mostly from the packed prognostic arrays `f32[2,33,154368]` and
  `f32[2,18,154368]` (all prognostic grid variables are views into these). Probably the view offsets reach the
  kernel as run-time integers. This affects every column parameterization, the scheme reads many layers.

### 1.3 Full time step, per kernel (job 3643952, nsys node trace, H100)

With the scheme 2804 µs of kernel time per step in 308 kernels, without it 2223 µs in 212 kernels: **the scheme adds
581 µs of kernel time per step** (the ms/step under nsys: 2.935 and 2.326). Kernel classes (names without the
numeric suffix) by added time:

| Kernel class | added [µs/step] |
|---|---|
| `loop_subtract_fusion` (6 instead of 1 per step) | 177 |
| `input_concatenate_slice_transpose_fusion` | 129 |
| `loop_divide_gather_multiply_fusion`, `loop_add_divide_gather_multiply_fusion`, `…_subtract_fusion` | 74, 69, 61 |
| `input_slice_transpose_fusion` | 67 |
| `loop_add_divide_gather_maximum_multiply_select_fusion` (`exp`, `log`) | 56 |
| about 15 more classes | 5–43 each |

- The 73-layer concatenate fusion that writes the combined tendency array is in both runs: in the full model it
  is part of the column kernel anyway, the scheme does not add it.
- New compared with the isolated kernel: two **transpose** fusions (196 µs together), to be explained.

### 1.4 Variant V1: the solve with carried values (`$W/variants/v1_carried_solve.jl`)

The solver of the range form for a single column, with what a layer needs of the layer above (conductance, upper
diagonal, right-hand side, diffused value) and of the layer below carried in local variables instead of read back
from the arrays written in the same loop, as in the per-column form before `edb7675f2`. Conductances unchanged.

| Isolated kernel, A40, T256L8 | µs per call | kernels |
|---|---|---|
| package | 3255 | 44 |
| V1 | **1130** | 16 |
| CUDA.jl (package) | 337 | 1 |

- **V1 removes two thirds of the raised cost of the scheme**: reading back what was written in the same layer
  loop (the range form) is a large part of the problem (H6, partly confirmed). It is still 3.4 times CUDA.jl.
- Largest remaining kernels in V1: the rewrite of the whole 73-layer combined tendency array (404 µs, only in
  isolation, see 1.3), the conductances (128 µs), three solve/boundary-layer fusions with gathers (101, 87, 77 µs).
- Full model with V1 (job 3644442, session `da`, H100 csl14c242, T256L8, 100 steps × 3 after a 100-step warm-up,
  `$W/logs/variants-3644442.log`):

  | [ms/step] | Reactant | CUDA.jl |
  |---|---|---|
  | v0.25.0 | 2.146 | – |
  | branch, no scheme | 2.212 | 10.238 (other node) |
  | branch, package | 2.755 | 10.371 (other node) |
  | branch, **V1** | **2.308** | 10.429 |

  **In the full model V1 cuts the scheme's Reactant cost from 0.543 to 0.096 ms/step (−82 %)**: +4.3 % over the
  step without the scheme, +7.6 % over v0.25.0 (package: +28 %). The CUDA.jl numbers of V1 and the package come from
  different nodes; a same-job comparison is in the L24 job.

| Isolated kernel, A40, T256**L24** | µs per call, Reactant | CUDA.jl | factor |
|---|---|---|---|
| package | **28192** | 1223 | 23 |
| V1 | 3165 | 1253 | 2.5 |

- **The O(L²) prediction holds**: the factor between Reactant and CUDA.jl grows from 9.7 at L8 to 23 at L24 for the
  package. V1 is 8.9 times faster than the package at L24.
- Full model at T256L24 (job 3644975, session `da`, H100 csl14c252, 100 steps × 3, `$W/logs/variants-3644975.log`):

  | [ms/step] | Reactant | CUDA.jl |
  |---|---|---|
  | package | 16.30 | 16.42 |
  | V1 | **6.68** | 16.40 |

  **At L24 the package scheme makes the Reactant step 2.4 times slower than with V1**, and Reactant is then no
  faster than CUDA.jl. On CUDA.jl V1 and the package are equal (same job, same node).
- Without the scheme and v0.25.0 at T256L24 (job 3645984, H100 csl14c247, same settings,
  `$W/logs/attribution-3645984.log`): Reactant **6.753** ms/step without the scheme, **6.696** for v0.25.0. So at
  L24 the package scheme costs about 9.6 ms per step on Reactant (2.4 times the whole step without it), and V1
  (6.684, other node) is within the node-to-node spread (about 1 %) of the step without the scheme.
  CUDA.jl without the scheme at T256L24: **16.088** ms/step (same job), so there the scheme costs about 0.31–0.33 ms
  (package 16.42, V1 16.40, other node).

### 1.7 Why the isolated V2 kernel is still slower on Reactant than on CUDA.jl, but the full model is not

Scheme cost in the full model (ms/step, H100; differences between nodes up to about 1 %):

| | Reactant | CUDA.jl |
|---|---|---|
| T256L8, V1 | 0.096 | 0.13 (package; V1 has the same arithmetic) |
| T256L24, V1 | about 0 (−0.07, within the spread) | 0.31–0.33 |

In the full model the scheme with the fix already costs less on Reactant than on CUDA.jl. The isolated V2 kernel
(A40, T256L8: 1094 µs per call on Reactant, 330 µs on CUDA.jl) is misleading for two reasons that do not exist in
the model, plus one real difference:

1. **398 µs: rewrite of the whole 73-layer tendency array** (45 MB read and written; u, v, T and q tendencies are
   views into it). Arrays are values in XLA, so updating 32 of its layers produces a new array. In the full model
   the column kernel of all parameterizations writes this array anyway (1.3), and the scheme adds nothing to it.
2. **About 210 µs outside kernels** (1094 µs wall against 885 µs in kernels): one XLA executable launched per call,
   gaps between its 8 kernels, the synchronisation. In the model a whole time step is one CUDA graph.
3. **What remains is real, about 490 µs against 330 µs (×1.5)**: CUDA.jl runs one thread per column and keeps the
   column in registers. XLA splits the raised column into about 7 kernels (conductances, boundary layer height,
   surface layer, solves, …) and passes their results (conductances, upper diagonal, right-hand sides, virtual
   temperature) through global memory, and reads inputs such as u, v, T, q in several of them. In the full model
   XLA fuses parts of this with the other parameterizations, so it does not show as an extra cost there.

### 1.5 The gathers: clamped layer indices (`$W/micro_views.jl`, `$W/gather_locations.jl`)

Raised StableHLO (Reactant's CPU backend; raising does not depend on the backend) of small kernels that copy
`src[ij, f(k)]` to `dest[ij, k]` in a layer loop, `src` once a fused (packed) prognostic view and once a plain
array:

| access | T32L8 (3168 points) | T256L8 (154368 points = 603 × 256) |
|---|---|---|
| `src[ij, k]`, `k + 1` (loop to `nlayers - 1`), reversed loop, recurrence read back from `dest[ij, k - 1]`, recurrence carried in a local | slices | slices |
| `src[ij, min(k + 1, nlayers)]`, `src[ij, max(k - 1, 1)]` | slices | **gathers** (6–7) with `remainder` index arithmetic |

- Whether the view is fused or a plain array makes no difference: the packed variables are not the cause.
- **The gathers come from clamped layer indices, and only when the number of grid points is a multiple of the
  workgroup size (256)**: T86, T256 and T512 of the octahedral Gaussian grid, not T32, T43, T64, T128. The whole
  package scheme raises to 0 gathers at T32L8 and to 129 gathers and 107 `remainder` at T256L8. The gather fusions
  read materialised `s64[npoints, nlayers, 1, 3]` index tensors (24 bytes of index per 4-byte value).
- The package solver clamps both ways (`k_above`, `k_below`), V1 still has `min(k + 1, nlayers)`. Any other raised
  kernel with clamped layer indices is probably affected the same way (not checked; to report upstream).
- Whole scheme raised at T256L8 (`$W/run_gathers.sh`, `$W/logs/gathers_*`):

  | | gather | remainder | concatenate | pad |
  |---|---|---|---|---|
  | package | 129 | 107 | 166 | – |
  | V1 | 35 | 35 | 37 | 32 |
  | V2 | **0** | **0** | 2 | 2 |

  All gathers left in V1 came from its `min(k + 1, nlayers)`; V2 has none.

### 1.6 Variant V2: V1 without clamped indices (`$W/variants/v2_carried_unclamped.jl`)

V1 with the forward elimination over the layers 1 to `nlayers − 1` reading layer k + 1, and the lowermost layer
eliminated on its own (no conductance below it). The elimination of one row is a pure `@inline` function
(`eliminate_row`, `eliminated_rhs`), so there is no duplicated code and no closure. Back substitution over
`(nlayers − 1):-1:1`.

- Gathers: none (1.5).
- Correctness (`$W/compare_variant.jl`, T86L8 because 18688 points are a multiple of 256): a state spun up for 3
  model steps (after `initialize!` the geopotential is still zero, and the scheme divides by layer distances), copied
  with `copy!` into a working simulation before each run; the scheme called twice, so that the second call has the
  first call's tendencies as source. On CUDA.jl the tendencies of u, v, temperature and humidity of V2 are
  **bitwise identical** to the package's (largest difference 0). That the variant was really used (and not a kernel
  compiled before it was included) is checked with a deliberately perturbed copy (`$W/checks/v2_perturbed.jl`,
  upper diagonal × 1.001): it differs from the package by 2·10⁻⁶ relative, so the identity stands. On Reactant (both raised) V2 and the package differ by at most
  2·10⁻⁷ relative (u 7.6·10⁻⁸, v 2.0·10⁻⁷, temperature 0, humidity 7.4·10⁻⁸), Float32 rounding. Reactant and
  CUDA.jl were not compared directly (each spins up its own state).
- Isolated timing (A40, µs per call):

  | | T256L8 | T256L24 |
  |---|---|---|
  | package, Reactant | 3255 | 28192 |
  | V1, Reactant | 1130 | 3165 |
  | **V2, Reactant** | **1094** | **2947** |
  | V2, CUDA.jl | 330 | 1191 |

  V2 scales linearly with the layers (8 kernels at L8). Of its kernel time at L8 (885 µs) 398 µs is the rewrite of
  the 73-layer tendency array, which the full model's column kernel does anyway (1.3); the solves of both pairs are
  one multi-output fusion of 213 µs, the conductances 123 µs.
- Full model (job 3646197, H100 csl14c251, 100 steps × 3 after a 100-step warm-up, `$W/logs/runs-3646197.log`):

  | [ms/step] | Reactant V2 | CUDA.jl V2 | CUDA.jl package (same node) |
  |---|---|---|---|
  | T256L8 | **2.247** | 10.388 | 10.382 |
  | T256L24 | **6.509** | 16.467 | – |

  V2 is a little faster than V1 (2.308, 6.684). Against the steps without the scheme measured on other nodes (2.212,
  6.753) the scheme costs about 0.035 ms at L8 and nothing measurable at L24; V2 being 3.6 % faster than "no
  scheme" at L24 is more than the usual node spread, so same-node confirmations are running (jobs 3646458: T256L8
  Reactant no scheme, v0.25.0, package, V2; 3646459: T512L24 the same and CUDA.jl no scheme, package, V2).
  On CUDA.jl V2 and the package cost the same.

## Summary of changes (proposed, for sign-off)

The fix is V2 in the package, nothing else of the scheme changes:

1. `implicit_vertical_diffusion!(columns::SingleColumn, fields::Tuple, …)`: a method for the single column of the
   GPU/Reactant column kernel. The values of the layer above (conductance, upper diagonal, right-hand sides,
   diffused values) and below (diffused values) are carried in local variables instead of read back from the
   arrays, and there are no clamped layer indices: the forward elimination runs over `1:nlayers-1` reading layer
   `k + 1`, the lowermost layer is eliminated after the loop, back substitution over `(nlayers-1):-1:1`. The
   elimination of a row is a pure `@inline` function. Per-variable values carried as tuples over `fields` with the
   existing recursion over the tuple (no closures, so `@inbounds` holds), so any number of variables per solve
   works, not only the one or two of the prototype.
2. The range-form method for `AbstractUnitRange` stays for the CPU (all columns at once, vectorised); its docstring
   gets a note why the GPU/Reactant path has its own method (raising, 1.2–1.5). Arithmetic in the same order in both,
   so CPU and GPU results stay comparable (V2 is bitwise identical to the package on CUDA.jl).
3. Tests in `test/parameterizations/vertical_diffusion.jl`: the `SingleColumn` method called column by column
   against the range form over all columns on the CPU (equal to rounding), for one and two variables per solve.
4. `CHANGELOG.md`, `SpeedyWeather` version `+DEV` if not already.

Open for the user: on which branch (the PR of `mg/investigate-reactant-warning`, #1447, or a new one), and whether
the same treatment should also go to `boundary_layer_height!`, whose crossing search reads `height[ij]` back in its
layer loop (it raises without gathers and is cheap at L8; at L24 not separated yet).

## Testing and verification

- Unit tests above, with `--check-bounds=yes`; the Reactant test suite (CPU backend, as in CI, without
  `--check-bounds`); the GPU suite on the A40 (CUDA.jl and Reactant).
- Performance: full model on the H100, package against the fix, Reactant and CUDA.jl, at T256L8, T256L24 and
  **T512L24**, steps without the scheme and v0.25.0 in the same job; then the debug sweep against v0.25.0 with the
  patched regression script.

## Known limitations

- Clamped layer indices raise to gathers whenever the number of grid points is a multiple of 256 (1.5). Other
  raised kernels with `min(k + 1, nlayers)`/`max(k - 1, 1)` (e.g. vertical advection) were not checked.

## Future work

- Audit the other raised kernels for clamped indices at T256/T512 and report the gather pattern upstream
  (Reactant raising), with the reproducer `$W/micro_views.jl`.
- The two transpose fusions of the full step with the package scheme (1.3), not checked with V2.
