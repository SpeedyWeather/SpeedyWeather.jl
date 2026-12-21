# Handoff: Reactant on the GPU is slower than CUDA.jl at high resolution (element-wise gathers, column physics)

> Status: **open**. Where the time goes is measured at T342L8 on an H100; nothing is changed yet. To be taken up
> on a new branch.

Date: 2026-12-15. Found on `mg/more-transform-things` at `1c844252` plus its uncommitted working tree (the DFT in
bands on CUDA.jl), Reactant 0.2.309, Reactant_jll 0.0.447, CUDA.jl 6.4.1, Julia 1.12.2, NVIDIA H100 80GB (Slurm job
4027285). The full investigation, with all tables and the method, is in
[`2026-12-15-t342-reactant-vs-cuda.md`](2026-12-15-t342-reactant-vs-cuda.md).

## Goal

Make the compiled Reactant time step of the `PrimitiveWetModel` on the GPU as fast as CUDA.jl's at high
resolution. Test case: T342 with 8 layers, where Reactant takes 5.147 ms per step (119 simulated years per day)
and CUDA.jl 4.224 ms (146). Reactant is faster up to T171 and about equal at T256 (benchmark README).

Done means:
- the element-wise gathers listed below are gone from the optimized HLO of the time loop;
- Reactant's time step at T342L8 is measurably faster, ideally ≤ CUDA.jl's;
- nothing slower on CPU, CUDA.jl or Reactant at low resolution (T32 to T128);
- the unit tests, the Reactant tests and the GPU tests pass, and the differentiability tests where the
  changed kernels are involved;
- an implementation plan was signed off before the substantial changes (CLAUDE.md).

## What is known

GPU kernel time per step at T342L8 (nsys, the time loop of the whole model, both backends GPU-bound):

| | CUDA.jl | Reactant | Difference |
| --- | --- | --- | --- |
| Spectral transforms | 2.25 ms | 2.24 ms | ≈ 0 |
| Everything else | 1.75 ms | 3.05 ms | **+1.3 ms** |

- **The transforms are not the problem.** Reactant's matrix products are 0.36 ms faster than CUDA.jl's, its data
  movement around them (padding concatenations, `stack_pair`, output assembly) 0.35 ms slower.
- **The gap is in the grid-point and spectral kernels outside the transforms.** Every Reactant kernel was
  traced back to its SpeedyWeather source lines through the HLO stack frames (method below). The ranked
  suspects follow.
- **Why only at high resolution:** at low resolution CUDA.jl is bound by kernel launches (T32: 0.4 ms of kernels
  in a step of 1.1–1.4 ms), which the single XLA program avoids. At high resolution both are bound by GPU work,
  and the less efficient kernels of the XLA program decide. Reactant also falls behind with more layers
  (Reactant/CUDA.jl speed at T342: 0.79, 0.75, 0.65 with 8, 16, 24 layers), which is not investigated yet.

## Suspects, ranked by time at stake

### 1. `_divergence!`: modular neighbour indices → element-wise gathers (~0.45 ms)

`SpeedyTransforms/src/spectral_gradients.jl`: `_divergence_kernel!` (line 103) reads the neighbours
`v[previous_lm(lm, lmmax), k]` and `v[next_lm(lm, lmmax), k]` with

```julia
@inline previous_lm(lm, lmmax) = rem(lm - 2 + lmmax, lmmax) + 1     # line 276
@inline next_lm(lm, lmmax) = rem(lm, lmmax) + 1                     # line 277
```

The same helpers are used by `_UV_from_vor_kernel!` (line 279), `_UV_from_vordiv_kernel!` (line 341) and
`dpdy_kernel!` (`∇!`, line 543).

In a time step the kernel runs four times (CUDA.jl: `_divergence_kernel` 4× per step): `curl!` and `divergence!` in
`vordiv_spectral_tendencies!` (`dynamics/tendencies.jl:586–587`), and `divergence!` through
`flux_spectral_divergence!` (line 951) for the temperature and the humidity fluxes. Raised, the
neighbour reads become gathers of single elements: 471 960 elements per gather (8 layers × 58 995 harmonics), with
4-component s64 index tensors built in the program. They read from the fused spectral tendencies
`f32[1,73,58995,2]`. Kernels attributed to `_divergence!`, in µs per step:
`loop_complex_multiply_select_slice_subtract_fusion` 391 (177 GB/s; it also contains `horizontal_diffusion!` and the
final reordering gather of `bands_legendre_forward`), `loop_slice_fusion_3` 82, `loop_complex_slice_fusion` 55.
CUDA.jl: `_divergence_kernel` 38 µs for 4 calls, `_flux_divergence_kernel` 40.

The modular arithmetic was introduced for branch-free code (see the comment above `previous_lm`). It is the same
family as the November finding below: `rem`/clamped indices become gathers with `remainder` index arithmetic.

### 2. Column physics: slow fusions of the raised column kernel (~0.4–0.7 ms)

`column_parameterizations!` (`SpeedyWeather/src/parameterizations/tendencies.jl:39`), one KernelAbstractions
kernel over all columns. Compiled alone on Reactant it takes 1.17 ms against CUDA.jl's 0.79 ms
(`column_parameterizations_kernel` 777 µs). In the time loop the fusions attributed to it take 1.47 ms; they also
contain parts of `vertical_integration!`, `drag!` and the temperature tendency. The raised kernel becomes about 15
fusions; those worth looking at, µs per step:

| fusion | µs | GB/s | what is noticeable |
| --- | --- | --- | --- |
| `loop_add_multiply_reduce_select_slice_fusion` | 324 | 107 | 417 instructions, ~20 outputs `f32[271360]`, 3 reductions over the layers, per-layer slices |
| `loop_concatenate_fusion` | 186 | (2486, inputs overcounted) | writes all 73 columns of the fused grid tendencies (79 MB) to update a few of them |
| `input_transpose_fusion` | 180 | | contains 8.7 M gathered elements, transposes |
| `loop_concatenate_subtract_fusion` | 112 | 194 | |

Which schemes these fusions come from is **not known**. A raised kernel keeps only the location of its `launch!`
call, not the lines inside the kernel. Bisect by switching schemes off, or try to keep the kernel's debug info.
Nsight Compute isn't installed, so register spills of the large multi-output fusions can't be checked
directly.

### 3. `vertical_integration!`: gathers from views into a fused parent (~0.24 ms)

`SpeedyWeather/src/dynamics/tendencies.jl`, `_vertical_integration_kernel!` (line 304): a layer loop with
`u_grid[ij, k]`, `v_grid[ij, k]`, `div_grid[ij, k]`, `dpres_dx[ij]`, `dpres_dy[ij]`. It has **no clamped or modular
index**, yet its fusion `input_add_concatenate_transpose_fusion` (224 µs, 387 GB/s) gathers 8.7 M single elements
with 3-component indices from `f32[2,18,271360]`. That is the fused parent `uv_dpres_grad_grid`: 2 leapfrog steps
× (u, v, ∂lnpₛ/∂x, ∂lnpₛ/∂y) × points. CUDA.jl: 22 + 5 µs. **The cause is not known.** In November, views into
fused parents made no difference for the vertical diffusion, but this kernel reads 1-D slices `dpres_dx[ij]` of a 3-D
parent with a step dimension; a micro probe like `micro_views.jl` (below) would tell.

### 4. Smaller items (each 0.03–0.17 ms)

- `update!` (`update_prognostic!`, `steppers/leapfrog.jl:365`): `input_gather_transpose_fusion` 65 µs with 3.8 M
  gathered elements.
- `implicit_correction!`: `loop_add_fusion_4` 37 µs with 3.3 M gathered elements.
- `pre!`: `reinitialize!` inverts the implicit matrix every step on Reactant (`invert_S_gauss_jordan!`, 18 µs).
- Data movement around the transform GEMMs: `input_concatenate_fusion_9` (output of the 33-column inverse
  transform, 290 µs, against CUDA.jl's `combine_rings_kernel` 81 µs), `stack_pair`. This is in the code of the
  uncommitted Fourier-stage work, so leave it to that branch or coordinate.

In total 15 fusions with element-wise gathers take 1.06 ms per step (20 % of Reactant's GPU time).

## Prior art: the vertical diffusion, November 2026

[`../2026-11/2026-11-27-reactant-vertical-diffusion-performance.md`](../2026-11/2026-11-27-reactant-vertical-diffusion-performance.md)
(merged as #1448), section 1.5:
- clamped layer indices (`min(k + 1, nlayers)`, `max(k - 1, 1)`) in a raised kernel become gathers with
  `remainder` index arithmetic and materialized `s64` index tensors;
- this happens **only when the number of grid points is a multiple of the workgroup size 256**: T86, T171, T256, T342
  and T512 of the octahedral Gaussian grid, not T32, T43, T64, T128. Check this for the spectral kernels too;
  58 995 harmonics is not such a multiple, so the spectral case may differ;
- the fix there (variant V2): loops without clamps, the boundary layer handled on its own, values carried in
  locals. Raised gathers went from 129 to 0.

Its tools, in `/p/tmp/maxgelbr/code/Speedy2/claude_reactant_vdiff_perf_2026-11-27/`: `micro_views.jl` (one access
pattern per small kernel, counts the ops of the raised StableHLO on Reactant's **CPU** backend; raising doesn't
depend on the backend), `gather_locations.jl`, `run_gathers.sh`. These give a fast loop without a GPU: change a
kernel, count gathers, and only then time it on the H100.

## How to measure

Work directory `/p/tmp/maxgelbr/code/claude_t342_reactant_vs_cuda_2026-12-15/` (outside the repository; the
investigation doc lists every file):

```bash
source /p/tmp/maxgelbr/code/claude_t342_reactant_vs_cuda_2026-12-15/env.sh   # PATH, JULIA_DEPOT_PATH, $W
cd $W
# time step, components and transforms alone (≈ 20 min on Reactant at T342, mostly compilation)
julia --project=$W/env_reactant t342.jl reactant time
julia --project=$W/env_cuda t342.jl cuda time
# nsys profile + XLA dump with source locations (≈ 20 min on Reactant), then the analysis
DEBUG_LOCATIONS=1 ./profile.sh <tag> reactant
julia --project=$W/env_reactant hlo_frames.jl hlo/<tag> hlo/<tag>_frames.tsv
python3 -I attribute.py nsys/<tag> 10 hlo/<tag>_frames.tsv     # by component and source line
python3 -I gathers.py; python3 -I fusion_bandwidth.py          # hard-coded to reactant_h100: edit the paths
sbatch job_t342.sh                                             # all of it on an H100 (46 min)
```

- `t342.jl` takes `TRUNCATION`, `NLAYERS`, `NSTEPS`, `NCALLS`, `DEBUG_LOCATIONS` and `FULL_PRECISION` from the
  environment.
- The environments in the work directory load SpeedyWeather from the **frozen tree** `$W/tree`. For the new branch,
  make new environments whose `[sources]` path points to the branch's checkout or to a frozen copy of it (copy
  `env_reactant/`, change the paths in `Project.toml` and `Manifest.toml`, as `$W` was made).
- Reference numbers (H100): Reactant 5.147 ms per step, 5.19 ms of kernels; CUDA.jl 4.224 ms, 3.90 ms of kernels.

## Base of the new branch

- `origin/main` (a8789a9e on 2026-12-15) has the same `spectral_gradients.jl` and `dynamics/tendencies.jl` as the
  investigated tree. Only `parameterizations/thermodynamics.jl` changed (#1476, #1477, saturation vapour pressure),
  which touches the column physics, so time the physics again on the new base.
- The Reactant speed does not depend on the uncommitted Fourier-stage work (measured 2026-12-14/15: identical
  time step before and after). **The CUDA.jl reference of 4.22 ms does**: on `main` CUDA.jl uses cuFFT and takes
  13.5 ms at T342L8. Compare against the numbers above, or the CUDA.jl environment of the work directory.
- This doc and the investigation doc are untracked files in the Speedy2 working tree. They move with
  `git switch -c`, but a new worktree won't have them: copy or commit them.

## Pitfalls

- Reactant tests and probes run **without** `--check-bounds=yes`; scripts need `using CUDA` before Reactant, even
  on the CPU backend.
- Compiling with `DEBUG_LOCATIONS=1` (`Reactant.Ops.with_debug` + `strip = :none`) is slow: 428 s for the
  10-step loop at T342, against 351 s for the 50-step loop without locations, and 468 s against ~260 s at T32.
  In the profile mode only the time loop is compiled with locations.
- Separately compiled Reactant programs cost ~0.1 ms per call and copy the buffers they write. Compare components
  between backends, and trust the whole loop for the total.
- In the time loop XLA fuses across components: a fusion is assigned to the component of most of its
  instructions; `hlo/<tag>_frames.tsv` lists the mix (`detail` column).
- GPU compute nodes are offline: assets must be bound in the tree (`RingGrids/Artifacts.toml`) by a run on login02.
  Precompile on login02, not on a GPU-less node (shared depot, see the memory notes on CUDA caches).
- `gpushort` allows 2 running jobs per user.
- Kernel changes must stay branch-free for Reactant and must not divide by zero in an untaken `ifelse` branch
  (CLAUDE.md); the modular `previous_lm`/`next_lm` exist for that reason.
- Per CLAUDE.md: CHANGELOG line, `+DEV` version bumps of every touched package (SpeedyTransforms and/or
  SpeedyWeather), tests for every new method, Runic formatting.

## Suggested order

1. Reproduce on the new branch: Reactant time and profile at T342L8 (or reuse the numbers above if the code is
   unchanged).
2. Micro probes on the CPU backend: does `rem`-based neighbour access in a spectral kernel raise to gathers, and
   which form doesn't (shifted slices, an explicit first/last element)? Which access in
   `_vertical_integration_kernel!` causes its gathers?
3. Plan document with the variants, for sign-off.
4. Fix `_divergence!` and friends and `vertical_integration!`; check the gather count in the HLO, time at T342L8
   and at low resolution on Reactant, CUDA.jl and the CPU.
5. Then the column physics (bisect schemes), the smaller items, and the layer dependence (L16, L24).
