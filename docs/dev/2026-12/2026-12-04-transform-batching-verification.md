# Speedup from batching the spectral transforms on the GPU

> Status: **completed**. Batching the transforms makes PrimitiveWet L8 on an H100 3.5× (T32) to 4.5× (T171) faster, with results identical to rounding.

Date of initial draft: 2026-12-04

Base revision: ebe893506acd72bd2323107201735af49631092f

## Originating prompt

> I want one more verification, I want to measure the effect the batching of the dynamical core has.
> What do you think about an experiment where we just set `transform_batch`=[1,8] on GPU and compare
> it to the default transform batch. Then scan across all resoltuion we have in the regular benchmark,
> all with 8 layers only

> yes write it and run it, don't cover the matrix-transform variant, just LT+FT

## Revision log

- During the smoke test: added the CPU model as yardstick to the correctness check. At T128 the split
  arm is not bitwise identical (banded Legendre transform), and without a yardstick the size of the
  difference could not be judged.
- Changed from the originating prompt: `transform_batch = [1, 8]` alone does not change what the GPU
  computes (see Background), so the split arm also turns on the chunking that the CPU uses. Agreed with
  the user before writing the script.
- Only the FFT + Legendre transform (`SpectralTransform`), no matrix-transform arm (user).
- T342 and T512 are included because the paper's gpu-nvidia table has them.
- Figure reformatted as the PrimitiveWet row figure of the documentation's benchmarks page (user).
- Ran as job 3823896 (one H100, 34 min). The branch got two commits during the job (f5a50cbac and
  34a9c1178, adding these scripts, no model source), so the results files record different commits.
  All resolutions ran the same model source, that of the base revision.

## Problem description

Since the batching PRs (#1099, #1101), the dynamical core transforms many layer-variables in one call.
Fused parent arrays hold, for example, vorticity, divergence, temperature, humidity and the logarithm
of surface pressure side by side. One transform with 4L+1 columns replaces five separate calls (four
of L columns and one of 1). For the GPU paper we want to know how much faster the model is because of
this, across the resolutions of the benchmark's PrimitiveWet sweep with 8 layers.

## Background

- `transform_batch` (a `SpectralGrid` option, forwarded to `SpectralTransform`) lists the batch sizes K
  whose FFT plans are built in advance. On the GPU, a K that is not in the list is planned on its first
  call and cached (`ensure_batched_plans!` for `SpectralTransform{NF, <:GPU}`, `SpeedyTransforms/src/fourier.jl`).
  So with `transform_batch = [1, 8]` the first time step plans the missing K and every later step runs
  the same batched transforms as the default. Only the planning time differs, and the benchmark's
  warm-up excludes it.
- On the CPU, a call with an unplanned K is split into chunks of the largest planned K, and the remainder
  is transformed one layer at a time (`_needs_chunking`, `_transform_chunked!`,
  `SpeedyTransforms/src/spectral_transform.jl`). `_needs_chunking` always returns false on the GPU.
- PrimitiveWet with L layers calls the transforms with K = 4L+1 (vorticity, divergence, temperature,
  humidity and the logarithm of surface pressure to the grid), 2L+2 (U, V and the gradient of the
  logarithm of surface pressure to the grid) and 9L+1 (tendencies back to spectral space), plus 1 and L
  for single fields (measured: the CUDA graphs per size after a run). All of them are in the GPU default
  `transform_batch` `[1, L, 2L, 2L+2, 4L+1, 6L+1, 9L+1]`.
- The CUDA Fourier transform replays CUDA graphs. They are cached per transform size and per buffer
  (field and scratch), at most 64 per direction and size (`MAX_GRAPHS`). Which graph path is used
  depends on the type of the scratch array, so chunks (views of the fused arrays) also use graphs.
- The benchmark's `:default` transform is the model default (`WhichTransform`), which on GPU up to
  T100 is the dense `MatrixSpectralTransform`. The gpu-nvidia rows labelled "default" (LT+FFT in the
  overview table of `SpeedyWeather/benchmark/README.md`) at T32–T86 are therefore the matrix
  transform: SYPD and memory match the "matrix" rows. This experiment builds `SpectralTransform`
  explicitly at every resolution.

## Summary of changes

No change to the model or package source. New, in `SpeedyWeather/verification/batching/`:

- `run_batching.jl`: for every truncation of the PrimitiveWet sweep (T32, 43, 64, 86, 128, 171, 256,
  342, 512) with 8 layers, on CUDA, Float32, physics on, it builds two models from one `SpectralGrid`:
  - **batched**: `SpectralTransform(spectral_grid)`, the GPU default `transform_batch`;
  - **split**: `SpectralTransform(spectral_grid; transform_batch = [1, 8])`, registered in a set of
    split transforms. A new method of `SpeedyTransforms._needs_chunking` for GPU transforms returns
    true for an unplanned K > 1 only for the transforms in that set. The split transform's calls then
    go through the CPU's `_transform_chunked!`: every call is split into chunks of 8 columns, and the
    remainder (surface pressure and its gradient) is transformed one column at a time. For example,
    73 = 9×8 + 1 columns become 10 calls. This is one transform per variable, as before the batching
    PRs. The Legendre transform is split too, and the chunks still replay CUDA graphs.

  Timing follows `run_benchmark!` in `SpeedyWeather/benchmark/benchmark_suite.jl` and reuses its
  helpers: the same number of steps (`n_timesteps` with `--length 2`, as the paper benchmarks), a
  warm-up of 3 steps, every timed run reset to the same initial state in the warm-up's buffers (CUDA
  graphs replayed, none captured while timing), wall-clock time around `time_stepping!` with a device
  synchronisation, `Feedback(verbose = true)` and SYPD = Δt · steps / (365.25 · time). There are
  10 timed runs per arm and round and 2 rounds; the order of the arms swaps between rounds (batched,
  split, then split, batched) to cancel drifts of the GPU. Both models stay allocated during the timing.
- `report_batching.jl`: reads the results and writes a table (markdown, CSV) and a figure (SYPD of both
  arms and the speedup against truncation) into `batching/figures/`. The figure is formatted as the
  PrimitiveWet row figure of the documentation's benchmarks page (`docs/benchmark_figures.jl`, whose
  helpers it includes).

Results: one JSON per resolution in `batching/results/` (gitignored), with all timed runs, the median
and spread, the batch sizes each transform has plans for after the runs, the number of CUDA graphs per
size, the correctness check, the device, the git commit and the package versions. A requeued job skips
the resolutions that are already done.

Speedup = median time of the split arm / median time of the batched arm (= SYPD batched / SYPD split),
over all timed runs. The per-round ratios show how reproducible it is.

## Results

One H100 80GB (node csl14c246), CUDA 6.4.1, Julia 1.12.2 with 1 thread, 2026-12-04. 10 timed runs per arm
and round, 2 rounds. Table and figure: `SpeedyWeather/verification/batching/figures/` (`batching_summary.md`,
`batching.csv`, `batching.png`/`.pdf`), copies in the work directory
`/p/tmp/maxgelbr/code/claude_batching_2026-12-04/`.

| T | Steps per run | SYPD batched | SYPD split | Speedup | Check: split vs batched | Check: CPU vs batched |
|---|---|---|---|---|---|---|
| 32 | 2402 | 6850 | 1934 | 3.54 | bitwise | 2.1e-04 |
| 43 | 1574 | 4257 | 1066 | 3.99 | bitwise | 2.6e-04 |
| 64 | 478 | 1886 | 450 | 4.19 | bitwise | 2.6e-04 |
| 86 | 198 | 1037 | 240 | 4.33 | bitwise | 5.7e-04 |
| 128 | 102 | 441 | 100 | 4.40 | 3.2e-04 | 4.2e-04 |
| 171 | 102 | 228 | 51 | 4.47 | bitwise | 4.9e-04 |
| 256 | 102 | 90 | 20 | 4.43 | 5.4e-04 | 6.6e-04 |
| 342 | 102 | 46 | 11 | 4.32 | 7.0e-04 | 8.1e-04 |
| 512 | 102 | 17 | 4.0 | 4.17 | 8.3e-04 | 1.1e-03 |

Check columns: the largest relative l2 difference over the prognostic variables (always divergence)
after 10 steps from the same initial state.

- **Speedup.** The model runs 3.5× faster with batched transforms at T32, 4.0–4.5× from T43 to T342, and
  4.2× at T512. This is the whole time step including physics, so the split transforms cost more extra
  time than the entire batched time step takes. The speedup is the same in both rounds to within 0.01,
  and the spread of the timed runs is at most 3% (batched T43), mostly below 0.5%. The cause of its shape
  across resolutions (lower at the ends, highest at T171) was not investigated; there was no profiling.
- **Agreement with the paper benchmarks.** At T128–T512 the batched arm matches the gpu-nvidia LT+FFT
  rows of `SpeedyWeather/benchmark/README.md` (2026-12-01) within 1%: 441/436, 228/227, 90/90, 46/45,
  17/17 SYPD (here/README). At T32–T86 the README rows are the matrix transform (see Background), which
  is faster there: 7617, 5741, 3279, 1265 SYPD against 6850, 4257, 1886, 1037 SYPD with LT+FFT here.
- **Correctness.** At T32–T86 and T171 the split is bitwise identical to the batched arm. At T128 and
  T256–T512 (all with Legendre bands, where the transform is a cuBLAS matrix multiplication) it differs
  at rounding level. The difference is smaller than the CPU model's difference to the batched arm at
  every resolution (relative l2, all variables). The relative maximum difference of divergence at T342
  is slightly larger (4.6e-3 against 4.0e-3). T171 also has bands but is bitwise identical, so cuBLAS
  evidently chose an algorithm that gives the same rounding for 8 as for 73 columns there.
- **Override and graphs.** At every resolution the split transform had plans only for K = 1 and 8, and
  the batched one for 1, 8, 16, 18, 33, 49 and 73; 16 and 49 were planned but never used (no graphs).
  The split arm had at most 17 CUDA graphs per size and direction, the batched arm at most 8, far
  below `MAX_GRAPHS` = 64.

## Testing and verification

- The override must take effect and affect only the split arm. After the runs, the split transform
  must have plans for K = 1 and 8 only (otherwise the run stops with an error), and the batched
  transform must have one for 9L+1 = 73.
- The split may only change rounding. Before timing, both arms and the CPU model run 10 steps from the
  same initial state (all copy the CPU model's initial conditions, then each scales and transforms them
  with its own transform). Their prognostic variables are compared to the batched arm: relative l2 and
  maximum differences, and whether they are bitwise identical. The CPU model is the yardstick: the CUDA
  model with batched transforms is within the noise floor of the CPU (Jablonowski-Williamson
  verification, `2026-12-04-dycore-verification-jw.md`). The split arm must not differ from the batched
  arm more than the CPU model does. Without Legendre bands (below T128) the split is expected to be
  bitwise identical. With bands (from T128 on CUDA) the Legendre transform is a matrix multiplication,
  and cuBLAS may choose a different algorithm for 8 columns than for 73, which changes the rounding.
- The number of CUDA graphs per size stays below `MAX_GRAPHS` (recorded), so the split arm does not fall
  back to uncaptured transforms.
- Sanity check: the batched arm at T128–T512 should agree with the gpu-nvidia LT+FFT rows of the
  benchmark README within the usual ±20% (same GPU type, same timing method; the code has changed
  slightly since 2026-12-01).
- Smoke test on the login node's A40 (T32 and T128, short runs) before submitting: speedup 3.5 and 3.7,
  override and check as above.

All of these held in the H100 run (see Results).

## Documentation changes

A section in `SpeedyWeather/verification/README.md` (files, how to run, results format, findings).

## Known limitations

- Only the transforms are split. The other batched operations of the dynamical core stay batched
  (scaling of the fused tendencies, the leapfrog step and the copy of the previous step on the fused
  parents). The result is the speedup from batching the transforms, not from all of the batching.
- The split arm is the current code with the transforms split per variable, not the code from before
  #1099. The kernels and the CUDA graphs have changed since then.
- CUDA on one H100 only; not Reactant (it has no FFT plans and no scratch memory, and XLA decides about
  fusion itself), not the matrix transform (user), not AMD.

## Future work

- The same for 16 and 24 layers, the matrix transform, or AMD GPUs.
