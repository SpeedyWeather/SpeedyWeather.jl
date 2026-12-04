# Speedup from batching the spectral transforms on the GPU

> Status: **in progress**. Script written and smoke-tested, H100 sweep submitted.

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
  arms and the speedup against truncation) into `batching/figures/`.

Results: one JSON per resolution in `batching/results/` (gitignored), with all timed runs, the median
and spread, the batch sizes each transform has plans for after the runs, the number of CUDA graphs per
size, the correctness check, the device, the git commit and the package versions. A requeued job skips
the resolutions that are already done.

Speedup = median time of the split arm / median time of the batched arm (= SYPD batched / SYPD split),
over all timed runs. The per-round ratios show how reproducible it is.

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
- Smoke test on the login node's A40 (T32 and T128, short runs) before submitting.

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
