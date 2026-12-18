**Follow-up: the temporary allocations during time stepping come from one line in `copy_step_back!`. With a non-allocating copy, together with the shared cuFFT memory above, the real T512 L64 peak drops by a third (23.4 → 15.4 GB), and results stay bit-identical.**

## Which part of the time step allocates

**How I measured:**
- Setup: T512 L64, the setup from the issue above, shared cuFFT memory on, restarted from a spun-up state.
- After 6 warm-up steps (compilation and CUDA-graph capture done), I replayed the body of `time_step!(vars, ::Leapfrog, ::PrimitiveEquation)` one stage at a time, three times.
- For each stage I recorded `CUDA.@allocated`, with `JULIA_CUDA_MEMORY_POOL=none`.

**Result:**
- Every stage allocates nothing except `transform!(vars, model)`, and within it only `move_prognostic_grid_variables_back!`:

| T512 L64, per time step | allocated | still allocated after the stage |
|---|---|---|
| `time_step!`, whole | 0.871 GiB | 0.871 GiB |
| `transform!(vars, model)` | 0.870 GiB | 0.871 GiB |
| … `copy_step_back!(parent(vars.fused.grid))` | 0.578 GiB | 0.578 GiB |
| … `copy_step_back!(parent(vars.fused.uv_dpres_grad_grid))` | 0.292 GiB | 0.293 GiB |
| … `UV_from_vordiv!`, `∇!`, both batched spectral → grid transforms, `hole_filling!`, `temperature_average!`, `geopotential!`, random pattern | 0 | 0 |
| All parameterizations (each global one and the fused column kernel), all dynamics stages, the grid → spectral transform, implicit, `update_prognostic!` | 0 | 0 |

**What that means at run time:** the 0.87 GiB is garbage that piles up until Julia's GC runs. With the pool off, device memory climbs from about 15 to about 30 GB over the 20 steps and drops back at the next GC. With the pool on, the pool keeps that memory reserved.

## Cause

`SpeedyWeather/src/time_stepping/steppers/leapfrog.jl`:

```julia
@inline function copy_step_back!(var, move = true)
    var_old = get_step(var, 1)
    var_new = get_step(var, 2)
    var_old .= ifelse.(move, var_new, var_old)
    return nothing
end
```

`var_old` and `var_new` are the two leapfrog steps of the same parent array. Broadcasting can't rule out that `var_new` aliases the destination, so it makes a safety copy of `var_new` before writing (`Base.Broadcast.broadcast_unalias` → `unaliascopy`). That copy is exactly the size of the fused grid arrays: the prognostics, plus u, v and ∇ln pₛ.

## Prototype fix

```julia
@inline function copy_step_back!(var, move = true)
    move && copyto!(get_step(var, 1), get_step(var, 2))
    return nothing
end
```

With this, `transform!(vars, model)` allocates nothing. The original carries the comment "branch-free for Reactant", so this form probably isn't acceptable as it stands. A Reactant-safe alternative might be a separate method for Reactant arrays, or a small kernel or `map!` that doesn't go through broadcast unaliasing. That's your call.

## Real-run check, both fixes together

- **Runs:** T512 L64, Δt 75 s, 1 day, restarted from the same state as before. The memory pool was on as in production, and `nvidia-smi` was sampled every 0.5 s.
- **Fixes:** the shared cuFFT work area and buffer from the issue above, plus the `copy_step_back!` prototype.

| T512 L64, 1 day | no fixes | both fixes |
|---|---|---|
| peak GPU memory | 23.4 GB | **15.4 GB (−34 %)** |
| speed | 0.547 SYPD | 0.547 SYPD |
| results | — | all 26 output variables **bit-identical** to the unfixed run, all 9 output times |

Scaling that peak by grid size, T768 L64 should now fit on a 40 GB A100 with a few GB to spare: about 35 GB, against out-of-memory before. T1280 L64 would still need about 95 GB.

## Revision: `mightalias` alone doesn't help on GPU

- **First fix:** `Field` and `LowerTriangularArray` forward `Base.mightalias` to their data. On CPU the steps are `SubArray`s of one parent, Base compares their indices, and the broadcast no longer copies.
- **Why it fails on GPU** (Metal CI, PR #1465): a contiguous view of a GPU array, such as a step `(:, :, k)`, is not a `SubArray` but another `MtlArray`/`CuArray`/`ROCArray` sharing the allocation. GPUArrays' `dataids` identify the allocation, so `mightalias` is true for any two steps, and broadcasting still copies the source. GPUArrays 12.2 added a hook (`GPUArrays.memory_location`) to compare byte ranges instead, but no backend implements it yet (Metal 1.11, CUDA, AMDGPU as installed on 2026-12-09).
- **Fix:** `copy_step_back!(var, move::Bool)` copies with `copyto!`, which for two GPU arrays is a device memcpy without an alias check. With Reactant `move` is traced (the clock is), so a second method keeps the branch-free broadcast.
- **Check (Metal, M3):** the previous broadcast allocated exactly one step of device memory per call (4608 bytes for the test field), `copy_step_back!` now allocates 0. The test is `SpeedyWeather/test/GPU/time_stepping.jl` (device allocations are checked with CUDA and Metal).
