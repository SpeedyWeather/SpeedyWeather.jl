# Benchmarks

Performance benchmarks for SpeedyWeather.jl, collected across multiple architectures. Each architecture's results live in its own section below; the overview table at the top compares the headline PrimitiveWet resolution sweep across all archs that have been benchmarked so far.

All simulations are benchmarked over several seconds (wallclock time) without output. Benchmarking excludes initialization and is started just before the main time loop and finishes right after. By default each configuration is timed up to 5 times from the same initial state, as long as all its timed runs together take at most 30 s, so short runs are timed 5 times and runs longer than 15 s once; `--repeats N` times every configuration exactly N times. Each architecture's section states its settings. SYPD is the median of these runs, and the Spread column shows how much they differ. Results still vary between processes and machines, e.g. by ±30% on a laptop, so the following presents a rough idea of how fast a SpeedyWeather simulation will run, and how much memory it requires.

### Explanation

Abbreviations in the tables below are as follows; omitted columns use defaults.
- NF: Number format, default: Float32
- T: Spectral resolution, maximum degree of spherical harmonics (1-based), default: T32
- L: Number of vertical layers, default: 8 (for 3D models)
- Grid: Horizontal grid, default: OctahedralGaussianGrid
- Rings: Grid-point resolution, number of latitude rings pole to pole
- Dynamics: With dynamics?, default: true
- Physics: With physical parameterizations?, default: true (for primitive equation models)
- Δt: time step [s].
- SYPD: Speed of simulation, simulated years per wallclock day, median of the timed runs.
- Runs: Number of timed runs, see the settings of each architecture.
- Spread: (slowest − fastest) / median wallclock time of the timed runs, — for a single run.
- Memory: Memory footprint of simulation, variables and constants.
- Compile: One-off compilation of the time step (Reactant only), not included in the SYPD. Compiled code is cached within a session, so configurations compiled before (e.g. in an earlier suite) compile much faster.
- Steps, Forward, Gradient (reverse-mode benchmarks only): wallclock time of that many time steps forward, and of the reverse-mode gradient of a scalar loss after them with respect to the initial state (incl. its forward pass), with the Checkpointing scheme of the time loop. Gradient/Forward is their ratio.

### Running the benchmarks

Reproduce the benchmark suite by running, from `SpeedyWeather/benchmark`:

```
julia --project=. manual_benchmarking.jl                       # CPU (auto-labelled cpu-arm or cpu-x86)
julia --project=. manual_benchmarking.jl gpu                   # CUDA GPU
julia --project=. manual_benchmarking.jl amdgpu                # AMDGPU (HIP graphs forced on)
julia --project=. manual_benchmarking.jl metal                 # Apple GPU (Metal)
julia --project=. manual_benchmarking.jl reactant-cpu          # Reactant on CPU
julia --project=. manual_benchmarking.jl reactant-nvidia-gpu   # Reactant on NVIDIA GPU (CUDA)
julia --project=. manual_benchmarking.jl reactant-amd-gpu      # Reactant on AMD GPU (ROCm)
julia --project=. manual_benchmarking.jl reactant-tpu          # Reactant on TPU
julia --project=. manual_benchmarking.jl --debug               # quick regression check, not stored: PrimitiveWet LT+FT at L8: T32, T43, T64, T86, T128; L16: T32, T128
julia regression/regression.jl check                           # debug mode on main, latest release and latest benchmarked revision
```

Options and flags, in any order (`manual_benchmarking.jl --help` lists them): `--length X`, e.g. `manual_benchmarking.jl gpu --length 10`, multiplies the number of time steps of the timed runs of the PrimitiveWet resolution sweep (the overview below) for more robust timings; the other suites are not affected. `--repeats N` times every configuration exactly N times instead of up to 5 times within 30 s. `--suites benchmark201,benchmark900` restricts the run to specific suites (default: all); a partial run replaces that architecture's stored results with just the suites it ran. `--reverse` (Reactant only, e.g. `manual_benchmarking.jl reactant-nvidia-gpu --reverse`) additionally runs the reverse-mode benchmarks, which take hours. `--hi-res` (GPU and TPU only) adds T342 and T512 to the PrimitiveWet resolution sweep. `--lo-res` runs only the low resolutions, up to T128 and the matrix transform up to T86, for a machine with little memory, e.g. a laptop GPU that shares its memory with the system. `--SPEEDY` additionally runs the PrimitiveWet model over the resolutions of the resolution sweep in a configuration closer to SPEEDY.f90 (seasonal prescribed climatologies of sea surface temperature, land surface temperature and soil moisture, daily-mean insolation, SPEEDY.f90's albedos, constant surface roughness, wind slowdown and gusts).

Each run replaces its own architecture's section in this `README.md` (including suites added by flags in an earlier run); results for other architectures are preserved via `benchmark_results.json`.

A pull request labelled `benchmark-performance` is benchmarked against main with the same debug mode on every push, and the comparison is posted as a comment.

## Overview: PrimitiveWet resolution across architectures

Simulated years per wallclock day (SYPD) for the `PrimitiveWetModel` resolution sweep, one column per architecture. Each (T, L) configuration is reported for both the standard Legendre transform and Fourier transform (LT+FT) and the single matrix transform (MT). Empty cells mean the architecture has not yet been benchmarked or that suite or resolution was skipped (e.g. with `--lo-res`). Comparison figures across architectures are available on the documentation's `Benchmarks` page.

| T | L | Transform | cpu-arm | cpu-x86 | gpu-nvidia | gpu-amd | gpu-apple | reactant-cpu | reactant-nvidia-gpu |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 32 | 8 | LT+FT | 1118 | 719 | 6927 | 2517 | 1335 | 867 | 32066 |
| 32 | 8 | MT | 774 | 474 | 7917 | 2474 | 912 | 862 | 20596 |
| 43 | 8 | LT+FT | 487 | 312 | 4160 | 1860 | 508 | 493 | 17300 |
| 43 | 8 | MT | 265 | 148 | 6266 | 1898 | 449 | 399 | 16207 |
| 64 | 8 | LT+FT | 129 | 92 | 1846 | 1270 | 66 | 181 | 8695 |
| 64 | 8 | MT | 50 | 28 | 3271 | 1305 | 82 | 128 | 7762 |
| 86 | 8 | LT+FT | 51 | 38 | 1021 | 822 | 40 | 84 | 5620 |
| 86 | 8 | MT | 14 | 7.3 | 1267 | 794 | 21 | 47 | 2937 |
| 86 | 16 | LT+FT | 29 | 20 | 907 | 515 | 38 | 67 | 3062 |
| 86 | 16 | MT | 8.0 | 4.8 | 798 | 522 | 14 | 38 | 1840 |
| 86 | 24 | LT+FT | 18 | 12 | 810 | 328 | 31 | 43 | 2173 |
| 86 | 24 | MT | 5.9 | 3.4 | 696 | 327 | 13 | 28 | 1350 |
| 128 | 8 | LT+FT | 14 | 10 | 435 | 113 | 18 | 28 | 2048 |
| 128 | 8 | MT | — | — | 240 | 118 | — | — | 673 |
| 128 | 16 | LT+FT | 8.0 | 5.3 | 379 | 102 | 15 | 22 | 1225 |
| 128 | 16 | MT | — | — | 147 | 70 | — | — | 562 |
| 128 | 24 | LT+FT | 5.2 | 3.3 | 332 | 94 | 13 | 15 | 817 |
| 128 | 24 | MT | — | — | 129 | 53 | — | — | 483 |
| 171 | 8 | LT+FT | 5.4 | 3.9 | 226 | 57 | — | 11 | 999 |
| 171 | 8 | MT | — | — | 54 | 32 | — | — | 157 |
| 171 | 16 | LT+FT | 3.0 | 2.0 | 193 | 51 | — | 9.8 | 574 |
| 171 | 16 | MT | — | — | 37 | 18 | — | — | 98 |
| 171 | 24 | LT+FT | 1.9 | 1.4 | 168 | 46 | — | 6.5 | 364 |
| 171 | 24 | MT | — | — | 32 | 15 | — | — | 79 |
| 256 | 8 | LT+FT | 1.4 | 1.0 | 90 | 20 | — | 3.5 | 335 |
| 256 | 16 | LT+FT | 0.8 | 0.5 | 75 | 16 | — | 2.6 | 185 |
| 256 | 24 | LT+FT | 0.5 | 0.3 | 65 | 13 | — | 1.8 | 117 |
| 342 | 8 | LT+FT | — | — | 45 | 8.8 | — | — | 115 |
| 342 | 16 | LT+FT | — | — | 37 | 6.5 | — | — | 64 |
| 342 | 24 | LT+FT | — | — | 32 | 5.0 | — | — | 40 |
| 512 | 8 | LT+FT | — | — | 17 | 2.6 | — | — | 34 |
| 512 | 16 | LT+FT | — | — | 13 | 1.7 | — | — | 18 |
| 512 | 24 | LT+FT | — | — | 11 | 1.2 | — | — | 11 |

## Architecture: `cpu-arm`

Created for SpeedyWeather.jl v0.26.0-DEV on Wed, 02 Dec 2026 02:13:27.

### Machine details

```julia
julia> versioninfo()
Julia Version 1.12.7
Commit 6d172b025e4 (2026-08-15 08:05 UTC)
Build Info:
  Official https://julialang.org release
Platform Info:
  OS: macOS (arm64-apple-darwin25.5.0)
  CPU: 8 × Apple M3
  WORD_SIZE: 64
  LLVM: libLLVM-18.1.7 (ORCJIT, apple-m3)
  GC: Built with stock GC
Threads: 1 default, 1 interactive, 1 GC (on 4 virtual cores)
```


Settings: 10 timed runs per configuration (`--repeats 10`), the PrimitiveWet resolution sweep 2× longer (`--length 2`).

### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 50616 | 10 | 2% | 725.88 KB |
| ShallowWaterModel | 32 | 1 | false | 2400 | 37902 | 10 | 2% | 908.24 KB |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 1860 | 10 | 2% | 5.20 MB |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 1127 | 10 | 1% | 6.34 MB |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 37499 | 10 | 2% | 908.24 KB |
| ShallowWaterModel | 43 | 1 | 64 | 1800 | 15948 | 10 | 9% | 1.59 MB |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 4313 | 10 | 3% | 3.57 MB |
| ShallowWaterModel | 86 | 1 | 128 | 900 | 1647 | 10 | 3% | 6.49 MB |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 391 | 10 | 1% | 15.36 MB |
| ShallowWaterModel | 171 | 1 | 256 | 450 | 133 | 10 | 1% | 29.00 MB |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 29 | 10 | 1% | 73.09 MB |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 1118 | 10 | 1% | 6.34 MB |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1800 | 487 | 10 | 0% | 10.66 MB |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 129 | 10 | 1% | 22.62 MB |
| PrimitiveWetModel | 86 | 8 | 128 | default | 900 | 51 | 10 | 1% | 39.26 MB |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 14 | 10 | 1% | 86.30 MB |
| PrimitiveWetModel | 171 | 8 | 256 | default | 450 | 5.4 | 10 | 3% | 152.87 MB |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 1.4 | 10 | 1% | 346.39 MB |
| PrimitiveWetModel | 86 | 16 | 128 | default | 900 | 29 | 10 | 1% | 65.80 MB |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 8.0 | 10 | 1% | 143.81 MB |
| PrimitiveWetModel | 171 | 16 | 256 | default | 450 | 3.0 | 10 | 5% | 253.38 MB |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 0.8 | 10 | 2% | 568.35 MB |
| PrimitiveWetModel | 86 | 24 | 128 | default | 900 | 18 | 10 | 2% | 92.38 MB |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 5.2 | 10 | 2% | 201.38 MB |
| PrimitiveWetModel | 171 | 24 | 256 | default | 450 | 1.9 | 10 | 1% | 353.99 MB |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 0.5 | 10 | 1% | 790.44 MB |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 774 | 10 | 1% | 34.78 MB |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1800 | 265 | 10 | 4% | 93.80 MB |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 50 | 10 | 1% | 398.11 MB |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 900 | 14 | 10 | 1% | 1.18 GB |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 900 | 8.0 | 10 | 3% | 1.21 GB |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 900 | 5.9 | 10 | 8% | 1.24 GB |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 1115 | 10 | 2% | 6.34 MB |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 944 | 10 | 2% | 12.13 MB |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 70 | 10 | 1% | 33.71 MB |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 49 | 10 | 2% | 56.80 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 130 | 10 | 2% | 22.62 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 75 | 10 | 1% | 35.89 MB |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 88 | 10 | 1% | 26.18 MB |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 66 | 10 | 1% | 32.80 MB |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 1636 | 10 | 2% | 4.17 MB |
| PrimitiveWetModel | 32 | 8 | 2400 | 1127 | 10 | 2% | 6.34 MB |
| PrimitiveWetModel | 32 | 12 | 2400 | 831 | 10 | 2% | 8.51 MB |
| PrimitiveWetModel | 32 | 16 | 2400 | 657 | 10 | 1% | 10.69 MB |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 1861 | 10 | 1% | 5.20 MB |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 3890 | 10 | 2% | 5.20 MB |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 2114 | 10 | 1% | 5.20 MB |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 1124 | 10 | 2% | 6.34 MB |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 2983 | 10 | 2% | 6.34 MB |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 1341 | 10 | 1% | 6.34 MB |

### Individual dynamics functions


#### PrimitiveWetModel | Float32 | T32 L8 | OctahedralGaussianGrid | 48 Rings

| Function | Time | Memory | Allocations |
| --- | --- | --- | --- |
| pressure_gradient_flux! | 0.000 ns| 0 bytes| 0 |
| linear_virtual_temperature! | 0.000 ns| 0 bytes| 0 |
| geopotential! | 0.000 ns| 0 bytes| 0 |
| vertical_integration! | 0.000 ns| 0 bytes| 0 |
| surface_pressure_tendency! | 0.000 ns| 0 bytes| 0 |
| vertical_velocity! | 0.000 ns| 0 bytes| 0 |
| linear_pressure_gradient! | 0.000 ns| 0 bytes| 0 |
| vertical_advection! | 0.000 ns| 0 bytes| 0 |
| vordiv_tendencies! | 0.000 ns| 0 bytes| 0 |
| temperature_tendency! | 0.000 ns| 0 bytes| 0 |
| humidity_tendency! | 0.000 ns| 0 bytes| 0 |
| bernoulli_potential! | 0.000 ns| 0 bytes| 0 |

## Architecture: `cpu-x86`

Created for SpeedyWeather.jl v0.26.0-DEV on Thu, 03 Dec 2026 14:07:43.

### Machine details

```julia
julia> versioninfo()
Julia Version 1.12.2
Commit ca9b6662be4 (2025-11-20 16:25 UTC)
Build Info:
  Official https://julialang.org release
Platform Info:
  OS: Linux (x86_64-linux-gnu)
  CPU: 128 × AMD EPYC 9554 64-Core Processor
  WORD_SIZE: 64
  LLVM: libLLVM-18.1.7 (ORCJIT, znver4)
  GC: Built with stock GC
Threads: 1 default, 1 interactive, 1 GC (on 128 virtual cores)
Environment:
  JULIA_DEPOT_PATH = /p/tmp/maxgelbr/julia-depot-cpu:/home/maxgelbr/.julia:
  LD_LIBRARY_PATH = /usr/local/lib:/usr/local/lib:
```


Settings: 10 timed runs per configuration (`--repeats 10`), the PrimitiveWet resolution sweep 2× longer (`--length 2`).

### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 26548 | 10 | 4% | 726.00 KB |
| ShallowWaterModel | 32 | 1 | false | 2400 | 18108 | 10 | 2% | 908.36 KB |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 1145 | 10 | 2% | 5.20 MB |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 704 | 10 | 1% | 6.34 MB |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 18676 | 10 | 2% | 908.36 KB |
| ShallowWaterModel | 43 | 1 | 64 | 1800 | 7687 | 10 | 3% | 1.59 MB |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 2024 | 10 | 4% | 3.57 MB |
| ShallowWaterModel | 86 | 1 | 128 | 900 | 829 | 10 | 1% | 6.49 MB |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 210 | 10 | 2% | 15.36 MB |
| ShallowWaterModel | 171 | 1 | 256 | 450 | 81 | 10 | 5% | 29.00 MB |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 17 | 10 | 2% | 73.09 MB |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 719 | 10 | 0% | 6.34 MB |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1800 | 312 | 10 | 3% | 10.66 MB |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 92 | 10 | 1% | 22.62 MB |
| PrimitiveWetModel | 86 | 8 | 128 | default | 900 | 38 | 10 | 0% | 39.26 MB |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 10 | 10 | 0% | 86.30 MB |
| PrimitiveWetModel | 171 | 8 | 256 | default | 450 | 3.9 | 10 | 0% | 152.87 MB |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 1.0 | 10 | 2% | 346.39 MB |
| PrimitiveWetModel | 86 | 16 | 128 | default | 900 | 20 | 10 | 1% | 65.80 MB |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 5.3 | 10 | 2% | 143.81 MB |
| PrimitiveWetModel | 171 | 16 | 256 | default | 450 | 2.0 | 10 | 4% | 253.38 MB |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 0.5 | 10 | 1% | 568.35 MB |
| PrimitiveWetModel | 86 | 24 | 128 | default | 900 | 12 | 10 | 1% | 92.38 MB |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 3.3 | 10 | 4% | 201.38 MB |
| PrimitiveWetModel | 171 | 24 | 256 | default | 450 | 1.4 | 10 | 1% | 353.99 MB |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 0.3 | 10 | 1% | 790.44 MB |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 474 | 10 | 0% | 34.78 MB |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1800 | 148 | 10 | 0% | 93.80 MB |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 28 | 10 | 0% | 398.11 MB |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 900 | 7.3 | 10 | 0% | 1.18 GB |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 900 | 4.8 | 10 | 0% | 1.21 GB |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 900 | 3.4 | 10 | 4% | 1.24 GB |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 725 | 10 | 2% | 6.34 MB |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 612 | 10 | 1% | 12.13 MB |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 61 | 10 | 1% | 33.71 MB |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 36 | 10 | 1% | 56.80 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 92 | 10 | 1% | 22.62 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 52 | 10 | 2% | 35.89 MB |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 80 | 10 | 2% | 26.18 MB |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 52 | 10 | 1% | 32.80 MB |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 1020 | 10 | 2% | 4.17 MB |
| PrimitiveWetModel | 32 | 8 | 2400 | 708 | 10 | 3% | 6.34 MB |
| PrimitiveWetModel | 32 | 12 | 2400 | 521 | 10 | 5% | 8.51 MB |
| PrimitiveWetModel | 32 | 16 | 2400 | 408 | 10 | 5% | 10.69 MB |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 1172 | 10 | 2% | 5.20 MB |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 2277 | 10 | 1% | 5.20 MB |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 1337 | 10 | 2% | 5.20 MB |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 709 | 10 | 3% | 6.34 MB |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 1690 | 10 | 4% | 6.34 MB |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 822 | 10 | 3% | 6.34 MB |

### Individual dynamics functions


#### PrimitiveWetModel | Float32 | T32 L8 | OctahedralGaussianGrid | 48 Rings

| Function | Time | Memory | Allocations |
| --- | --- | --- | --- |
| pressure_gradient_flux! | 16.260 μs| 0 bytes| 0 |
| geopotential! | 78.923 μs| 0 bytes| 0 |
| vertical_integration! | 15.090 μs| 0 bytes| 0 |
| surface_pressure_tendency! | 19.231 μs| 15.66 KiB| 96 |
| vertical_velocity! | 58.483 μs| 0 bytes| 0 |
| linear_pressure_gradient! | 1.420 μs| 0 bytes| 0 |
| vertical_advection! | 160.607 μs| 2.44 KiB| 32 |
| vordiv_tendencies! | 411.088 μs| 218.64 KiB| 284 |
| temperature_tendency! | 528.632 μs| 324.77 KiB| 401 |
| humidity_tendency! | 501.832 μs| 324.08 KiB| 396 |
| bernoulli_potential! | 161.867 μs| 107.61 KiB| 129 |

### SPEEDY.f90-like configuration

The PrimitiveWet model in a configuration closer to SPEEDY.f90, at the resolutions of the PrimitiveWet resolution sweep with the default transform. As in SPEEDY.f90: prescribed seasonal climatologies of sea surface temperature (`SeasonalOceanClimatology`), land surface temperature (`SeasonalLandTemperature`) and soil moisture (`SeasonalSoilMoisture`); daily-mean insolation with a seasonal cycle on an eccentric orbit (`SolarZenithSeason`, `KeplerOrbit`); two-band shortwave radiation with diagnostic clouds and seasonal ozone (`TwoBandShortwave`); albedos of 0.07 for the ocean and 0.6 for sea ice, blended by sea-ice concentration (`OceanSeaIceAlbedo`), and a land albedo of bare soil and vegetation with a snow cover linear in snow depth up to 60 mm water equivalent (`LandSnowAlbedo`); a near-surface wind of 0.95 times the lowermost-layer wind (`ConstantWindSlowdown`) with 5 m/s gusts (`ConstantWindGust`) and constant roughness lengths (`ConstantSurfaceRoughness`); ∇⁸ hyperdiffusion with a 2.4-hour time scale at T32; a 40-minute time step at T32 with Robert–Williams filter. Without an equivalent of SPEEDY.f90's scheme in SpeedyWeather: Betts–Miller convection (SPEEDY.f90: mass flux), one-band longwave radiation (SPEEDY.f90: four bands), Richardson-number-dependent drag coefficients (SPEEDY.f90: constant coefficients with a stability correction), `BulkRichardsonDiffusion` vertical diffusion, thermodynamic sea ice (SPEEDY.f90: sea-ice climatology), a snow model (SPEEDY.f90: snow climatology) and the speed-limit drag. SpeedyWeather's σ levels (Frierson et al. 2006) instead of SPEEDY.f90's, with which SpeedyWeather's shortwave absorption moistens the stratosphere.

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | 2400 | 797 | 10 | 2% | 6.79 MB |
| PrimitiveWetModel | 43 | 8 | 64 | 1800 | 336 | 10 | 5% | 11.42 MB |
| PrimitiveWetModel | 64 | 8 | 96 | 1200 | 101 | 10 | 2% | 24.19 MB |
| PrimitiveWetModel | 86 | 8 | 128 | 900 | 40 | 10 | 2% | 41.95 MB |
| PrimitiveWetModel | 128 | 8 | 192 | 600 | 11 | 10 | 1% | 92.11 MB |
| PrimitiveWetModel | 171 | 8 | 256 | 450 | 4.0 | 10 | 5% | 162.97 MB |
| PrimitiveWetModel | 256 | 8 | 384 | 300 | 1.1 | 10 | 1% | 368.62 MB |
| PrimitiveWetModel | 86 | 16 | 128 | 900 | 20 | 10 | 2% | 68.49 MB |
| PrimitiveWetModel | 128 | 16 | 192 | 600 | 5.6 | 10 | 2% | 149.61 MB |
| PrimitiveWetModel | 171 | 16 | 256 | 450 | 2.1 | 10 | 2% | 263.48 MB |
| PrimitiveWetModel | 256 | 16 | 384 | 300 | 0.5 | 10 | 1% | 590.57 MB |
| PrimitiveWetModel | 86 | 24 | 128 | 900 | 14 | 10 | 1% | 95.07 MB |
| PrimitiveWetModel | 128 | 24 | 192 | 600 | 3.6 | 10 | 0% | 207.18 MB |
| PrimitiveWetModel | 171 | 24 | 256 | 450 | 1.4 | 10 | 0% | 364.09 MB |
| PrimitiveWetModel | 256 | 24 | 384 | 300 | 0.3 | 10 | 1% | 812.67 MB |

## Architecture: `gpu-nvidia`

Created for SpeedyWeather.jl v0.26.0-DEV on Mon, 07 Dec 2026 11:55:45.

### Machine details

```julia
julia> versioninfo()
Julia Version 1.12.2
Commit ca9b6662be4 (2025-11-20 16:25 UTC)
Build Info:
  Official https://julialang.org release
Platform Info:
  OS: Linux (x86_64-linux-gnu)
  CPU: 128 × AMD EPYC 9554 64-Core Processor
  WORD_SIZE: 64
  LLVM: libLLVM-18.1.7 (ORCJIT, znver4)
  GC: Built with stock GC
Threads: 1 default, 1 interactive, 1 GC (on 128 virtual cores)
Environment:
  LD_LIBRARY_PATH = /usr/local/lib:/usr/local/lib:
```

```julia
julia> CUDA.versioninfo()
CUDA toolchain: 
- runtime 13.4.0, artifact installation
- driver 580.126.9 for CUDA 13.5, forward-compatible
- compiler 13.5.37, artifact installation

CUDA libraries: 
- cuBLAS: 13.8.0
- cuSPARSE: 12.8.6
- cuSOLVER: 12.3.5
- cuFFT: 12.4.0
- cuRAND: 10.4.4
- CUPTI: 2026.3.1 (API 13.4.1)
- NVML: 13.0.0+580.126.9

Julia packages: 
- CUDACore: 6.4.1
- GPUArrays: 11.5.16
- GPUCompiler: 2.10.0
- KernelAbstractions: 0.9.48
- CUDA_Driver_jll: 13.5.0+1
- CUDA_Compiler_jll: 0.6.8+0
- CUDA_Runtime_jll: 0.25.0+3
- NVPTX_LLVM_Backend_jll: 23.1.2+3

Toolchain:
- Julia: 1.12.2
- LLVM: 18.1.7

1 device:
  0: NVIDIA H100 80GB HBM3 (sm_90, 75.595 GiB / 79.647 GiB available)
     compiles to sm_90a / PTX 9.4 (LLVM: sm_90a / PTX 9.2)
```


Settings: 10 timed runs per configuration (`--repeats 10`), the PrimitiveWet resolution sweep 2× longer (`--length 2`).

### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 6634 | 10 | 0% | 333.26 KB |
| ShallowWaterModel | 32 | 1 | false | 2400 | 5597 | 10 | 0% | 337.64 KB |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 7855 | 10 | 9% | 509.64 KB |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 6923 | 10 | 0% | 520.88 KB |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 5596 | 10 | 0% | 337.64 KB |
| ShallowWaterModel | 43 | 1 | 64 | 1800 | 3061 | 10 | 0% | 518.89 KB |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 1322 | 10 | 0% | 1.00 MB |
| ShallowWaterModel | 86 | 1 | 128 | 900 | 706 | 10 | 0% | 1.65 MB |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 297 | 10 | 1% | 3.45 MB |
| ShallowWaterModel | 171 | 1 | 256 | 450 | 154 | 10 | 0% | 5.89 MB |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 63 | 10 | 0% | 12.75 MB |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 6927 | 10 | 1% | 520.88 KB |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1800 | 4160 | 10 | 0% | 807.86 KB |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 1846 | 10 | 0% | 1.59 MB |
| PrimitiveWetModel | 86 | 8 | 128 | default | 900 | 1021 | 10 | 0% | 2.65 MB |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 435 | 10 | 0% | 5.61 MB |
| PrimitiveWetModel | 171 | 8 | 256 | default | 450 | 226 | 10 | 0% | 9.69 MB |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 90 | 10 | 0% | 21.17 MB |
| PrimitiveWetModel | 342 | 8 | 512 | default | 225 | 45 | 10 | 0% | 37.12 MB |
| PrimitiveWetModel | 512 | 8 | 768 | default | 150 | 17 | 10 | 1% | 82.37 MB |
| PrimitiveWetModel | 86 | 16 | 128 | default | 900 | 907 | 10 | 1% | 3.70 MB |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 379 | 10 | 0% | 7.97 MB |
| PrimitiveWetModel | 171 | 16 | 256 | default | 450 | 193 | 10 | 0% | 13.88 MB |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 75 | 10 | 0% | 30.61 MB |
| PrimitiveWetModel | 342 | 16 | 512 | default | 225 | 37 | 10 | 0% | 53.89 MB |
| PrimitiveWetModel | 512 | 16 | 768 | default | 150 | 13 | 10 | 0% | 120.12 MB |
| PrimitiveWetModel | 86 | 24 | 128 | default | 900 | 810 | 10 | 0% | 4.75 MB |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 332 | 10 | 0% | 10.33 MB |
| PrimitiveWetModel | 171 | 24 | 256 | default | 450 | 168 | 10 | 0% | 18.07 MB |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 65 | 10 | 0% | 40.05 MB |
| PrimitiveWetModel | 342 | 24 | 512 | default | 225 | 32 | 10 | 0% | 70.67 MB |
| PrimitiveWetModel | 512 | 24 | 768 | default | 150 | 11 | 10 | 0% | 157.87 MB |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 7917 | 10 | 2% | 388.51 KB |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1800 | 6266 | 10 | 1% | 632.74 KB |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 3271 | 10 | 1% | 1.33 MB |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 900 | 1267 | 10 | 3% | 2.31 MB |
| PrimitiveWetModel | 128 | 8 | 192 | matrix | 600 | 240 | 10 | 0% | 5.09 MB |
| PrimitiveWetModel | 171 | 8 | 256 | matrix | 450 | 54 | 10 | 0% | 8.99 MB |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 900 | 798 | 10 | 5% | 3.35 MB |
| PrimitiveWetModel | 128 | 16 | 192 | matrix | 600 | 147 | 10 | 0% | 7.45 MB |
| PrimitiveWetModel | 171 | 16 | 256 | matrix | 450 | 37 | 10 | 1% | 13.19 MB |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 900 | 696 | 10 | 0% | 4.40 MB |
| PrimitiveWetModel | 128 | 24 | 192 | matrix | 600 | 129 | 10 | 7% | 9.81 MB |
| PrimitiveWetModel | 171 | 24 | 256 | matrix | 450 | 32 | 10 | 1% | 17.38 MB |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 6949 | 10 | 0% | 520.88 KB |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 5927 | 10 | 1% | 522.30 KB |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 1906 | 10 | 0% | 1.59 MB |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 1723 | 10 | 2% | 2.63 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 1859 | 10 | 0% | 1.59 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 1394 | 10 | 0% | 2.63 MB |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 1725 | 10 | 2% | 2.63 MB |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 1442 | 10 | 0% | 2.63 MB |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 7364 | 10 | 0% | 447.16 KB |
| PrimitiveWetModel | 32 | 8 | 2400 | 6951 | 10 | 0% | 520.88 KB |
| PrimitiveWetModel | 32 | 12 | 2400 | 6595 | 10 | 0% | 594.61 KB |
| PrimitiveWetModel | 32 | 16 | 2400 | 6225 | 10 | 0% | 668.34 KB |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 7885 | 10 | 0% | 509.64 KB |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 8592 | 10 | 0% | 509.64 KB |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 8979 | 10 | 0% | 509.64 KB |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 6957 | 10 | 0% | 520.88 KB |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 8058 | 10 | 0% | 520.88 KB |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 7949 | 10 | 0% | 520.88 KB |

### Individual dynamics functions


#### PrimitiveWetModel | Float32 | T32 L8 | OctahedralGaussianGrid | 48 Rings

| Function | Time | Memory | Allocations |
| --- | --- | --- | --- |
| pressure_gradient_flux! | 12.250 μs| 688 bytes| 15 |
| geopotential! | 13.030 μs| 1.39 KiB| 20 |
| vertical_integration! | 26.250 μs| 2.23 KiB| 43 |
| surface_pressure_tendency! | N/A| N/A| N/A |
| vertical_velocity! | 21.510 μs| 3.27 KiB| 64 |
| linear_pressure_gradient! | 11.720 μs| 768 bytes| 16 |
| vertical_advection! | 21.070 μs| 2.62 KiB| 56 |
| vordiv_tendencies! | N/A| N/A| N/A |
| temperature_tendency! | N/A| N/A| N/A |
| humidity_tendency! | N/A| N/A| N/A |
| bernoulli_potential! | N/A| N/A| N/A |

## Architecture: `gpu-amd`

Created for SpeedyWeather.jl v0.26.0-DEV on Fri, 04 Dec 2026 10:13:20.

### Machine details

```julia
julia> versioninfo()
Julia Version 1.12.7
Commit 6d172b025e4 (2026-08-15 08:05 UTC)
Build Info:
  Official https://julialang.org release
Platform Info:
  OS: Linux (x86_64-linux-gnu)
  CPU: 128 × AMD EPYC 7A53 64-Core Processor
  WORD_SIZE: 64
  LLVM: libLLVM-18.1.7 (ORCJIT, znver3)
  GC: Built with stock GC
Threads: 1 default, 0 interactive, 1 GC (on 128 virtual cores)
Environment:
  LD_LIBRARY_PATH = /opt/cray/pe/papi/7.2.0.1/lib64:/opt/cray/libfabric/1.22.0/lib64
  JULIA_DEPOT_PATH = /projappl/project_462000008/decristoforo/.julia:
```

```julia
julia> AMDGPU.versioninfo()
AMDGPU versioninfo
(AMDGPU.versioninfo() failed: ErrorException("could not load symbol \"hiptensorGetVersion\":\n/opt/rocm-6.3.4/lib/libhiptensor.so: undefined symbol: hiptensorGetVersion"))
```


Settings: 10 timed runs per configuration (`--repeats 10`), the PrimitiveWet resolution sweep 2× longer (`--length 2`).

### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 6824 | 10 | 2% | 216.86 KB |
| ShallowWaterModel | 32 | 1 | false | 2400 | 5004 | 10 | 0% | 221.08 KB |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 3439 | 10 | 6% | 376.20 KB |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 2479 | 10 | 5% | 387.11 KB |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 4998 | 10 | 0% | 221.08 KB |
| ShallowWaterModel | 43 | 1 | 64 | 1800 | 3769 | 10 | 1% | 364.95 KB |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 2090 | 10 | 0% | 775.57 KB |
| ShallowWaterModel | 86 | 1 | 128 | 900 | 724 | 10 | 0% | 1.35 MB |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 94 | 10 | 1% | 3.77 MB |
| ShallowWaterModel | 171 | 1 | 256 | 450 | 41 | 10 | 0% | 6.32 MB |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 15 | 10 | 0% | 13.39 MB |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 2517 | 10 | 2% | 387.11 KB |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1800 | 1860 | 10 | 1% | 631.34 KB |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 1270 | 10 | 2% | 1.33 MB |
| PrimitiveWetModel | 86 | 8 | 128 | default | 900 | 822 | 10 | 0% | 2.30 MB |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 113 | 10 | 0% | 5.98 MB |
| PrimitiveWetModel | 171 | 8 | 256 | default | 450 | 57 | 10 | 0% | 10.17 MB |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 20 | 10 | 0% | 21.91 MB |
| PrimitiveWetModel | 342 | 8 | 512 | default | 225 | 8.8 | 10 | 0% | 38.10 MB |
| PrimitiveWetModel | 512 | 8 | 768 | default | 150 | 2.6 | 10 | 0% | 83.84 MB |
| PrimitiveWetModel | 86 | 16 | 128 | default | 900 | 515 | 10 | 1% | 3.35 MB |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 102 | 10 | 0% | 8.34 MB |
| PrimitiveWetModel | 171 | 16 | 256 | default | 450 | 51 | 10 | 0% | 14.37 MB |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 16 | 10 | 0% | 31.34 MB |
| PrimitiveWetModel | 342 | 16 | 512 | default | 225 | 6.5 | 10 | 0% | 54.87 MB |
| PrimitiveWetModel | 512 | 16 | 768 | default | 150 | 1.7 | 10 | 0% | 121.59 MB |
| PrimitiveWetModel | 86 | 24 | 128 | default | 900 | 328 | 10 | 1% | 4.40 MB |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 94 | 10 | 0% | 10.70 MB |
| PrimitiveWetModel | 171 | 24 | 256 | default | 450 | 46 | 10 | 0% | 18.56 MB |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 13 | 10 | 1% | 40.78 MB |
| PrimitiveWetModel | 342 | 24 | 512 | default | 225 | 5.0 | 10 | 0% | 71.65 MB |
| PrimitiveWetModel | 512 | 24 | 768 | default | 150 | 1.2 | 10 | 0% | 159.34 MB |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 2474 | 10 | 2% | 387.11 KB |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1800 | 1898 | 10 | 1% | 631.34 KB |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 1305 | 10 | 7% | 1.33 MB |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 900 | 794 | 10 | 5% | 2.30 MB |
| PrimitiveWetModel | 128 | 8 | 192 | matrix | 600 | 118 | 10 | 0% | 5.09 MB |
| PrimitiveWetModel | 171 | 8 | 256 | matrix | 450 | 32 | 10 | 0% | 8.99 MB |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 900 | 522 | 10 | 0% | 3.35 MB |
| PrimitiveWetModel | 128 | 16 | 192 | matrix | 600 | 70 | 10 | 1% | 7.45 MB |
| PrimitiveWetModel | 171 | 16 | 256 | matrix | 450 | 18 | 10 | 0% | 13.19 MB |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 900 | 327 | 10 | 1% | 4.40 MB |
| PrimitiveWetModel | 128 | 24 | 192 | matrix | 600 | 53 | 10 | 0% | 9.81 MB |
| PrimitiveWetModel | 171 | 24 | 256 | matrix | 450 | 15 | 10 | 0% | 17.38 MB |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 2477 | 10 | 3% | 387.11 KB |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 2147 | 10 | 2% | 388.53 KB |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 1288 | 10 | 1% | 1.33 MB |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 596 | 10 | 0% | 2.29 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 1238 | 10 | 275% | 1.33 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 1270 | 10 | 1% | 2.29 MB |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 1197 | 10 | 1% | 2.29 MB |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 1116 | 10 | 1% | 2.29 MB |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 2498 | 10 | 2% | 313.38 KB |
| PrimitiveWetModel | 32 | 8 | 2400 | 2498 | 10 | 2% | 387.11 KB |
| PrimitiveWetModel | 32 | 12 | 2400 | 2503 | 10 | 1% | 460.84 KB |
| PrimitiveWetModel | 32 | 16 | 2400 | 2511 | 10 | 4% | 534.57 KB |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 3420 | 10 | 3% | 376.20 KB |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 4271 | 10 | 4% | 376.20 KB |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 5175 | 10 | 2% | 376.20 KB |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 2549 | 10 | 1% | 387.11 KB |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 3568 | 10 | 2% | 387.11 KB |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 3577 | 10 | 4% | 387.11 KB |

### Individual dynamics functions


#### PrimitiveWetModel | Float32 | T32 L8 | OctahedralGaussianGrid | 48 Rings

| Function | Time | Memory | Allocations |
| --- | --- | --- | --- |
| pressure_gradient_flux! | 0.000 ns| 0 bytes| 0 |
| linear_virtual_temperature! | 0.000 ns| 0 bytes| 0 |
| geopotential! | 0.000 ns| 0 bytes| 0 |
| vertical_integration! | 0.000 ns| 0 bytes| 0 |
| surface_pressure_tendency! | 0.000 ns| 0 bytes| 0 |
| vertical_velocity! | 0.000 ns| 0 bytes| 0 |
| linear_pressure_gradient! | 0.000 ns| 0 bytes| 0 |
| vertical_advection! | 0.000 ns| 0 bytes| 0 |
| vordiv_tendencies! | 0.000 ns| 0 bytes| 0 |
| temperature_tendency! | 0.000 ns| 0 bytes| 0 |
| humidity_tendency! | 0.000 ns| 0 bytes| 0 |
| bernoulli_potential! | 0.000 ns| 0 bytes| 0 |

## Architecture: `gpu-apple`

Created for SpeedyWeather.jl v0.26.0-DEV on Fri, 11 Dec 2026 01:34:37.

### Machine details

```julia
julia> versioninfo()
Julia Version 1.12.7
Commit 6d172b025e4 (2026-08-15 08:05 UTC)
Build Info:
  Official https://julialang.org release
Platform Info:
  OS: macOS (arm64-apple-darwin25.5.0)
  CPU: 8 × Apple M3
  WORD_SIZE: 64
  LLVM: libLLVM-18.1.7 (ORCJIT, apple-m3)
  GC: Built with stock GC
Threads: 1 default, 1 interactive, 1 GC (on 4 virtual cores)
```

```julia
julia> Metal.versioninfo()
macOS 15.7.4, Darwin 24.6.0

Toolchain:
- Julia: 1.12.7
- LLVM: 18.1.7
- Metal: 3.2 (MSL), 2.7 (AIR), 1.2.8 (metallib)

Julia packages:
- Metal.jl: 1.11.1
- GPUArrays: 11.5.16
- GPUCompiler: 2.10.0
- KernelAbstractions: 0.9.48
- ObjectiveC: 6.0.1
- LLVM: 9.13.2
- LLVMDowngrader_jll: 0.11.0+0

Kernel cache:
- binary archives: enabled
  (2446 hits, 637 misses this session)

1 device:
- Apple M3 (10 GPU cores, 179.562 MiB allocated; Apple9, Metal3 family)
```


Settings: 10 timed runs per configuration (`--repeats 10`), the PrimitiveWet resolution sweep 2× longer (`--length 2`), only the low resolutions up to T128 and the matrix transform up to T86 (`--lo-res`).

### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 226 | 10 | 74% | 221.74 KB |
| ShallowWaterModel | 32 | 1 | false | 2400 | 197 | 10 | 59% | 224.59 KB |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 613 | 10 | 45% | 369.27 KB |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 707 | 10 | 50% | 375.17 KB |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 194 | 10 | 10% | 224.59 KB |
| ShallowWaterModel | 43 | 1 | 64 | 1800 | 109 | 10 | 11% | 374.61 KB |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 50 | 10 | 14% | 797.52 KB |
| ShallowWaterModel | 86 | 1 | 128 | 900 | 27 | 10 | 6% | 1.38 MB |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 11 | 10 | 32% | 3.05 MB |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 1335 | 10 | 5% | 375.17 KB |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1800 | 508 | 10 | 27% | 626.43 KB |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 66 | 10 | 20% | 1.34 MB |
| PrimitiveWetModel | 86 | 8 | 128 | default | 900 | 40 | 10 | 43% | 2.33 MB |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 18 | 10 | 87% | 5.14 MB |
| PrimitiveWetModel | 86 | 16 | 128 | default | 900 | 38 | 10 | 257% | 3.38 MB |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 15 | 10 | 88% | 7.50 MB |
| PrimitiveWetModel | 86 | 24 | 128 | default | 900 | 31 | 10 | 193% | 4.42 MB |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 13 | 10 | 74% | 9.86 MB |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 912 | 10 | 7% | 351.47 KB |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1800 | 449 | 10 | 1% | 595.69 KB |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 82 | 10 | 1% | 1.29 MB |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 900 | 21 | 10 | 2% | 2.27 MB |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 900 | 14 | 10 | 2% | 3.32 MB |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 900 | 13 | 10 | 2% | 4.37 MB |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 48 | 2400 | 761 | 10 | 3% | 375.17 KB |
| PrimitiveWetModel | Float64 | 32 | 8 | 0 | 0 | not supported (Float64) | — | — | 0 bytes |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 79 | 10 | 17% | 1.34 MB |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 54 | 10 | 12% | 2.31 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 71 | 10 | 3% | 1.34 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 41 | 10 | 56% | 2.31 MB |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 38 | 10 | 14% | 2.31 MB |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 34 | 10 | 8% | 2.31 MB |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 773 | 10 | 85% | 301.44 KB |
| PrimitiveWetModel | 32 | 8 | 2400 | 769 | 10 | 4% | 375.17 KB |
| PrimitiveWetModel | 32 | 12 | 2400 | 496 | 10 | 82% | 448.90 KB |
| PrimitiveWetModel | 32 | 16 | 2400 | 283 | 10 | 19% | 522.63 KB |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 793 | 10 | 13% | 369.27 KB |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 843 | 10 | 4% | 369.27 KB |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 305 | 10 | 2% | 369.27 KB |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 758 | 10 | 3% | 375.17 KB |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 764 | 10 | 8% | 375.17 KB |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 281 | 10 | 7% | 375.17 KB |

### Individual dynamics functions


#### PrimitiveWetModel | Float32 | T32 L8 | OctahedralGaussianGrid | 48 Rings

| Function | Time | Memory | Allocations |
| --- | --- | --- | --- |
| pressure_gradient_flux! | 128.708 μs| 9.66 KiB| 58 |
| geopotential! | 120.792 μs| 9.19 KiB| 92 |
| vertical_integration! | 188.542 μs| 22.25 KiB| 294 |
| surface_pressure_tendency! | N/A| N/A| N/A |
| vertical_velocity! | 193.375 μs| 13.94 KiB| 137 |
| linear_pressure_gradient! | 105.250 μs| 4.41 KiB| 49 |
| vertical_advection! | 236.125 μs| 22.66 KiB| 211 |
| vordiv_tendencies! | N/A| N/A| N/A |
| temperature_tendency! | N/A| N/A| N/A |
| humidity_tendency! | N/A| N/A| N/A |
| bernoulli_potential! | N/A| N/A| N/A |

## Architecture: `reactant-cpu`

Created for SpeedyWeather.jl v0.26.0-DEV on Fri, 04 Dec 2026 00:36:50.

### Machine details

```julia
julia> versioninfo()
Julia Version 1.12.2
Commit ca9b6662be4 (2025-11-20 16:25 UTC)
Build Info:
  Official https://julialang.org release
Platform Info:
  OS: Linux (x86_64-linux-gnu)
  CPU: 128 × AMD EPYC 9554 64-Core Processor
  WORD_SIZE: 64
  LLVM: libLLVM-18.1.7 (ORCJIT, znver4)
  GC: Built with stock GC
Threads: 32 default, 1 interactive, 32 GC (on 128 virtual cores)
Environment:
  JULIA_DEPOT_PATH = /p/tmp/maxgelbr/julia-depot-cpu:/home/maxgelbr/.julia:
  LD_LIBRARY_PATH = /usr/local/lib:/usr/local/lib:
```

Reactant backend: `cpu` (via `Reactant.set_default_backend("cpu")`), 1 device(s): cpu (one used), Reactant v0.2.308, Reactant_jll v0.0.443+1.


Settings: 10 timed runs per configuration (`--repeats 10`), the PrimitiveWet resolution sweep 2× longer (`--length 2`).

### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 15748 | 10 | 2% | 1.13 MB | 29.9 s |
| ShallowWaterModel | 32 | 1 | false | 2400 | 12298 | 10 | 1% | 1.32 MB | 33.5 s |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 1587 | 10 | 1% | 5.32 MB | 186.8 s |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 877 | 10 | 1% | 6.45 MB | 249.4 s |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 10741 | 10 | 1% | 1.32 MB | 1.7 s |
| ShallowWaterModel | 43 | 1 | 64 | 1786 | 5235 | 10 | 1% | 2.71 MB | 6.9 s |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 2027 | 10 | 1% | 7.77 MB | 7.3 s |
| ShallowWaterModel | 86 | 1 | 128 | 893 | 891 | 10 | 1% | 17.11 MB | 7.8 s |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 303 | 10 | 1% | 52.63 MB | 8.4 s |
| ShallowWaterModel | 171 | 1 | 256 | 449 | 193 | 10 | 17% | 73.07 MB | 26.5 s |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 64 | 10 | 9% | 228.34 MB | 14.3 s |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 867 | 10 | 2% | 6.45 MB | 10.6 s |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1786 | 493 | 10 | 0% | 11.28 MB | 29.7 s |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 181 | 10 | 1% | 25.73 MB | 30.5 s |
| PrimitiveWetModel | 86 | 8 | 128 | default | 893 | 84 | 10 | 2% | 47.97 MB | 31.3 s |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 28 | 10 | 1% | 119.32 MB | 31.6 s |
| PrimitiveWetModel | 171 | 8 | 256 | default | 449 | 11 | 10 | 4% | 189.44 MB | 221.3 s |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 3.5 | 10 | 2% | 484.88 MB | 38.3 s |
| PrimitiveWetModel | 86 | 16 | 128 | default | 893 | 67 | 10 | 1% | 72.33 MB | 222.8 s |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 22 | 10 | 1% | 172.00 MB | 40.0 s |
| PrimitiveWetModel | 171 | 16 | 256 | default | 449 | 9.8 | 10 | 1% | 281.42 MB | 219.2 s |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 2.6 | 10 | 4% | 687.75 MB | 48.0 s |
| PrimitiveWetModel | 86 | 24 | 128 | default | 893 | 43 | 10 | 1% | 96.74 MB | 245.8 s |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 15 | 10 | 1% | 224.74 MB | 60.9 s |
| PrimitiveWetModel | 171 | 24 | 256 | default | 449 | 6.5 | 10 | 1% | 373.49 MB | 243.8 s |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 1.8 | 10 | 6% | 890.74 MB | 69.8 s |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 862 | 10 | 2% | 34.34 MB | 228.3 s |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1786 | 399 | 10 | 1% | 93.01 MB | 14.9 s |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 128 | 10 | 1% | 396.35 MB | 16.2 s |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 893 | 47 | 10 | 1% | 1.18 GB | 17.0 s |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 893 | 38 | 10 | 1% | 1.21 GB | 214.4 s |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 893 | 28 | 10 | 1% | 1.23 GB | 232.7 s |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 870 | 10 | 1% | 6.45 MB | 12.1 s |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 337 | 10 | 2% | 12.75 MB | 287.1 s |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 98 | 10 | 1% | 36.45 MB | 249.3 s |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 76 | 10 | 1% | 61.30 MB | 251.3 s |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 181 | 10 | 1% | 25.73 MB | 12.2 s |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 121 | 10 | 1% | 40.91 MB | 253.3 s |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 135 | 10 | 1% | 27.09 MB | 253.4 s |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 103 | 10 | 7% | 37.37 MB | 250.1 s |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 1856 | 10 | 2% | 4.45 MB | 201.7 s |
| PrimitiveWetModel | 32 | 8 | 2400 | 883 | 10 | 1% | 6.45 MB | 11.8 s |
| PrimitiveWetModel | 32 | 12 | 2400 | 903 | 10 | 1% | 8.47 MB | 211.6 s |
| PrimitiveWetModel | 32 | 16 | 2400 | 677 | 10 | 0% | 10.49 MB | 37.7 s |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 1421 | 10 | 1% | 5.32 MB | 7.2 s |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 2698 | 10 | 1% | 5.32 MB | 4.3 s |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 1622 | 10 | 1% | 5.32 MB | 9.2 s |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 876 | 10 | 3% | 6.45 MB | 11.3 s |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 2157 | 10 | 2% | 6.45 MB | 4.8 s |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 1016 | 10 | 1% | 6.45 MB | 12.2 s |

### Individual dynamics functions


#### PrimitiveWetModel | Float32 | T32 L8 | OctahedralGaussianGrid | 48 Rings

| Function | Time | Memory | Allocations |
| --- | --- | --- | --- |
| pressure_gradient_flux! | 38.141 μs| 3.62 KiB| 25 |
| geopotential! | 58.762 μs| 4.25 KiB| 25 |
| vertical_integration! | 74.773 μs| 15.25 KiB| 99 |
| surface_pressure_tendency! | 311.839 μs| 5.89 KiB| 68 |
| vertical_velocity! | 43.752 μs| 4.09 KiB| 32 |
| linear_pressure_gradient! | 54.132 μs| 3.81 KiB| 41 |
| vertical_advection! | 425.003 μs| 4.12 KiB| 41 |
| vordiv_tendencies! | 423.043 μs| 8.91 KiB| 90 |
| temperature_tendency! | 616.769 μs| 6.22 KiB| 68 |
| humidity_tendency! | 630.009 μs| 6.22 KiB| 68 |
| bernoulli_potential! | 287.219 μs| 7.23 KiB| 79 |

### Primitive wet model, reverse mode (AD) with Reactant

Wallclock time of the time steps forward and of the reverse-mode gradient with respect to the initial state over the same time steps, minimum over up to 3 runs, compilation excluded. The loss is the squared norm of the vorticity after the time steps.

| truncation | L | Rings | Δt | Steps | Checkpointing | Forward | Gradient | Gradient/Forward | Compile forward | Compile gradient | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 32 | 8 | 48 | 2400 | 50 | Binomial(32) | 0.39 s | 1.44 s | 3.7 | 39.5 s | 342.6 s | non-finite or zero gradient |
| 32 | 8 | 48 | 2400 | 100 | Binomial(32) | 0.766 s | 3.14 s | 4.1 | 13.5 s | 58.6 s | non-finite or zero gradient |
| 32 | 8 | 48 | 2400 | 200 | Binomial(32) | 1.55 s | 6.59 s | 4.3 | 13.5 s | 59.1 s | non-finite or zero gradient |
| 32 | 8 | 48 | 2400 | 2000 | Binomial(32) | 15.3 s | 82.4 s | 5.4 | 13.5 s | 59.5 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 50 | Binomial(32) | 0.955 s | 3.52 s | 3.7 | 15.1 s | 61.3 s | ok |
| 64 | 8 | 96 | 1200 | 100 | Binomial(32) | 1.94 s | 7.78 s | 4.0 | 16.2 s | 65.1 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 200 | Binomial(32) | 3.81 s | 16.4 s | 4.3 | 16.6 s | 66.0 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 2000 | Binomial(32) | 38.3 s | 205 s | 5.4 | 16.3 s | 65.9 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 50 | Binomial(32) | 3.09 s | 11.3 s | 3.6 | 18.1 s | 65.7 s | ok |
| 128 | 8 | 192 | 600 | 100 | Binomial(32) | 6.2 s | 24.6 s | 4.0 | 18.0 s | 67.1 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 200 | Binomial(32) | 12.4 s | 51.5 s | 4.1 | 18.2 s | 65.9 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 2000 | Binomial(32) | 125 s | 638 s | 5.1 | 18.2 s | 65.9 s | non-finite or zero gradient |

### SPEEDY.f90-like configuration

The PrimitiveWet model in a configuration closer to SPEEDY.f90, at the resolutions of the PrimitiveWet resolution sweep with the default transform. As in SPEEDY.f90: prescribed seasonal climatologies of sea surface temperature (`SeasonalOceanClimatology`), land surface temperature (`SeasonalLandTemperature`) and soil moisture (`SeasonalSoilMoisture`); daily-mean insolation with a seasonal cycle on an eccentric orbit (`SolarZenithSeason`, `KeplerOrbit`); two-band shortwave radiation with diagnostic clouds and seasonal ozone (`TwoBandShortwave`); albedos of 0.07 for the ocean and 0.6 for sea ice, blended by sea-ice concentration (`OceanSeaIceAlbedo`), and a land albedo of bare soil and vegetation with a snow cover linear in snow depth up to 60 mm water equivalent (`LandSnowAlbedo`); a near-surface wind of 0.95 times the lowermost-layer wind (`ConstantWindSlowdown`) with 5 m/s gusts (`ConstantWindGust`) and constant roughness lengths (`ConstantSurfaceRoughness`); ∇⁸ hyperdiffusion with a 2.4-hour time scale at T32; a 40-minute time step at T32 with Robert–Williams filter. Without an equivalent of SPEEDY.f90's scheme in SpeedyWeather: Betts–Miller convection (SPEEDY.f90: mass flux), one-band longwave radiation (SPEEDY.f90: four bands), Richardson-number-dependent drag coefficients (SPEEDY.f90: constant coefficients with a stability correction), `BulkRichardsonDiffusion` vertical diffusion, thermodynamic sea ice (SPEEDY.f90: sea-ice climatology), a snow model (SPEEDY.f90: snow climatology) and the speed-limit drag. SpeedyWeather's σ levels (Frierson et al. 2006) instead of SPEEDY.f90's, with which SpeedyWeather's shortwave absorption moistens the stratosphere.

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | 2400 | 1026 | 10 | 1% | 6.91 MB | 227.7 s |
| PrimitiveWetModel | 43 | 8 | 64 | 1786 | 593 | 10 | 0% | 12.04 MB | 18.2 s |
| PrimitiveWetModel | 64 | 8 | 96 | 1200 | 222 | 10 | 1% | 27.30 MB | 19.0 s |
| PrimitiveWetModel | 86 | 8 | 128 | 893 | 100 | 10 | 1% | 50.66 MB | 19.9 s |
| PrimitiveWetModel | 128 | 8 | 192 | 600 | 35 | 10 | 1% | 125.13 MB | 21.5 s |
| PrimitiveWetModel | 171 | 8 | 256 | 449 | 15 | 10 | 2% | 199.54 MB | 197.1 s |
| PrimitiveWetModel | 256 | 8 | 384 | 300 | 4.2 | 10 | 2% | 507.11 MB | 30.7 s |
| PrimitiveWetModel | 86 | 16 | 128 | 893 | 66 | 10 | 1% | 75.02 MB | 193.7 s |
| PrimitiveWetModel | 128 | 16 | 192 | 600 | 21 | 10 | 1% | 177.81 MB | 31.1 s |
| PrimitiveWetModel | 171 | 16 | 256 | 449 | 9.8 | 10 | 4% | 291.52 MB | 199.5 s |
| PrimitiveWetModel | 256 | 16 | 384 | 300 | 2.6 | 10 | 3% | 709.97 MB | 43.4 s |
| PrimitiveWetModel | 86 | 24 | 128 | 893 | 44 | 10 | 1% | 99.43 MB | 214.8 s |
| PrimitiveWetModel | 128 | 24 | 192 | 600 | 15 | 10 | 2% | 230.55 MB | 58.2 s |
| PrimitiveWetModel | 171 | 24 | 256 | 449 | 6.4 | 10 | 1% | 383.59 MB | 218.9 s |
| PrimitiveWetModel | 256 | 24 | 384 | 300 | 1.8 | 10 | 2% | 912.97 MB | 60.8 s |

## Architecture: `reactant-nvidia-gpu`

Created for SpeedyWeather.jl v0.26.0-DEV on Wed, 02 Dec 2026 20:08:02.

### Machine details

```julia
julia> versioninfo()
Julia Version 1.12.2
Commit ca9b6662be4 (2025-11-20 16:25 UTC)
Build Info:
  Official https://julialang.org release
Platform Info:
  OS: Linux (x86_64-linux-gnu)
  CPU: 128 × AMD EPYC 9554 64-Core Processor
  WORD_SIZE: 64
  LLVM: libLLVM-18.1.7 (ORCJIT, znver4)
  GC: Built with stock GC
Threads: 1 default, 1 interactive, 1 GC (on 128 virtual cores)
Environment:
  LD_LIBRARY_PATH = /usr/local/lib:/usr/local/lib:
```

```julia
julia> CUDA.versioninfo()
CUDA toolchain: 
- runtime 13.4.0, artifact installation
- driver 580.126.9 for CUDA 13.5, forward-compatible
- compiler 13.5.37, artifact installation

CUDA libraries: 
- cuBLAS: 13.8.0
- cuSPARSE: 12.8.6
- cuSOLVER: 12.3.5
- cuFFT: 12.4.0
- cuRAND: 10.4.4
- CUPTI: 2026.3.1 (API 13.4.1)
- NVML: 13.0.0+580.126.9

Julia packages: 
- CUDACore: 6.4.1
- GPUArrays: 11.5.16
- GPUCompiler: 2.10.0
- KernelAbstractions: 0.9.48
- CUDA_Driver_jll: 13.5.0+0
- CUDA_Compiler_jll: 0.6.5+0
- CUDA_Runtime_jll: 0.25.0+3
- NVPTX_LLVM_Backend_jll: 23.1.2+2

Toolchain:
- Julia: 1.12.2
- LLVM: 18.1.7

1 device:
  0: NVIDIA H100 80GB HBM3 (sm_90, 18.786 GiB / 79.647 GiB available)
     compiles to sm_90a / PTX 9.4 (LLVM: sm_90a / PTX 9.2)
```

Reactant backend: `gpu` (via `Reactant.set_default_backend("gpu")`), 1 device(s): NVIDIA H100 80GB HBM3 (one used), Reactant v0.2.308, Reactant_jll v0.0.443+1.


Settings: 10 timed runs per configuration (`--repeats 10`), the PrimitiveWet resolution sweep 2× longer (`--length 2`).

### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 152567 | 10 | 13% | 1.13 MB | 30.1 s |
| ShallowWaterModel | 32 | 1 | false | 2400 | 142136 | 10 | 2% | 1.32 MB | 33.5 s |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 34267 | 10 | 2% | 5.32 MB | 197.9 s |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 31789 | 10 | 4% | 6.45 MB | 262.1 s |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 141188 | 10 | 17% | 1.32 MB | 2.5 s |
| ShallowWaterModel | 43 | 1 | 64 | 1786 | 99709 | 10 | 2% | 2.71 MB | 7.6 s |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 58615 | 10 | 2% | 7.77 MB | 8.0 s |
| ShallowWaterModel | 86 | 1 | 128 | 893 | 35452 | 10 | 3% | 17.11 MB | 8.5 s |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 14054 | 10 | 1% | 52.63 MB | 8.9 s |
| ShallowWaterModel | 171 | 1 | 256 | 449 | 5360 | 10 | 1% | 73.07 MB | 27.3 s |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 2359 | 10 | 3% | 228.34 MB | 14.5 s |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 32066 | 10 | 2% | 6.45 MB | 19.5 s |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1786 | 17300 | 10 | 1% | 11.28 MB | 39.7 s |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 8695 | 10 | 2% | 25.73 MB | 38.7 s |
| PrimitiveWetModel | 86 | 8 | 128 | default | 893 | 5620 | 10 | 3% | 47.97 MB | 40.1 s |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 2048 | 10 | 6% | 119.32 MB | 40.2 s |
| PrimitiveWetModel | 171 | 8 | 256 | default | 449 | 999 | 10 | 2% | 189.44 MB | 229.3 s |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 335 | 10 | 1% | 484.88 MB | 44.2 s |
| PrimitiveWetModel | 342 | 8 | 512 | default | 225 | 115 | 10 | 1% | 972.97 MB | 48.9 s |
| PrimitiveWetModel | 512 | 8 | 768 | default | 150 | 34 | 10 | 0% | 2.69 GB | 66.1 s |
| PrimitiveWetModel | 86 | 16 | 128 | default | 893 | 3062 | 10 | 5% | 72.33 MB | 238.3 s |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 1225 | 10 | 5% | 172.00 MB | 53.6 s |
| PrimitiveWetModel | 171 | 16 | 256 | default | 449 | 574 | 10 | 1% | 281.42 MB | 234.8 s |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 185 | 10 | 1% | 687.75 MB | 60.5 s |
| PrimitiveWetModel | 342 | 16 | 512 | default | 225 | 64 | 10 | 1% | 1.33 GB | 65.2 s |
| PrimitiveWetModel | 512 | 16 | 768 | default | 150 | 18 | 10 | 0% | 3.49 GB | 84.2 s |
| PrimitiveWetModel | 86 | 24 | 128 | default | 893 | 2173 | 10 | 3% | 96.74 MB | 266.7 s |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 817 | 10 | 2% | 224.74 MB | 80.4 s |
| PrimitiveWetModel | 171 | 24 | 256 | default | 449 | 364 | 10 | 2% | 373.49 MB | 265.7 s |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 117 | 10 | 1% | 890.74 MB | 89.5 s |
| PrimitiveWetModel | 342 | 24 | 512 | default | 225 | 40 | 10 | 1% | 1.69 GB | 99.7 s |
| PrimitiveWetModel | 512 | 24 | 768 | default | 150 | 11 | 10 | 0% | 4.28 GB | 123.2 s |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 20596 | 10 | 1% | 34.34 MB | 235.0 s |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1786 | 16207 | 10 | 1% | 93.01 MB | 22.6 s |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 7762 | 10 | 2% | 396.35 MB | 21.9 s |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 893 | 2937 | 10 | 2% | 1.18 GB | 27.1 s |
| PrimitiveWetModel | 128 | 8 | 192 | matrix | 600 | 673 | 10 | 2% | 5.49 GB | 24.0 s |
| PrimitiveWetModel | 171 | 8 | 256 | matrix | 449 | 157 | 10 | 3% | 16.83 GB | 24.0 s |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 893 | 1840 | 10 | 3% | 1.21 GB | 229.8 s |
| PrimitiveWetModel | 128 | 16 | 192 | matrix | 600 | 562 | 10 | 3% | 5.54 GB | 41.2 s |
| PrimitiveWetModel | 171 | 16 | 256 | matrix | 449 | 98 | 10 | 1% | 16.93 GB | 41.9 s |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 893 | 1350 | 10 | 4% | 1.23 GB | 261.2 s |
| PrimitiveWetModel | 128 | 24 | 192 | matrix | 600 | 483 | 10 | 2% | 5.60 GB | 70.5 s |
| PrimitiveWetModel | 171 | 24 | 256 | matrix | 449 | 79 | 10 | 1% | 17.03 GB | 74.3 s |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 31877 | 10 | 20% | 6.45 MB | 21.3 s |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 17503 | 10 | 2% | 12.75 MB | 298.4 s |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 6589 | 10 | 6% | 36.45 MB | 258.0 s |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 6028 | 10 | 8% | 61.30 MB | 256.9 s |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 8501 | 10 | 5% | 25.73 MB | 19.6 s |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 7787 | 10 | 4% | 40.91 MB | 264.7 s |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 9491 | 10 | 4% | 27.09 MB | 262.6 s |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 8591 | 10 | 5% | 37.37 MB | 261.4 s |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 41782 | 10 | 6% | 4.45 MB | 207.6 s |
| PrimitiveWetModel | 32 | 8 | 2400 | 31731 | 10 | 15% | 6.45 MB | 20.5 s |
| PrimitiveWetModel | 32 | 12 | 2400 | 21032 | 10 | 6% | 8.47 MB | 237.7 s |
| PrimitiveWetModel | 32 | 16 | 2400 | 11463 | 10 | 3% | 10.49 MB | 56.6 s |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 33796 | 10 | 14% | 5.32 MB | 18.0 s |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 42094 | 10 | 18% | 5.32 MB | 13.9 s |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 53220 | 10 | 21% | 5.32 MB | 12.3 s |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 31570 | 10 | 18% | 6.45 MB | 21.0 s |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 45918 | 10 | 28% | 6.45 MB | 10.4 s |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 39569 | 10 | 24% | 6.45 MB | 18.3 s |

### Individual dynamics functions


#### PrimitiveWetModel | Float32 | T32 L8 | OctahedralGaussianGrid | 48 Rings

| Function | Time | Memory | Allocations |
| --- | --- | --- | --- |
| pressure_gradient_flux! | 83.441 μs| 3.62 KiB| 25 |
| geopotential! | 99.210 μs| 4.25 KiB| 25 |
| vertical_integration! | 92.840 μs| 15.25 KiB| 99 |
| surface_pressure_tendency! | 88.830 μs| 5.89 KiB| 68 |
| vertical_velocity! | 95.140 μs| 4.09 KiB| 32 |
| linear_pressure_gradient! | 93.940 μs| 3.81 KiB| 41 |
| vertical_advection! | 97.180 μs| 4.12 KiB| 41 |
| vordiv_tendencies! | 104.470 μs| 8.91 KiB| 90 |
| temperature_tendency! | 102.730 μs| 6.22 KiB| 68 |
| humidity_tendency! | 99.831 μs| 6.22 KiB| 68 |
| bernoulli_potential! | 87.320 μs| 7.23 KiB| 79 |

### Primitive wet model, reverse mode (AD) with Reactant

Wallclock time of the time steps forward and of the reverse-mode gradient with respect to the initial state over the same time steps, minimum over up to 3 runs, compilation excluded. The loss is the squared norm of the vorticity after the time steps.

| truncation | L | Rings | Δt | Steps | Checkpointing | Forward | Gradient | Gradient/Forward | Compile forward | Compile gradient | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 32 | 8 | 48 | 2400 | 50 | Binomial(32) | 0.0133 s | 0.0957 s | 7.2 | 47.2 s | 383.6 s | non-finite or zero gradient |
| 32 | 8 | 48 | 2400 | 100 | Binomial(32) | 0.0229 s | 0.18 s | 7.8 | 22.2 s | 97.1 s | non-finite or zero gradient |
| 32 | 8 | 48 | 2400 | 200 | Binomial(32) | 0.0452 s | 0.354 s | 7.8 | 22.3 s | 96.7 s | non-finite or zero gradient |
| 32 | 8 | 48 | 2400 | 2000 | Binomial(32) | 0.418 s | 3.79 s | 9.1 | 21.8 s | 97.3 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 50 | Binomial(32) | 0.0196 s | 0.134 s | 6.8 | 22.9 s | 97.1 s | ok |
| 64 | 8 | 96 | 1200 | 100 | Binomial(32) | 0.0361 s | 0.261 s | 7.2 | 22.6 s | 96.6 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 200 | Binomial(32) | 0.07 s | 0.51 s | 7.3 | 22.8 s | 96.3 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 2000 | Binomial(32) | 0.678 s | 5.62 s | 8.3 | 23.2 s | 95.4 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 50 | Binomial(32) | 0.0426 s | 0.235 s | 5.5 | 24.3 s | 100.7 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 100 | Binomial(32) | 0.0803 s | 0.476 s | 5.9 | 24.4 s | 100.9 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 200 | Binomial(32) | 0.156 s | 0.95 s | 6.1 | 24.4 s | 101.0 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 2000 | Binomial(32) | 1.54 s | 10.8 s | 7.0 | 24.4 s | 101.0 s | non-finite or zero gradient |
| 256 | 8 | 384 | 300 | 50 | Binomial(32) | 0.128 s | 0.601 s | 4.7 | 51.5 s | 190.1 s | non-finite or zero gradient |
| 256 | 8 | 384 | 300 | 100 | Binomial(32) | 0.254 s | 1.26 s | 5.0 | 30.9 s | 107.1 s | non-finite or zero gradient |
| 256 | 8 | 384 | 300 | 200 | Binomial(32) | 0.503 s | 2.59 s | 5.1 | 30.7 s | 107.5 s | non-finite or zero gradient |
| 256 | 8 | 384 | 300 | 2000 | Binomial(32) | 5.01 s | 30.5 s | 6.1 | 30.9 s | 107.1 s | non-finite or zero gradient |

### SPEEDY.f90-like configuration

The PrimitiveWet model in a configuration closer to SPEEDY.f90, at the resolutions of the PrimitiveWet resolution sweep with the default transform. As in SPEEDY.f90: prescribed seasonal climatologies of sea surface temperature (`SeasonalOceanClimatology`), land surface temperature (`SeasonalLandTemperature`) and soil moisture (`SeasonalSoilMoisture`); daily-mean insolation with a seasonal cycle on an eccentric orbit (`SolarZenithSeason`, `KeplerOrbit`); two-band shortwave radiation with diagnostic clouds and seasonal ozone (`TwoBandShortwave`); albedos of 0.07 for the ocean and 0.6 for sea ice, blended by sea-ice concentration (`OceanSeaIceAlbedo`), and a land albedo of bare soil and vegetation with a snow cover linear in snow depth up to 60 mm water equivalent (`LandSnowAlbedo`); a near-surface wind of 0.95 times the lowermost-layer wind (`ConstantWindSlowdown`) with 5 m/s gusts (`ConstantWindGust`) and constant roughness lengths (`ConstantSurfaceRoughness`); ∇⁸ hyperdiffusion with a 2.4-hour time scale at T32; a 40-minute time step at T32 with Robert–Williams filter. Without an equivalent of SPEEDY.f90's scheme in SpeedyWeather: Betts–Miller convection (SPEEDY.f90: mass flux), one-band longwave radiation (SPEEDY.f90: four bands), Richardson-number-dependent drag coefficients (SPEEDY.f90: constant coefficients with a stability correction), `BulkRichardsonDiffusion` vertical diffusion, thermodynamic sea ice (SPEEDY.f90: sea-ice climatology), a snow model (SPEEDY.f90: snow climatology) and the speed-limit drag. SpeedyWeather's σ levels (Frierson et al. 2006) instead of SPEEDY.f90's, with which SpeedyWeather's shortwave absorption moistens the stratosphere.

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | 2400 | 30726 | 10 | 5% | 6.91 MB | 235.2 s |
| PrimitiveWetModel | 43 | 8 | 64 | 1786 | 16897 | 10 | 23% | 12.04 MB | 28.1 s |
| PrimitiveWetModel | 64 | 8 | 96 | 1200 | 8263 | 10 | 4% | 27.30 MB | 26.7 s |
| PrimitiveWetModel | 86 | 8 | 128 | 893 | 5338 | 10 | 46% | 50.66 MB | 26.7 s |
| PrimitiveWetModel | 128 | 8 | 192 | 600 | 1996 | 10 | 32% | 125.13 MB | 29.0 s |
| PrimitiveWetModel | 171 | 8 | 256 | 449 | 980 | 10 | 7% | 199.54 MB | 202.8 s |
| PrimitiveWetModel | 256 | 8 | 384 | 300 | 334 | 10 | 4% | 507.11 MB | 33.2 s |
| PrimitiveWetModel | 342 | 8 | 512 | 225 | 119 | 10 | 2% | 1.01 GB | 38.1 s |
| PrimitiveWetModel | 512 | 8 | 768 | 150 | 33 | 10 | 1% | 2.78 GB | 54.0 s |
| PrimitiveWetModel | 86 | 16 | 128 | 893 | 3011 | 10 | 18% | 75.02 MB | 207.9 s |
| PrimitiveWetModel | 128 | 16 | 192 | 600 | 1200 | 10 | 17% | 177.81 MB | 44.9 s |
| PrimitiveWetModel | 171 | 16 | 256 | 449 | 570 | 10 | 6% | 291.52 MB | 209.0 s |
| PrimitiveWetModel | 256 | 16 | 384 | 300 | 184 | 10 | 2% | 709.97 MB | 49.4 s |
| PrimitiveWetModel | 342 | 16 | 512 | 225 | 64 | 10 | 1% | 1.37 GB | 56.1 s |
| PrimitiveWetModel | 512 | 16 | 768 | 150 | 18 | 10 | 1% | 3.57 GB | 75.0 s |
| PrimitiveWetModel | 86 | 24 | 128 | 893 | 2124 | 10 | 21% | 99.43 MB | 236.3 s |
| PrimitiveWetModel | 128 | 24 | 192 | 600 | 801 | 10 | 5% | 230.55 MB | 73.0 s |
| PrimitiveWetModel | 171 | 24 | 256 | 449 | 358 | 10 | 3% | 383.59 MB | 241.4 s |
| PrimitiveWetModel | 256 | 24 | 384 | 300 | 117 | 10 | 3% | 912.97 MB | 81.6 s |
| PrimitiveWetModel | 342 | 24 | 512 | 225 | 40 | 10 | 1% | 1.73 GB | 89.4 s |
| PrimitiveWetModel | 512 | 24 | 768 | 150 | 11 | 10 | 1% | 4.37 GB | 111.9 s |

