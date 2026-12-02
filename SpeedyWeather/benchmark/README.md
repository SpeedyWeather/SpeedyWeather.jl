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
julia --project=. manual_benchmarking.jl --debug               # quick regression check, not stored: PrimitiveWet LT+FFT at L8: T32, T43, T64, T86, T128; L16: T32, T128
julia regression/regression.jl check                           # debug mode on main, latest release and latest benchmarked revision
```

Options and flags, in any order (`manual_benchmarking.jl --help` lists them): `--length X`, e.g. `manual_benchmarking.jl gpu --length 10`, multiplies the number of time steps of the timed runs of the PrimitiveWet resolution sweep (the overview below) for more robust timings; the other suites are not affected. `--repeats N` times every configuration exactly N times instead of up to 5 times within 30 s. `--suites benchmark201,benchmark900` restricts the run to specific suites (default: all); a partial run replaces that architecture's stored results with just the suites it ran. `--reverse` (Reactant only, e.g. `manual_benchmarking.jl reactant-nvidia-gpu --reverse`) additionally runs the reverse-mode benchmarks, which take hours. `--hi-res` (GPU and TPU only) adds T342 and T512 to the PrimitiveWet resolution sweep. `--SPEEDY` additionally runs the PrimitiveWet model over the resolutions of the resolution sweep in a configuration closer to SPEEDY.f90 (seasonal prescribed climatologies of sea surface temperature, land surface temperature and soil moisture, daily-mean insolation, SPEEDY.f90's albedos, constant surface roughness, wind slowdown and gusts).

Each run replaces its own architecture's section in this `README.md` (including suites added by flags in an earlier run); results for other architectures are preserved via `benchmark_results.json`.

A pull request labelled `benchmark-performance` is benchmarked against main with the same debug mode on every push, and the comparison is posted as a comment.

## Overview: PrimitiveWet resolution across architectures

Simulated years per wallclock day (SYPD) for the `PrimitiveWetModel` resolution sweep, one column per architecture. Each (T, L) configuration is reported for both the standard Legendre transform and fast Fourier transform (LT+FFT) and the single matrix transform (MT). Empty cells mean the architecture has not yet been benchmarked or that suite was skipped. Comparison figures across architectures are available on the documentation's `Benchmarks` page.

| T | L | Transform | cpu-arm | cpu-x86 | gpu-nvidia | gpu-amd | reactant-cpu | reactant-nvidia-gpu |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 32 | 8 | LT+FFT | 1118 | 796 | 7617 | 3763 | 1210 | 32373 |
| 32 | 8 | MT | 774 | 841 | 7638 | 3696 | 1203 | 20622 |
| 43 | 8 | LT+FFT | 487 | 343 | 5741 | 2149 | 584 | 17347 |
| 43 | 8 | MT | 265 | 306 | 5674 | 2830 | 464 | 16167 |
| 64 | 8 | LT+FFT | 129 | 100 | 3279 | 828 | 195 | 8723 |
| 64 | 8 | MT | 50 | 65 | 3277 | 826 | 120 | 7749 |
| 86 | 8 | LT+FFT | 51 | 40 | 1265 | 246 | 87 | 5635 |
| 86 | 8 | MT | 14 | 21 | 1272 | 245 | 39 | 2927 |
| 86 | 16 | LT+FFT | 29 | 21 | 798 | 202 | 52 | 3061 |
| 86 | 16 | MT | 8.0 | 12 | 799 | 150 | 25 | 1831 |
| 86 | 24 | LT+FFT | 18 | 14 | 696 | 196 | 27 | 2183 |
| 86 | 24 | MT | 5.9 | 9.0 | 696 | 108 | 16 | 1352 |
| 128 | 8 | LT+FFT | 14 | 11 | 436 | 86 | 29 | 2035 |
| 128 | 8 | MT | — | — | 240 | 39 | — | 676 |
| 128 | 16 | LT+FFT | 8.0 | 5.5 | 379 | 80 | 15 | 1224 |
| 128 | 16 | MT | — | — | 146 | 23 | — | 567 |
| 128 | 24 | LT+FFT | 5.2 | 3.6 | 333 | 76 | 7.7 | 815 |
| 128 | 24 | MT | — | — | 128 | 17 | — | 485 |
| 171 | 8 | LT+FFT | 5.4 | 4.1 | 227 | 44 | 10 | 1000 |
| 171 | 8 | MT | — | — | 54 | — | — | 156 |
| 171 | 16 | LT+FFT | 3.0 | 2.1 | 193 | 41 | 5.5 | 576 |
| 171 | 16 | MT | — | — | 36 | — | — | 98 |
| 171 | 24 | LT+FFT | 1.9 | 1.4 | 169 | 38 | 2.7 | 363 |
| 171 | 24 | MT | — | — | 32 | — | — | 78 |
| 256 | 8 | LT+FFT | 1.4 | 1.0 | 90 | 16 | 2.6 | 335 |
| 256 | 16 | LT+FFT | 0.8 | 0.5 | 75 | 13 | 1.5 | 185 |
| 256 | 24 | LT+FFT | 0.5 | 0.3 | 65 | 11 | 0.8 | 116 |
| 342 | 8 | LT+FFT | — | — | 45 | — | — | 115 |
| 342 | 16 | LT+FFT | — | — | 37 | — | — | 65 |
| 342 | 24 | LT+FFT | — | — | 32 | — | — | 40 |
| 512 | 8 | LT+FFT | — | — | 17 | — | — | 34 |
| 512 | 16 | LT+FFT | — | — | 13 | — | — | 18 |
| 512 | 24 | LT+FFT | — | — | 11 | — | — | 11 |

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

Created for SpeedyWeather.jl v0.24.0-DEV on Mon, 09 Nov 2026 12:50:51.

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


Settings: 10 timed runs per configuration (`--repeats 10`), the PrimitiveWet resolution sweep 2× longer (`--length 2`).

### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 25968 | 10 | 1% | 725.97 KB |
| ShallowWaterModel | 32 | 1 | false | 2400 | 18232 | 10 | 6% | 908.33 KB |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 1245 | 10 | 1% | 4.97 MB |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 803 | 10 | 1% | 6.08 MB |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 18634 | 10 | 1% | 908.33 KB |
| ShallowWaterModel | 43 | 1 | 64 | 1800 | 7847 | 10 | 4% | 1.59 MB |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 2095 | 10 | 2% | 3.57 MB |
| ShallowWaterModel | 86 | 1 | 128 | 900 | 866 | 10 | 0% | 6.49 MB |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 225 | 10 | 1% | 15.36 MB |
| ShallowWaterModel | 171 | 1 | 256 | 450 | 83 | 10 | 1% | 29.00 MB |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 17 | 10 | 2% | 73.09 MB |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 796 | 10 | 0% | 6.08 MB |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1800 | 343 | 10 | 0% | 10.24 MB |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 100 | 10 | 0% | 21.74 MB |
| PrimitiveWetModel | 86 | 8 | 128 | default | 900 | 40 | 10 | 1% | 37.77 MB |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 11 | 10 | 0% | 83.07 MB |
| PrimitiveWetModel | 171 | 8 | 256 | default | 450 | 4.1 | 10 | 0% | 147.25 MB |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 1.0 | 10 | 1% | 334.04 MB |
| PrimitiveWetModel | 86 | 16 | 128 | default | 900 | 21 | 10 | 1% | 63.11 MB |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 5.5 | 10 | 0% | 138.00 MB |
| PrimitiveWetModel | 171 | 16 | 256 | default | 450 | 2.1 | 10 | 1% | 243.28 MB |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 0.5 | 10 | 3% | 546.12 MB |
| PrimitiveWetModel | 86 | 24 | 128 | default | 900 | 14 | 10 | 1% | 88.49 MB |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 3.6 | 10 | 2% | 192.99 MB |
| PrimitiveWetModel | 171 | 24 | 256 | default | 450 | 1.4 | 10 | 1% | 339.40 MB |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 0.3 | 10 | 1% | 758.33 MB |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 841 | 10 | 2% | 34.52 MB |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1800 | 306 | 10 | 2% | 93.38 MB |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 65 | 10 | 4% | 397.23 MB |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 900 | 21 | 10 | 4% | 1.18 GB |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 900 | 12 | 10 | 4% | 1.21 GB |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 900 | 9.0 | 10 | 5% | 1.23 GB |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 802 | 10 | 1% | 6.08 MB |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 668 | 10 | 1% | 11.62 MB |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 67 | 10 | 0% | 32.24 MB |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 40 | 10 | 1% | 54.20 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 102 | 10 | 0% | 21.74 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 56 | 10 | 2% | 34.42 MB |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 450 | 10 | 1% | 25.20 MB |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 65 | 10 | 1% | 31.49 MB |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 1162 | 10 | 2% | 4.01 MB |
| PrimitiveWetModel | 32 | 8 | 2400 | 801 | 10 | 0% | 6.08 MB |
| PrimitiveWetModel | 32 | 12 | 2400 | 580 | 10 | 1% | 8.15 MB |
| PrimitiveWetModel | 32 | 16 | 2400 | 457 | 10 | 1% | 10.23 MB |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 1232 | 10 | 1% | 4.97 MB |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 2236 | 10 | 2% | 4.97 MB |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 1410 | 10 | 2% | 4.97 MB |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 801 | 10 | 0% | 6.08 MB |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 1719 | 10 | 1% | 6.08 MB |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 957 | 10 | 1% | 6.08 MB |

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

## Architecture: `gpu-nvidia`

Created for SpeedyWeather.jl v0.26.0-DEV on Tue, 01 Dec 2026 18:54:21.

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
  0: NVIDIA H100 80GB HBM3 (sm_90, 75.626 GiB / 79.647 GiB available)
     compiles to sm_90a / PTX 9.4 (LLVM: sm_90a / PTX 9.2)
```


Settings: 10 timed runs per configuration (`--repeats 10`), the PrimitiveWet resolution sweep 2× longer (`--length 2`).

### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 21733 | 10 | 1% | 217.10 KB |
| ShallowWaterModel | 32 | 1 | false | 2400 | 16432 | 10 | 3% | 221.47 KB |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 10541 | 10 | 9% | 377.26 KB |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 7325 | 10 | 4% | 388.51 KB |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 16309 | 10 | 1% | 221.47 KB |
| ShallowWaterModel | 43 | 1 | 64 | 1800 | 12067 | 10 | 1% | 365.34 KB |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 4667 | 10 | 0% | 775.97 KB |
| ShallowWaterModel | 86 | 1 | 128 | 900 | 1655 | 10 | 0% | 1.35 MB |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 298 | 10 | 0% | 3.45 MB |
| ShallowWaterModel | 171 | 1 | 256 | 450 | 155 | 10 | 0% | 5.89 MB |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 63 | 10 | 0% | 12.75 MB |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 7617 | 10 | 1% | 388.51 KB |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1800 | 5741 | 10 | 2% | 632.73 KB |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 3279 | 10 | 0% | 1.33 MB |
| PrimitiveWetModel | 86 | 8 | 128 | default | 900 | 1265 | 10 | 1% | 2.31 MB |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 436 | 10 | 0% | 5.61 MB |
| PrimitiveWetModel | 171 | 8 | 256 | default | 450 | 227 | 10 | 0% | 9.69 MB |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 90 | 10 | 0% | 21.17 MB |
| PrimitiveWetModel | 342 | 8 | 512 | default | 225 | 45 | 10 | 0% | 37.12 MB |
| PrimitiveWetModel | 512 | 8 | 768 | default | 150 | 17 | 10 | 0% | 82.37 MB |
| PrimitiveWetModel | 86 | 16 | 128 | default | 900 | 798 | 10 | 0% | 3.35 MB |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 379 | 10 | 0% | 7.97 MB |
| PrimitiveWetModel | 171 | 16 | 256 | default | 450 | 193 | 10 | 0% | 13.88 MB |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 75 | 10 | 0% | 30.61 MB |
| PrimitiveWetModel | 342 | 16 | 512 | default | 225 | 37 | 10 | 0% | 53.89 MB |
| PrimitiveWetModel | 512 | 16 | 768 | default | 150 | 13 | 10 | 0% | 120.12 MB |
| PrimitiveWetModel | 86 | 24 | 128 | default | 900 | 696 | 10 | 0% | 4.40 MB |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 333 | 10 | 0% | 10.33 MB |
| PrimitiveWetModel | 171 | 24 | 256 | default | 450 | 169 | 10 | 0% | 18.07 MB |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 65 | 10 | 0% | 40.05 MB |
| PrimitiveWetModel | 342 | 24 | 512 | default | 225 | 32 | 10 | 0% | 70.67 MB |
| PrimitiveWetModel | 512 | 24 | 768 | default | 150 | 11 | 10 | 0% | 157.87 MB |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 7638 | 10 | 2% | 388.51 KB |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1800 | 5674 | 10 | 3% | 632.73 KB |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 3277 | 10 | 0% | 1.33 MB |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 900 | 1272 | 10 | 1% | 2.31 MB |
| PrimitiveWetModel | 128 | 8 | 192 | matrix | 600 | 240 | 10 | 0% | 5.09 MB |
| PrimitiveWetModel | 171 | 8 | 256 | matrix | 450 | 54 | 10 | 0% | 8.99 MB |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 900 | 799 | 10 | 0% | 3.35 MB |
| PrimitiveWetModel | 128 | 16 | 192 | matrix | 600 | 146 | 10 | 0% | 7.45 MB |
| PrimitiveWetModel | 171 | 16 | 256 | matrix | 450 | 36 | 10 | 1% | 13.19 MB |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 900 | 696 | 10 | 0% | 4.40 MB |
| PrimitiveWetModel | 128 | 24 | 192 | matrix | 600 | 128 | 10 | 0% | 9.81 MB |
| PrimitiveWetModel | 171 | 24 | 256 | matrix | 450 | 32 | 10 | 0% | 17.38 MB |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 8060 | 10 | 6% | 388.51 KB |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 7794 | 10 | 8% | 389.92 KB |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 2477 | 10 | 0% | 1.33 MB |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 1685 | 10 | 0% | 2.29 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 3252 | 10 | 0% | 1.33 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 2464 | 10 | 0% | 2.29 MB |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 2962 | 10 | 1% | 2.29 MB |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 2712 | 10 | 1% | 2.29 MB |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 7611 | 10 | 4% | 314.78 KB |
| PrimitiveWetModel | 32 | 8 | 2400 | 8109 | 10 | 8% | 388.51 KB |
| PrimitiveWetModel | 32 | 12 | 2400 | 7922 | 10 | 9% | 462.24 KB |
| PrimitiveWetModel | 32 | 16 | 2400 | 8081 | 10 | 1% | 535.96 KB |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 10942 | 10 | 1% | 377.26 KB |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 13813 | 10 | 1% | 377.26 KB |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 15467 | 10 | 1% | 377.26 KB |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 8110 | 10 | 2% | 388.51 KB |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 11591 | 10 | 1% | 388.51 KB |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 10736 | 10 | 1% | 388.51 KB |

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

## Architecture: `gpu-amd`

Created for SpeedyWeather.jl v0.22.1 on Tue, 29 Sep 2026 16:46:03.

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
Threads: 1 default, 1 interactive, 1 GC (on 128 virtual cores)
Environment:
  LD_LIBRARY_PATH = /opt/cray/pe/papi/7.2.0.1/lib64:/opt/cray/libfabric/1.22.0/lib64
  JULIA_DEPOT_PATH = /projappl/project_462000008/decristoforo/.julia:
```

```julia
julia> AMDGPU.versioninfo()
AMDGPU versioninfo
(AMDGPU.versioninfo() failed: ErrorException("could not load symbol \"hiptensorGetVersion\":\n/opt/rocm-6.3.4/lib/libhiptensor.so: undefined symbol: hiptensorGetVersion"))
```


### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 9483 | 436.34 KB |
| ShallowWaterModel | 32 | 1 | false | 2400 | 7389 | 440.48 KB |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 4148 | 590.11 KB |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 3790 | 596.78 KB |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 8214 | 440.48 KB |
| ShallowWaterModel | 43 | 1 | 64 | 1800 | 4029 | 753.06 KB |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 1038 | 1.64 MB |
| ShallowWaterModel | 86 | 1 | 128 | 900 | 84 | 3.26 MB |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 37 | 6.98 MB |
| ShallowWaterModel | 171 | 1 | 256 | 450 | 20 | 12.12 MB |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 9.0 | 26.62 MB |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 3763 | 596.78 KB |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1800 | 2149 | 1.01 MB |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 828 | 2.19 MB |
| PrimitiveWetModel | 86 | 8 | 128 | default | 900 | 246 | 4.35 MB |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 86 | 9.30 MB |
| PrimitiveWetModel | 171 | 8 | 256 | default | 450 | 44 | 16.12 MB |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 16 | 35.35 MB |
| PrimitiveWetModel | 86 | 16 | 128 | default | 900 | 202 | 5.40 MB |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 80 | 11.66 MB |
| PrimitiveWetModel | 171 | 16 | 256 | default | 450 | 41 | 20.31 MB |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 13 | 44.79 MB |
| PrimitiveWetModel | 86 | 24 | 128 | default | 900 | 196 | 6.45 MB |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 76 | 14.02 MB |
| PrimitiveWetModel | 171 | 24 | 256 | default | 450 | 38 | 24.50 MB |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 11 | 54.22 MB |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 3696 | 596.78 KB |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1800 | 2830 | 1.01 MB |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 826 | 2.19 MB |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 900 | 245 | 3.83 MB |
| PrimitiveWetModel | 128 | 8 | 192 | matrix | 600 | 39 | 8.52 MB |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 900 | 150 | 4.88 MB |
| PrimitiveWetModel | 128 | 16 | 192 | matrix | 600 | 23 | 10.87 MB |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 900 | 108 | 5.93 MB |
| PrimitiveWetModel | 128 | 24 | 192 | matrix | 600 | 17 | 13.23 MB |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 3701 | 596.78 KB |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 3101 | 597.37 KB |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 515 | 2.28 MB |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 325 | 3.97 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 826 | 2.19 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 509 | 3.80 MB |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 742 | 3.72 MB |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 566 | 3.77 MB |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 3890 | 523.05 KB |
| PrimitiveWetModel | 32 | 8 | 2400 | 3935 | 596.78 KB |
| PrimitiveWetModel | 32 | 12 | 2400 | 3801 | 670.51 KB |
| PrimitiveWetModel | 32 | 16 | 2400 | 3653 | 744.24 KB |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 4635 | 590.11 KB |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 5238 | 590.11 KB |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 8782 | 590.11 KB |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 3830 | 596.78 KB |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 4740 | 596.78 KB |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 7114 | 596.78 KB |

### Individual dynamics functions


#### PrimitiveWetModel | Float32 | T31 L8 | OctahedralGaussianGrid | 48 Rings

| Function | Time | Memory | Allocations |
| --- | --- | --- | --- |
| pressure_gradient_flux! | 127.728 μs| 19.23 KiB| 421 |
| linear_virtual_temperature! | 26.051 μs| 3.64 KiB| 66 |
| geopotential! | 38.305 μs| 5.06 KiB| 129 |
| vertical_integration! | 55.427 μs| 9.19 KiB| 188 |
| surface_pressure_tendency! | N/A| N/A| N/A |
| vertical_velocity! | 48.564 μs| 10.22 KiB| 211 |
| linear_pressure_gradient! | 25.540 μs| 3.27 KiB| 66 |
| vertical_advection! | 52.752 μs| 13.06 KiB| 224 |
| vordiv_tendencies! | N/A| N/A| N/A |
| temperature_tendency! | N/A| N/A| N/A |
| humidity_tendency! | N/A| N/A| N/A |
| bernoulli_potential! | N/A| N/A| N/A |

## Architecture: `reactant-cpu`

Created for SpeedyWeather.jl v0.24.0-DEV on Mon, 09 Nov 2026 16:38:37.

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

Reactant backend: `cpu` (via `Reactant.set_default_backend("cpu")`), 1 device(s): cpu (one used), Reactant v0.2.307, Reactant_jll v0.0.442+0.


Settings: 10 timed runs per configuration (`--repeats 10`), the PrimitiveWet resolution sweep 2× longer (`--length 2`).

### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 12873 | 10 | 1% | 1.81 MB | 28.0 s |
| ShallowWaterModel | 32 | 1 | false | 2400 | 11636 | 10 | 5% | 2.00 MB | 38.1 s |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 1776 | 10 | 5% | 5.77 MB | 176.1 s |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 1201 | 10 | 4% | 6.88 MB | 213.1 s |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 11771 | 10 | 6% | 2.00 MB | 1.8 s |
| ShallowWaterModel | 43 | 1 | 64 | 1786 | 4413 | 10 | 3% | 4.28 MB | 8.3 s |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 1173 | 10 | 6% | 12.85 MB | 6.9 s |
| ShallowWaterModel | 86 | 1 | 128 | 893 | 529 | 10 | 5% | 29.04 MB | 7.3 s |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 105 | 10 | 1% | 91.85 MB | 9.2 s |
| ShallowWaterModel | 171 | 1 | 256 | 449 | 60 | 10 | 2% | 211.92 MB | 9.9 s |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 9.7 | 10 | 1% | 693.70 MB | 11.0 s |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 1210 | 10 | 3% | 6.88 MB | 10.5 s |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1786 | 584 | 10 | 2% | 12.43 MB | 33.5 s |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 195 | 10 | 7% | 29.94 MB | 27.5 s |
| PrimitiveWetModel | 86 | 8 | 128 | default | 893 | 87 | 10 | 2% | 58.40 MB | 28.2 s |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 29 | 10 | 1% | 155.32 MB | 27.6 s |
| PrimitiveWetModel | 171 | 8 | 256 | default | 449 | 10 | 10 | 3% | 322.67 MB | 28.7 s |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 2.6 | 10 | 6% | 937.89 MB | 30.6 s |
| PrimitiveWetModel | 86 | 16 | 128 | default | 893 | 52 | 10 | 4% | 81.57 MB | 187.2 s |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 15 | 10 | 6% | 205.42 MB | 32.2 s |
| PrimitiveWetModel | 171 | 16 | 256 | default | 449 | 5.5 | 10 | 2% | 410.16 MB | 33.1 s |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 1.5 | 10 | 11% | 1.13 GB | 35.7 s |
| PrimitiveWetModel | 86 | 24 | 128 | default | 893 | 27 | 10 | 4% | 104.78 MB | 255.8 s |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 7.7 | 10 | 5% | 255.58 MB | 61.3 s |
| PrimitiveWetModel | 171 | 24 | 256 | default | 449 | 2.7 | 10 | 3% | 497.74 MB | 62.8 s |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 0.8 | 10 | 3% | 1.32 GB | 66.0 s |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 1203 | 10 | 2% | 34.08 MB | 195.1 s |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1786 | 464 | 10 | 1% | 92.59 MB | 12.4 s |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 120 | 10 | 1% | 395.47 MB | 12.9 s |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 893 | 39 | 10 | 2% | 1.18 GB | 13.9 s |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 893 | 25 | 10 | 10% | 1.20 GB | 176.0 s |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 893 | 16 | 10 | 2% | 1.23 GB | 204.1 s |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 1188 | 10 | 3% | 6.88 MB | 8.6 s |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 823 | 10 | 2% | 13.61 MB | 279.1 s |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 110 | 10 | 2% | 39.66 MB | 218.3 s |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 92 | 10 | 3% | 67.05 MB | 238.2 s |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 193 | 10 | 2% | 29.94 MB | 9.4 s |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 127 | 10 | 1% | 48.31 MB | 217.5 s |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 126 | 10 | 10% | 30.27 MB | 215.4 s |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 68 | 10 | 3% | 44.41 MB | 236.2 s |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 2440 | 10 | 6% | 4.97 MB | 171.8 s |
| PrimitiveWetModel | 32 | 8 | 2400 | 1312 | 10 | 10% | 6.88 MB | 8.4 s |
| PrimitiveWetModel | 32 | 12 | 2400 | 1015 | 10 | 7% | 8.79 MB | 177.6 s |
| PrimitiveWetModel | 32 | 16 | 2400 | 700 | 10 | 4% | 10.71 MB | 36.7 s |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 1851 | 10 | 6% | 5.77 MB | 6.1 s |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 2142 | 10 | 3% | 5.77 MB | 5.5 s |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 2480 | 10 | 7% | 5.77 MB | 7.9 s |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 1218 | 10 | 2% | 6.88 MB | 11.0 s |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 1734 | 10 | 4% | 6.88 MB | 6.1 s |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 1553 | 10 | 3% | 6.88 MB | 10.6 s |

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

### Primitive wet model, reverse mode (AD) with Reactant

Wallclock time of the time steps forward and of the reverse-mode gradient with respect to the initial state over the same time steps, minimum over up to 3 runs, compilation excluded. The loss is the squared norm of the vorticity after the time steps.

| truncation | L | Rings | Δt | Steps | Checkpointing | Forward | Gradient | Gradient/Forward | Compile forward | Compile gradient | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 32 | 8 | 48 | 2400 | 50 | Binomial(32) | 0.278 s | 1.24 s | 4.5 | 34.1 s | 297.1 s | ok |
| 32 | 8 | 48 | 2400 | 100 | Binomial(32) | 0.557 s | 2.69 s | 4.8 | 11.8 s | 46.1 s | ok |
| 32 | 8 | 48 | 2400 | 200 | Binomial(32) | 1.04 s | 5.62 s | 5.4 | 9.5 s | 33.8 s | ok |
| 32 | 8 | 48 | 2400 | 2000 | Binomial(32) | 11.1 s | 68.2 s | 6.1 | 9.6 s | 33.7 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 50 | Binomial(32) | 0.878 s | 3.81 s | 4.3 | 13.6 s | 46.8 s | ok |
| 64 | 8 | 96 | 1200 | 100 | Binomial(32) | 1.74 s | 8.28 s | 4.8 | 14.0 s | 48.2 s | ok |
| 64 | 8 | 96 | 1200 | 200 | Binomial(32) | 3.48 s | 17 s | 4.9 | 13.8 s | 48.8 s | ok |
| 64 | 8 | 96 | 1200 | 2000 | Binomial(32) | 34.8 s | 206 s | 5.9 | 10.7 s | 35.8 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 50 | Binomial(32) | 2.94 s | 13.8 s | 4.7 | 11.6 s | 35.3 s | ok |
| 128 | 8 | 192 | 600 | 100 | Binomial(32) | 5.83 s | 29.5 s | 5.1 | 15.1 s | 47.5 s | ok |
| 128 | 8 | 192 | 600 | 200 | Binomial(32) | 11.6 s | 61.8 s | 5.3 | 15.2 s | 47.9 s | ok |
| 128 | 8 | 192 | 600 | 2000 | Binomial(32) | 117 s | 744 s | 6.4 | 15.2 s | 49.0 s | non-finite or zero gradient |

### SPEEDY.f90-like configuration

The PrimitiveWet model in a configuration closer to SPEEDY.f90, at the resolutions of the PrimitiveWet resolution sweep with the default transform: seasonal prescribed climatologies of sea surface temperature (`SeasonalOceanClimatology`), land surface temperature (`SeasonalLandTemperature`) and soil moisture (`SeasonalSoilMoisture`) instead of the slab ocean and the land bucket model, constant surface roughness lengths over land and ocean (`ConstantSurfaceRoughness`) instead of the learned ones, and SPEEDY.f90's near-surface wind of 0.95 times the lowermost-layer wind (`ConstantWindSlowdown`) with 5 m/s gusts (`ConstantWindGust`) instead of the learned wind slowdown and Beljaars gusts; sea ice stays thermodynamic, driven by the prescribed sea surface temperature.

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | 2400 | 1228 | 10 | 4% | 7.40 MB | 217.0 s |
| PrimitiveWetModel | 43 | 8 | 64 | 1786 | 591 | 10 | 3% | 13.29 MB | 17.7 s |
| PrimitiveWetModel | 64 | 8 | 96 | 1200 | 205 | 10 | 4% | 31.73 MB | 14.8 s |
| PrimitiveWetModel | 86 | 8 | 128 | 893 | 86 | 10 | 5% | 61.47 MB | 15.9 s |
| PrimitiveWetModel | 128 | 8 | 192 | 600 | 28 | 10 | 5% | 161.93 MB | 16.4 s |
| PrimitiveWetModel | 171 | 8 | 256 | 449 | 9.7 | 10 | 4% | 334.17 MB | 20.6 s |
| PrimitiveWetModel | 256 | 8 | 384 | 300 | 2.5 | 10 | 4% | 963.21 MB | 19.4 s |
| PrimitiveWetModel | 86 | 16 | 128 | 893 | 49 | 10 | 6% | 84.63 MB | 165.4 s |
| PrimitiveWetModel | 128 | 16 | 192 | 600 | 15 | 10 | 7% | 212.03 MB | 22.7 s |
| PrimitiveWetModel | 171 | 16 | 256 | 449 | 5.4 | 10 | 3% | 421.66 MB | 23.6 s |
| PrimitiveWetModel | 256 | 16 | 384 | 300 | 1.4 | 10 | 4% | 1.16 GB | 26.6 s |
| PrimitiveWetModel | 86 | 24 | 128 | 893 | 26 | 10 | 4% | 107.85 MB | 231.9 s |
| PrimitiveWetModel | 128 | 24 | 192 | 600 | 7.6 | 10 | 3% | 262.19 MB | 70.1 s |
| PrimitiveWetModel | 171 | 24 | 256 | 449 | 2.6 | 10 | 2% | 509.25 MB | 67.9 s |
| PrimitiveWetModel | 256 | 24 | 384 | 300 | 0.8 | 10 | 11% | 1.35 GB | 69.4 s |

## Architecture: `reactant-nvidia-gpu`

Created for SpeedyWeather.jl v0.26.0-DEV on Tue, 01 Dec 2026 19:01:22.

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
  0: NVIDIA H100 80GB HBM3 (sm_90, 18.796 GiB / 79.647 GiB available)
     compiles to sm_90a / PTX 9.4 (LLVM: sm_90a / PTX 9.2)
```

Reactant backend: `gpu` (via `Reactant.set_default_backend("gpu")`), 1 device(s): NVIDIA H100 80GB HBM3 (one used), Reactant v0.2.308, Reactant_jll v0.0.443+1.


Settings: 10 timed runs per configuration (`--repeats 10`), the PrimitiveWet resolution sweep 2× longer (`--length 2`).

### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 156014 | 10 | 15% | 1.13 MB | 30.7 s |
| ShallowWaterModel | 32 | 1 | false | 2400 | 145548 | 10 | 3% | 1.32 MB | 33.4 s |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 34729 | 10 | 2% | 5.32 MB | 197.0 s |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 32077 | 10 | 3% | 6.45 MB | 260.2 s |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 144798 | 10 | 17% | 1.32 MB | 1.9 s |
| ShallowWaterModel | 43 | 1 | 64 | 1786 | 101272 | 10 | 3% | 2.71 MB | 7.9 s |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 59286 | 10 | 2% | 7.77 MB | 8.4 s |
| ShallowWaterModel | 86 | 1 | 128 | 893 | 35775 | 10 | 2% | 17.11 MB | 9.3 s |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 14136 | 10 | 1% | 52.63 MB | 9.9 s |
| ShallowWaterModel | 171 | 1 | 256 | 449 | 5348 | 10 | 1% | 73.07 MB | 30.4 s |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 2352 | 10 | 2% | 228.34 MB | 18.7 s |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 32373 | 10 | 5% | 6.45 MB | 19.7 s |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1786 | 17347 | 10 | 1% | 11.28 MB | 40.4 s |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 8723 | 10 | 1% | 25.73 MB | 38.9 s |
| PrimitiveWetModel | 86 | 8 | 128 | default | 893 | 5635 | 10 | 4% | 47.97 MB | 42.9 s |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 2035 | 10 | 3% | 119.32 MB | 39.8 s |
| PrimitiveWetModel | 171 | 8 | 256 | default | 449 | 1000 | 10 | 2% | 189.44 MB | 235.5 s |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 335 | 10 | 1% | 484.88 MB | 44.0 s |
| PrimitiveWetModel | 342 | 8 | 512 | default | 225 | 115 | 10 | 1% | 972.97 MB | 59.8 s |
| PrimitiveWetModel | 512 | 8 | 768 | default | 150 | 34 | 10 | 0% | 2.69 GB | 75.2 s |
| PrimitiveWetModel | 86 | 16 | 128 | default | 893 | 3061 | 10 | 5% | 72.33 MB | 242.5 s |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 1224 | 10 | 3% | 172.00 MB | 58.9 s |
| PrimitiveWetModel | 171 | 16 | 256 | default | 449 | 576 | 10 | 2% | 281.42 MB | 243.6 s |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 185 | 10 | 1% | 687.75 MB | 71.1 s |
| PrimitiveWetModel | 342 | 16 | 512 | default | 225 | 65 | 10 | 1% | 1.33 GB | 76.5 s |
| PrimitiveWetModel | 512 | 16 | 768 | default | 150 | 18 | 10 | 0% | 3.49 GB | 99.8 s |
| PrimitiveWetModel | 86 | 24 | 128 | default | 893 | 2183 | 10 | 4% | 96.74 MB | 270.7 s |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 815 | 10 | 2% | 224.74 MB | 86.3 s |
| PrimitiveWetModel | 171 | 24 | 256 | default | 449 | 363 | 10 | 1% | 373.49 MB | 274.0 s |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 116 | 10 | 1% | 890.74 MB | 89.7 s |
| PrimitiveWetModel | 342 | 24 | 512 | default | 225 | 40 | 10 | 1% | 1.69 GB | 110.3 s |
| PrimitiveWetModel | 512 | 24 | 768 | default | 150 | 11 | 10 | 0% | 4.28 GB | 121.5 s |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 20622 | 10 | 1% | 34.34 MB | 241.8 s |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1786 | 16167 | 10 | 1% | 93.01 MB | 23.9 s |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 7749 | 10 | 2% | 396.35 MB | 23.5 s |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 893 | 2927 | 10 | 1% | 1.18 GB | 26.2 s |
| PrimitiveWetModel | 128 | 8 | 192 | matrix | 600 | 676 | 10 | 3% | 5.49 GB | 23.5 s |
| PrimitiveWetModel | 171 | 8 | 256 | matrix | 449 | 156 | 10 | 3% | 16.83 GB | 25.0 s |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 893 | 1831 | 10 | 3% | 1.21 GB | 229.8 s |
| PrimitiveWetModel | 128 | 16 | 192 | matrix | 600 | 567 | 10 | 7% | 5.54 GB | 42.0 s |
| PrimitiveWetModel | 171 | 16 | 256 | matrix | 449 | 98 | 10 | 1% | 16.93 GB | 43.6 s |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 893 | 1352 | 10 | 3% | 1.23 GB | 260.7 s |
| PrimitiveWetModel | 128 | 24 | 192 | matrix | 600 | 485 | 10 | 2% | 5.60 GB | 71.0 s |
| PrimitiveWetModel | 171 | 24 | 256 | matrix | 449 | 78 | 10 | 1% | 17.03 GB | 75.4 s |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 32437 | 10 | 20% | 6.45 MB | 21.3 s |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 17599 | 10 | 1% | 12.75 MB | 296.2 s |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 6595 | 10 | 10% | 36.45 MB | 259.9 s |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 6051 | 10 | 2% | 61.30 MB | 259.8 s |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 8531 | 10 | 6% | 25.73 MB | 19.6 s |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 7751 | 10 | 7% | 40.91 MB | 263.8 s |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 9496 | 10 | 3% | 27.09 MB | 264.0 s |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 8641 | 10 | 9% | 37.37 MB | 259.0 s |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 42584 | 10 | 6% | 4.45 MB | 207.1 s |
| PrimitiveWetModel | 32 | 8 | 2400 | 31604 | 10 | 13% | 6.45 MB | 20.1 s |
| PrimitiveWetModel | 32 | 12 | 2400 | 20873 | 10 | 6% | 8.47 MB | 237.0 s |
| PrimitiveWetModel | 32 | 16 | 2400 | 11550 | 10 | 5% | 10.49 MB | 56.1 s |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 34551 | 10 | 13% | 5.32 MB | 18.0 s |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 42530 | 10 | 17% | 5.32 MB | 13.8 s |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 53883 | 10 | 20% | 5.32 MB | 12.4 s |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 31698 | 10 | 17% | 6.45 MB | 20.8 s |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 46217 | 10 | 27% | 6.45 MB | 10.5 s |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 40034 | 10 | 24% | 6.45 MB | 18.5 s |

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

### Primitive wet model, reverse mode (AD) with Reactant

Wallclock time of the time steps forward and of the reverse-mode gradient with respect to the initial state over the same time steps, minimum over up to 3 runs, compilation excluded. The loss is the squared norm of the vorticity after the time steps.

| truncation | L | Rings | Δt | Steps | Checkpointing | Forward | Gradient | Gradient/Forward | Compile forward | Compile gradient | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 32 | 8 | 48 | 2400 | 50 | Binomial(32) | 0.0128 s | 0.0968 s | 7.5 | 48.2 s | 383.3 s | non-finite or zero gradient |
| 32 | 8 | 48 | 2400 | 100 | Binomial(32) | 0.0228 s | 0.18 s | 7.9 | 21.5 s | 96.0 s | non-finite or zero gradient |
| 32 | 8 | 48 | 2400 | 200 | Binomial(32) | 0.0446 s | 0.353 s | 7.9 | 22.2 s | 95.4 s | non-finite or zero gradient |
| 32 | 8 | 48 | 2400 | 2000 | Binomial(32) | 0.414 s | 3.75 s | 9.0 | 22.3 s | 96.7 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 50 | Binomial(32) | 0.0192 s | 0.134 s | 7.0 | 22.8 s | 98.9 s | ok |
| 64 | 8 | 96 | 1200 | 100 | Binomial(32) | 0.0364 s | 0.261 s | 7.2 | 22.6 s | 94.9 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 200 | Binomial(32) | 0.0698 s | 0.512 s | 7.3 | 23.1 s | 96.4 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 2000 | Binomial(32) | 0.676 s | 5.61 s | 8.3 | 23.1 s | 96.2 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 50 | Binomial(32) | 0.0421 s | 0.237 s | 5.6 | 24.5 s | 106.7 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 100 | Binomial(32) | 0.0806 s | 0.479 s | 5.9 | 24.2 s | 100.7 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 200 | Binomial(32) | 0.158 s | 0.955 s | 6.0 | 24.2 s | 99.6 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 2000 | Binomial(32) | 1.54 s | 10.8 s | 7.0 | 24.1 s | 101.9 s | non-finite or zero gradient |
| 256 | 8 | 384 | 300 | 50 | Binomial(32) | 0.129 s | 0.603 s | 4.7 | 51.5 s | 210.0 s | non-finite or zero gradient |
| 256 | 8 | 384 | 300 | 100 | Binomial(32) | 0.253 s | 1.27 s | 5.0 | 30.8 s | 106.1 s | non-finite or zero gradient |
| 256 | 8 | 384 | 300 | 200 | Binomial(32) | 0.505 s | 2.59 s | 5.1 | 30.8 s | 106.5 s | non-finite or zero gradient |
| 256 | 8 | 384 | 300 | 2000 | Binomial(32) | 5.02 s | 30.5 s | 6.1 | 31.0 s | 106.6 s | non-finite or zero gradient |

### SPEEDY.f90-like configuration

The PrimitiveWet model in a configuration closer to SPEEDY.f90, at the resolutions of the PrimitiveWet resolution sweep with the default transform. As in SPEEDY.f90: prescribed seasonal climatologies of sea surface temperature (`SeasonalOceanClimatology`), land surface temperature (`SeasonalLandTemperature`) and soil moisture (`SeasonalSoilMoisture`); daily-mean insolation with a seasonal cycle on an eccentric orbit (`SolarZenithSeason`, `KeplerOrbit`); two-band shortwave radiation with diagnostic clouds and seasonal ozone (`TwoBandShortwave`); albedos of 0.07 for the ocean and 0.6 for sea ice, blended by sea-ice concentration (`OceanSeaIceAlbedo`), and a land albedo of bare soil and vegetation with a snow cover linear in snow depth up to 60 mm water equivalent (`LandSnowAlbedo`); a near-surface wind of 0.95 times the lowermost-layer wind (`ConstantWindSlowdown`) with 5 m/s gusts (`ConstantWindGust`) and constant roughness lengths (`ConstantSurfaceRoughness`); ∇⁸ hyperdiffusion with a 2.4-hour time scale at T32; a 40-minute time step at T32 with Robert–Williams filter. Without an equivalent of SPEEDY.f90's scheme in SpeedyWeather: Betts–Miller convection (SPEEDY.f90: mass flux), one-band longwave radiation (SPEEDY.f90: four bands), Richardson-number-dependent drag coefficients (SPEEDY.f90: constant coefficients with a stability correction), `BulkRichardsonDiffusion` vertical diffusion, thermodynamic sea ice (SPEEDY.f90: sea-ice climatology), a snow model (SPEEDY.f90: snow climatology) and the speed-limit drag. SpeedyWeather's σ levels (Frierson et al. 2006) instead of SPEEDY.f90's, with which SpeedyWeather's shortwave absorption moistens the stratosphere.

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 43 | 8 | 64 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 64 | 8 | 96 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 86 | 8 | 128 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 128 | 8 | 192 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 171 | 8 | 256 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 256 | 8 | 384 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 342 | 8 | 512 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 512 | 8 | 768 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 86 | 16 | 128 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 128 | 16 | 192 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 171 | 16 | 256 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 256 | 16 | 384 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 342 | 16 | 512 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 512 | 16 | 768 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 86 | 24 | 128 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 128 | 24 | 192 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 171 | 24 | 256 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 256 | 24 | 384 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 342 | 24 | 512 | 0 | failed: UndefVarError | — | — | 0 bytes |
| PrimitiveWetModel | 512 | 24 | 768 | 0 | failed: UndefVarError | — | — | 0 bytes |

