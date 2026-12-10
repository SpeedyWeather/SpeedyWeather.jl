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

Options and flags, in any order (`manual_benchmarking.jl --help` lists them): `--length X`, e.g. `manual_benchmarking.jl gpu --length 10`, multiplies the number of time steps of the timed runs of the PrimitiveWet resolution sweep (the overview below) for more robust timings; the other suites are not affected. `--repeats N` times every configuration exactly N times instead of up to 5 times within 30 s. `--suites benchmark201,benchmark900` restricts the run to specific suites (default: all); a partial run replaces that architecture's stored results with just the suites it ran. `--reverse` (Reactant only, e.g. `manual_benchmarking.jl reactant-nvidia-gpu --reverse`) additionally runs the reverse-mode benchmarks, which take hours. `--hi-res` (GPU and TPU only) adds T342 and T512 to the PrimitiveWet resolution sweep. `--lo-res` runs only the low resolutions, up to T128 and the matrix transform up to T86, for a machine with little memory, e.g. a laptop GPU that shares its memory with the system. `--SPEEDY` additionally runs the PrimitiveWet model over the resolutions of the resolution sweep in a configuration closer to SPEEDY.f90 (seasonal prescribed climatologies of sea surface temperature, land surface temperature and soil moisture, daily-mean insolation, SPEEDY.f90's albedos, constant surface roughness, wind slowdown and gusts).

Each run replaces its own architecture's section in this `README.md` (including suites added by flags in an earlier run); results for other architectures are preserved via `benchmark_results.json`.

A pull request labelled `benchmark-performance` is benchmarked against main with the same debug mode on every push, and the comparison is posted as a comment.

## Overview: PrimitiveWet resolution across architectures

Simulated years per wallclock day (SYPD) for the `PrimitiveWetModel` resolution sweep, one column per architecture. Each (T, L) configuration is reported for both the standard Legendre transform and fast Fourier transform (LT+FFT) and the single matrix transform (MT). Empty cells mean the architecture has not yet been benchmarked or that suite or resolution was skipped (e.g. with `--lo-res`). Comparison figures across architectures are available on the documentation's `Benchmarks` page.

| T | L | Transform | cpu-arm | cpu-x86 | gpu-nvidia | gpu-amd | reactant-cpu | reactant-nvidia-gpu |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 32 | 8 | LT+FFT | 1308 | 796 | 7272 | 2517 | 1210 | 33256 |
| 32 | 8 | MT | 772 | 841 | 7428 | 2474 | 1203 | 20266 |
| 43 | 8 | LT+FFT | 559 | 343 | 5549 | 1860 | 584 | 18188 |
| 43 | 8 | MT | 253 | 306 | 5582 | 1898 | 464 | 16349 |
| 64 | 8 | LT+FFT | 152 | 100 | 3274 | 1270 | 195 | 9456 |
| 64 | 8 | MT | 52 | 65 | 3270 | 1305 | 120 | 7843 |
| 86 | 8 | LT+FFT | 58 | 40 | 1269 | 822 | 87 | 6127 |
| 86 | 8 | MT | 14 | 21 | 1268 | 794 | 39 | 2947 |
| 86 | 16 | LT+FFT | 29 | 21 | 798 | 515 | 52 | 3426 |
| 86 | 16 | MT | 8.8 | 12 | 799 | 522 | 25 | 1852 |
| 86 | 24 | LT+FFT | 20 | 14 | 696 | 328 | 27 | 2391 |
| 86 | 24 | MT | 6.1 | 9.0 | 696 | 327 | 16 | 1354 |
| 128 | 8 | LT+FFT | 14 | 11 | 427 | 113 | 29 | 2260 |
| 128 | 8 | MT | 1.2 | — | 240 | 118 | — | 680 |
| 128 | 16 | LT+FFT | 7.6 | 5.5 | 362 | 102 | 15 | 1406 |
| 128 | 16 | MT | 1.2 | — | 146 | 70 | — | 568 |
| 128 | 24 | LT+FFT | 5.5 | 3.6 | 315 | 94 | 7.7 | 934 |
| 128 | 24 | MT | 1.0 | — | 128 | 53 | — | 486 |
| 171 | 8 | LT+FFT | 5.7 | 4.1 | 216 | 57 | 10 | 1083 |
| 171 | 8 | MT | — | — | 54 | 32 | — | 158 |
| 171 | 16 | LT+FFT | 3.1 | 2.1 | 178 | 51 | 5.5 | 613 |
| 171 | 16 | MT | — | — | 36 | 18 | — | 99 |
| 171 | 24 | LT+FFT | 1.9 | 1.4 | 152 | 46 | 2.7 | 390 |
| 171 | 24 | MT | — | — | 32 | 15 | — | 79 |
| 256 | 8 | LT+FFT | 1.4 | 1.0 | 78 | 20 | 2.6 | 361 |
| 256 | 16 | LT+FFT | 0.8 | 0.5 | 60 | 16 | 1.5 | 198 |
| 256 | 24 | LT+FFT | 0.5 | 0.3 | 49 | 13 | 0.8 | 125 |
| 342 | 8 | LT+FFT | — | — | 36 | 8.8 | — | 121 |
| 342 | 16 | LT+FFT | — | — | 26 | 6.5 | — | 67 |
| 342 | 24 | LT+FFT | — | — | 21 | 5.0 | — | 42 |
| 512 | 8 | LT+FFT | — | — | 11 | 2.6 | — | 34 |
| 512 | 16 | LT+FFT | — | — | 7.6 | 1.7 | — | 18 |
| 512 | 24 | LT+FFT | — | — | 5.7 | 1.2 | — | 12 |

## Architecture: `cpu-arm`

Created for SpeedyWeather.jl v0.23.0 on Tue, 06 Oct 2026 12:25:03.

### Machine details

```julia
julia> versioninfo()
Julia Version 1.12.6
Commit 15346901f00 (2026-04-09 19:20 UTC)
Build Info:
  Official https://julialang.org release
Platform Info:
  OS: macOS (arm64-apple-darwin24.0.0)
  CPU: 8 × Apple M3
  WORD_SIZE: 64
  LLVM: libLLVM-18.1.7 (ORCJIT, apple-m3)
  GC: Built with stock GC
Threads: 1 default, 1 interactive, 1 GC (on 4 virtual cores)
```


### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 33737 | 725.53 KB |
| ShallowWaterModel | 32 | 1 | false | 2400 | 30728 | 907.89 KB |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 2063 | 4.78 MB |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 1275 | 5.82 MB |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 35956 | 907.89 KB |
| ShallowWaterModel | 43 | 1 | 64 | 1800 | 14935 | 1.59 MB |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 4135 | 3.57 MB |
| ShallowWaterModel | 86 | 1 | 128 | 900 | 1595 | 6.49 MB |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 376 | 15.36 MB |
| ShallowWaterModel | 171 | 1 | 256 | 450 | 127 | 29.00 MB |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 27 | 73.09 MB |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 1308 | 5.82 MB |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1800 | 559 | 9.82 MB |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 152 | 20.87 MB |
| PrimitiveWetModel | 86 | 8 | 128 | default | 900 | 58 | 36.31 MB |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 14 | 79.95 MB |
| PrimitiveWetModel | 171 | 8 | 256 | default | 450 | 5.7 | 141.86 MB |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 1.4 | 322.22 MB |
| PrimitiveWetModel | 86 | 16 | 128 | default | 900 | 29 | 62.14 MB |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 7.6 | 135.95 MB |
| PrimitiveWetModel | 171 | 16 | 256 | default | 450 | 3.1 | 239.79 MB |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 0.8 | 538.55 MB |
| PrimitiveWetModel | 86 | 24 | 128 | default | 900 | 20 | 88.01 MB |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 5.5 | 192.01 MB |
| PrimitiveWetModel | 171 | 24 | 256 | default | 450 | 1.9 | 337.81 MB |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 0.5 | 755.00 MB |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 772 | 34.26 MB |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1800 | 253 | 92.95 MB |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 52 | 396.37 MB |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 900 | 14 | 1.18 GB |
| PrimitiveWetModel | 128 | 8 | 192 | matrix | 600 | 1.2 | 5.49 GB |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 900 | 8.8 | 1.21 GB |
| PrimitiveWetModel | 128 | 16 | 192 | matrix | 600 | 1.2 | 5.55 GB |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 900 | 6.1 | 1.23 GB |
| PrimitiveWetModel | 128 | 24 | 192 | matrix | 600 | 1.0 | 5.60 GB |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 1306 | 5.82 MB |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 1206 | 11.04 MB |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 86 | 30.59 MB |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 61 | 51.09 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 154 | 20.87 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 92 | 32.77 MB |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 95 | 24.19 MB |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 72 | 30.06 MB |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 2226 | 3.72 MB |
| PrimitiveWetModel | 32 | 8 | 2400 | 1388 | 5.82 MB |
| PrimitiveWetModel | 32 | 12 | 2400 | 972 | 7.93 MB |
| PrimitiveWetModel | 32 | 16 | 2400 | 754 | 10.04 MB |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 2363 | 4.78 MB |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 3957 | 4.78 MB |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 2631 | 4.78 MB |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 1371 | 5.82 MB |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 3048 | 5.82 MB |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 1531 | 5.82 MB |

### Individual dynamics functions


#### PrimitiveWetModel | Float32 | T31 L8 | OctahedralGaussianGrid | 48 Rings

| Function | Time | Memory | Allocations |
| --- | --- | --- | --- |
| pressure_gradient_flux! | 41.458 μs| 31.98 KiB| 200 |
| linear_virtual_temperature! | 2.069 μs| 0 bytes| 0 |
| geopotential! | 7.521 μs| 384 bytes| 6 |
| vertical_integration! | 14.583 μs| 0 bytes| 0 |
| surface_pressure_tendency! | 11.625 μs| 15.66 KiB| 96 |
| vertical_velocity! | 23.333 μs| 0 bytes| 0 |
| linear_pressure_gradient! | 2.079 μs| 0 bytes| 0 |
| vertical_advection! | 110.167 μs| 2.44 KiB| 32 |
| vordiv_tendencies! | 224.584 μs| 231.83 KiB| 284 |
| temperature_tendency! | 291.333 μs| 344.77 KiB| 401 |
| humidity_tendency! | 280.000 μs| 344.09 KiB| 396 |
| bernoulli_potential! | 91.833 μs| 114.28 KiB| 129 |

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

Created for SpeedyWeather.jl v0.26.0-DEV on Sun, 29 Nov 2026 17:27:45.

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
- KernelAbstractions: 0.9.45
- CUDA_Driver_jll: 13.5.0+0
- CUDA_Compiler_jll: 0.6.4+0
- CUDA_Runtime_jll: 0.25.0+3
- NVPTX_LLVM_Backend_jll: 23.1.2+2

Toolchain:
- Julia: 1.12.2
- LLVM: 18.1.7

1 device:
  0: NVIDIA H100 80GB HBM3 (sm_90, 75.630 GiB / 79.647 GiB available)
     compiles to sm_90a / PTX 9.4 (LLVM: sm_90a / PTX 9.2)
```


Settings: 10 timed runs per configuration (`--repeats 10`), the PrimitiveWet resolution sweep 2× longer (`--length 2`).

### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 20542 | 10 | 1% | 217.11 KB |
| ShallowWaterModel | 32 | 1 | false | 2400 | 15530 | 10 | 2% | 221.48 KB |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 10199 | 10 | 1% | 377.27 KB |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 6999 | 10 | 6% | 388.51 KB |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 14996 | 10 | 3% | 221.48 KB |
| ShallowWaterModel | 43 | 1 | 64 | 1800 | 11106 | 10 | 3% | 365.35 KB |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 4646 | 10 | 0% | 775.98 KB |
| ShallowWaterModel | 86 | 1 | 128 | 900 | 1650 | 10 | 0% | 1.35 MB |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 296 | 10 | 0% | 3.44 MB |
| ShallowWaterModel | 171 | 1 | 256 | 450 | 155 | 10 | 0% | 5.89 MB |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 63 | 10 | 0% | 12.75 MB |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 7272 | 10 | 1% | 388.51 KB |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1800 | 5549 | 10 | 1% | 632.74 KB |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 3274 | 10 | 1% | 1.33 MB |
| PrimitiveWetModel | 86 | 8 | 128 | default | 900 | 1269 | 10 | 1% | 2.31 MB |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 427 | 10 | 0% | 5.61 MB |
| PrimitiveWetModel | 171 | 8 | 256 | default | 450 | 216 | 10 | 0% | 9.68 MB |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 78 | 10 | 0% | 21.17 MB |
| PrimitiveWetModel | 342 | 8 | 512 | default | 225 | 36 | 10 | 0% | 37.11 MB |
| PrimitiveWetModel | 512 | 8 | 768 | default | 150 | 11 | 10 | 0% | 82.37 MB |
| PrimitiveWetModel | 86 | 16 | 128 | default | 900 | 798 | 10 | 1% | 3.35 MB |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 362 | 10 | 0% | 7.97 MB |
| PrimitiveWetModel | 171 | 16 | 256 | default | 450 | 178 | 10 | 0% | 13.88 MB |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 60 | 10 | 0% | 30.61 MB |
| PrimitiveWetModel | 342 | 16 | 512 | default | 225 | 26 | 10 | 0% | 53.89 MB |
| PrimitiveWetModel | 512 | 16 | 768 | default | 150 | 7.6 | 10 | 0% | 120.12 MB |
| PrimitiveWetModel | 86 | 24 | 128 | default | 900 | 696 | 10 | 0% | 4.40 MB |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 315 | 10 | 0% | 10.33 MB |
| PrimitiveWetModel | 171 | 24 | 256 | default | 450 | 152 | 10 | 0% | 18.07 MB |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 49 | 10 | 0% | 40.04 MB |
| PrimitiveWetModel | 342 | 24 | 512 | default | 225 | 21 | 10 | 0% | 70.67 MB |
| PrimitiveWetModel | 512 | 24 | 768 | default | 150 | 5.7 | 10 | 0% | 157.87 MB |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 7428 | 10 | 3% | 388.51 KB |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1800 | 5582 | 10 | 1% | 632.74 KB |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 3270 | 10 | 1% | 1.33 MB |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 900 | 1268 | 10 | 1% | 2.31 MB |
| PrimitiveWetModel | 128 | 8 | 192 | matrix | 600 | 240 | 10 | 0% | 5.09 MB |
| PrimitiveWetModel | 171 | 8 | 256 | matrix | 450 | 54 | 10 | 0% | 8.99 MB |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 900 | 799 | 10 | 0% | 3.35 MB |
| PrimitiveWetModel | 128 | 16 | 192 | matrix | 600 | 146 | 10 | 1% | 7.45 MB |
| PrimitiveWetModel | 171 | 16 | 256 | matrix | 450 | 36 | 10 | 1% | 13.19 MB |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 900 | 696 | 10 | 0% | 4.40 MB |
| PrimitiveWetModel | 128 | 24 | 192 | matrix | 600 | 128 | 10 | 0% | 9.81 MB |
| PrimitiveWetModel | 171 | 24 | 256 | matrix | 450 | 32 | 10 | 0% | 17.38 MB |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 7196 | 10 | 6% | 388.51 KB |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 7470 | 10 | 3% | 389.93 KB |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 2457 | 10 | 0% | 1.33 MB |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 1684 | 10 | 0% | 2.29 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 3237 | 10 | 0% | 1.33 MB |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 2471 | 10 | 1% | 2.29 MB |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 2944 | 10 | 1% | 2.29 MB |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 2708 | 10 | 1% | 2.29 MB |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 7346 | 10 | 3% | 314.79 KB |
| PrimitiveWetModel | 32 | 8 | 2400 | 7692 | 10 | 7% | 388.51 KB |
| PrimitiveWetModel | 32 | 12 | 2400 | 7578 | 10 | 6% | 462.24 KB |
| PrimitiveWetModel | 32 | 16 | 2400 | 7658 | 10 | 0% | 535.97 KB |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 10328 | 10 | 2% | 377.27 KB |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 13115 | 10 | 1% | 377.27 KB |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 14610 | 10 | 2% | 377.27 KB |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory|
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 7680 | 10 | 1% | 388.51 KB |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 10892 | 10 | 2% | 388.51 KB |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 10170 | 10 | 0% | 388.51 KB |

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

Created for SpeedyWeather.jl v0.26.0-DEV on Sun, 29 Nov 2026 20:41:36.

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
- KernelAbstractions: 0.9.45
- CUDA_Driver_jll: 13.5.0+0
- CUDA_Compiler_jll: 0.6.4+0
- CUDA_Runtime_jll: 0.25.0+3
- NVPTX_LLVM_Backend_jll: 23.1.2+2

Toolchain:
- Julia: 1.12.2
- LLVM: 18.1.7

1 device:
  0: NVIDIA H100 80GB HBM3 (sm_90, 18.878 GiB / 79.647 GiB available)
     compiles to sm_90a / PTX 9.4 (LLVM: sm_90a / PTX 9.2)
```

Reactant backend: `gpu` (via `Reactant.set_default_backend("gpu")`), 1 device(s): NVIDIA H100 80GB HBM3 (one used), Reactant v0.2.307, Reactant_jll v0.0.442+0.


Settings: 10 timed runs per configuration (`--repeats 10`), the PrimitiveWet resolution sweep 2× longer (`--length 2`).

### Models, default setups

| Model | truncation | L | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BarotropicModel | 32 | 1 | false | 1800 | 159452 | 10 | 16% | 1.81 MB | 28.5 s |
| ShallowWaterModel | 32 | 1 | false | 2400 | 150183 | 10 | 4% | 2.00 MB | 33.4 s |
| PrimitiveDryModel | 32 | 8 | true | 2400 | 35642 | 10 | 2% | 6.00 MB | 195.2 s |
| PrimitiveWetModel | 32 | 8 | true | 2400 | 33787 | 10 | 2% | 7.14 MB | 260.0 s |

### Shallow water model, resolution

| Model | truncation | L | Rings | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ShallowWaterModel | 32 | 1 | 48 | 2400 | 147992 | 10 | 17% | 2.00 MB | 1.6 s |
| ShallowWaterModel | 43 | 1 | 64 | 1786 | 104657 | 10 | 2% | 4.28 MB | 7.2 s |
| ShallowWaterModel | 64 | 1 | 96 | 1200 | 62956 | 10 | 2% | 12.85 MB | 7.5 s |
| ShallowWaterModel | 86 | 1 | 128 | 893 | 39153 | 10 | 8% | 29.04 MB | 7.5 s |
| ShallowWaterModel | 128 | 1 | 192 | 600 | 14570 | 10 | 1% | 91.85 MB | 7.6 s |
| ShallowWaterModel | 171 | 1 | 256 | 449 | 6875 | 10 | 1% | 211.92 MB | 8.2 s |
| ShallowWaterModel | 256 | 1 | 384 | 300 | 2064 | 10 | 1% | 693.70 MB | 9.9 s |

### Primitive wet model, resolution

| Model | truncation | L | Rings | Transform | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | 48 | default | 2400 | 33256 | 10 | 5% | 7.14 MB | 19.5 s |
| PrimitiveWetModel | 43 | 8 | 64 | default | 1786 | 18188 | 10 | 2% | 12.86 MB | 39.4 s |
| PrimitiveWetModel | 64 | 8 | 96 | default | 1200 | 9456 | 10 | 2% | 30.81 MB | 38.6 s |
| PrimitiveWetModel | 86 | 8 | 128 | default | 893 | 6127 | 10 | 3% | 59.90 MB | 39.8 s |
| PrimitiveWetModel | 128 | 8 | 192 | default | 600 | 2260 | 10 | 1% | 158.55 MB | 41.0 s |
| PrimitiveWetModel | 171 | 8 | 256 | default | 449 | 1083 | 10 | 2% | 328.28 MB | 38.9 s |
| PrimitiveWetModel | 256 | 8 | 384 | default | 300 | 361 | 10 | 1% | 950.24 MB | 40.7 s |
| PrimitiveWetModel | 342 | 8 | 512 | default | 225 | 121 | 10 | 1% | 2.08 GB | 44.7 s |
| PrimitiveWetModel | 512 | 8 | 768 | default | 150 | 34 | 10 | 0% | 6.40 GB | 54.1 s |
| PrimitiveWetModel | 86 | 16 | 128 | default | 893 | 3426 | 10 | 3% | 84.26 MB | 236.2 s |
| PrimitiveWetModel | 128 | 16 | 192 | default | 600 | 1406 | 10 | 3% | 211.22 MB | 53.1 s |
| PrimitiveWetModel | 171 | 16 | 256 | default | 449 | 613 | 10 | 2% | 420.26 MB | 53.8 s |
| PrimitiveWetModel | 256 | 16 | 384 | default | 300 | 198 | 10 | 1% | 1.15 GB | 57.3 s |
| PrimitiveWetModel | 342 | 16 | 512 | default | 225 | 67 | 10 | 1% | 2.43 GB | 59.7 s |
| PrimitiveWetModel | 512 | 16 | 768 | default | 150 | 18 | 10 | 0% | 7.19 GB | 72.5 s |
| PrimitiveWetModel | 86 | 24 | 128 | default | 893 | 2391 | 10 | 5% | 108.67 MB | 266.6 s |
| PrimitiveWetModel | 128 | 24 | 192 | default | 600 | 934 | 10 | 3% | 263.97 MB | 80.4 s |
| PrimitiveWetModel | 171 | 24 | 256 | default | 449 | 390 | 10 | 2% | 512.33 MB | 85.3 s |
| PrimitiveWetModel | 256 | 24 | 384 | default | 300 | 125 | 10 | 1% | 1.36 GB | 86.2 s |
| PrimitiveWetModel | 342 | 24 | 512 | default | 225 | 42 | 10 | 0% | 2.79 GB | 94.3 s |
| PrimitiveWetModel | 512 | 24 | 768 | default | 150 | 12 | 10 | 0% | 7.99 GB | 111.8 s |
| PrimitiveWetModel | 32 | 8 | 48 | matrix | 2400 | 20266 | 10 | 1% | 34.34 MB | 235.4 s |
| PrimitiveWetModel | 43 | 8 | 64 | matrix | 1786 | 16349 | 10 | 1% | 93.01 MB | 22.9 s |
| PrimitiveWetModel | 64 | 8 | 96 | matrix | 1200 | 7843 | 10 | 1% | 396.35 MB | 22.5 s |
| PrimitiveWetModel | 86 | 8 | 128 | matrix | 893 | 2947 | 10 | 2% | 1.18 GB | 25.0 s |
| PrimitiveWetModel | 128 | 8 | 192 | matrix | 600 | 680 | 10 | 6% | 5.49 GB | 22.3 s |
| PrimitiveWetModel | 171 | 8 | 256 | matrix | 449 | 158 | 10 | 0% | 16.83 GB | 23.6 s |
| PrimitiveWetModel | 86 | 16 | 128 | matrix | 893 | 1852 | 10 | 3% | 1.21 GB | 230.7 s |
| PrimitiveWetModel | 128 | 16 | 192 | matrix | 600 | 568 | 10 | 2% | 5.54 GB | 42.0 s |
| PrimitiveWetModel | 171 | 16 | 256 | matrix | 449 | 99 | 10 | 1% | 16.93 GB | 43.1 s |
| PrimitiveWetModel | 86 | 24 | 128 | matrix | 893 | 1354 | 10 | 3% | 1.23 GB | 264.0 s |
| PrimitiveWetModel | 128 | 24 | 192 | matrix | 600 | 486 | 10 | 6% | 5.60 GB | 70.9 s |
| PrimitiveWetModel | 171 | 24 | 256 | matrix | 449 | 79 | 10 | 1% | 17.03 GB | 75.5 s |

### Primitive Equation, Float32 vs Float64

| Model | NF | truncation | L | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | Float32 | 32 | 8 | 2400 | 31506 | 10 | 18% | 7.14 MB | 20.9 s |
| PrimitiveWetModel | Float64 | 32 | 8 | 2400 | 18416 | 10 | 1% | 14.12 MB | 297.5 s |

### Grids

| Model | truncation | L | Grid | Rings | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 64 | 8 | FullGaussianGrid | 96 | 1200 | 7102 | 10 | 2% | 41.14 MB | 257.4 s |
| PrimitiveWetModel | 64 | 8 | FullClenshawGrid | 127 | 1200 | 6596 | 10 | 2% | 69.66 MB | 256.5 s |
| PrimitiveWetModel | 64 | 8 | OctahedralGaussianGrid | 96 | 1200 | 9081 | 10 | 10% | 30.81 MB | 19.4 s |
| PrimitiveWetModel | 64 | 8 | OctahedralClenshawGrid | 127 | 1200 | 8412 | 10 | 13% | 49.79 MB | 262.0 s |
| PrimitiveWetModel | 64 | 8 | HEALPixGrid | 127 | 1200 | 10287 | 10 | 14% | 31.25 MB | 261.0 s |
| PrimitiveWetModel | 64 | 8 | OctaHEALPixGrid | 127 | 1200 | 9372 | 10 | 4% | 45.72 MB | 259.3 s |

### Number of vertical layers

| Model | truncation | L | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 4 | 2400 | 43981 | 10 | 7% | 5.13 MB | 207.1 s |
| PrimitiveWetModel | 32 | 8 | 2400 | 31931 | 10 | 17% | 7.14 MB | 19.8 s |
| PrimitiveWetModel | 32 | 12 | 2400 | 22502 | 10 | 3% | 9.15 MB | 237.4 s |
| PrimitiveWetModel | 32 | 16 | 2400 | 11955 | 10 | 6% | 11.17 MB | 56.9 s |

### PrimitiveDryModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveDryModel | 32 | 8 | true | true | 2400 | 35442 | 10 | 15% | 6.00 MB | 17.3 s |
| PrimitiveDryModel | 32 | 8 | true | false | 2400 | 43564 | 10 | 17% | 6.00 MB | 13.6 s |
| PrimitiveDryModel | 32 | 8 | false | true | 2400 | 55676 | 10 | 21% | 6.00 MB | 12.0 s |

### PrimitiveWetModel: Physics or dynamics only

| Model | truncation | L | Dynamics | Physics | Δt | SYPD | Runs | Spread | Memory| Compile |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PrimitiveWetModel | 32 | 8 | true | true | 2400 | 31792 | 10 | 20% | 7.14 MB | 20.0 s |
| PrimitiveWetModel | 32 | 8 | true | false | 2400 | 48694 | 10 | 28% | 7.14 MB | 10.6 s |
| PrimitiveWetModel | 32 | 8 | false | true | 2400 | 42129 | 10 | 25% | 7.14 MB | 18.2 s |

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
| 32 | 8 | 48 | 2400 | 50 | Binomial(32) | 0.0134 s | 0.0945 s | 7.1 | 47.3 s | 380.5 s | non-finite or zero gradient |
| 32 | 8 | 48 | 2400 | 100 | Binomial(32) | 0.022 s | 0.178 s | 8.1 | 21.2 s | 94.6 s | non-finite or zero gradient |
| 32 | 8 | 48 | 2400 | 200 | Binomial(32) | 0.0432 s | 0.341 s | 7.9 | 21.8 s | 94.8 s | non-finite or zero gradient |
| 32 | 8 | 48 | 2400 | 2000 | Binomial(32) | 0.397 s | 3.61 s | 9.1 | 21.8 s | 94.4 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 50 | Binomial(32) | 0.0191 s | 0.129 s | 6.8 | 22.5 s | 95.5 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 100 | Binomial(32) | 0.0336 s | 0.248 s | 7.4 | 22.1 s | 94.1 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 200 | Binomial(32) | 0.0648 s | 0.486 s | 7.5 | 22.2 s | 95.3 s | non-finite or zero gradient |
| 64 | 8 | 96 | 1200 | 2000 | Binomial(32) | 0.625 s | 5.32 s | 8.5 | 22.8 s | 94.9 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 50 | Binomial(32) | 0.0387 s | 0.219 s | 5.7 | 23.1 s | 99.3 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 100 | Binomial(32) | 0.0714 s | 0.441 s | 6.2 | 22.9 s | 99.0 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 200 | Binomial(32) | 0.141 s | 0.878 s | 6.2 | 22.8 s | 98.2 s | non-finite or zero gradient |
| 128 | 8 | 192 | 600 | 2000 | Binomial(32) | 1.38 s | 9.94 s | 7.2 | 23.1 s | 98.1 s | non-finite or zero gradient |
| 256 | 8 | 384 | 300 | 50 | Binomial(32) | 0.12 s | 0.603 s | 5.0 | 26.4 s | 99.1 s | non-finite or zero gradient |
| 256 | 8 | 384 | 300 | 100 | Binomial(32) | 0.236 s | 1.26 s | 5.4 | 26.2 s | 98.1 s | non-finite or zero gradient |
| 256 | 8 | 384 | 300 | 200 | Binomial(32) | 0.468 s | 2.58 s | 5.5 | 26.5 s | 97.7 s | non-finite or zero gradient |
| 256 | 8 | 384 | 300 | 2000 | Binomial(32) | 4.66 s | 30.1 s | 6.5 | 26.2 s | 98.5 s | non-finite or zero gradient |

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

