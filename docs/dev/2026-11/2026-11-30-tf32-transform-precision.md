# TF32 or Float32 in the Reactant spectral transform: can a TF32-based transform match Float32?

> Status: **completed**. Implemented in pull request #1450 (transform in bands, matrix products in full precision by default, no FFTs on Reactant); all measurements are in, the T512L24 run with the final defaults was stopped by the user after two of ten years (see "T512L24 (phase 4)").

Date of initial draft: 2026-11-30

Base revision: 4902675aa74e02305c255cfc69d3722e87675c20

## Originating prompt

> I want to start an investigation into the numerical precison and transform accurectness with Reactant between TF32 and F32. Basically, the main quesiton is here, is there a way to still use TF32 but achieve an transform almost as accurate as in F32 that is still faster than F32 with the same long term model results as F32. First do some research and make a plan.

## Revision log

- 2026-11-30: initial draft after the research below (GPU probes on an A40 and an H100, CPU emulation of the
  transform on a model state, literature).
- 2026-11-30: decisions of the user on the three open questions. The goal is "no systematic error and the same
  climate", not Float32 accuracy for every coefficient. Development targets T128L8 and T256L8, final checks at
  T512L24. The GPU time is fine. Consequences: 3×TF32 (candidate E) is dropped, the accuracy criterion is reduced to
  the systematic errors, phase 0.4 (finding the cheapest configuration) is replaced by the two given resolutions.
- 2026-11-30: the hybrid was implemented directly (phase 2.1) before the error budget per transform call (phase
  1.2), as the emulation and the GPU agree (see "Results") and the implementation turned out small. Phase 1.2 is
  only needed if the climate runs with the hybrid fail. Candidate B (one-off transforms in Float32) is not
  implemented: with the lowest orders in Float32 the initial conditions have no systematic error either.
- 2026-11-30: on the user's request a performance evaluation of the hybrid against TF32 and Float32 was added
  as phase 2.4 (it extends the measurement of phase 2.3).
- 2026-11-30: the hybrid was restructured twice after the first timings (see "Results", "Performance"). The
  first version cost as much as Float32 at T128. In the third the order m = 0 needs no matrix product in the
  Fourier transform; this version is the one evaluated from here on. The ensembles started with the first
  version keep running, as the versions only differ in rounding.
- 2026-11-30: the hybrid alone doesn't give the Float32 climate (see "Results": a warming remains that grows
  with the resolution and comes from the transform from spectral to grid). New option `full_precision_inverse`;
  the candidate became `full_precision_orders = 8, full_precision_inverse = true`, which costs about 60 % of the
  Float32 penalty.
- 2026-11-30: the user asked whether nothing else can be done for the inverse transform. Not by precision, but
  the inverse can be made cheaper: (1) Float32 only for the inverse transform of the prognostic variables, not
  of the wind, (2) the east-west symmetry of the rings in the DFT, (3) bands of rings instead of padding all rings
  to the longest. Decision of the user: "Keep 1 going, Test 2, 3". 2 and 3 are implemented as `dft_bands`.
- 2026-11-30, 17:30: the probe that promised a several times faster Fourier stage from 2 and 3 was wrong (its
  reference product was laid out badly). In the transform `dft_bands` saves memory but no time so far, and 1
  saves no time as implemented. See "Results".
- 2026-11-30, 18:30: the user asked where the estimate of the speed-up came from, whether the current version
  can be revised to get close to it, and whether it saves memory. With the batch dimensions of its matrices last
  `dft_bands` needs a third of the memory at the TF32 speed and halves what Float32 costs. Every product was then
  timed in the layouts of the transform: the Legendre matrices have the same layout problem and can be banded
  too, which is implemented as `legendre_bands`. 3×TF32 was timed again in the right layout and stays dropped.
- 2026-11-30, 19:00: the user asked to test whether an offset treatment of the humidity is sufficient for the
  transform from spectral to grid, and proposed a variable-specific scaling and offset around the transforms in
  general. Tested on a model state (see "Results", "An offset for the humidity"): not sufficient, and a subset of
  what `full_precision_orders = 1` does. Ensembles with the Float32 inverse for the humidity alone and for all
  prognostic variables but the humidity were started to test the premise (`tree_exp3/`).
- 2026-12-01: decisions of the user on the four questions at the end of the measurements ("yes to all four", see
  "Decisions"): the hybrid options are dropped, the matrix products of the transform are in full precision by
  default, the bands are the default (one of each up to T128, four above), and the T512L24 run of the hybrid
  with one order is replaced by one with the final defaults. The code was rewritten from the base revision with
  the bands and the precision option only; the hybrid survives in `tree_hybrid8/` and in this document.
- 2026-12-01: the user asked how much memory the DFT takes at T512, T1024 and at 10 km (see "Results", "Memory
  of the DFT at high resolution") and then to make `fourier_dft = true` the default up to T1024:
  `DFT_MAX_TRUNCATION` raised from 512 to 1024. With four bands its matrices are 10.8 GB there, less than a
  quarter of what the padded layout would have needed. The DFT had not been run above T512 before; timings of the
  DFT against the FFTs at T1024 were started with the change (see "Results", "DFT against FFTs at T1024").
- 2026-12-01: the user asked what "the points of a ring are mirror images of each other" in the documentation
  means and whether it is arbitrary. The symmetry is one of the grid and the axis is one of N possible ones;
  the paragraph in `docs/src/speedytransforms.md` was rewritten to say so.
- 2026-12-01: the user asked whether the default numbers of bands depend on the truncation (they do) and then:
  "Remove the Fourier transform with FFTs for Reactant, and just increase the number of bands further in even
  higher dimensions." Removed: the FFT path of the Reactant extension (`fft_fourier_forward`,
  `fft_fourier_inverse`, `latitude_runs`), the keyword and field `fourier_dft`, `default_fourier_dft` and
  `DFT_MAX_TRUNCATION` (raised to 1024 the same morning). The DFT is the only Fourier transform on Reactant; its
  padded layout (`dft_bands = 0`) stays for grids with an odd number of longitudes on a ring. The default number
  of bands is a table by truncation, `DEFAULT_BANDS = (128 => 1, 512 => 4)` and 16 above (first with 8 up to
  T1024, changed after the time steps at T1024L8, see "DFT against FFTs at T1024"). Consequence
  (see "Known limitations"): the memory of the DFT matrices now limits the resolution on Reactant, and more bands
  can't lower it below the matrices without padding.
- 2026-12-01: the user asked whether the banded Legendre transform could be used on the regular GPU architecture
  as well. Probe `dev/probe_gpu_legendre_gemm.jl` (see "Results", "Bands of orders on the GPU architecture").

## Problem description

With Reactant on NVIDIA GPUs, XLA runs Float32 matrix products in TF32 by default. On Reactant both stages of the
`SpectralTransform` are matrix products, so every transform runs in TF32 unless the user asks for Float32 with
`Reactant.with_config(dot_general_precision = Reactant.PrecisionConfig.HIGHEST)`. Terms used below:

- **TF32**: the default. The products run on the tensor cores with operands of 11 significant bits.
- **Float32**: `HIGHEST`, true Float32 products.
- **Hybrid**: most of the work in TF32 products, a small part in Float32 products.

What we know about the two (references in "Background"):

| | TF32 | Float32 |
|---|---|---|
| Transform error (relative, vs Float64) | 2e-4 to 4e-4 | 1e-7 to 9e-7 |
| PrimitiveWet state after 10 steps (T31), largest relative difference to the CPU | 4e-2 | 3e-4 |
| Initial global-mean surface pressure | −1.1 to −1.2 % | exact |
| Time step, PrimitiveWet with 8 layers on an H100 | reference | +0 to 16 % up to T128, +35 % at T256, not measured at T512 |
| 10-year climate at T512L24 against CUDA.jl | +3.0 K surface air temperature, +8.1 kg/m² precipitable water, +0.56 mm/day precipitation, −12.2 hPa sea-level pressure, latitude bands and meridian lines in the precipitation | run in progress |

So TF32 is the fast option but changes the results, at T512L24 by far more than rounding noise (if the run in
progress confirms that TF32 is the cause), and Float32 costs up to a third of the speed at T256.

**Question.** Is there a way to keep TF32 products and get (1) a transform almost as accurate as in Float32,
(2) that is still faster than Float32, (3) with the same long-term model results as Float32?

**Success criteria** (as decided, see "Decisions"):

1. *Climate*: multi-year statistics can't be told apart from Float32 runs, tested against the internal variability
   of a Float32 ensemble.
2. *Speed*: the time step recovers at least half of the gap between TF32 and Float32 at the resolutions where
   Float32 costs more than 10 %. Less than that doesn't justify a second code path.
3. *Transform accuracy*: no systematic error (global mean, zonal mean) above the Float32 level. Float32 accuracy
   for every coefficient is not required (it would need three TF32 products per product, finding 4 in section 5
   of the background).

## Background

Everything in sections 2 to 5 was measured for this plan on 2026-11-30 unless a source is given. Scripts and logs
are outside the repository in `/p/tmp/maxgelbr/code/claude_tf32_precision_2026-11-30/` (`probe_tf32.jl`,
`probe_tf32_2.jl`, `probe_timing.jl` for the GPU; `capture_state.jl`, `emulate_transform.jl` for the CPU
emulation). GPU probes: Reactant 0.2.308, Reactant_jll 0.0.443, default XLA flags.

### 1. Where TF32 enters the model

- The transform on Reactant (`SpeedyTransforms/ext/SpeedyTransformsReactantExt.jl`) is four `Ops.dot_general`
  per pair of transforms, each batched and with a thin right-hand side of 2K columns (K = layers × fused
  variables, real and imaginary parts):

  | Product | Matrix (constant) | Batch | Contracted over |
  |---|---|---|---|
  | Forward DFT (`dft_fourier_forward`) | 2·mmax × nlon_max | latitude rings (nlat_half) | longitudes |
  | Forward Legendre (`legendre_forward`) | lhalf × nlat_half | parity × order (2·mmax) | rings |
  | Inverse Legendre (`legendre_inverse`) | nlat_half × lhalf | parity × order | degrees |
  | Inverse DFT (`dft_fourier_inverse`) | nlon_max × 2·mmax | latitude rings | orders, real/imaginary |

  The DFT matrices are the large ones: 617 MB at T256 for both directions, eight times that at T512.
- Matrix products that the optimizer creates from loops in raised kernels (e.g. the vertical products of the
  semi-implicit solver) are in TF32 whatever `with_config` says: the Enzyme-JAX pass that creates them
  (`reduce_mul_to_dot_general`) gives them no precision attribute, so they have the default
  (`docs/dev/2026-10/2026-10-12-reactant-full-compatibility.md`). Only
  `XLA_FLAGS=--xla_gpu_enable_triton_gemm=false` with `NVIDIA_TF32_OVERRIDE=0` puts them in Float32.
- Earlier results: precision tables and time steps in `docs/dev/2026-10/2026-10-16-reactant-spectral-transform.md`,
  user documentation in `docs/src/architectures_gpu.md` ("Precision of matrix products on GPUs"). 10 years at T128L8
  are stable with TF32, with a mean surface pressure of 964 hPa instead of 975 hPa; the climate was not compared.
- The T512L24 climatology (`/p/tmp/maxgelbr/code/Speedy2/claude_climatology_2026-11-27/`, its `README.md`): two
  10-year runs, CUDA.jl and Reactant with TF32, give the differences in the table above (means of 2002 to 2009,
  all far outside the year-to-year variability). The Reactant run still warms at the end and its precipitation has
  alternating latitude bands (ring-to-ring roughness of the tropical zonal mean 1.77 against 0.11 mm/day) and
  lines along the meridians 90° and 180°. The control with all products in Float32 (`HIGHEST`, Triton GEMM off,
  `NVIDIA_TF32_OVERRIDE=0`) is running (Slurm 3673517 to 3673519), so that TF32 causes the warming is not shown
  yet. A short T32L8 test showed only the pressure deficit (−12.0 hPa). With output every 6 hours these runs are
  limited by the output: 5.1 to 5.4 simulated years per day with Reactant and TF32, 5.7 with CUDA.jl.

### 2. What a TF32 product does

Measured on an H100 and on the A40 of the login node (`probe_tf32_2.jl`), with the same result on both unless
noted.

- **Operands are rounded to nearest (ties away from zero) to 11 significant bits**, in plain and in batched
  products: the result of `I * x` equals `x` rounded that way bit for bit. Maximum relative error 2⁻¹¹ = 4.9e-4
  per operand. The earlier conclusion that operands are truncated (in the plan of 2026-10-16) is wrong.
- **The accumulation truncates.** With operands that are exact in TF32, sums of same-sign terms come out too
  small. H100: −6.5e-8 relative for 16 terms, −1.3e-7 to −2.9e-7 for 64 to 1024, −6.8e-7 for 4096. A40: −1.1e-7
  for 16 terms, −1.4e-6 for 1024, −3.0e-6 for 4096. Float32: below 1e-9 in the mean. Sums of mixed sign have no
  bias.
- `PrecisionConfig.HIGH` is the same as the default. `HIGHEST` is exact Float32.
- The systematic errors seen before come from rounding the *same* number the same way everywhere, which
  doesn't average out: the surface pressure over the oceans is one number, the l = 0 Legendre polynomial is one
  number, the zonal mean of a ring is one number per ring.

Both measurements agree with the sources. XLA inserts the PTX instruction `cvt.rna.tf32.f32` (round to nearest,
ties away) in front of every TF32 product of its Triton GEMMs since March 2025
(`round_f32_to_tf32_for_tf32_dot_pass.cc`); without it the tensor-core instruction drops the low 13 bits. cuBLAS
in TF32 mode rounds to nearest even. Tensor cores accumulate in binary32 with round towards zero (Fasi, Higham,
Mikaitis, Pranesh 2021; Khattak and Mikaitis 2025 for the H100). XLA's autotuner chooses Triton or cuBLAS per
product, so the rounding of ties can differ between products and XLA versions.

### 3. What can be set per product

- `Ops.dot_general` takes `precision_config` and `algorithm` per call (their defaults are the scoped values that
  `Reactant.with_config` sets). The four products of the transform can therefore have different precisions, and
  one product can be split into a Float32 part and a TF32 part.
- XLA has a **3×TF32 algorithm** (`ALG_DOT_TF32_TF32_F32_X3`, in Triton `tf32x3`): both operands are split into a
  high part that is exact in TF32 and the rest, and three TF32 products are added (high·high + high·low +
  low·high). Reactant's presets `DotGeneralAlgorithmPreset.TF32_TF32_F32` and `TF32_TF32_F32_X3` throw a
  `TypeError` (0.2.308, same code in 0.2.309: `DotGeneralAlgorithm` only takes `ReactantFloat` type parameters,
  `TF32` isn't one). With the attribute built by hand (`stablehloDotAlgorithmGet` with `MLIR.IR.Type(Reactant.TF32)`)
  it runs, plain and batched. Its rms relative error on the H100 is 1.1e-7 to 2.1e-7 for random operands, as
  Float32 (`HIGHEST`: 1.8e-7 to 2.5e-7), and 1.1e-6 to 2.0e-6 for the shapes of the DFT with data of mean 100,
  three to four times that of Float32 (3.6e-7 to 5.0e-7). `DotGeneralAlgorithmPreset.F32_F32_F32` works and
  equals `HIGHEST`. An algorithm can't be
  combined with a `precision_config` other than the default (StableHLO specification).
- A split written by hand must use bit operations. The arithmetic (Veltkamp) split `c = 8193x; high = c - (c - x)`
  is simplified to `high = x` by the optimizer, silently: the "three products by hand" then are three TF32
  products of the unsplit operands.

### 4. What the options cost

Time per product on an H100 (Slurm 3674768, `probe_timing.jl`): random operands with the shapes of the transform,
ten products per compiled program, the best of ten calls, one measurement each. The first number is for 2K = 80
columns, the second for 240 (the PrimitiveWet model with 8 layers transforms about 150 at once). Float32, 3×TF32
and the hybrid as multiples of the TF32 time. The hybrid here runs a sixteenth of the orders in a second,
Float32 product and removes the zonal mean for the forward DFT.

| Product | TF32 | Float32 (`HIGHEST`) | 3×TF32 | Hybrid |
|---|---|---|---|---|
| Legendre, T128 | 0.036 / 0.059 ms | 0.97× / 1.21× | 1.35× / 1.70× | 0.97× / 1.37× |
| Legendre, T256 | 0.124 / 0.341 ms | 1.22× / 1.23× | 1.95× / 2.39× | 1.02× / 1.14× |
| Legendre, T512 | 1.34 / 1.82 ms | 1.19× / 1.38× | 2.03× / 2.19× | 1.01× / 1.12× |
| Forward DFT, T128 | 0.073 / 0.131 ms | 1.31× / 1.49× | 2.07× / 2.51× | 1.45× / 1.76× |
| Forward DFT, T256 | 1.43 / 2.09 ms | 1.26× / 1.27× | 1.97× / 1.60× | 1.04× / 1.00× |
| Forward DFT, T512 | 10.6 / 22.9 ms | 2.40× / 1.20× | 2.67× / 1.33× | 1.35× / 0.98× |
| Inverse DFT, T128 | 0.077 / 0.135 ms | 1.35× / 1.69× | 2.12× / 2.64× | 1.13× / 1.44× |
| Inverse DFT, T256 | 1.91 / 2.10 ms | 1.13× / 1.30× | 1.30× / 1.61× | 0.92× / 1.02× |
| Inverse DFT, T512 | 21.5 / 22.9 ms | 1.11× / 1.22× | 0.95× / 1.33× | 0.69× / 0.99× |

- **Float32 costs up to 70 % per product, mostly 10 to 40 %** (one case 2.4×), not the factor of 7 of the peak
  throughputs. The products are batched with a thin right-hand side and mostly limited by reading the matrix.
- That leaves little room: anything that needs more than about 1.3 TF32 products per product is slower than
  Float32. **3×TF32 is slower than Float32 in 17 of the 18 cases.** The same on the A40 of the login node
  (`probe_tf32_2.jl`), where it is up to 5.6 times slower than TF32.
- **The hybrid costs about as much as TF32 from T256 on** (0.7 to 1.35 times, mostly within 15 %). At T128 its
  second small product costs more than Float32 for the whole product in three of six cases. There Float32 is
  cheap in absolute terms anyway.
- At T512 the DFT is about ten times as expensive as the Legendre transform.
- These are single measurements and they scatter: the forward DFT at T512 with TF32 takes 10.6 ms with 80 columns
  and 22.9 ms with 240, and the hybrid is faster than TF32 in places. XLA tunes its kernels per product. The time
  step of the model decides (phase 2).

### 5. Where the transform error comes from

CPU emulation: the transform as on Reactant (same matrices, same four products), operands rounded as TF32 does,
errors against the same transform in Float64. Fields from a `PrimitiveWetModel` at T64 with 8 layers after 40
days; the tables are for T64. A T128 state after 20 days gives the same picture: the same ranking of the variants
and the same orders of magnitude (logs `emulate_T64.log`, `emulate_T128.log`). The truncating accumulation is not
emulated.

Spectral → grid, rms error relative to the rms of the field:

| | Temperature | ln(surface pressure) | Humidity | Vorticity | Divergence |
|---|---|---|---|---|---|
| Float32 | 3.2e-7 | 2.7e-7 | 3.2e-7 | 2.5e-7 | 2.3e-7 |
| TF32 | 5.1e-4 | 2.7e-4 | 4.2e-4 | 3.9e-4 | 3.9e-4 |
| TF32, order m = 0 in Float32 | 5.9e-6 | 2.2e-6 | 8.2e-5 | 3.5e-4 | 3.9e-4 |
| TF32, orders m < 8 in Float32 | 1.8e-6 | 8.4e-7 | 4.4e-5 | 2.2e-4 | 3.3e-4 |
| TF32, orders m < 16 in Float32 | 1.1e-6 | 5.5e-7 | 2.7e-5 | 1.4e-4 | 2.6e-4 |
| 3×TF32 | 3.4e-7 | 3.6e-7 | 3.5e-7 | 2.6e-7 | 2.5e-7 |

Grid → spectral, relative error of the coefficients of the highest degrees (l > 32):

| | Temperature | ln(surface pressure) | Humidity | u·T′ | u·vorticity |
|---|---|---|---|---|---|
| Float32 | 6.7e-5 | 1.5e-4 | 3.3e-6 | 1.1e-6 | 4.0e-7 |
| TF32 | 1.8e-1 | 5.6e-1 | 8.1e-3 | 2.8e-3 | 8.4e-4 |
| TF32, order m = 0 in Float32, zonal mean removed | 1.5e-3 | 1.3e-3 | 8.9e-4 | 1.5e-3 | 5.9e-4 |
| TF32, orders m < 8 in Float32, zonal mean removed | 9.7e-4 | 8.9e-4 | 6.7e-4 | 1.0e-3 | 4.2e-4 |
| TF32, orders m < 8 in Float32, zonal mean not removed | 7.1e-2 | 1.7e-1 | 3.1e-3 | 1.4e-3 | 5.0e-4 |
| 3×TF32 | 1.2e-4 | 4.8e-4 | 3.5e-6 | 1.3e-6 | 4.1e-7 |

Findings:

1. **In grid space the TF32 error of fields with a large mean is almost all in the zonal mean.** The zonal mean
   of a ring is one operand of the inverse DFT and is rounded to 11 bits. Lowest-layer temperature: zonal-mean
   error up to 0.28 K, 0.086 K rms from ring to ring, while the rest of the error is 0.002 K. Logarithm of
   surface pressure: up to 6.7e-3 (0.67 % of the surface pressure), 2.6e-3 from ring to ring. The same at T128
   (0.30 K and 0.091 K, 6.7e-3 and 2.6e-3). These are latitude bands, as seen in the T512L24 precipitation. The lines along the meridians are not
   explained: at 0°, 90°, 180° and 270° the sines and cosines of the inverse DFT matrix are exactly 0 or ±1, on
   every ring, and have no rounding error, but the emulated error of a single transform is as large there as
   elsewhere. The matrix error is the part that doesn't change in time, so the lines may only show in time means.
2. **Going grid → spectral, TF32 leaks the large scales into the small ones.** The rounding error of every grid
   point is proportional to the field's value there, and it is white, so it lands on all coefficients. For
   temperature the highest degrees are 18 % wrong, for the logarithm of surface pressure 56 %.
3. **A hybrid removes both at little cost**: the lowest orders in Float32, and for the forward DFT the zonal mean
   subtracted before the TF32 product (it only belongs to m = 0). With m = 0 alone the zonal-mean errors are at
   the Float32 level (3e-4 K, 4e-6) and the grid errors of temperature and pressure drop 90 to 120 times. Without
   removing the zonal mean, Float32 for the low orders does not help the forward transform.
4. **What the hybrid can't remove is the 2e-4 to 5e-4 relative error of every coefficient of the fields without a
   dominant large scale** (vorticity, divergence, tendencies). It is unbiased noise proportional to each
   coefficient. Only three products (3×TF32) or Float32 remove it. Splitting only the data or only the matrix
   (two products) doesn't help: one of the two rounding errors stays.
5. The number of low orders in Float32 is a continuous knob between TF32 (none) and Float32 (all), with the cost
   growing in proportion.
6. Rounding both operands to n bits, the error falls as 2⁻ⁿ: 20 bits are within about four times Float32.
7. Float32 itself resolves the smallest scales of large-mean fields going grid → spectral only to 1e-4.

### 6. Literature

Read in the primary sources by the literature search for this plan, except Lang et al. (abstract only).

Reduced precision in spectral transforms and climate models:

- **Hatfield, Chantry, Düben, Palmer 2019** ([PASC '19](https://ora.ox.ac.uk/objects/uuid:297b5229-485e-456f-b254-63be87406e74)):
  half-precision Legendre transforms in IFS, emulating tensor cores. They had to keep "double-precision
  arithmetic for the m = 0 direct and inverse transforms", because the global mean in half precision caused
  "spurious zonally-symmetric patterns", and the model initialisation. With that (about 5 % of the calculations
  in double) the loss of skill was "not significant when compared with other error sources". The speed-up is
  from a cost model, not measured.
- **Chantry, Thornes, Palmer, Düben 2019** ([MWR](https://ora.ox.ac.uk/objects/uuid:d36a72e1-8a36-43c9-801b-53b9623a766f)):
  precision per total wavenumber in OpenIFS. Large scales need more precision than small ones, and on decadal
  time scales "half precision is still sufficient precision for everything except the global mean quantities".
  8 bits everywhere shifted the global-mean 500 hPa height by 42 m; double precision for wavenumber 0 alone
  removed that.
- **Váňa et al. 2017** ([MWR](https://doi.org/10.1175/MWR-D-16-0228.1)), **Düben et al. 2018**
  ([ECMWF Newsletter 157](https://www.ecmwf.int/sites/default/files/elibrary/2018/80963-progress-using-single-precision-ifs.pdf)),
  **Lang et al. 2021** ([QJRMS](https://doi.org/10.1002/qj.4181)): single precision in IFS. The Legendre
  polynomials and the vertical integration operators are precomputed in double precision; the Legendre transform
  is one of three sources of mass conservation error, handled with a global mass fixer.
- **Paxton et al. 2022** ([J. Climate](https://arxiv.org/abs/2104.15076)): SPEEDY at T30 runs with 12 significant
  bits in the whole code with negligible error; stochastic rounding mitigates stagnation. Their test for the same
  climate: grid-point Wasserstein distances between a low-precision ensemble and a control ensemble, against
  those between two control ensembles (five members of 10 years each).
- **Klöwer et al. 2020, 2022** ([JAMES](https://doi.org/10.1029/2020MS002246),
  [JAMES](https://doi.org/10.1029/2021MS002684)): Float16 shallow water model, made to work by rescaling the
  equations and a compensated time integration.
- **Ensemble consistency tests**: Baker et al. 2015 ([GMD](https://gmd.copernicus.org/articles/8/2829/2015/),
  principal components of global means from 151 one-year runs) and Milroy et al. 2018
  ([GMD](https://gmd.copernicus.org/articles/11/697/2018/), the same at time step 9).

Float32 accuracy from tensor cores:

- **3×TF32 in CUTLASS** ([example 27](https://github.com/NVIDIA/cutlass/blob/main/examples/27_ampere_3xtf32_fast_accurate_tensorop_gemm/27_ampere_3xtf32_fast_accurate_tensorop_gemm.cu)):
  "FP32 accuracy with 2x performance compared with CUDA Cores", on an A100 and for matrices of several thousand
  rows. Triton's accurate variant, the one XLA uses, is about level with cuBLAS in Float32 at 4000 rows on an A100
  and slower below about 700 ([PR 3234](https://github.com/triton-lang/triton/pull/3234),
  [PR 4934](https://github.com/triton-lang/triton/pull/4934)). NVIDIA's cuTENSOR documentation calls 3×TF32 "more
  precise than TF32, but less precise than float".
- **Peak throughput** (datasheets): TF32 is 2 times Float32 on the A40, 8 times on the A100, about 7 times on the
  H100. On a GPU with a ratio of 2, three TF32 products can't beat Float32 (Ootomo and Yokota 2022,
  [arXiv](https://arxiv.org/abs/2203.03341)).
- **Tensor core arithmetic**: Fasi, Higham, Mikaitis, Pranesh 2021 ([PeerJ CS](https://peerj.com/articles/cs-330/)),
  Khattak and Mikaitis 2025 ([arXiv](https://arxiv.org/abs/2512.07004)).

What this means for the plan: the hybrid of section 5 (m = 0, or the lowest wavenumbers, in the higher precision)
is what Hatfield et al. and Chantry et al. found necessary and sufficient in IFS, for the reason of finding 1.
Nobody has measured a speed-up of spectral transforms on tensor cores; the published ones are cost models.

### 7. Candidates

| | Candidate | Expected accuracy | Expected cost over TF32 |
|---|---|---|---|
| A | Float32 everywhere (`HIGHEST`), the reference | Float32 | +0 to 35 % of the time step |
| B | One-off transforms in Float32: initial conditions, orography, output | removes the initial pressure deficit | none |
| C | Hybrid, m = 0 only: the zonal mean bypasses the DFT products (a sum over the ring forward, added back after the inverse), the m = 0 Legendre transform is a small Float32 product | finding 3 | small, no second large product (not timed yet) |
| D | Hybrid, orders m < m_c in Float32 (C included) | findings 3 and 5 | per product mostly within 15 % of TF32 from T256 on for m_c = mmax / 16 (section 4) |
| E | 3×TF32, everywhere or for single products | within four times Float32 (section 3) | above Float32 on the H100 and the A40 (section 4) |
| F | Different precision per stage or direction (e.g. Legendre in Float32, DFT hybrid) | between | between |
| G | Unbiased rounding of what is left (stochastic rounding, or carrying the rounding error to the next time step) | noise as in C/D, no bias | small |

The working hypothesis for the investigation: **the long-term differences come from the rounding of the zonal
mean and the largest scales (findings 1 and 2), not from the unbiased noise on all coefficients (finding 4). If
so, candidate C or D with B gives the Float32 climate at a small fraction of the Float32 cost, without reaching
Float32 accuracy for every coefficient.** If it is wrong, the noise matters, and then only A or E qualify, which
on current evidence means Float32.

## Summary of changes

**The code change in the end** (2026-12-01, after the decisions of the user), all in the `SpectralTransform` on
Reactant:

- `full_precision::Bool = true`: the matrix products of the transform ask for the highest precision
  (`Reactant.PrecisionConfig.HIGHEST`) whatever the default of the device is; with `false` they use the default
  of `Reactant.with_config` (TF32 on Nvidia GPUs). One function, `dot_product`, in
  `SpeedyTransformsReactantExt.jl`.
- `dft_bands::Integer`: the truncated DFT with the east-west symmetry of the rings in bands of latitude rings
  (0: all rings padded to the longest, as before). Default `default_dft_bands`: the number of `DEFAULT_BANDS`
  (1 up to T128, 4 up to T512, 16 above), 0 with an odd number of longitudes on a ring.
- `legendre_bands::Integer`: the Legendre transform in bands of orders with the batch dimensions of the matrices
  last (0: one matrix of all orders, degrees and rings, as before). Default `default_legendre_bands`: the same
  numbers.
- The layouts of before (`dft_bands = 0`, `legendre_bands = 0`) are unchanged and still tested.
- Removed: the Fourier transform with FFTs on Reactant, and with it the keyword and field `fourier_dft`,
  `default_fourier_dft` and `DFT_MAX_TRUNCATION`. The truncated DFT is the Fourier transform on Reactant at
  every resolution. `fourier_dft` was part of the released `SpectralTransform` constructor (SpeedyTransforms
  1.0.1, SpeedyWeather 0.24.0), so this is a breaking change of an experimental keyword.
- Not in the code: `full_precision_orders` and `full_precision_inverse` (the hybrid). In the layout with bands
  it is slower than full precision and needs a validation of its climate that full precision doesn't.
- Files: `SpeedyTransforms/src/spectral_transform.jl` (fields, keywords, defaults), `fourier.jl` and
  `legendre.jl` (fallbacks for other architectures), `show.jl`, `SpeedyTransforms/ext/SpeedyTransformsReactantExt.jl`
  (sections "LEGENDRE IN BANDS OF ORDERS", "FOURIER AS TRUNCATED DFT IN BANDS OF LATITUDE RINGS WITH EAST-WEST
  SYMMETRY", comments PRECISION and LAYOUT OF THE MATRICES at the top), tests in
  `SpeedyWeather/test/reactant/test_transform.jl` and `SpeedyWeather/test/GPU/reactant.jl`, docs in
  `docs/src/speedytransforms.md` and `docs/src/architectures_gpu.md`. SpeedyTransforms is at `1.0.2+DEV`. The
  line for `CHANGELOG.md` needs the number of the pull request.

The investigation that led there, in phases with decision gates:

### Phase 0: is TF32 the cause, and how much is there to gain

1. **Attribution at T512L24.** Analyse the running `t512l24_reactant_highest` run (all products in Float32) with
   `compare_backends.jl` against the CUDA.jl and TF32 runs. *Gate:* if it also differs from CUDA.jl, precision is
   not what separates the two backends, and that has to be found first. If it agrees, TF32 is the cause, but not
   yet which products: those of the transform or those from raised kernels. A run with `HIGHEST` only (transform
   in Float32, raised products in TF32) on the configuration of step 4 separates the two.
2. **Speed budget on the H100.** Time step with TF32, `HIGHEST` and all products in Float32 for T64 to T512 with
   8 and 24 layers (the debug sweep of the benchmarks with a precision switch), without output and with the
   output of the production runs. The products alone are in section 4. *Gate:* where Float32 costs less than
   10 %, recommend Float32 there and stop.
3. **Census of the matrix products of a compiled time step**: dump the optimized program, list every
   `dot_general` with its precision and whether Triton or cuBLAS runs it. This shows what besides the transform is
   in TF32. If step 1 finds that those products matter, they need Float32 too: they are small, so the cost should
   be low, but their precision can only be set in the Enzyme-JAX pass that creates them, or by keeping them from
   being raised to a product.
4. **Does the TF32 climate difference show at the development resolutions**: ensembles with TF32 and with
   Float32 at T128L8 and T256L8 (these are also the reference and the control of phase 3). T128L8 runs at about
   2000 simulated years per day on an H100, T512L24 at 5 with output every 6 hours. If neither resolution shows a
   difference beyond the pressure deficit, the climate test has to move towards T512L24 and gets expensive.

### Phase 1: error budget inside the model (CPU)

1. Check the emulation against the GPU: emulated and real TF32 errors of the same transform must agree.
2. Capture the inputs of every transform of one PrimitiveWet time step and evaluate the candidates per call and
   per band of degree (extending `emulate_transform.jl`). This replaces the hand-picked fields of section 5 by what
   the model transforms, and chooses m_c.
3. Decide from 2 whether some inputs should lose a large mean at the call site.

### Phase 2: prototype the candidates on the GPU

1. In `SpeedyTransformsReactantExt.jl`, behind an option that is off by default: B, C and D. The matrices are
   split when the transform is constructed (slicing them in the traced program would copy them every step), the
   Float32 parts get `precision_config = HIGHEST`.
2. E for single products through the algorithm attribute, for the comparison.
3. Measure the transform error (as `precision_table.jl` of the 2026-10-16 work) and the time step on the H100,
   T128 to T512. *Gate:* candidates that miss speed criterion 2 are dropped.
4. **Performance evaluation: hybrid against TF32 and Float32**, all on one H100 per run, PrimitiveWetModel with
   its defaults:
   - the time step without output for T32 to T256 with 8 layers, T128 and T256 with 24 layers and T512 with 24
     layers, for TF32, Float32 (`HIGHEST`), all products in Float32, and the hybrid with 1, mmax/16 and mmax/8
     orders (`dev/time_step_speed.jl`: the time loop compiled once, 7 timed calls, the median);
   - the cost against the number of orders at T256L8, from 1 to all 256;
   - the transform alone, spectral → grid → spectral of 73 columns (`dev/time_transform.jl`);
   - the memory of the additional matrices and the compile times;
   - the speed of whole runs with output, from the ensemble runs of phase 3;
   - every timing job twice, to see the scatter between runs.

### Phase 3: climate with the candidates

1. At T128L8 and T256L8: a Float32 ensemble (members with perturbed initial conditions, 10 years each of which
   the first 2 are spin-up) for the internal variability, and the same for TF32 and each candidate left.
2. Compare zonal means of temperature, wind and humidity, surface pressure, precipitation, radiation at the top,
   kinetic energy spectra, the global budgets of mass and energy, and the ring-to-ring roughness of the zonal
   means. Statistics as in `compare_backends.jl`, with the Float32 ensemble as the null distribution.
3. Controls of the test: Float32 against Float32 must pass, TF32 must fail.
4. If the hybrids fail: run the model with emulated precision (operands rounded to n bits by bit operations,
   products in Float32) for n = 13 to 20 to find how many bits the climate needs.

*Gate:* the cheapest candidate that passes goes on. If none passes, the answer to the question is no, and the
recommendation is Float32.

### Phase 4: confirmation at T512L24

One 10-year run with the chosen candidate (about two days on an H100) against the existing CUDA.jl and Float32
runs, same analysis.

### Phase 5: decision and follow-up

A separate implementation plan for what is merged: the option and its default on Reactant, tests, docs. Report the
broken TF32 presets to Reactant (after your OK).

## Results

Scripts, logs and outputs in `/p/tmp/maxgelbr/code/claude_tf32_precision_2026-11-30/`: `dev/` (tests and timings
of the implementation), `climate/` (ensemble runs and their analysis), `tree_baseline/` (worktree of the base
revision) and `tree_hybrid1/` (copy of the code with the hybrid, `changes_vs_4902675aa.patch` in it) for the runs.

### Where this stands (2026-11-30, evening)

The question was whether a TF32-based transform can be almost as accurate as Float32, faster than Float32 and
give the same climate. The sections below are in the order of the work; in short:

- **TF32 changes the climate** at every resolution tested (+0.50 K at T128L8, +1.30 K at T256L8, +3 K at
  T512L24, with latitude bands in the precipitation and a pressure deficit).
- **A TF32 transform with the lowest orders in Float32** (`full_precision_orders`) removes the bands and most of
  the warming, but a warming remains that grows with the resolution (+0.19 K at T256L8). It comes from the
  transform of the humidity from spectral to grid: with that alone in Float32 the climate is that of Float32.
  An offset or scaling of the humidity doesn't remove it.
- **With the transform from spectral to grid in Float32** (`full_precision_inverse`, 8 orders) the climate is that
  of Float32 at T128L8 and T256L8, for a third to a half less than Float32 costs in today's layout.
- **Float32 itself can be made much cheaper**, in any precision: the Fourier transform with the east-west
  symmetry in bands of rings (`dft_bands`) and the Legendre transform in bands of orders (`legendre_bands`).
  The matrices need a third of the memory, and Float32 then costs 3 % (T512L24) to 11 % (T128L8) more than
  today's TF32 instead of 17 to 48 %. In this layout the hybrid is slower than Float32.
- Decided on 2026-12-01 (see "Decisions"): the hybrid is dropped, full precision and the bands are the
  defaults. Open: the T512L24 run with these defaults.

### The hybrid: `full_precision_orders` (phase 2.1)

`SpectralTransform(spectral_grid; full_precision_orders = n)`, 0 by default, only on Reactant. The orders m = 0
to n − 1 are transformed a second time, in the highest precision and with their own small copies of the
matrices made when the transform is constructed, next to the transform of all orders in the default precision.
The two only meet at the ends (third version, frozen in `tree_hybrid3/`):

- Grid → spectral: the zonal mean of every ring is summed in full precision and removed from the rings for both
  transforms. It is the order m = 0. The packed coefficients are gathered from the full-precision transform for
  the orders m < n and from the other for the rest.
- Spectral → grid: the coefficients of the orders m < n only go into the full-precision transform, the other
  gets zeros for them. The rings of both are added, the order m = 0 as one number per ring.
- With n = 1 the Fourier transform needs no second matrix product and nothing of the size of the grid is
  computed twice: one sum over the rings more, and two small Legendre transforms of the order m = 0.
- With n = mmax only the full-precision transform runs. With n = 0 the program is as before.

- Code: `SpeedyTransforms/ext/SpeedyTransformsReactantExt.jl` (the products), `SpeedyTransforms/src/spectral_transform.jl`
  (keyword, four new fields), `fourier.jl`, `legendre.jl`, `show.jl`.
- Unit tests: `SpeedyWeather/test/reactant/test_transform.jl`, testset "full_precision_orders": on the CPU
  backend the transform agrees with the CPU transform for 1, 3 and all orders, with the DFT and with FFTs. A wider
  version (`dev/test_hybrid_cpu.jl`: four grids, 0, 1, 3 and all orders) passes 256 of 256 tests.
  `SpeedyWeather/test/GPU/reactant.jl`, testset "Reactant GPU: full_precision_orders": with one order the global
  mean of a field with mean 250 is right to 1e-6 and the grid field to 2.5e-3 (A40: passes; without the option
  the errors are 4e-4 and 0.16).

### Emulation against the GPU (phase 1.1)

`dev/test_hybrid_gpu.jl`, A40, the fields of the T64 state of section 5 through the real transform. The errors
agree with the emulation to the two digits printed, e.g. temperature:

| | Grid → spectral, l > 32 | Spectral → grid, rms | Zonal mean: largest error, ring to ring |
|---|---|---|---|
| TF32 | 1.8e-1 | 5.1e-4 | 0.279 K, 0.086 K |
| `full_precision_orders = 1` | 1.5e-3 | 5.9e-6 | 3.3e-4 K, 8.4e-5 K |
| `full_precision_orders = 8` | 9.7e-4 | 1.8e-6 | 1.7e-4 K, 6.5e-5 K |
| `full_precision_orders = 64` (all) | 6.7e-5 | 3.2e-7 | 1.2e-4 K, 5.9e-5 K |
| Float32 (`HIGHEST`) | 6.7e-5 | 3.2e-7 | 1.2e-4 K, 5.9e-5 K |

So the emulation describes what the GPU does, and the implementation does what was planned. The third version
gives the same errors for 1, 8 and 16 orders (`dev/test_hybrid_gpu_T64_v3.log`). With all orders it is more
accurate than Float32 (grid → spectral, l > 32: 2.2e-5 against 6.7e-5; spectral → grid: 1.7e-7 against 3.2e-7),
because the zonal mean is removed before the products.

### Performance: hybrid against TF32 and Float32 (phase 2.4)

All on an H100, PrimitiveWetModel with its defaults, the compiled time loop without output timed 7 times
(`dev/time_step_speed.jl`, logs `dev/logs/v3-time-*.log`). The hybrid is the third version with
`full_precision_orders = 1`. The 7 calls of a job agree to 1 %, and so do different jobs on different nodes
(T256L8 with TF32: 2.267, 2.268 and 2.268 ms in three jobs).

Time step [ms]:

| | TF32 | Float32 (`HIGHEST`) | Hybrid | Float32 costs | Hybrid costs | Hybrid recovers of the gap |
|---|---|---|---|---|---|---|
| T32L8 | 0.194 | 0.209 | 0.209 | +8 % | +8 % | nothing |
| T64L8 | 0.351 | 0.372 | 0.374 | +6 % | +7 % | nothing |
| T128L8 | 0.701 | 0.819 | 0.780 | +17 % | +11 % | 33 % |
| T128L24 | 1.710 | 1.989 | 1.794 | +16 % | +5 % | 70 % |
| T256L8 | 2.268 | 3.050 | 2.409 | +34 % | +6 % | 82 % |
| T256L24 | 6.59 | 8.73 | 6.75 | +33 % | +2 % | 92 % |
| T512L24 | 35.1 | 51.8 | 36.5 | +48 % | +4 % | 92 % |

The transform alone, spectral → grid → spectral of 73 columns [ms] (`dev/time_transform.jl`):

| | TF32 | Float32 (`HIGHEST`) | Hybrid | Float32 costs | Hybrid costs |
|---|---|---|---|---|---|
| T128 | 0.231 | 0.337 | 0.276 | +46 % | +19 % |
| T256 | 1.175 | 2.044 | 1.325 | +74 % | +13 % |
| T512 | 7.42 | 14.39 | 7.93 | +94 % | +7 % |

- **Float32 costs more the higher the resolution**: 6 to 8 % of the time step up to T64, 17 % at T128, 34 % at
  T256 and 48 % at T512L24. The transform alone is 1.5 to 1.9 times slower.
- **The hybrid recovers most of that from T256 on** (82 % at T256L8) and a third to two thirds at T128. Up to T64
  it costs as much as Float32: there the time step is limited by the number of kernels, not by their size.
- All products in Float32 (Triton GEMM off, `NVIDIA_TF32_OVERRIDE=0`) cost the same as `HIGHEST` within 1 %
  (T32 to T256, first timing jobs `dev/logs/time-*.log`).
- **More than one order costs much more than the first.** With 8 orders at T128L8 the time step is 0.835 ms,
  above Float32, with 16 orders at T256 the transform takes 1.51 ms instead of 1.33 ms. The orders above m = 0
  need a second inverse DFT product with a result of the size of the grid. See "Future work" for a way around.
- Memory: the copies of the matrices for one order are 0.7 MB at T128, 2.6 MB at T256 and 10 MB at T512 (the
  matrices themselves 85 MB, 667 MB and 5.3 GB).
- Compile time: the same for the three (40 s at T128L8, 105 s at T256L8 for the time loop).
- With output the difference shrinks, as the output then takes most of the time: 10 years of T128L8 with output
  every 126 hours take 15.4 minutes with TF32, 16.3 with Float32 and 16.2 with the hybrid.

**With the transform from spectral to grid in Float32** (`full_precision_inverse = true`, fourth version,
`dev/logs/v4-time-*.log`, `v4b-time-*.log`), time step [ms] and cost over TF32:

| | TF32 | Float32 | 1 order + Float32 inverse | 8 orders + Float32 inverse | Recovers of the gap |
|---|---|---|---|---|---|
| T64L8 | 0.351 | 0.372 (+6 %) | 0.385 (+10 %) | | nothing |
| T128L8 | 0.701 | 0.819 (+17 %) | 0.825 (+18 %) | 0.861 (+23 %) | nothing |
| T128L24 | 1.710 | 1.989 (+16 %) | 1.895 (+11 %) | 1.944 (+14 %) | 16 % |
| T256L8 | 2.268 | 3.050 (+34 %) | 2.713 (+20 %) | 2.786 (+23 %) | 34 % |
| T256L24 | 6.59 | 8.73 (+33 %) | 7.69 (+17 %) | 8.03 (+22 %) | 33 % |
| T512L24 | 35.1 | 51.8 (+48 %) | 43.5 (+24 %) | 44.7 (+27 %) | 43 % |

("Recovers" for 8 orders.) So the variant that gives the Float32 climate in the direction experiments saves a
third to less than half of what Float32 costs from T256 on, and costs more than Float32 at T128L8 and below. 16
orders cost the same as 8 (0.860 and 2.793 ms at T128L8 and T256L8).

**Float32 only for the transform of the prognostic variables from spectral to grid, not for the wind** (option
1, `tree_exp2/`, `dev/logs/exp2*.log`): no gain as implemented. With one order 0.826, 2.773 and 7.42 ms at
T128L8, T256L8 and T256L24, against 0.825, 2.713 and 7.69 ms with the whole direction in Float32; with 8
orders 0.878, 2.912 and 7.99 ms, more than with the whole direction in Float32, because the wind then takes the
hybrid path of that direction with its additional products.

How the hybrid got there (first version in `tree_hybrid1/`, timings `dev/logs/time-*.log`): the first version
ran four additional small products and replaced parts of the results of the large ones. It cost +14 % at T128L8,
+18 % at T256L8 and +10 % at T512L24, hardly less than Float32 at T128. XLA's compiled program
(`XLA_FLAGS=--xla_dump_to`) showed why: two of the additions wrote arrays of the size of the grid, the rings
without their zonal means and the inverse DFT of the low orders. In the third version the first is part of the
kernel that gathers the rings anyway, and the second is one number per ring for m = 0.

### Matrix products of a time step (phase 0.3)

From XLA's compiled program of the PrimitiveWet time loop (T32L8, `dev/dump_step/`): six matrix products per time
step, all run by XLA's Triton GEMM. Four are the transform's. The other two come from the semi-implicit time
stepping, raised from loops: an 8 × 8 product of the vertical operators and an 8 × 8 matrix applied to all
spectral coefficients. These two stay in TF32 with `HIGHEST` and with the hybrid.

### Climate at T128L8 (phases 0.4 and 3)

`climate/run_ensemble.jl`: the default PrimitiveWetModel, 10 members per configuration that differ in a random
perturbation of the initial vorticity (within ± 0.1 %), 10 years each, output every 126 hours on the rings of the
model grid. Means over the last 8 years per member (`member_means.jl`). Two ensembles are compared with
permutation tests (`compare_ensembles.jl`, reports in `climate/reports/`): p is the fraction of 2000 random
reassignments of the 20 members to two groups with a difference at least as large. The reference is the ensemble
with Float32 transforms (`HIGHEST`).

Difference of the global means to the Float32 ensemble, p in brackets:

| | Float32 | TF32 | Hybrid, 1 order | Hybrid, 8 orders | All products Float32 | Float32, members 6-10 minus 1-5 |
|---|---|---|---|---|---|---|
| Surface air temperature [K] | 12.474 °C | +0.504 (0.000) | +0.036 (0.003) | +0.025 (0.012) | −0.007 (0.45) | −0.002 (0.89) |
| Precipitable water [kg/m²] | 24.965 | +1.179 (0.000) | +0.049 (0.074) | +0.031 (0.27) | −0.023 (0.47) | +0.041 (0.31) |
| Precipitation [mm/day] | 2.606 | +0.075 (0.000) | +0.006 (0.001) | +0.004 (0.033) | 0.000 (0.88) | −0.002 (0.50) |
| Mean sea-level pressure [hPa] | 1001.467 | −11.757 (0.000) | −0.009 (0.000) | −0.003 (0.082) | +0.001 (0.36) | −0.002 (0.28) |
| Zonal-mean temperature, all layers [K] | −19.383 °C | +0.474 (0.000) | +0.034 (0.001) | +0.025 (0.005) | −0.004 (0.60) | +0.003 (0.74) |
| Zonal-mean zonal wind, all layers [m/s] | 8.151 | +0.379 (0.000) | −0.017 (0.60) | −0.041 (0.15) | −0.006 (0.89) | +0.087 (0.016) |

Ring-to-ring roughness of the zonal mean (root mean square of a ring's zonal mean minus the mean of its two
neighbours), mean ± standard deviation over the members:

| | Float32 | TF32 | Hybrid, 1 order | Hybrid, 8 orders |
|---|---|---|---|---|
| Precipitation [mm/day] | 0.0255 ± 0.0006 | 0.2473 ± 0.0015 | 0.0250 ± 0.0008 | 0.0254 ± 0.0005 |
| Mean sea-level pressure [hPa] | 0.1171 ± 0.0006 | 0.4142 ± 0.0172 | 0.1172 ± 0.0005 | 0.1170 ± 0.0009 |
| Precipitable water [kg/m²] | 0.0272 ± 0.0003 | 0.0367 ± 0.0006 | 0.0273 ± 0.0004 | 0.0273 ± 0.0004 |

- **TF32 changes the climate at T128L8 too**: half a degree warmer, 5 % more water vapour, 3 % more
  precipitation, 12 hPa less pressure, and latitude bands in the precipitation (ten times the roughness). The
  warming is largest in the tropical middle troposphere (+1.2 K), the top layer cools, the upper-level wind
  increases by up to 1 m/s (`band_differences.jl`). At T512L24 the warming was 3 K.
- **The hybrid removes the bands and the pressure deficit completely and 93 % of the warming**, with one order
  (first version of the hybrid) as with eight.
- **A warming of about 0.03 K remains** with the hybrid, the same in all layers, with 0.2 % more precipitation.
  It is small but not chance (p = 0.003 and 0.012 in two independent ensembles), and eight orders instead of one
  don't remove it. It therefore doesn't come from the lowest orders but from the rounding that the hybrid leaves:
  the unbiased relative error of all other coefficients (finding 4 of section 5).
- **The two products outside the transform don't matter**: all products in Float32 gives the same climate as
  Float32 transforms.
- The control (two halves of the Float32 ensemble) shows one of twelve tests below 5 %, the zonal wind, as
  expected by chance.

**Where the remaining warming comes from.** Three more ensembles at T128L8, 10 members each, differences to the
Float32 ensemble with p in brackets: the third version of the hybrid with one order (`t128l8_hybrid1v3`), and the
same with all matrix products of one direction of the transform in Float32 (`t128l8_hybrid1inv`,
`t128l8_hybrid1fwd`, code in `tree_exp/`).

| | Hybrid, 1 order (third version) | Spectral → grid in Float32 | Grid → spectral in Float32 |
|---|---|---|---|
| Surface air temperature [K] | +0.035 (0.002) | +0.003 (0.68) | +0.034 (0.005) |
| Precipitable water [kg/m²] | +0.047 (0.079) | −0.001 (0.99) | +0.052 (0.093) |
| Precipitation [mm/day] | +0.005 (0.011) | +0.001 (0.69) | +0.004 (0.034) |
| Mean sea-level pressure [hPa] | −0.007 (0.001) | −0.005 (0.014) | −0.003 (0.092) |
| Zonal-mean temperature, all layers [K] | +0.035 (0.001) | +0.003 (0.65) | +0.034 (0.001) |
| Rms of the difference of the precipitation maps [mm/day], 95 % quantile for random members 0.070 | 0.089 (0.000) | 0.086 (0.000) | 0.073 (0.004) |

- **The warming comes from the transform from spectral to grid.** With that direction in Float32 it is gone, with
  the other direction in Float32 it is unchanged. The third version of the hybrid has the same warming as the
  first (0.035 and 0.036 K).
- A likely mechanism: after the hybrid the grid-point values still carry the rounding of the largest coefficients
  of every other order as noise of the same size everywhere, in humidity about 1e-4 of the largest values of a
  layer. Where the humidity is small that is a large relative error, and the model doesn't respond linearly to
  it: negative humidity is set to zero right after the transform (`hole_filling!`), and condensation starts at a
  threshold. Noise then adds water and heating on average, with every time step. This also fits the growth with
  the resolution (more time steps per day). Not tested further.
- **A second, smaller effect comes from the other direction**: with one order the precipitation maps differ from
  Float32 by more than chance, in all three ensembles that have only one order in the transform from grid to
  spectral. The difference is in the tropics (squared difference twice to three times that expected from the
  spread of the members within 20° of the equator, as expected elsewhere) and at zonal wavenumbers 1 to 3
  (`map_pattern.jl`). It is not there with eight orders (0.061, p = 0.33) and much weaker with that direction in
  Float32. The planetary waves need to be among the orders in full precision.
- The pressure difference that remains with the inverse in Float32 is 0.5 Pa.

**Consequence: a second option, `full_precision_inverse`** (fourth version, `tree_hybrid4/`): all matrix products
of the transform from spectral to grid in the highest precision, the other direction with
`full_precision_orders`. The candidate is now `full_precision_orders = 8, full_precision_inverse = true`.

**The candidate has the Float32 climate at T128L8** (`t128l8_hybrid8i`, 10 members, difference to the Float32
ensemble with p in brackets): surface air temperature −0.005 K (0.52), precipitable water −0.034 kg/m² (0.23),
precipitation −0.002 mm/day (0.23), zonal-mean temperature −0.006 K (0.40), zonal-mean zonal wind −0.027 m/s
(0.35), mean sea-level pressure −0.003 hPa (0.036, 0.3 Pa). The maps don't differ by more than the members do
among themselves (p of the rms differences 0.54 to 0.99, precipitation 0.058 mm/day against 0.068 for random
members).

### Climate at T256L8

As at T128L8, with 5 members per configuration (single-member jobs, 10 years take 66 minutes with TF32 and 79
with Float32, with the output).

| | Float32 | TF32 minus Float32 (p) | Hybrid, 1 order, minus Float32 (p) |
|---|---|---|---|
| Surface air temperature [K] | 13.438 °C | +1.303 (0.005) | +0.193 (0.006) |
| Precipitable water [kg/m²] | 26.874 | +2.973 (0.002) | +0.389 (0.007) |
| Precipitation [mm/day] | 2.738 | +0.131 (0.005) | +0.021 (0.007) |
| Mean sea-level pressure [hPa] | 1001.357 | −3.118 (0.004) | −0.027 (0.003) |
| Zonal-mean temperature, all layers [K] | −18.386 °C | +1.099 (0.002) | +0.189 (0.004) |
| Zonal-mean zonal wind, all layers [m/s] | 8.328 | +0.785 (0.004) | +0.050 (0.30) |
| Ring-to-ring roughness of the precipitation [mm/day] | 0.0234 ± 0.0002 | 0.4097 ± 0.0012 with TF32 | 0.0281 ± 0.0008 with the hybrid |

The hybrid is the third version with one order, 4 members: the fifth ended with NaN in September of its tenth
year and is left out (see below).

- **The effect of TF32 grows with the resolution**: +0.50 K at T128L8, +1.30 K at T256L8, +3.0 K at T512L24, a
  factor of 2.3 to 2.6 per doubling. The number of time steps per day doubles too, which fits an error that is
  added with every time step. The same pattern as at T128: most in the tropical middle troposphere (+2.2 K), 11 %
  more water vapour, the top layer colder.
- The pressure deficit is smaller here (3.1 hPa, 11.8 at T128): it depends on how a few constants happen to round.
- The two halves of the Float32 ensemble don't differ (all p > 0.19).
- **With the hybrid a warming of 0.19 K remains at T256L8**, 15 % of that of TF32, where it was 0.036 K and 7 % at
  T128L8. It has the pattern of the TF32 warming (most in the tropical middle troposphere, 1.4 % more water
  vapour), and the precipitation is slightly rougher from ring to ring than with Float32. So what the hybrid
  leaves grows with the resolution faster than what it removes, and is no longer small at T256.
- **The warming comes from the transform from spectral to grid at T256L8 too** (5 members each,
  `t256l8_hybrid1inv`, `t256l8_hybrid1fwd`): with that direction in Float32 the difference to Float32 is −0.004 K
  (p = 0.82), +0.024 kg/m² (0.23), −0.002 mm/day (0.34) and +0.001 hPa (0.89); with the other direction in Float32
  it stays at +0.176 K (p = 0.004), +0.360 kg/m² and +0.019 mm/day.
- **One of the five hybrid members ended with NaN** (member 3, 2009-09-08, after 9.7 years). The output every
  126 hours shows nothing unusual up to five days before (coldest temperature −99 °C over the South Pole in the
  two uppermost layers, strongest wind 84 m/s, as in the weeks before). None of the 5 Float32 and 5 TF32 members
  failed. The extremes of all 15 runs are the same (`extremes.jl`: coldest snapshot −104 to −110 °C, once −117 °C
  with TF32, strongest wind 89 to 93 m/s), so nothing shows the hybrid closer to an instability. The 10 runs with
  one direction in Float32, which all use the hybrid in the other, finished without NaN: one failure in 25 runs
  at T256L8 so far.

**The candidate has the Float32 climate at T256L8 too** (`t256l8_hybrid8i`, 5 members, all without NaN):

| | Float32 | Candidate minus Float32 | p | Rms of the difference of the maps (95 % for random members) | p |
|---|---|---|---|---|---|
| Surface air temperature [K] | 13.438 °C | −0.013 | 0.46 | 0.118 (0.136) | 0.37 |
| Precipitable water [kg/m²] | 26.874 | −0.015 | 0.65 | 0.211 (0.246) | 0.47 |
| Precipitation [mm/day] | 2.738 | −0.001 | 0.56 | 0.115 (0.160) | 0.71 |
| Mean sea-level pressure [hPa] | 1001.357 | +0.003 | 0.53 | 0.192 (0.226) | 0.38 |
| Zonal-mean temperature, all layers [K] | −18.386 °C | −0.007 | 0.65 | 0.063 (0.072) | 0.11 |
| Zonal-mean zonal wind, all layers [m/s] | 8.328 | −0.009 | 0.85 | 0.147 (0.189) | 0.32 |

**The wind doesn't need the Float32 inverse** (option 1, `t128l8_hybrid8ip` with 10 members and
`t256l8_hybrid8ip` with 5, code in `tree_exp2/`: the transform from spectral to grid in Float32 only for the batch
of the prognostic variables, the batch of the wind and the pressure gradient as hybrid with 8 orders). Both have
the Float32 climate: surface air temperature −0.013 K (p = 0.21) at T128L8 and +0.006 K (0.74) at T256L8,
precipitable water −0.030 (0.28) and +0.018 kg/m² (0.50), all other global means and all maps p > 0.2. The warming
of the hybrid therefore comes from the grid-point values of vorticity, divergence, temperature, pressure or
humidity.

**An offset for the humidity** (asked by the user: take a constant out before the transform and add it
afterwards, possibly with a scaling per variable). For the transform from spectral to grid a constant offset is
the coefficient l = m = 0, a part of the order m = 0 that `full_precision_orders = 1` transforms exactly (in both
directions, for every column, so that the batches of fused variables are no problem). It is therefore bounded by
the hybrid, which leaves the warming. Measured on the humidity of a T128L8 state on the A40
(`dev/probe_humidity_offset.jl`), error of the grid-point values against Float64, layers 4 to 8 (the upper three
hold almost no water):

| | Rms error / rms of the layer | Points with an error above 1 % of the local value | Ring-to-ring rms of the zonal-mean error (lowest layer) |
|---|---|---|---|
| TF32 | 2.7e-4 to 5.7e-4 | 2.6 to 9.3 % | 3.3e-4 |
| TF32 + offset | 2.0e-4 to 2.3e-4 | 1.8 to 4.8 % | 2.8e-4 |
| TF32 + offset + scaling to a largest coefficient of 1 | 1.6e-4 to 1.9e-4 | 1.6 to 3.4 % | 2.7e-4 |
| Hybrid, 1 order | 0.7e-4 to 1.1e-4 | 0.1 to 0.9 % | 1.4e-6 |
| Hybrid, 8 orders | 0.4e-4 to 0.8e-4 | 0.01 to 0.6 % | 1.4e-6 |
| Float32 | 4e-7 to 5e-7 | none | 2.4e-7 |

The offset removes a third to a half of the error (the global mean holds 60 to 70 % of the variance of these
layers), leaves the latitude bands, and is 2 to 3 times worse than the hybrid with one order. The scaling makes
no systematic difference, as TF32 rounds relative to every number. In the three uppermost layers nothing but
Float32 helps: there three quarters of the variance are in the orders m > 0.

**It is the humidity.** Two ensembles at T256L8, 5 members each, hybrid with 8 orders and the transform from
spectral to grid in Float32 only for the humidity (`t256l8_hybrid8q`) or only for vorticity, divergence,
temperature and pressure (`t256l8_hybrid8nq`), code in `tree_exp3/`. Difference to the Float32 ensemble, p in
brackets:

| | Float32 inverse for the humidity only | Float32 inverse for all but the humidity | Hybrid, 1 order (for comparison) |
|---|---|---|---|
| Surface air temperature [K] | −0.022 (0.22) | +0.167 (0.005) | +0.193 (0.006) |
| Precipitable water [kg/m²] | −0.013 (0.51) | +0.328 (0.005) | +0.389 (0.007) |
| Precipitation [mm/day] | −0.002 (0.47) | +0.019 (0.005) | +0.021 (0.007) |
| Mean sea-level pressure [hPa] | +0.004 (0.25) | −0.024 (0.004) | −0.027 (0.003) |
| Zonal-mean temperature, all layers [K] | −0.019 (0.16) | +0.163 (0.003) | +0.189 (0.004) |
| Zonal-mean zonal wind, all layers [m/s] | +0.028 (0.45) | +0.002 (0.95) | +0.050 (0.30) |

- With the humidity alone in Float32 the warming is gone, with everything else in Float32 it is all there
  (+0.17 K of the hybrid's +0.19 K). The rounding of the grid-point humidity is the cause, as suspected from the
  mechanism (noise where the humidity is small, hole filling and condensation thresholds).
- With the humidity alone in Float32 the maps of the zonal-mean temperature and wind differ slightly more from
  Float32 than random members do (rms 0.071 K against 0.069 K, p = 0.039; 0.177 m/s against 0.169 m/s,
  p = 0.031), two of twelve tests: at most a small remainder from the other variables.
- **A treatment of the humidity alone doesn't pay any more**, although it would be enough for the climate. It
  needs Float32 accuracy for the humidity's inverse transform (the offset is far from it), i.e. a second product
  with the same matrices for a few columns, next to a hybrid for the other variables. With the bands the hybrid
  costs more than Float32 (below), so a transform that is Float32 for all variables is both simpler and at
  least as fast.

### T512L24 (phase 4)

Single runs of 10 years in calendar years (`t512/`, analysis with `yearly_means.jl` of
`/p/tmp/maxgelbr/code/Speedy2/claude_climatology_2026-11-27/` and `t512/yearly_table.jl`), against the runs of that
folder: CUDA.jl (Float32), Reactant with TF32 and Reactant with Float32 transforms in the layout of before. Global
mean surface air temperature [°C] per year, state of 2026-12-01:

| | Year 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| CUDA.jl, Float32 | 13.16 | 13.88 | 14.24 | 14.30 | 14.44 | 14.57 | 14.45 | 14.52 | 14.43 | 14.38 |
| Reactant, Float32 | 13.12 | 13.86 | 14.23 | 14.31 | 14.33 | 14.41 | | | | |
| Reactant, TF32 | 13.87 | 15.67 | 16.54 | 17.05 | 17.35 | 17.48 | 17.69 | 17.68 | 17.81 | 17.87 |
| Hybrid, 1 order (`t512l24_hybrid1`, stopped after 6 years) | 13.26 | 13.84 | 14.16 | 14.41 | 14.49 | 14.53 | | | | |
| Hybrid, 8 orders + Float32 inverse (`t512l24_hybrid8i`) | 13.15 | 13.80 | 14.18 | 14.38 | | | | | | |
| Final defaults (`t512l24_default`, stopped in year 3) | 13.11 | 13.73 | | | | | | | | |

- TF32 is 3 K warmer from the fourth year on, with 28 % more water vapour (36.7 against 28.6 kg/m²), 19 % more
  precipitation and a mean sea-level pressure 12.2 hPa lower.
- Both hybrids are within the differences between the two Float32 runs (up to 0.16 K in a year): mean of the
  years 3 to 6 14.40 °C with one order, 14.39 °C with CUDA.jl and 14.32 °C with Reactant in Float32. A single
  run can't resolve a warming of 0.1 K; the warming of the hybrid with one order of +0.19 K at T256L8 is not
  several times larger at T512L24, as the growth from T128L8 to T256L8 suggested.
- The run with the final defaults (`t512l24_default`, Slurm 3695020: full precision, four bands of rings and of
  orders) was stopped by the user on 2026-12-01 in its third year (9.1 and 9.7 SYPD with 6-hourly output, no
  NaNs). Its two complete years, both still spin-up, are with the Float32 runs and not with TF32:

  | Global mean, year 1 / year 2 | CUDA.jl, Float32 | Reactant, Float32 | Final defaults | Reactant, TF32 |
  |---|---|---|---|---|
  | Surface air temperature [°C] | 13.16 / 13.88 | 13.12 / 13.86 | 13.11 / 13.73 | 13.87 / 15.67 |
  | Water vapour column [kg/m²] | 24.23 / 27.08 | 24.22 / 27.04 | 24.08 / 26.83 | 25.90 / 31.79 |
  | Precipitation [mm/day] | 2.70 / 2.80 | 2.70 / 2.80 | 2.69 / 2.77 | 2.93 / 3.23 |
  | Mean sea-level pressure [hPa] | 1001.49 / 1001.36 | 1001.50 / 1001.36 | 1001.49 / 1001.37 | 989.55 / 989.25 |

  The pressure agrees to 0.01 hPa (TF32: 12 hPa lower). In the second year the run is 0.13 to 0.15 K colder and
  has 0.2 kg/m² less water vapour than the two Float32 runs, which agree to 0.02 K in that year and differ by up
  to 0.17 K in later years; the two hybrids are 0.02 to 0.08 K below them in the second year. One run and two
  years of spin-up can't tell whether that is the different trajectory of another rounding or a small offset;
  the years 3 to 6 that the other runs were compared on were not run. The run can be continued from the restart
  file of its second year.

### Memory of the DFT at high resolution

Computed from the shapes of the matrices (analysis and synthesis together, Float32, octahedral Gaussian grid
with quadratic truncation); the row of T512 is what the transform reports. 10 km is the grid spacing at the
Equator; with 10 km as half the shortest wavelength the truncation would be T2004 (291 GB padded, 81 GB in 4
bands).

| Truncation | Rings | Spacing at the Equator | Padded | Symmetry, 1 band | 4 bands | 8 bands | Legendre, 4 bands |
| ---------- | ----- | ---------------------- | ------ | ---------------- | ------- | ------- | ----------------- |
| T512       | 768   | 26 km                  | 4.9 GB | 2.4 GB           | 1.4 GB  | 1.2 GB  | 0.21 GB           |
| T1024      | 1536  | 13 km                  | 38.9 GB | 19.4 GB         | 10.8 GB | 9.6 GB  | 1.7 GB            |
| T1331      | 1996  | 10 km                  | 85 GB  | 43 GB            | 24 GB   | 21 GB   | 3.7 GB            |

### DFT against FFTs at T1024

`DFT_MAX_TRUNCATION` was raised to 1024 on the user's request without a measurement above T512. Timings on an
H100 with the final code (`dev/time_dft_vs_fft.jl`: the transform alone, 73 columns; `dev/time_step_final.jl`
with `CONFIGS=dft` and `fft`: a time step of the `PrimitiveWetModel` at T1024L8; logs `dev/logs/dftfft-*`).

The transform alone at T1024 (there and back, 73 columns, full precision), by the number of bands of rings and
of orders:

| Bands (rings + orders) | Round trip | DFT matrices | Legendre matrices | Compiled in |
| ---------------------- | ---------- | ------------ | ----------------- | ----------- |
| 2 + 2                  | 49.5 ms    | 13.4 GB      | 2.2 GB            | 90 s        |
| 4 + 4 (default)        | 41.6 ms    | 10.8 GB      | 1.7 GB            | 98 s        |
| 8 + 8                  | 38.3 ms    | 9.6 GB       | 1.5 GB            | 113 s       |
| 16 + 16                | 36.5 ms    | 9.0 GB       | 1.4 GB            | 154 s       |

At T512 the same transform takes 6.63 ms with 4 + 4 bands: T1024 costs 6.3 times as much (8 times the
arithmetic, 4 times the grid points). More bands still gain at T1024 in the transform alone (8 % with 8, 12 %
with 16); at T512 the 4 % of 8 bands did not show in the time step.

Accuracy at T1024 (`dev/check_dft_cpu.jl`, the default transform on the H100 against the transform on the CPU
with FFTW for the same input, Float32, coefficients with a spectrum decaying as l^-2): a field with a mean of
250 and a standard deviation of 2.9 differs by 1.3e-4 rms (1.1e-3 at most) after spectral → grid and its
coefficients by 6e-5 at most (the largest is 890) after grid → spectral; a field with zero mean by 8e-7 of its
standard deviation. That is the rounding of Float32 in both transforms (TF32 would be 0.1 in the first number).

The timing script also reports how much its random coefficients change in 35 more round trips: 17 % of the
largest at T512, 74 % at T1024. That is the input, not the DFT: the coefficients are white noise up to the
truncation, and the highest degrees of white noise are not kept by a round trip on the octahedral grid with the
linear Legendre shortcut. The transform on the CPU does the same in Float32 and in Float64
(`dev/roundtrip_drift_cpu.jl`: 4e-7 per round trip at T64, 3e-4 at T256, worst at the highest degree and
orders around a third of the truncation).

A time step of the `PrimitiveWetModel` at T1024L8 (20 steps per program, full precision, `dev/logs/dftfft-step-*`):

| Bands (rings + orders) | Time step | Compiled in | Host memory of the job |
| ---------------------- | --------- | ----------- | ---------------------- |
| 4 + 4                  | 62.8 ms   | 2010 s      | 33 GB                  |
| 8 + 8                  | 59.0 ms   | 2023 s      | 20 GB                  |
| 16 + 16                | 55.4 ms   | 2042 s      | 12 GB                  |
| 32 + 32                | 55.8 ms   | 2119 s      |                        |

The model fits on the H100 with the DFT at T1024L8 and stays finite. Unlike at T512, more bands also pay in
the time step here (6 % per doubling, as in the transform alone), and they cost nothing in the compilation.
The default above T512 is therefore 16 bands (`DEFAULT_BANDS = (128 => 1, 512 => 4)`, `DEFAULT_BANDS_ABOVE =
16`; it was 8 up to T1024 in the commit that removed the FFTs). 32 bands gain nothing more at T1024, neither
in the time step nor in the transform alone (37.2 ms there and back against 36.5 ms with 16, and it compiles
in 294 s instead of 154 s).

The FFTs were not timed: the compilation of the transform alone at T512 with 768 FFTs per direction had not
finished after more than an hour (49 s with the DFT), and the user removed the FFTs on Reactant in between.

### Bands of orders on the GPU architecture

The user asked whether the banded Legendre transform could be used on the regular GPU architecture (CUDA.jl with
KernelAbstractions kernels for the Legendre transform, cuFFT with CUDA graphs for the Fourier transform) as
well. Probe `dev/probe_gpu_legendre_gemm.jl` on an H100, 73 columns, Float32: the transform as it is, its
Legendre stages alone, and the matrix products that a banded Legendre transform would do, with cuBLAS
`gemm_strided_batched!` on random matrices of the shapes of the bands (without the gathers and the north/south
sums around them). Times in ms, spectral → grid / grid → spectral:

| | T128 | T256 | T512 |
| --- | --- | --- | --- |
| Transform as it is, there and back | 2.24 | 6.95 | 27.9 |
| of that: Legendre kernels | 0.10 / 0.13 | 0.73 / 1.10 | 6.06 / 9.01 |
| of that: the rest (Fourier) | 1.19 / 0.82 | 2.95 / 2.17 | 7.21 / 5.66 |
| cuBLAS batched products, 1 band of orders | 0.05 / 0.06 | 0.16 / 0.24 | 0.98 / 1.21 |
| cuBLAS batched products, 4 bands | 0.07 / 0.07 | 0.15 / 0.17 | 0.64 / 0.76 |
| cuBLAS batched products, 8 bands | 0.12 / 0.13 | 0.17 / 0.18 | 0.62 / 0.67 |
| For comparison: whole transform on Reactant, bands, full precision, there and back | 0.28 | 1.22 | 6.4 |

- The products are 2 (T128) to 10 times (T512) faster than the kernels, which read the polynomials once per
  column where a matrix product reuses them for all columns. At T512 the Legendre kernels are 15 of the 28 ms.
- The Fourier stage of the GPU architecture alone takes longer than the whole transform on Reactant at all three
  resolutions, so the DFT in bands is a candidate there too, not only the Legendre transform.
- cuBLAS computes these products in Float32 with the default math mode of CUDA.jl (relative error 1.3e-6
  against Float64 for operands with a large mean, as on the CPU; 7.9e-5 with `FAST_MATH`, which is TF32;
  `dev/check_cublas_precision.jl` on an A40), so the precision problem of XLA's default doesn't carry over.
- The polynomials of 4 bands (213 MB at T512) would replace the two copies the GPU architecture holds (405 MB).
- Backend-agnostic with one call: `NNlib.batched_mul!` dispatches to `CUBLAS.gemm_strided_batched!` (CUDA),
  `rocBLAS.gemm_batched!` (AMDGPU) and `MPS.matmul!` on 3D arrays (Metal, Float32) through NNlib's own
  extensions (read in NNlib 0.9.60), with a loop of `mul!` over the batch as fallback for any other array. On
  CUDA it is as fast as the direct call and gives the same result (A40, the shapes of a band at T512: 0.632
  against 0.634 ms; the fallback 3.5 ms; `dev/probe_nnlib_batched_mul.jl`). On AMD and Apple GPUs it was not
  run. The user asked for this: "no way to have it agnostic of the backend ... or with just minimal extra code?"
- Not measured: the gathers into the layout of the bands and the sums around the products (their own kernels
  without XLA to fuse them), the products with rocBLAS and on Metal, and whether cuBLAS calls can be recorded
  into the CUDA graphs of the Fourier stage.

### A cheaper Fourier stage: east-west symmetry and ring bands (`dft_bands`)

The transform from spectral to grid needs Float32, and no way was found to get its accuracy from TF32 products for
less than a Float32 product costs: three TF32 products are needed and cost more (section 4), a split of only
the data or only the matrix leaves half of the error (section 5), more orders in full precision converge too
slowly (0.036 K with one order, 0.025 K with eight), and a product for the humidity alone costs almost as much as
one for all variables, because the cost of the DFT product is that of its matrix. What can be done instead is to
make the Fourier stage itself cheaper, in any precision:

- **East-west symmetry.** The points of a ring are symmetric in longitude about an axis. The sums of the two
  points of a pair only need cosines, the differences only sines, so the DFT matrix of a ring becomes two of a
  quarter of its size. The Legendre transform uses the north-south symmetry in the same way.
- **Bands of rings.** The truncated DFT pads all rings to the longest and to all orders. On the octahedral grid
  the rings near the poles are much shorter and need fewer orders: the padded product does about 2.2 times the
  work the rings need at T256. In bands of consecutive rings, each padded to its own longest ring and highest
  order, most of that is saved.

**Correction (17:30): the following probe is misleading and its speed-ups are not real.** Its operands had the
batch dimension first, a layout XLA handles badly, which made its reference ("today") far slower than today's
product is in the transform (18.9 ms for one product at T512, where the whole round trip of the transform takes
7.4 ms). In the transform the new layout is not faster so far, see the timings below the table.

Time of one product of the shape of the inverse DFT on an H100 (`dev/probe_dft_layouts.jl`, Slurm 3684532, random
operands, octahedral Gaussian grid, 4 bands, ten products per program; as multiples of today's product in TF32):

| | Columns | Today, TF32 | Today, Float32 | Symmetric, TF32 | Bands, TF32 | Both, TF32 | Both, Float32 |
|---|---|---|---|---|---|---|---|
| T128 | 66 | 0.065 ms | 1.30× | 0.66× | 0.66× | 0.58× | 0.71× |
| T128 | 146 | 0.116 ms | 1.46× | 0.69× | 0.71× | 0.52× | 0.76× |
| T256 | 66 | 1.02 ms | 1.20× | 0.29× | 0.29× | 0.17× | 0.21× |
| T256 | 146 | 2.19 ms | 1.13× | 0.33× | 0.26× | 0.13× | 0.17× |
| T512 | 66 | 18.9 ms | 1.27× | 0.41× | 0.32× | 0.10× | 0.13× |
| T512 | 146 | 23.7 ms | 1.10× | 0.37× | 0.53× | 0.17× | 0.20× |

The transform alone, spectral → grid → spectral of 73 columns on an H100 [ms], TF32 / Float32
(`dev/logs/v3-transform-*.log` for today's layout, `v5-transform-*.log` for the first version of `dft_bands`,
which also had the batch dimensions of its matrices first):

| | Today | Symmetric, 1 band | 4 bands | 8 bands |
|---|---|---|---|---|
| T128 | 0.231 / 0.337 | 0.355 / 0.396 | 0.356 / 0.376 | |
| T256 | 1.175 / 2.044 | 2.298 / 2.603 | 1.704 / 1.899 | |
| T512 | 7.42 / 14.39 | 23.6 / 26.3 | 13.0 / 14.9 | 11.8 / 13.6 |

**With the batch dimensions of the matrices last** (second version of `dft_bands`, frozen in `tree_hybrid6/`,
`dev/logs/v6-*.log`), H100. The transform alone, spectral → grid → spectral of 73 columns [ms], and the memory of
all matrices of the transform:

| | TF32 | Float32 | 8 orders + Float32 inverse | Matrices |
|---|---|---|---|---|
| T128, today | 0.230 | 0.337 | 0.351 | 85 MB |
| T128, 1 band | 0.234 | 0.318 | 0.369 | 46 MB |
| T128, 4 bands | 0.269 | 0.324 | 0.501 | 29 MB |
| T128, 8 bands | 0.300 | 0.353 | 0.578 | 27 MB |
| T256, today | 1.177 | 2.044 | 1.800 | 667 MB |
| T256, 1 band | 1.185 | 1.706 | 1.903 | 359 MB |
| T256, 4 bands | 1.204 | 1.561 | 2.016 | 225 MB |
| T256, 8 bands | 1.240 | 1.562 | 2.273 | 206 MB |
| T512, today | 7.41 | 14.38 | 11.57 | 5.29 GB |
| T512, 1 band | 6.86 | 11.04 | 11.93 | 2.85 GB |
| T512, 4 bands | 6.56 | 9.31 | 10.23 | 1.77 GB |
| T512, 8 bands | 6.57 | 9.08 | 10.78 | 1.61 GB |

Time step of the PrimitiveWetModel [ms], today's layout / 1 band / 4 bands:

| | TF32 | Float32 | 1 order + Float32 inverse |
|---|---|---|---|
| T128L8 | 0.701 / 0.709 / 0.734 | 0.819 / 0.787 / 0.786 | 0.825 / 0.840 / 0.857 |
| T256L8 | 2.268 / 2.322 / 2.277 | 3.050 / 2.760 / 2.553 | 2.713 / 2.725 / 2.652 |
| T256L24 | 6.59 / 6.70 / 6.53 | 8.73 / 7.93 / 7.26 | 7.69 / 7.70 / 7.28 |
| T512L24 | 35.1 / – / 32.0 | 51.8 / – / 37.4 with 8 bands | 43.5 / – / – |

- **Memory: the matrices are 1.9 times smaller with the symmetry alone and 3 times smaller with 4 bands**
  (T512: 5.3 → 1.8 GB), at the same TF32 speed from T256 on (T512: 11 % faster transform, 9 % faster time step).
  At T128 the additional kernels of 4 bands cost more than the smaller matrices save (+5 % on the time step), one
  band costs nothing there.
- **Float32 gains much more than TF32**: its penalty on the time step falls from +34 % to +13 % at T256L8, from
  +33 % to +10 % at T256L24 and from +48 % to +6.5 % at T512L24 (8 bands, against today's TF32). TF32 products
  are limited by reading the matrix, Float32 products by the arithmetic that the bands save.
- **Float32 with 4 bands is now faster than the hybrid with the Float32 inverse** in today's layout (2.55
  against 2.79 ms at T256L8 with 8 orders), and needs no validation of its climate. The hybrid itself gains
  nothing from the bands: its additional products of the lowest orders run once per band.

**Where the time goes** (`dev/time_stages.jl`: the transform up to a stage, reduced to one number, H100, 73 columns,
cumulative [ms], TF32 / Float32):

| | T512, today | T512, 4 ring bands |
|---|---|---|
| Coefficients to the dense layout | 0.21 / 0.21 | 0.22 / 0.23 |
| + Legendre product, north/south | 2.03 / 2.41 | 2.03 / 2.43 |
| + Fourier product (and rotation), grid points | 3.84 / 7.43 | 3.12 / 4.60 |
| Grid points to rings (pairs) | 0.32 / 0.34 | 0.34 / 0.35 |
| + Fourier product, rotation | 2.13 / 5.35 | 1.66 / 2.55 |
| + north/south, Legendre product, packed coefficients | 4.09 / 7.46 | 3.70 / 4.94 |

Gathers, rotations and the sums of the pairs are below 1 ms together. With the ring bands the two Legendre
products are more than half of the TF32 transform (3.9 of 6.8 ms).

**Every product in the layouts of the transform** (`dev/probe_products.jl`, random operands, ten products per
program, H100, 73 columns, [ms] TF32 / Float32 / XLA's 3×TF32 algorithm):

| | T256 | T512 |
|---|---|---|
| Legendre inverse, today (batch dimensions first) | 0.319 / 0.356 / 0.504 | 1.86 / 2.23 / 3.52 |
| Legendre inverse, batch dimensions last | 0.196 / 0.249 / 0.247 | 0.81 / 1.34 / 1.31 |
| Legendre inverse, 4 bands of orders | 0.142 / 0.166 / 0.173 | 0.56 / 0.85 / 0.82 |
| Legendre forward, today | 0.326 / 0.371 / 0.622 | 1.95 / 2.29 / 4.24 |
| Legendre forward, batch dimensions last | 0.247 / 0.317 / 0.324 | 1.09 / 1.64 / 1.68 |
| Legendre forward, 4 bands of orders | 0.185 / 0.216 / 0.210 | 0.68 / 0.94 / 0.90 |
| DFT inverse, today | 0.402 / 0.821 / 0.842 | 2.24 / 5.44 / 5.41 |
| DFT inverse, symmetric, 4 bands of rings | 0.240 / 0.356 / 0.356 | 1.09 / 2.16 / 1.94 |
| DFT forward, today | 0.415 / 0.841 / 0.911 | 2.31 / 5.54 / 6.01 |
| DFT forward, symmetric, 4 bands of rings | 0.259 / 0.357 / 0.380 | 1.28 / 2.16 / 2.08 |
| All four, today | 1.46 / 2.39 | 8.36 / 15.51 |
| All four, bands of rings and of orders | 0.83 / 1.10 | 3.61 / 6.11 |

- **The Legendre matrices have the same layout problem** that the first version of `dft_bands` had: their batch
  dimensions (parity, order) are the first, and XLA is twice as slow with that (T512: 1.86 against 0.81 ms).
- **Bands work for the Legendre transform too.** Half of the dense (order, degree) layout is zero (l ≥ m), and on
  the octahedral grid the Legendre shortcut leaves the highest order to a third of the rings. In 4 bands of
  consecutive orders, each with the degrees of its lowest order and the rings that have it, the two products take
  1.24 instead of 3.81 ms at T512 in TF32, 1.79 instead of 4.52 ms in Float32. Implemented as `legendre_bands`,
  see below.
- **With both, Float32 products are faster than today's TF32 products** (T512: 6.1 against 8.4 ms, T256: 1.10
  against 1.46 ms), and TF32 is twice as fast as today.
- **3×TF32 costs as much as Float32 in these layouts** (within 10 %) and is less accurate. The earlier result
  that it is slower than Float32 (section 4) came from a probe with the batch dimension first; in the right
  layout it is not slower, but it has no advantage either. It stays dropped.
- One copy of the polynomials of a band serves both directions (matrix (ring, degree, order, parity), summed
  over the degrees or over the rings): a second copy with ring and degree swapped makes the forward product 5 to
  7 % faster and is not worth its memory.

**The Legendre transform in bands of orders (`legendre_bands`)**, implemented in the main checkout:
`SpectralTransform(spectral_grid; legendre_bands = n)` (0 by default: today's dense layout), in
`SpeedyTransformsReactantExt.jl` (section "LEGENDRE IN BANDS OF ORDERS"). With `full_precision_orders = n` the
lowest n orders are a band of their own in the highest precision, so the hybrid needs no second transform of
these orders in this layout. One matrix per band serves both directions. Frozen in `tree_hybrid7/`.

The transform alone with both kinds of bands, spectral → grid → spectral of 73 columns on an H100 [ms]
(`dev/logs/v7-transform-*.log`), and the memory of all matrices:

| Bands of rings / of orders | TF32 | Float32 | 8 orders + Float32 inverse | Matrices |
|---|---|---|---|---|
| T128, today | 0.230 | 0.337 | 0.351 | 85 MB |
| T128, 0 / 4 | 0.216 | 0.349 | 0.331 | 82 MB |
| T128, 1 / 4 | 0.193 | 0.303 | 0.319 | 43 MB |
| T128, 4 / 4 | 0.228 | 0.310 | 0.449 | 26 MB |
| T128, 8 / 8 | 0.289 | 0.388 | 0.556 | 23 MB |
| T256, today | 1.177 | 2.044 | 1.800 | 667 MB |
| T256, 0 / 4 | 0.985 | 1.776 | 1.593 | 644 MB |
| T256, 1 / 4 | 0.787 | 1.349 | 1.471 | 335 MB |
| T256, 4 / 4 | 0.816 | 1.217 | 1.597 | 202 MB |
| T256, 8 / 8 | 0.877 | 1.242 | 1.915 | 179 MB |
| T512, today | 7.41 | 14.38 | 11.57 | 5.29 GB |
| T512, 0 / 4 | 5.82 | 11.82 | 9.77 | 5.10 GB |
| T512, 1 / 4 | 4.12 | 8.19 | 9.00 | 2.65 GB |
| T512, 4 / 4 | 3.75 | 6.39 | 7.16 | 1.58 GB |
| T512, 8 / 8 | 3.86 | 6.16 | 7.77 | 1.40 GB |

- **The TF32 transform is twice as fast as today at T512** (7.41 → 3.75 ms), 1.4 times at T256, 1.2 times at T128
  (with one band of rings: more bands cost more kernels than they save at T128).
- **The Float32 transform is 2.3 times as fast as today at T512 and faster than today's TF32 transform** (6.39
  against 7.41 ms). At T256 it costs 3 % more than today's TF32, at T128 32 % more.
- **The hybrid is slower than Float32 in this layout** (7.16 against 6.39 ms at T512): the forward transform it
  keeps in TF32 saves less than its sums over the rings and its products of the lowest orders per band cost.
  With the bands the simplest configuration is the fastest accurate one: all matrix products of the transform in
  Float32.
- Memory: 3.3 times less than today at T512 and T256 with 4 bands each.

- Tests: on the Reactant CPU backend the transform with `legendre_bands` agrees with the CPU transform for six
  grids, 1 and 4 bands, alone, with `dft_bands`, with FFTs and with the precision options
  (`dev/test_legendre_bands_cpu.jl`, 768 of 768 tests); testset "legendre_bands" in
  `SpeedyWeather/test/reactant/test_transform.jl`.
- Accuracy on an H100 on a T64 state (`dev/logs/v7-accuracy-t64-*.log`): as the dense layout in every precision,
  e.g. humidity from spectral to grid 4.2e-4 with TF32 in both layouts, 2.6e-7 with Float32 and both bands
  (3.2e-7 in today's layout).

**In the time step the Legendre bands gain much less than in the transform alone.** Time step of the
PrimitiveWetModel on an H100 [ms] (`dev/logs/v7-time-*.log`), today's layout / 4 bands of rings / 4 bands of rings
and 4 of orders:

| | TF32 | Float32 | Float32 with both bands over today's TF32 |
|---|---|---|---|
| T128L8 | 0.701 / 0.734 / 0.816 | 0.819 / 0.786 / 0.870 | +24 % (+12 % with bands of rings only) |
| T256L8 | 2.268 / 2.277 / 2.222 | 3.050 / 2.553 / 2.467 | +8.8 % |
| T256L24 | 6.59 / 6.53 / 6.36 | 8.73 / 7.26 / 7.00 | +6.3 % |
| T512L24 | 35.1 / 32.0 / 31.35 | 51.8 / 38.1 / 36.5 | +4.0 % |

(8 bands each at T512L24: 32.5 and 36.7 ms. The hybrid with 8 orders and the Float32 inverse with both bands:
0.870, 2.572 and 7.484 ms at T128L8, T256L8 and T256L24, slower than Float32 everywhere.)

Two reasons, from XLA's compiled time loop at T128L8 (`dev/dump_step128_d1_l0`, `_l4`,
`dev/list_body_kernels.py`):

- **Inside the time loop the layout of the matrices costs nothing.** The matrices don't change in the loop, so XLA
  transposes them once before it (a `fused_transpose` of the size of the Legendre matrix before the `while`) and
  the products in the loop get the layout they want. The factor of two between the batch dimensions first and
  last only exists where a transform is compiled on its own (the timings of the transform alone, the transforms
  outside the time loop). The price is a second copy of the matrix in memory, which the banded layout doesn't
  need.
- **Bands are more kernels.** The body of the loop has 76 kernels (10 matrix products) without the bands of
  orders and 96 (17 products) with four: three more products per direction, three more gathers for their
  operands, and nine concatenations where the model takes the variables out of the packed coefficients. At T128L8
  a step takes 9 µs per kernel whatever its size, so 20 kernels more cost more than the smaller matrices save. At
  T512L24 the kernels don't matter and the bands of orders save what their smaller matrices save: 2 % with TF32,
  4 % with Float32.
- XLA merges the two transforms from spectral to grid of a time step (33 and 18 columns at L8) into products
  with 51 columns, as they share the matrices.

So in the model **Float32 with both kinds of bands costs 4 % (T512L24) to 9 % (T256L8) more than today's TF32**,
where it cost 34 to 48 %, and TF32 with bands is 2 to 11 % faster than today. At T128L8 bands of rings alone
are the better layout (+12 %).

**One band of orders is the layout alone** (batch dimensions last, no banding, no kernel more than today). In
the transform alone it gives most of the gain, in the time step it changes nothing, as expected from the first
reason above. Transform alone [ms], TF32 / Float32, with 4 bands of rings (1 at T128) and 1 / 2 / 4 bands of
orders: T128 0.177 / 0.284 with one; T256 0.853 / 1.293, 0.822 / 1.219 and 0.816 / 1.217; T512 3.93 / 7.29,
3.77 / 6.66 and 3.75 / 6.39. Time step at T128L8 with one band of rings and one of orders: 0.705 / 0.779 ms
(0.709 / 0.787 without the bands of orders).

**Fewer kernels per band** (`tree_hybrid8/`): the nine concatenations and one product go away when the packed
coefficients are gathered once from the results of all bands instead of once per band (86 kernels instead of
96 at T128L8, `dev/dump_step128_d1_l4b`). The same for the operands of the products doesn't help: XLA splits a
gather for all bands into one per band again (`dump_step128_d1_l4c`). What remains are three kernels more per
band of orders. Repository testsets pass with this version (445 tests on the Reactant CPU backend).

Time step with this version on an H100 [ms], TF32 / Float32 (`dev/logs/v8-time-*.log`; bands of rings + bands of
orders):

| | Today | 1 + 1 | 1 + 2 | 1 + 4 | 4 + 2 | 4 + 4 | Float32 over today's TF32 (best) |
|---|---|---|---|---|---|---|---|
| T128L8 | 0.701 / 0.819 | 0.705 / 0.779 | 0.712 / 0.778 | 0.723 / 0.792 | | 0.744 / 0.793 | +11 % |
| T256L8 | 2.268 / 3.050 | | | | 2.222 / 2.430 | 2.184 / 2.426 | +7.0 % |
| T256L24 | 6.59 / 8.73 | | | | | 6.33 / 6.99 | +6.1 % |
| T512L24 | 35.1 / 51.8 | | | | | 31.17 / 36.09 | +2.8 % |

- At T128L8 one band of rings with one or two of orders is best (TF32 as today, Float32 +11 %); every band more
  costs about 1 % there. From T256 on four of each are best: TF32 4 % faster than today at T256, 11 % at T512L24,
  Float32 6 to 7 % slower than today's TF32 at T256 and 3 % at T512L24.
- A default that depends on the truncation would follow this: one band of each up to T128, four of each above.

**The final code** (`tree_final/`, 2026-12-01: full precision and these bands by default, no hybrid), time step
on an H100 [ms] (`dev/logs/final-time-*.log`, `dev/time_step_final.jl`):

| | Default (full precision, bands) | `full_precision = false` (TF32, bands) | Layouts and precision of before | Default over before |
|---|---|---|---|---|
| T64L8 | 0.377 | 0.356 | 0.353 | +6.8 % |
| T128L8 | 0.780 | 0.706 | 0.698 | +11.7 % |
| T256L8 | 2.429 | 2.184 | 2.266 | +7.2 % |
| T256L24 | 6.995 | 6.310 | 6.59 (earlier job) | +6.1 % |
| T512L24 | 36.46 | 31.43 | 35.1 (earlier job) | +3.9 % |

Accuracy of the final code on an H100 on a T64 state (`dev/test_final_gpu.jl`, `dev/logs/final-accuracy-t64-*.log`):
the default has the errors of Float32 in both directions (spectral to grid 2.2e-7 to 2.6e-7 of the rms of
temperature, pressure, humidity and vorticity; 3.2e-7 in the layouts of before), `full_precision = false` those
of TF32 (2.7e-4 to 5.1e-4).

Implemented as `SpectralTransform(spectral_grid; dft_bands = n)` (0 by default: today's layout; n > 0: the
symmetric DFT in at most n bands), in `SpeedyTransformsReactantExt.jl` (section "FOURIER AS TRUNCATED DFT IN BANDS
OF LATITUDE RINGS WITH EAST-WEST SYMMETRY") with the matrices of the bands in a new field `dft_bands`. It works
with `full_precision_orders` and `full_precision_inverse` and needs an even number of points on every ring.
Frozen in `tree_hybrid5/`.

- Tests: on the CPU backend the transform agrees with the CPU transform for six grids, 1, 3 and 4 bands, with and
  without the precision options (`dev/test_bands_cpu.jl`, 756 of 756 tests); testsets "dft_bands" in
  `SpeedyWeather/test/reactant/test_transform.jl`.
- Accuracy on the A40 (`dev/test_hybrid_gpu_T64_v5.log`): as today's layout in every precision, e.g. temperature
  from spectral to grid 5.1e-4 with TF32, 2.6e-7 with Float32 (today's layout 3.2e-7).


## Testing and verification

- `SpeedyWeather/test/reactant/test_transform.jl` (Reactant CPU backend in CI): the transform in three layouts
  (default, three bands of each, the layouts of before) on five grids against the CPU transform, eagerly
  and compiled on views into a fused parent; the traced Fourier stages of the bands ring by ring against FFTW in
  Float64 and Float32; the whole transform in Float64 against FFTW to 1e-13; the structure of the bands and
  their defaults; `full_precision`: all matrix products of the compiled program carry
  `precision = [HIGHEST, HIGHEST]` or none does.
- `SpeedyWeather/test/GPU/reactant.jl`: with the default transform the global mean and the grid-point values of
  a field with a large mean have Float32 accuracy on the GPU (they don't in TF32).
- State of 2026-12-01 on the code without FFTs (Reactant CPU backend, environment as in the CI): the transform
  tests pass with bounds checks (1935 tests), the unit group passes (2125 tests in 27 testsets, with the
  differentiability tests) and so does the correctness group of CPU against Reactant for all models. The
  testset of `SpeedyTransforms/test/spectral_transform.jl` on the defaults per architecture passes on the CPU.
- The emulation was validated against the GPU (phase 1.1), the climate test against its controls (phase 3.3).
- All timings on the H100 with one run per GPU, repeated, as in the benchmarks.
- T512L24 with the final defaults against the Float32 runs of CUDA.jl and of Reactant in the layout of before
  (`t512/`, running).

## Documentation changes

- `docs/src/speedytransforms.md`, section "Truncated discrete Fourier transform on Reactant": the transform of
  a ring, the east-west symmetry and the bands of rings with their equations, the bands of orders of the
  Legendre transform, the keywords with their defaults, the precision of the matrix multiplications, memory and
  timings.
- `docs/src/architectures_gpu.md`, "Precision of matrix products on GPUs": the measured effect of TF32 on the
  climate, the new default of the `SpectralTransform`, what still follows the default of the device (the
  `MatrixSpectralTransform`, raised kernels) and how to set it. Operands rounded to 11 significant bits (it said
  a 10-bit mantissa).
- The statement in `docs/dev/2026-10/2026-10-16-reactant-spectral-transform.md` that TF32 truncates its operands
  is wrong (they are rounded to nearest), see section 2 of the background here.

## Known limitations

- Without the FFTs the memory of the DFT matrices limits the resolution on Reactant: 9.0 GB at T1024 with the
  default 16 bands, 8 times that per doubling, so T2048 (71 GB with 16 bands) doesn't fit on a GPU with 80 GB.
  More bands only approach the matrices without any padding (8.4 GB at T1024, 66 GB at T2048). See "Future work"
  for halving it.
- The `MatrixSpectralTransform` and the matrix products that XLA raises from loops still run in the default
  precision of the device. The two raised products of the semi-implicit time stepping don't matter for the
  climate (all products in Float32 gives the climate of Float32 transforms); the `MatrixSpectralTransform` in
  TF32 was not evaluated here.
- The benchmarks of the Reactant GPU architectures in `SpeedyWeather/benchmark/README.md` were measured with TF32
  transforms. With the new default a time step is 3 % (T512L24) to 11 % (T128L8) slower than those; the stored
  results need a new run.
- The numbers of bands were chosen from timings of the `PrimitiveWetModel` on an H100 at T128, T256 and T512.
  Other GPUs, models and resolutions in between may have other optima; on an A40 the bands gain more.
- Every band is three (orders) or two (rings) more kernels per transform, which costs where a time step is
  limited by the number of kernels (T128 and below).
- The timings of section 4 of the background are measurements of products with random matrices in a layout
  that XLA handles badly (batch dimension first); see "Every product in the layouts of the transform" in the
  results for the ones that count.
- The emulation rounds the operands but accumulates in Float32 on the host. The truncating accumulation of the
  tensor cores (up to −7e-7 on same-sign sums on the H100) is missing from section 5.
- TF32 is specific to NVIDIA GPUs from Ampere on. On TPUs XLA's default is a single bfloat16 pass;
  `full_precision` asks for the highest precision there too, which was not measured. AMD GPUs and the CPU are
  not affected.
- The semantics of TF32 are those of one XLA and driver version and must be checked again after updates.

## Future work

- One matrix of the DFT for both directions, as the bands of the Legendre transform have: the matrices of the
  analysis and of the synthesis hold the same cosines and sines, times the quadrature weight of the ring and
  times 1 or 2 per order, which can be applied to the operands instead. Halves the memory of the DFT (T2048: 36
  GB with 16 bands) for one or two elementwise operations more per transform.
- The same for the `MatrixSpectralTransform` on Reactant: its precision and the layout of its matrices.
- A transform that is Float32 only for the humidity from spectral to grid has the Float32 climate at T256L8
  (see "It is the humidity"). It would need a hybrid for the other variables and was slower than full precision
  with the layouts tried; a cheaper way to keep TF32 for the other variables could still gain up to 10 %.
- Remove the layouts of before (`dft_bands = 0`, `legendre_bands = 0`) once the bands have been the default for
  a while, if nothing needs them (a grid with an odd number of longitudes on a ring needs `dft_bands = 0`).
- Fewer kernels per band, so that more bands pay at low resolution: XLA splits a gather for all bands into one
  per band, a formulation that it keeps together would save two of the three kernels per band of orders.
- Report the broken TF32 algorithm presets of Reactant (`DotGeneralAlgorithmPreset.TF32_TF32_F32(_X3)` throw a
  TypeError in 0.2.308) upstream.
- Float32 itself loses the smallest scales of large-mean fields going grid → spectral (finding 7 of section 5);
  removing the zonal mean first would help there, on every architecture.

## Decisions

Of the user, 2026-11-30, on the open questions of the first draft:

1. The goal is "no systematic error and the same climate", not Float32 accuracy for every coefficient.
2. All resolutions matter. Development targets T128L8 and T256L8, the final checks are at T512L24.
3. The GPU time (30 to 60 ensemble runs, two days on one H100 for phase 4) is fine.

Of the user, 2026-12-01, on the four questions at the end of the measurements ("yes to all four"):

1. The hybrid options (`full_precision_orders`, `full_precision_inverse`) are dropped, only the bands are kept.
2. Float32 is the default precision of the matrix products of the transform on Reactant, TF32 is opt-in.
3. Default bands: one of rings and one of orders up to T128, four of each above.
4. The T512L24 run of the hybrid with one order is stopped (it reached 6 of 10 years) and a run with Float32 and
   bands is the final check of the new default.

Of the user, 2026-12-01: "make fourier_dft=true the default up to T1024", and later the same day: "Remove the
Fourier transform with FFTs for Reactant, and just increase the number of bands further in even higher
dimensions."
