# Sea ice review round 3: ice surface in its own step, heat exchange with the air, tiled albedo

> Status: **completed**. Implemented and tested locally (2026-12-16); awaiting review on #1415.

Date of initial draft: 2026-12-15

Base revision: 2af55ebc5136988eb45cdbc8e574fefaed755ab7 (#1415 head at Max's review)

Follows: `docs/dev/2026-11/2026-11-17-energy-conserving-sea-ice.md` (the #1415 plan).

## Originating prompt

> To start, let's review how speedyweather currently handles the components of heat exchange with the air and why
> an insulation factor is considered a hack.

> Go with a, we need to explicitly cite the reference examples for this decision. We should keep all the tiling in
> the albedo scheme as I think snow and ponds need to be addressable for changing ice albedo, so do not drop the
> stored variable entirely.

> Document it (the longwave surface reflection / Kirchhoff).

> Can we conduct the convergence test ahead of submitting the PR updates to determine and document the solution?
> — 6 steps

> Let's go over latent and sensible heat together. [...] review how other climate programs treat this subject
> (i.e. IFS) and [...] Speedyweather's current approach in comparison to the PR.

> Let's confirm energy closure, check the restart and first step behavior, and rerun the convergence. Once these
> are completed, we can confirm if option B is okay to move forward with. — Yes, use option B

> As I read Max's comment, it seems to me that he really wants heat exchange with the air done and changed his
> mind about leaving it for later. Please include it. Then, check carefully what the new testing regimen should be
> prior to submittal. [...] Note Max wants the sea ice concentration output tested.

> Adopt Icepack's form (basal melt).

## Revision log

> 2026-12-15: initial draft.

> (Sign-off, 2026-12-15) Signed off on the plan and proposed defaults (L_v over ice, no sublimation mass loss,
> ice z0H = z0Q = 1e-3 m, no ice momentum drag in this PR, concentration stays in `prognostic.ocean`).
> Reactant: rely on CI, as other contributors do.

> (Implementation, 2026-12-15) Deviations from the plan made while implementing:
> - `ConstantDrag` uses its `ocean_drag` over ice too (no new parameter).
> - The ice roughness length is a `ThermodynamicSeaIce` parameter (`roughness_length`), not part of the roughness
>   schemes.
> - The `sea_ice_albedo` variable is declared by the ice-aware ocean albedos (`OceanSeaIceAlbedo`, `JinOceanAlbedo`);
>   with any other ocean albedo the ice uses `ocean.albedo`.
> - The ice emissivity comes from an `ocean_emissivity` accessor per longwave scheme (0 without one).
> - Main merged locally first (a5523922), only `CHANGELOG.md` conflicted.

> (Testing, 2026-12-16) Open water now emits `sst^4` (it was a square of squares since #1406), so runs without sea
> ice are bit-identical to main again. Local results: `Pkg.test` passes on Julia 1.10 and 1.13 and on CUDA (1.12: all
> but one test, fixed during the run);
> 10 three-year T32 runs each of #1415 and of this revision had no blow-ups; the energy ledger closes to Float32
> round-off; halving the time step changes the ice and polar temperatures by 1-2 %; the speed is unchanged.

> (Review, 2026-12-16) bgroenks96 on #1415: no new prognostic variable for a 5 mW/m² leak, cap the melt by the SST
> change instead. Applied: `sea_ice_sst_residual` removed; the filter corrects the ice volume by the SST change that
> rounding actually allowed, so the ice melts or freezes only as much as the SST pays for (where ice is left).
> Near freezing the melt then follows the rounded SST (a few percent off the basal flux below about 0.1 K).

> (Testing, 2026-12-16) Earth runs: round 3 with `AnalyticBandLongwave` gave NaN after 391 days (all other runs and
> versions ran 3 years). At a 1 % sea point in Siberia (61°N, -72°C air, 2.9 m of ice) the two-band shortwave gave
> a negative surface shortwave radiation (-618 W/m²; the ozone absorption is not limited by the beam left, on main
> too), which leaves the ice balance without a solution above 0 K. Applied: Newton is bounded below by
> `minimum_temperature = 150` K (no effect on physical inputs, bit-identical there), with a unit test. The negative
> shortwave itself is main's and left for a separate issue.
> With the bound, cap included, the `AnalyticBandLongwave` run gets to the third winter (step 27447), then the
> atmosphere goes NaN at a Siberian land point (air near -90°C) where the surface shortwave reached -12,800 W/m² the
> step before (probably negative humidity making the transmissivity > 1; not confirmed). The ice stays finite.
> Decided (Todd): report it to Max, no shortwave change in this PR. The other three schemes run 3 years.

## Problem description

Max's review of #1415 (2026-12-14) and issue #1475 raise:

1. The ice surface has no heat exchange with the air. Its balance (`sea_ice_surface_balance`) has only radiation and
   conduction, and the ocean's sensible and latent fluxes are computed from the SST over the whole ocean part and
   divided by `1 + ℵ/0.01` (`sea_ice_insulation`, on main before #1415). Max: the insulation "hacked solution" can't
   stay. Without the exchange the ice surface drifts far from the air (the −60 to −71 °C ice under +20 °C air noted
   in the PR description).
2. The extra albedo hook `sea_ice_albedo!` (general.jl:95, :107): "I don't like this. [...] Can't it be integrated
   in the existing ones?"
3. `needs_surface_longwave_down` (longwave_radiation.jl:126) and the twice-computed downward beam (:322).
4. Where the four Newton steps come from, and a convergence test (sea_ice.jl:164).
5. The basal melt coefficient 6.1 W/m²/K, "much much lower than what other sea ice models use" (sea_ice.jl:84).
6. Proper references (sea_ice.md:47, :61; sea_ice.jl:57, :151), the source of the thickness ansatz (sea_ice.md:47).
7. Whether the sea ice concentration output still works (output/variables/ocean.jl:37); why the concentration is
   prognostic (sea_ice.jl:104); why `sea_ice_sst_residual` is needed (sea_ice.jl:107); docs detail (sea_ice.md:77).

Brandon's review (#1415, "Numerical 3" and "The ice skin temperature should exchange heat with the air") proposes
solving the ice surface balance in the sea ice's own step, only where there is ice, with the turbulent terms.

## Background

**How the IFS does it** (ECMWF IFS Documentation CY50R1, Part IV, 2026, doi:10.21957/49928f2338). Each surface tile
(open water and sea ice over the ocean) has its own skin temperature, albedo (Sec. 2.4.5), roughness (Sec. 3.2.4,
eq. 3.35), stability and turbulent fluxes from its own skin temperature (Sec. 8.2.3, eqs. 8.8-8.9); each tile's
skin balance includes absorbed shortwave, longwave, sensible and latent heat and conduction (Sec. 8.3, eq. 8.25) and
is solved with the vertical diffusion (Sec. 3.6, eqs. 3.76-3.82, after Best et al. 2004); the atmosphere receives the
fraction-weighted fluxes (Sec. 3.1). The radiation runs on a coarser grid at an hourly interval and uses the stored
skin temperatures. IFS uses L_v for evaporation over sea ice and keeps the ice slab mass fixed (Sec. 8.3, 8.11).
CICE/Icepack likewise compute fluxes per ice category and merge them by area (CICE Consortium, Zenodo
doi:10.5281/zenodo.1205674; Icepack 1.5.3).

**Prototype (local only, not pushed).** Option B with the ice-air exchange was prototyped on top of 2af55ebc and
checked (T32 L8, ice seeded at ℵ = 0.9 where SST < T_f + 1 K):

| check | result |
|---|---|
| energy closure, Float64, 30 days | mean 3e-12, max 9e-9 W/m² of planet per step |
| energy closure, Float32, 30 days | mean 5e-4, max 0.035 W/m² (same size as the #1415 head: −4e-4, 0.037) |
| radiation emits at the stored T_i | max relative deviation 6e-16 |
| lag heat (balance at new T_i minus delivered at old T_i) | mean ≈ 0, mean abs. 4.0 W/m² per ice area (longwave part 1.5) |
| 2Δt oscillation | 0.1 % of > 1 K changes reverse sign |
| restart | T_i saved and restored exactly; a restart file without T_i has no lasting effect |
| cold start | T_i from T_f settles in 2-3 steps |
| Newton with sensible + latent heat, ~840,000 cases | 5 steps pass all (Icepack tolerances, Bitz & Lipscomb 1999) |
| 60-day polar climate vs #1415 head | Arctic surface air 3.9 K colder; ice surface within 2.4 K of the air (−10.6 K before) |

The ice-air exchange makes the Arctic colder, not warmer (heat now flows from the air into the cold ice surface),
consistent with Brandon's 10-member runs. The model will need the recalibration Max offered.

## Summary of changes

### 1. Ice surface temperature solved in the sea ice step (option B)

- `sea_ice_surface_temperature` becomes a `PrognosticVariable` (`GridXY`, ocean namespace, no tendency): written by
  the sea ice step, read by the next step's radiation, drag and fluxes, saved in restart files. Initialised to T_f;
  new ice starts at T_f.
- A sea ice surface kernel in `timestep!(vars, ::ThermodynamicSeaIce, model)` solves, only where ℵ > 0,

      ϵσT⁴ + G(T − T_f) + cₚ C_H (T − T_a) + L_v C_Q (q_sat(T) − q_a) = (1 − α_i) SW↓ + LW↓,   G = k/h(V)

  with `newton_steps = 6` Newton steps (parameter) from the stored T_i, capped at T_m; writes T_i, the conductive
  flux and the top melt. Branch-free for Reactant/Enzyme (guarded divisions).
- `sea_ice_timestep!` runs before `ocean_timestep!` so the slab ocean uses this step's top melt.
- `ocean_surface_emission(…, ::ThermodynamicSeaIce, …)` only reads T_i and ℵ; `needs_surface_longwave_down`,
  `surface_longwave_down()` and the `D_surface` line are removed; OneBand keeps its order (bit-identical without ice).
- The radiation emits at the stored T_i (one step old). Energy closes because the ocean is charged exactly the
  fluxes the atmosphere receives; the difference to the new balance stays in the ocean under the ice.
- The ice emissivity comes from an accessor of the longwave scheme (`surface_emissivity(longwave, :ocean)` or
  similar), not from a write inside the radiation.

### 2. Sensible and latent heat over ice (issue #1475 items 2-3)

- `SurfaceOceanHeatFlux` and `SurfaceOceanHumidityFlux`: open water (1 − ℵ) from the SST and its drag, ice (ℵ) from
  T_i, q_sat(T_i) and the ice drag; one damping factor for the sum; the ice part per ice area stored for the balance.
  The `sea_ice_insulation` divisor is removed for sea ice models with a surface temperature; `PrescribedSeaIce` keeps
  it (no ice surface temperature), documented as such.
- `BulkRichardsonDrag`: a third bulk Richardson number over ice from T_i (Frierson et al. 2006, eq. 15) with ice
  drag coefficients for heat and humidity (eqs. 12-14); `surface_bulk_richardson` blends land, water and ice by
  fraction; `ConstantDrag` gets an ice value. One Richardson number per surface type, not per flux (IFS Sec. 8.2.3).
- Ice roughness z0H = z0Q = 1e-3 m (IFS Sec. 3.2.4) in the roughness schemes.
- The gust skin temperature (surface_condition.jl:294) uses the tile mean.

**For sign-off (proposed defaults):** (b) L_v over ice (model convention for all surface evaporation, IFS; L_s would
need the fusion constants unified to close energy); (c) no ice mass loss by sublimation (IFS fixed slab); (d) ice
z0H = z0Q = 1e-3 m; (e) momentum drag over ice (IFS eq. 3.35) NOT in this PR — future work.

### 3. Tiled albedo inside the ocean albedo schemes (option a)

`albedo!` of `OceanSeaIceAlbedo` and `JinOceanAlbedo` writes the water/ice blend to `ocean.albedo` (unchanged) and,
in the same call, the ice tile albedo to the stored `sea_ice_albedo` when the ice model has one. `sea_ice_albedo!`,
its two call sites and the generic fallback are removed. The stored variable stays so that snow on ice and melt
ponds can change it later. Constant `albedo_ice = 0.6` (from main), no ageing. Precedents: IFS Sec. 2.4.5 and
eq. 8.25; CICE/Icepack per-category albedos merged by area (Briegleb & Light 2007); land tiling (Manrique Suñén et al.
2012). Bit-identical without ice.

### 4. Basal melt in Icepack's form

`basal_melt_coefficient` is replaced by `γ = ρ_w c_w c_h u*` with `basal_heat_transfer_coefficient c_h = 0.006`
and a fixed `ocean_friction_velocity u* = 0.005 m/s` (Icepack's minimum; SpeedyWeather has no ocean currents), ρ_w c_w
from the ocean model (≈ 125 W/m²/K for the slab ocean). The flux applies per unit ice area (× ℵ), limited to the ice
present and paid by the ocean (exact energy). Icepack's separate lateral melt is not included. Sources: McPhee
(1992), Maykut & McPhee (1995), Icepack 1.5.3 (icepack_therm_vertical.F90, icepack_parameters.F90).

### 5. Smaller items

- `newton_steps` parameter, default 6, with the corrected docstring (the hard cases are thick ice started far
  from the root, not thin ice).
- `SeaIceSurfaceTemperature` output reads the prognostic T_i.
- `sea_ice_concentration` stays in `prognostic.ocean` (no tendency, not time stepped): one location shared with
  `PrescribedSeaIce`, the output and all readers; diagnosed from V in `filter!`. Answer Max (sea_ice.jl:104) and
  offer a `ParameterizationVariable` if he prefers. **For sign-off.**
- `sea_ice_sst_residual` stays; explain with the numbers (Float32 leak 5.9e-3 → 8e-9 W/m² over 2 years, T32).
  Superseded 2026-12-16 by the melt cap (Revision log).
- Docs: `docs/src/sea_ice.md` rewritten short and plain; the 4 longwave lines removed (Max, sea_ice.md:77); the
  thickness-concentration closure described honestly as our own choice (not Hibler 1979); one line that the ice
  follows the model's longwave convention (absorbs all LW↓, emits εσT⁴; not Kirchhoff, IFS eq. 2.112 — see
  Known limitations). References added to `docs/src/references.bib` and cited with `[Key](@citet)` / `(@citep)`.
- CHANGELOG line; SpeedyWeather version bump.

## Testing and verification

Full list in `TEST_REGIMEN_1415.md` (to be copied here at implementation). In short:

1. Unit tests (CPU, `--check-bounds=yes`): ice balance with the turbulent terms vs Float64 bisection on the worst
   cases (6 steps pass, 4 fail one); reduction to the radiation-conduction balance; melt cap; no-ice points; tiled
   fluxes (ℵ = 0 bit-identical, mixed ℵ by hand); drag with Ri_ice; every longwave scheme reads the stored T_i;
   tiled albedo; basal melt formula; **NetCDF output of `sic`, `siv`, `sist` for `PrescribedSeaIce` and
   `ThermodynamicSeaIce`** (Max, ocean.jl:37 — no CPU test writes them today); restart of T_i; a short Float64
   energy ledger; step order; configurations (PrimitiveDry, prescribed SST, aquaplanet); terrarium coupling.
2. Repository: `Pkg.test` on Julia 1.10 and 1.12, JET, Runic, docs build with citations, CHANGELOG.
3. GPU (local; Buildkite after approval): GPU tests incl. CPU-GPU agreement of T_i, fluxes and top melt; All() output.
4. Enzyme and Reactant tests (drag, output, restart, correctness).
5. Science: no-ice bit-identity; convergence study on the final function; 10-member × 3-year stability ensemble
   (blow-up count, McNemar); seasonal-cycle ensemble with ±2 SE; multi-year Float32 energy ledger on GPU; Δt halved;
   benchmark `--debug`; Earth before/after for the recalibration.
6. Merge main first (#1406 and #1415 conflict with main; #1445 affects calibration), then run all of the above.

## Documentation changes

`docs/src/sea_ice.md` (rewrite), `docs/src/references.bib` (Semtner 1976, Maykut & Untersteiner 1971, Maykut 1978,
Hibler 1979, Bitz & Lipscomb 1999, Briegleb & Light 2007, McPhee 1992, Maykut & McPhee 1995, Icepack, CICE, IFS
CY50R1 Part IV, Best et al. 2004, Manrique Suñén et al. 2012), docstrings of the changed functions (plain-text
citations), CHANGELOG.

## Known limitations

- The radiation emits at the ice surface temperature of the previous step (as IFS's radiation uses stored skins).
- Longwave surface reflection (Kirchhoff, IFS eq. 2.112) is not represented for water, land or ice; documented, see
  Max's `numericalradiation-extension.md` Future work.
- No snow on ice, melt ponds, albedo ageing, lateral melt or ice dynamics.
- One stability function for momentum, heat and humidity, no unstable enhancement and `Richardson_cutoff = 10`
  (model-wide, unchanged).
- `PrescribedSeaIce` keeps the insulation factor.
- With the basal melt per ice area and the thickness-concentration closure, small amounts of ice decay
  exponentially rather than vanishing in finite time (e-folding about 5.7 days per K of water above freezing).

## Future work

- Longwave surface reflection for water, land and ice together (separate PR, with the retuning).
- Momentum drag over ice with ice-cover-dependent roughness (IFS eq. 3.35).
- Prescribed concentration from file (#1475 item 1).
- Snow on ice and melt ponds through the stored ice albedo.
