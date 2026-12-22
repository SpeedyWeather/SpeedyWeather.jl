# Sea ice review round 4: Hibler (1979) concentration and fewer sea ice variables

> Status: **completed**. Committed locally (7b0940a7, review fixes of 2026-12-19 in e367afe6, main merged in af507712, second review fixes in the commit after it); not pushed, awaiting Todd for push and replies.

Date of initial draft: 2026-12-18

Base revision: 8d41cbfc48729e4eb4db84e33bd06b54353889ec (#1415 head after round 3, the melt cap and the merge of main)

Follows: `2026-12-15-sea-ice-review-round-3.md`.

## Originating prompt

> Please review the equation he mentions and compare the approach used with the methods and equations used by
> IceAge and IFS. I think finding an alternative approach that is validated by other climate work is needed.

> Please compare these solutions in terms of efficiency and number of spatially resolved variables. Max, I think,
> would prefer the most efficient method that uses fewer spatially resolved variables.

> Hibler + trim

> Please go through all the variables [...] and assess which can be removed or not be prognostic after Hibler
> concentration is applied.

> Update the plan to option B and remove the ice albedo array, using IFS's approach to save one array.

## Revision log

- 2026-12-18 (Todd): top melt carried to `filter!` in the existing `sea_ice_top_melt` array and applied there with
  freezing and bottom melt (option B), so neither `V` nor `A` needs a tendency (was: tendencies for both).
- 2026-12-18 (Todd): `sea_ice_albedo` removed. As in the IFS, where the sea ice tile albedo comes from a monthly
  climatology (Ebert and Curry, 1993) and is not a persistent field, the ice surface balance takes the ice albedo
  from the albedo scheme itself. This reverses the round-3 choice to keep a stored ice albedo for later snow and
  melt ponds; an array can be added back if such a scheme is written.
- Result: 12 → 7 grid-sized sea ice arrays (5 after the 2026-12-19 review).
- 2026-12-18 (Todd): h₀ = 0.5 m everywhere; minimum thickness a parameter (0.1 m); initial thickness 1.5 m (IFS), also the cap for freezing over a prescribed SST.
- 2026-12-18 (implementation): the trim alone was checked bit-identical against the base revision (20-day T32 L8 run,
  all 8 fields). The ice surface balance reads the lowermost layer of the grid humidity (the step the humidity flux
  used) instead of a stored copy. The top melt in `filter!` is applied at every ocean point, also without an ocean SST
  (as the volume tendency was). Ice given only a volume (e.g. by `set!`) gets the concentration of ice of
  `initial_thickness`.
- 2026-12-19 (Todd, "Fix must-fix items" after five reviews):
  - Only open-water growth closes leads, as in Hibler (1979). The ice the conduction through the ice pays for,
    `ℵ k (T_f - T_i)/h Δt/(ρ_i L_f)` at this step's `T_i`, thickens the ice at constant ℵ. It is computed in `filter!`
    from the prognostic `T_i`, so no array is added.
  - Leapfrog ocean: `filter!` used the ocean step 2Δt on both time levels, so the ice lost twice the top melt the
    ocean paid. It now uses the step per time level (`time_step / nlevels`). An error for this setup was tried
    first, but the default model (slab ocean, thermodynamic sea ice) with `Leapfrog(ocean = nothing)` is tested
    upstream, so it is supported.
  - A concentration without volume (set or restarted after `initialize!`) gets ice of `initial_thickness` in
    `filter!` instead of being deleted.
  - Docs: the broken `sea_ice_volume` restart recipe replaced; the albedo no longer said to be "as the IFS" (the IFS
    uses a monthly climatology, Ebert and Curry 1993); u* = 0.005 m/s cited to observations (McPhee et al. 2008,
    Peterson et al. 2017) instead of "Icepack's minimum" (Icepack computes u* and only bounds it, `ustar_min`);
    c_h = 0.006 credited to Maykut and McPhee (1995); "Part IV" → "Part 4"; prescribed SST stated not to conserve
    energy.
- 2026-12-19 (Todd, "please complete 6, 7 & 8"):
  - `filter!` kernel indexed by grid point and time level (no `mod1`), its constant factors (`Δt/ρL`, `C/ρL`,
    `ρL/C`, `γΔt/ρL`, `kΔt/ρL`) computed once per call. The water frozen back to freezing is set to exactly
    `T_f`, and the concentration follows the bottom melt, not the Float32 correction of the volume after it (both
    surfaced as rounding changes in the full-cover test).
  - `sea_ice_heat_conductance` and `sea_ice_humidity_conductance` removed: the ice surface balance recomputes the
    damped exchange from the drag, air density and wind with the same operations as the fluxes
    (`sea_ice_conductance`). 7 → 5 grid-sized sea ice arrays.
  - Speed (T33 L8, 1 CPU thread, quiet machine): `filter!` 120-129 → 78-81 µs (−35 %); the sea ice time step
    and the full model time step unchanged within noise.
  - Docs: snow and penetrating shortwave left out of Semtner's zero-layer model; evaporation with L_v and no ice
    loss called a simplification; 0.1 m minimum thickness, 50 m prescribed mixed layer and the 150 K guard stated as
    choices of this model.
- 2026-12-19, second review (6 sub-agents, with the Icepack, CICE, SI3 and MITgcm manuals and Peterson et al. 2017;
  Todd: "Fix must + should"):
  - `filter!` read `sst[ij, 2]` past the end of a prescribed SST (no time levels) under
    `Leapfrog(ocean = nothing)` (already so at 8d41cbfc): the SST is read at level `min(l, size(sst, 2))`; new test.
  - A volume set without concentration first gets the concentration of ice of `initial_thickness` (just below freezing
    the open-water closing alone made ice ~100 m thick); new test.
  - The ice surface step takes the humidity's time step from the ocean humidity flux, as `surface_humidity_flux!`.
  - Tests: the recomputed exchange equals that of the fluxes exactly; volume and concentration survive a restart.
  - Docs: only V and ℵ credited to Hibler; the open-water growth called an approximation of Hibler's (SI3 and Hibler
    use an open-water heat budget); h_min = 0.1 m is SI3's minimum thickness (new citation Vancoppenolle2023); Semtner
    without the unconfirmed penetrating-shortwave remark; absorbing all downward longwave called a simplification
    (Kirchhoff, as Icepack absorbs ϵR_ld); u* "typical" of the observations (Peterson et al. 2017: 3-11 mm/s means);
    the leapfrog residual traced to the Williams filter (α = 0.53; closes to 3e-13 W/m² with α = 0.5).

## Problem description

Two review comments on #1415 (2026-12-17):

- Max on `docs/src/sea_ice.md`, the thickness closure `h(ℵ) = h_thin + (h_pack - h_thin) ℵ`: he would like a
  reasoning and verification of the formula, since it is a new scheme that neither he nor a literature search
  found anywhere. Pier Luigi Vidale (same thread) adds that his earlier insulation fix was a stopgap and that a
  proper, specialist-designed scheme is needed.
- Max on `variables(::ThermodynamicSeaIce, ...)`: review all declared variables. Some are prognostic that shouldn't be
  (the concentration), some seem redundant; do the heat drag, conductances etc. need to be spatially resolved?

## Background

**The current scheme.** `V` (ice volume per ocean area) is the only time-stepped ice variable. The concentration `ℵ`
is recomputed from `V` by inverting `V = ℵ h(ℵ)` (square root, `sea_ice_concentration`), so concentration and
thickness never change independently. Declared as a prognostic variable without a tendency only so that it is stored.

**How other models do it.**

- IFS: the concentration is an analysis input (OSTIA, now OCEAN5), the thickness is fixed at 1.5 m, heat is
  conducted through the ice in layers. No concentration-thickness relation (fits prescribed-concentration runs, #1475).
- Icepack/CICE: concentration and volume are separate prognostic variables per thickness category. New ice in open
  water adds area at a small set thickness; top and bottom melt thin the ice at constant area; area is lost by lateral
  melt and when the thinnest ice vanishes.
- Hibler (1979), the two-level model: concentration `A` and mean thickness (volume per grid area) `h` both prognostic.
  Freezing over open water closes leads, `∂A/∂t = (1 - A)/h₀ · max(f₀, 0)`, with the lead closing (demarcation)
  thickness `h₀` (0.5 m Arctic, 1.0 m used for the Antarctic); melt removes area as `∂A/∂t = A/(2h) · min(S, 0)`,
  from ice thicknesses spread evenly between 0 and twice the mean. Used in MITgcm (the "demarcation ice thickness",
  also called lead closing parameter, default 0.5 m) and many other models.

**Relation to the current closure.** With `h_thin = 0`, our closure is `V = h_pack ℵ²`, so `dℵ/dV = ℵ/(2V)`: exactly
Hibler's melt term. Integrated, Hibler's melt keeps `V/A²` constant, i.e. `A_new = A sqrt(V_new/V_old)`. What is our own
and not from the literature: every freezing adds area along the same curve (Hibler: only open-water growth adds area,
at thickness `h₀`), and the curve's constant is fixed everywhere (`h_pack`), where in Hibler it follows from each grid
point's history.

**Variables now (12 grid-sized arrays).** Prognostic: `sea_ice_volume` (+ tendency), `sea_ice_concentration`,
`sea_ice_surface_temperature`. Parameterization: `sea_ice_drag_heat`, `sea_ice_drag_humidity`,
`sea_ice_heat_conductance`, `sea_ice_humidity_conductance`, `sea_ice_air_humidity`, `sea_ice_conductive_flux`,
`sea_ice_top_melt`, plus `sea_ice_albedo` (albedo schemes). Main has 2 (concentration and its tendency).

Speed is not a deciding factor: all options are pointwise and small next to dynamics and radiation (the CI benchmark
of #1415 is 2 % slower than main overall).

## Summary of changes

### 1. Concentration from Hibler (1979)

`sea_ice_concentration` becomes a true prognostic variable: under Hibler it carries state of its own (one volume can
come with different concentrations), so it is stored and written to restart files. `V` stays the energy variable
(latent heat stored = ρL·V), so the energy bookkeeping of round 3 is unchanged. All changes of `V` and `A` happen in
`filter!` as exact adjustments (freezing, bottom melt and, new, top melt), so neither has a tendency.

- **Freezing** (`filter!` step 2, the ocean's heat deficit becomes ice `ΔV_f`): treated as open-water growth, new area
  `ΔA = min(ΔV_f / h₀, 1 - A)`. Freezing beyond the open water thickens the ice.
- **Top melt** (new `filter!` step 0): the ice step stores the top melt flux in `sea_ice_top_melt` as now; `filter!`
  removes `top_melt · Δt / ρL` from `V`, and what exceeds the ice present warms an interactive ocean (as step 1 does
  now). The ocean step keeps reading `sea_ice_top_melt` to leave that energy out of the SST. To check during
  implementation: `filter!` runs over all stored time levels of the ocean variables, so the top melt must be
  removed once per time step, matching what the ocean subtracts from the SST.
- **Top and bottom melt** (`filter!` steps 0 and 3): area from Hibler's melt law integrated over the step,
  `A_new = A · sqrt(V_new / V_old)` (guarded division, `A = 0` where `V = 0`). Exact for any step, stays in [0, A],
  no square-root inverse of a closure.
- **Thickness** for conduction and the basal melt: `h = V / A`, bounded below by a minimum thickness so that the
  conductance `k/h` stays finite for very thin ice.
- **Parameters:** remove `thin_ice_thickness` and `pack_ice_thickness`; add `lead_closing_thickness` h₀ = 0.5 m (Hibler
  1979, MITgcm default).
- **Initial conditions:** a concentration set by the user gets a volume `V = A · h_init`.
- **Prescribed SST** (not interactive): the heat deficit sets a minimum volume as now; capped at the initial
  thickness (1.5 m), see decision 4; its area follows from the lead closing as for any freezing.

### 2. Trim the variable list

| Array | Now | Change |
|---|---|---|
| `sea_ice_drag_heat`, `sea_ice_drag_humidity` | 2 | always equal (`sea_ice_drag!` writes the same value to both) → one `sea_ice_drag` |
| `sea_ice_conductive_flux` | 1 | written, read nowhere in `src/` → remove (an output variable if wanted) |
| `sea_ice_volume` tendency | 1 | only the top melt used it; the top melt moves to `filter!` → remove |
| `sea_ice_top_melt` | 1 | keep: carries the top melt from the ice step to the ocean step (`ocean.jl`, SST) and to `filter!` |
| `sea_ice_air_humidity` | 1 | the lowest-layer humidity of the same step; read `vars.grid.humidity` in the ice kernel → remove (verify it is unchanged between the flux and the ice step) |
| `sea_ice_heat_conductance`, `sea_ice_humidity_conductance` | 2 | keep: they carry the flux damping of each flux (`surface_flux_damping`), which differs for heat and humidity and is needed so the ice gets exactly what the atmosphere receives |
| `sea_ice_albedo` | 1 | remove: the ice albedo is a constant parameter (`albedo_ice`) of `OceanSeaIceAlbedo` and `JinOceanAlbedo`. The ice step reads it from the albedo scheme (a small dispatched function, e.g. `sea_ice_albedo(scheme)`), as the IFS takes its sea ice albedo from a climatology instead of a stored field; for ocean albedo schemes without an ice albedo the ocean albedo at the grid point is used, as the round-3 fallback did |

Result: 12 → 7 arrays: prognostic `V`, `A` and `T_i` (each carries state from step to step and is restarted), and
the parameterization arrays `sea_ice_top_melt`, `sea_ice_drag` and the two conductances. The concentration is
prognostic because it carries its own state, no longer a copy of `V`, answering Max's point.

## Testing and verification

- Unit tests, `--check-bounds=yes`: lead closing (`ΔA = ΔV_f/h₀`, capped at 1 - A); melt law for top and bottom melt
  (`V/A²` constant under melt, `A = 0` iff `V = 0`, `0 ≤ A ≤ 1`); top melt in `filter!` (beyond the ice it warms the
  ocean, energy exact); thickness bound; initial volume from a set concentration; the ice albedo read from each
  ocean albedo scheme (and the fallback).
- Energy closure to Float32 rounding (existing ledger tests: ocean heat content minus ρL·V), restart, GPU vs CPU
  (`test/GPU/primitive_wet.jl`), Enzyme/Reactant left to CI as before.
- Trim: results bit-identical before and after removing each array (one commit per array), except the move of the
  top melt into `filter!`, which changes when the melt is applied (checked for energy closure instead).
- Climate changes: rerun the 10 × 3-year ensemble and the Earth comparison (main, #1415 head, this round) and report.
- Runic formatting, CHANGELOG line updated, docs build.

### Results (2026-12-19)

- Trim: bit-identical to the base revision (20 days T32 L8, vorticity, temperature, humidity, pressure, SST, ice
  volume, concentration, ice surface temperature).
- Unit tests, `--check-bounds=yes`: the 13 test files that touch sea ice pass; GPU tests (CUDA, without Reactant) pass.
  The tests found one bug, fixed: a prescribed ocean has no ocean tendencies at all once the volume tendency is gone.
- Ensemble, 10 × 3 years + 3 runs at Δt = 20 min, T32 L8 Float32 GPU, against round 3 with the melt cap: no blow-ups;
  energy ledger max |residual| 0.05 W/m² per step (0.10 at Δt = 20 min), as round 3. Years 2-3: ice volume −19 % (N),
  −25 % (S); ice area +2 % (N), +8 % (S), so thinner ice over a larger area; Arctic March area +10 %, September −12 %;
  global SST −0.2 K. Δt = 20 and 40 min agree within 1-2 %. Ice still growing in year 3 in both versions.
- Earth runs, 3 years, four longwave schemes (year-3 means vs round 3): OneBand Arctic area 27.9 vs 28.4 M km²,
  volume −19 %; Jeevanjee within 1-5 %; ecCKD (warm, nearly ice-free) within the small ice amounts; AnalyticBand
  reached 3 years without NaN (round 3 failed in its third winter from the negative shortwave on main; the shortwave
  is unchanged, so this is a different trajectory, not a fix). Tables: speedyweather_pr/round4/ens/analysis_r4.txt and
  round4/earth/compare_r4.txt (outside the repository).
- Run time: no measurable change (ensemble members 140-164 s vs 130-137 s for round 3 alone; Earth runs 6-7 min as before).

## Documentation changes

`docs/src/sea_ice.md`: replace the closure section with Hibler's two-level equations, cite Hibler (1979) in
`references.bib`, explain the relation to the old closure in one sentence at most; list the variables. Albedo
section: the ice albedo comes from the ocean albedo scheme (no stored field), citing the IFS approach.

## Decisions for Todd

1. h₀: **one global 0.5 m** (Hibler 1979, MITgcm default). Decided (Todd, 2026-12-18).
2. Minimum thickness for conduction: **a parameter, default 0.1 m**. Decided (Todd, 2026-12-18).
3. Thickness given to a concentration set at the start: **1.5 m, the fixed sea ice thickness of the IFS** (a new
   parameter). Decided (Todd, 2026-12-18).
4. Prescribed SST: the minimum volume set by the heat deficit is capped at **the same 1.5 m initial thickness**
   (no extra parameter; was `pack_ice_thickness` = 2.5 m). Only runs with a prescribed SST have this cap; with an
   interactive ocean the ice keeps thickening without a maximum. Decided (Todd, 2026-12-18).

## Known limitations

No thickness categories, lateral melt or ice dynamics (as before). The slab ocean has a single temperature under water
and ice, so the open-water growth is the freezing beyond the conductive growth at the base, not a separate open-water
budget. With a leapfrog ocean (not the default, which is EulerForward with one prognostic level) every stored time level
is adjusted by one time step of melt and freezing; energy is then conserved only up to the leapfrog's time filter
(a ledger of the level mean gave -0.007 W/m² with ice, -0.001 W/m² without). The ice holds the SST at freezing on both
levels, so every leapfrog step has a kink that the Williams filter with α = 0.53 shifts out of the level mean; with
α = 0.5 the same ledger closes to 3e-13 W/m² (review of 2026-12-19). Melting keeps
`V/ℵ²`, so a nearly melted point can keep a thin (mm) layer at a small concentration until it is gone; it carries
little energy and conducts with at least `minimum_thickness`.

## Future work

None proposed in the PR (per scope).
