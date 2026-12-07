# Betts-Miller convection: choice of the parcel start level

> Status: **in progress**. Option for the level the Betts-Miller parcel is lifted from, so the scheme can respond to elevated instability above a rain-cooled surface layer. Signed off by Pier Luigi Vidale on 2026-12-07 (moist static energy as θₑ proxy, search in the lowest ~200 hPa).

Date of initial draft: 2026-12-07

Base revision: 3209cd7d8d1d46617da8b101c13ac6712d946fb5 (main, "Fix extended differentiability tests (LTA error message noinline) (#1461)")

## Originating prompt

> I think that all our developments have now been merged. Can we re-sync to the main branch and initiate work on the Betts-Miller parcel ascent?

Earlier context: issue #1426 (suggestion 3, "boundary-layer-mean parcel", agreed by the developers as a separate PR) and the follow-up comments on #1426 with the T512 extremes diagnosis.

## Revision log

- 2026-12-07: first draft.
- 2026-12-07: signed off, implemented. `pseudo_adiabat!` takes the parcel `(k₀, T, q)` as an optional last argument (default: the lowermost layer) and still returns only the LZB; `convection!` calls `parcel_start`. Unit tests pass. A 2-day T32 L24 run with the default is bit-identical to main. Layer-invariance and T512 runs to do.

## Problem description

`pseudo_adiabat!` always lifts the parcel from the lowermost model layer (`k = nlayers`). Two problems follow at high vertical and horizontal resolution:

1. **Layer dependence.** At L100 the lowermost layer is about 19 m thick and carries the surface-flux extremes; at L8 it is about 400 m thick and is effectively a boundary-layer mean. The parcel therefore represents different air depending on the number of layers.
2. **Elevated convection is missed.** At T512 L100 the grid-point storms (P ≥ 200 mm/day) are elevated moist ascent fed at about 850 hPa above a rain-cooled surface layer:
   - convergence peaks at 850 hPa, close to zero at 1000 hPa;
   - the column is nearly saturated from 850 to 300 hPa;
   - the surface layer is 1.7–2.7 K colder than at ordinary convecting points.

   A parcel lifted from that cold, stable surface layer is not buoyant, so Betts-Miller does little. The large-scale condensation then runs away at the grid scale; only 11–38 % of the rain at these points is convective.

## Background

- **Frierson (2007)** lifts the parcel from the lowest level. Operational and CAPE-based schemes commonly use a mixed-layer parcel (mean of the lowest ~50–100 hPa) or a most-unstable parcel (highest θₑ in the lowest ~300 hPa).
- **A mixed-layer parcel was tried before** (prototype, #1426 follow-up): the mean T and q of the lowest 50 hPa as the parcel *and* as the start of the reference profile. Deep convection switched off (convective fraction ≈ 0.01 at L48–L100). The reference profile in the lowest layers became the cooler mixed-layer temperature, so ∫(T_ref − T)dσ was dominated by the superadiabatic surface layers, turned negative, and most columns were classified as non-convecting.
- **Lesson:** the parcel start must not force a reference profile onto the layers *below* the parcel's origin. Those layers are either the source air (mixed layer) or air the convection doesn't draw from (elevated convection). They should stay at T_ref = T, q_ref = q, so they contribute exactly zero to the criterion, as the levels above the level of zero buoyancy (LZB) already do.

## Summary of changes

A new component option `parcel` on `BettsMillerConvection`, of abstract type `AbstractParcelStart` (isbits, GPU-safe, like `AbstractEntrainment`):

| Type | Start level k₀ | Parcel T, q | Default |
|---|---|---|---|
| `SurfaceParcel()` | `nlayers` | lowermost layer | **yes**, bit-identical to main |
| `MostUnstableParcel(; σ_search = 0.8)` | layer with the highest moist static energy h = cₚT + Φ + Lᵥq among layers with σ ≥ `σ_search` | that layer | no |
| `MixedLayerParcel(; depth = 0.05)` | top layer of the mixed layer, σ ≥ 1 − `depth` | Δσ-weighted mean of T (via θ) and q over the mixed layer | no |

- Moist static energy is used as a cheap, monotonic proxy for θₑ. Φ is already available in `vars.dynamics.geopotential`.
- `σ_search = 0.8` searches the lowest ~200 hPa, enough to reach the 850 hPa feeding level seen at T512. `depth` and `σ_search` are in σ, so the choice is independent of the number of layers.
- `MixedLayerParcel` is option (a) from #1426: the mixed layer is used only for the ascent.

**Changes inside `pseudo_adiabat!` and `convection!`:**
1. `pseudo_adiabat!` gets the start level k₀ and the parcel T, q from `parcel_start(parcel, ij, temp, humid, geopotential, σ, Δσ, atmosphere)`. It returns `(level_zero_buoyancy, k₀)`.
2. Levels below k₀ (k > k₀) are set to the environment, T_ref = T and q_ref = q, exactly as above the LZB. The ascent loop runs from k₀ − 1 upwards. Its fixed trip count over the full column stays: levels outside [LZB, k₀] are written with the environment.
3. In `convection!`, the column for the Frierson corrections is [LZB, k₀] instead of [LZB, nlayers]:
   - Δσ_lzb = σ_half[k₀ + 1] − σ_half[LZB] (equations 5, 6 and 14, 15);
   - the `in_column` mask becomes `LZB ≤ k ≤ k₀`, for ΔT, fq and Qref.
   - Pq, PT and the rain integral need no change: levels outside the column contribute exactly zero.
4. For `SurfaceParcel`, k₀ = nlayers, so every expression reduces to the current code and the result is bit-identical. This will be checked by a test.
5. The convective snow check (lowermost layer temperature) and `cloud_top` are unchanged. `BettsMillerDryConvection` is unchanged; it could get the same option later.

## Testing and verification

1. **Unit tests** (`test/parameterizations/convection.jl`):
   - `SurfaceParcel` reproduces the current tendencies bit-for-bit on the existing test columns.
   - On a column where the surface has the highest h, `MostUnstableParcel` equals `SurfaceParcel`.
   - Idealised elevated column: a −3 K, drier surface layer under a moist, conditionally unstable 850 hPa layer.
     - `SurfaceParcel` gives no convection.
     - `MostUnstableParcel` gives deep convection with k₀ at the moist layer, no tendencies below k₀, and rain > 0.
   - `MixedLayerParcel`: no tendencies inside the mixed layer, and a convective fraction that does not collapse (guards against the earlier failure).
   - All three run on GPU / KernelAbstractions (existing parameterization test harness).
2. **Layer invariance:** T31 L8, L24, L48, L100, 10 days, days 5–10 means. Same set-up as the #1426 tests, now on main with #1422, #1429, #1431 and #1444. Compare:
   - precipitation;
   - convective fraction;
   - the tropical T and q profiles.
3. **Extremes:** T512 L100 on JASMIN, 10 days, with `MostUnstableParcel` against the default. Compare:
   - the number of grid points with P ≥ 200 mm/day;
   - the convective share of their rain;
   - the 99.9th percentile.
   This needs the user's go-ahead to submit.
4. **Cost:** timing of `convection!` with each option (one extra pass over the lowest ~20 % of the column).

## Documentation changes

- `docs/src/convection.md`: a paragraph on the parcel start options, the elevated-convection motivation, and the "no adjustment below the parcel origin" rule.
- CHANGELOG entry.

## Known limitations

- Moist static energy is a proxy for θₑ. It ranks parcels slightly differently in very moist or cold columns.
- `MostUnstableParcel` can switch k₀ between neighbouring layers from one step to the next. That may add noise to the tendencies; to be checked in the runs.
- σ-coordinate formulation (as the rest of the scheme). With hybrid coordinates (#1236) σ_search and depth would become pressure ratios.

## Future work

- The same option for `BettsMillerDryConvection`.
- A start level taken from the boundary-layer height diagnosed by `BulkRichardsonDiffusion` (#1422), instead of a fixed σ depth.
- Revisit `ImplicitCondensation.time_scale` (multiples of Δt) and limiting large-scale condensation in convectively unstable columns, if the grid-point storms persist.
