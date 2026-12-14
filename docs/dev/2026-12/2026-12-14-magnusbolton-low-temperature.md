# Non-finite saturation vapor pressures at very low temperatures

> Status: **completed**. `MagnusBolton` and both Clausius-Clapeyron formulations clamp temperature so eₛ underflows to 0 instead of becoming Inf/NaN.

Date of initial draft: 2026-12-14

Base revision: 3ca9c00993b9a0d472906901cbeff01ad77950b0

## Originating prompt

> Have a look at PR1476, Brian fixed IFSMixedPhase but MagnusBolton needs a similar fix, if you agree open a PR for this

## Revision log

> Check the other implementations for similar problems please and if they exist add to the same PR

A scan of all four formulations over 0–350 K found NaN at exactly 0 K in `ClausiusClapeyronConstantL`
(gradient, 0 · L/(R·0²)) and `ClausiusClapeyronLinearL` (value and gradient, (T/T₀)^a with a ≈ -4.86
is Inf, times exp(-∞) = 0). Both now clamp T to at least 1 K (`at_least_one_kelvin`), where eₛ and its
gradient have already underflowed to exactly 0 in Float32 and Float64. `IFSMixedPhase` (after #1476)
is fine.

## Problem description

`MagnusBolton` evaluates `eₛ(T) = e₀ exp(a (T - T₀)/(T - T₀ + b))`. The denominator vanishes at
`T₀ - b = 29.65 K`. Above it the exponent goes to -∞ (eₛ → 0, harmless); below it the exponent is
large and *positive* (≈163 at 0 K), so `exp` overflows to Inf in Float32 (and in Float64 just below
29.65 K). Such temperatures occur, e.g., as a 0 K land temperature over ocean cells (see #1476),
and an Inf saturation vapor pressure propagates NaNs into the humidity calculations.

## Background

#1476 fixed the analogous problem in `IFSMixedPhase` (the default) by evaluating each phase's
Tetens term only where it has weight. `MagnusBolton` has a single term, so there is nothing to
weight away; the issue is the singularity itself.

## Summary of changes

- In `saturation_vapor_pressure` and `grad` for `MagnusBolton`, evaluate at `max(T, T₀ - b + 1)`.
  1 K above the singularity the exponent is ≈ -4285, so eₛ and its gradient underflow to exactly 0
  in Float32 and Float64. The result is unchanged for all T > 30.65 K (where eₛ is already 0), is
  continuous, branch-free (GPU/AD friendly), and gives eₛ = 0 below.
- `ClausiusClapeyronConstantL`, `ClausiusClapeyronLinearL`: clamp T to at least 1 K in value and gradient.
- Generalise the low-temperature test from #1476 to cover all four formulations.

## Testing and verification

`SpeedyWeather/test/parameterizations/thermodynamics.jl`: eₛ and its gradient finite and ≥ 0 for
T ∈ 0–60 K and 200–350 K in Float32 and Float64, and eₛ(0 K) == 0, for all four formulations.

## Documentation changes

None.

## Known limitations

The formula is only accurate between -35˚C and 35˚C anyway; this fix only ensures finite values.

## Future work

None.
