# Sea ice models

The following describes the currently implemented sea ice models, which are

```@example sea_ice
using InteractiveUtils # hide
using SpeedyWeather
[subtypes(SpeedyWeather.AbstractPrescribedSeaIce); subtypes(SpeedyWeather.AbstractDynamicSeaIce)]
```

## No sea ice

You can set `sea_ice = nothing` which will not touch the initial
`variables.prognostic.ocean.sea_ice_concentration` (which when allocated is zero),
nor advance it. But you may use `set!(simulation, sea_ice_concentration=...)` to set the
sea ice concentration manually. No sea ice does not do anything on every time step
so your manual modifications will prevail after `initialize!`.

To be used like

```@example sea_ice
spectral_grid = SpectralGrid(truncation=32)
model = PrimitiveWetModel(spectral_grid; sea_ice=nothing)
model.sea_ice
```

Note that in SpeedyWeather the sea ice model and its [albedo](@ref "Albedo") are defined
independently, means you can have a sea ice model without affecting the albedo
and `sea_ice=nothing` but set the sea ice concentration manually and use its albedo
effect, this will be discussed in `ThermodynamicSeaIce` below. The sea ice concentration also
lowers the surface longwave emission of the ocean, with any sea ice model and also with
`sea_ice=nothing`, see [Radiation](@ref).

## Thermodynamic sea ice model

Thermodynamic sea ice models do not account for advection through wind and currents or rheological processes
but are only concerned with local freezing, ice growth and melt and the thermodynamic processes involved.
`ThermodynamicSeaIce` has the sea ice volume per unit ocean area ``V`` [m]
(`variables.prognostic.ocean.sea_ice_volume`), the sea ice concentration ``ℵ`` (the area fraction of the ocean covered
by ice, `sea_ice_concentration`) and the ice surface temperature ``T_i`` (`sea_ice_surface_temperature`) as
prognostic variables: volume and concentration as in the two-level model of [Hibler1979](@citet), the ice surface
temperature from the surface energy balance below. The ice thickness is ``h = V/ℵ``.

### Thickness and concentration

Volume and concentration change together as in [Hibler1979](@citet).
Ice frozen in open water closes it, as new ice of the lead closing thickness ``h_0 = 0.5~\text{m}``
(`lead_closing_thickness`),

```math
ℵ \leftarrow \min(ℵ + ΔV_{open}/h_0, 1)
```
for a gain of ice volume in open water ``ΔV_{open} > 0``. Ice grown at the base by the heat conducted through the
ice, ``ℵ F_c Δt/(ρ_i L_f)`` (see below), thickens the ice at constant concentration, so ``ΔV_{open}`` is the ice frozen
in a time step beyond that. This approximates Hibler's open water growth, which Hibler and SI3
[Vancoppenolle2023](@citep) compute from the heat budget of the open water alone: the slab ocean has a single
temperature under water and ice. Melting removes area as
``\partial ℵ/\partial V = ℵ/(2V)``, i.e. for ice thicknesses spread evenly between zero and twice the mean, which is
integrated exactly over a time step,

```math
ℵ \leftarrow ℵ \sqrt{V_{new}/V_{old}},
```
keeping ``V/ℵ^2``; without ice left the concentration is zero. For the conduction through the ice the thickness is at
least ``h_{min} = 0.1~\text{m}`` (`minimum_thickness`), the minimum ice thickness of SI3 [Vancoppenolle2023](@citep),
which keeps the conduction through thin ice finite. SI3 thickens thinner ice to it at a lower concentration, here it
only bounds the thickness used for the conduction. Ice given only by a concentration (initial conditions) has the
thickness ``h_{init} = 1.5~\text{m}`` (`initial_thickness`), the fixed sea ice thickness of the IFS
[IFSCycle50r1](@citep).

### Ice surface temperature

Each ocean grid point is split into open water ``1 - ℵ`` at the sea surface temperature and ice ``ℵ`` at its
surface temperature ``T_i``, which, as the surface tiles of the IFS [IFSCycle50r1](@citep), have their own albedo,
heat and humidity drag and turbulent fluxes (the momentum drag is not tiled); the atmosphere receives their
area-weighted mean. Heat is conducted through the ice
(zero-layer model, [Semtner1976](@citet), but without its snow cover), ``F_c = k (T_f - T_i)/h``, from the base at the freezing temperature
``T_f`` with the conductivity ``k = 1~\text{W/m/K}`` (`conductivity`), about half of that of pure sea ice to account for the insulating
snow cover. The ice surface temperature follows from the
surface energy balance

```math
ϵσT_i^4 + \frac{k}{h}(T_i - T_f) + c_p C_H (T_i - T_a) + L_v C_Q (q^*(T_i) - q_a) = (1 - α_i) R_{sd} + R_{ld}
```
with the ocean emissivity ``ϵ`` of the longwave scheme, the ice albedo ``α_i`` (`albedo_ice` of the ocean albedo),
the downward shortwave ``R_{sd}`` and longwave ``R_{ld}`` at the surface, and the sensible and latent heat exchange with
the air of temperature ``T_a`` and humidity ``q_a`` as in the surface fluxes, ``C_H = ρ C_h |V|`` and
``C_Q = ρ C_q |V|``, with drag coefficients over ice from the bulk Richardson number at ``T_i`` and a roughness length
of ``10^{-3}`` m (`roughness_length`, as the IFS). Evaporation from ice uses the latent heat of condensation as
everywhere in SpeedyWeather and does not remove ice, a simplification: sublimation would take the latent heat of
sublimation (condensation plus fusion) and remove ice, as in CICE and the IFS. The balance is solved in the sea ice time step with six Newton
steps (`newton_steps`) from the previous ``T_i``, bounded below by 150 K (`minimum_temperature`, a numerical guard of this model, which in the tests only acts on
unphysical inputs) and capped at the melting temperature ``T_m = 0˚C`` (`melting_temperature`); the surplus then melts
ice at the top. The next time step's radiation, drag and fluxes use
this ``T_i``. Like open water and land, the ice absorbs all of the downward longwave and emits ``ϵσT_i^4``, as
none of the longwave schemes reflects longwave radiation at the surface. This is a simplification: by Kirchhoff's law
a surface of emissivity ``ϵ`` absorbs only ``ϵ R_{ld}``, as in Icepack [Icepack2026](@citep), so with ``ϵ < 1`` the
ice absorbs ``(1 - ϵ) R_{ld}`` too much (a few W/m² with ``ϵ = 0.98``, more with smaller emissivities).

### Energy budget

The ocean under the ice is charged exactly the surface fluxes the atmosphere receives, so energy is conserved. The
`SlabOcean` subtracts the top melt from its budget in the time step. After every time step `filter!` applies, with
``C`` the heat capacity per area of the mixed layer, ``ρ_i = 917~\text{kg/m}^3`` and
``L_f = 3.34 \times 10^5~\text{J/kg}`` (`density`, `latent_heat_fusion`),

0. top melt: ``V \leftarrow V - ℵ \times \text{surplus} \, Δt/(ρ_i L_f)``, the concentration following the melt law above;
1. top melt beyond the ice present warms the ocean instead, ``SST \leftarrow SST + ρ_i L_f \max(-V, 0)/C``;
2. freezing: the ocean's heat deficit below freezing becomes ice, ``V \leftarrow V + C \max(T_f - SST, 0)/(ρ_i L_f)``,
   only the part beyond the conductive growth at the base closing open water;
3. bottom melt: a flux ``γ \max(SST - T_f, 0)`` per ice area melts at most the ice present, paid for by the ocean,
   with ``γ = ρ_w c_w c_h u^*`` [MaykutMcPhee1995](@citep), ``c_h = 0.006`` (`basal_heat_transfer_coefficient`) and
   a fixed ``u^* = 0.005~\text{m/s}`` (`ocean_friction_velocity`), about ``125~\text{W/m}^2\text{/K}``, the
   concentration following the melt law above. As in Icepack [Icepack2026](@citep), but there ``u^*`` follows from
   the ice-ocean stress, only bounded below (`ustar_min`); without ocean currents SpeedyWeather uses a fixed value
   typical of those observed under Arctic sea ice [McPhee2008, Peterson2017](@citep).

Then ``C \cdot SST - ρ_i L_f V`` changes only by the surface fluxes. A change of the SST smaller than
its precision rounds (Float32: about ``3 \cdot 10^{-5}`` K), so the ice melts or freezes only as much as the rounded SST
change pays for, and no latent heat is lost to rounding.
Over a prescribed ocean the SST is not changed, so energy is not conserved there; its heat deficit below freezing
with a nominal 50 m mixed layer (`prescribed_ocean_heat_capacity`, a choice of this model) sets a minimum ice volume, at most ``h_{init}``.
With a leapfrogged ocean (`Leapfrog(spectral_grid, ocean = nothing)`) both of its time levels are adjusted every time
step by one time step of melt and freezing, as the ocean pays for them on average; energy is then conserved only up
to the leapfrog's time filter, whose Williams parameter ``α ≠ 0.5`` does not conserve the mean of the two time levels
(exactly with `EulerForward` for the ocean, the default).

The albedo of the ocean part blends linearly with the concentration, ``α = α_o + ℵ(α_i - α_o)``, with ``α_i = 0.6``
(`OceanSeaIceAlbedo` and `JinOceanAlbedo`), a constant of the albedo scheme that the ice surface balance also uses, not
stored per grid point (the IFS instead prescribes a monthly climatology of the sea ice albedo after
[EbertCurry1993](@citet)). With an ocean albedo without sea ice (e.g. `GlobalConstantAlbedo`) the ice
uses that albedo. `PrescribedSeaIce` and `sea_ice = nothing`
have no ice surface temperature: their ice emits at the surface air temperature (at most the SST) and the heat and
humidity fluxes are reduced by ``1 + ℵ/c_s`` with ``c_s = 0.01`` (`sea_ice_insulation` of the ocean fluxes).

Set both the `sea_ice_volume` and the `sea_ice_concentration` (e.g. with `set!`), ``V = ℵ h``. Ice volume without a
concentration is given that of ice of thickness ``h_{init}``, and a concentration without volume the volume of ice of
thickness ``h_{init}`` (both after the next time step, as initial conditions). Initial concentrations are converted to
volumes of ice of thickness ``h_{init}`` in `initialize!`.

### Filtering

SpeedyWeather calls `filter!(vars, model.sea_ice, model)`
(and similarly for `model.ocean`, `model.land`) once every time step, after all prognostic
variables have been updated, so that components can apply such corrections that don't fit
naturally into a tendency, here top melt, freezing and bottom melt. (See also [Ocean models](@ref) and
[Land surface model](@ref) for the respective `filter!` methods.)

### Usage

To be created like

```@example sea_ice
sea_ice = ThermodynamicSeaIce(spectral_grid)
```

and most often together with an albedo that scales linearly with sea ice concentration

```@example sea_ice
albedo = OceanLandAlbedo(ocean=OceanSeaIceAlbedo(spectral_grid), land=AlbedoClimatology(spectral_grid))
```

Using `ocean=GlobalConstantAlbedo(0.06)` instead would disable the effect of sea ice on
albedo (basically an ocean-coloured sea ice), then passed on to the model constructor

```@example sea_ice
model = PrimitiveWetModel(spectral_grid; sea_ice, albedo)
nothing # hide
```

`ThermodynamicSeaIce` does not use the insulation factor ``1 + ℵ/c_s`` above. For sea ice without an ice surface
temperature its ``c_s`` is the number `sea_ice_insulation` of the ocean heat and humidity fluxes, smaller values
insulate more

```@example sea_ice
surface_heat_flux = SurfaceHeatFlux(spectral_grid,
    ocean=SurfaceOceanHeatFlux(spectral_grid, sea_ice_insulation=0.02))
surface_humidity_flux = SurfaceHumidityFlux(spectral_grid,
    ocean=SurfaceOceanHumidityFlux(spectral_grid, sea_ice_insulation=0.02))
model = PrimitiveWetModel(spectral_grid; sea_ice=PrescribedSeaIce(spectral_grid),
    surface_heat_flux, surface_humidity_flux)
nothing # hide
```

## Sea ice climatology

The `SeasonalSeaIceClimatology` is the sea ice counterpart of the
[Seasonal ocean climatology](@ref): it reads monthly sea ice concentration
fields from file, interpolates them in time on every time step and writes them to
`variables.prognostic.ocean.sea_ice_concentration`. Created like

```@example sea_ice
sea_ice = SeasonalSeaIceClimatology(spectral_grid)
```

and passed on to the model constructor like

```@example sea_ice
model = PrimitiveWetModel(spectral_grid; sea_ice)
nothing # hide
```

By default the climatology is the file `sea_ice.nc` from
[SpeedyWeatherAssets](https://github.com/SpeedyWeather/SpeedyWeatherAssets),
a monthly sea ice concentration on a 96x48 full Gaussian grid with the same months and land mask
as the sea surface temperature climatology. Use the options `file`, `path`, `from_assets` and `version` to load
another file, see `?SeasonalSeaIceClimatology`. The sea ice concentration is interpolated onto the model grid
in `initialize!` and is zero over land and at ocean points without data nearby. As for the ocean
climatology, the time of the year comes from the clock in `variables.prognostic.clock`, so
`initialize!(model, time=DateTime(2000, 3, 1))` starts with the climatology of March.

Only the concentration is prescribed: freezing and melting do not exchange heat with the ocean,
and the sea surface temperature under the ice is not constrained. With a prescribed sea surface
temperature, e.g. `ocean = SeasonalOceanClimatology(spectral_grid)`, this makes no difference.
With a [Slab ocean](@ref), which is the default, the ice cover follows the climatology regardless of
the sea surface temperature. The seasonal latent heat of freezing and melting is not exchanged
with the ocean (over a year this balances, as the climatology is periodic), and the sea surface
temperature under the ice can drop below freezing. The sea ice still insulates the ocean from the
surface heat and humidity fluxes, and it changes the albedo with `OceanSeaIceAlbedo` as described above.

## Output

And output is added like

```@example sea_ice
add!(model, OutputVariables.SeaIceConcentration())
```

With `ThermodynamicSeaIce` also its sea ice volume per unit ocean area (the prognostic variable) and the
ice surface temperature

```@example sea_ice
add!(model, OutputVariables.SeaIceVolume(), OutputVariables.SeaIceSurfaceTemperature())
```

`OutputVariables.Ocean()` adds the sea ice concentration together with the sea surface temperature, but not
the sea ice volume or the ice surface temperature

```@example sea_ice
add!(model, OutputVariables.Ocean())
```

A restart file written before the sea ice volume became a prognostic variable has a concentration but no
volume; the ice there is given the volume of ice of thickness ``h_{init}`` after the first time step.

For more information see [Output variables](@ref).