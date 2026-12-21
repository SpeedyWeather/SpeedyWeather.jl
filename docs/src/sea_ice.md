# Sea ice models

The following describes the currently implemented sea ice models, which are

```@example sea_ice
using InteractiveUtils # hide
using SpeedyWeather
subtypes(SpeedyWeather.AbstractSeaIce)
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
effect, this will be discussed in `ThermodynamicSeaIce` below.

## Thermodynamic sea ice model

Thermodynamic sea ice models do not account for advection through wind and currents or rheological processes
but are only concerned with local freezing, ice growth and melt and the thermodynamic processes involved.
The `ThermodynamicSeaIce` model defined here uses only sea ice concentration ``c`` in units of
``[\text{m}^2/\text{m}^2]`` as a prognostic variable.

Melting and freezing is dependent on the sea surface temperature ``SST`` at the previous time step ``i-1``
and the current ``i`` and air-sea fluxes applied to get from one time step to the other.
Sea ice may modify the sea surface temperatures SST (particularly in the case of freezing) and so we denote the
uncorrected SST with ``SST^*`` meaning that the sea ice time step has not been applied yet.
The time step size is ``\Delta t``.

Air-sea fluxes ``F`` of heat and humidity are reduced following a simple sea ice concentration-dependent
scaling

```math
F \leftarrow \frac{F}{1 + \frac{c_{i-1}}{c_s}} \\
```
With ``c_s = 0.01`` meaning that at a sea ice concentration of ``c_{i-1} = 1`` at the previous time step only 1% of the
flux goes through the ice. The albedo ``a`` is chosen linearly with respect to sea ice concentration

```math
a = a_o + c_{i-1}*(a_i - a_o)
```
with ``a_o = 0.06`` the albedo of ocean, and ``a_i = 0.6`` the albedo of ice.

Now determine a tendency in sea ice concentration ``\Delta c`` from the melting and freezing, both proportional to the
difference of the sea surface temperature to freezing temperature with freeze rate ``f`` in ``[\text{m}^2/\text{m}^2/K]``
and melt rate ``m`` in ``[\text{m}^2/\text{m}^2/s/K]``. The freeze rate misses a ``1/s`` in the units as it is applied with
``1/\Delta t`` below because ``\min(SST_i^* - T_f, 0)`` estimates ``\Delta t rF`` from above not purely the
(insulated) flux ``rF``

```math
\begin{aligned}
\Delta c &= -m \max(SST_i^* - T_f, 0) - \frac{f}{\Delta t} \min(SST_i^* - T_f, 0) \\
c_i^* &= c_{i-1} + \Delta t \Delta c
\end{aligned}
```

These corrections are not applied directly in place. The sea ice concentration bound is enforced
exactly, after the full time step, via `filter!` (see [Filtering](@ref) below). The sea surface
temperature correction, however, is only added as a tendency (alongside the other SST tendencies,
e.g. from radiative and turbulent fluxes) for the time stepper to integrate; there is no
equivalent post-hoc clamp for sea surface temperature. So while ``c_i`` is always exactly within
``[0, 1]``, ``SST_i \geq T_f`` is only approximately enforced (exactly so for an isolated
Euler-forward step, but not guaranteed once other sea surface temperature tendencies act within
the same time step too):

```math
\begin{aligned}
SST_i &\approx \max(SST_i^*, T_f) \\
c_i &= \max( \min( c_i^*, 1) , 0)
\end{aligned}
```

### Filtering

Sea ice concentration cannot always be kept in ``[0, 1]`` through a tendency alone (e.g. when
combined with other tendencies that push it outside those bounds), so `ThermodynamicSeaIce`
clamps it after the time step instead. SpeedyWeather calls `filter!(vars, model.sea_ice, model)`
(and similarly for `model.ocean`, `model.land`) once every time step, after all prognostic
variables have been updated, so that components can apply such corrections that don't fit
naturally into a tendency. (See also [Ocean models](@ref) and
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

Note that the insulating factor (``r`` above) of sea ice on air-sea fluxes is controlled
in `SlabOcean` which takes as keyword argument `sea_ice_insulation = (x) -> x` a function
of one argument (the sea ice concentration) yielding the reduction of air-sea fluxes,
see [Slab ocean](@ref). So you likely want to map 0 to 0 with that function to have
no insulation (i.e. no impact) in the case of no ice.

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

or as part of `OutputVariables.Ocean()`

```@example sea_ice
add!(model, OutputVariables.Ocean())
```

For more information see [Output variables](@ref).