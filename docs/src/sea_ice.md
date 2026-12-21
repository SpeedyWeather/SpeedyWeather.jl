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
effect, this will be discussed in `ThermodynamicSeaIce` below. The sea ice concentration also
lowers the surface longwave emission of the ocean, with any sea ice model and also with
`sea_ice=nothing`, see [Radiation](@ref).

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

Melting and freezing are both proportional to the difference of the sea surface temperature to the freezing
temperature ``T_f``, with the melt rate ``m`` in ``[\text{m}^2/\text{m}^2/s/K]`` and the freeze rate ``f`` in
``[\text{m}^2/\text{m}^2/K]``. Existing ice melts as a tendency

```math
\frac{\partial c}{\partial t} = -m \max(SST - T_f, 0) \quad \text{for } c > 0
```

and freezing is an adjustment after the time step (see [Filtering](@ref) below): the deficit below freezing
becomes ice in the open water,

```math
\Delta c = \min\left( f \max(T_f - SST^*, 0), 1 - c^* \right)
```

with ``SST^*, c^*`` the values after the time step. Over a prescribed ocean the sea surface temperature is not
changed and only sets a minimum concentration ``c \geq \min(f \max(T_f - SST, 0), 1)``.

### Energy conservation

With an interactive ocean (e.g. `SlabOcean`) the ocean pays and receives the latent heat of the ice.
Freezing ``\Delta c`` warms the sea surface temperature by ``\Delta c / f``, melting cools it by
the same amount, as a tendency ``-m \max(SST - T_f, 0)/f`` next to the surface fluxes. All ice therefore has the
thickness ``h = C/(\rho_i L_f f)``, with ``C`` the heat capacity of the mixed layer, ``\rho_i`` the density of ice and
``L_f`` its latent heat of fusion (``h \approx 1.37`` m for the default 50 m mixed layer and ``f = 0.5``/K),
and the ocean heat content minus the latent heat stored in the ice

```math
C \, SST - \rho_i L_f h c = C \left( SST - \frac{c}{f} \right)
```

changes only by the surface fluxes. Melt beyond the ice present gives its heat back to the ocean. Under full
cover, a deficit that cannot freeze into open water stays in the ocean, so that the sea surface temperature can
fall below freezing: energetically this is ice thicker than ``h``, and it is paid back in spring before the ice
melts.

### Filtering

Freezing and keeping the sea ice concentration in ``[0, 1]`` don't fit into a tendency, so
`ThermodynamicSeaIce` applies them after the time step. SpeedyWeather calls `filter!(vars, model.sea_ice, model)`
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