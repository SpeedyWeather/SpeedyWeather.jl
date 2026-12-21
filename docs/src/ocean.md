# Ocean models

The following describes the currently implemented ocean models (for defining
your own see [Custom ocean model](@ref)),
some prescribed sea surface temperature (not dependent on the state
of other variables) others are active (dependent on the atmospheric
state). All but SlabOcean force the atmosphere, as the sea surface temperatures are
used to calculate surface heat fluxes. SlabOcean interacts with both Atmosphere and
[SeaIce](@ref "Sea ice models"). All models can be used
with PrimitiveDry and PrimitiveWet models (see [Models](@ref) for details); for the former, only
[surface heat fluxes](@ref "Surface heat fluxes") are applied, albeit not the
[humidity fluxes](@ref "Surface humidity fluxes").

```@example ocean
using InteractiveUtils # hide
using SpeedyWeather
subtypes(SpeedyWeather.AbstractOcean)
```

## Aqua planet

The `AquaPlanet` in SpeedyWeather is a prescribed sea surface temperature
that only depends on latitude, applying a cosine squared between the
Equator and the poles

```@example ocean
spectral_grid = SpectralGrid(truncation=32)
ocean = AquaPlanet(spectral_grid)
```

pole and equator temperatures can be modified and `mask` can mask the
sea surface temperatures according to `model.land_sea_mask`. Otherwise
sea surface temperatures are defined everywhere but the
[land-sea mask](@ref "The land-sea mask")
will determine their proportional contribution to surface fluxes.

## Constant ocean climatology

`ConstantOceanClimatology` is like `SeasonalOceanClimatology` but constant in time.
At `initalize!(model)` the seasonal ocean climatology is read from file and interpolated
to the current time, but the sea surface temperature field is not further updated
thereafter. To be created like

```@example ocean
ocean = ConstantOceanClimatology(spectral_grid)
```

and passed to the model constructor as follows

```@example ocean
model = PrimitiveWetModel(spectral_grid, ocean=ocean)
simulation = initialize!(model, time=DateTime(2000, 6, 1))
nothing # hide
```

Or, equivalently, `; ocean` as Julia can match keyword arguments by name,
where `;` just means that every argument that follows is a keyword argument.

This will use the sea surface temperature climatology from 1 June but
not change it thereafter. Note that because nothing happens in the ocean time step
you can use `set!(simulation, sea_surface_temperature=..., namespace=:ocean)`
(see [Setting variables](@ref)) to modify the
sea surface temperatures further at any point after `initialize!`.

## Seasonal ocean climatology

Created like

```@example ocean
ocean = SeasonalOceanClimatology(spectral_grid)
```

The `SeasonalOceanClimatology` reads monthly sea surface temperature
fields from file, and interpolates them in time on every time step
and writes them to the prognostic variables. Several options
exist to load another `file` from `path` etc. For a full list of
options type `?SeasonalOceanClimatology`.
To be passed on to the model constructor like

```@example ocean
model = PrimitiveWetModel(spectral_grid; ocean)
nothing # hide
```

The time of the year is determined by the clock in `variables.prognostic.clock`
such that `initialize!(model, time=DateTime(2000, 1, 1))` would interpolate
the seasonal climatology onto the first of January.
For a monthly sea ice concentration from a climatology in the same way, see
[Sea ice climatology](@ref).

## Slab ocean

The most complex ocean model implemented is a slab ocean model:
it can heat up and cool down given atmospheric fluxes and in turn
warm up or cool down the atmosphere from below and provide
sources or sink of humidity. The slab ocean model has
only sea surface temperature as prognostic variable so
the humidity flux from precipitation does not decrease
salinity as there is none. You can think of the `SlabOcean`
as a freshwater ocean. To be used like

```@example ocean
ocean = SlabOcean(spectral_grid)
```

`specific_heat_capacity`, `mixed_layer_depth` and `density` determine
multiplicatively the effective heat capacity of the mixed layer
``C_0``. At initialization, sea surface temperature over (fully) land points is
set to `land_temperature` (if `mask=true`), and additionally capped at the sea
ice freezing temperature if `model.sea_ice` is a `ThermodynamicSeaIce`. Then the
temporal evolution of sea surface temperature ``SST`` is given by


```math
C_0 \frac{\mathrm{d} SST}{\mathrm{d}t} = \left( R_{sd} - R_{su} - R_{lu} + R_{ld} - L_v H - S - M \right)
```

The surface fluxes are ``R_{sd}`` for shortwave (``s``) radiative
flux downward (positive sign, heating the ocean); ``R_{su}`` reflected upward shortwave flux
given albedo (negative sign, cooling the ocean); ``R_{lu}`` a longwave upward flux through
which the ocean loses heat dependent on its sea surface temperature (negative sign);
``R_{ld}`` downward longwave flux where the atmosphere warms the ocean due to its own
tempreature (positive sign); ``H`` is the upward surface humidity flux (evaporation or condensation),
converted to ``W/m^2`` through multiplication with the latent heat of condensation
``L_v`` (negative sign as evaporation cools the ocean); and ``S`` the sensible heat flux
through turbulent transport of heat in the atmospheric boundary layer. All surface flux
terms have units of ``W/m^2``.
``M`` is the part of the surface energy budget that melts sea ice at its top instead of warming
the ocean, computed with `ThermodynamicSeaIce` (zero otherwise). Under sea ice the ocean is charged the ice part's net
surface flux, which at balance equals the heat conducted through the ice, see [Thermodynamic sea ice model](@ref).

### Ocean heat transport

By default the slab ocean has no horizontal heat transport. Optionally the mixed layer
temperature is diffused horizontally, a simple parameterization of the heat transport by
eddies and currents that moves heat from the tropics towards the poles

```julia
ocean = SlabOcean(spectral_grid, heat_transport = OceanHeatDiffusion(spectral_grid))
```

`OceanHeatDiffusion` is a conservative finite-volume discretization on ring grids that is
precomputed at `initialize!` (with `RingGrids.diffusion_stencil`, which takes the ocean fraction as weight, on the CPU, and then moves the
stencil to the architecture of the model, so it runs on GPUs too) and rebuilt by `set!(model; land_sea_mask)` or `set!(model; Δt)`. Heat, not temperature, is conserved,
and there is no flux through coastlines: every face between two cells is weighted by the smaller of their
ocean fractions. The transport continues under sea ice: with [`ThermodynamicSeaIce`](@ref) heat converging under the ice
melts it and heat diverging grows it while the sea surface temperature is held at freezing, the latent heat taken
from or given to the mixed layer, so heat is conserved also there. The cells are ring-boxes whose latitude edges follow the quadrature
weights, so their areas equal `RingGrids.get_solid_angles` (times the squared radius): heat is conserved in the same
integral that the model's global means use. Between rings the temperature
is interpolated in longitude to the segments of the shared face, which keeps the discretization of the Laplacian
accurate for fields that vary with longitude. The flux is ``\rho c\, K \nabla T`` with the depth-integrated
diffusivity `diffusivity_depth` ``K = D H`` [m³/s] (default 1.25e6, which is the 25000 m²/s for a 50 m layer of [Codron2012](@citet))
so that the transport does not depend on the mixed-layer depth ``H`` and the diffusivity is ``D = K/H``. Alternatively
set `diffusivity` [m²/s] directly. The scheme is explicit in time, `initialize!` chooses the number of substeps per ocean time step
such that the stability number is below 0.5 (`substeps`), which matters for shallow oceans where ``D`` is large.
With one substep a single kernel writes the tendency, with several substeps one kernel is launched per substep
as each needs the neighbours' values of the previous one.

With `ThermodynamicSeaIce` the sensible and latent heat fluxes over the ice part come from the ice surface
temperature, with `PrescribedSeaIce` they are reduced by an insulation factor instead, see
[Thermodynamic sea ice model](@ref). The slab ocean is then passed on to the model constructor
as with all other ocean models

```@example ocean
model = PrimitiveWetModel(spectral_grid; ocean)
nothing # hide
```

## Output

Sea surface temperature output is added like

```@example ocean
add!(model, OutputVariables.SeaSurfaceTemperature())
```

or collectively with sea ice concentration

```@example ocean
add!(model, OutputVariables.Ocean())
```

All output variable groups are defined as tuples which are implicitly splatted (`...`).
For more information see [Output variables](@ref).