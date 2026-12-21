# Orography

Orography (in height above the surface) forms the surface boundary of the
lowermost layer in SpeedyWeather.

In the [shallow-water equations](@ref shallow_water_model) the orography
``H_b`` enters the equations when computing the layer thickness ``h = \eta + H_0 - H_b``
for the volume fluxes ``\mathbf{u}h`` in the continuity equation.
Here, the orography is used in meters above the surface which shortens
``h`` over mountains. The orography here is needed in grid-point space.

In the [primitive equations](@ref primitive_equation_model) the orography enters
the equations when computing the [Geopotential](@ref). So actually required here
is the surface geopotential ``\Phi_s = gz_s``, where ``z_s``
is the orography height in meters as used in the shallow-water equations too
``z_s = H_b``.
However, the primitive equations require the orography in spectral
space as the geopotential calculation is a linear operation in the
horizontal and can therefore be applied in either grid-point or spectral space.
The latter is more convenient as SpeedyWeather solves the equations
to avoid additional transforms.

In the current formulation of the
[barotropic vorticity equations](@ref barotropic_vorticity_model) there is no
orography. In fact, the field `model.orography` is not defined for
`model::BarotropicModel`.

## Orographies implemented

Currently implemented are
```@example orography
using InteractiveUtils # hide
using SpeedyWeather
subtypes(SpeedyWeather.AbstractOrography)
```
which are

- ``\Phi_s = z_s = H_b = 0`` for `NoOrography`
- For `ZonalRidge` the zonal ridge from the Jablonowski and Williamson initial conditions, see [Jablonowski-Williamson baroclinic wave](@ref)
- For `EarthOrography` a high-resolution orography is loaded and averaged onto the grid cells of the model grid as defined by `spectral_grid`.

all orographies need to be created with `spectral_grid::SpectralGrid` as the first argument,
so that the field `orography`, i.e. ``H_b`` in grid-point space, can be allocated in the right size and number format, following the general pattern for
[Creating model components](@ref create_model_components).

## Earth's orography

Earth's orography can be created with (here we use a resolution of T86, 1-based, about 165km globally)

```@example orography
using SpeedyWeather
spectral_grid = SpectralGrid(truncation=86)
orography = EarthOrography(spectral_grid)
```

but note that only allocates the orography, it does not actually load
and average the orography onto the model's grid cells, which happens at the `initialize!`
step. Every grid cell of the model grid holds the (cos-latitude weighted) average of all
grid points of the high-resolution orography within it. This is preferred over interpolation
which only subsamples the high-resolution orography and so can hit or miss individual peaks.
The orography is then smoothed in spectral space by default (see below), as the
steep slopes of an unsmoothed orography make the (spectral) surface pressure ring.
Visualised with

```@example orography
model = PrimitiveDryModel(spectral_grid; orography)
initialize!(orography, model)   # happens also in simulation = initialize!(model)

using CairoMakie
heatmap(orography.orography, title="Earth's orography at T86 resolution, default smoothing")
save("earth_orography.png", ans) # hide
nothing # hide
```
![EarthOrography](earth_orography.png)

typing `?EarthOrography` shows the various options that are provided.
The smoothing is controlled with the keyword `smoothing`, a `NamedTuple` with any of the keys
`enabled` (`true`/`false` to switch smoothing on/off), `power` (power of the Laplacian),
`strength` (factor the highest degree is multiplied by) and `fraction` (fraction of highest
wavenumbers to smooth), the same as for `set!` below, see `SpeedyWeather.spectral_smoothing_grid!`.
Parameters not given take their default values. To compare, the orography without any
smoothing, i.e. only the grid-cell average of the high-resolution orography, is

```@example orography
orography = EarthOrography(spectral_grid, smoothing=(enabled=false,))
initialize!(orography, model)

heatmap(orography.orography, title="Earth's orography at T86 resolution, no smoothing")
save("earth_orography_unsmoothed.png", ans) # hide
nothing # hide
```
![EarthOrography_unsmoothed](earth_orography_unsmoothed.png)

which has higher peaks and sharper coastlines but is blocky at the grid-cell edges.
An orography at T86 resolution (1-based) that is as smooth as it would be at T43
(controlled by `fraction`, the fraction of highest wavenumbers that are removed,
which are the top half here, about T43 to T86) for example can be created with

```@example orography
orography = EarthOrography(spectral_grid, smoothing=(fraction=0.5,))
initialize!(orography, model)

heatmap(orography.orography, title="Earth's orography at T86 resolution, smoothed to T43")
save("earth_orography_smooth.png", ans) # hide
nothing # hide
```
![EarthOrography_smooth](earth_orography_smooth.png)

## Load orography from file

The easiest to load another orography from a netCDF file is to reuse the
`EarthOrography`, e.g.

```julia
mars_orography = EarthOrography(spectal_grid,
                                path = "path/to/my/orography",
                                file = "mars_orography.nc",
                                FieldType = FullClenshawField)
```
the orography itself need to come on one of the full grids
SpeedyWeather defines, i.e. the array itself would be `FullGaussianField` or `FullClenshawField`
(which is on a regular lat-lon grid, see [FullClenshawGrid](@ref FullClenshawGrid)),
which you can specify. Best to inspect the correct orientation with
`heatmap(mars_orography.orography)` (after `using CairoMakie`;
the scope `mars_orography.` is whatever name you chose here).
You can use smoothing as above.

## Changing orography manually

You can also change orography manually, that means by mutating the elements
in `orography.orography` (in grid-point space, used by all models;
the surface geopotential ``\Phi_s = gH_b`` is computed from it in grid-point space).
This should be done _after_ the orography has been
initialised which will overwrite these arrays (again).
You can just initialize orography with `initialize!(orography, model)`
but that also automatically happens in `simulation = initialize!(model)`.
Orography is just stored as an array, so you can do things like
`sort!(orography.orography)` (sorting all mountains towards the south pole).
But for most practical purposes, the `set!` function
is more convenient, for example you can do

```@example orography
set!(model, orography=(λ,φ) -> 2000*cosd(φ) + 300*sind(λ) + 100*randn())

using CairoMakie
heatmap(model.orography.orography, title="Zonal 2000m ridge [m] with noise")
save("orography_set.png", ans) # hide
nothing # hide
```
![Orography with set!](orography_set.png)

passing on a function with arguments longitude (0 to 360˚E in that unit,
so use `cosd`, `sind` etc.) and latitude (-90 to 90˚N).
But note that while `model.orography` is still of type `EarthOrography`
we have now muted the arrays within - so do not be confused that it is
not the Earth's orography anymore.

The `set!` function smooths the orography by default, in the same way as
`EarthOrography` is smoothed in spectral space (see above), using the
smoothing parameters of `model.orography` (or defaults if it does not have any).
These can be changed per call with the keyword `orography_smoothing`, a `NamedTuple`
with any of the keys `enabled` (`true`/`false` to switch smoothing on/off), `power` (power of
the Laplacian), `strength` (factor the highest degree is multiplied by) and `fraction` (fraction
of highest wavenumbers to smooth). Parameters not given are taken from `model.orography` (e.g. its `smoothing` field for `EarthOrography`).
`orography_smoothing` is only applied to the orography, not to other fields set at the same time, e.g.

```@example orography
set!(model, orography=(λ,φ) -> 2000*cosd(φ))                                                # default smoothing
set!(model, orography=(λ,φ) -> 2000*cosd(φ), orography_smoothing=(enabled=false,))          # no smoothing
set!(model, orography=(λ,φ) -> 2000*cosd(φ), orography_smoothing=(fraction=0.2,))           # smooth more
set!(model, orography=(λ,φ) -> 2000*cosd(φ), orography_smoothing=(power=2, strength=0.3))   # different smoothing
nothing # hide
```

`set!` also allows for the `add` keyword, making it possible to
add (or remove) mountains, e.g. imagine Hawaii would suddenly increase
massively in size, covering a 5˚x5˚ area with a 4000m "peak"
(given that horizontal extent it is probably more a mountain range...)

```@example orography
model.orography = EarthOrography(spectral_grid)     # reset orography
initialize!(model.orography, model)                 # initially that reset orography

# blow up Hawaii by adding a 4000m peak on a 10˚x10˚ large island
H, λ₀, φ₀, σ = 4000, 200, 20, 5         # height, lon, lat position, and width
set!(model, orography=(λ,φ) -> H*exp((-(λ-λ₀)^2 - (φ-φ₀)^2)/2σ^2), add=true)
heatmap(model.orography.orography, title="Super Hawaii orography [m]")
save("orography_hawaii.png", ans) # hide
nothing # hide
```
![Orography with super Hawaii](orography_hawaii.png)

If you don't use `set!`, the orography is used as is, without smoothing.
You can also smooth it, or any other grid field, manually with
`SpeedyWeather.spectral_smoothing_grid!(orography.orography, model.spectral_transform)`
which takes the keywords `enabled`, `power`, `strength`, `fraction`, i.e. the same as `orography_smoothing`.

## Spherical distance

In the example above we have defined the "Super Hawaii orography" as

```julia
orography=(λ,φ) -> H*exp((-(λ-λ₀)^2 - (φ-φ₀)^2)/2σ^2)
```

note however, that this approximates the distance on the sphere with
Cartesian coordinates which is here not too bad as we are not too far north
(where longitudinal distances would become considerably shorter) and also as
we are far away from the prime meridian. If ``\lambda_0 = 0`` in the example
above then calculating ``\lambda - \lambda_0`` for ``\lambda = 359˚E``
yields a really far distance even though ``\lambda`` is actually relatively close to
the prime meridian. To avoid this problem, SpeedyWeather (actually RingGrids)
defines a function called `spherical_distance` (inputs in degrees, output in meters) to actually
calculate the [great-circle distance](https://en.wikipedia.org/wiki/Great-circle_distance)
or spherical distance. Compare

```@example orography
λ₀ = 0         # move "Super Hawaii" mountain onto the prime meridian
set!(model, orography=(λ,φ) -> H*exp((-(λ-λ₀)^2 - (φ-φ₀)^2)/2σ^2))
heatmap(model.orography.orography, title="Mountain [m] on prime meridian, cartesian coordinates")
save("mountain_cartesian.png", ans) # hide
nothing # hide
```
![Mountain in cartesian coordinates](mountain_cartesian.png)

which clearly shows that the mountain is only on the Eastern hemisphere
-- probably not what you wanted. Note also that because we did not provide
`add=true` the orography we set through `set!` overwrites the previous
orography (`add=false` is the default). Rewrite this as

```@example orography
λ₀ = 0         # move "Super Hawaii" mountain onto the prime meridian
set!(model, orography=(λ,φ) -> H*exp(-spherical_distance((λ,φ), (λ₀,φ₀), radius=360/2π)^2/2σ^2))
heatmap(model.orography.orography, title="Mountain [m] on prime meridian, spherical distance")
save("mountain_spherical.png", ans) # hide
nothing # hide
```
![Mountain in spherical coordinates](mountain_spherical.png)

And the mountain also shows up on the western hemisphere! Note that we could have defined
the width ``\sigma`` of the mountain in meters, or we keep using degrees as before
but then use `radius = 360/2π` to convert radians into degrees. If you set `radius=1`
then radians are returned and so we could have defined ``\sigma`` in terms of radians too.

## Defining a new orography type

You can also define a new orography like we defined `ZonalRidge` or `EarthOrography`.
The following explains what's necessary for this, following the same modular logic
as outlined in [Extending SpeedyWeather](@ref) (a [Custom land-sea mask](@ref) follows
a very similar pattern). The new `MyOrography` has to be defined as
(`mutable` or not, but always with `@kwdef`)

```@example orography
@kwdef struct MyOrography{NF, GridVariable2D} <: SpeedyWeather.AbstractOrography
    # optional, any parameters as fields here, e.g.
    constant_height::NF = 100
    # add some other parameters with default values

    # mandatory, every <:AbstractOrography needs this (same name, same type)
    orography::GridVariable2D           # in grid-point space [m]
end

# constructor
function MyOrography(spectral_grid::SpectralGrid; kwargs...)
    (; NF, GridVariable2D, grid) = spectral_grid
    orography = zeros(GridVariable2D, grid)
    return MyOrography{NF, GridVariable2D}(; orography, kwargs...)
end
```

for convenience with a generator function is automatically defined for all `AbstractOrography`

```@example orography
my_orography = MyOrography(spectral_grid, constant_height=200)
```

Now we have to extend the `initialize!` function. The first argument has to be
`::MyOrography` i.e. the new type we just defined, the second argument has to be
`::AbstractModel` although you could constrain it to `::ShallowWater` for example
but then it cannot be used for primitive equations.

```@example orography
function SpeedyWeather.initialize!(
    orog::MyOrography,         # first argument as to be ::MyOrography, i.e. your new type
    model::AbstractModel,      # second argument, use anything from model read-only
)
    (; orography) = orog   # unpack

    # maybe use lat, lon coordinates (in degree or radians)
    (; latds, londs, lats, lons) = model.geometry

    # change here the orography grid [m], e.g.
    orography .= orog.constant_height
    return nothing
end
```

