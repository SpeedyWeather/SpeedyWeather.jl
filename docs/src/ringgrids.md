# RingGrids

RingGrids is a package that has been developed for SpeedyWeather.jl and is used by it but can also be used standalone.

RingGrids defines several iso-latitude grids, which are mathematically described in the
section on [Grids](@ref). In brief, they include the regular latitude-longitude grids
(here called `FullClenshawGrid`) as well as grids which latitudes are shifted to
the Gaussian latitudes and _reduced_ grids, meaning that they have a decreasing number
of longitudinal points towards the poles to be more equal-area than _full_ grids.

# Defined grids

RingGrids defines and exports the following grids, see also [Implemented grids](@ref) for a
more mathematical description.

Full grids
```@example ringgrids
using RingGrids
using InteractiveUtils # hide
subtypes(RingGrids.AbstractFullGrid)
```

and reduced grids
```@example ringgrids
subtypes(RingGrids.AbstractReducedGrid)
```

The following explanation of how to use these can be mostly applied to any of them, however,
there are certain functions that are not defined, e.g. the full grids can be trivially converted
to a `Matrix` (i.e. they are *rectangular* grids) but not the `OctahedralGaussianGrid`.

!!! note "What is a ring?"
    We use the term *ring*, short for *iso-latitude ring*, to refer to a sequence of grid points
    that all share the same latitude. A latitude-longitude grid is a ring grid, as it organises
    its grid-points into rings. However, other grids, like the
    [cubed-sphere](https://en.wikipedia.org/wiki/Quadrilateralized_spherical_cube)
    are not based on iso-latitude rings. SpeedyWeather.jl only works with ring grids
    because its a requirement for the [Spherical Harmonic Transform](@ref) to be efficient.
    See [Grids](@ref).

## Grid versus Field

With "grid" we mean the discretization of space. Also called tesselation given that we are tiling
a space with polygons, we subdivide the sphere into grid cells, with vertices, faces and centres.
In that sense, a grid does not contain any data it purely describes the location of grid cells.
Grids in RingGrids are identified by their name, e.g.
[`FullGaussianGrid`](@ref FullGaussianGrid), and a resolution parameter where we use `nlat_half` (the number of latitudes
on one hemisphere, Equator included) for all grids. This is because some grids have an even number
some an odd number number of latitudes so not all `nlat` are valid, but all `nlat_half` are.
While an instance of a grid stores some precomputed arrays to facilitate faster indexing
it does not store coordinates and similar grid information, these can be recomputed on the fly
whenever needed given a grid. All grids are considered to be two-dimensional, so they do not
contain information about the vertical or time, for example. The horizontal grid points are unravelled into
a vector, starting at 0˚E at the north pole, going first east, then ring by ring to the south pole.

Data on a grid is called a `Field`, many variables, like temperature are a field. Surface temperature
would be a 2D field (though represented as a vector), temperature on several vertical layers of
the atmosphere would be 3D (data represented as a matrix, horizontal x vertical), including
time would make it 4D. Several fields can share the same grid. Given that the grid is always
two-dimensional, a 2D and 3D field can also share the same grid, leaving the 3rd dimension
not further specified for flexibility.

## Creating a grid

All grids are specified by name and the resolution parameter `nlat_half::Integer` (number of latitude rings
on one hemisphere, Equator included). An instance
of a grid is simply created by

```@example ringgrids
grid = FullGaussianGrid(24)
```

As a second argument `architecture` can be provided which helps to share information on the
computing architecture (CPU/GPU) but this will not be further explained here.

## Accessing coordinates

With a `grid` you can get the coordinates through `get_lat`, `get_latd`, `get_colat`, `get_lond`
but note that the latter is only defined for full grids as the reduced grids do not share the same
longitudes across rings. To obtain the longitudes and latitudes for all grid points use
`get_londlatds`, `get_lonlats`, `get_loncolats`, e.g.

```@example ringgrids
grid = OctaminimalGaussianGrid(2)   # a tiny grid with 4 latitudes only
get_latd(grid)
```

## Creating a Field

Creating `Field`, that means data on a grid can be done in many ways, for example using
`zeros`, `ones, `rand`, or `randn`

```@example ringgrids
grid = HEALPixGrid(2)               # smallest HEALPix
field = zeros(grid)                 # 2D field
field = rand(grid, 10)              # 3D field with 10 vertical layers or time steps
field = randn(Float32, grid, 2, 2)  # 4D using Float32 as element type
```

Note that in this case all fields share the same `grid`.
Or the grid can be created on the fly when the grid type is specified, followed by `nlat_half`.
Every `?Grid` also has a corresponding `?Field` type, e.g.

```@example ringgrids
field = zeros(OctaminimalGaussianGrid, 2)   # nlat_half=2
field = HEALPixField(undef, 2)              # using undef initializor
field = HEALPixField{Float16}(undef, 2, 3)  # using Float16 as eltype
```

## Array dimensions of a Field

Besides `data` and `grid`, a `Field` also carries a `dims::AbstractArrayDimensions` that
records what the dimensions beyond the horizontal actually represent, e.g. vertical layers
or time steps, see [Array dimensions](@ref array_dimensions) for a general overview of
these dimension tags. The tags defined for `Field` are `XY` (2D, horizontal only, the default),
`XYZ` (horizontal + vertical), `XYT` (horizontal + time), and `XYZT` (horizontal + vertical + time).
They are bookkeeping only (they do not change how the field is indexed or computed on) but allow
`ArrayDimensions.hasvertical(field)` and `ArrayDimensions.hastime(field)` to answer what a given
non-horizontal dimension stands for, and they are preserved through `similar`, `zero`, views and
indexing (dropping a dimension whenever you index into it with an integer).

To create a `Field` with an explicit dimension, pass an instance of one of these types as an
extra argument, e.g. after the `grid`

```@example ringgrids
grid = FullGaussianGrid(4)
field = zeros(grid, ArrayDimensions.XYZ(), 3)  # 3 layers are vertical, not time
ArrayDimensions.hasvertical(field), ArrayDimensions.hastime(field)
```

If no `dims` is provided (as in [Creating a Field](@ref)) `XY` is used by default, meaning
that no assumption is made about the meaning of any additional dimension.

## Creating a Field from data

A `field` has `field.data` (some `AbstractArray{T, N}`) and `field.grid` (some `AbstractGrid` as described above).
The first dimension of `data` describes the horizontal as the grid points on every grid (full and reduced)
are unravelled west to east then north to south, meaning that it starts at
90˚N and 0˚E then walks eastward for 360˚ before jumping on the next latitude ring further south,
this way circling around the sphere till reaching the south pole. This may also be called _ring order_.

Data in a `Matrix` which follows this ring order can be put on a `FullGaussianGrid` like so
```@example ringgrids
data = randn(Float32, 8, 4)
field = FullGaussianGrid(data, input_as=Matrix)
field = FullGaussianField(data, input_as=Matrix)    # equivalent
```
Both return a field (there is no data in the grid itself) and create an instance of
`FullGaussianGrid` on the fly. The `input_as=Matrix` is required to denote that the horizontal
dimension is not unravelled into a vector, triggering a `reshape` internally, `input_as=Vector`
is the default. A full Gaussian grid has always ``2N`` x ``N`` grid points, but a `FullClenshawGrid`
has ``2N`` x ``N-1``, if those dimensions don't match, the creation will throw an error.

If you have the data and know which grid it comes one you can also create
a `Field` by providing both
```@example ringgrids
data = randn(Float32, 8, 4)         # data of some shape
grid = OctaminimalGaussianGrid(1)   # you need to know the nlat_half (here 1) of that grid!
field = Field(data, grid)
```
But you can also automatically let `nlat_half` be calculated from the shape of the data.
Note that you have to provide the name of the field though, `FullGaussianField` here to
create a `Field` on a `FullGaussianGrid`.
```@example ringgrids
field = FullGaussianField(data, input_as=Matrix)
```
To return to the original data array you can reshape the data of a full grid (which is representable as a matrix) as follows

```@example ringgrids
data == Matrix(FullGaussianField(data, input_as=Matrix))
```
which in general is `Array(field, as=Vector)` for no reshaping (equivalent to `field.data`
including possible conversion to `Array`) and `Array(field, as=Matrix)` with reshaping
(full grids only).

## Visualising Fields

As only the full fields can be reshaped into a matrix, the underlying data structure of any `AbstractField`
is a vector for consistency. As shown in the examples above, one can therefore inspect the data as if it was a vector.
But a field has through `field.grid` all the geometric information available to plot
it on a map, SpeedyWeather also implements extensions for [Makie's](https://github.com/MakieOrg/Makie.jl)
and [UnicodePlots's](https://github.com/JuliaPlots/UnicodePlots.jl)' `heatmap`, also see
[Visualisation via Makie](@ref) and [Visualisation via UnicodePlots](@ref). For heatmap
and interactive 3D globe plots, including the mutating `heatmap!` and `globe!` variants
for making multi-faceted figures, see the dedicated [Visualization](@ref) page.

```@example ringgrids
import CairoMakie: heatmap   # triggers loading of Makie extension, or use UnicodePlots instead!
grid = OctahedralGaussianGrid(24)
field = randn(grid)
heatmap(field)
```

Reduced fields are automatically interpolated to the corresponding full fields so that they can be visualised
as a matrix.

## Indexing Fields

All fields have a single index `ij` which follows the ring order. While this is obviously not super
exciting here are some examples how to make better use of the information that the data sits on a
two-dimensional grid covering the sphere. We obtain the latitudes of the rings of a grid by calling
`get_latd` (`get_lond` is only defined for full
grids, or use `get_londlatds` for latitudes, longitudes per grid point not per ring).
Now we could calculate Coriolis and add it on the grid as follows

```@example ringgrids
grid = OctahedralClenshawGrid(5)    # define a grid
field = randn(grid)                 # random data on that grid
latd = get_latd(grid)               # get a vector of latitudes [˚N] per ring, north to south

rotation = 7.29e-5                  # angular frequency of Earth's rotation [rad/s]
coriolis = 2rotation*sind.(latd)    # vector of coriolis parameters per latitude ring

for (j, ring) in enumerate(eachring(field))     # loop over every ring j
    f = coriolis[j]
    for ij in ring                              # loop over every longitude point on that ring
        field[ij] += f
    end
end
```

`eachring(field)` accesses `field.grid.rings` a precomputed vector of `UnitRange` indices, such that
we can loop over the ring index `j` (`j=1` being closest to the North pole) pull the coriolis parameter
at that latitude and then loop over all in-ring indices `i` (changing longitudes) to do something on the grid.
Something similar can be done to scale/unscale with the cosine of latitude for example.

We can always loop over all horizontal grid points with `eachgridpoint` and over every other dimensions
with `eachlayer`, e.g. for 2D fields you can do
```@example ringgrids
for ij in eachgridpoint(grid)
    field[ij]
end
```
or use `eachindex` instead. For 3D fields `eachindex` loops over all elements, including the 3rd dimension
but `eachgridpoint` would only loop over the horizontal. To loop with an index `k` over all
additional dimensions (vertical, time, ...) do
```@example ringgrids
field = zeros(grid, 2, 3)           # 4D, 2D defined by grid x 2 x 3
for k in eachlayer(field)           # loop over 2 x 3
    for ij in eachgridpoint(field)  # loop over 2D grid points
        field[ij, k]
    end
end
```

## Rotate and reverse Fields

A field can be rotated in longitude with `rotate!` (in-place) or `rotate` (allocating),
shifting the data eastward along every ring. In grid space only rotations by multiples of
90˚ are possible (all implemented grids have rings divisible by 4), negative degrees
rotate westward

```@example ringgrids
field = randn(FullGaussianGrid(4))
field2 = rotate(field, 90)      # rotate a copy 90˚ eastward
rotate!(field2, 270)            # then 270˚ more in-place, back to the original
field2 == field
```

For rotations by any angle use `rotate!` on the spectral coefficients, see
[Rotation of `LowerTriangularArray`](@ref). A field can also be reversed in latitude
(mirror at the equator) or longitude (mirror at the 0˚ meridian) with `reverse`/`reverse!`

```@example ringgrids
reverse(field, dims=:lat)       # mirror at the equator
reverse!(field, dims=:lon)      # in-place, mirror at the 0˚ meridian
nothing # hide
```

The mirror at 0˚ is possible in-place because every ring's longitudes map onto themselves
under ``\lambda \to -\lambda``: on rings with a longitudinal offset (first point half a
grid spacing east of 0˚, like the HEALPix-type grids) all points within a ring are reversed,
on rings whose first point lies on 0˚ that point stays and only the remaining points are
reversed. Both operations are therefore consistent with their counterparts acting on the
spherical harmonic coefficients, see [Reverse of `LowerTriangularArray`](@ref).

## Interpolation between grids

In most cases we will want to use RingGrids so that our data directly comes with the geometric information
of where the grid-point is one the sphere. We have seen how to use `get_latd`, `get_lond`, ... for that
above. This information generally can also be used to interpolate our data from one grid to another or to
request an interpolated value on some coordinates. Using a `OctahedralGaussianField`
(data on an `OctahedralGaussianGrid`) from above we can use the `interpolate` function to get it onto a
`FullGaussianGrid` (or any other grid for purpose)
```@example ringgrids
grid = OctahedralGaussianGrid(4)
field = randn(Float32, grid)
interpolate(FullGaussianGrid, field)
nothing # hide
```
By default this will linearly interpolate (it's an [Anvil interpolator](@ref), see below) onto a grid with the same
`nlat_half`, but we can also coarse-grain or fine-grain by specifying any other `grid` as an instance not a type
(or provide `nlat_half` as the second argument), e.g.
```@example ringgrids
output_grid = HEALPixGrid(6)
interpolate(output_grid, field)
interpolate(HEALPixGrid, 6, field)  # equivalent
nothing # hide
```
To change the number format during interpolation you can preallocate the output field
```@example ringgrids
output_field = Field(Float16, output_grid)
interpolate!(output_field, field)
nothing # hide
```
Which will convert from `Float64` to `Float16` on the fly too. Note that we use `interpolate!` here not
`interpolate` without `!` as the former writes into `output_field` and therefore changes it in place.

## Interpolation on coordinates

One can also interpolate a 2D field onto a given coordinate ˚N, ˚E like so
```@example ringgrids
interpolate(30.0, 10.0, field)
```
we interpolated the data from `field` onto 30˚N, 10˚E. To do this simultaneously for many coordinates they can
be packed into a vector too
```@example ringgrids
interpolate([30.0, 40.0, 50.0], [10.0, 10.0, 10.0], field)
```
which returns the data on `field` at 30˚N, 40˚N, 50˚N, and 10˚E respectively. Note how the interpolation here
retains the element type of `field`.

## Performance for RingGrid interpolation

Every time an interpolation like `interpolate(30.0, 10.0, field)` is called, several things happen, which
are important to understand to know how to get the fastest interpolation out of this module in a given situation.
This mirrors the advice to reuse a precomputed `SpectralTransform` wherever possible, see
[Precomputed polynomials and allocated memory](@ref). Under the hood an interpolation takes three arguments

- output array
- input field
- interpolator

The output array is just an array into which the interpolated data is written, providing this prevents
unnecessary allocation of memory in case the destination array of the interpolation already exists.
Such a destination can be a field but it does not have to be (see [Interpolation on coordinates](@ref)).
The input field contains the data which is subject to interpolation, it must come on a ring grid, however,
its coordinate information is actually already in the interpolator. The interpolator knows about the
geometry of the grid of the field and the coordinates it is supposed to interpolate onto.
It has therefore precalculated the indices that are needed to access the right data on the input field
and the weights it needs to apply in the actual interpolation operation. The only thing it does not
know is the actual data values of that field. So in the case you want to interpolate from field A
to field B many times, you can just reuse the same interpolator. If you want to change the coordinates
of the output but its total number of points remain constant then you can update the locator
inside the interpolator and only else you will need to create a new interpolator. Let's look at this
in practice. Say we have two grids and want to interpolate between them
```@example ringgrids
grid_in = HEALPixGrid(4)
grid_out = FullClenshawGrid(6)
interp = RingGrids.interpolator(grid_out, grid_in)
```
Now we have created an interpolator `interp` which knows about the geometry where to interpolate
*from* and the coordinates there to interpolate *to*. It is also initialized, meaning it has
precomputed the indices to of `grid_in` that are supposed to be used. It just does not know about
the data (it has only seen grids, no fields). We can now do
```@example ringgrids
field_in = rand(grid_in)
field_out = zeros(grid_out)
interpolate!(field_out, field_in, interp)
nothing # hide
```
which is identical to `interpolate(field_out, field_in)` but you can reuse `interp` for other data.
The interpolation can also handle various element types (the interpolator `interp` does not have
to be updated for this either)
```@example ringgrids
field_out = zeros(Float16, grid_out)
interpolate!(field_out, field_in, interp)
nothing # hide
```
and we have converted data from a `HEALPixField{Float64}` (`Float64` is always default if not specified)
to a `FullClenshawField{Float16}` including the type conversion Float64-Float16 on the fly.
Technically there are three data types and their combinations possible: The input data will come
with a type, the output array has an element type and the interpolator has precomputed weights
with a given type. Say we want to go from Float16 data on an `OctahedralGaussianGrid` to Float16
on a `FullClenshawGrid` but using Float32 precision for the interpolation itself, we would do
this by
```@example ringgrids
field_in = randn(OctahedralGaussianField{Float16}, 24)
field_out = zeros(FullClenshawField{Float16}, 24)
interp = RingGrids.interpolator(field_out, field_in, NF=Float32)
interpolate!(field_out, field_in, interp)
nothing # hide
```

As a last example we want to illustrate a situation where we would always want to interpolate onto
10 coordinates, but their locations may change. In order to avoid recreating an interpolator object
we would do (`AnvilInterpolator` is described in [Anvil interpolator](@ref))
```@example ringgrids
npoints = 10    # number of coordinates to interpolate onto
grid = HEALPixGrid(24)
interp = AnvilInterpolator(grid, npoints, NF=Float32)
```
with the first argument being the input grid and then the number of points to interpolate onto.
The number format used for the interpolator is provided as `NF`.
However, `interp` is not yet initialized as it does not know about the destination coordinates yet.
Let's define them, but note that we already decided there's only 10 of them above.
```@example ringgrids
londs = collect(-10.0:2.0:8.0)
latds = collect(0.0:5.0:45.0)
nothing # hide
```
now we can update the locator inside our interpolator as follows
```@example ringgrids
RingGrids.update_locator!(interp, londs, latds)
```
With data matching the input from above, a `nlat_half=24` HEALPixGrid, and allocate 10-element output vector
```@example ringgrids
output_vec = zeros(10)
field_in = rand(grid)
nothing # hide
```
we can use the interpolator as follows
```@example ringgrids
interpolate!(output_vec, field_in, interp)
```
which is the approximately the same as doing it directly without creating an interpolator first and updating its locator
```@example ringgrids
interpolate(londs, latds, field_in)
```
but allows for a reuse of the interpolator. Note that the two output arrays are not exactly identical because we manually
set our interpolator `interp` to use `Float32` for the interpolation whereas the default is `Float64`.

### Horizontal and vertical interpolation

`interpolate!` serves as a general front end for interpolating between grids. Without vertical positions, it performs a horizontal interpolation and forwards to `interpolate_2D!`, which can also be called directly. For a 3D or higher-dimensional field this interpolates every layer horizontally onto the target grid, batched in a single kernel launch, but does not interpolate along the auxiliary axes: the output always has the same shape as the input in the trailing dimensions.

```@example ringgrids
field_in = rand(grid_in, 3)                     # 3 layers
field_out = zeros(grid_out, 3)
interp_3layers = RingGrids.interpolator(grid_out, grid_in)
interpolate_2D!(field_out, field_in, interp_3layers)  # same as interpolate!(field_out, field_in, interp_3layers)
nothing # hide
```

To also interpolate in the vertical, pass the vertical position of every point as well.
`interpolate!` then forwards to `interpolate_3D!`, which interpolates horizontally onto the
two layers above and below each point's vertical coordinate ``\sigma`` and blends them linearly
(see [3D particle advection](@ref) for how SpeedyWeather uses this). The positions can be any
objects with a `σ` field, e.g. SpeedyWeather's `Particle`s. Where the layers of the field sit
in the vertical is described by its staggering:

- `SigmaCenter(σ)`: one ``\sigma`` per layer, at the layer centres (full levels), e.g. for
  temperature or wind. A plain vector of ``\sigma`` levels is interpreted as `SigmaCenter`.
- `SigmaFaceBelow(σ)` and `SigmaFaceAbove(σ)`: values at the interfaces between layers (half
  levels), e.g. for vertical velocity. With `nlayers` layers there are `nlayers + 1` interfaces
  but only `nlayers` values are stored: `SigmaFaceBelow` stores the interface below each layer,
  so the top one (``\sigma = 0``) is missing, `SigmaFaceAbove` the interface above each layer,
  missing the bottom one (``\sigma = 1``). The missing value is replaced by a boundary value,
  zero by default (as for the vertical velocity) or given as a second argument.

Points above the first or below the last level take the value of that level. The interpolator
needs to be created with `nlayers` to have room for the per-layer averages at the poles,
otherwise an error is thrown. Using the 10 coordinates from above

```@example ringgrids
nlayers = 4
interp3D = AnvilInterpolator(grid, npoints; NF = Float32, nlayers)
RingGrids.update_locator!(interp3D, londs, latds)

field_in = rand(grid, nlayers)
σ_levels = [0.125, 0.375, 0.625, 0.875]                     # layer centres (full levels)
positions = [(σ = σ,) for σ in range(0, 1, length = npoints)] # any objects with a σ field

output_vec = zeros(npoints)
interpolate!(output_vec, field_in, interp3D, positions, SigmaCenter(σ_levels))
```

and for a field on half levels, stored at the interface below each layer like the vertical
velocity, use `SigmaFaceBelow` with the `nlayers + 1` interface levels

```@example ringgrids
# reuse field_in, now read as values on the interface below each of its 4 layers
σ_half = [0, 0.25, 0.5, 0.75, 1]                            # layer interfaces (half levels)
interpolate!(output_vec, field_in, interp3D, positions, SigmaFaceBelow(σ_half))
```

Instead of an interpolator, its `locator` and `geometry` can also be passed separately, as for
the horizontal interpolation.

## Anvil interpolator

Currently the only interpolator implemented is a 4-point bilinear interpolator, which schematically works as follows.
Anvil interpolation is the bilinear average of a, b, c, d which are values at grid points in an anvil-shaped configuration
at location x, which is denoted by Δab, Δcd, Δy, the fraction of distances between a-b, c-d, and ab-cd, respectively.
Note that a, c and b, d do not necessarily share the same longitude/x-coordinate.
```
        0..............1    # fraction of distance Δab between a, b
        |<  Δab   >|

0^      a -------- o - b    # anvil-shaped average of a, b, c, d at location x
.Δy                |
.                  |
.v                 x
.                  |
1         c ------ o ---- d

          |<  Δcd >|
          0...............1 # fraction of distance Δcd between c, d

^ fraction of distance Δy between a-b and c-d.
```
This interpolation is chosen as by definition of the ring grids, a and b share the same latitude, so do c and d,
but the longitudes can be different for all four, a, b, c, d.

## ColumnField

Additionally to `Field` there is also a `ColumnField` type. `ColumnField` store the data in a column-major format, which is more efficient for column-based computations. As such, when indexing `ColumnField` the first dimension is the vertical dimension, while the second dimension is the horizontal dimension. Otherwise it behaves just like `Field`. To create a `ColumnField` from a `Field` one can use the `transpose` function, which will transpose the data in place and return a `ColumnField`:

```@example ringgrids
grid = OctahedralClenshawGrid(5)    # define a grid
field = randn(grid, 5)
column_field = transpose(field)
field == transpose(column_field)    # transposing again returns the original Field
```

## Nested order on the OctaHEALPixGrid

!!! warning "Nested order is an experimental feature"
    While we do provide this functionality as is for now this is an experimental feature and
    may change anytime in the future. At the moment we do not store the information of the ordering
    in the grid or field.

HEALPix grids are also famous because of their hierarchial grid structure. While one can use a grid cell order
on the HEALPix grid that starts at 0˚ on the north pole and runs first east then south (the _ring_ order,
efficient for spectral transforms) other orderings are possible. The so-called nested order is an
order whereby 2x2 cells are indexed in the same patterns as the embedding 2x2 cells of 2x2 cells and so on.
For a visualisation see [Gorski2005](@citet)
or [#887](https://github.com/SpeedyWeather/SpeedyWeather.jl/pull/887). We don't implement (yet?) nested
order for the HEALPix grid but have defined the equivalent on the OctaHEALPixGrid, e.g.

```@example ringgrids
nlat_half = 2
grid = OctaHEALPixGrid(nlat_half)
N = RingGrids.get_npoints(grid)

field = Field(collect(1:N), grid)
field_nested = RingGrids.nested_order(field)
```

Note this is now means that the 2nd element in the nested order is the 5th element in the
ring order etc. Converting this back

```@example ringgrids
field_ring = RingGrids.ring_order(field_nested)
```

Note that currently we do not store the information about the order inside the
On the nested order, changing the resolution is trivial as consecutive elements in chunks
of 4 have to be averaged (reducing resolution) or every element has to be repeated 4 times
(increasing resolution). But we don't have this functionality implemented yet.

Visualising nested order via

```@example ringgrids
using CairoMakie, GeoMakie

nlat_half = 8
grid = OctaHEALPixGrid(nlat_half)
N = RingGrids.get_npoints(grid)

field = Field(collect(1:N), grid)               # assumed nested
field_nested = RingGrids.ring_order(field)      # convert to ring order

fig = Figure(size=(800, 500))
ax1 = GeoAxis(fig[1, 1], dest = "+proj=ortho +lon_0=30 +lat_0=45", title="OctaHEALPix, ring order")
ax2 = GeoAxis(fig[1, 2], dest = "+proj=ortho +lon_0=30 +lat_0=45", title="OctaHEALPix, nested order")
meshimage!(ax1, -180..180, -90..90, rotr90(GeoMakie.earth()); npoints = 100)
meshimage!(ax2, -180..180, -90..90, rotr90(GeoMakie.earth()); npoints = 100)

londs, latds = RingGrids.get_londlatds(grid)

for ij in 1:N
    text!(ax1, londs[ij], latds[ij], text=string(field[ij]), color=:black, align=(:center, :center))
    text!(ax2, londs[ij], latds[ij], text=string(field_nested[ij]), color=:black, align=(:center, :center))
end

faces = RingGrids.get_gridcell_polygons(typeof(grid), grid.nlat_half, add_nan=true)
lines!(ax1, vec(faces); color=:black)
lines!(ax2, vec(faces); color=:black)

hidedecorations!(ax1)
hidedecorations!(ax2)
fig
save("octahealpix_nested.png", fig) # hide
nothing # hide
```
![Nested OctaHEALPix](octahealpix_nested.png)


## Copying unmasked grid points

Having a `field` and a `mask` on the same grid one can extract masked/unmasked elements (return as array)
with `field[mask]` or `field[.~mask]`, however, this operation allocates memory and it is not
immediately possible to write the results of these operations allocation-free into existing arrays.

Hence, RingGrids provides `unmasked_indices` and `copy_unmasked!` that let you extract the unmasked subset of a
ring-grid field into a (smaller) subset array, work on it, and scatter results back -- allocation free on
both CPU and GPU. Only a reusable `indices` vector has to be precomputed that maps the indices between
the unmasked elements of the field to the contiguous elements in the array.

**Convention:** `mask` is a `Bool` field where `true` = masked (excluded), `false` = unmasked (included).

Start with a mask on a grid

```@example ringgrids
grid = HEALPixGrid(2)
mask = rand(Bool, grid)                   # or use your own Bool field
```

Precompute the indices to copy between field and array

```@example ringgrids
indices = unmasked_indices(mask)          # Vector of grid-point indices where mask == false
```

`indices` lives on the same device as `mask` (CPU or GPU) and is sorted.

Now we can copy the unmasked elements of the field to the smaller plain array (gather):

```@example ringgrids
field = rand(Float32, grid)
```

The array must be of length `n` equal to the zero (=unmasked) elements in the mask

```@example ringgrids
n = length(mask) - sum(mask)
array = zeros(Float32, n)
copy_unmasked!(array, field, indices)
array
```

Such that `array` is a subset of the elements in `field`.
The unmasked values are identical

```@example ringgrids
array == field[.~mask]
```

Same works for 3D or higher dimensions, but the mask is always 2D

```@example ringgrids
nlayers = 3
field3D = rand(Float32, grid, nlayers)
array3D = zeros(Float32, n, nlayers)
copy_unmasked!(array3D, field3D, indices)
```

And copy back, plain array → field (scatter):

```@example ringgrids
other_field3D = zeros(Float32, grid, nlayers)
copy_unmasked!(other_field3D, array3D, indices)
field3D[.~mask, :] == other_field3D[.~mask, :]
```

Grid points not referenced by `indices` (the masked ones) are **left unchanged**.

## Diffusion stencil

`diffusion_stencil` precomputes a conservative finite-volume stencil of horizontal diffusion on any ring grid
without rings at the poles (e.g. Gaussian, HEALPix, octahedral grids, not Clenshaw grids with poles).
It returns `columns`, `weights` and the cell `area`, such that the diffusion tendency of a field `T`
(flattened to a vector) is `dT[i] = sum_m weights[i, m] * T[columns[i, m]]`. The optional keyword `weight`
is the fraction of every cell that takes part (e.g. an ocean fraction), `diffusivity` [m²/s] and `radius` [m] scale the stencil.
The `diffusivity` can also be a function of latitude [˚], e.g. `diffusivity = φ -> 1000 * (1 + cosd(φ))`, which scales the
flux through every face so that the diffusion stays conservative.
Faces are weighted by the smaller fraction of their two cells so that nothing flows through cells with weight zero.

The control volumes are "ring-boxes", not the cells of `get_vertices`: every grid point owns its longitude interval within
its ring and the latitudes between two edges that follow the quadrature weights (`sin` of the edge decreases by the ring's solid
angle over `2π` per ring from the north pole), which tiles the sphere on every ring grid. The cell areas therefore equal
`get_solid_angles` (times `radius^2`) and conservation holds in the same integral that the model's global means use. Faces between
rings do not conform (a cell borders 1 to 3 cells of the next ring), so a face is split into segments at all cell edges
of both rings. The flux across a segment uses the values of each ring linearly interpolated in longitude to the midpoint
of the segment (up to 2 cells per side), differenced across the rings. A two-point flux between cell centres is not used
because on reduced grids (octahedral, HEALPix) the line between centres is not normal to the segment and the error does
not converge with resolution (octahedral, degree 3: 9% to 25% for `nlat_half` = 12 to 96), whereas the interpolated flux
converges at about second order (3.0%, 1.4%, 0.68%, 0.34%; first order for the zonally symmetric degree 2 harmonic as the edges are not half way
between the rings). Limitation: on the HEALPix and OctaHEALPix grids zonal
wavenumber 1 has an error of about 26% in the two rings next to each pole, which have only 4 or 8 points.
The stencil is built on the CPU, use `on_architecture` to move the arrays to a GPU.

```@example ringgrids
grid = OctahedralGaussianGrid(8)
columns, weights, area = diffusion_stencil(grid, diffusivity = 1000, radius = 6.371e6)
T = rand(Float64, RingGrids.get_npoints(grid))
dT = vec(sum(weights .* T[columns], dims = 2))
sum(area .* dT)      # conserved up to rounding
```

## Function index

```@autodocs
Modules = [SpeedyWeather.RingGrids]
```
