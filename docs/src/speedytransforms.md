# SpeedyTransforms

SpeedyTransforms is a package that has been developed for SpeedyWeather.jl and is used by it but can also be used standalone.

The SpeedyTransforms are based on [RingGrids](@ref) and
[LowerTriangularArrays](@ref lowertriangularmatrices) to hold
data in either grid-point space or in spectral space. So you want to read these sections first
for clarifications how to work with these. We will also not discuss mathematical details
of the [Spherical Harmonic Transform](@ref) here, but will focus on the usage of the
SpeedyTransforms module.

The SpeedyTransforms module also implements the gradient operators
``\nabla, \nabla \cdot, \nabla \times, \nabla^2, \nabla^{-2}`` in spectral space.
Combined with the spectral transform, you could for example start with a velocity
field in grid-point space, transform to spectral, compute its divergence and transform
back to obtain the divergence in grid-point space. Examples are outlined in [Gradient operators](@ref).

## Notation: Spectral resolution

There are different ways to describe the spectral resolution, the truncation wavenumber (e.g. T32),
the maximum degree ``l`` and order ``m`` of the spherical harmonics (e.g. ``l_{max}=32``, ``m_{max} = 32``),
or the size of the lower triangular matrix, e.g. 32x32. In this example, they are all equivalent.
We often use the truncation, i.e. T32, for brevity but sometimes it is important to describe
degree and order independently (see for example [One more degree for spectral fields](@ref)).
Note also how we use truncation, degree and order as 1-based to match matrix sizes and
to end up with powers of two as typical resolutions, see [Available horizontal resolutions](@ref).
In contrast, spherical harmonics are mathematically typically defined with 0-based indices,
but throught SpeedyWeather world we moved to a 1-based system for consistency.

!!! warning "SpeedyWeather uses 1-based wavenumbers"
    SpeedyWeather and SpeedyTransform uses 1-based wavenumbers and spectral truncation throughout.
    This is to match the Julia convention of 1-based indexing, to match wavenumbers and matrix
    sizes and to end up with typical resolutions that are just powers of two. However, it is
    in contrast to the typical mathematical definition for spherical harmonics that is 0-based.

## Example transform

Lets start with a simple transform. We could be `using SpeedyWeather` but to be more verbose
these are the modules required to load

```@example speedytransforms
using RingGrids
using LowerTriangularArrays
using SpeedyTransforms
```

As an example, we want to transform the ``l=m=1`` spherical harmonic from spectral space in `alms`
to grid-point space. Note, the ``+1`` on both degree (first index) and order (second index) for
0-based harmonics versus 1-based matrix indexing, see [Size of `LowerTriangularArray`](@ref).
Create a `LowerTriangularMatrix` for T5 resolution, i.e. 6x6 matrix size

```@example speedytransforms
alms = zeros(LowerTriangularMatrix{ComplexF64}, 6, 6)     # spectral coefficients T6
alms[2, 2] = 1                                            # only l=1, m=1 harmonic
alms
```
Now `transform` is the function that takes spectral coefficients `alms` and converts
them a grid-point space `map` (or vice versa)

```@example speedytransforms
map = transform(alms)
```
By default, the `transforms` transforms onto a [`FullGaussianGrid`](@ref FullGaussianGrid) unravelled here
into a vector west to east, starting at the prime meridian, then north to south, see [RingGrids](@ref).
We can visualize `map` quickly with a UnicodePlot via `heatmap` (see [Visualising Fields](@ref)),
or alternatively in higher quality after `using CairoMakie` or `using GLMakie`, see
[Visualisation via Makie](@ref) too

```@example speedytransforms
using UnicodePlots
heatmap(map)
```
Yay! This is the what the ``l=m=1`` spherical harmonic is supposed to look like!
Now let's go back to spectral space with `transform`
```@example speedytransforms
alms2 = transform(map)
```
Comparing with `alms` from above you can see that the transform is exact up to a typical rounding error
from `Float64`.
```@example speedytransforms
alms ≈ alms2
```
YAY! The transform is typically idempotent, meaning that either space may hold information
that is not exactly representable in the other but the first two-way transform will remove that
so that subsequent transforms do not change this any further. However, also note here that
the default [`FullGaussianGrid`](@ref FullGaussianGrid) is an exact grid, inexact grids usually have
a transform error that is larger than the rounding error from floating-point arithmetic.

## Transform onto another grid

While the default grid for [SpeedyTransforms](@ref) is the [`FullGaussianGrid`](@ref FullGaussianGrid)
we can transform onto other grids by specifying `Grid` too
```@example speedytransforms
map = transform(alms, Grid=HEALPixGrid)
heatmap(map)
```
which, if transformed back, however, can yield a larger transform error as discussed above
```@example speedytransforms
transform(map)
```
On such a coarse grid the transform error (absolute and relative) is about ``10^{-2}``, this decreases
for higher resolution. The `transform` function will choose a corresponding
grid-spectral resolution (see [Matching spectral and grid resolution](@ref)) following quadratic
truncation, but you can always truncate/interpolate in spectral space with `spectral_truncation`,
`spectral_interpolation` which takes `truncation` = ``l_{max} = m_{max}`` (1-based) as second argument
```@example speedytransforms
spectral_truncation(alms, 2)
```
Yay, we just chopped off ``l > 2`` from `alms` which contained the harmonics up to degree and
order 5 before.
If the second argument in `spectral_truncation` is larger than `alms` then it will automatically
call `spectral_interpolation` and vice versa. Also see [Interpolation between grids](@ref)
to interpolate directly between grids. If you want to control directly the resolution of the
grid you want to `transform` onto, use the keyword `dealiasing` (default: 2 for quadratic,
see [Matching spectral and grid resolution](@ref)).
But you can also provide a `SpectralTransform` instance to reuse a precomputed spectral transform.
More on that now.

## [The `SpectralTransform` struct](@id SpectralTransform)

The function `transform` only with arguments as shown above,
will create an instance of `SpectralTransform` under the hood.
This object contains all precomputed information that is required for the transform, either way:
The Legendre polynomials, pre-planned Fourier transforms, precomputed gradient, divergence and
curl operators, the spherical harmonic eigenvalues among others. Maybe the most intuitive way to
create a `SpectralTransform` is to start with a `SpectralGrid`, which already defines
which spectral resolution is supposed to be combined with a given grid.
```@example speedytransforms
using SpeedyWeather
spectral_grid = SpectralGrid(NF=Float32, truncation=6, Grid=OctahedralGaussianGrid, dealiasing=3)
```
(We `using SpeedyWeather` here as `SpectralGrid` is exported therein).
We also specify the number format `Float32` here to be used for the transform although this
is the default anyway. From `spectral_grid` we now construct a `SpectralTransform` as follows
```@example speedytransforms
S = SpectralTransform(spectral_grid)
```
Note that because we chose `dealiasing=3` (cubic truncation) we now match a T5 spectral field
with a 12-ring octahedral Gaussian grid, instead of the 8 rings as above. So going from
`dealiasing=2` (default) to `dealiasing=3` increased our resolution on the grid while the
spectral resolution remains the same.

Passing on `S` the `SpectralTransform` now allows us to transform directly on the grid
defined therein. Note that we recreate `alms` to be of size 7x6 instead of 6x6 for T5
spectral resolution because SpeedyWeather uses internally [One more degree for spectral fields](@ref)
meaning also that's the default when creating a `SpectralTransform` from a `SpectralGrid`.
But results don't change if the last degree (row) contains only zeros.

```@example speedytransforms
alms = zeros(LowerTriangularMatrix{ComplexF64}, 7, 6)     # spectral coefficients
alms[2, 2] = 1                                            # only l=1, m=1 harmonic

map = transform(alms, S)
heatmap(map)
```

Yay, this is again the ``l=m=1`` harmonic, but this time on a slightly higher resolution
`OctahedralGaussianGrid` as specified in the `SpectralTransform` `S`.
Note that also the number format was converted on the fly to Float32 because that is the number
format we specified in `S`! And from grid to spectral
```@example speedytransforms
alms2 = transform(map, S)
```
As you can see the rounding error is now more like ``10^{-8}`` as we are using Float32
(the [OctahedralGaussianGrid](@ref OctahedralGaussianGrid) is another _exact_ grid).
While for this interface to SpeedyTransforms this means that on a grid-to-spectral transform you will
get one more degree than orders of the spherical harmonics by default. You can, however, always truncate
this additional degree, say to T5 (hence matrix size is 6x6)
```@example speedytransforms
spectral_truncation(alms2, 5, 5)
```
`spectral_truncation(alms2, 5)` would have returned the same, a single argument is then assumed
equal for both degrees and orders. Alternatively, you can also pass on the `one_more_degree=false`
argument to the `SpectralTransform` constructor

```@example speedytransforms
S = SpectralTransform(spectral_grid, one_more_degree=false)
```
As you can see the `7x6 LowerTriangularMatrix` in the description above dropped down to
`6x6 LowerTriangularMatrix`, this is the size of the input that is expected (otherwise
you will get a `BoundsError`).

## `SpectralTransform` generators

While you can always create a `SpectralTransform` from a `SpectralGrid` (which defines
both spectral and grid space) there are other constructors/generators available:

```@example speedytransforms
SpectralTransform(alms)
```

Now we have defined the resolution of the spectral space through `alms` but create
a `SpectralTransform` by making assumption about the grid space. E.g. `Grid=FullGaussianGrid`
by default, `dealiasing=2` and `nlat_half` correspondingly. But you can also pass them
on as keyword arguments, for example

```@example speedytransforms
SpectralTransform(alms, Grid=OctahedralClenshawGrid, nlat_half=24)
```

Only note that you don't want to specify both `nlat_half` and `dealiasing` as you would
otherwise overspecify the grid resolution (`dealiasing` will be ignored in that case).
This also works starting from the grid space

```@example speedytransforms
grid = rand(FullClenshawGrid, 12)
SpectralTransform(grid)
```

where you can also provide spectral resolution `truncation` or `dealiasing`.
You can also provide both a grid and a lower triangular matrix to describe both spaces

```@example speedytransforms
SpectralTransform(grid, alms)
```

and you will precompute the transform between them. For more generators see the
docstrings at `?SpectralTransform`.

## Power spectrum

How to take some data and compute a power spectrum with SpeedyTransforms you may ask.
Say you have some global data in a matrix `m` that looks, for example, like
```@example speedytransforms2
using RingGrids
using LowerTriangularArrays
using SpeedyTransforms
alms = randn(LowerTriangularMatrix{Complex{Float32}}, 32, 32)
spectral_truncation!(alms, 10)
map = transform(alms, Grid=FullClenshawGrid)
m = Matrix(map)
```
We have created `m` from some random data here in spectral space, truncated it and transformed it,
and applied `Matrix` to drop the grid information. You can ignore these steps
and simply assume you have some data in some matrix.
You hopefully know which grid this data comes on, let us assume it is a regular
latitude-longitude grid, which we call the [`FullClenshawGrid`](@ref FullClenshawGrid) (in analogy to the Gaussian grid based
on the Gaussian quadrature). Note that for the spectral transform this should not include the poles,
so the 96x47 matrix size here corresponds to 23 latitudes north and south of the Equator respectively
plus the equator (=47).

We now wrap this matrix into a `FullClenshawGrid` (`input_as=Matrix` is required because all
grids organise their data as vectors, see [Creating a Field from data](@ref))
therefore to associate it with the necessary grid information like its coordinates
```@example speedytransforms2
map = FullClenshawGrid(m, input_as=Matrix)

using CairoMakie
heatmap(map)
save("random_pattern.png", ans) # hide
nothing # hide
```
![Random pattern](random_pattern.png)

Now we transform into spectral space and call `power_spectrum(::LowerTriangularMatrix)`
```@example speedytransforms2
alms = transform(map)
power = power_spectrum(alms)
nothing # hide
```

Which returns a vector of power at every wavenumber. By default this is normalized
as average power per degree, you can change that with the keyword argument `normalize=false`.
Plotting this yields
```@example speedytransforms2
using UnicodePlots
k = 0:length(power)-1
lineplot(k, power, yscale=:log10, ylim=(1e-15, 10), xlim=extrema(k),
    ylabel="power", xlabel="wavenumber", height=10, width=60)
```

The power spectrum of our data is about 1 up to wavenumber 10 and then close to zero for
higher wavenumbers (which is in fact how we constructed this fake data, see the code
example in the beginning which led to the definition of our data matrix `m`). Let us
turn this around and use SpeedyTransforms to create random noise in spectral space
to be used in grid-point space!

## Example: Creating k^n-distributed noise

How would we construct random noise in spectral space that follows a certain
power law and transform it back into grid-point space? Define the wavenumber ``k``
for T32 (1-based), the spectral resolution we are interested in.
(We start from 1 instead of 0 to avoid zero to the power of something negative).
Now create some normally distributed spectral coefficients but scale them down
for higher wavenumbers with ``k^{-2}``

```@example speedytransforms2
k = 1:32
A = randn(Complex{Float32}, 32, 32)
A .*= k.^-2
alms = LowerTriangularArray(A)
```
We first create a Julia `Matrix` so that the matrix-vector broadcasting `.*= k`
is correctly applied across dimensions of `A` and then convert to a
`LowerTriangularMatrix`.

```@setup speedytransforms2a
using RingGrids
using LowerTriangularArrays
using SpeedyTransforms
using CairoMakie
k = 1:32
A = randn(Complex{Float32}, 32, 32)
A .*= k.^-2
alms = LowerTriangularArray(A)
```

Awesome. For higher degrees and orders the amplitude is clearly lower!
Now to grid-point space and let us visualize the result
```@example speedytransforms2a
map = transform(alms)

using CairoMakie
heatmap(map, title="k⁻²-distributed noise")
save("random_noise.png", ans) # hide
nothing # hide
```
![Random noise](random_noise.png)

You can always access the underlying data in `map` via `map.data` in case you
need to get rid of the wrapping into a grid again!

## Precomputed polynomials and allocated memory

!!! info "Reuse `SpectralTransform`s wherever possible"
    Depending on horizontal and vertical resolution of spectral and grid space,
    a `SpectralTransform` can be become very large in memory. Also the recomputation
    of the polynomials and the planning of the FFTs are expensive compared to the
    actual transform itself. Therefore reuse a `SpectralTransform` wherever possible.

The spectral transform uses a Legendre transform in meridional direction. For this the
Legendre polynomials are required, at each latitude ring this is a ``l_{max} \times m_{max}``
lower triangular matrix. Storing precomputed Legendre polynomials therefore quickly
increase in size with resolution. It is therefore advised to reuse a precomputed
`SpectralTransform` object wherever possible. This prevents transforms to allocate
large memory which would otherwise be garbage collected again after the transform.

You get information about the size of that memory (both polynomials and required scratch memory)
in the terminal "show" of a `SpectralTransform` object, e.g. at T127 resolution
with 8 layers these are

```@example speedytransforms3
using SpeedyWeather
spectral_grid = SpectralGrid(truncation=128, nlayers=8)
SpectralTransform(spectral_grid)
```

## Batched Transforms

SpeedyTransforms also supports batched transforms. With batched input data the `transform`
is performed along the leading dimension, and all further dimensions are interpreted as
batch dimensions. Take for example

```@example speedytransforms3
alms = randn(LowerTriangularArray{Complex{Float32}}, 32, 32, 5)
grids = transform(alms)
```

In this case we first randomly generated five (32x32) `LowerTriangularArray` that hold the
coefficients and then transformed all five matrices batched to the grid space with the
transform command, yielding 5 `RingGrids` with each 48-rings.

A `SpectralTransform` is created for a number of layers, `nlayers` (that of the `SpectralGrid` it is
created from, or its keyword `nlayers`), which sets the size of its scratch memory. It transforms data
with any number of layers, all batch dimensions counted together, but only up to `nlayers` of them at
once. With more, the transform runs in several chunks on the CPU and falls back to one layer at a time on
a GPU, which is much slower there. 

## Batched power spectra

SpeedyTransforms also supports power spectra calculated over any additional dimensions
to the leading spherical harmonic dimension (it is unravelled as a vector so the first
only, not the first two...). But the power spectrum is always calculated along that
first spherical-harmonic dimension. For example

```@example speedytransforms3
alms = randn(LowerTriangularArray{Complex{Float32}}, 6, 6, 2)
power_spectrum(alms)
```
returns the power spectrum for `[..., 1]` in the first column and `[..., 2]` in the second.
This avoids to loop over these additional dimensions, but the result would be the same:

```@example speedytransforms3
power_spectrum(alms[:, 1])
```

## MatrixSpectralTransform

SpeedyTransforms also provides a `MatrixSpectralTransform`, an alternative spectral transform
that replaces the ring-by-ring FFT + Legendre recursion of `SpectralTransform` with a single
dense matrix-matrix multiply. Both directions are linear maps between the ``N_\mathrm{p}`` grid-point
values and the ``N_\mathrm{h}`` complex spherical harmonic coefficients of a field. Collecting the
coefficients of ``K`` fields (e.g. layers) in ``\mathbf{Y} \in \mathbb{C}^{N_\mathrm{h} \times K}`` and their
grid-point values in ``\mathbf{X} \in \mathbb{R}^{N_\mathrm{p} \times K}``, the forward (grid → spectral) transform is
``\mathbf{Y} = \mathbf{M}_\mathrm{f} \mathbf{X}`` with a complex matrix
``\mathbf{M}_\mathrm{f} \in \mathbb{C}^{N_\mathrm{h} \times N_\mathrm{p}}`` and the inverse (spectral → grid) transform
``\mathbf{X} = \mathrm{Re}(\mathbf{M}_\mathrm{i} \mathbf{Y})`` with a complex matrix
``\mathbf{M}_\mathrm{i} \in \mathbb{C}^{N_\mathrm{p} \times N_\mathrm{h}}``. Both are evaluated as a single
real-valued matrix multiply with the real and imaginary parts stacked,

```math
\begin{pmatrix} \mathrm{Re}\,\mathbf{Y} \\ \mathrm{Im}\,\mathbf{Y} \end{pmatrix}
= \begin{pmatrix} \mathrm{Re}\,\mathbf{M}_\mathrm{f} \\ \mathrm{Im}\,\mathbf{M}_\mathrm{f} \end{pmatrix} \mathbf{X},
\qquad
\mathbf{X} = \begin{pmatrix} \mathrm{Re}\,\mathbf{M}_\mathrm{i} & -\mathrm{Im}\,\mathbf{M}_\mathrm{i} \end{pmatrix}
\begin{pmatrix} \mathrm{Re}\,\mathbf{Y} \\ \mathrm{Im}\,\mathbf{Y} \end{pmatrix}
```

so that `mul!` dispatches to BLAS (or cuBLAS/rocBLAS on GPU), which a complex × real product
would not. The stacked matrices are dense real matrices precomputed at construction
time by probing the existing `SpectralTransform` with unit vectors: column ``p`` of ``\mathbf{M}_\mathrm{f}``
is the forward transform of a grid with a single 1 at grid point ``p``, and column ``n`` of
``\mathrm{Re}\,\mathbf{M}_\mathrm{i}`` (of ``-\mathrm{Im}\,\mathbf{M}_\mathrm{i}``) the inverse transform of
coefficient ``n`` set to 1 (to the imaginary unit) and all others to zero.

### When to use it

The `MatrixSpectralTransform` is worth considering when:

- **Working at low resolution.** The dense matrices scale as
  ``\mathcal{O}(N_\mathrm{p} N_\mathrm{h})``, i.e. ``\mathcal{O}(T^4)`` with the truncation ``T``, so at high resolutions they
  can require many GB of memory and become impractical and slow as memory bandwidth 
  also becomes a performacne bottleneck.

The models use the `SpectralTransform` by default at every resolution and on every architecture
(`SpeedyWeather.WhichTransform`); pass a `MatrixSpectralTransform` as `spectral_transform` to use that
instead. On GPUs and on Reactant the Fourier transform of the `SpectralTransform` is a
[truncated discrete Fourier transform](@ref truncated_dft).

### Construction

When working with SpeedyTransforms standalone, construct from a `Spectrum` and grid:

```@example speedytransforms4
using RingGrids, LowerTriangularArrays, SpeedyTransforms

spectrum = Spectrum(32)     # T32 resolution, 1-based spectral truncation, for 32x32 LowerTriangularMatrix
grid = FullGaussianGrid(SpeedyTransforms.get_nlat_half(32))
M = MatrixSpectralTransform(spectrum, grid; NF = Float32)
```

Note the resolution parameter `32` is passed here as 1-based spectral truncation,
see [Available horizontal resolutions](@ref), which we often call for brevity T32.
When working at the SpeedyWeather level, pass a `SpectralGrid` directly — the same
convenience constructor that `SpectralTransform` uses:

```@example speedytransforms5
using SpeedyWeather

spectral_grid = SpectralGrid(truncation=32, nlayers=8)
M_sg = MatrixSpectralTransform(spectral_grid)
```

The constructor prints a progress bar while precomputing the forward and backward matrices.
The `show` output summarises the resolution and memory footprint of the matrices.

### Usage: drop-in replacement for `SpectralTransform`

`MatrixSpectralTransform` implements the same `transform` interface as `SpectralTransform`,
so it can be used as a drop-in replacement:

```@example speedytransforms4
# spectral → grid
alms = randn(LowerTriangularMatrix{ComplexF32}, 32, 32)
field = transform(alms, M)
```

```@example speedytransforms4
# grid → spectral
alms2 = transform(field, M)
alms ≈ alms2
```

3D (multi-layer) transforms work the same way — just pass a `nlayers` keyword at construction:

```@example speedytransforms4
nlayers = 8
M3D = MatrixSpectralTransform(spectrum, grid; NF = Float32, nlayers)

alms3D = randn(LowerTriangularArray{ComplexF32}, 32, 32, nlayers)
field3D = transform(alms3D, M3D)
alms3D_rt = transform(field3D, M3D)
field3D ≈ transform(alms3D_rt, M3D)
```

### Agreement with `SpectralTransform`

The matrix-based and the FFT/Legendre-based transforms agree to within floating-point
rounding error:

```@example speedytransforms4
S = SpectralTransform(spectrum, grid; NF = Float32)

field_S = transform(alms, S)
field_M = transform(alms, M)
field_S ≈ field_M
```

### Using within a model

Pass a `MatrixSpectralTransform` to any model constructor via the `spectral_transform`
keyword to use it in place of the default `SpectralTransform`:

```@example speedytransforms5
M_sg = MatrixSpectralTransform(spectral_grid)
model = PrimitiveWetModel(spectral_grid; spectral_transform = M_sg)
simulation = initialize!(model)
```

The model then uses dense matrix multiplications for every grid ↔ spectral transform
during the time integration. This is otherwise identical to the default setup —
the same `run!` interface applies. Currently the regular `SpectralTransform` is always 
used as the default in model construction. However, that may change in the future. 

### Memory considerations

The real and imaginary parts of the forward matrix ``\mathbf{M}_\mathrm{f}`` are of size
``N_\mathrm{h} \times N_\mathrm{p}`` (`nharmonics × npoints`) and those of the inverse matrix,
``\mathrm{Re}\,\mathbf{M}_\mathrm{i}`` and ``-\mathrm{Im}\,\mathbf{M}_\mathrm{i}``, of size
``N_\mathrm{p} \times N_\mathrm{h}`` (`npoints × nharmonics`), all in `NF`.
At T127 resolution on a `FullGaussianGrid` this amounts to several hundred MB,
compared to the Legendre polynomials of `SpectralTransform` which only store one latitude
ring at a time. The `show` output prints the total matrix memory:

```@example speedytransforms5
spectral_grid = SpectralGrid(truncation=64, nlayers=8)
MatrixSpectralTransform(spectral_grid)
```

## [Legendre transform in bands of orders](@id legendre_bands)

For every latitude ring ``j`` and order ``m``, the Legendre transform
from spectral to grid space (synthesis) is a dot product of the spherical harmonic coefficients ``f_{lm}``
with the normalized associated Legendre polynomials ``P_{lm}``,

```math
g_m(\phi_j) = \sum_{l=m}^{l_\mathrm{max}} f_{lm} \, P_{lm}(\sin\phi_j),
```

the Fourier coefficients ``g_m(\phi_j)`` of ring ``j`` that the inverse
[Fourier transform](@ref truncated_dft) then turns into grid-point values. From grid to spectral space
(analysis) it is the quadrature over all rings of their Fourier coefficients ``\hat{f}_m(\phi_j)``,

```math
f_{lm} = \sum_j \Delta\Omega_j \, P_{lm}(\sin\phi_j) \, \hat{f}_m(\phi_j),
```

weighted by the solid angles ``\Delta\Omega_j = 2\pi w_j / N_j``, which combine the quadrature weight ``w_j``
of the ring with the longitudinal extent ``2\pi / N_j`` of its ``N_j`` grid points (see
[Quadrature weights](@ref quadrature_weights)). The Legendre polynomials are
symmetric or antisymmetric about the Equator, ``P_{lm}(\sin(-\phi)) = (-1)^{l-m} P_{lm}(\sin\phi)`` (the
north-south symmetry, see [Synthesis](@ref synthesis)), so that they are only needed on the northern rings
``j = 1, \dots, N_\mathrm{lat}/2``, and both directions are split into the even and odd ``l - m``,

```math
\begin{aligned}
g_m(\pm\phi_j) &= e_m(\phi_j) \pm o_m(\phi_j), \qquad
e_m(\phi_j) = \sum_{\substack{l \geq m \\ l-m \text{ even}}} f_{lm} \, P_{lm}(\sin\phi_j), \qquad
o_m(\phi_j) = \sum_{\substack{l \geq m \\ l-m \text{ odd}}} f_{lm} \, P_{lm}(\sin\phi_j), \\
f_{lm} &= \sum_{j=1}^{N_\mathrm{lat}/2} \Delta\Omega_j \, P_{lm}(\sin\phi_j) \left[ \hat{f}_m(\phi_j) + (-1)^{l-m} \hat{f}_m(-\phi_j) \right].
\end{aligned}
```

For one order ``m`` and one parity of ``l - m`` both directions are a matrix multiplication with the matrix of
the Legendre polynomials of that order (ring, degree),

```math
\mathbf{G}_m^\pm = \mathbf{P}_m^\pm \, \mathbf{F}_m^\pm, \qquad
\mathbf{F}_m^\pm = \left( \mathbf{P}_m^\pm \right)^\mathrm{T} \hat{\mathbf{F}}_m^\pm, \qquad
\left( \mathbf{P}_m^\pm \right)_{jl} = P_{lm}(\sin\phi_j) \quad \text{for } l - m \text{ even } (+) \text{ or odd } (-),
```

with the coefficients ``f_{lm}`` of all layers in the columns of ``\mathbf{F}_m^\pm`` (degree, layer),
``e_m(\phi_j)`` or ``o_m(\phi_j)`` in those of ``\mathbf{G}_m^+`` or ``\mathbf{G}_m^-`` (ring, layer), and
``\Delta\Omega_j [\hat{f}_m(\phi_j) \pm \hat{f}_m(-\phi_j)]`` in those of ``\hat{\mathbf{F}}_m^\pm`` (ring, layer).
The matrix ``\mathbf{P}_m^\pm`` is the same for all layers. By default the `SpectralTransform` computes these
sums in loops on the CPU.

With the keyword `legendre_bands` the Legendre transform is instead a batched matrix multiplication,
batched over the orders and the parity, which reads the polynomials once for all layers. Padded to all
degrees and all rings more than half of these matrices would be zero, as an order ``m`` only has the degrees
``l \geq m``. And a ring with ``N_j`` points only has the orders up to ``M_j = \min(m_\mathrm{max}, N_j / 2)``
(the linear Legendre shortcut, the default of `LegendreShortcut`): on the octahedral Gaussian grid the highest
orders only exist on a third of the rings. The orders are therefore grouped into ``B`` bands (`legendre_bands`)
of consecutive orders. A band with the lowest order ``m_b`` only holds the
``\lceil (l_\mathrm{max} - m_b + 1)/2 \rceil`` degrees per parity of that order and the rings with
``M_j \geq m_b``, and is one batched matrix multiplication per direction.

```julia
spectral_transform = SpectralTransform(spectral_grid; legendre_bands = 4)
model = PrimitiveWetModel(spectral_grid; spectral_transform)
```

`legendre_bands = 0` is the Legendre transform without bands. The results only differ in rounding. The
default depends on the architecture (`SpeedyTransforms.default_legendre_bands`):

| Architecture           | Default number of bands                                | Matrix multiplication by  |
| ---------------------- | ------------------------------------------------------ | ------------------------- |
| CPU                    | 0 (loops)                                              | BLAS                      |
| GPU with CUDA          | 0 below T128, then 1 at T128, 4 up to T512, 16 above   | cuBLAS                    |
| GPU with Metal         | 0 below T128, then 1 at T128, 4 up to T512, 16 above   | MPSGraph                  |
| GPU with AMDGPU        | 0 (one kernel per direction)                           |                           |
| Reactant               | 1 up to T128, 4 up to T512, 16 above                   | XLA                       |

The bands, their matrices and the index maps between the coefficients and the matrices are the same on all
architectures (`SpeedyTransforms.LegendreBands`), only the way they are executed differs. On GPUs the
matrix multiplication is the batched one of the backend, called through `NNlib.batched_mul!`, with kernels
around it that sort the coefficients into the bands and combine the results to the northern and southern
rings. On Reactant the same matrices are used in array operations that XLA compiles, see
[Reactant Support](@ref). With AMDGPU the Legendre transform is without bands by default: the batched
products of AMDGPU.jl (up to at least v2.13.1) are wrong for the bands beyond the first, so pass
`legendre_bands > 1` there only with a version that has the fix (JuliaGPU/AMDGPU.jl#1270).

The matrices of the bands replace the Legendre polynomials (on GPUs two copies of them), so they need the
same memory with one band and less with more. The operands and results of the matrix multiplications are
additional scratch memory, proportional to the number of layers:

| Truncation | Polynomials without bands (GPU) | Matrices of the bands | Scratch memory of the bands, 73 layers |
| ---------- | ------------------------------- | --------------------- | -------------------------------------- |
| T128       | 6 MB                            | 6 MB (1 band)         | 24 MB                                  |
| T256       | 51 MB                           | 27 MB (4 bands)       | 68 MB                                  |
| T512       | 405 MB                          | 213 MB (4 bands)      | 271 MB                                 |
| T1024      | 3.2 GB                          | 1.4 GB (16 bands)     | 964 MB                                 |

## [Quadrature weights](@id quadrature_weights)

The quadrature weights ``w_j`` in the forward Legendre transform have to integrate the Legendre polynomials over
the latitude rings,

```math
\sum_j w_j \, P_l(\sin\phi_j) = 2\delta_{l0}.
```

The transform integrates products of two polynomials, so for a truncation ``T`` (1-based, highest degree
``T - 1``) this has to hold for all degrees ``l \leq 2T - 2``. Gaussian weights on Gaussian latitudes satisfy it.
The equal-area weights of the [HEALPix grid](@ref HEALPixGrid) and the [OctaHEALPix grid](@ref OctaHEALPixGrid)
satisfy it only approximately, which can cause unphysical winds and temperatures near the poles in
`PrimitiveWetModel` simulations, or make them unstable.

Optionally, the equal-area weights ``w^0_j`` can be replaced by corrected ring weights
``w_j = w^0_j (1 + \delta_j)``, where

1. ``\delta_j`` is the same in both hemispheres, so that all odd degrees are exact,
2. all even degrees ``l = 0, 2, \dots, L`` are exact,
3. and of all solutions, the one with the smallest ``\sum_j w^0_j \delta_j^2`` is taken.

This formulation was derived for SpeedyWeather and is not taken from a publication. The HEALPix software
[Gorski2005](@citep) also distributes ring weights; how these compare has not been checked.

The following quadratures are available, all subtypes of `SpeedyTransforms.AbstractQuadrature`

- `GridQuadrature()` (default): the quadrature weights of the grid (`RingGrids.get_quadrature_weights`), which are
  the equal-area weights for the HEALPix grids.
- `RingWeightsQuadrature(; degree = nothing)`: the corrected ring weights, only for the HEALPix and OctaHEALPix
  grids and their full counterparts. `degree` is the maximum degree ``L`` integrated exactly. With `nothing` it is
  ``1.75`` `nlat_half` on the HEALPix and ``1.6`` `nlat_half` on the OctaHEALPix grids, rounded down to an even degree.
  A much larger degree yields very large and negative weights, or none at all, and throws an `ArgumentError`.

A quadrature is passed on as the keyword argument `quadrature` to `SpectralTransform` (or
`MatrixSpectralTransform`), which can then be used in a model

```@example speedytransforms6
using SpeedyWeather, SpeedyWeather.SpeedyTransforms

spectral_grid = SpectralGrid(truncation=32, Grid=HEALPixGrid, dealiasing=3)
spectral_transform = SpectralTransform(spectral_grid, quadrature=RingWeightsQuadrature())
model = PrimitiveWetModel(spectral_grid; spectral_transform)
nothing # hide
```

With the default degree all products are exact (``L \geq 2T - 2``) from a `dealiasing` of about 3.6 on the
`HEALPixGrid` and 4 on the `OctaHEALPixGrid`. With `dealiasing = 3` the highest degrees therefore remain
approximate. The weights also only correct the integration over latitude, not the aliasing from the few grid
points on the rings close to the poles. Models with these weights have not been tested with `dealiasing` below 3.

New quadratures are defined by a subtype of `AbstractQuadrature` and a method of
`RingGrids.get_quadrature_weights` that returns one weight per latitude ring, pole to pole, such that the weights
sum up to 2. For example, the equal-area weights (the default on the HEALPix grids) as a quadrature of their own

```@example speedytransforms6
struct EqualAreaQuadrature <: SpeedyTransforms.AbstractQuadrature end

RingGrids.get_quadrature_weights(::EqualAreaQuadrature, Grid::Type{<:AbstractGrid}, nlat_half::Integer) =
    RingGrids.equal_area_weights(Grid, nlat_half)

spectral_transform = SpectralTransform(spectral_grid, quadrature=EqualAreaQuadrature())
nothing # hide
```

## [Truncated discrete Fourier transform](@id truncated_dft)

The Fourier transform of the `SpectralTransform` does not have to be a fast Fourier transform. Only the
orders up to the spectral truncation are needed, so it can also be a truncated discrete Fourier transform
(DFT), a matrix multiplication. For a DFT we can also construct a DFT of the complete reduced grid, instead of 
having to do one FFT per ring. Two architectures use the DFT:

- On Reactant (see [Reactant Support](@ref)) it is the only Fourier transform, a matrix multiplication that
  XLA compiles together with the rest of a time step. There are no FFTs on Reactant: on a reduced grid they
  would be one per latitude, which XLA can't record into its CUDA graphs (a compiled time step is then split
  into many separately launched kernels) and which take long to compile at high resolution.
- On GPUs it replaces the FFTs, one per latitude ring on a reduced grid, whose number and not their size
  sets the time of a transform. It is the default there up to T1024, see
  [The truncated DFT on GPUs](@ref).

This section describes the DFT, the layout of its matrices that uses the symmetries of the latitude rings
(east-west, and the same again a quarter of a ring further) and treats the rings in bands of similar length
(`dft_bands`), the shift that keeps its zonal mean accurate (`dft_shift`), the corresponding layout of the
Legendre transform (`legendre_bands`), and the precision of the matrix multiplications on Reactant
(`full_precision`).

### The Fourier transform of a latitude ring

Take one latitude ring ``j``, at the latitude ``\phi_j``, with ``N_j`` equally spaced points at the longitudes

```math
\lambda_i = \lambda_1 + \frac{2\pi (i-1)}{N_j}, \qquad i = 1, \dots, N_j.
```

In this section ``\lambda`` is the longitude and ``\phi`` the latitude. A field ``f(\lambda, \phi)`` has the
values ``f(\lambda_i, \phi_j)`` on the ring; as the latitude is the same for all points of a ring, we write
them as ``f(\lambda_i)``.
The Fourier transform of the analysis turns the grid-point values ``f(\lambda_i)`` of the ring into the Fourier
coefficients ``\hat{f}_m(\phi_j)`` of the orders ``m``,

```math
\hat{f}_m(\phi_j) = \sum_{i=1}^{N_j} f(\lambda_i) \, e^{-im\lambda_i}, \qquad m = 0, \dots, M_j,
```

and the one of the [synthesis](@ref synthesis) goes back from the Fourier coefficients ``g_m(\phi_j)`` that the
inverse Legendre transform returns,

```math
f(\lambda_i) = \sum_{m=0}^{M_j} c_m \, \mathrm{Re}\left( g_m(\phi_j) \, e^{im\lambda_i} \right)
= \sum_{m=0}^{M_j} c_m \left[ \mathrm{Re}\,g_m(\phi_j) \cos(m\lambda_i) - \mathrm{Im}\,g_m(\phi_j) \sin(m\lambda_i) \right], \qquad
c_m = \begin{cases} 1 & \text{for } m = 0 \text{ and } m = N_j/2, \\ 2 & \text{otherwise}, \end{cases}
```

with the factor ``c_m = 2`` for the orders ``-m`` of a real field, which have the complex conjugate coefficients.
Only the orders up to ``M_j = \min(m_\mathrm{max}, N_j/2)`` are needed, far fewer than the ``N_j/2 + 1`` orders an
FFT of the ring returns, hence a *truncated* DFT: those up to the spectral truncation ``m_\mathrm{max}``, and a ring
can't resolve orders above its Nyquist frequency ``m = N_j/2`` (``M_j`` is smaller if the `LegendreShortcut`
keeps fewer orders, as only those the Legendre transform uses are computed). The solid angle
``\Delta\Omega_j`` of the ring multiplies ``\hat{f}_m(\phi_j)`` in the Legendre transform and is left out here
(on Reactant it is applied together with the DFT).

Written with real numbers, the synthesis of one ring is a matrix of ``N_j`` rows and ``2(M_j + 1)`` columns
(cosines and sines) applied to the real and imaginary parts of the coefficients, and the analysis its
counterpart with rows and columns swapped. In the simplest layout (`dft_bands = 0`) all rings are
padded to the longest ring with ``N_\mathrm{max}`` points and to all orders, so that the transform of all rings is
one batched matrix multiplication with a matrix of ``N_\mathrm{max} \times 2(m_\mathrm{max} + 1)`` elements per ring.
The default layout needs much smaller matrices, for three reasons that follow.

### East-west symmetry

``N_j`` equally spaced longitudes are
symmetric about any longitude halfway between two neighbouring points, i.e. for every point to the east of
that longitude there is one at the same distance to the west of it. The elements of the matrix above are
the basis functions ``\cos(m\lambda_i)`` and ``\sin(m\lambda_i)``. With the longitude measured from such an axis
``\bar{\lambda}_j``, ``\lambda' = \lambda - \bar{\lambda}_j``, ``\cos(m\lambda')`` has the same value at the two
points of a pair and ``\sin(m\lambda')`` the opposite one, so that half of the matrix repeats the other half.
Which of these axes is used does not matter; we take the one halfway between the points ``N_j/2`` and ``N_j/2 + 1``,

```math
\bar{\lambda}_j = \lambda_1 + \frac{\pi (N_j-1)}{N_j}.
```

No point lies on such an axis (as would on one through a point), so that all points of a ring with an even
``N_j`` fall into ``N_j/2`` pairs: the points ``p`` and ``N_j + 1 - p`` are on either side of it,

```math
\lambda_p = \bar{\lambda}_j + \lambda'_p, \qquad \lambda_{N_j+1-p} = \bar{\lambda}_j - \lambda'_p, \qquad
\lambda'_p = \frac{\pi (2p - N_j - 1)}{N_j}, \qquad p = 1, \dots, \frac{N_j}{2}.
```

Rotating the coefficients to that axis, ``\tilde{g}_m = g_m(\phi_j) \, e^{im\bar{\lambda}_j}`` (an elementwise
multiplication), and using that the cosine is even and the sine is odd in ``\lambda'``, the synthesis of a pair
becomes

```math
\begin{aligned}
f(\lambda_p) &= C_p + S_p, \qquad f(\lambda_{N_j+1-p}) = C_p - S_p, \\
C_p &= \sum_{m=0}^{M_j} c_m \cos(m\lambda'_p) \, \mathrm{Re}\,\tilde{g}_m, \\
S_p &= -\sum_{m=0}^{M_j} c_m \sin(m\lambda'_p) \, \mathrm{Im}\,\tilde{g}_m.
\end{aligned}
```

The cosine part ``C`` only needs the cosines and the real parts, the sine part ``S`` only the sines and the
imaginary parts. The analysis is the mirror image, with the sums and the differences of the two points of a pair,

```math
\begin{aligned}
A_m &= \sum_{p=1}^{N_j/2} \left[ f(\lambda_p) + f(\lambda_{N_j+1-p}) \right] \cos(m\lambda'_p), \\
B_m &= \sum_{p=1}^{N_j/2} \left[ f(\lambda_p) - f(\lambda_{N_j+1-p}) \right] \sin(m\lambda'_p), \\
\hat{f}_m(\phi_j) &= e^{-im\bar{\lambda}_j} \left( A_m - i B_m \right).
\end{aligned}
```

So instead of one matrix of ``N_j \times 2(M_j + 1)`` elements there are two of ``N_j/2 \times (M_j + 1)``,
one of cosines and one of sines: half the elements and half the multiplications. This is similar to the
north-south symmetry of the Legendre polynomials in the
[Legendre transform in bands of orders](@ref legendre_bands), but east-west. It needs an even number of points
on every ring, which the grids of [RingGrids](@ref) have.

The analysis and the synthesis use the same two matrices ``\cos(m\lambda'_p)`` and ``\sin(m\lambda'_p)``, summed
over the pairs in one direction and over the orders in the other. The factor ``c_m`` (and on Reactant the solid
angle ``\Delta\Omega_j``) are applied to the coefficients together with the rotations ``e^{\pm im\bar{\lambda}_j}``,
elementwise.

### Four-point symmetry

The ring has a second symmetry. Half a ring further, at ``\lambda' + \pi``, the basis functions only change
their sign with the parity of the order,

```math
\cos(m(\lambda' + \pi)) = (-1)^m \cos(m\lambda'), \qquad \sin(m(\lambda' + \pi)) = (-1)^m \sin(m\lambda'),
```

so that the pair of points at ``\bar{\lambda}_j \pm (\lambda'_p + \pi)`` needs the cosines and sines of the pair at
``\bar{\lambda}_j \pm \lambda'_p``. If ``N_j`` is a multiple of four these are points of the ring too, and all its
points fall into ``N_j/4`` groups of four, the quads: two such pairs each, one opposite the other on the ring,

```math
\lambda_q = \bar{\lambda}_j + \lambda'_q, \quad \lambda_{N_j+1-q} = \bar{\lambda}_j - \lambda'_q, \quad
\lambda_{N_j/2+q} = \bar{\lambda}_j + \lambda'_q + \pi, \quad \lambda_{N_j/2+1-q} = \bar{\lambda}_j - \lambda'_q - \pi,
\qquad q = 1, \dots, \frac{N_j}{4}.
```

A ring of 8 points at 0˚, 45˚, ..., 315˚E has ``N_j/4 = 2`` quads of four points each: the points at 0˚, 315˚,
180˚ and 135˚E, and those at 45˚, 270˚, 225˚ and 90˚E. With the sums ``C_q`` and ``S_q`` from above split into
their even (``E``) and odd (``O``) orders, ``C_q = C^E_q + C^O_q`` and ``S_q = S^E_q + S^O_q``, the synthesis of a
quad is

```math
\begin{aligned}
f(\lambda_q) &= (C^E_q + C^O_q) + (S^E_q + S^O_q), & f(\lambda_{N_j+1-q}) &= (C^E_q + C^O_q) - (S^E_q + S^O_q), \\
f(\lambda_{N_j/2+q}) &= (C^E_q - C^O_q) + (S^E_q - S^O_q), & f(\lambda_{N_j/2+1-q}) &= (C^E_q - C^O_q) - (S^E_q - S^O_q),
\end{aligned}
```

and in the analysis the even orders only see the sum of the two pairs of a quad and the odd orders their
difference,

```math
\begin{aligned}
A_m &= \sum_{q=1}^{N_j/4} \left[ \left( f(\lambda_q) + f(\lambda_{N_j+1-q}) \right) + (-1)^m \left( f(\lambda_{N_j/2+q}) + f(\lambda_{N_j/2+1-q}) \right) \right] \cos(m\lambda'_q), \\
B_m &= \sum_{q=1}^{N_j/4} \left[ \left( f(\lambda_q) - f(\lambda_{N_j+1-q}) \right) + (-1)^m \left( f(\lambda_{N_j/2+q}) - f(\lambda_{N_j/2+1-q}) \right) \right] \sin(m\lambda'_q), \\
\hat{f}_m(\phi_j) &= e^{-im\bar{\lambda}_j} \left( A_m - i B_m \right).
\end{aligned}
```

The two matrices of ``N_j/2 \times (M_j + 1)`` elements become four of ``N_j/4 \times (M_j + 1)/2``, the
cosines and the sines for the even and for the odd orders,

```math
\left( \mathbf{D}_j^{+,P} \right)_{qm} = \cos(m\lambda'_q), \qquad
\left( \mathbf{D}_j^{-,P} \right)_{qm} = \sin(m\lambda'_q), \qquad
q = 1, \dots, N_j/4, \quad m \leq M_j \text{ even } (P = \mathrm{E}) \text{ or odd } (P = \mathrm{O}),
```

again half the elements and half the multiplications, with a few more additions before and after them. All
grids of [RingGrids](@ref) have a multiple of four points on every ring. With the vectors ``\mathbf{f}_j^1``,
``\mathbf{f}_j^2``, ``\mathbf{f}_j^3`` and ``\mathbf{f}_j^4`` of the points ``f(\lambda_q)``,
``f(\lambda_{N_j+1-q})``, ``f(\lambda_{N_j/2+q})`` and ``f(\lambda_{N_j/2+1-q})`` of all quads
``q = 1, \dots, N_j/4``, the sums and differences of their two pairs,
``\mathbf{u}_j^\pm = \mathbf{f}_j^1 \pm \mathbf{f}_j^2`` and ``\mathbf{v}_j^\pm = \mathbf{f}_j^3 \pm \mathbf{f}_j^4``,
and the coefficients rotated to the axis of symmetry, ``\tilde{f}_m = \hat{f}_m(\phi_j) \, e^{im\bar{\lambda}_j} = A_m - i B_m``,
of the even (``\tilde{\mathbf{f}}_j^\mathrm{E}``) and of the odd orders (``\tilde{\mathbf{f}}_j^\mathrm{O}``),
the analysis is

```math
\begin{aligned}
\mathrm{Re}\,\tilde{\mathbf{f}}_j^\mathrm{E} &= \left( \mathbf{D}_j^{+,\mathrm{E}} \right)^\mathrm{T} \left( \mathbf{u}_j^+ + \mathbf{v}_j^+ \right), &
\mathrm{Im}\,\tilde{\mathbf{f}}_j^\mathrm{E} &= -\left( \mathbf{D}_j^{-,\mathrm{E}} \right)^\mathrm{T} \left( \mathbf{u}_j^- + \mathbf{v}_j^- \right), \\
\mathrm{Re}\,\tilde{\mathbf{f}}_j^\mathrm{O} &= \left( \mathbf{D}_j^{+,\mathrm{O}} \right)^\mathrm{T} \left( \mathbf{u}_j^+ - \mathbf{v}_j^+ \right), &
\mathrm{Im}\,\tilde{\mathbf{f}}_j^\mathrm{O} &= -\left( \mathbf{D}_j^{-,\mathrm{O}} \right)^\mathrm{T} \left( \mathbf{u}_j^- - \mathbf{v}_j^- \right),
\end{aligned}
```

and the synthesis

```math
\begin{aligned}
\mathbf{c}_j^\mathrm{E} &= \mathbf{D}_j^{+,\mathrm{E}} \, \mathbf{C}_j^\mathrm{E} \, \mathrm{Re}\,\tilde{\mathbf{g}}_j^\mathrm{E}, &
\mathbf{s}_j^\mathrm{E} &= -\mathbf{D}_j^{-,\mathrm{E}} \, \mathbf{C}_j^\mathrm{E} \, \mathrm{Im}\,\tilde{\mathbf{g}}_j^\mathrm{E}, \\
\mathbf{c}_j^\mathrm{O} &= \mathbf{D}_j^{+,\mathrm{O}} \, \mathbf{C}_j^\mathrm{O} \, \mathrm{Re}\,\tilde{\mathbf{g}}_j^\mathrm{O}, &
\mathbf{s}_j^\mathrm{O} &= -\mathbf{D}_j^{-,\mathrm{O}} \, \mathbf{C}_j^\mathrm{O} \, \mathrm{Im}\,\tilde{\mathbf{g}}_j^\mathrm{O}, \\
\mathbf{f}_j^{1,2} &= \left( \mathbf{c}_j^\mathrm{E} + \mathbf{c}_j^\mathrm{O} \right) \pm \left( \mathbf{s}_j^\mathrm{E} + \mathbf{s}_j^\mathrm{O} \right), &
\mathbf{f}_j^{3,4} &= \left( \mathbf{c}_j^\mathrm{E} - \mathbf{c}_j^\mathrm{O} \right) \pm \left( \mathbf{s}_j^\mathrm{E} - \mathbf{s}_j^\mathrm{O} \right),
\end{aligned}
```

where ``\mathbf{C}_j^\mathrm{E}`` and ``\mathbf{C}_j^\mathrm{O}`` are the diagonal matrices of the factors ``c_m`` of
the even and of the odd orders, and ``\mathbf{c}_j^\mathrm{E,O}`` and ``\mathbf{s}_j^\mathrm{E,O}`` the vectors of
``C^{E,O}_q`` and ``S^{E,O}_q`` of all quads. The same four matrices ``\mathbf{D}_j`` are used in both directions.

### Bands of latitude rings

On a reduced grid the rings towards the poles are much shorter than those at the Equator, and a ring with
``N_j`` points only resolves the orders up to its Nyquist frequency,
``M_j = \min(m_\mathrm{max}, N_j / 2)`` (fewer if the `LegendreShortcut` keeps fewer, as only the orders the
Legendre transform uses are computed). The work the rings need and the work of the padded transform are

```math
\sum_j N_j \, (M_j + 1) \qquad \text{and} \qquad \sum_j N_\mathrm{max} \, (m_\mathrm{max} + 1).
```

On the octahedral Gaussian grid the first is about half of the second (44% at T256). Instead of padding
all rings to the longest one, the rings are therefore grouped into ``B`` bands (`dft_bands`) of consecutive
rings. Every band is only padded to its own longest ring and its own highest order, and is one batched matrix
multiplication per direction, batched over its rings and their four matrices ``\mathbf{D}_j``. On a full grid all rings have the same length and there is only one band. Its rings also
have the same matrix, which is then kept only once on GPUs, with the rings as further columns of the one
matrix multiplication (Reactant keeps a copy per ring).

### Usage and memory

All three are controlled by the keyword `dft_bands`, the largest number of bands: 1 uses the symmetries only,
0 is no DFT in bands (FFTs; on Reactant the padded DFT without the symmetry). The default depends on the
architecture (`SpeedyTransforms.default_dft_bands`), and where it is a DFT the number of bands grows with
the resolution (`SpeedyTransforms.DEFAULT_BANDS`):

| Architecture           | Default `dft_bands`                                 | Fourier transform                         |
| ---------------------- | --------------------------------------------------- | ----------------------------------------- |
| CPU                    | 0                                                   | FFTs (FFTW)                               |
| GPU with CUDA          | 1 up to T128, 4 up to T512, 16 up to T1024, 0 above | DFT with cuBLAS, above T1024 FFTs (cuFFT) |
| GPU with Metal         | as with CUDA                                        | DFT with MPSGraph, above T1024 FFTs       |
| GPU with AMDGPU        | 0                                                   | FFTs (rocFFT)                             |
| Reactant               | 1 up to T128, 4 up to T512, 16 above                | DFT with XLA                              |

```julia
using CUDA
using SpeedyWeather

spectral_grid = SpectralGrid(truncation = 256, nlayers = 8, architecture = SpeedyWeather.GPU())
spectral_transform = SpectralTransform(spectral_grid; dft_bands = 8)    # 0: FFTs
model = PrimitiveWetModel(spectral_grid; spectral_transform)
```

### The truncated DFT on GPUs

On a GPU (`SpeedyWeather.GPU()`) the DFT in bands replaces the FFTs of the latitude rings. A reduced grid
needs one FFT per ring and hemisphere, hundreds of small FFTs per transform, and their number sets the time
of the Fourier transform, not their size (also when they are replayed from a GPU graph, see
[GPU Graphs](@ref)). The DFT is instead one batched matrix multiplication per band of rings, by the BLAS
library of the backend (called through `NNlib.batched_mul!`, as for the
[Legendre transform in bands of orders](@ref legendre_bands)), with one kernel before it that forms the sums
and differences of the four points of every quad of all rings, and one after it that rotates the results
into the scratch memory of the Legendre transform. It computes what the FFTs compute, so the Legendre transform is
the same with either.

The kernels need scratch memory for the operands and results of the matrix multiplications, proportional to
the number of layers: 37 MB at T128, 102 MB at T256, 401 MB at T512 and 1.4 GB at T1024 for 73 layers (what a
`PrimitiveWetModel` with 8 layers transforms at once), next to the matrices of the table above. With the DFT
no batched FFT plans are made. A `PrimitiveWetModel` with 8 layers at T1024 then has 12.4 GB in use on the
device, with FFTs 11.9 GB.

By default the DFT is used on GPUs up to T1024 and FFTs above, where its matrices are many GB; pass
`dft_bands` to choose. The number of bands and that limit were measured with CUDA on an Nvidia H100. Metal
uses the same ones, not measured there yet. With AMDGPU the Fourier transform stays with FFTs by default:
the batched products of AMDGPU.jl (up to at least v2.13.1) are wrong for the bands beyond the first, so
pass `dft_bands > 1` there only with a version that has the fix (JuliaGPU/AMDGPU.jl#1270).

### Accuracy of the zonal mean

A matrix multiplication adds up the points of a ring for its zonal mean (the order ``m = 0``) in Float32,
for a field like temperature many terms of one sign. An FFT adds them in pairs. The matrix multiplication
of XLA on Reactant adds them one after the other, with 10 to 30 times the rounding error of an FFT, that of
cuBLAS has 1.4 to 2.2 times the error of an FFT (T64 to T512). That error is white in the degree ``l``,
larger than the true zonal-mean coefficients of a smooth field at high degrees, and enters the tendencies
anew at every time step: in the Jablonowski-Williamson baroclinic wave at T256 the zonal mean of the lowest
layer drifted from the CPU by an order of magnitude more with Reactant than on the other backends.

With `dft_shift = true` the transform from grid to spectral first subtracts a shift from all points of a
ring, a value close to them: the mean of the four points of its first quad (with Reactant's padded
transform, `dft_bands = 0`, its first point). A constant on a ring is only in its order ``m = 0``, as the
constant times the number of points, which is added back after the multiplication. So any shift cancels
exactly and the multiplications only add up small remainders. The zonal mean is then more accurate than
with an FFT (with cuBLAS 0.2 instead of 0.4 times the Float32 precision in the root mean square), and
for a field with a large mean so are the other orders. The transform from spectral to grid is unchanged.
The shift is the same on all architectures with a truncated DFT (it is unused with FFTs) and off by
default:

```julia
spectral_transform = SpectralTransform(spectral_grid; dft_shift = true)
```

### Precision of the matrix multiplications

On some devices XLA runs matrix multiplications in a reduced precision by default. On Nvidia GPUs that is
TF32, which rounds the operands of a Float32 multiplication to 11 significant bits. In the transform this
rounds the zonal mean of every latitude ring and the largest spectral coefficients, and leaves noise of the
size of that rounding in every grid point, also where a field is small, as the humidity in cold and dry
air. A `PrimitiveWetModel` with TF32 transforms has a different climate: 0.5 K (T128) to 3 K (T512) warmer,
with more water vapour, latitude bands in the precipitation and a lower surface pressure. The matrix
multiplications of the `SpectralTransform` are therefore in full precision by default, whatever the default
of the device is. TF32 is faster and can be chosen with

```julia
spectral_transform = SpectralTransform(spectral_grid; full_precision = false)
```

for applications that tolerate its errors, e.g. short simulations of the `BarotropicModel`. Other
matrix multiplications of a model are not affected by this keyword (the `MatrixSpectralTransform` among
them); their precision can be set with `Reactant.with_config(dot_general_precision = ...)` around the
compilation.

## Functions and type index

```@autodocs
Modules = [SpeedyWeather.SpeedyTransforms]
```
