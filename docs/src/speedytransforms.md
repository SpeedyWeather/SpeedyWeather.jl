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
a GPU, which is much slower there. So on a GPU create the transform for the largest number of layers that
a single call will transform:

```julia
spectral_transform = SpectralTransform(spectrum, grid; nlayers = 64)
```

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
dense matrix-matrix multiply. Mathematically the forward (grid → spectral) transform is
``\text{coeffs} = F \cdot \text{field}`` with a complex matrix ``F`` and the backward (spectral →
grid) transform ``\text{field} = \Re(B \cdot \text{coeffs})`` with a complex matrix ``B``. Both are
evaluated as a single real-valued matrix multiply with the real and imaginary parts stacked,

```math
\begin{pmatrix} \Re(\text{coeffs}) \\ \Im(\text{coeffs}) \end{pmatrix}
= \begin{pmatrix} \Re(F) \\ \Im(F) \end{pmatrix} \cdot \text{field},
\qquad
\text{field} = \begin{pmatrix} \Re(B) & -\Im(B) \end{pmatrix} \cdot
\begin{pmatrix} \Re(\text{coeffs}) \\ \Im(\text{coeffs}) \end{pmatrix}
```

so that `mul!` dispatches to BLAS (or cuBLAS/rocBLAS on GPU), which a complex × real product
would not. The stacked matrices are dense real matrices precomputed at construction
time by probing the existing `SpectralTransform` with unit vectors.

### When to use it

The `MatrixSpectralTransform` is worth considering when:

- **Working at low resolution.** The dense matrices scale as
  ``O(N_{\text{grid}} \times N_{\text{harmonics}})``, so at high resolutions they
  can require many GB of memory and become impractical.
- **The `SpectralTransform` has FFTs as its Fourier transform on a GPU** (`dft_bands = 0`). On a reduced
  grid these are one FFT per latitude ring, and at low resolution a single large matrix multiply (cuBLAS /
  rocBLAS / MPS) can be faster than many small FFTs: with CUDA it is up to T86 on an Nvidia H100, also
  when the FFTs are replayed from a GPU graph (see [GPU Graphs](@ref)).

The models use the `SpectralTransform` by default at every resolution and on every architecture
(`SpeedyWeather.WhichTransform`); pass a `MatrixSpectralTransform` as `spectral_transform` to use that
instead. On GPUs and on Reactant the Fourier transform of the `SpectralTransform` is a
[truncated discrete Fourier transform](@ref truncated_dft): on an Nvidia H100 with CUDA a time step of the
`PrimitiveWetModel` with 8 layers takes as long with it as with the matrix transform at T32 and T43 and
less from T64 on (0.84 instead of 1.00 ms at T64, 0.98 instead of 6.86 ms at T128). With AMDGPU and Metal
the matrix transform was not the faster one at low resolution in the benchmarks either, already against
the `SpectralTransform` with FFTs: within 4% of it up to T86 on an AMD GPU, and ahead only at T64 on an
Apple M3.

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

The forward matrix ``F`` is of size `(nharmonics × npoints)` and the backward matrices
``B_{\Re}, B_{\Im}`` are of size `(npoints × nharmonics)`, all in `NF`.
At T127 resolution on a `FullGaussianGrid` this amounts to several hundred MB,
compared to the Legendre polynomials of `SpectralTransform` which only store one latitude
ring at a time. The `show` output prints the total matrix memory:

```@example speedytransforms5
spectral_grid = SpectralGrid(truncation=64, nlayers=8)
MatrixSpectralTransform(spectral_grid)
```

## [Legendre transform in bands of orders](@id legendre_bands)

For one order ``m`` the Legendre transform is a matrix multiplication: the Legendre polynomials of that
order, a matrix (ring, degree), times the spectral coefficients (degree, layer) in the synthesis, or its
transpose times the Fourier coefficients of the rings (ring, layer) in the analysis, for even and odd
``l - m`` separately (the north-south symmetry, see [Synthesis](@ref synthesis)). The matrix is the same for
all layers. By default the `SpectralTransform` computes these sums in loops on the CPU, and on GPUs in a
kernel with one thread per ring, order and layer, which reads the polynomials again for every layer.

With the keyword `legendre_bands` the Legendre transform is instead a batched matrix multiplication,
batched over the orders and the parity, which reads the polynomials once for all layers. Padded to all
degrees and all rings half of these matrices would be zero, as an order ``m`` only has the degrees
``l \geq m``. And a ring with ``N_j`` points only has the orders up to ``N_j / 2`` (the linear Legendre
shortcut, the default of `LegendreShortcut`): on the octahedral Gaussian grid the highest orders only
exist on a third of the rings. The orders are therefore grouped into `legendre_bands` bands of consecutive
orders. A band only holds the degrees of its lowest order and the rings that have its lowest order, and is
one batched matrix multiplication per direction.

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
| GPU with AMDGPU        | as with CUDA, not measured there yet                   | rocBLAS                   |
| Reactant               | 1 up to T128, 4 up to T512, 16 above                   | XLA                       |

The bands, their matrices and the index maps between the coefficients and the matrices are the same on all
architectures (`SpeedyTransforms.LegendreBands`), only the way they are executed differs. On GPUs the
matrix multiplication is the batched one of the backend, called through `NNlib.batched_mul!`, with kernels
around it that sort the coefficients into the bands and combine the results to the northern and southern
rings. On Reactant the same matrices are used in array operations that XLA compiles, see
[Bands of orders in the Legendre transform](@ref). On the CPU the bands exist for testing; they have not
been evaluated for speed there.

On an Nvidia H100 a transform from spectral to grid and back of 73 layers (what a `PrimitiveWetModel` with 8
layers transforms at once) takes, with the kernels without bands and with the default number of bands (here
and below with FFTs as the Fourier transform, `dft_bands = 0`, which was the only one on GPUs when this was
measured):

| Truncation | Without bands | In bands | of that Legendre, without bands | of that Legendre, in bands |
| ---------- | ------------- | -------- | ------------------------------- | -------------------------- |
| T128       | 2.23 ms       | 2.14 ms  | 0.22 ms                         | 0.15 ms                    |
| T256       | 6.95 ms       | 5.56 ms  | 1.84 ms                         | 0.52 ms                    |
| T512       | 27.9 ms       | 15.1 ms  | 15.1 ms                         | 2.3 ms                     |
| T1024      | 149.8 ms      | 44.0 ms  | 116.3 ms                        | 10.6 ms                    |

The gain grows with the resolution and with the number of layers; for a single layer the bands are as fast
as the kernels. Below T128 the three kernel launches of the bands cost more than the one launch without
them (6% of the transform at T32), hence the default of no bands there. With the Legendre transform in
bands the FFTs are most of the transform (85% at T512), which is what the
[truncated DFT on GPUs](@ref "The truncated DFT on GPUs") changes.

A time step of the `PrimitiveWetModel` is shorter by 4% at T128, 13% at T256 and 32% at T512 with 8 layers,
and by 6%, 24% and 48% with 24 layers: 434 instead of 417 simulated years per day at T128, 89 instead of 78
at T256 and 17 instead of 11 at T512 with 8 layers, and 11 instead of 5.7 at T512 with 24 layers.

The matrices of the bands replace the Legendre polynomials (on GPUs two copies of them), so they need the
same memory with one band and less with more. The operands and results of the matrix multiplications are
additional scratch memory, proportional to the number of layers:

| Truncation | Polynomials without bands (GPU) | Matrices of the bands | Scratch memory of the bands, 73 layers |
| ---------- | ------------------------------- | --------------------- | -------------------------------------- |
| T128       | 6 MB                            | 6 MB (1 band)         | 24 MB                                  |
| T256       | 51 MB                           | 27 MB (4 bands)       | 68 MB                                  |
| T512       | 405 MB                          | 213 MB (4 bands)      | 271 MB                                 |
| T1024      | 3.2 GB                          | 1.4 GB (16 bands)     | 964 MB                                 |

## [Truncated discrete Fourier transform](@id truncated_dft)

The Fourier transform of the `SpectralTransform` does not have to be a fast Fourier transform. Only the
orders up to the spectral truncation are needed, so it can also be a truncated discrete Fourier transform
(DFT), a matrix multiplication. Two architectures use it:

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

Take one latitude ring, at the latitude ``\phi_j``, with ``N`` equally spaced points at the longitudes

```math
\lambda_i = \lambda_1 + \frac{2\pi (i-1)}{N}, \qquad i = 1, \dots, N.
```

In this section ``\lambda`` is the longitude and ``\phi`` the latitude. A field ``f(\lambda, \phi)`` has the
values ``f(\lambda_i, \phi_j)`` on the ring; as the latitude is the same for all points of a ring, we write
them as ``f(\lambda_i)``. (The [analysis](@ref analysis) and the [synthesis](@ref synthesis) write the
longitude as ``\phi`` and the latitude as ``\theta``, and use ``\lambda`` for the associated Legendre
polynomials ``\lambda_l^m``, which don't appear here.)
The Fourier transform of the analysis (the term in brackets there) turns the grid-point values
``f(\lambda_i)`` of the ring into Fourier coefficients ``\hat{f}_m`` of the orders ``m``,

```math
\hat{f}_m = \sum_{i=1}^{N} f(\lambda_i) \, e^{-im\lambda_i}, \qquad m = 0, \dots, m_{max},
```

and the one of the [synthesis](@ref synthesis) goes back,

```math
f(\lambda_i) = \sum_{m=0}^{m_{max}} (2 - \delta_{m0}) \left[ \Re(\hat{f}_m) \cos(m\lambda_i) - \Im(\hat{f}_m) \sin(m\lambda_i) \right].
```

Only the orders up to the spectral truncation ``m_{max}`` are needed, far fewer than the ``N/2`` orders an FFT
of the ring returns, hence a *truncated* DFT. A ring can't resolve orders above its Nyquist frequency
``m = N/2``; these are zero (and at ``m = N/2`` the factor ``2 - \delta_{m0}`` is 1). The quadrature weight of
the ring multiplies ``\hat{f}_m`` and is left out here.

Written with real numbers, the synthesis of one ring is a matrix of ``N`` rows and ``2(m_{max} + 1)`` columns
(cosines and sines) applied to the real and imaginary parts of the coefficients, and the analysis its
counterpart with rows and columns swapped. In the simplest layout (`dft_bands = 0`) all rings are
padded to the longest ring with ``N_{max}`` points and to all orders, so that the transform of all rings is
one batched matrix multiplication with a matrix of ``N_{max} \times 2(m_{max} + 1)`` elements per ring.
The default layout needs much smaller matrices, for three reasons that follow.

### East-west symmetry

``N`` equally spaced longitudes are
symmetric about any longitude halfway between two neighbouring points, i.e. for every point to the east of
that longitude there is one at the same distance to the west of it. The elements of the matrix above are
the basis functions ``\cos(m\lambda_i)`` and ``\sin(m\lambda_i)`` . With the longitude measured from such an axis,
``\mu = \lambda - c``, ``\cos(m\mu)`` has the same value at the two points of a pair and ``\sin(m\mu)`` the
opposite one, so that half of the matrix repeats the other half. Which of these axes is used does not
matter; we take the one halfway between the points ``N/2`` and ``N/2 + 1``,

```math
c = \lambda_1 + \frac{\pi (N-1)}{N}.
```

No point lies on such an axis (as would on one through a point), so that all points of a ring with an even
``N`` fall into ``N/2`` pairs: the points ``p`` and ``N + 1 - p`` are on either side of it,

```math
\lambda_p = c + \mu_p, \qquad \lambda_{N+1-p} = c - \mu_p, \qquad \mu_p = \frac{\pi (2p - N - 1)}{N},
\qquad p = 1, \dots, \frac{N}{2}.
```

Rotating the coefficients to that axis, ``\hat{g}_m = \hat{f}_m e^{imc}`` (an elementwise multiplication),
and using that the cosine is even and the sine is odd in ``\mu``, the synthesis of a pair becomes

```math
\begin{aligned}
f(\lambda_p) &= E_p + O_p, \qquad f(\lambda_{N+1-p}) = E_p - O_p, \\
E_p &= \sum_{m=0}^{m_{max}} (2 - \delta_{m0}) \cos(m\mu_p) \, \Re(\hat{g}_m), \\
O_p &= -\sum_{m=0}^{m_{max}} (2 - \delta_{m0}) \sin(m\mu_p) \, \Im(\hat{g}_m).
\end{aligned}
```

The even part ``E`` only needs the cosines and the real parts, the odd part ``O`` only the sines and the
imaginary parts. The analysis is the mirror image, with the sums and the differences of the two points of a pair,

```math
\begin{aligned}
A_m &= \sum_{p=1}^{N/2} \left[ f(\lambda_p) + f(\lambda_{N+1-p}) \right] \cos(m\mu_p), \\
B_m &= \sum_{p=1}^{N/2} \left[ f(\lambda_p) - f(\lambda_{N+1-p}) \right] \sin(m\mu_p), \\
\hat{f}_m &= e^{-imc} \left( A_m - i B_m \right).
\end{aligned}
```

So instead of one matrix of ``N \times 2(m_{max} + 1)`` elements there are two of ``N/2 \times (m_{max} + 1)``,
one of cosines and one of sines: half the elements and half the multiplications. This is the similar to  the north-south symmetry of the spherical harmonics in the Legendre transform, see
[Synthesis](@ref synthesis). It needs an even number of points on every ring, which the grids of
[RingGrids](@ref) have.

The analysis and the synthesis use the same two matrices ``\cos(m\mu_p)`` and ``\sin(m\mu_p)``, summed over
the pairs in one direction and over the orders in the other. The factor ``2 - \delta_{m0}`` and the
quadrature weight are applied to the coefficients together with the rotations ``e^{\pm imc}``, elementwise.

### Four-point symmetry

The ring has a second symmetry. Half a ring further, at ``\mu + \pi``, the basis functions only change
their sign with the parity of the order,

```math
\cos(m(\mu + \pi)) = (-1)^m \cos(m\mu), \qquad \sin(m(\mu + \pi)) = (-1)^m \sin(m\mu),
```

so that the pair of points at ``c \pm (\mu_p + \pi)`` needs the cosines and sines of the pair at
``c \pm \mu_p``. If ``N`` is a multiple of four these are points of the ring too, and all its points fall
into ``N/4`` groups of four, the quads: two such pairs each, one opposite the other on the ring,

```math
\lambda_q = c + \mu_q, \quad \lambda_{N+1-q} = c - \mu_q, \quad
\lambda_{N/2+q} = c + \mu_q + \pi, \quad \lambda_{N/2+1-q} = c - \mu_q - \pi, \qquad q = 1, \dots, \frac{N}{4}.
```

A ring of 8 points at 0˚, 45˚, ..., 315˚E has ``N/4 = 2`` quads of four points each: the points at 0˚, 315˚,
180˚ and 135˚E, and those at 45˚, 270˚, 225˚ and 90˚E. With the sums ``E_q`` and ``O_q`` from above split into their even and odd orders,
``E_q = E^0_q + E^1_q`` and ``O_q = O^0_q + O^1_q``, the synthesis of a quad is

```math
\begin{aligned}
f(\lambda_q) &= (E^0_q + E^1_q) + (O^0_q + O^1_q), & f(\lambda_{N+1-q}) &= (E^0_q + E^1_q) - (O^0_q + O^1_q), \\
f(\lambda_{N/2+q}) &= (E^0_q - E^1_q) + (O^0_q - O^1_q), & f(\lambda_{N/2+1-q}) &= (E^0_q - E^1_q) - (O^0_q - O^1_q),
\end{aligned}
```

and in the analysis the even orders only see the sum of the two pairs of a quad and the odd orders their
difference,

```math
\begin{aligned}
A_m &= \sum_{q=1}^{N/4} \left[ \left( f(\lambda_q) + f(\lambda_{N+1-q}) \right) + (-1)^m \left( f(\lambda_{N/2+q}) + f(\lambda_{N/2+1-q}) \right) \right] \cos(m\mu_q), \\
B_m &= \sum_{q=1}^{N/4} \left[ \left( f(\lambda_q) - f(\lambda_{N+1-q}) \right) + (-1)^m \left( f(\lambda_{N/2+q}) - f(\lambda_{N/2+1-q}) \right) \right] \sin(m\mu_q), \\
\hat{f}_m &= e^{-imc} \left( A_m - i B_m \right).
\end{aligned}
```

The two matrices of ``N/2 \times (m_{max} + 1)`` elements become four of ``N/4 \times (m_{max} + 1)/2``, the
cosines and the sines for the even and for the odd orders: again half the elements and half the
multiplications, with a few more additions before and after them. All grids of [RingGrids](@ref) have a
multiple of four points on every ring.

### Bands of latitude rings

On a reduced grid the rings towards the poles are much shorter than those at the Equator, and a ring with
``N_j`` points only resolves the orders up to its Nyquist frequency,
``M_j = \min(m_{max}, N_j / 2)`` (fewer if the `LegendreShortcut` keeps fewer, as only the orders the
Legendre transform uses are computed). The work the rings need and the work of the padded transform are

```math
\sum_j N_j \, (M_j + 1) \qquad \text{and} \qquad \sum_j N_{max} \, (m_{max} + 1).
```

On the octahedral Gaussian grid the first is about half of the second (44% at T256). Instead of padding
all rings to the longest one, the rings are therefore grouped into a few bands of consecutive rings. Every
band is only padded to its own longest ring and its own highest order, and is one batched matrix
multiplication. On a full grid all rings have the same length and there is only one band. Its rings also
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
| GPU with AMDGPU        | as with CUDA                                        | DFT with rocBLAS, above T1024 FFTs        |
| Reactant               | 1 up to T128, 4 up to T512, 16 above                | DFT with XLA                              |

```julia
using CUDA
using SpeedyWeather

spectral_grid = SpectralGrid(truncation = 256, nlayers = 8, architecture = SpeedyWeather.GPU())
spectral_transform = SpectralTransform(spectral_grid; dft_bands = 8)    # 0: FFTs
model = PrimitiveWetModel(spectral_grid; spectral_transform)
```

The results are the same sums in another order, so they only differ in rounding. The bands and their
matrices are the same on all architectures (`SpeedyTransforms.FourierBands`), only the way they are
executed differs. The matrices need the following memory in Float32 on the default
`OctahedralGaussianGrid`. The padded transform has one matrix for each direction. In bands both directions
use the same matrix.

| Truncation | Padded (`dft_bands = 0`, Reactant) | Symmetries (`dft_bands = 1`) | 4 bands | 8 bands | 16 bands | No padding |
| ---------- | ---------------------------------- | ---------------------------- | ------- | ------- | -------- | ---------- |
| T128       | 79 MB                              | 10 MB                        | 6 MB    | 5 MB    | 5 MB     | 5 MB       |
| T256       | 617 MB                             | 77 MB                        | 44 MB   | 39 MB   | 36 MB    | 34 MB      |
| T512       | 4.9 GB                             | 610 MB                       | 342 MB  | 303 MB  | 283 MB   | 265 MB     |
| T1024      | 38.9 GB                            | 4.9 GB                       | 2.7 GB  | 2.4 GB  | 2.2 GB   | 2.1 GB     |
| T2048      | 310 GB                             | 38.8 GB                      | 21.6 GB | 19.0 GB | 17.8 GB  | 16.6 GB    |

Every band is a few more operations per transform. At T128 and below these cost more than the smaller
matrices save, hence the default of one band there; the higher the resolution the more bands pay. More
bands approach the memory of the matrices without any padding (last column) but can't go below it, and
that memory grows with the cube of the truncation, 8 times per doubling. As there are no FFTs on Reactant
to fall back to, the matrices of the DFT limit the resolution that fits on a device there: they need 2.2 GB
at T1024 and 18 GB at T2048.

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
and AMDGPU use the same ones, not measured there yet.

On an Nvidia H100 a time step of the `PrimitiveWetModel` takes, with FFTs in CUDA graphs
(`dft_bands = 0`) and with the DFT in the default number of bands:

| Truncation | FFTs, 8 layers | DFT, 8 layers | FFTs, 24 layers | DFT, 24 layers |
| ---------- | -------------- | ------------- | --------------- | -------------- |
| T32        | 0.95 ms        | 0.89 ms       | 1.22 ms         | 0.89 ms        |
| T64        | 1.75 ms        | 0.84 ms       | 2.23 ms         | 0.97 ms        |
| T128       | 3.77 ms        | 0.98 ms       | 4.93 ms         | 1.93 ms        |
| T256       | 9.10 ms        | 2.33 ms       | 12.6 ms         | 5.23 ms        |
| T512       | 24.2 ms        | 8.50 ms       | 37.1 ms         | 20.6 ms        |
| T1024      | 68.0 ms        | 36.5 ms       |                 |                |

With 8 layers that is 3913 instead of 1882 simulated years per day at T64, 1675 instead of 436 at T128, 352
instead of 90 at T256, 48 instead of 17 at T512 and 5.6 instead of 3.0 at T1024. The gain is largest where the
FFTs are most of a time step. It shrinks with more layers and at high resolution: the matrix multiplications
grow with both, the time of the FFTs hardly with the layers.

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

### Bands of orders in the Legendre transform

On Reactant the Legendre transform is always using the [banded Legendere transform](@ref legendre_bands). Configure both together with:

```julia
spectral_transform = SpectralTransform(spectral_grid; dft_bands = 4, legendre_bands = 4)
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

### Performance

How much the layouts save depends on the precision: in TF32 a matrix multiplication is limited by reading
its matrix, in full precision by the arithmetic that the bands save. A transform from spectral to grid and
back of 73 layers on an Nvidia H100, in the padded layouts (`dft_bands = 0, legendre_bands = 0`) and in
bands, with TF32 and in full precision:

| Truncation | Padded, TF32 | Padded, full precision | Bands, TF32   | Bands, full precision |
| ---------- | ------------ | ---------------------- | ------------- | --------------------- |
| T128       | 0.23 ms      | 0.34 ms                | 0.18 ms       | 0.28 ms               |
| T256       | 1.18 ms      | 2.04 ms                | 0.82 ms       | 1.22 ms               |
| T512       | 7.4 ms       | 14.4 ms                | 3.8 ms        | 6.4 ms                |

(one band each at T128, four each at T256 and T512, the defaults). At T1024 the transform in bands and in
full precision takes 41.6 ms with four bands each, 38.3 ms with eight and 36.5 ms with sixteen (the
default). In the time step of a model the gain is smaller.
The matrices don't change in the time loop, so XLA rearranges them once before the loop and only the
smaller matrices of the bands save time. For the `PrimitiveWetModel` a time step in full precision with
bands takes 0.78 ms at T128 with 8 layers, 2.43 ms at T256 with 8 layers and 36.5 ms at T512 with 24
layers. That is 5%, 20% and 30% less than in full precision with the padded layouts, and 12%, 7% and 4%
more than with TF32 in the padded layouts (the default before the bands). At T1024 with 8 layers a time
step takes 62.8 ms with four bands of each, 59.0 ms with eight and 55.4 ms with sixteen, the default there.

## Functions and type index

```@autodocs
Modules = [SpeedyWeather.SpeedyTransforms]
```
