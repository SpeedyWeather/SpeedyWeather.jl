module SpeedyTransformsReactantExt

using Reactant
using Reactant: Ops, TracedUtils
using SpeedyTransforms: TYPEDSIGNATURES

using SpeedyTransforms
using SpeedyTransforms.RingGrids
using SpeedyTransforms.LowerTriangularArrays
import SpeedyWeatherInternals.Architectures: ReactantDevice, CPU, on_architecture, nonparametric_type
import SpeedyWeatherInternals.Utils: @maybe_jit

import SpeedyTransforms: SpectralTransform, ScratchMemory, plan_FFTs, dense_legendre_polynomials,
    dense_fourier_matrices, fourier_band_matrices, _transform_grid!, _transform_spec!
import SpeedyTransforms: dense_position, dense_lhalf, band_indices     # layouts shared with the other architectures
import SpeedyTransforms: KernelOP, _divergence!, _UV_from_vor!, _UV_from_vordiv!, _∇!     # spectral gradients

# Note this code is only used for Reactant. Reactant XLA compiliation includes a lot of optimisations 
# that e.g. eliminate allocations (and in this case here for example the need for explicit scratch 
# memory). 

# =====================================================================================
# SPECTRAL TRANSFORM WITH REACTANT
#
# XLA compiles the whole transform (or the whole time step), so instead of many small operations
# (FFTW/cuFFT plans per ring and layer batch, Legendre loops or kernels with data-dependent loop
# bounds) the transform is written as few large array operations, a bit similar to the CUDA/HIP
# graphs. Fourier and Legendre transform are one traced function that passes their intermediate as a
# value (XLA allocates it and chooses its layout) instead of through scratch memory, and real throughout
# (real and imaginary parts as a dimension of their own) until the packed spectral coefficients:
#
#   grid → spectral: Fourier → (ring, order, real/imaginary, north/south, K) → Legendre → coefficients
#   spectral → grid: coefficients → Legendre → (order, ring, real/imaginary, north/south, K) → Fourier
#
# (the two layouts differ as `dot_general` puts the batch dimension of its result first).
#
#  - Fourier: a truncated DFT, batched matrix multiplies (only the orders m = 0..mmax-1 of a ring are
#    needed, far fewer than an FFT returns). No FFTs: on a reduced grid they would be one per latitude,
#    which XLA can't record into its CUDA graphs and compiles for a long time at high resolution. Forward
#    the orders m = 0..mmax-1 of every ring times the ring's solid angle (quadrature weight) and rotated
#    back by its longitude offset, inverse rotated by the longitude offset first, two ways (`dft_bands` of
#    the `SpectralTransform`) with the same interface:
#    - in bands of rings with the east-west symmetry of the rings (`dft_bands > 0`, the default), see
#      "FOURIER AS TRUNCATED DFT IN BANDS OF LATITUDE RINGS";
#    - one per direction over all rings zero-padded to the longest (`dft_bands = 0`, for grids with an odd
#      number of longitudes on a ring), see "FOURIER AS TRUNCATED DFT".
#    With `dft_shift` of the `SpectralTransform` both subtract a per-ring shift from the grid points before
#    the product and add it back to the zonal mean (m = 0): the product accumulates the ring sums sequentially
#    in Float32, with 10-30 times the rounding error of an FFT's pairwise butterflies, which drifts the zonal
#    mean of a model; shifted, it only accumulates small residuals, and any per-ring shift cancels exactly
#    (see docs/dev/2026-12/2026-12-04-reactant-zonal-difference.md).
#  - Legendre: `dot_general`s batched over the parity (even or odd degree l-m, which gives the
#    north/south symmetry) and the order m, two ways (`legendre_bands` of the `SpectralTransform`):
#    - in bands of orders (`legendre_bands > 0`, the default), one per band and direction, see "LEGENDRE
#      IN BANDS OF ORDERS";
#    - one per direction (`legendre_bands = 0`): the coefficients of order m (degrees l = m..lmax,
#      packed lower-triangular) are shifted to start at the first row and zero-padded into a dense
#      (parity, order, degree) array, the layout of the forward transform's `dot_general` result; the
#      polynomials are precomputed in the same layout with the Legendre shortcut applied as zeros, see
#      `dense_indices` and `dense_legendre_polynomials`.
#
# Everything here is traced: outside of compilation (e.g. for initial conditions) the transform is
# compiled on the fly with `@maybe_jit`. 
#
# LAYOUT OF THE MATRICES. XLA wants the batch dimensions of the operands of a batched matrix multiply as
# their last (Julia order). With them first it transposes the operand in the kernel of the product, which
# makes a transform compiled on its own about twice as slow. In a compiled time loop the matrices are
# constant, XLA transposes them once before the loop and only the second copy in memory remains as cost.
# The matrices of the bands have their batch dimensions last, those of the dense Legendre layout first.
# 
# See also Gelbrecht et al 2027 for a manuscript on the transforms.
# =====================================================================================

const ReactantSpectralTransform = SpectralTransform{NF, <:ReactantDevice} where {NF}

# No FFT plans on Reactant, the Fourier transform is a truncated DFT
plan_FFTs(
    ::ReactantDevice, planned_K::AbstractVector{<:Integer}, ::Type, grid::AbstractGrid, nlayers::Integer,
    scratch_memory_north::AbstractArray, rings, nlons::Vector{<:Int},
) = (nothing, nothing, nothing, nothing)

# DENSE LAYOUT, see the comment above: `dense_position` and `dense_lhalf` of legendre_bands.jl split the
# degrees of an order by parity

"""$(TYPEDSIGNATURES)
Index maps between the packed lower-triangular coefficients (lm) and the dense (parity, order,
degree) layout, both as linear indices: `lm_of_dense` (length 2mmax*lhalf, `nharmonics + 1` for the
zero padding) and `rows_of_lm` (length nharmonics). Julia arrays, constants in the traced program."""
function dense_indices(spectrum::AbstractSpectrum)
    (; lmax, mmax) = spectrum
    nharmonics = LowerTriangularArrays.nonzeros(spectrum)
    lm_of_dense = fill(nharmonics + 1, 2, mmax, dense_lhalf(lmax))
    rows_of_lm = zeros(Int, nharmonics)
    dense = LinearIndices(lm_of_dense)
    lm = 0
    for m in 1:mmax, l in m:lmax
        lm += 1
        p, i = dense_position(l, m)
        lm_of_dense[p, m, i] = lm
        rows_of_lm[lm] = dense[p, m, i]
    end
    return vec(lm_of_dense), rows_of_lm
end

"""$(TYPEDSIGNATURES)
Legendre polynomials in the dense (parity, order, degree, latitude ring) layout, flattened, zero
outside the lower triangle and where the Legendre shortcut `mmax_truncation` skips an order."""
function dense_legendre_polynomials(
        architecture::ReactantDevice,
        legendre_polynomials::LowerTriangularArray,
        mmax_truncation::AbstractVector{<:Integer},
    )
    (; spectrum) = legendre_polynomials
    (; lmax, mmax) = spectrum                                   # 1-based
    polynomials = on_architecture(CPU(), legendre_polynomials.data)    # (lm, j)
    nlat_half = size(polynomials, 2)
    _, rows_of_lm = dense_indices(spectrum)
    P = zeros(eltype(polynomials), 2, mmax, dense_lhalf(lmax), nlat_half)
    reshape(P, :, nlat_half)[rows_of_lm, :] = polynomials
    for j in 1:nlat_half                    # Legendre shortcut: orders m > mmax_truncation[j] (0-based) of ring j
        P[:, (mmax_truncation[j] + 2):mmax, :, j] .= 0
    end
    return on_architecture(architecture, vec(P))
end

materialize(x) = TracedUtils.materialize_traced_array(x)

# Batched matrix product `Ops.dot_general` of a matrix of the transform `S` with `data`, in the highest
# precision with `S.full_precision`, otherwise in the default precision of `Reactant.with_config` (TF32 on
# Nvidia GPUs if not set, which rounds the operands to 11 significant bits and changes the climate of a model)
function dot_product(matrix, data, S::SpectralTransform; dimensions...)
    S.full_precision || return Ops.dot_general(materialize(matrix), materialize(data); dimensions...)
    return Ops.dot_general(materialize(matrix), materialize(data); precision_config = Reactant.PrecisionConfig.HIGHEST, dimensions...)
end

# `a` and `b` of the same size stacked along a new dimension `dims` (of size 2), e.g. the real and
# imaginary parts, the northern and southern rings
stack_pair(a, b, dims::Integer) = cat(insert_dimension(a, dims), insert_dimension(b, dims); dims)
insert_dimension(a, dims::Integer) = reshape(a, size(a)[1:(dims - 1)]..., 1, size(a)[dims:end]...)

# Fields and coefficients as (points or harmonics, columns) matrices: single-layer data are vectors
# (indexing them as matrices falls back to scalar indexing), views are materialized
as_matrix(data) = reshape(materialize(data), size(data, 1), :)

# write the (n, columns) matrix `result` into `data` of any shape (done so we cover 2d, 3d and 4d 
# arrays together)
write_matrix!(data, result) = (data .= reshape(result, size(data)); nothing)

# =====================================================================================
# TRANSFORM: compile on the fly outside of compilation, Fourier and Legendre transform together
# =====================================================================================

function _transform_grid!(                  # SPECTRAL TO GRID
        field::AbstractField, coeffs::LowerTriangularArray,
        scratch_memory::ScratchMemory,      # unused, the transform needs no scratch memory on Reactant
        S::ReactantSpectralTransform, unscale_coslat::Bool,
    )
    @maybe_jit S.architecture _transform_reactant!(field, coeffs, S, unscale_coslat)
    return field
end

function _transform_spec!(                  # GRID TO SPECTRAL
        coeffs::LowerTriangularArray, field::AbstractField,
        scratch_memory::ScratchMemory,      # unused, the transform needs no scratch memory on Reactant
        S::ReactantSpectralTransform,
    )
    @maybe_jit S.architecture _transform_reactant!(coeffs, field, S)
    return coeffs
end

"""$(TYPEDSIGNATURES)
Spectral transform (spectral to grid) on Reactant: inverse Legendre transform (in bands of orders with
`S.legendre_bands`), then the inverse Fourier transform as truncated DFT (in bands of rings with
`S.dft_bands`), see the comment at the top."""
function _transform_reactant!(              # SPECTRAL TO GRID
        field::AbstractField, coeffs::LowerTriangularArray, S::ReactantSpectralTransform, unscale_coslat::Bool,
    )
    @boundscheck SpeedyTransforms.ismatching(S, field) || throw(DimensionMismatch(S, field))
    @boundscheck SpeedyTransforms.ismatching(S, coeffs) || throw(DimensionMismatch(S, coeffs))
    NF = Reactant.unwrapped_eltype(eltype(field))      # Float32 for a traced field of TracedRNumber{Float32}
    @assert NF == eltype(S) "Number format of grid $NF and SpectralTransform $(eltype(S)) need to match."

    data = as_matrix(coeffs.data)
    spectra = isnothing(S.legendre_bands) ? legendre_inverse(data, S, unscale_coslat) : bands_legendre_inverse(data, S, unscale_coslat)
    grid_points = isnothing(S.dft_bands) ? dft_fourier_inverse(spectra, S) : bands_fourier_inverse(spectra, S)
    write_matrix!(field.data, grid_points)
    return field
end

"""$(TYPEDSIGNATURES)
Spectral transform (grid to spectral) on Reactant: Fourier transform as truncated DFT (in bands of rings
with `S.dft_bands`), then the Legendre transform (in bands of orders with `S.legendre_bands`), see the
comment at the top."""
function _transform_reactant!(              # GRID TO SPECTRAL
        coeffs::LowerTriangularArray, field::AbstractField, S::ReactantSpectralTransform,
    )
    @boundscheck SpeedyTransforms.ismatching(S, field) || throw(DimensionMismatch(S, field))
    @boundscheck SpeedyTransforms.ismatching(S, coeffs) || throw(DimensionMismatch(S, coeffs))
    NF = Reactant.unwrapped_eltype(eltype(field))
    @assert NF == eltype(S) "Number format of grid $NF and SpectralTransform $(eltype(S)) need to match."

    data = as_matrix(field.data)
    spectra = isnothing(S.dft_bands) ? dft_fourier_forward(data, S) : bands_fourier_forward(data, S)
    coefficients = isnothing(S.legendre_bands) ? legendre_forward(spectra, S) : bands_legendre_forward(spectra, S)
    write_matrix!(coeffs.data, coefficients)
    return coeffs
end

# =====================================================================================
# LEGENDRE
# =====================================================================================

# simple versions without bands

"""$(TYPEDSIGNATURES)
Forward Legendre transform from the weighted and rotated Fourier coefficients `spectra` (nlat_half,
mmax, real/imaginary, north/south, K) of `dft_fourier_forward` to the packed
spectral coefficients (nharmonics, K): one matrix multiply batched over parity and order with the real
and imaginary parts as a free dimension."""
function legendre_forward(spectra, S::ReactantSpectralTransform)
    (; spectrum) = S
    (; lmax, mmax) = spectrum
    (; nlat_half) = S.grid
    lhalf = dense_lhalf(lmax)
    K = size(spectra, 5)

    north = spectra[:, :, :, 1, :]          # (nlat_half, mmax, real/imaginary, K)
    south = spectra[:, :, :, 2, :]
    symmetric = stack_pair(north .+ south, north .- south, 1)  # (parity: even/odd, ring, order, real/imaginary, K)
    polynomials = reshape(S.legendre_polynomials_dense, 2, mmax, lhalf, nlat_half)

    # P[p, m, i, j] * symmetric[p, j, m, c, k] summed over the rings j -> [p, m, i, c, k]
    sums = dot_product(polynomials, symmetric, S; batching_dimensions = ([1, 2], [1, 3]), contracting_dimensions = ([4], [2]))
    _, rows_of_lm = dense_indices(spectrum)
    parts = reshape(sums, 2 * mmax * lhalf, 2, K)[rows_of_lm, :, :]
    return complex.(parts[:, 1, :], parts[:, 2, :])
end

"""$(TYPEDSIGNATURES)
Inverse Legendre transform from the packed spectral coefficients `data` (nharmonics, K) to the real
and imaginary parts of the Fourier coefficients of all rings (mmax, nlat_half, real/imaginary,
north/south, K), unscaled by the cosine of latitude with `unscale_coslat`, not yet rotated by the
longitude offsets (that's part of the inverse Fourier transform): one matrix multiply batched over
parity and order with the real and imaginary parts as a free dimension."""
function legendre_inverse(data, S::ReactantSpectralTransform, unscale_coslat::Bool)
    (; spectrum, coslat⁻¹) = S
    (; lmax, mmax) = spectrum
    (; nlat_half) = S.grid
    lhalf = dense_lhalf(lmax)
    K = size(data, 2)

    # coefficients into the dense (parity, order, degree, real/imaginary, K) layout, zero-padded
    lm_of_dense, _ = dense_indices(spectrum)
    parts = stack_pair(real.(data), imag.(data), 2)                 # (nharmonics, real/imaginary, K)
    padded = cat(parts, zeros(eltype(parts), 1, 2, K); dims = 1)
    coeffs = reshape(padded[lm_of_dense, :, :], 2, mmax, lhalf, 2, K)
    polynomials = reshape(S.legendre_polynomials_dense, 2, mmax, lhalf, nlat_half)

    # P[p, m, i, j] * coeffs[p, m, i, c, k] summed over the degree i -> [p, m, j, c, k]
    sums = dot_product(polynomials, coeffs, S; batching_dimensions = ([1, 2], [1, 2]), contracting_dimensions = ([3], [3]))
    even = sums[1, :, :, :, :]              # (mmax, nlat_half, real/imaginary, K)
    odd = sums[2, :, :, :, :]
    north = even .+ odd                     # north = even + odd, south = even - odd
    south = even .- odd
    if unscale_coslat
        coslat⁻¹_north = reshape(coslat⁻¹[1:nlat_half], 1, nlat_half, 1, 1)
        north = north .* coslat⁻¹_north
        south = south .* coslat⁻¹_north
    end
    return stack_pair(north, south, 4)      # (mmax, nlat_half, real/imaginary, north/south, K)
end

# =====================================================================================
# LEGENDRE IN BANDS OF ORDERS (legendre_bands > 0)
#
# The dense layout above pads every order to all degrees and all rings. In `legendre_bands` bands of
# consecutive orders, each with only the degrees l >= its lowest order and the rings that have its lowest
# order, the transform is one batched matrix multiply per band and direction, see the comment at the top of
# `src/legendre_bands.jl`. The bands, their matrices P (ring, degree, order, parity) and the index maps
# (`S.legendre_bands`, `band_indices`) are built there for all architectures; here they are used in traced
# array operations:
#
#   spectral → grid: P * coefficients (degree, order, parity, real/imaginary, K), summed over the degrees
#   grid → spectral: P * rings (ring, order, parity, real/imaginary, K), summed over the rings
#
# (a copy with ring and degree swapped for the second is 5 % faster in that product, not worth the memory).
# The batch dimensions of the matrices (order, parity) are their last, see LAYOUT OF THE MATRICES in the
# comment at the top. One band is the dense layout with the batch dimensions last. Every band more is three
# kernels more per time step of a model, which costs more than its smaller matrices save at low resolution,
# see `default_legendre_bands`. See also SpeedyTransforms documentation + Gelbrecht et al, 2027 preprint for 
# antoher explanation of the banded transforms.
# =====================================================================================

"""$(TYPEDSIGNATURES)
Inverse Legendre transform in bands of orders (see the comment above), the interface of `legendre_inverse`:
from the packed spectral coefficients `data` (nharmonics, K) to the real and imaginary parts of the Fourier
coefficients of all rings (mmax, nlat_half, real/imaginary, north/south, K), unscaled by the cosine of
latitude with `unscale_coslat`."""
function bands_legendre_inverse(data, S::ReactantSpectralTransform, unscale_coslat::Bool)
    (; spectrum, coslat⁻¹) = S
    (; bands, polynomials) = S.legendre_bands
    (; nlat_half) = S.grid
    K = size(data, 2)
    parts = stack_pair(real.(data), imag.(data), 2)                 # (nharmonics, real/imaginary, K)
    padded = cat(parts, zeros(eltype(parts), 1, 2, K); dims = 1)    # zero row for the padding

    spectra = map(enumerate(bands)) do (b, band)
        N_orders, nrings = length(band.orders), length(band.rings)
        lm_of_dense, _ = band_indices(spectrum, band)
        coeffs = reshape(padded[lm_of_dense, :, :], band.ndegrees, N_orders, 2, 2, K)
        matrix = reshape(polynomials[b], nrings, band.ndegrees, N_orders, 2)
        # P[j, i, m, p] * coeffs[i, m, p, c, k] summed over the degrees i -> [m, p, j, c, k]
        sums = dot_product(matrix, coeffs, S; batching_dimensions = ([3, 4], [2, 3]), contracting_dimensions = ([2], [1]))
        even, odd = sums[:, 1, :, :, :], sums[:, 2, :, :, :]        # (orders, rings, real/imaginary, K)
        north, south = even .+ odd, even .- odd
        if unscale_coslat
            coslat⁻¹_north = reshape(coslat⁻¹[band.rings], 1, nrings, 1, 1)
            north, south = north .* coslat⁻¹_north, south .* coslat⁻¹_north
        end
        rings = stack_pair(north, south, 4)                         # (orders, rings, real/imaginary, north/south, K)
        # zeros for the rings towards the pole that don't have the orders of the band
        nrings == nlat_half ? rings : cat(zeros(eltype(rings), N_orders, nlat_half - nrings, 2, 2, K), rings; dims = 2)
    end
    return length(spectra) == 1 ? only(spectra) : cat(spectra...; dims = 1)
end

"""$(TYPEDSIGNATURES)
Forward Legendre transform in bands of orders (see the comment above), the interface of `legendre_forward`:
from the weighted and rotated Fourier coefficients `spectra` (nlat_half, mmax, real/imaginary, north/south,
K) of the Fourier transform to the packed spectral coefficients (nharmonics, K)."""
function bands_legendre_forward(spectra, S::ReactantSpectralTransform)
    (; bands, polynomials) = S.legendre_bands
    sums = map(enumerate(bands)) do (b, band)
        N_orders, nrings = length(band.orders), length(band.rings)
        north = spectra[band.rings, band.orders, :, 1, :]           # (rings, orders, real/imaginary, K)
        south = spectra[band.rings, band.orders, :, 2, :]
        symmetric = stack_pair(north .+ south, north .- south, 3)   # (rings, orders, parity, real/imaginary, K)
        matrix = reshape(polynomials[b], nrings, band.ndegrees, N_orders, 2)
        # P[j, i, m, p] * symmetric[j, m, p, c, k] summed over the rings j -> [m, p, i, c, k]
        product = dot_product(matrix, symmetric, S; batching_dimensions = ([3, 4], [2, 3]), contracting_dimensions = ([1], [1]))
        # (order, parity, degree) flattened into rows, order fastest: the order in which `rows_of_lm` of
        # `band_indices` counts the rows of a band
        reshape(product, N_orders * 2 * band.ndegrees, 2, size(product, 5))    # (rows, real/imaginary, K)
    end
    # one gather of the packed coefficients from the results of all bands, one after the other: with a gather
    # per band XLA writes the coefficients of every variable of a model with a kernel of its own (the same for
    # the operands of the products doesn't help, XLA splits one gather for all bands into one per band again)

    # first row (0-based) of each band's block in the results of all bands stacked along the rows
    offsets = cumsum([0; [length(band.orders) * 2 * band.ndegrees for band in bands[1:(end - 1)]]])

    # rows_of_lm[lm] = the row (index into the first dimension) of `dense` that holds harmonic lm; padding rows are never indexed
    rows_of_lm = reduce(vcat, [band_indices(S.spectrum, band)[2] .+ offset for (band, offset) in zip(bands, offsets)])
    dense = length(sums) == 1 ? only(sums) : cat(sums...; dims = 1)     # (rows of all bands, real/imaginary, K)
    parts = dense[rows_of_lm, :, :]                                     # (nharmonics, real/imaginary, K)
    return complex.(parts[:, 1, :], parts[:, 2, :])                     # (nharmonics, K), packed lower-triangular
end

"""$(TYPEDSIGNATURES)
Solid angle (quadrature weight) of every latitude ring rounded to the number format of the transform, as the
matrices of the truncated DFT have it: the m = 0 cosine row of a ring is its weight for every point. Host
constants for the add-back of the zonal-mean shift (`S.dft_shift`), computed from the grid when the transform
is traced (`S.solid_angles` is a device array then)."""
function dft_shift_weights(S::ReactantSpectralTransform)
    (; nlat_half) = S.grid
    return eltype(S).(RingGrids.get_solid_angles(nonparametric_type(S.grid), nlat_half))
end

# =====================================================================================
# FOURIER AS TRUNCATED DFT (dft_bands = 0)
#
# Only the first mmax of a ring's nlon/2 + 1 Fourier frequencies are used, so the Fourier transform of a
# ring is a truncated DFT, a small dense matrix. With all rings zero-padded to the longest one, the
# Fourier transform of all rings is one matrix multiply per direction, batched over the latitude rings,
# which XLA keeps in its CUDA graph. The quadrature weights and the longitude offsets are folded into the
# matrices:
#
#   grid → spectral: gather the rings (nlon_max, nlat_half, north/south, K) → DFT → (ring, order,
#       real/imaginary, north/south, K)
#   spectral → grid: (order, ring, real/imaginary, north/south, K) → inverse DFT → (ring, longitude,
#       north/south, K) → gather the grid points
#
# The index tables of the gathers are Julia arrays, constants in the traced program. See also
#  SpeedyTransforms documentation + Gelbrecht et al, 2027 preprint for 
# antoher explanation of the banded transforms.
# =====================================================================================

"""$(TYPEDSIGNATURES)
Forward and inverse matrices of the Fourier transform coefficent for truncated DFT, in Float64 on the host, for
rings with `nlons` longitudes (northern hemisphere, a southern ring has the matrices of its northern
counterpart), their longitude offsets `lon_offsets` (mmax, nlat_half), solid angles `solid_angles` and
the orders m = 0..mmax-1.
- `forward` (2mmax, nlon_max, nlat_half) maps the grid points of a ring (zero-padded to `nlon_max`) to the
  real (rows 1:mmax) and imaginary parts (rows mmax+1:2mmax) of its Fourier coefficients as `rfft` does,
  times the ring's solid angle and rotated back by its longitude offset. Orders beyond the ring's Nyquist
  frequency are zero.
- `inverse` (nlon_max, 2mmax, nlat_half) maps the real (columns 1:mmax) and imaginary parts (columns
  mmax+1:2mmax) of the coefficients, first rotated by the longitude offset, to the grid points of a ring
  as `brfft` does: factor 2 for 0 < m < nlon/2 (the other half of the spectrum), the imaginary part of
  m = 0 and of the Nyquist frequency (after the rotation) ignored, zero beyond the ring.
The phases `exp(±2πi m (i-1) / nlon)` are computed with the argument reduced exactly in integers."""
function fourier_matrices(
        nlons::AbstractVector{<:Integer},
        lon_offsets::AbstractMatrix,
        solid_angles::AbstractVector,
        mmax::Integer,
    )
    nlat_half = length(nlons)
    nlon_max = maximum(nlons)
    forward = zeros(Float64, 2mmax, nlon_max, nlat_half)
    inverse = zeros(Float64, nlon_max, 2mmax, nlat_half)
    for (j, nlon) in enumerate(nlons)
        for m in 0:min(mmax - 1, nlon ÷ 2)          # orders up to the ring's Nyquist frequency
            offset = ComplexF64(lon_offsets[m + 1, j])
            weight = Float64(solid_angles[j]) * conj(offset)
            factor = (m == 0 || 2m == nlon) ? 1 : 2 # brfft: the other half of the spectrum by symmetry
            for i in 1:nlon
                phase = cispi(2 * mod(m * (i - 1), nlon) / nlon)    # exp(2πi m (i-1) / nlon)
                f = weight * conj(phase)
                forward[m + 1, i, j] = real(f)
                forward[mmax + m + 1, i, j] = imag(f)
                b = factor * offset * phase         # Re(c * b) = Re(c) Re(b) - Im(c) Im(b)
                inverse[i, m + 1, j] = real(b)
                inverse[i, mmax + m + 1, j] = -imag(b)
            end
        end
    end
    return forward, inverse
end

"""$(TYPEDSIGNATURES)
The matrices of `fourier_matrices` in number format `NF` on Reactant, flattened."""
function dense_fourier_matrices(
        architecture::ReactantDevice, ::Type{NF}, nlons, lon_offsets, solid_angles, mmax,
    ) where {NF}
    forward, inverse = fourier_matrices(nlons, lon_offsets, solid_angles, mmax)
    return on_architecture(architecture, vec(NF.(forward))), on_architecture(architecture, vec(NF.(inverse)))
end

"""$(TYPEDSIGNATURES)
Index tables of the DFT as linear indices, Julia arrays (constants in the traced program):
- `gather` (length nlon_max * nlat_half * 2): grid point at longitude i of the northern (1) or southern
  (2) ring j in a (nlon_max, nlat_half, 2) array, or npoints + 1 (a zero row appended to the grid points)
  for the zero padding beyond the ring and for the southern copy of the equator ring of an odd number of
  rings (transformed once, as northern ring).
- `positions` (length npoints): position of every grid point in the (nlat_half, nlon_max, 2) result of
  the inverse DFT, the equator ring from its northern copy."""
function ring_indices(S::ReactantSpectralTransform)
    (; rings, nlat, nlon_max) = S
    (; nlat_half) = S.grid
    npoints = sum(length, rings)
    gather = fill(npoints + 1, nlon_max, nlat_half, 2)
    positions = zeros(Int, npoints)
    for j in 1:nlat_half, hemisphere in 1:2
        ring = hemisphere == 1 ? j : nlat - j + 1
        hemisphere == 2 && ring == j && continue    # equator ring (odd nlat): northern copy only
        for (i, point) in enumerate(rings[ring])
            gather[i, j, hemisphere] = point
            positions[point] = j + (i - 1) * nlat_half + (hemisphere - 1) * nlat_half * nlon_max
        end
    end
    return vec(gather), positions
end

"""$(TYPEDSIGNATURES)
Fourier transform of all rings of `data` (npoints, K) as one matrix multiply with the truncated DFT
matrix (see `fourier_matrices`), batched over the rings: the orders m = 0..mmax-1, times the solid angle
of the ring and rotated back by its longitude offset, (nlat_half, mmax, real/imaginary, north/south, K)."""
function dft_fourier_forward(data, S::ReactantSpectralTransform)
    (; nlon_max) = S
    (; nlat_half) = S.grid
    (; mmax) = S.spectrum
    K = size(data, 2)

    gather, _ = ring_indices(S)
    padded = cat(data, zeros(eltype(data), 1, K); dims = 1)                 # zero row for the padding
    rings = reshape(padded[gather, :], nlon_max, nlat_half, 2, K)
    if S.dft_shift      # the first point of every ring (and hemisphere) off all its points, see `bands_fourier_forward`
        shift = reshape(padded[gather[1:nlon_max:end], :], 1, nlat_half, 2, K)
        rings = rings .- shift
    end
    matrix = reshape(S.fourier_matrix_forward, 2mmax, nlon_max, nlat_half)

    # W[r, i, j] * rings[i, j, h, k] summed over the longitudes i -> [j, r, h, k]
    spectra = dot_product(matrix, rings, S; batching_dimensions = ([3], [2]), contracting_dimensions = ([2], [1]))
    if S.dft_shift      # the shift back into the real part of m = 0 (the first row): times the ring's points times its weight
        weights = dft_shift_weights(S)
        row_sums = reshape([S.nlons[j] * Float64(weights[j]) for j in 1:nlat_half], nlat_half, 1, 1, 1)
        correction = eltype(data).(reshape(Float64.(shift), nlat_half, 1, 2, K) .* row_sums)       # (ring, 1, north/south, K)
        spectra = cat(spectra[:, 1:1, :, :] .+ correction, spectra[:, 2:end, :, :]; dims = 2)
    end
    return reshape(spectra, nlat_half, mmax, 2, 2, K)
end

"""$(TYPEDSIGNATURES)
Inverse Fourier transform of the real and imaginary parts `spectra` (mmax, nlat_half, real/imaginary,
north/south, K) of the orders m = 0..mmax-1 of all rings to the grid points (npoints, K), one matrix
multiply with the truncated inverse DFT matrix (see `fourier_matrices`), batched over the rings."""
function dft_fourier_inverse(spectra, S::ReactantSpectralTransform)
    (; nlon_max) = S
    (; nlat_half) = S.grid
    (; mmax) = S.spectrum
    K = size(spectra, 5)

    _, positions = ring_indices(S)
    matrix = reshape(S.fourier_matrix_inverse, nlon_max, mmax, 2, nlat_half)

    # B[i, m, c, j] * spectra[m, j, c, h, k] summed over orders m and real/imaginary parts c -> [j, i, h, k]
    rings = dot_product(matrix, spectra, S; batching_dimensions = ([4], [2]), contracting_dimensions = ([2, 3], [1, 3]))
    return reshape(rings, nlat_half * nlon_max * 2, K)[positions, :]
end

# =====================================================================================
# FOURIER AS TRUNCATED DFT IN BANDS OF LATITUDE RINGS WITH EAST-WEST SYMMETRY (dft_bands > 0)
#
# The truncated DFT above pads all rings to the longest and all rings to all orders. Two properties of the
# rings make its matrices several times smaller:
#
#  - East-west symmetry. The longitudes of a ring are symmetric about an axis, λ = c ± μ for the points p and
#    n + 1 - p of a ring with n points. The sum and the difference of the two points of a pair only need
#    cosines and sines, respectively,
#
#      grid → spectral:  F_m = w exp(-imc) (A_m - i B_m),  A_m = Σ_p (x_p + x_p') cos(mμ_p),  B_m = Σ_p (x_p - x_p') sin(mμ_p)
#      spectral → grid:  x_p = E_p + O_p,  x_p' = E_p - O_p,  with G_m = exp(imc) g_m and the factor f_m = 1 or 2
#                        E_p = Σ_m f_m Re(G_m) cos(mμ_p),     O_p = -Σ_m f_m Im(G_m) sin(mμ_p)
#
#    so that the two matrices (cosines, sines) are (n/2, orders) instead of one of (n, 2 orders): half the size.
#    The rotation by exp(±imc) is elementwise. Needs an even number of points per ring.
#  - Bands. A short ring near the poles has fewer points and needs fewer orders (up to its Nyquist frequency).
#    The rings are grouped into `dft_bands` bands of consecutive rings, each padded only to its own longest ring
#    and highest order, one batched matrix multiply per band (batched over the rings and cosines/sines, the
#    last dimensions of the matrices, see LAYOUT OF THE MATRICES in the comment at the top).
#
# With the default precision of TF32 the products are limited by reading the matrices and the bands save
# memory more than time, in full precision they also save a third of the time of the transform. 
# =====================================================================================

"""$(TYPEDSIGNATURES)
Bands of consecutive latitude rings (of one hemisphere, `nlons` their numbers of longitudes) for the truncated
DFT: about `nbands` bands of equal numbers of rings, each `(; rings, npairs, N_orders)` with the number of
east-west pairs of its longest ring and the number of orders its rings need (up to their Nyquist frequency, at
most `mmax`). Consecutive bands of the same size are merged (one band for a full grid)."""
function ring_bands(nlons::AbstractVector{<:Integer}, mmax::Integer, nbands::Integer)
    nlat_half = length(nlons)
    edges = unique(round.(Int, range(0, nlat_half; length = min(nbands, nlat_half) + 1)))
    bands = @NamedTuple{rings::UnitRange{Int}, npairs::Int, N_orders::Int}[]
    for b in 1:(length(edges) - 1)
        rings = (edges[b] + 1):edges[b + 1]
        nlon = maximum(view(nlons, rings))
        npairs, N_orders = nlon ÷ 2, min(mmax, nlon ÷ 2 + 1)
        if !isempty(bands) && (bands[end].npairs, bands[end].N_orders) == (npairs, N_orders)
            bands[end] = (; rings = first(bands[end].rings):last(rings), npairs, N_orders)
        else
            push!(bands, (; rings, npairs, N_orders))
        end
    end
    return bands
end

"""$(TYPEDSIGNATURES)
Matrices of the truncated DFT Fourier sereis in bands of latitude rings with east-west symmetry, in
Float64 on the host, then in `NF` on Reactant: the `bands` of `ring_bands` and per band `forward` (order,
pair, ring, cosines/sines) and `inverse` (pair, order, ring, cosines/sines), flattened. `rotation_cos` and
`rotation_sin` (ring, order) are the real and imaginary parts of exp(imc) for the axis of symmetry c of every
ring, host arrays (constants in the traced program). The phases are computed with the argument reduced
exactly in integers."""
function fourier_band_matrices(
        architecture::ReactantDevice, ::Type{NF}, dft_bands::Integer, nlons, lon1s, solid_angles, mmax,
    ) where {NF}
    all(iseven, nlons) || throw(ArgumentError("dft_bands > 0 needs an even number of longitudes on every latitude ring."))
    bands = ring_bands(nlons, mmax, dft_bands)
    device_vector(matrix) = on_architecture(architecture, vec(NF.(matrix)))
    forward, inverse = [], []
    for (; rings, npairs, N_orders) in bands
        forward_matrix = zeros(Float64, N_orders, npairs, length(rings), 2)
        inverse_matrix = zeros(Float64, npairs, N_orders, length(rings), 2)
        for (jb, j) in enumerate(rings)
            n = nlons[j]
            weight = Float64(solid_angles[j])
            for m in 0:min(mmax - 1, n ÷ 2), p in 1:(n ÷ 2)     # orders up to the ring's Nyquist frequency
                phase = cispi(mod(m * (2p - n - 1), 2n) / n)    # exp(imμ_p), μ_p = π (2p - n - 1) / n
                factor = (m == 0 || 2m == n) ? 1 : 2            # the other half of the spectrum by symmetry
                forward_matrix[m + 1, p, jb, 1], forward_matrix[m + 1, p, jb, 2] = weight * real(phase), weight * imag(phase)
                inverse_matrix[p, m + 1, jb, 1], inverse_matrix[p, m + 1, jb, 2] = factor * real(phase), -factor * imag(phase)
            end
        end
        push!(forward, device_vector(forward_matrix)); push!(inverse, device_vector(inverse_matrix))
    end
    # exp(imc) with the axis of symmetry c = λ₁ + π (n - 1) / n of a ring with its first point at λ₁
    rotation = [cis(m * Float64(lon1s[j])) * cispi(mod(m * (nlons[j] - 1), 2nlons[j]) / nlons[j]) for j in eachindex(nlons), m in 0:(mmax - 1)]
    return (; bands, forward = Tuple(forward), inverse = Tuple(inverse), rotation_cos = NF.(real.(rotation)), rotation_sin = NF.(imag.(rotation)))
end

"""$(TYPEDSIGNATURES)
Index tables of a band as linear indices into the grid points, Julia arrays (constants in the traced program): the
first and the second point of every east-west pair, (pair, ring of the band, north/south) each, or npoints + 1 (a
zero row appended to the grid points) for the padding beyond a ring and for the southern copy of the equator ring
of an odd number of rings."""
function band_gather_indices(S::ReactantSpectralTransform, band)
    (; rings, nlat) = S
    npoints = sum(length, rings)
    first_point = fill(npoints + 1, band.npairs, length(band.rings), 2)
    second_point = copy(first_point)
    for (jb, j) in enumerate(band.rings), hemisphere in 1:2
        ring = hemisphere == 1 ? j : nlat - j + 1
        hemisphere == 2 && ring == j && continue    # equator ring (odd nlat): northern copy only
        points = rings[ring]
        n = length(points)
        for p in 1:(n ÷ 2)
            first_point[p, jb, hemisphere] = points[p]
            second_point[p, jb, hemisphere] = points[n + 1 - p]
        end
    end
    return vec(first_point), vec(second_point)
end

"""$(TYPEDSIGNATURES)
Index tables for the grid points, Julia arrays (constants in the traced program): for every grid point the
position of its east-west pair in the results of the inverse DFT of all bands, each (ring, pair, north/south)
flattened, one band after the other, and the sign of the odd part (+1 for the first point of a pair, -1 for the
second)."""
function band_positions(S::ReactantSpectralTransform)
    (; rings, nlat) = S
    npoints = sum(length, rings)
    positions, signs = zeros(Int, npoints), zeros(eltype(S), npoints)
    offset = 0
    for band in S.dft_bands.bands
        nrings = length(band.rings)
        for (jb, j) in enumerate(band.rings), hemisphere in 1:2
            ring = hemisphere == 1 ? j : nlat - j + 1
            hemisphere == 2 && ring == j && continue
            n = length(rings[ring])
            for (i, point) in enumerate(rings[ring])
                p, sign = i <= n ÷ 2 ? (i, 1) : (n + 1 - i, -1)
                positions[point] = offset + jb + (p - 1) * nrings + (hemisphere - 1) * nrings * band.npairs
                signs[point] = sign
            end
        end
        offset += nrings * band.npairs * 2
    end
    return positions, signs
end

# cos(mc) and sin(mc) of all orders, (ring, order, 1, 1) as stored or (order, ring, 1, 1) with `transposed`
function band_rotation(S::ReactantSpectralTransform, transposed::Bool)
    (; rotation_cos, rotation_sin) = S.dft_bands
    table(rotation) = transposed ? reshape(permutedims(rotation), size(rotation, 2), :, 1, 1) : reshape(rotation, size(rotation)..., 1, 1)
    return table(rotation_cos), table(rotation_sin)
end

"""$(TYPEDSIGNATURES)
Fourier transform of the grid points `data` (npoints, K) as truncated DFT in bands of latitude rings with
east-west symmetry (see the comment above), the interface of `dft_fourier_forward`: the orders m = 0..mmax-1 of
all rings, times the solid angle of the ring and rotated back by its longitude offset, (nlat_half, mmax,
real/imaginary, north/south, K). One matrix multiply per band, batched over cosines/sines and the rings."""
function bands_fourier_forward(data, S::ReactantSpectralTransform)
    (; bands, forward) = S.dft_bands
    (; mmax) = S.spectrum
    K = size(data, 2)

    padded = cat(data, zeros(eltype(data), 1, K); dims = 1)     # zero row for the padding
    cosine_sums, sine_sums = [], []
    for (b, band) in enumerate(bands)
        nrings = length(band.rings)
        # sums and differences of the two points of every east-west pair
        first_point, second_point = band_gather_indices(S, band)
        first_values = reshape(padded[first_point, :], band.npairs, nrings, 2, K)
        second_values = reshape(padded[second_point, :], band.npairs, nrings, 2, K)
        if S.dft_shift
            # half the sum of the first pair of every ring (one value per ring, hemisphere and field, gathered on
            # its own) off both points: the sums become small residuals, the differences stay, and the pairs keep
            # the form `concat(add, subtract)` that XLA fuses with the gathers into one kernel (a shift of the sums
            # alone is rewritten into a subtraction of two concatenations, a kernel 50 % slower)
            shift = reshape(padded[first_point[1:band.npairs:end], :] .+ padded[second_point[1:band.npairs:end], :], 1, nrings, 2, K)
            half_shift = shift ./ 2
            first_values = first_values .- half_shift
            second_values = second_values .- half_shift
        end
        pairs = stack_pair(first_values .+ second_values, first_values .- second_values, 3)    # (pair, ring, cosines/sines, north/south, K)
        matrix = reshape(forward[b], band.N_orders, band.npairs, nrings, 2)
        # W[m, p, j, q] * pairs[p, j, q, h, k] summed over the pairs p -> [j, q, m, h, k]
        sums = dot_product(matrix, pairs, S; batching_dimensions = ([3, 4], [2, 3]), contracting_dimensions = ([2], [1]))
        if S.dft_shift
            # the shift back into m = 0: times the row sum of the m = 0 cosine row (the ring's pairs times its
            # weight, a host constant), in Float64 and rounded once
            weights = dft_shift_weights(S)
            row_sums = reshape([(S.nlons[j] ÷ 2) * Float64(weights[j]) for j in band.rings], nrings, 1, 1, 1)
            correction = eltype(data).(reshape(Float64.(shift), nrings, 1, 2, K) .* row_sums)       # (ring, 1, north/south, K)
            cosines = cat(sums[:, 1, 1:1, :, :] .+ correction, sums[:, 1, 2:end, :, :]; dims = 2)   # (ring, order, north/south, K)
            sines = sums[:, 2, :, :, :]
            if band.N_orders < mmax                              # zero beyond the orders of the band
                cosines = cat(cosines, zeros(eltype(cosines), nrings, mmax - band.N_orders, 2, K); dims = 2)
                sines = cat(sines, zeros(eltype(sines), nrings, mmax - band.N_orders, 2, K); dims = 2)
            end
            push!(cosine_sums, cosines); push!(sine_sums, sines)
        else
            if band.N_orders < mmax                              # zero beyond the orders of the band
                sums = cat(sums, zeros(eltype(sums), nrings, 2, mmax - band.N_orders, 2, K); dims = 3)
            end
            push!(cosine_sums, sums[:, 1, :, :, :]); push!(sine_sums, sums[:, 2, :, :, :])
        end
    end
    cosine_sums, sine_sums = cat(cosine_sums...; dims = 1), cat(sine_sums...; dims = 1)     # (nlat_half, mmax, north/south, K)

    # times exp(-imc), F = exp(-imc) (A - iB)
    rotation_cos, rotation_sin = band_rotation(S, false)
    real_part = cosine_sums .* rotation_cos .- sine_sums .* rotation_sin
    imaginary_part = .-(cosine_sums .* rotation_sin .+ sine_sums .* rotation_cos)
    return stack_pair(real_part, imaginary_part, 3)
end

"""$(TYPEDSIGNATURES)
Inverse Fourier transform to the grid points (npoints, K) as truncated DFT in bands of latitude rings with
east-west symmetry (see the comment above), the interface of `dft_fourier_inverse`: from the real and imaginary
parts `spectra` (mmax, nlat_half, real/imaginary, north/south, K) of the orders m = 0..mmax-1 of all rings. One
matrix multiply per band, batched over cosines/sines and the rings."""
function bands_fourier_inverse(spectra, S::ReactantSpectralTransform)
    (; bands, inverse) = S.dft_bands
    K = size(spectra, 5)

    # times exp(imc)
    rotation_cos, rotation_sin = band_rotation(S, true)
    real_part, imaginary_part = spectra[:, :, 1, :, :], spectra[:, :, 2, :, :]
    rotated_real = real_part .* rotation_cos .- imaginary_part .* rotation_sin
    rotated_imaginary = real_part .* rotation_sin .+ imaginary_part .* rotation_cos

    parts = []
    for (b, band) in enumerate(bands)
        nrings, orders = length(band.rings), 1:band.N_orders
        matrix = reshape(inverse[b], band.npairs, band.N_orders, nrings, 2)
        coefficients = stack_pair(rotated_real[orders, band.rings, :, :], rotated_imaginary[orders, band.rings, :, :], 3)
        # B[p, m, j, q] * coefficients[m, j, q, h, k] summed over the orders m -> [j, q, p, h, k]
        pairs = dot_product(matrix, coefficients, S; batching_dimensions = ([3, 4], [2, 3]), contracting_dimensions = ([2], [1]))
        # even and odd parts next to each other, (ring, pair, north/south) flattened
        push!(parts, stack_pair(reshape(pairs[:, 1, :, :, :], nrings * band.npairs * 2, K), reshape(pairs[:, 2, :, :, :], nrings * band.npairs * 2, K), 1))
    end
    parts = cat(parts...; dims = 2)                             # (even/odd, pairs of all bands, K)

    # the two points of a pair: even part plus and minus the odd part
    positions, signs = band_positions(S)
    pairs = parts[:, positions, :]                              # (even/odd, npoints, K)
    return pairs[1, :, :] .+ reshape(signs, :, 1) .* pairs[2, :, :]
end

# =====================================================================================
# SPECTRAL GRADIENTS
# =====================================================================================
# The meridional gradients couple every harmonic lm with its neighbours lm-1 and lm+1 (same order m,
# degree l∓1), which don't exist for the first and the last element. The kernels of the other architectures
# read them with indices wrapped around (`rem`, see `previous_lm`), which Reactant raises to element-wise
# gathers, slow on GPUs (clamped indices `max(lm - 1, 1)` can't be raised at all). Here the neighbours are
# the coefficients shifted by one row with a zero row padded at the end that has no neighbour: slices and a
# pad, no gathers. Otherwise the same arithmetic as the kernels: their zeroed terms are zero here because
# the padded row is zero (the lm-1 terms of the first element, the lm+1 terms of the last) or because the
# coefficient is masked (the rows lmax-1, lmax in `UV_from_vor!`, `UV_from_vordiv!`). Single-layer variables fused
# into a parent are views with a scalar layer index, written as a view with the range k:k: Reactant writes into
# the former with a scatter, into the latter with slices.

# rows lm-1 and lm+1 of the (harmonics, columns) matrix `A`, zero above the first and below the last row
previous_rows(A) = vcat(zero_row(A), A[1:(end - 1), :])
next_rows(A) = vcat(A[2:end, :], zero_row(A))
zero_row(A) = fill!(similar(A, 1, size(A, 2)), zero(eltype(A)))

# write the (harmonics, columns) matrix `result` into `data`, scalar indices of a view as ranges (see above)
function write_gradient!(data, result)
    target = data isa SubArray ? view(parent(data), map(i -> i isa Integer ? (i:i) : i, data.indices)...) : data
    target .= reshape(result, size(target))
    return nothing
end

# degree l and order m (1-based) of the harmonics: Julia arrays, constants in the traced program
harmonic_degrees(spectrum::AbstractSpectrum) = [l for m in 1:spectrum.mmax for l in m:spectrum.lmax]
harmonic_orders(spectrum::AbstractSpectrum) = [m for m in 1:spectrum.mmax for l in m:spectrum.lmax]

# 1 for the harmonics whose term exists, 0 otherwise, as the masks of `_UV_from_vor(div)_kernel!`: no lm+1
# terms in the last two rows (degrees lmax-1, lmax) and no zonal term in the last row, except for the first
# element
function UV_masks(spectrum::AbstractSpectrum, NF)
    (; lmax) = spectrum
    l_indices = harmonic_degrees(spectrum)
    first_element = eachindex(l_indices) .== 1
    keep_next = NF.(first_element .| (l_indices .< lmax - 1))     # coefficient of the lm+1 terms
    keep_zonal = NF.(first_element .| (l_indices .< lmax))        # coefficient of the zonal term
    return keep_next, keep_zonal
end

function _divergence!(
        kernel::KernelOP,
        div::LowerTriangularArray,
        u::LowerTriangularArray,
        v::LowerTriangularArray,
        S::ReactantSpectralTransform;
        radius = nothing,
    )
    @boundscheck SpeedyTransforms.ismatching(S, div) || throw(DimensionMismatch(S, div))
    # the number format of the transform, `eltype(div)` is traced within compilation
    inv_radius = isnothing(radius) ? nothing : inv(convert(eltype(S), radius))
    @maybe_jit S.architecture divergence_reactant!(kernel, div, u, v, S, inv_radius)
    return div
end

"""$(TYPEDSIGNATURES)
Divergence (curl with `u`, `v` swapped) as in `_divergence_kernel!` with array operations, see "SPECTRAL
GRADIENTS". `kernel` decides curl or divergence, sign and whether to add to `div`."""
function divergence_reactant!(kernel::KernelOP, div, u, v, S::ReactantSpectralTransform, inv_radius)
    (; grad_x_vordiv, grad_y_vordiv1, grad_y_vordiv2) = S.gradients
    D, U, V = as_matrix(div.data), as_matrix(u.data), as_matrix(v.data)
    # ∂u/∂λ = i·m·u (m = 0 for the first element)
    ∂u∂λ = (Complex{eltype(S)}(0, 1) .* grad_x_vordiv.data) .* U
    ∂v∂θ1 = grad_y_vordiv1.data .* previous_rows(V)
    ∂v∂θ2 = grad_y_vordiv2.data .* next_rows(V)
    result = kernel.(D, ∂u∂λ, ∂v∂θ1, ∂v∂θ2, Ref(inv_radius))
    write_gradient!(div.data, vcat(result[1:(end - 1), :], zero_row(result)))  # the last element is zero
    return div
end

_UV_from_vor!(U::LowerTriangularArray, V::LowerTriangularArray, vor::LowerTriangularArray, S::ReactantSpectralTransform) =
    @maybe_jit S.architecture UV_from_vordiv_reactant!(U, V, vor, nothing, S)

_UV_from_vordiv!(U::LowerTriangularArray, V::LowerTriangularArray, vor::LowerTriangularArray, div::LowerTriangularArray, S::ReactantSpectralTransform) =
    @maybe_jit S.architecture UV_from_vordiv_reactant!(U, V, vor, div, S)

"""$(TYPEDSIGNATURES)
U, V from vorticity and divergence (`div = nothing`: from vorticity only) as in `_UV_from_vordiv_kernel!` with
array operations, see "SPECTRAL GRADIENTS"."""
function UV_from_vordiv_reactant!(U, V, vor, div, S::ReactantSpectralTransform)
    (; vordiv_to_uv_x, vordiv_to_uv1, vordiv_to_uv2) = S.gradients
    keep_next, keep_zonal = UV_masks(vor.spectrum, eltype(S))
    uv1 = vordiv_to_uv1.data
    uv2 = vordiv_to_uv2.data .* keep_next
    z = (Complex{eltype(S)}(0, 1) .* vordiv_to_uv_x.data) .* keep_zonal

    ζ = as_matrix(vor.data)
    ∂ζθ = uv2 .* next_rows(ζ) .- uv1 .* previous_rows(ζ)         # U = -∂/∂lat(Ψ) with ∇⁻²
    if isnothing(div)
        write_gradient!(U.data, ∂ζθ)
        write_gradient!(V.data, z .* ζ)                             # V = ∂/∂λ(Ψ)
    else
        D = as_matrix(div.data)
        ∂Dθ = uv1 .* previous_rows(D) .- uv2 .* next_rows(D)
        write_gradient!(U.data, z .* D .+ ∂ζθ)                      # = ∂Dλ + ∂ζθ
        write_gradient!(V.data, z .* ζ .+ ∂Dθ)                      # = ∂ζλ + ∂Dθ
    end
    return U, V
end

_∇!(dpdx::LowerTriangularArray, dpdy::LowerTriangularArray, p::LowerTriangularArray, S::ReactantSpectralTransform) =
    @maybe_jit S.architecture gradient_reactant!(dpdx, dpdy, p, S)

"""$(TYPEDSIGNATURES)
Zonal gradient as in `∇!` and meridional gradient as in `dpdy_kernel!` with array operations, see "SPECTRAL
GRADIENTS"."""
function gradient_reactant!(dpdx, dpdy, p, S::ReactantSpectralTransform)
    (; grad_y1, grad_y2) = S.gradients
    NF = eltype(S)
    P = as_matrix(p.data)
    i_m = Complex{NF}.(0, harmonic_orders(p.spectrum) .- 1)        # ∂/∂λ = i·m with the 0-based order m
    write_gradient!(dpdx.data, i_m .* P)
    write_gradient!(dpdy.data, grad_y1.data .* previous_rows(P) .+ grad_y2.data .* next_rows(P))
    return dpdx, dpdy
end

end
