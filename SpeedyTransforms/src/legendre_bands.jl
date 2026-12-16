# =====================================================================================
# LEGENDRE TRANSFORM IN BANDS OF ORDERS (legendre_bands > 0)
#
# Notation as in the documentation (docs/src/speedytransforms.md, "Legendre transform in bands of orders") and
# Gelbrecht et al. 2027, with 0-based degrees l and orders m: for the northern rings j = 1..N_lat/2 at the
# latitudes φ_j, the spherical harmonic coefficients f_lm, the Legendre polynomials P_lm(sin φ_j), the Fourier
# coefficients f̂_m(±φ_j) of the rings and their solid angles ΔΩ_j = 2π w_j / N_j, the Legendre transform is,
# split into the even and odd l - m by the north-south symmetry P_lm(sin(-φ)) = (-1)^(l-m) P_lm(sin φ),
#
#   spectral → grid:  g_m(±φ_j) = e_m(φ_j) ± o_m(φ_j),   e_m, o_m = Σ_{l ≥ m, l - m even, odd} f_lm P_lm(sin φ_j)
#   grid → spectral:  f_lm = Σ_j ΔΩ_j P_lm(sin φ_j) [f̂_m(φ_j) + (-1)^(l-m) f̂_m(-φ_j)]
#
# For one order m and parity of l - m, even (+) or odd (-), both directions are a product with the matrix
# (P_m^±)_jl = P_lm(sin φ_j) of the polynomials, the same for all columns (the real and imaginary parts of
# all layers):
#
#   spectral → grid:  G_m^± = P_m^± F_m^±          with f_lm in F_m^±, e_m(φ_j) in G_m^+ and o_m(φ_j) in G_m^-
#   grid → spectral:  F_m^± = (P_m^±)ᵀ F̂_m^±       with ΔΩ_j (f̂_m(φ_j) ± f̂_m(-φ_j)) in F̂_m^±
#
# An order m only has the degrees l >= m, and a ring only has the orders up to its Legendre shortcut M_j
# (`mmax_truncation`; on reduced grids the rings near the poles only resolve the lowest orders). The orders
# are therefore grouped into B (`legendre_bands`) bands of consecutive orders, each with only the
# ⌈(l_max - m_b + 1)/2⌉ degrees per parity of its lowest order m_b and the rings with M_j >= m_b, and the
# Legendre transform is one batched matrix product per band and direction. Both directions use the same
# matrix of a band, P (ring, degree, order, parity): the matrices P_m^± of its orders side by side, zero
# where a degree or a ring doesn't exist for an order. With the operands X (F_m^±) and Y (G_m^± or F̂_m^±) in
# the same layout:
#
#   spectral → grid:  Y[ring, order, parity]   = Σ_degree P[ring, degree, order, parity] X[degree, order, parity]
#   grid → spectral:  X[degree, order, parity] = Σ_ring   P[ring, degree, order, parity] Y[ring, order, parity]
#
# for every column. A matrix product reads the polynomials once for all columns.
#
# SHARED BY ALL (GPU-like) ARCHITECTURES (the first part of this file): the bands (`order_bands`), their matrices
# (`legendre_band_matrices`) and the index maps between the packed lower-triangular coefficients and the
# operands of a band (`band_indices`). The batch dimensions (order, parity) are the last of a matrix: XLA
# wants them there, and a strided batched product of BLAS takes them as its one batch dimension.
#
# EXECUTED PER ARCHITECTURE:
#  - Reactant (SpeedyTransformsReactantExt): traced array operations and `dot_general`, fused by XLA with
#    the truncated DFT they exchange real arrays with.
#  - KernelAbstractions (the second part of this file, GPU architectures and, for tests, the CPU): kernels
#    in place around `NNlib.batched_mul!`, which is the batched product of cuBLAS, rocBLAS or MPSGraph.
#    They exchange the complex scratch memory with the FFTs as the Legendre transform without bands does.
# =====================================================================================

# DENSE LAYOUT of the degrees of an order. Degree index l' = l - m + 1 within the column of order m
# (1-based), split by parity p = 1 (l' odd, 0-based even degree l-m) or 2 (l' even) into
# l' = 2(i - 1) + p, i = 1..lhalf with lhalf = ceil(lmax / 2).
dense_position(l::Integer, m::Integer) = (lprime = l - m + 1; (2 - isodd(lprime), (lprime + 1) ÷ 2))
dense_lhalf(lmax::Integer) = (lmax + 1) ÷ 2

# index of the first harmonic (l = m) of every order m in the packed lower-triangular coefficients
first_harmonic_of_order(spectrum::AbstractSpectrum) = cumsum([1; [spectrum.lmax - m + 1 for m in 1:(spectrum.mmax - 1)]])

"""A band of consecutive orders of the Legendre transform, see [`order_bands`](@ref)."""
const OrderBand = @NamedTuple{orders::UnitRange{Int}, ndegrees::Int, rings::UnitRange{Int}}

"""$(TYPEDSIGNATURES)
Bands of consecutive orders for the Legendre transform: about `nbands` bands of equal numbers of orders,
each `(; orders, ndegrees, rings)` with its orders (1-based), the number of degrees per parity of its lowest
order m_b, ⌈(l_max - m_b + 1)/2⌉ (0-based, l = m..lmax 1-based), and the rings from the first that has its
lowest order (M_j >= m_b with the Legendre shortcut M_j = `mmax_truncation[j]`, the 0-based highest order of
ring j) to the equator."""
function order_bands(spectrum::AbstractSpectrum, mmax_truncation::AbstractVector{<:Integer}, nbands::Integer)
    (; lmax, mmax) = spectrum
    nlat_half = length(mmax_truncation)
    edges = unique(round.(Int, range(0, mmax; length = min(nbands, mmax) + 1)))
    bands = OrderBand[]
    for b in 1:(length(edges) - 1)
        orders = (edges[b] + 1):edges[b + 1]
        first_ring = something(findfirst(>=(first(orders) - 1), mmax_truncation), nlat_half)
        push!(bands, (; orders, ndegrees = dense_lhalf(lmax - first(orders) + 1), rings = first_ring:nlat_half))
    end
    return bands
end

"""$(TYPEDSIGNATURES)
Index maps of a band of orders between the packed lower-triangular coefficients (lm) and the layouts of its
matrix products, as linear indices on the host: `lm_of_dense` for the (degree, order, parity) operand of
the inverse transform (`nharmonics + 1` for the padding, a zero row on Reactant) and `rows_of_lm`, the
position of every harmonic of the band in the (order, parity, degree) result of the forward transform on
Reactant (`dot_general` puts the batch dimensions of its result first)."""
function band_indices(spectrum::AbstractSpectrum, band)
    nharmonics = LowerTriangularArrays.nonzeros(spectrum)
    first_harmonics = first_harmonic_of_order(spectrum)
    lm_of_dense = fill(nharmonics + 1, band.ndegrees, length(band.orders), 2)
    dense = LinearIndices((length(band.orders), 2, band.ndegrees))
    rows_of_lm = Int[]
    for (mb, m) in enumerate(band.orders), l in m:spectrum.lmax
        p, i = dense_position(l, m)
        lm_of_dense[i, mb, p] = first_harmonics[m] + l - m
        push!(rows_of_lm, dense[mb, p, i])
    end
    return vec(lm_of_dense), rows_of_lm
end

"""Legendre transform in bands of orders, the value of the field `legendre_bands` of a
[`SpectralTransform`](@ref) with `legendre_bands > 0`, see the comment at the top of
`src/legendre_bands.jl`. Fields are
$(TYPEDFIELDS)"""
struct LegendreBands{PolynomialsType, WorkspaceType}
    "Bands of consecutive orders, see [`order_bands`](@ref)"
    bands::Vector{OrderBand}

    "Per band its matrix of Legendre polynomials (ring, degree, order, parity), the matrices (P_m^±)_jl = P_lm(sin φ_j) of its orders m, flattened (a vector of them, a tuple on Reactant)"
    polynomials::PolynomialsType

    "Index tables and scratch memory of the kernels, see [`LegendreBandsWorkspace`](@ref), `nothing` on Reactant"
    workspace::WorkspaceType
end

"""$(TYPEDSIGNATURES)
Matrices of the Legendre polynomials for the transform in bands of orders for any
architecture: the `bands` of `order_bands` and per band the `polynomials` (ring, degree, order, parity), the
matrices P_m^± of its orders m and both parities of l - m, flattened, zero outside the lower triangle and where
the Legendre shortcut `mmax_truncation` skips an order on a ring. `legendre_polynomials` are the polynomials (harmonic, ring) on the host. `workspace` is what
the transform needs beyond the matrices on `architecture`, see [`legendre_bands_workspace`](@ref)."""
function legendre_band_matrices(
        architecture::AbstractArchitecture,
        spectrum::AbstractSpectrum,
        legendre_polynomials::AbstractMatrix,
        mmax_truncation::AbstractVector{<:Integer},
        legendre_bands::Integer;
        workspace_kwargs...
    )
    bands = order_bands(spectrum, mmax_truncation, legendre_bands)
    first_harmonics = first_harmonic_of_order(spectrum)
    matrices = map(bands) do (; orders, ndegrees, rings)
        P = zeros(eltype(legendre_polynomials), length(rings), ndegrees, length(orders), 2)
        for (mb, m) in enumerate(orders), l in m:spectrum.lmax, (jb, j) in enumerate(rings)
            m - 1 > mmax_truncation[j] && continue          # Legendre shortcut: ring j doesn't have the order m
            p, i = dense_position(l, m)
            P[jb, i, mb, p] = legendre_polynomials[first_harmonics[m] + l - m, j]
        end
        on_architecture(architecture, vec(P))
    end
    workspace = legendre_bands_workspace(architecture, eltype(legendre_polynomials), spectrum, bands, mmax_truncation; workspace_kwargs...)
    return LegendreBands(bands, band_container(architecture, matrices), workspace)
end

# The matrices of all bands as a vector, so that the type of a `SpectralTransform` (and all code compiled for
# it) doesn't depend on the number of bands. A tuple on Reactant, which traces every matrix as an argument
# of the compiled program.
band_container(::AbstractArchitecture, matrices::AbstractVector) = matrices
band_container(::ReactantDevice, matrices::AbstractVector) = Tuple(matrices)

# =====================================================================================
# LEGENDRE TRANSFORM IN BANDS OF ORDERS WITH KERNELS AND `NNlib.batched_mul!`
#
# Three steps per direction, the kernels each one launch for all bands:
#
#   spectral → grid:  1. `gather_band_coefficients_kernel!`: the packed coefficients f_lm into the operands X
#                     2. Y = P ⊠ X per band
#                     3. `combine_rings_kernel!`: the northern and southern rings g_m(±φ_j) = e_m(φ_j) ± o_m(φ_j)
#                        from the even and odd parts e_m, o_m in Y, rotated by the longitude offset (and
#                        unscaled by the cosine of latitude), zeros for the frequencies the Legendre transform
#                        doesn't have
#   grid → spectral:  1. `symmetrize_rings_kernel!`: ΔΩ_j (f̂_m(φ_j) ± f̂_m(-φ_j)), the sums and differences of
#                        the northern and southern rings times the solid angle, rotated back by the longitude
#                        offset, into Y
#                     2. X = Pᵀ ⊠ Y per band
#                     3. `pack_band_coefficients_kernel!`: X into the packed coefficients f_lm
#
# The operands X (degree, column, order × parity) and results Y (ring, column, order × parity) of all bands
# are two flat scratch vectors, sized for `S.nlayers` layers. The columns are the real and imaginary parts
# of the layers, 2k - 1 and 2k for layer k. A transform of K layers uses the first elements of a band's
# part of them, so that the products always see dense arrays of (rows, 2K, batch), whatever K.
# =====================================================================================

"""Index tables and scratch memory of the Legendre transform in bands of orders with kernels, see the
comment above. The tables are `Int32` with one row per thread of a kernel. Fields are
$(TYPEDFIELDS)"""
struct LegendreBandsWorkspace{VectorType, IndexMatrixType, LayoutMatrixType}
    "Operands X (degree, column, order × parity) of all bands, one after the other"
    operands::VectorType

    "Results Y (ring, column, order × parity) of all bands, one after the other"
    results::VectorType

    "Per (degree, order, parity) of all bands: harmonic lm (0: padding), band, degree index, order × parity index - 1"
    operand_rows::IndexMatrixType

    "Per (ring, order) of `jm_indices`, sorted by ring: ring j, order m, band (0: zeros), ring index in the band, order index in the band - 1"
    ring_rows::IndexMatrixType

    "Per (ring, order) of all bands: ring j, order m (0: the ring doesn't have the order, zeros), band, ring index, order index - 1"
    result_rows::IndexMatrixType

    "Per band: offset of its operands, number of degrees, offset of its results, number of rings, number of orders"
    band_layout::LayoutMatrixType

    "Offset of the operands of every band in `operands`, on the host"
    operand_offsets::Vector{Int}

    "Offset of the results of every band in `results`, on the host"
    result_offsets::Vector{Int}
end

"""$(TYPEDSIGNATURES)
What the Legendre transform in bands of orders needs on `architecture` beyond its matrices: the index
tables and scratch memory of the kernels, a [`LegendreBandsWorkspace`](@ref) for up to `nlayers` layers.
`jm_indices` is the table of the same name of the `SpectralTransform`, on the host. `nothing` on Reactant,
which transforms with traced array operations."""
function legendre_bands_workspace(
        architecture::AbstractArchitecture,
        ::Type{NF},
        spectrum::AbstractSpectrum,
        bands::AbstractVector{OrderBand},
        mmax_truncation::AbstractVector{<:Integer};
        nlayers::Integer,
        jm_indices::AbstractMatrix{<:Integer},
    ) where {NF}
    nbands = length(bands)
    band_of_order = zeros(Int, spectrum.mmax)
    for (b, band) in enumerate(bands)
        band_of_order[band.orders] .= b
    end

    # LAYOUT of the scratch vectors, for `nlayers` layers (2nlayers columns)
    operand_sizes = [band.ndegrees * 2nlayers * 2length(band.orders) for band in bands]
    result_sizes = [length(band.rings) * 2nlayers * 2length(band.orders) for band in bands]
    operand_offsets = cumsum([0; operand_sizes[1:(end - 1)]])
    result_offsets = cumsum([0; result_sizes[1:(end - 1)]])
    band_layout = zeros(Int, nbands, 5)
    for (b, band) in enumerate(bands)
        band_layout[b, :] .= (operand_offsets[b], band.ndegrees, result_offsets[b], length(band.rings), length(band.orders))
    end

    
    # OPERANDS: for the kernels, one row per (degree, order, parity) of every band with the harmonic lm (0 for
    # padding) and its place in the operands of its band; 
    # With the transform solved as (G_m^± = P_m^± F_m^± and F_m^± = (P_m^±)ᵀ F̂_m^± for all orders m of band b)
    # Y_b[ring, col, (m,p)] = Σ_i  P_b[ring, i, (m,p)] · X_b[i, col, (m,p)]     # spectral → grid
    # X_b[i, col, (m,p)]    = Σ_ring P_b[ring, i, (m,p)] · Y_b[ring, col, (m,p)]  # grid → spectral
    # the `operand_rows` encode how to gather/ensemble X_b as a table 
    nharmonics = LowerTriangularArrays.nonzeros(spectrum)   
    operand_rows = zeros(Int32, sum(band -> 2 * band.ndegrees * length(band.orders), bands), 4)
    row = 0
    for (b, band) in enumerate(bands)
        lm_of_dense, _ = band_indices(spectrum, band)
        positions = CartesianIndices((band.ndegrees, length(band.orders), 2))
        for (lm, position) in zip(lm_of_dense, positions)
            i, mb, p = Tuple(position)
            row += 1
            operand_rows[row, :] .= (lm > nharmonics ? 0 : lm, b, i, (mb - 1) + (p - 1) * length(band.orders))
        end
    end

    # RINGS: the (ring, order) pairs the Fourier transform reads, as in `jm_indices` (a column length of 0
    # marks the frequencies beyond the Legendre shortcut, which only get zeros). Sorted by ring first, not by
    # order as `jm_indices`: neighbouring threads then write neighbouring frequencies of a ring and read the
    # results of the products with a stride instead, which is 2.4 times faster on an H100 than strided writes
    # 
    # Similar to `operand_rows` as well but for Y_b, this is a look up table to arrange
    # Y_b -> g_north/g_south for the batched matmul 
    ring_rows = zeros(Int32, size(jm_indices, 1), 5)
    for row in axes(jm_indices, 1)
        j, m, _, ndegrees = view(jm_indices, row, :)
        ring_rows[row, 1:2] .= (j, m)
        ndegrees > 0 || continue
        b = band_of_order[m]
        band = bands[b]
        ring_rows[row, 3:5] .= (b, j - first(band.rings) + 1, m - first(band.orders))
    end
    ring_rows = sortslices(ring_rows; dims = 1)

    # RESULTS: all (ring, order) pairs of the matrices, also those a ring doesn't have (zeros in the matrix,
    # but the forward product reads the scratch memory there)
    #
    # Similar to above, and also for Y_b, this is a look up table to arrange 
    # f_north/f_south -> Y_b for the batched matmul
    result_rows = zeros(Int32, sum(band -> length(band.rings) * length(band.orders), bands), 5)
    row = 0
    for (b, band) in enumerate(bands), (mb, m) in enumerate(band.orders), (jb, j) in enumerate(band.rings)
        row += 1
        result_rows[row, :] .= (j, m - 1 > mmax_truncation[j] ? 0 : m, b, jb, mb - 1)
    end

    return LegendreBandsWorkspace(
        on_architecture(architecture, zeros(NF, sum(operand_sizes))),
        on_architecture(architecture, zeros(NF, sum(result_sizes))),
        on_architecture(architecture, operand_rows),
        on_architecture(architecture, ring_rows),
        on_architecture(architecture, result_rows),
        on_architecture(architecture, band_layout),
        operand_offsets, result_offsets,
    )
end

legendre_bands_workspace(
    ::ReactantDevice, ::Type{NF}, ::AbstractSpectrum, ::AbstractVector{OrderBand}, ::AbstractVector{<:Integer};
    kwargs...
) where {NF} = nothing

"""$(TYPEDSIGNATURES)
The matrix P (ring, degree, order × parity) of band `b` and its operands X (degree, 2K, order × parity) and
results Y (ring, 2K, order × parity) for a transform of `K` layers, dense arrays without a copy."""
function band_arrays(legendre_bands::LegendreBands, b::Integer, K::Integer)
    (; orders, ndegrees, rings) = legendre_bands.bands[b]
    (; operands, results, operand_offsets, result_offsets) = legendre_bands.workspace
    nrings, nbatch = length(rings), 2 * length(orders)
    P = reshape(legendre_bands.polynomials[b], nrings, ndegrees, nbatch)
    X = reshape(view(operands, (operand_offsets[b] + 1):(operand_offsets[b] + ndegrees * 2K * nbatch)), ndegrees, 2K, nbatch)
    Y = reshape(view(results, (result_offsets[b] + 1):(result_offsets[b] + nrings * 2K * nbatch)), nrings, 2K, nbatch)
    return P, X, Y
end

# linear index of the real part of (row, layer k, batch + 1) in the operands or results of a band that
# start at `offset` with `nrows` rows, for a transform of K layers; the imaginary part is `nrows` further
@inline band_index(offset, nrows, row, k, batch, K) = offset + row + nrows * (2 * (k - 1) + 2 * K * batch)

# SPECTRAL TO GRID, step 1: one thread per (degree, order, parity) of all bands and layer
@kernel inbounds = true function gather_band_coefficients_kernel!(
        operands,                   # output, operands X of all bands
        specs_data,                 # input, packed spherical harmonic coefficients
        operand_rows,               # (lm or 0, band, degree index, order × parity index - 1) per row
        band_layout,                # (operand offset, degrees, result offset, rings, orders) per band
        K,                          # number of layers of this transform
    )
    row, k = @index(Global, NTuple)
    lm = operand_rows[row, 1]
    b = operand_rows[row, 2]
    ndegrees = band_layout[b, 2]
    index = band_index(band_layout[b, 1], ndegrees, operand_rows[row, 3], k, operand_rows[row, 4], K)

    # zeros for the degrees an order of the band doesn't have
    coefficient = lm > 0 ? specs_data[lm, k] : zero(eltype(specs_data))
    operands[index] = real(coefficient)
    operands[index + ndegrees] = imag(coefficient)
end

# SPECTRAL TO GRID, step 3: one thread per (ring, order) of `jm_indices` and layer, as the kernel without bands
@kernel inbounds = true function combine_rings_kernel!(
        g_north,                    # output, scratch memory for the Fourier transform, northern rings
        g_south,                    # and southern rings
        results,                    # input, results Y of all bands
        ring_rows,                  # (ring, order, band or 0, ring index, order index - 1) per row
        band_layout,                # (operand offset, degrees, result offset, rings, orders) per band
        lon_offsets,                # longitude offset rotation per (m, j)
        coslat⁻¹,                   # inverse cosine of latitude per ring
        K,                          # number of layers of this transform
        unscale_coslat,             # unscale by the cosine of latitude?
    )
    row, k = @index(Global, NTuple)
    j = ring_rows[row, 1]
    m = ring_rows[row, 2]
    b = ring_rows[row, 3]

    if b > 0
        nrings = band_layout[b, 4]
        even_index = band_index(band_layout[b, 3], nrings, ring_rows[row, 4], k, ring_rows[row, 5], K)
        odd_index = even_index + nrings * 2 * K * band_layout[b, 5]     # parity is the outer batch dimension
        even = Complex(results[even_index], results[even_index + nrings])   # e_m(φ_j), l - m even
        odd = Complex(results[odd_index], results[odd_index + nrings])      # o_m(φ_j), l - m odd

        # CORRECT FOR LONGITUDE OFFSETTS (if grid points don't start at 0°E), unscale by cosine of latitude
        o = lon_offsets[m, j]
        o = unscale_coslat ? coslat⁻¹[j] * o : o
        g_north[m, k, j] = o * (even + odd)     # g_m(φ_j) = e_m(φ_j) + o_m(φ_j)
        g_south[m, k, j] = o * (even - odd)     # g_m(-φ_j) = e_m(φ_j) - o_m(φ_j)
    else
        # the zeros the Fourier transform reads for the frequencies beyond the Legendre shortcut
        g_north[m, k, j] = zero(eltype(g_north))
        g_south[m, k, j] = zero(eltype(g_south))
    end
end

# GRID TO SPECTRAL, step 1: one thread per (ring, order) of all bands and layer
@kernel inbounds = true function symmetrize_rings_kernel!(
        results,                    # output, results Y of all bands (the operands of this direction)
        f_north,                    # input, Fourier-transformed northern rings
        f_south,                    # and southern rings
        result_rows,                # (ring, order or 0, band, ring index, order index - 1) per row
        band_layout,                # (operand offset, degrees, result offset, rings, orders) per band
        lon_offsets,                # longitude offset rotation per (m, j)
        solid_angles,               # solid angle per ring
        K,                          # number of layers of this transform
    )
    row, k = @index(Global, NTuple)
    j = result_rows[row, 1]
    m = result_rows[row, 2]
    b = result_rows[row, 3]
    nrings = band_layout[b, 4]
    even_index = band_index(band_layout[b, 3], nrings, result_rows[row, 4], k, result_rows[row, 5], K)
    odd_index = even_index + nrings * 2 * K * band_layout[b, 5]

    even = zero(eltype(f_north))    # zeros where the ring doesn't have the order: the product reads them
    odd = zero(eltype(f_north))
    if m > 0
        # SOLID ANGLE ΔΩ_j = 2π w_j / N_j (with the quadrature weight w_j) and LONGITUDE OFFSET, the complex
        # conjugate rotating back to the prime meridian
        ΔΩ_rotated = solid_angles[j] * conj(lon_offsets[m, j])
        north, south = f_north[m, k, j], f_south[m, k, j]     # f̂_m(φ_j), f̂_m(-φ_j)
        even = ΔΩ_rotated * (north + south)                   # for l - m even, in F̂_m^+
        odd = ΔΩ_rotated * (north - south)                    # for l - m odd, in F̂_m^-
    end
    results[even_index] = real(even)
    results[even_index + nrings] = imag(even)
    results[odd_index] = real(odd)
    results[odd_index + nrings] = imag(odd)
end

# GRID TO SPECTRAL, step 3: one thread per (degree, order, parity) of all bands and layer, the padding idle,
# so that every coefficient is written by one thread
@kernel inbounds = true function pack_band_coefficients_kernel!(
        specs_data,                 # output, packed spherical harmonic coefficients
        operands,                   # input, operands X of all bands (the results of this direction)
        operand_rows,               # (lm or 0, band, degree index, order × parity index - 1) per row
        band_layout,                # (operand offset, degrees, result offset, rings, orders) per band
        K,                          # number of layers of this transform
        add,                        # accumulate onto `specs_data` instead of overwriting it?
    )
    row, k = @index(Global, NTuple)
    lm = operand_rows[row, 1]
    if lm > 0
        b = operand_rows[row, 2]
        ndegrees = band_layout[b, 2]
        index = band_index(band_layout[b, 1], ndegrees, operand_rows[row, 3], k, operand_rows[row, 4], K)
        coefficient = Complex(operands[index], operands[index + ndegrees])
        specs_data[lm, k] = add ? specs_data[lm, k] + coefficient : coefficient
    end
end

"""$(TYPEDSIGNATURES)
Inverse Legendre transform in bands of orders with kernels and `NNlib.batched_mul!`, see the comment
above. Called from `_legendre!` if `S.legendre_bands` is not `nothing`, with the same arguments."""
function _legendre_bands!(
        g_north::AbstractArray{<:Complex, 3},       # Legendre-transformed output, northern latitudes
        g_south::AbstractArray{<:Complex, 3},       # and southern latitudes
        specs::LowerTriangularArray,                # input: spherical harmonic coefficients
        S::SpectralTransform,                       # precomputed transform
        unscale_coslat::Bool,                       # unscale by cosine of latitude on the fly?
    )
    (; legendre_bands, architecture) = S
    (; operands, results, operand_rows, ring_rows, band_layout) = legendre_bands.workspace
    K = size(specs, 2)                  # layers of this transform, may be fewer than S.nlayers

    @boundscheck ismatching(S, specs) || throw(DimensionMismatch(S, specs))
    @boundscheck (
        size(g_north) == size(g_south) && size(g_north, 1) == S.nfreq_max &&
            size(g_north, 3) == S.grid.nlat_half && size(g_north, 2) >= K
    ) || throw(DimensionMismatch(S, specs))

    launch!(
        architecture, ArrayWorkOrder, (size(operand_rows, 1), K), gather_band_coefficients_kernel!,
        operands, specs.data, operand_rows, band_layout, K
    )

    for b in eachindex(legendre_bands.bands)
        P, X, Y = band_arrays(legendre_bands, b, K)
        NNlib.batched_mul!(Y, P, X)
    end

    launch!(
        architecture, ArrayWorkOrder, (size(ring_rows, 1), K), combine_rings_kernel!,
        g_north, g_south, results, ring_rows, band_layout, S.lon_offsets, S.coslat⁻¹, K, unscale_coslat
    )
    return nothing
end

"""$(TYPEDSIGNATURES)
(Forward) Legendre transform in bands of orders with kernels and `NNlib.batched_mul!`, see the comment
above. Called from `_legendre!` if `S.legendre_bands` is not `nothing`, with the same arguments."""
function _legendre_bands!(                  # GRID TO SPECTRAL
        specs::LowerTriangularArray,            # Fourier and Legendre-transformed output
        f_north::AbstractArray{<:Complex, 3},   # Fourier-transformed input, northern latitudes
        f_south::AbstractArray{<:Complex, 3},   # and southern latitudes
        S::SpectralTransform,                   # precomputed transform
        add::Bool,                              # accumulate onto `specs` instead of overwriting it?
    )
    (; legendre_bands, architecture) = S
    (; operands, results, operand_rows, result_rows, band_layout) = legendre_bands.workspace
    K = size(specs, 2)                  # layers of this transform, may be fewer than S.nlayers

    @boundscheck ismatching(S, specs) || throw(DimensionMismatch(S, specs))
    @boundscheck (
        size(f_north) == size(f_south) && size(f_north, 1) == S.nfreq_max &&
            size(f_north, 3) == S.grid.nlat_half && size(f_north, 2) >= K
    ) || throw(DimensionMismatch(S, specs))

    launch!(
        architecture, ArrayWorkOrder, (size(result_rows, 1), K), symmetrize_rings_kernel!,
        results, f_north, f_south, result_rows, band_layout, S.lon_offsets, S.solid_angles, K
    )

    for b in eachindex(legendre_bands.bands)
        P, X, Y = band_arrays(legendre_bands, b, K)
        NNlib.batched_mul!(X, NNlib.batched_transpose(P), Y)
    end
    
    launch!(
        architecture, ArrayWorkOrder, (size(operand_rows, 1), K), pack_band_coefficients_kernel!,
        specs.data, operands, operand_rows, band_layout, K, add
    )
    return nothing
end
