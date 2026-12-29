"""$(TYPEDSIGNATURES)
The Gaussian weights for a Gaussian grid (full or octahedral) of size `nlat_half`.
Gaussian weights are of length `nlat`, i.e. a vector for every latitude ring, pole to pole.
`sum(gaussian_weights(nlat_half))` is always `2` as ``∫_0^π \\sin x dx = 2`` (colatitudes),
or equivalently ``∫_{-π/2}^{π/2} \\cos x dx`` (latitudes).

Integration (and therefore the spectral transform) is _exact_ (only rounding errors)
when using Gaussian grids provided that `nlat >= 3(T + 1)/2`, meaning that a grid resolution
of at least 96x48 (nlon x nlat) is sufficient for an exact transform with a T=31 spectral
truncation."""
gaussian_weights(nlat_half::Integer) = FastGaussQuadrature.gausslegendre(2nlat_half)[2]


"""$(TYPEDSIGNATURES)
The Clenshaw-Curtis weights for a Clenshaw grid (full or octahedral) of size `nlat_half`.
Clenshaw-Curtis weights are of length `nlat`, i.e. a vector for every latitude ring, pole to pole.
`sum(clenshaw_curtis_weights(nlat_half))` is always `2` as ``∫_0^π \\sin x dx = 2`` (colatitudes),
or equivalently ``∫_{-π/2}^{π/2} \\cos x dx`` (latitudes).

Integration (and therefore the spectral transform) is _exact_ (only rounding errors)
when using Clenshaw grids provided that `nlat >= 2(T + 1)`, meaning that a grid resolution
of at least 128x64 (nlon x nlat) is sufficient for an exact transform with a T=31 spectral
truncation."""
function clenshaw_curtis_weights(nlat_half::Integer)
    nlat = get_nlat(FullClenshawGrid, nlat_half)
    θs = get_colat(FullClenshawGrid, nlat_half)
    return [4sin(θj) / (nlat + 1) * sum([sin(p * θj) / p for p in 1:2:nlat]) for θj in θs]
end

"""$(TYPEDSIGNATURES)
The equal-area weights used for the HEALPix grids (original or OctaHEALPix) of size `nlat_half`.
The weights are of length `nlat`, i.e. a vector for every latitude ring, pole to pole.
`sum(equal_area_weights(nlat_half))` is always `2` as ``∫_0^π \\sin x dx = 2`` (colatitudes),
or equivalently ``∫_{-π/2}^{π/2} \\cos x dx`` (latitudes). Integration (and therefore the
spectral transform) is not exact with these grids but errors reduce for higher resolution."""
function equal_area_weights(Grid::Type{<:AbstractGrid}, nlat_half::Integer)
    nlat = get_nlat(Grid, nlat_half)
    npoints = get_npoints(Grid, nlat_half)
    weights = zeros(nlat)
    for j in 1:nlat
        nlon = get_nlon_per_ring(Grid, nlat_half, j)
        weights[j] = 2nlon / npoints
    end
    return weights
end

const HEALPixFamily = Union{HEALPixGrid, FullHEALPixGrid}
const OctaHEALPixFamily = Union{OctaHEALPixGrid, FullOctaHEALPixGrid}

"""$(TYPEDSIGNATURES)
Default maximum degree for [`ring_weights`](@ref): the largest even integer not larger than `1.75 nlat_half`
for the HEALPix grids and `1.6 nlat_half` for the OctaHEALPix grids (and their full counterparts). Much larger
degrees make the weights large and negative at high resolution, earlier so for the OctaHEALPix grids.
Throws an `ArgumentError` for other grids."""
default_ring_weights_degree(::Type{<:HEALPixFamily}, nlat_half::Integer) = 2 * (7 * nlat_half ÷ 8)
default_ring_weights_degree(::Type{<:OctaHEALPixFamily}, nlat_half::Integer) = 2 * (4 * nlat_half ÷ 5)
default_ring_weights_degree(Grid::Type{<:AbstractGrid}, nlat_half::Integer) =
    throw(ArgumentError("Ring weights are only defined for HEALPix and OctaHEALPix grids, not $Grid."))

"""$(TYPEDSIGNATURES)
Ring weights for the HEALPix grids (original or OctaHEALPix, and their full counterparts) of size `nlat_half`:
the equal-area weights ``w⁰_j`` (see [`equal_area_weights`](@ref)) corrected to ``w_j = w⁰_j (1 + δ_j)`` such that
the Legendre polynomials ``P_l(\\sin φ)``, ``l = 0, 2, ...,`` `degree`, are integrated exactly (up to rounding errors),
with the smallest ``Σ_j w⁰_j δ_j²``. The weights are of length `nlat`, i.e. a vector for every latitude ring, pole
to pole, north-south symmetric, and sum up to `2` as the other quadrature weights. Odd degrees are integrated exactly
due to the symmetry.

The equal-area weights are not exact for the Legendre transform, with errors concentrating at the poles.
HEALPix's own software (Górski et al. 2005) distributes ring weights for the same purpose, although their
definition may differ from this one (to be checked). Throws an `ArgumentError` for other grids, if `degree` is
too large for the number of rings, or if not all weights are positive."""
function ring_weights(
        Grid::Type{<:AbstractGrid}, nlat_half::Integer;
        degree::Integer = default_ring_weights_degree(Grid, nlat_half),
    )
    Grid <: Union{HEALPixFamily, OctaHEALPixFamily} ||
        throw(ArgumentError("Ring weights are only defined for HEALPix and OctaHEALPix grids, not $Grid."))

    # equal-area weights are only defined by the reduced grids, their full counterparts share the latitudes
    ReducedGrid = Grid <: HEALPixFamily ? HEALPixGrid : OctaHEALPixGrid
    w0 = equal_area_weights(ReducedGrid, nlat_half)[1:nlat_half]    # northern hemisphere incl Equator
    z = cos.(get_colat(Grid, nlat_half)[1:nlat_half])               # sin(latitude)
    nlat = get_nlat(Grid, nlat_half)

    # one equation per even degree, odd degrees vanish due to the north-south symmetry
    ndegrees = degree ÷ 2 + 1
    (degree >= 0 && ndegrees <= nlat_half) || throw(
        ArgumentError(
            "degree = $degree has to be non-negative and smaller than 2nlat_half = $(2nlat_half)."
        )
    )

    # P[i, j]: orthonormalized Legendre polynomial of degree 2(i-1) on ring j, three-term recurrence
    P = zeros(ndegrees, nlat_half)
    for (j, x) in enumerate(z)
        p_previous, p = 0.0, 1.0                            # degrees l-1 and l
        for l in 0:degree
            if iseven(l)
                P[l ÷ 2 + 1, j] = sqrt(l + 1 / 2) * p
            end
            p_next = ((2l + 1) * x * p - l * p_previous) / (l + 1)
            p_previous, p = p, p_next
        end
    end

    # every ring counts twice (both hemispheres), except for the Equator ring if there is only one
    multiplicity = fill(2.0, nlat_half)
    if isodd(nlat)
        multiplicity[end] = 1
    end
    b = zeros(ndegrees)
    b[1] = 2 * sqrt(1 / 2)                                  # only P_0 has a non-zero integral

    # solve for y = s δ to obtain the smallest Σ w⁰ δ² from the minimum-norm solution
    s = sqrt.(w0 .* multiplicity)
    A = P .* s'
    residual = b - P * (w0 .* multiplicity)

    # minimum-norm solution from A' = QR: LAPACK's default SVD fails for some grid sizes
    F = LinearAlgebra.qr(A')
    R = LinearAlgebra.UpperTriangular(F.R)
    R_min, R_max = extrema(abs, LinearAlgebra.diag(R))
    # throw for R_min ≤ ϵ × R_max or NaN
    ϵ = eps(Float64) * nlat_half
    R_min > ϵ * R_max || throw(
        ArgumentError(
            "degree = $degree is too large for the number of rings, the system is rank deficient."
        )
    )
    y = F.Q * [R' \ residual; zeros(nlat_half - ndegrees)]
    w = w0 .* (1 .+ y ./ s)
    all(wj -> isfinite(wj) && wj > 0, w) ||
        throw(ArgumentError("Not all ring weights are positive for degree = $degree, reduce the degree."))

    return [w[min(j, nlat + 1 - j)] for j in 1:nlat]        # mirror onto the southern hemisphere
end

# SOLID ANGLES ΔΩ = sinθ Δθ Δϕ
get_solid_angles(Grid::Type{<:AbstractGrid}, nlat_half::Integer) =
    get_quadrature_weights(Grid, nlat_half) .* (2π ./ get_nlons(Grid, nlat_half))
get_solid_angles(Grid::Type{<:Union{HEALPixGrid, OctaHEALPixGrid}}, nlat_half::Integer) =
    4π / get_npoints(Grid, nlat_half) * ones(get_nlat(Grid, nlat_half))
