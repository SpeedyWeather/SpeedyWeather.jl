# toy grid with 4 points per ring and rings at latitudes 90, 30, -30, -90 degrees
struct PolarToyGrid <: AbstractGrid{CPU}
    nlat_half::Int
end
RingGrids.nonparametric_type(::Type{<:PolarToyGrid}) = PolarToyGrid
RingGrids.get_nlat(::Type{<:PolarToyGrid}, nlat_half::Integer) = 4
RingGrids.eachring(::Type{<:PolarToyGrid}, nlat_half::Integer) = [(4(j - 1) + 1):(4j) for j in 1:4]
RingGrids.get_londlatds(::Type{<:PolarToyGrid}, nlat_half::Integer) = (repeat([0.0, 90, 180, 270], 4), repeat([90.0, 30, -30, -90], inner = 4))

# associated Legendre function P_l^m(x) (any normalization, only used as a shape), by upward recursion in l
function legendre_plm(l, m, x)
    pmm = 1.0
    for i in 1:m
        pmm *= (2i - 1) * sqrt(1 - x^2)
    end
    l == m && return pmm
    pmm1 = x * (2m + 1) * pmm
    for ll in (m + 2):l
        pmm, pmm1 = pmm1, (x * (2ll - 1) * pmm1 - (ll + m - 1) * pmm) / (ll - m)
    end
    return pmm1
end

# area-weighted relative L2 error of the stencil's Laplacian (unit sphere, unit diffusivity) of the real spherical harmonic
# Y_l^m = P_l^m(sin φ) cos(mλ) against the analytic -l(l+1) Y_l^m
# Test uses ∫_cell ∇²T dA = ∮_boundary (∂T/∂n) ds; LHS: spectral, RHS: FVM
function laplacian_error(Grid, nlat_half, l, m)
    grid = Grid(nlat_half)
    columns, weights, area = diffusion_stencil(grid)       # dT = sum_m weights T[columns] is the Laplacian itself
    londs, latds = RingGrids.get_londlatds(grid)
    Y = [legendre_plm(l, m, sind(φ)) * cosd(m * λ) for (λ, φ) in zip(londs, latds)]
    dY = vec(sum(weights .* Y[columns], dims = 2))
    exact = -l * (l + 1) .* Y
    return sqrt(sum(area .* abs2.(dY .- exact)) / sum(area .* abs2.(exact)))
end

@testset "diffusion_stencil Laplacian of spherical harmonics" begin
    # (Grid, l, m, coarse nlat_half, fine nlat_half, tolerance coarse, tolerance fine), the tolerances are about 1.75 times
    # the errors measured. HEALPixGrid is not tested for m=1, where the 4 points per ring next to the poles limit the accuracy
    cases = (
        (FullGaussianGrid, 2, 0, 12, 24, 0.0145, 0.004),
        (FullGaussianGrid, 3, 2, 12, 24, 0.057, 0.027),
        (FullGaussianGrid, 3, 1, 12, 24, 0.024, 0.007),
        (FullGaussianGrid, 8, 5, 12, 24, 0.077, 0.02),
        (OctahedralGaussianGrid, 2, 0, 12, 24, 0.0145, 0.004),
        (OctahedralGaussianGrid, 3, 2, 12, 24, 0.053, 0.025),
        (OctahedralGaussianGrid, 3, 1, 12, 24, 0.023, 0.0061),
        (OctahedralGaussianGrid, 8, 5, 12, 24, 0.099, 0.035),
        (HEALPixGrid, 2, 0, 12, 24, 0.02, 0.0051),
        (HEALPixGrid, 3, 2, 12, 24, 0.052, 0.02),
        (HEALPixGrid, 8, 5, 24, 48, 0.075, 0.02),
    )
    for (Grid, l, m, coarse, fine, tolerance_coarse, tolerance_fine) in cases
        error_coarse = laplacian_error(Grid, coarse, l, m)
        error_fine = laplacian_error(Grid, fine, l, m)
        @testset "$Grid, l=$l, m=$m" begin
            @test error_coarse < tolerance_coarse
            @test error_fine < tolerance_fine
            @test error_fine < 0.6 * error_coarse               # converges with resolution
        end
    end
end

@testset "diffusion_stencil" begin
    for Grid in (FullGaussianGrid, OctahedralGaussianGrid, HEALPixGrid)
        grid = Grid(8)
        npoints = RingGrids.get_npoints(grid)
        radius = 6.371e6
        diffusivity = 2.0e4

        @testset "$Grid, no mask" begin
            columns, weights, area = diffusion_stencil(grid; diffusivity, radius)
            @test size(columns) == size(weights)
            @test size(columns, 1) == length(area) == npoints
            @test all(area .> 0)
            @test sum(area) ≈ 4π * radius^2 rtol = 1.0e-10
            scale = maximum(sum(abs, weights, dims = 2))
            @test all(abs.(sum(weights, dims = 2)) .< 1.0e-12 * scale)        # rows sum to zero

            # tendency of a field T is dT[i] = sum_m weights[i, m] * T[columns[i, m]]
            T = 280 .+ 10 .* rand(npoints)
            tendency(T) = vec(sum(weights .* T[columns], dims = 2))
            dT = tendency(T)
            @test abs(sum(area .* dT)) < 1.0e-12 * sum(area .* abs.(dT))      # conservative
            @test any(dT .!= 0)
            @test maximum(abs, tendency(fill(285.0, npoints))) < 1.0e-12 * scale * 285    # uniform stays uniform

            # defaults are the unit sphere with unit diffusivity, weights scale with diffusivity / radius²
            _, weights_unit, area_unit = diffusion_stencil(grid)
            @test weights ≈ weights_unit .* diffusivity ./ radius^2
            @test area ≈ area_unit .* radius^2
        end

        @testset "$Grid, random mask" begin
            fraction = clamp.(1.5 .* rand(npoints) .- 0.25, 0, 1)             # fully masked, partly and fully active cells
            fraction[1:3] .= 0
            fraction[end] = 0
            masked = fraction .== 0
            @test any(masked) && any(.!masked)
            columns, weights, area = diffusion_stencil(grid; weight = fraction, diffusivity, radius)
            scale = maximum(sum(abs, weights, dims = 2))
            @test all(abs.(sum(weights, dims = 2)) .< 1.0e-12 * scale)

            T = 280 .+ 10 .* rand(npoints)
            tendency(T) = vec(sum(weights .* T[columns], dims = 2))
            dT = tendency(T)
            weighted = area .* fraction
            @test abs(sum(weighted .* dT)) < 1.0e-12 * sum(weighted .* abs.(dT))
            @test maximum(abs, tendency(fill(285.0, npoints))) < 1.0e-12 * scale * 285

            # masked cells: zero weights, zero tendency, and they do not influence the others
            @test all(weights[masked, :] .== 0)
            @test all(dT[masked] .== 0)
            T2 = copy(T)
            T2[masked] .= NaN
            @test tendency(T2)[.!masked] ≈ dT[.!masked]

            # a Field as weight gives the same stencil
            field = Field(fraction, grid)
            @test diffusion_stencil(grid; weight = field, diffusivity, radius)[2] == weights
        end
    end

    @testset "Errors" begin
        # none of the grids has rings at the poles, so test the check with a toy grid whose first ring is on the north pole
        @test_throws ArgumentError diffusion_stencil(PolarToyGrid(2))
        @test_throws DimensionMismatch diffusion_stencil(FullGaussianGrid(4); weight = ones(3))
    end
end
