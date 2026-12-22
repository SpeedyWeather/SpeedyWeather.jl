using AssociatedLegendrePolynomials: Plm

# toy grid with 4 points per ring and rings at latitudes 90, 30, -30, -90 degrees
struct PolarToyGrid <: AbstractGrid{CPU}
    nlat_half::Int
end
RingGrids.nonparametric_type(::Type{<:PolarToyGrid}) = PolarToyGrid
RingGrids.get_nlat(::Type{<:PolarToyGrid}, nlat_half::Integer) = 4
RingGrids.eachring(::Type{<:PolarToyGrid}, nlat_half::Integer) = [(4(j - 1) + 1):(4j) for j in 1:4]
RingGrids.get_londlatds(::Type{<:PolarToyGrid}, nlat_half::Integer) = (repeat([0.0, 90, 180, 270], 4), repeat([90.0, 30, -30, -90], inner = 4))

# area-weighted relative L2 error of the stencil's Laplacian (unit sphere, unit diffusivity) of the real spherical harmonic
# Y_l^m = P_l^m(sin φ) cos(mλ) against the analytic -l(l+1) Y_l^m
# Test uses ∫_cell ∇²T dA = ∮_boundary (∂T/∂n) ds; LHS: spectral, RHS: FVM
function laplacian_error(Grid, nlat_half, l, m)
    grid = Grid(nlat_half)
    columns, weights, area = diffusion_stencil(grid)       # dT = sum_m weights T[columns] is the Laplacian itself
    londs, latds = RingGrids.get_londlatds(grid)
    Y = [Plm(l, m, sind(φ)) * cosd(m * λ) for (λ, φ) in zip(londs, latds)]
    dY = vec(sum(weights .* Y[columns], dims = 2))
    exact = -l * (l + 1) .* Y
    return sqrt(sum(area .* abs2.(dY .- exact)) / sum(area .* abs2.(exact)))
end

@testset "diffusion_stencil Laplacian of spherical harmonics" begin
    # (Grid, l, m, coarse nlat_half, fine nlat_half, tolerance coarse, tolerance fine), the tolerances are about 1.75 times
    # the errors measured (cell edges follow the solid angles, which makes l=2, m=0 converge more slowly than with midpoint edges). HEALPixGrid is not tested for m=1, where the 4 points per ring next to the poles limit the accuracy
    cases = (
        (FullGaussianGrid, 2, 0, 12, 24, 0.0165, 0.007),
        (FullGaussianGrid, 3, 2, 12, 24, 0.057, 0.027),
        (FullGaussianGrid, 3, 1, 12, 24, 0.025, 0.007),
        (FullGaussianGrid, 8, 5, 12, 24, 0.077, 0.02),
        (OctahedralGaussianGrid, 2, 0, 12, 24, 0.0165, 0.007),
        (OctahedralGaussianGrid, 3, 2, 12, 24, 0.053, 0.025),
        (OctahedralGaussianGrid, 3, 1, 12, 24, 0.025, 0.0066),
        (OctahedralGaussianGrid, 8, 5, 12, 24, 0.099, 0.035),
        (HEALPixGrid, 2, 0, 12, 24, 0.032, 0.016),
        (HEALPixGrid, 3, 2, 12, 24, 0.042, 0.0145),
        (HEALPixGrid, 8, 5, 24, 48, 0.075, 0.019),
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
            # the cells have the area of the solid angles of RingGrids, the integral of the model's global means
            solid_angles = vcat([fill(Ω, length(ring)) for (Ω, ring) in zip(get_solid_angles(grid), RingGrids.eachring(grid))]...)
            @test area ≈ radius^2 .* solid_angles rtol = 1.0e-12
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

            # diffusivity as a function of latitude [˚]: still conservative, uniform stays uniform, nothing from masked cells
            columns_latitude, weights_latitude, _ = diffusion_stencil(grid; weight = fraction, diffusivity = φ -> diffusivity * (2 + sind(φ)), radius)
            tendency_latitude(T) = vec(sum(weights_latitude .* T[columns_latitude], dims = 2))
            dT_latitude = tendency_latitude(T)
            @test !(dT_latitude ≈ dT)
            @test abs(sum(weighted .* dT_latitude)) < 1.0e-12 * sum(weighted .* abs.(dT_latitude))
            @test maximum(abs, tendency_latitude(fill(285.0, npoints))) < 1.0e-12 * 3scale * 285
            @test all(weights_latitude[masked, :] .== 0)
            @test tendency_latitude(T2)[.!masked] ≈ dT_latitude[.!masked]

            # a constant function is the same as a number
            columns_constant, weights_constant, _ = diffusion_stencil(grid; weight = fraction, diffusivity = φ -> diffusivity, radius)
            @test columns_constant == columns
            @test weights_constant ≈ weights

            # a Field as weight gives the same stencil
            field = Field(fraction, grid)
            @test diffusion_stencil(grid; weight = field, diffusivity, radius)[2] == weights
        end
    end

    @testset "Diffusivity as a function of latitude, $Grid" for Grid in (OctahedralGaussianGrid, HEALPixGrid)
        # diffusivity κ = 1 + μ/2 and T = μ with μ = sin(φ) have ∇⋅(κ∇T) = 1/2 - 2μ - 3μ²/2 on the unit sphere
        errors = map((12, 24)) do nlat_half
            grid = Grid(nlat_half)
            columns, weights, area = diffusion_stencil(grid, diffusivity = φ -> 1 + sind(φ) / 2)
            μ = sind.(RingGrids.get_londlatds(grid)[2])
            exact = @. 1 / 2 - 2μ - 3μ^2 / 2
            dT = vec(sum(weights .* μ[columns], dims = 2))
            sqrt(sum(area .* abs2.(dT .- exact)) / sum(area .* abs2.(exact)))
        end
        @test errors[1] < 0.03              # about 1.75 times the larger error of the two grids
        @test errors[2] < 0.6 * errors[1]   # converges with resolution
    end

    @testset "Area equals the solid angles on all ring grids" begin
        for Grid in (
                FullGaussianGrid, FullClenshawGrid, FullHEALPixGrid, FullOctaHEALPixGrid, OctahedralGaussianGrid,
                OctahedralClenshawGrid, HEALPixGrid, OctaHEALPixGrid, OctaminimalGaussianGrid,
            ), nlat_half in (8, 16)
            grid = Grid(nlat_half)
            _, _, area = diffusion_stencil(grid)
            solid_angles = vcat([fill(Ω, length(ring)) for (Ω, ring) in zip(get_solid_angles(grid), RingGrids.eachring(grid))]...)
            @test area ≈ solid_angles rtol = 1.0e-12
        end
    end

    @testset "Errors" begin
        # none of the grids has rings at the poles, so test the check with a toy grid whose first ring is on the north pole
        @test_throws ArgumentError diffusion_stencil(PolarToyGrid(2))
        @test_throws DimensionMismatch diffusion_stencil(FullGaussianGrid(4); weight = ones(3))
    end
end
