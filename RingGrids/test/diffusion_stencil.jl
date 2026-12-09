# toy grid with 4 points per ring and rings at latitudes 90, 30, -30, -90 degrees
struct PolarToyGrid <: AbstractGrid{CPU}
    nlat_half::Int
end
RingGrids.nonparametric_type(::Type{<:PolarToyGrid}) = PolarToyGrid
RingGrids.get_nlat(::Type{<:PolarToyGrid}, nlat_half::Integer) = 4
RingGrids.eachring(::Type{<:PolarToyGrid}, nlat_half::Integer) = [(4(j - 1) + 1):(4j) for j in 1:4]
RingGrids.get_londlatds(::Type{<:PolarToyGrid}, nlat_half::Integer) = (repeat([0.0, 90, 180, 270], 4), repeat([90.0, 30, -30, -90], inner = 4))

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
