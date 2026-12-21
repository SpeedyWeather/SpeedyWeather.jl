@testset "ConstantLandTemperature without NaNs" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    temperature = ConstantLandTemperature(spectral_grid, ocean_temperature = 280)
    model = PrimitiveWetModel(spectral_grid; land = LandModel(spectral_grid; temperature))
    simulation = initialize!(model)
    soil_temperature = get_step(simulation.variables.prognostic.land.soil_temperature, 1)
    @test !any(isnan, soil_temperature)
    @test all(t -> t == 280 || t == 285, soil_temperature)
    run!(simulation, period = Day(1))
    @test !any(isnan, simulation.variables.grid.temperature)
end

@testset "set! 3D function on soil layers" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    model = PrimitiveWetModel(spectral_grid)
    simulation = initialize!(model)
    set!(simulation, soil_temperature = (λ, φ, k) -> 270 + k, namespace = :land)
    soil_temperature = get_step(simulation.variables.prognostic.land.soil_temperature, 1)
    for k in 1:size(soil_temperature, 2)
        @test all(soil_temperature[:, k] .== 270 + k)
    end
end
