# The sea ice climatology on Reactant: the monthly concentration interpolated onto the model grid in
# `initialize!` (`@maybe_jit`) and its interpolation in time compiled with a traced clock

function sea_ice_climatology_model(architecture)
    spectral_grid = SpectralGrid(; architecture, nlayers = 8, truncation = TRUNCATION)
    sea_ice = SeasonalSeaIceClimatology(spectral_grid)
    return PrimitiveDryModel(
        spectral_grid; sea_ice, spectral_transform = MatrixSpectralTransform(spectral_grid), feedback = nothing,
        model_kwargs(PrimitiveDryModel, spectral_grid)...,
    )
end

@testset "SeasonalSeaIceClimatology (Reactant)" begin
    time = DateTime(2000, 3, 16)    # mid-month, between two months
    simulation_cpu = initialize!(sea_ice_climatology_model(SpeedyWeather.CPU()); time)
    simulation = initialize!(sea_ice_climatology_model(ReactantDevice()); time)
    concentration(simulation) = Array(simulation.variables.prognostic.ocean.sea_ice_concentration.data)

    monthly = Array(simulation.model.sea_ice.monthly_concentration.data)
    @test monthly ≈ simulation_cpu.model.sea_ice.monthly_concentration.data
    @test concentration(simulation) ≈ concentration(simulation_cpu)

    # the time step compiled on its own rewrites the concentration
    simulation.variables.prognostic.ocean.sea_ice_concentration.data .= 0
    # (not the whole model's time step, which compiles for minutes)
    @jit SpeedyWeather.timestep!(simulation.variables, simulation.model.sea_ice, simulation.model)
    @test concentration(simulation) ≈ concentration(simulation_cpu)
    @test all(0 .<= concentration(simulation) .<= 1)
end
