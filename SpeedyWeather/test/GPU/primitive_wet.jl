@testset "GPU PrimitiveWetModel (with SpectralTransform)" begin
    arch = SpeedyWeather.GPU()
    tmp_output_path = mktempdir(pwd(), prefix = "tmp_gpu_netcdf_")

    # includes particles to test GPU particle advection and output on GPU
    spectral_grid = SpectralGrid(truncation = 33, nlayers = 8, architecture = arch)
    spectral_transform = SpectralTransform(spectral_grid)
    particle_advection = ParticleAdvection2D(spectral_grid, nparticles = 10, layer = 1)
    random_process = SpectralAR1Process(spectral_grid)
    sppt = StochasticallyPerturbedParameterizationTendencies(spectral_grid)
    output = NetCDFOutput(spectral_grid, PrimitiveWet, path = tmp_output_path, id = "gpu-netcdf")
    model = PrimitiveWetModel(spectral_grid; spectral_transform, output, particle_advection, random_process, stochastic_physics = sppt)
    simulation = initialize!(model)
    run!(simulation, steps = 3, output = true)

    @test simulation.model.feedback.nans_detected == false
    @test isfile(joinpath(output.run_path, output.filename))

    # the default precipitation diagnostics (see `PrecipitationDiagnostics`) accumulate on GPU
    for name in (:rain_large_scale, :snow_large_scale, :rain_convection, :snow_convection)
        accumulated = on_architecture(SpeedyWeather.CPU(), getproperty(simulation.variables.output, name))
        @test all(isfinite, accumulated)
        @test all(>=(0), accumulated)
    end
end

@testset "GPU PrimitiveWetModel (Legendre transform in bands of orders)" begin
    # the Legendre transform as batched matrix products per band of orders (`legendre_bands`) in a model:
    # transforms of all batch sizes of a time step, on the variables that are views into their fused parents
    spectral_grid = SpectralGrid(truncation = 33, nlayers = 8, architecture = SpeedyWeather.GPU())
    spectral_transform = SpectralTransform(spectral_grid; legendre_bands = 2)
    @test length(spectral_transform.legendre_bands.bands) == 2
    model = PrimitiveWetModel(spectral_grid; spectral_transform)
    simulation = initialize!(model)
    run!(simulation, steps = 3)
    @test simulation.model.feedback.nans_detected == false
    @test all(isfinite, on_architecture(SpeedyWeather.CPU(), simulation.variables.grid.temperature.data))
end

@testset "GPU PrimitiveWetModel (default construction, WhichTransform)" begin
    # No component overrides: at the default truncation this lets `WhichTransform`
    # pick `MatrixSpectralTransform` (as it does for any truncation <= 64 on GPU),
    # unlike the testset above which forces `SpectralTransform` explicitly. This is
    # the path a plain `PrimitiveWetModel(spectral_grid)` on GPU actually takes.
    arch = SpeedyWeather.GPU()
    spectral_grid = SpectralGrid(architecture = arch)
    model = PrimitiveWetModel(spectral_grid)
    @test model.spectral_transform isa SpeedyWeather.SpeedyTransforms.MatrixSpectralTransform
    simulation = Simulation(model)
    run!(simulation, steps = 3)

    @test simulation.model.feedback.nans_detected == false
end
