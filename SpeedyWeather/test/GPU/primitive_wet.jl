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

# The transforms in bands are off with AMDGPU: its batched products are wrong for the bands beyond the first,
# see SpeedyTransformsAMDGPUExt
on_amdgpu = !isnothing(Base.get_extension(SpeedyWeather.SpeedyTransforms, :SpeedyTransformsAMDGPUExt))

on_amdgpu || @testset "GPU PrimitiveWetModel (Legendre transform in bands of orders)" begin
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

@testset "GPU PrimitiveWetModel (Fourier transform as truncated DFT in bands of rings)" begin
    # the Fourier transform as batched matrix products per band of rings (`dft_bands`) in a model, in place of
    # FFTs: transforms of all batch sizes of a time step, on the variables that are views into their fused
    # parents; and the same model with FFTs (`dft_bands = 0`), only that with AMDGPU (`on_amdgpu` above)
    spectral_grid = SpectralGrid(truncation = 33, nlayers = 8, architecture = SpeedyWeather.GPU())
    @testset for dft_bands in (on_amdgpu ? (0,) : (2, 0))
        spectral_transform = SpectralTransform(spectral_grid; dft_bands)
        @test isnothing(spectral_transform.dft_bands) == (dft_bands == 0)
        model = PrimitiveWetModel(spectral_grid; spectral_transform)
        simulation = initialize!(model)
        run!(simulation, steps = 3)
        @test simulation.model.feedback.nans_detected == false
        @test all(isfinite, on_architecture(SpeedyWeather.CPU(), simulation.variables.grid.temperature.data))
    end
end

@testset "GPU PrimitiveWetModel (default construction, WhichTransform)" begin
    # No component overrides: this is the path a plain `PrimitiveWetModel(spectral_grid)` on GPU
    # actually takes. `WhichTransform` picks the `SpectralTransform` at every resolution, also on GPUs
    # (where it used to be the `MatrixSpectralTransform` up to T100).
    arch = SpeedyWeather.GPU()
    spectral_grid = SpectralGrid(architecture = arch)
    model = PrimitiveWetModel(spectral_grid)
    @test model.spectral_transform isa SpectralTransform
    @test SpeedyWeather.WhichTransform(SpectralGrid(truncation = 64, architecture = arch)) isa SpectralTransform
    simulation = Simulation(model)
    run!(simulation, steps = 3)

    @test simulation.model.feedback.nans_detected == false
end
