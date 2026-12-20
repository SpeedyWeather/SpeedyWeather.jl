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

@testset "GPU surface longwave over sea ice matches CPU" begin
    # the ocean surface emission over sea ice dispatches on the sea ice model, which therefore is a core
    # component available inside the GPU kernels: GPU and CPU give the same emission (Float32 round-off),
    # with ThermodynamicSeaIce also the same ice surface balance (ice surface temperature, conduction, top melt)
    function set_points!(field, values)     # values per grid point, the same on every layer and step
        data = Array(field.data)
        data .= reshape(values, :, ntuple(_ -> 1, ndims(data) - 1)...)
        return copyto!(field.data, data)
    end

    function ocean_longwave(arch, Longwave, SeaIce)
        spectral_grid = SpectralGrid(truncation = 32, nlayers = 8, architecture = arch)
        radiation = Radiation(spectral_grid; longwave = Longwave(spectral_grid))
        sea_ice = SeaIce === ThermodynamicSeaIce ? ThermodynamicSeaIce(spectral_grid) : SeaIce()
        model = PrimitiveWetModel(spectral_grid; radiation, sea_ice, parameterizations = (:radiation,))
        initialize!(model.radiation, model)
        vars = Variables(model)

        npoints = spectral_grid.npoints
        x = (0:(npoints - 1)) ./ npoints
        temperature = Array(vars.grid.temperature.data)
        for k in 1:spectral_grid.nlayers
            temperature[:, k, :] .= 210 + 10 * (k - 1)
        end
        copyto!(vars.grid.temperature.data, temperature)
        vars.grid.humidity .= 0.003f0             # Float32 literals: no Float64 on Metal
        vars.parameterizations.surface_pressure .= 1.0f5
        vars.tendencies.grid.temperature .= 0.0f0
        vars.prognostic.land.soil_temperature .= 280.0f0
        set_points!(vars.prognostic.ocean.sea_surface_temperature, Float32.(265 .+ 30 .* x))
        set_points!(vars.parameterizations.surface_air_temperature, Float32.(230 .+ 50 .* reverse(x)))
        ice = Float32.(ifelse.(isodd.(1:npoints), x, 0))        # sea ice on every other point
        set_points!(vars.prognostic.ocean.sea_ice_concentration, ice)
        if sea_ice isa ThermodynamicSeaIce      # its prognostic variables: the volume and the ice surface temperature
            set_points!(vars.prognostic.ocean.sea_ice_volume, ice .* sea_ice.initial_thickness)
            set_points!(vars.prognostic.ocean.sea_ice_surface_temperature, Float32.(235 .+ 35 .* x))
        end

        SpeedyWeather.column_parameterizations!(vars, model)
        balance = nothing
        if sea_ice isa ThermodynamicSeaIce      # then the ice surface balance with radiation and exchange with the air
            p = vars.parameterizations
            p.surface_shortwave_down .= 100.0f0
            vars.grid.humidity .= 3.0f-4
            # the exchange with the air over the ice is recomputed from this step's drag, density and wind
            SpeedyWeather.sea_ice_surface_temperature!(vars, sea_ice, model)
            balance = Array.((vars.prognostic.ocean.sea_ice_surface_temperature.data, p.ocean.sea_ice_top_melt.data))
        end
        return Array(vars.parameterizations.ocean.surface_longwave_up), ice, balance
    end

    @testset for Longwave in (OneBandLongwave, JeevanjeeRadiation), SeaIce in (PrescribedSeaIce, ThermodynamicSeaIce)
        cpu, ice, T_i_cpu = ocean_longwave(SpeedyWeather.CPU(), Longwave, SeaIce)
        gpu, _, T_i_gpu = ocean_longwave(SpeedyWeather.GPU(), Longwave, SeaIce)
        @test all(isfinite, gpu)
        @test gpu ≈ cpu rtol = 1.0e-5
        if SeaIce === ThermodynamicSeaIce       # ice surface balance (Newton): temperature, conduction, top melt
            for (g, c) in zip(T_i_gpu, T_i_cpu)
                @test g[ice .> 0] ≈ c[ice .> 0] rtol = 1.0e-5 atol = 1.0e-2     # top melt: Newton residual only
            end
        end
    end
end

@testset "GPU surface fluxes and drag over sea ice match CPU" begin
    # the tiled sensible and latent heat fluxes and the drag over sea ice (ThermodynamicSeaIce) on GPU and CPU
    function set_points!(field, values)     # values per grid point, the same on every layer and step
        data = Array(field.data)
        data .= reshape(values, :, ntuple(_ -> 1, ndims(data) - 1)...)
        return copyto!(field.data, data)
    end

    function surface_fluxes(arch)
        spectral_grid = SpectralGrid(truncation = 32, nlayers = 8, architecture = arch)
        sea_ice = ThermodynamicSeaIce(spectral_grid)
        parameterizations = (:boundary_layer, :surface_heat_flux, :surface_humidity_flux)
        model = PrimitiveWetModel(spectral_grid; sea_ice, parameterizations)
        simulation = initialize!(model)
        vars = simulation.variables

        npoints = spectral_grid.npoints
        x = (0:(npoints - 1)) ./ npoints
        temperature = Array(vars.grid.temperature.data)
        for k in 1:spectral_grid.nlayers
            temperature[:, k, :] .= 210 + 8 * (k - 1)
        end
        copyto!(vars.grid.temperature.data, temperature)
        vars.grid.humidity .= 0.001f0                     # Float32 literals: no Float64 on Metal
        vars.grid.u .= 5.0f0
        vars.grid.v .= 2.0f0
        # lowermost layer 800 m above the surface (the geopotential is only computed in a time step)
        orography = Array(model.orography.orography.data)
        geopotential = Array(vars.dynamics.geopotential.data)
        geopotential .= model.planet.gravity .* (orography .+ 800.0f0)
        copyto!(vars.dynamics.geopotential.data, geopotential)
        vars.parameterizations.surface_pressure .= 1.0f5
        set_points!(vars.prognostic.ocean.sea_surface_temperature, Float32.(271.35 .+ 10 .* x))
        ice = Float32.(ifelse.(isodd.(1:npoints), x, 0))        # sea ice on every other point
        set_points!(vars.prognostic.ocean.sea_ice_concentration, ice)
        set_points!(vars.prognostic.ocean.sea_ice_volume, ice .* sea_ice.initial_thickness)
        set_points!(vars.prognostic.ocean.sea_ice_surface_temperature, Float32.(230 .+ 40 .* x))

        SpeedyWeather.column_parameterizations!(vars, model)
        p, po = vars.parameterizations, vars.parameterizations.ocean
        return ice, Array.(
                (
                    p.surface_bulk_richardson.data, po.sea_ice_drag.data, po.sensible_heat_flux.data,
                    po.surface_humidity_flux.data,
                )
            )
    end

    ice, cpu = surface_fluxes(SpeedyWeather.CPU())
    _, gpu = surface_fluxes(SpeedyWeather.GPU())
    @test any(ice .> 0)
    for (g, c) in zip(gpu, cpu)
        @test all(isfinite, g)
        @test g ≈ c rtol = 1.0e-4
    end
end
