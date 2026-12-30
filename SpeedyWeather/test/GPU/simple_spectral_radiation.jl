@testset "SimpleSpectralRadiation on GPU agrees with CPU" begin
    # the same model state on CPU and GPU, one call of the radiation for all columns
    function simple_spectral_radiation(arch)
        spectral_grid = SpectralGrid(truncation = 32, nlayers = 8, architecture = arch)
        radiation = SimpleSpectralRadiation(spectral_grid, clouds = DiagnosticClouds(spectral_grid))
        # rain rate and geopotential are zero, clouds are diagnosed from humidity
        model = PrimitiveWetModel(spectral_grid; radiation, parameterizations = (:radiation,))
        initialize!(model.radiation, model)
        vars = Variables(model)

        npoints = spectral_grid.npoints
        on_device(x) = on_architecture(arch, Float32.(x))
        ramp = range(0, 1, npoints)
        temperature = [T + 20r for r in ramp, T in (200, 205, 220, 238, 252, 263, 272, 278)]
        humidity = [q * (1 + 2r) for r in ramp, q in (2.0e-6, 1.0e-5, 1.0e-4, 6.0e-4, 1.5e-3, 3.0e-3, 5.0e-3, 7.0e-3)]
        for step in axes(vars.grid.temperature, 3)
            vars.grid.temperature.data[:, :, step] .= on_device(temperature)
            vars.grid.humidity.data[:, :, step] .= on_device(humidity)
        end
        P = vars.parameterizations
        P.surface_pressure .= 1.0f5
        P.cloud_top .= spectral_grid.nlayers + 1
        P.cos_zenith.data .= on_device(2 .* ramp .- 1)      # includes night
        haskey(P, :solar_distance_factor) && (P.solar_distance_factor[] = 1)
        for surface in (P.ocean, P.land)
            for albedo in (:albedo, :black_sky_albedo, :white_sky_albedo)
                haskey(surface, albedo) && (surface[albedo] .= 0.1f0)
            end
        end
        vars.prognostic.ocean.sea_surface_temperature .= 290
        vars.prognostic.land.soil_temperature .= 285
        vars.prognostic.greenhouse_gases.co2[] = 360

        SpeedyWeather.column_parameterizations!(vars, model)
        dTdt = SpeedyWeather.get_tendency_step(vars.tendencies.grid.temperature, model.time_stepping, model.radiation)
        names = (
            :outgoing_longwave, :surface_longwave_down, :surface_longwave_up,
            :outgoing_shortwave, :surface_shortwave_down, :surface_shortwave_up, :cloud_cover,
        )
        return Array(dTdt), map(name -> Array(P[name]), NamedTuple{names}(names))
    end

    dTdt_cpu, fluxes_cpu = simple_spectral_radiation(SpeedyWeather.CPU())
    dTdt_gpu, fluxes_gpu = simple_spectral_radiation(SpeedyWeather.GPU())

    @test maximum(fluxes_cpu.cloud_cover) > 0                                   # clouds are part of the test
    @test any(>(0), fluxes_cpu.outgoing_shortwave)
    @test maximum(abs, dTdt_gpu - dTdt_cpu) * 86400 < 2.0e-3                    # [K/day]
    @testset for name in keys(fluxes_cpu)
        @test maximum(abs, fluxes_gpu[name] - fluxes_cpu[name]) < 1.0e-2        # [W/m²]
    end
end

@testset "PrimitiveWetModel with SimpleSpectralRadiation on GPU" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8, architecture = SpeedyWeather.GPU())
    model = PrimitiveWetModel(spectral_grid; radiation = SimpleSpectralRadiation(spectral_grid))
    simulation = initialize!(model)
    run!(simulation, steps = 4)
    @test simulation.model.feedback.nans_detected == false
    @test all(isfinite, Array(simulation.variables.parameterizations.outgoing_longwave))
end
