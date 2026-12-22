# OceanHeatDiffusion on GPU: the stencil is built on the CPU and moved to the device, compare the tendency with CPU
@testset "GPU OceanHeatDiffusion" begin
    gpu = SpeedyWeather.GPU()
    cpu = SpeedyWeather.CPU()

    # sea surface temperature tendency of the heat transport alone, returned on the CPU
    function heat_transport_tendency(simulation, T)
        (; model, variables) = simulation
        arch = model.spectral_grid.architecture
        sst = SpeedyWeather.get_prognostic_step(variables.prognostic.ocean.sea_surface_temperature, model.time_stepping.ocean, model.ocean)
        dsst = SpeedyWeather.get_tendency_step(variables.tendencies.ocean.sea_surface_temperature, model.time_stepping.ocean, model.ocean)
        copyto!(sst.data, on_architecture(arch, T))
        dsst.data .= 0
        variables.prognostic.clock.step_counter = 2         # full time step
        SpeedyWeather.heat_transport!(dsst, variables, model.ocean.heat_transport, model.ocean, model)
        return on_architecture(cpu, dsst.data)
    end

    function build(architecture, mixed_layer_depth; kwargs...)
        spectral_grid = SpectralGrid(truncation = 31, nlayers = 4; architecture)
        ocean = SlabOcean(spectral_grid; mixed_layer_depth, heat_transport = OceanHeatDiffusion(spectral_grid; kwargs...))
        return initialize!(PrimitiveWetModel(spectral_grid; ocean))
    end

    # one substep: single kernel; several substeps (set by hand, at this resolution one is enough): increment kernels
    # and a lower diffusivity in the south
    for (substeps, southern_ratio) in ((1, 1), (3, 1), (1, 0.35))
        simulation_gpu = build(gpu, 50; southern_ratio)
        simulation_cpu = build(cpu, 50; southern_ratio)
        diffusion_gpu = simulation_gpu.model.ocean.heat_transport
        diffusion_cpu = simulation_cpu.model.ocean.heat_transport
        diffusion_gpu.substeps = substeps
        diffusion_cpu.substeps = substeps

        # stencil lives on the device in the number format of the model
        @test architecture(diffusion_gpu.columns) isa SpeedyWeather.GPU
        @test architecture(diffusion_gpu.weights) isa SpeedyWeather.GPU
        @test eltype(diffusion_gpu.weights) == Float32
        @test eltype(diffusion_gpu.area) == Float32

        T = 280 .+ 10 .* rand(Float32, length(simulation_cpu.model.land_sea_mask.land_fraction))
        dT_gpu = heat_transport_tendency(simulation_gpu, T)
        dT_cpu = heat_transport_tendency(simulation_cpu, T)
        @test all(isfinite, dT_gpu)
        @test any(dT_gpu .!= 0)
        scale = maximum(abs, dT_cpu)
        @test maximum(abs, dT_gpu .- dT_cpu) < 1.0e-3 * scale
    end

    # a few time steps of the full model
    simulation = build(gpu, 50)
    run!(simulation, steps = 3)
    @test simulation.model.feedback.nans_detected == false
    @test !any(isnan, on_architecture(cpu, simulation.variables.prognostic.ocean.sea_surface_temperature.data))
end
