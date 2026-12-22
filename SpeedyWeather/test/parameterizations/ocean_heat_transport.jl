using Random, Statistics

# a simulation with a slab ocean and diffusion, at truncation, grid and number format
function heat_diffusion_simulation(; truncation = 32, Grid = FullGaussianGrid, NF = Float64, mixed_layer_depth = 50, kwargs...)
    spectral_grid = SpectralGrid(; truncation, Grid, NF, nlayers = 4)
    ocean = SlabOcean(spectral_grid; mixed_layer_depth, heat_transport = OceanHeatDiffusion(spectral_grid; kwargs...))
    model = PrimitiveWetModel(spectral_grid; ocean)
    return initialize!(model)
end

# time step of the ocean, which sets the substeps
ocean_time_step(model) = SpeedyWeather.default_time_step(SpeedyWeather.time_stepper(model.time_stepping, :ocean))

# SST tendency from the heat transport only, for sea surface temperature `T`
function heat_transport_tendency(simulation, T)
    (; model, variables) = simulation
    sst = SpeedyWeather.get_prognostic_step(variables.prognostic.ocean.sea_surface_temperature, model.time_stepping.ocean, model.ocean)
    dsst = SpeedyWeather.get_tendency_step(variables.tendencies.ocean.sea_surface_temperature, model.time_stepping.ocean, model.ocean)
    sst .= T
    dsst .= 0
    variables.prognostic.clock.step_counter = 2         # full time step
    SpeedyWeather.heat_transport!(dsst, variables, model.ocean.heat_transport, model.ocean, model)
    return copy(dsst)
end

@testset "OceanHeatDiffusion" begin
    Random.seed!(1)

    @testset "Default SlabOcean has the heat transport tuned for Earth" begin
        spectral_grid = SpectralGrid(truncation = 21, nlayers = 4)
        function sea_surface_temperature(; kwargs...)
            model = PrimitiveWetModel(spectral_grid; kwargs...)
            simulation = initialize!(model)
            run!(simulation, steps = 2)
            return simulation.variables.prognostic.ocean.sea_surface_temperature.data, model.ocean.heat_transport
        end
        sst_default, diffusion = sea_surface_temperature()
        @test diffusion isa OceanHeatDiffusion
        @test diffusion.diffusivity_used ≈ 6.0e6 / 50
        @test diffusion.southern_ratio * diffusion.diffusivity_depth ≈ 1.75e6
        @test all(isfinite, sst_default)

        # reproducible, and the same as with the default ocean set explicitly
        @test sst_default == first(sea_surface_temperature(ocean = SlabOcean(spectral_grid)))

        # without heat transport: another sea surface temperature
        ocean = SlabOcean(spectral_grid, heat_transport = NoOceanHeatTransport())
        sst_without, heat_transport = sea_surface_temperature(; ocean)
        @test heat_transport isa NoOceanHeatTransport
        @test all(isfinite, sst_without)
        @test sst_without != sst_default
    end

    @testset "Uninitialized stencil throws, work arrays are scratch variables" begin
        simulation = heat_diffusion_simulation(truncation = 21)
        (; model, variables) = simulation
        @test haskey(variables.scratch.ocean, :heat_transport_increment)
        @test haskey(variables.scratch.ocean, :heat_transport_increment_next)
        dsst = SpeedyWeather.get_tendency_step(variables.tendencies.ocean.sea_surface_temperature, model.time_stepping.ocean, model.ocean)
        uninitialized = OceanHeatDiffusion(model.spectral_grid)
        @test_throws BoundsError SpeedyWeather.heat_transport!(dsst, variables, uninitialized, model.ocean, model)
    end

    for Grid in (FullGaussianGrid, OctahedralGaussianGrid, HEALPixGrid)
        @testset "Conservation, uniformity and coasts, $Grid" begin
            simulation = heat_diffusion_simulation(; Grid)
            (; model) = simulation
            (; land_fraction) = model.land_sea_mask
            diffusion = model.ocean.heat_transport
            land = land_fraction.data .>= 1
            ocean_fraction = 1 .- land_fraction.data
            @test any(land) && any(.!land)          # real land-sea mask
            @test diffusion.diffusivity_used ≈ 25000           # 1.25e6 m³/s / 50 m

            # rows sum to zero, heat-weighted columns sum to zero
            @test all(abs.(sum(diffusion.weights, dims = 2)) .< 1.0e-12 * diffusion.max_rate)

            # uniform field stays uniform, with land
            @test maximum(abs, heat_transport_tendency(simulation, 285.0)) < 1.0e-12 * diffusion.max_rate * 285

            # heat conserved to round-off with random temperatures
            for _ in 1:3
                T = 280 .+ 10 .* rand(length(land_fraction.data))
                dT = heat_transport_tendency(simulation, T)
                heat = sum(diffusion.area .* ocean_fraction .* dT.data)
                scale = sum(diffusion.area .* ocean_fraction .* abs.(dT.data))
                @test abs(heat) < 1.0e-12 * scale
                @test any(dT.data .!= 0)
            end

            # no flux into land: land points are untouched, and the ocean does not see land temperatures
            T = 280 .+ 10 .* rand(length(land_fraction.data))
            dT = heat_transport_tendency(simulation, T)
            @test all(dT.data[land] .== 0)
            T2 = copy(T)
            T2[land] .+= 100
            @test heat_transport_tendency(simulation, T2).data ≈ dT.data

            # conservation over many steps of explicit Euler with random initial temperatures
            Δt = model.time_stepping.Δt
            sst = SpeedyWeather.get_prognostic_step(simulation.variables.prognostic.ocean.sea_surface_temperature, model.time_stepping.ocean, model.ocean)
            weights = diffusion.area .* ocean_fraction
            T = 280 .+ 10 .* rand(length(land_fraction.data))
            heat0 = sum(weights[.!land] .* T[.!land])
            for _ in 1:500
                dT = heat_transport_tendency(simulation, T)
                T = T .+ Δt .* dT.data
            end
            @test abs(sum(weights[.!land] .* T[.!land]) - heat0) < 1.0e-12 * abs(heat0)
            @test extrema(T[.!land])[2] - extrema(T[.!land])[1] < 10    # diffused
        end
    end

    @testset "Different diffusivity in the south" begin
        uniform = heat_diffusion_simulation().model.ocean.heat_transport
        @test uniform.southern_ratio == 1                                   # default
        southern_ratio = 0.35
        simulation = heat_diffusion_simulation(; southern_ratio)
        (; model) = simulation
        diffusion = model.ocean.heat_transport
        @test diffusion.diffusivity_used == uniform.diffusivity_used        # the northern diffusivity
        @test diffusion.columns == uniform.columns

        # diffusivity: constant poleward of 30˚, the mean of north and south at the equator
        diffusivity(latd) = SpeedyWeather.diffusivity_at_latitude(diffusion, latd) / diffusion.diffusivity_used
        @test all(diffusivity.((90, 30, 0, -30, -90)) .≈ (1, 1, (1 + southern_ratio) / 2, southern_ratio, southern_ratio))

        # weights: unchanged in the north, scaled in the south (away from the transition, which cells up to 3˚ further see too)
        latds = RingGrids.get_londlatds(model.spectral_grid.grid)[2]
        north, south, tropics = latds .> 34, latds .< -34, abs.(latds) .< 20
        @test diffusion.weights[north, :] ≈ uniform.weights[north, :]
        @test diffusion.weights[south, :] ≈ southern_ratio .* uniform.weights[south, :]
        @test !(diffusion.weights[tropics, :] ≈ uniform.weights[tropics, :])

        # heat conserved to round-off, also across the equator
        T = 280 .+ 10 .* rand(length(latds))
        dT = heat_transport_tendency(simulation, T).data
        heat_capacity = diffusion.area .* (1 .- model.land_sea_mask.land_fraction.data)
        @test abs(sum(heat_capacity .* dT)) < 1.0e-12 * sum(heat_capacity .* abs.(dT))

        # also relative to a diffusivity in m²/s
        @test heat_diffusion_simulation(; southern_ratio, diffusivity = 25000).model.ocean.heat_transport.weights ≈ diffusion.weights

        @test_throws ArgumentError heat_diffusion_simulation(southern_ratio = -0.1)
        @test_throws ArgumentError heat_diffusion_simulation(southern_ratio = 0.5, transition_latitude = 0)
        @test_throws ArgumentError heat_diffusion_simulation(southern_ratio = 0.5, transition_latitude = 91)
    end

    @testset "Laplacian accuracy" begin
        # spherical harmonic l=3, m=2 (away from the poles): ∇²Y = -12 Y / R²
        Y(λ, φ) = cos(φ)^2 * sin(φ) * cos(2λ)
        for (truncation, Grid, tolerance) in ((32, FullGaussianGrid, 0.02), (32, OctahedralGaussianGrid, 0.02))
            simulation = heat_diffusion_simulation(; truncation, Grid, diffusivity = 1.0)
            (; model) = simulation
            weights_earth = copy(model.ocean.heat_transport.weights)
            set!(model, land_sea_mask = 0)                              # aquaplanet, set! rebuilds the stencil
            @test model.ocean.heat_transport.weights != weights_earth
            londs, latds = RingGrids.get_londlatds(model.spectral_grid.grid)
            T = Y.(deg2rad.(londs), deg2rad.(latds))
            dT = heat_transport_tendency(simulation, T)
            exact = -12 / model.geometry.radius[]^2 .* T                # D = 1 m²/s
            area = model.ocean.heat_transport.area      # area-weighted: the polar caps are tiny but have the largest errors
            relative_error = sqrt(sum(area .* abs2.(dT.data .- exact)) / sum(area .* abs2.(exact)))
            @info "Laplacian relative error" Grid truncation relative_error
            @test relative_error < tolerance
        end
    end

    # finite-volume diffusion integrated in time vs the exact spectral solution of the diffusion equation on an aquaplanet
    # tolerances are about 1.7 times the errors measured: (Grid, truncation, anomaly error, error of the change)
    for (Grid, truncation, tolerance, tolerance_change) in ((OctahedralGaussianGrid, 31, 1.5e-3, 1.4e-2), (FullGaussianGrid, 31, 1.0e-3, 9.5e-3))
        @testset "Integration against the spectral solution, $Grid T$truncation" begin
            simulation = heat_diffusion_simulation(; truncation, Grid, diffusivity_depth = 1.0e7)     # D = 200000 m²/s for 50 m, for few steps
            (; model) = simulation
            set!(model, land_sea_mask = 0)                                  # aquaplanet, set! rebuilds the stencil
            diffusion = model.ocean.heat_transport
            (; spectral_grid) = model
            κ = diffusion.diffusivity_used                                  # D = diffusivity_depth / mixed_layer_depth [m²/s]
            R = model.geometry.radius[]
            @test κ ≈ 2.0e5

            # smooth SST: constant plus low-order polynomials in x, y, z (degrees 1, 2, 3 and 6, so up to l = 6)
            londs, latds = RingGrids.get_londlatds(spectral_grid.grid)
            x = cosd.(latds) .* cosd.(londs)
            y = cosd.(latds) .* sind.(londs)
            z = sind.(latds)
            T0 = @. 285 + z + x * y + x * z^2 + 20 * (x * y * z)^2
            sst0 = Field(T0, spectral_grid.grid)

            # exact solution: every coefficient decays by exp(-κ l(l+1) t / R²)
            S = SpectralTransform(spectral_grid)
            coeffs = transform(sst0, S)
            decay_rate = [κ * (l - 1) * l / R^2 for (l, m) in eachharmonic(coeffs)]     # l is 1-based
            Δt = ocean_time_step(model)
            nsteps = 1000
            t = nsteps * Δt
            coeffs_t = coeffs .* exp.(-decay_rate .* t)
            exact = Array(transform(coeffs_t, S).data)

            # finite volume: the function the model calls every ocean step, explicit Euler steps of the ocean
            T = copy(T0)
            for _ in 1:nsteps
                T .+= Δt .* heat_transport_tendency(simulation, T).data
            end

            area = diffusion.area
            mean(f) = sum(area .* f) / sum(area)
            anomaly0 = T0 .- mean(T0)
            l2(f) = sqrt(sum(area .* abs2.(f)))                              # area-weighted L2 norm
            anomaly(f) = f .- mean(f)
            decay = l2(anomaly(exact)) / l2(anomaly0)
            relative_error = l2(anomaly(T) - anomaly(exact)) / l2(anomaly(exact))
            change_error = l2(T - exact) / l2(exact - T0)                   # error relative to what the diffusion did
            @info "Integration vs spectral" Grid t_days = t / 86400 substeps = diffusion.substeps decay relative_error change_error mean_drift = mean(T) - mean(T0)
            @test decay < 0.97                                              # the diffusion changed the field
            @test relative_error < tolerance
            @test change_error < tolerance_change
            @test abs(mean(T) - mean(T0)) < 1.0e-12 * mean(T0)              # area-weighted mean conserved to round-off
        end
    end

    @testset "Stability number and substeps" begin
        for truncation in (32, 43)
            simulation = heat_diffusion_simulation(; truncation)
            (; model) = simulation
            diffusion = model.ocean.heat_transport
            number = SpeedyWeather.stability_number(diffusion, ocean_time_step(model))
            @info "Stability number, substeps" truncation number diffusion.substeps
            @test diffusion.substeps == max(1, ceil(Int, number / 0.5))
        end
    end

    @testset "Shallow ocean at T43 is stable with substeps" begin
        simulation = heat_diffusion_simulation(; truncation = 43, mixed_layer_depth = 10)
        (; model) = simulation
        diffusion = model.ocean.heat_transport
        (; land_fraction) = model.land_sea_mask
        land = land_fraction.data .>= 1
        @test diffusion.diffusivity_used ≈ 125000
        @test SpeedyWeather.stability_number(diffusion, ocean_time_step(model)) > 1       # unstable without substeps
        @test diffusion.substeps > 1
        Δt = model.time_stepping.Δt
        weights = diffusion.area .* (1 .- land_fraction.data)
        T = 280 .+ 10 .* rand(length(land_fraction.data))
        heat0 = sum(weights[.!land] .* T[.!land])
        std0 = std(T[.!land])
        for _ in 1:300
            T = T .+ Δt .* heat_transport_tendency(simulation, T).data
        end
        @test all(isfinite, T)
        @test abs(sum(weights[.!land] .* T[.!land]) - heat0) < 1.0e-11 * abs(heat0)
        @test std(T[.!land]) < std0         # smoothed, not blown up
        @info "10 m ocean at T43, FullGaussianGrid" diffusion.substeps std0 std_after = std(T[.!land])
    end

    @testset "Single kernel for one substep equals one step of the increment kernel" begin
        simulation = heat_diffusion_simulation(truncation = 21)
        (; model) = simulation
        diffusion = model.ocean.heat_transport
        (; land_fraction) = model.land_sea_mask
        @test diffusion.substeps == 1
        T = 280 .+ 10 .* rand(length(land_fraction.data))
        dT_single = heat_transport_tendency(simulation, T)      # one kernel, adds the tendency directly
        @test any(dT_single.data .!= 0)

        # the kernel of the substeps with one step of Δt from zero increment, divided by Δt, is the same tendency
        Δt = model.time_stepping.Δt
        next = zero(T)
        SpeedyWeather.launch!(
            SpeedyWeather.CPU(), SpeedyWeather.LinearWorkOrder, size(T), SpeedyWeather.ocean_heat_diffusion_kernel!,
            next, zero(T), T, land_fraction.data, diffusion.columns, diffusion.weights, Δt
        )
        @test next ./ Δt ≈ dT_single.data
    end

    @testset "Substepped path agrees with one substep up to the diffusion accuracy" begin
        simulation = heat_diffusion_simulation(truncation = 21)
        (; model) = simulation
        diffusion = model.ocean.heat_transport
        T = 280 .+ 10 .* rand(length(model.land_sea_mask.land_fraction.data))
        dT_single = heat_transport_tendency(simulation, T)
        diffusion.substeps = 4                                  # multi-kernel path with the same stencil
        dT_multi = heat_transport_tendency(simulation, T)
        diffusion.substeps = 1
        # substeps average the tendency over the interval, which differs at second order in Δt * rate
        number = SpeedyWeather.stability_number(diffusion, ocean_time_step(model))
        @test maximum(abs, dT_multi.data .- dT_single.data) < 4 * number * maximum(abs, dT_single.data)
        land = model.land_sea_mask.land_fraction.data .>= 1
        weights = diffusion.area .* (1 .- model.land_sea_mask.land_fraction.data)
        @test abs(sum(weights .* dT_multi.data)) < 1.0e-12 * sum(weights .* abs.(dT_multi.data))
        @test all(dT_multi.data[land] .== 0)
    end

    @testset "Runs with sea ice" begin
        simulation = heat_diffusion_simulation()
        run!(simulation, steps = 10)
        @test simulation.model.feedback.nans_detected == false
        @test !any(isnan, simulation.variables.prognostic.ocean.sea_surface_temperature)
    end
end
