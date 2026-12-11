@testset "Forcing and drag: 2D" begin
    tmp_output_path = mktempdir(pwd(), prefix = "tmp_testruns_")  # Cleaned up when the process exits

    # 2D models
    spectral_grid = SpectralGrid(truncation = 43, nlayers = 1)
    output = NetCDFOutput(spectral_grid, path = tmp_output_path)
    add!(output, OutputVariables.RandomPattern())
    drag = LinearVorticityDrag(spectral_grid)
    forcing = StochasticStirring(spectral_grid)
    random_process = SpectralAR1Process(spectral_grid, time_scale = Day(2))
    initial_conditions = StartFromRest(spectral_grid)

    @testset for Model in (BarotropicModel, ShallowWaterModel)
        model = Model(spectral_grid; initial_conditions, forcing, drag, random_process, output)
        model.feedback.verbose = false
        simulation = initialize!(model)

        run!(simulation, period = Day(15), output = true)
        @test simulation.model.feedback.nans_detected == false
    end
end

@testset "Forcing and drag: 3D" begin
    tmp_output_path = mktempdir(pwd(), prefix = "tmp_testruns_")  # Cleaned up when the process exits

    # 3D models
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    output = NetCDFOutput(spectral_grid, path = tmp_output_path)
    add!(output, OutputVariables.RandomPattern())
    drag = LinearVorticityDrag(spectral_grid)
    forcing = StochasticStirring(spectral_grid)
    random_process = SpectralAR1Process(spectral_grid, time_scale = Day(2))
    initial_conditions = StartFromRest(spectral_grid)

    @testset for Model in (PrimitiveDryModel, PrimitiveWetModel)
        model = Model(spectral_grid; initial_conditions, forcing, drag, random_process, output)
        model.feedback.verbose = false
        simulation = initialize!(model)

        run!(simulation, period = Day(15), output = true)
        @test simulation.model.feedback.nans_detected == false
    end
end

@testset "SpeedLimitDrag is antiparallel to the flow" begin
    # (Fu, Fv) = -c*max(0, |(u,v)| - speed_limit)^2 * (u,v)/|(u,v)|, i.e. it decelerates the
    # flow without rotating it. The previous (sign(u), sign(v)) form pointed along the quadrant
    # diagonal instead and was √2 too large for a 45° flow.
    spectral_grid = SpectralGrid(truncation = 16, nlayers = 2)
    c, speed_limit = 3.0e-6, 80.0
    drag = SpeedLimitDrag(spectral_grid; drag = c, speed_limit, time_integration = ExplicitRelaxation())  # undamped
    model = PrimitiveDryModel(spectral_grid; drag)
    simulation = initialize!(model)
    (; variables) = simulation
    time_stepping = model.time_stepping

    u = SpeedyWeather.get_prognostic_step(variables.grid.u, time_stepping, drag)
    v = SpeedyWeather.get_prognostic_step(variables.grid.v, time_stepping, drag)
    Fu = SpeedyWeather.get_tendency_step(variables.tendencies.grid.u, time_stepping, drag)
    Fv = SpeedyWeather.get_tendency_step(variables.tendencies.grid.v, time_stepping, drag)

    # a few flow states: below the limit, purely zonal, purely meridional, and 45°
    below, zonal, meridional, diagonal = (60.0, 0.0), (100.0, 0.0), (0.0, -100.0), (70.0, 70.0)
    @testset for (uv, expected_excess) in (
            (below, 0.0), (zonal, 20.0), (meridional, 20.0), (diagonal, sqrt(2) * 70 - 80),
        )
        u .= uv[1]
        v .= uv[2]
        Fu .= 0
        Fv .= 0
        SpeedyWeather.drag!(variables, drag, model)

        speed = hypot(uv...)
        expected = c * expected_excess^2
        fu, fv = Array(parent(Fu))[1], Array(parent(Fv))[1]

        # magnitude is c*excess^2 regardless of flow direction
        @test hypot(fu, fv) ≈ expected rtol = 1.0e-5
        if expected > 0     # and it is exactly antiparallel to (u, v)
            @test fu ≈ -expected * uv[1] / speed rtol = 1.0e-5
            @test fv ≈ -expected * uv[2] / speed rtol = 1.0e-5
        end
    end

    # no drag below the limit, and no NaN for zero wind (the 0/0 guard)
    u .= 0
    v .= 0
    Fu .= 0
    Fv .= 0
    SpeedyWeather.drag!(variables, drag, model)
    @test all(iszero, Array(parent(Fu)))
    @test all(iszero, Array(parent(Fv)))
end

@testset "SpeedLimitDrag time integration" begin
    spectral_grid = SpectralGrid(truncation = 16, nlayers = 2)
    speed_limit = 80.0
    default_drag = SpeedLimitDrag(spectral_grid)
    @test default_drag.time_integration isa ImplicitRelaxation
    model = PrimitiveDryModel(spectral_grid, drag = default_drag)
    simulation = initialize!(model)
    (; variables, model) = simulation
    time_stepping = model.time_stepping
    Δt = SpeedyWeather.default_time_step(time_stepping)     # 2Δt of the leapfrog

    # with leapfrog the drag reads the previous step as the other drags, a forward step over 2Δt
    # for which the relaxation is exact (at the current step it excited the computational mode)
    @test SpeedyWeather.which_prognostic_step(variables.grid.u, time_stepping, default_drag) == 1
    u_steps = SpeedyWeather.get_steps(variables.grid.u)
    Fu = SpeedyWeather.get_tendency_step(variables.tendencies.grid.u, time_stepping, default_drag)
    variables.grid.v .= 0
    u_steps[1] .= 100   # previous step above the limit
    u_steps[2] .= 0     # current step at rest
    Fu .= 0
    SpeedyWeather.drag!(variables, default_drag, model)
    @test all(<(0), Array(parent(Fu)))

    # one forward step of a zonal flow 20 m/s above the limit, from z = Δt*c*excess ≪ 1 to z ≫ 1
    excess = 20.0
    u = SpeedyWeather.get_prognostic_step(variables.grid.u, time_stepping, default_drag)
    explicit, implicit, exponential, rational = ExplicitRelaxation(), ImplicitRelaxation(), ExponentialRelaxation(), RationalRelaxation()
    for c in (1.0e-7, 1.0e-5, 1.0e-3)
        z = Δt * c * excess
        excess_after = Dict()
        for time_integration in (explicit, implicit, exponential, rational)
            drag = SpeedLimitDrag(spectral_grid; drag = c, speed_limit, time_integration)
            u .= speed_limit + excess
            Fu .= 0
            SpeedyWeather.drag!(variables, drag, model)
            excess_after[time_integration] = speed_limit + excess + Δt * Array(parent(Fu))[1] - speed_limit
        end

        # implicit is the exact solution e/(1 + c*e*Δt) of the quadratic drag de/dt = -c*e^2,
        # atol for the Float32 rounding of u ≈ 100 m/s
        @test excess_after[implicit] ≈ excess / (1 + z) rtol = 1.0e-4 atol = 1.0e-3
        @test excess_after[exponential] ≈ excess * exp(-z) rtol = 1.0e-4 atol = 1.0e-3
        @test excess_after[explicit] ≈ excess * (1 - z) rtol = 1.0e-4 atol = 1.0e-3

        # implicit and exponential never decelerate below the speed limit, rational by at most 10% of the excess
        @test -1.0e-3 <= excess_after[exponential] <= excess_after[implicit] <= excess
        @test -0.1 * excess <= excess_after[rational] <= excess
        if z > 2    # explicit overshoots the limit by more than the excess (unstable)
            @test excess_after[explicit] < -excess
        end
    end
end

@testset "SpongeDrag" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    time_scale = Hour(6)
    σ_sponge = 0.2

    @testset for drag in (SpongeDrag(spectral_grid; σ_sponge, time_scale), SpongeDrag(spectral_grid; σ_sponge, time_scale, drag = nothing))
        model = PrimitiveDryModel(spectral_grid; drag)
        simulation = initialize!(model)
        (; variables, model) = simulation
        time_stepping = model.time_stepping
        Δt = SpeedyWeather.default_time_step(time_stepping)     # 2Δt of the leapfrog

        # damping rate zero for σ ≥ σ_sponge, positive above, increasing towards the top, below 1/time_scale
        σ = SpeedyWeather.sigma.(1:spectral_grid.nlayers, model.geometry.vertical_coordinates)
        r = Array(drag.drag_coefs)
        r_max = 1 / Second(time_scale).value
        @test all(iszero, r[σ .>= σ_sponge])
        @test all(>(0), r[σ .< σ_sponge])
        @test issorted(r, rev = true)
        @test all(r .<= r_max)

        # the sponge reads the previous step, as the other drags
        @test SpeedyWeather.which_prognostic_step(variables.grid.u, time_stepping, drag) == 1

        # implicit damping of a uniform flow below the speed limit: -r/(1 + Δt*r)*(u, v)
        u = SpeedyWeather.get_prognostic_step(variables.grid.u, time_stepping, drag)
        v = SpeedyWeather.get_prognostic_step(variables.grid.v, time_stepping, drag)
        Fu = SpeedyWeather.get_tendency_step(variables.tendencies.grid.u, time_stepping, drag)
        Fv = SpeedyWeather.get_tendency_step(variables.tendencies.grid.v, time_stepping, drag)
        u .= 30
        v .= -20
        Fu .= 0
        Fv .= 0
        SpeedyWeather.drag!(variables, drag, model)
        Fu_array, Fv_array = Array(Fu.data), Array(Fv.data)
        for k in 1:spectral_grid.nlayers
            r_eff = r[k] / (1 + Δt * r[k])
            @test all(Fu_array[:, k] .≈ -r_eff * 30)
            @test all(Fv_array[:, k] .≈ r_eff * 20)
        end

        # the additional SpeedLimitDrag acts as on its own
        if drag.drag isa SpeedLimitDrag
            u .= 100
            v .= 0
            Fu .= 0
            SpeedyWeather.drag!(variables, drag, model)
            Fu_sponge = copy(Array(Fu.data))
            Fu .= 0
            SpeedyWeather.drag!(variables, drag.drag, model)
            k = spectral_grid.nlayers       # no sponge in the lowest layer
            @test Fu_sponge[:, k] ≈ Array(Fu.data)[:, k]
            @test all(Fu_sponge[:, 1] .< Array(Fu.data)[:, 1])
        end

        # stable in a fresh simulation (the one above has the test flow in its variables)
        model = PrimitiveDryModel(spectral_grid; drag)
        simulation = initialize!(model)
        run!(simulation, period = Day(15))
        @test simulation.model.feedback.nans_detected == false
    end
end
