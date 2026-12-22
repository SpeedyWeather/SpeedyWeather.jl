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

# The gradients of the ice surface balance against exact derivatives, with and without ice

"""Exchange with the air over the ice [kg/m²/s] prescribed as the drag, instead of from a surface flux."""
struct PrescribedExchange end
SpeedyWeather.sea_ice_conductance(::PrescribedExchange, ℵ, drag, drag_ice, ρ, V₀, land_fraction, pₛ, ij, model) = drag[ij]

"""Exact derivatives of the ice surface temperature `T` and of the top melt with respect to ice volume `V`, concentration
`ℵ`, absorbed radiation `R`, air temperature `Tₐ` and air humidity `qₐ`. For cold ice from the balance `f(T) = 0` as
`dT = -∂f/∂T \\ ∂f`, for melting ice `T` is fixed and the surplus `-f(T_m)` melts ice, zero without ice."""
function exact_derivatives((; land, V, ℵ, R, Tₐ, qₐ, H, L), (; ϵσ, conductivity, h_min, T_f, T_m), pₛ, atmosphere)
    (land < 1 && ℵ > 0) || return zeros(5), zeros(5)
    h = max(V / ℵ, h_min)
    G = conductivity / h
    dG_dV, dG_dℵ = V / ℵ > h_min ? (-conductivity * ℵ / V^2, conductivity / V) : (0.0, 0.0)
    q_sat(T) = SpeedyWeather.saturation_humidity(T, pₛ, atmosphere)
    f(T) = ϵσ * T^4 + G * (T - T_f) + H * (T - Tₐ) + L * (q_sat(T) - qₐ) - R    # increasing in T

    if f(T_m) > 0       # cold: solve f(T) = 0 by bisection, independent of the Newton steps of the model
        T_low, T_high = 150.0, T_m
        for _ in 1:100
            T = (T_low + T_high) / 2
            T_low, T_high = f(T) > 0 ? (T_low, T) : (T, T_high)
        end
        T = (T_low + T_high) / 2
        df_dT = 4ϵσ * T^3 + G + H + L * SpeedyWeather.grad_saturation_humidity(T, pₛ, atmosphere)
        return [(T_f - T) * dG_dV, (T_f - T) * dG_dℵ, 1, H, L] ./ df_dT, zeros(5)
    else                # melting
        return zeros(5), [ℵ * (T_f - T_m) * dG_dV, ℵ * (T_f - T_m) * dG_dℵ - f(T_m), ℵ, ℵ * H, ℵ * L]
    end
end

@testset "ThermodynamicSeaIce: exact gradients of the ice surface balance (Reactant)" begin
    # H [W/m²/K] and L [W/m²] are the sensible and latent heat exchange with the air
    cases = [
        (name = "open water, warm", land = 0.0, V = 0.0, ℵ = 0.0, R = 300.0, Tₐ = 288.0, qₐ = 8.0e-3, H = 13.0, L = 3.2e4),
        (name = "open water, cold air", land = 0.0, V = 0.0, ℵ = 0.0, R = 200.0, Tₐ = 250.0, qₐ = 3.0e-4, H = 13.0, L = 3.2e4),
        (name = "land", land = 1.0, V = 0.0, ℵ = 0.0, R = 250.0, Tₐ = 280.0, qₐ = 5.0e-3, H = 13.0, L = 3.2e4),
        (name = "thick ice", land = 0.0, V = 3.0, ℵ = 1.0, R = 180.0, Tₐ = 245.0, qₐ = 2.0e-4, H = 13.0, L = 3.2e4),
        (name = "thin ice", land = 0.0, V = 0.2, ℵ = 0.9, R = 180.0, Tₐ = 245.0, qₐ = 2.0e-4, H = 13.0, L = 3.2e4),
        (name = "partly land", land = 0.4, V = 0.5, ℵ = 0.5, R = 200.0, Tₐ = 255.0, qₐ = 5.0e-4, H = 13.0, L = 3.2e4),
        (name = "below minimum thickness", land = 0.0, V = 0.02, ℵ = 0.5, R = 180.0, Tₐ = 245.0, qₐ = 2.0e-4, H = 13.0, L = 3.2e4),
        (name = "almost no ice", land = 0.0, V = 1.0e-6, ℵ = 1.0e-6, R = 200.0, Tₐ = 255.0, qₐ = 5.0e-4, H = 13.0, L = 3.2e4),
        (name = "melting", land = 0.0, V = 1.0, ℵ = 0.8, R = 450.0, Tₐ = 276.0, qₐ = 4.5e-3, H = 13.0, L = 3.2e4),
        (name = "melting, thin ice", land = 0.0, V = 0.1, ℵ = 0.3, R = 380.0, Tₐ = 280.0, qₐ = 6.0e-3, H = 13.0, L = 3.2e4),
        (name = "calm", land = 0.0, V = 1.0, ℵ = 0.8, R = 180.0, Tₐ = 245.0, qₐ = 2.0e-4, H = 0.0, L = 0.0),
        (name = "storm", land = 0.0, V = 1.0, ℵ = 0.8, R = 180.0, Tₐ = 245.0, qₐ = 2.0e-4, H = 60.0, L = 1.5e5),
        (name = "polar night", land = 0.0, V = 2.0, ℵ = 1.0, R = 110.0, Tₐ = 220.0, qₐ = 2.0e-5, H = 8.0, L = 2.0e4),
    ]

    pₛ = 1.0e5
    sea_ice = ThermodynamicSeaIce(SpectralGrid(NF = Float64))
    params = (;
        ϵσ = 0.98 * 5.67e-8, cₚ = 1.0, Lᵥ = 1.0,      # H and L are passed on including the heat capacity and latent heat
        conductivity = sea_ice.conductivity, h_min = sea_ice.minimum_thickness, T_f = sea_ice.freezing_temperature,
        T_min = sea_ice.minimum_temperature, T_m = sea_ice.melting_temperature, nsteps = sea_ice.newton_steps, surface = 1,
    )
    params32 = map(x -> x isa Integer ? x : Float32(x), params)
    model = (; atmosphere = EarthAtmosphere(SpectralGrid(NF = Float32)))    # all the kernel uses of the model

    on_reactant(x) = Reactant.to_rarray(Float32.(x))
    column(name) = on_reactant([case[name] for case in cases])
    n = length(cases)

    # one grid point per case, differentiated by all points at once as they are independent
    function loss(V, ℵ, R, Tₐ, qₐ, T_ice, top_melt, land_fraction, pₛ, H, L, weight_T, weight_melt)
        exchange = PrescribedExchange()
        SpeedyWeather.launch!(
            ReactantDevice(), SpeedyWeather.LinearWorkOrder, size(T_ice), SpeedyWeather.sea_ice_surface_kernel!,
            T_ice, top_melt, ℵ, V, land_fraction, nothing, R, nothing, Tₐ, qₐ, pₛ,
            exchange, exchange, ℵ, H, L, H, H, H, model, params32,
        )
        return sum(weight_T .* T_ice) + sum(weight_melt .* top_melt)
    end

    function gradients(weight_T, weight_melt)
        inputs = (column(:V), column(:ℵ), column(:R), column(:Tₐ), on_reactant(reshape([case.qₐ for case in cases], n, 1)))
        outputs = (on_reactant(fill(params.T_f, n)), on_reactant(zeros(n)))
        constants = (column(:land), on_reactant(fill(pₛ, n)), column(:H), column(:L), on_reactant(fill(weight_T, n)), on_reactant(fill(weight_melt, n)))
        dinputs, doutputs = map(Enzyme.make_zero, inputs), map(Enzyme.make_zero, outputs)
        @jit compile_options = SpeedyWeather.reactant_compile_options(; raise_first = true) Enzyme.autodiff(
            Reverse, loss, Active, map(Duplicated, inputs, dinputs)..., map(Duplicated, outputs, doutputs)..., map(Const, constants)...
        )
        return map(d -> vec(Array(d)), dinputs)
    end

    dT, dmelt = gradients(1, 0), gradients(0, 1)
    atmosphere = EarthAtmosphere(SpectralGrid(NF = Float64))
    @testset "$(case.name)" for (i, case) in enumerate(cases)
        dT_exact, dmelt_exact = exact_derivatives(case, params, pₛ, atmosphere)
        # each derivative on its own as they differ by orders of magnitude; the melt of cold ice is zero, but as the
        # difference of large terms, hence up to rounding errors relative to these
        atol = case.ℵ > 0 && iszero(dmelt_exact) ? 1.0e-3 * [100, 100, 1, case.H, case.L] : zeros(5)
        for (j, input) in enumerate((:V, :ℵ, :R, :Tₐ, :qₐ))
            @testset "$input" begin
                @test dT[j][i] ≈ dT_exact[j] rtol = 1.0e-3
                @test dmelt[j][i] ≈ dmelt_exact[j] rtol = 1.0e-3 atol = atol[j]
            end
        end
    end
end
