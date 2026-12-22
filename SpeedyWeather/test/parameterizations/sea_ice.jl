@testset "Sea ice thickness and Hibler concentration" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    sea_ice = ThermodynamicSeaIce(spectral_grid)
    @test sea_ice.lead_closing_thickness == 0.5
    @test sea_ice.minimum_thickness ≈ 0.1
    @test sea_ice.initial_thickness == 1.5
    h_min, h₀ = sea_ice.minimum_thickness, sea_ice.lead_closing_thickness

    # thickness V/ℵ, at least the minimum, also without ice (no division by zero)
    @test SpeedyWeather.sea_ice_thickness(1.2f0, 0.6f0, h_min) ≈ 2
    @test SpeedyWeather.sea_ice_thickness(0.01f0, 0.5f0, h_min) == h_min
    @test SpeedyWeather.sea_ice_thickness(0.0f0, 0.0f0, h_min) == h_min
    @test SpeedyWeather.sea_ice_thickness(1.0f0, 0.0f0, h_min) == h_min

    # freezing closes open water with ice of thickness h₀ (Hibler, 1979), at most full cover; melting does not
    @test SpeedyWeather.lead_closing(0.2f0, 0.1f0, h₀) ≈ 0.4
    @test SpeedyWeather.lead_closing(0.9f0, 0.2f0, h₀) == 1
    @test SpeedyWeather.lead_closing(0.5f0, -0.1f0, h₀) == 0.5f0
    @test SpeedyWeather.lead_closing(0.0f0, 0.0f0, h₀) == 0

    # melting: ℵ sqrt(V_new/V_old), so V/ℵ² is kept, never more cover, zero without ice
    @test SpeedyWeather.melt_concentration(0.8f0, 0.25f0, 1.0f0) ≈ 0.4
    a = SpeedyWeather.melt_concentration(0.6f0, 0.3f0, 1.2f0)
    @test 0.3f0 / a^2 ≈ 1.2f0 / 0.6f0^2
    @test SpeedyWeather.melt_concentration(0.8f0, 0.0f0, 1.0f0) == 0
    @test SpeedyWeather.melt_concentration(0.8f0, 0.0f0, 0.0f0) == 0      # no division by zero
    @test SpeedyWeather.melt_concentration(0.8f0, 2.0f0, 1.0f0) == 0.8f0  # growth leaves it unchanged

    # the integrated melt equals many small steps of Hibler's dℵ/dV = ℵ/(2V)
    ℵ, V = 0.9, 1.0
    for _ in 1:100_000
        ΔV = -0.6 / 100_000
        ℵ += ℵ / 2V * ΔV
        V += ΔV
    end
    @test SpeedyWeather.melt_concentration(0.9, 0.4, 1.0) ≈ ℵ rtol = 1.0e-4

    # consistent concentration: zero without ice, at most one, ice of initial thickness if set by a volume only
    @test SpeedyWeather.consistent_concentration(0.7f0, 0.0f0, 1.5f0) == 0
    @test SpeedyWeather.consistent_concentration(0.7f0, 1.0f0, 1.5f0) == 0.7f0
    @test SpeedyWeather.consistent_concentration(0.0f0, 0.75f0, 1.5f0) ≈ 0.5
    @test SpeedyWeather.consistent_concentration(0.0f0, 3.0f0, 1.5f0) == 1

    # the initial volume is that of ice of initial thickness at the initial concentration
    model = PrimitiveWetModel(spectral_grid; ocean = SlabOcean(spectral_grid))
    simulation = initialize!(model)
    po = simulation.variables.prognostic.ocean
    ocean = model.land_sea_mask.land_fraction.data .< 1
    po.sea_ice_concentration.data .= 0.4
    SpeedyWeather.initialize!(simulation.variables, model.sea_ice, model)
    @test all(po.sea_ice_volume.data[ocean, :] .≈ 0.4f0 * 1.5f0)
    @test all(po.sea_ice_volume.data[.!ocean, :] .== 0)
    @test all(po.sea_ice_concentration.data[.!ocean, :] .== 0)
end

# the exchange with the air over the ice is recomputed by the ice surface balance from the drag, density and wind of the
# surface fluxes: set those (density 1, drag 1e-3, so about 1e-3 × wind kg/m²/s) and return the damped exchange for
# heat and humidity at ij as the fluxes use it
function set_ice_exchange!(vars, model, wind; ij = :)
    p, pp = vars.parameterizations, vars.parameterizations.ocean
    p.surface_air_density.data[ij] .= 1
    p.surface_wind_speed.data[ij] .= wind
    pp.boundary_layer_drag_heat.data[ij] .= 1.0e-3
    pp.boundary_layer_drag_humidity.data[ij] .= 1.0e-3
    pp.sea_ice_drag.data[ij] .= 1.0e-3
    return nothing
end

function ice_exchange(vars, model, ij)
    p, pp = vars.parameterizations, vars.parameterizations.ocean
    args(drag) = (
        vars.prognostic.ocean.sea_ice_concentration[ij], drag, pp.sea_ice_drag, p.surface_air_density,
        p.surface_wind_speed, model.land_sea_mask.land_fraction[ij], p.surface_pressure[ij], ij, model,
    )
    heat = SpeedyWeather.sea_ice_conductance(model.surface_heat_flux.ocean, args(pp.boundary_layer_drag_heat)...)
    humidity = SpeedyWeather.sea_ice_conductance(model.surface_humidity_flux.ocean, args(pp.boundary_layer_drag_humidity)...)
    return heat, humidity
end

@testset "Sea ice surface energy balance" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    atmosphere = EarthAtmosphere(spectral_grid)
    ϵσ = 0.98f0 * 5.67f-8
    T_f, T_m = 271.35f0, 273.15f0
    pₛ = 1.0f5
    nsteps = ThermodynamicSeaIce(spectral_grid).newton_steps
    @test nsteps == 6
    q_sat(T) = SpeedyWeather.saturation_humidity(T, pₛ, atmosphere)
    balance(A, G, cH, LcQ, T_a, q_a, T_start) =
        SpeedyWeather.sea_ice_surface_balance(A, G, ϵσ, cH, LcQ, T_a, q_a, pₛ, atmosphere, T_f, 150.0f0, T_m, T_start, nsteps)

    # the root in Float64 by bisection (the balance increases with the ice surface temperature)
    function root(A, G, cH, LcQ, T_a, q_a)
        f(T) = ϵσ * T^4 + G * (T - T_f) + cH * (T - T_a) + LcQ * (Float64(q_sat(Float32(T))) - q_a) - A
        lo, hi = 150.0, 400.0
        for _ in 1:60
            mid = (lo + hi) / 2
            f(mid) > 0 ? (hi = mid) : (lo = mid)
        end
        return lo
    end

    # thin (stiff) to thick ice, polar night to sunlit, calm to windy, from the root ± 40 K and from freezing:
    # cₚC_H ≈ 9 W/m²/K and Lᵥ C_Q ≈ 2.3e4 W/m² for C_H = C_Q = ρ C V with C = 1.5e-3, V = 5 m/s
    @testset for G in (10.0f0, 0.8f0, 0.2f0), A in (80.0f0, 250.0f0), wind in (0, 1, 4), T_a in (235.0f0, 265.0f0)
        cH, LcQ = 9.0f0 * wind, 2.3f4 * wind
        q_a = 0.8f0 * q_sat(T_a)
        T_root = root(A, G, cH, LcQ, T_a, q_a)
        for T_start in (Float32(T_root) - 40, Float32(T_root) + 40, T_f)
            T_i, F_c, surplus = balance(A, G, cH, LcQ, T_a, q_a, T_start)
            @test T_i ≈ min(T_root, T_m) atol = 2.0e-3
            @test F_c ≈ G * (T_f - T_i)
            @test surplus >= 0                      # never negative, zero unless capped
        end
    end

    # without exchange with the air: the balance of radiation and conduction alone
    T_i, _, _ = balance(200.0f0, 0.8f0, 0.0f0, 0.0f0, 250.0f0, 0.0f0, 250.0f0)
    @test ϵσ * T_i^4 ≈ 200 + 0.8f0 * (T_f - T_i) rtol = 1.0e-5

    # warm forcing: capped at melting, the surplus melts ice
    T_a, q_a = 278.0f0, 4.0f-3
    T_i, F_c, surplus = balance(500.0f0, 0.8f0, 9.0f0, 2.3f4, T_a, q_a, 250.0f0)
    @test T_i == T_m
    @test F_c < 0                                   # conducted down into the ocean from the melting surface
    @test surplus ≈ 500 + F_c - ϵσ * T_m^4 - 9 * (T_m - T_a) - 2.3f4 * (q_sat(T_m) - q_a) rtol = 1.0e-4
    @test surplus > 0

    # warmer air warms the ice surface, the more the windier
    T_calm, _, _ = balance(150.0f0, 0.8f0, 0.0f0, 0.0f0, 260.0f0, 0.0f0, 250.0f0)
    T_windy, _, _ = balance(150.0f0, 0.8f0, 36.0f0, 0.0f0, 260.0f0, 0.0f0, 250.0f0)
    @test T_calm < T_windy < 260

    # Float32 in, Float32 out
    @test all(x -> x isa Float32, balance(200.0f0, 1.0f0, 9.0f0, 2.3f4, 250.0f0, 1.0f-4, 250.0f0))
end

@testset "Sea ice surface temperature step" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    model = PrimitiveWetModel(spectral_grid; ocean = SlabOcean(spectral_grid))
    vars = initialize!(model).variables
    sea_ice = model.sea_ice
    po, pp = vars.prognostic.ocean, vars.parameterizations.ocean
    T_ice = po.sea_ice_surface_temperature
    @test all(T_ice.data .== sea_ice.freezing_temperature)     # ice starts at freezing

    ocean_points = findall(model.land_sea_mask.land_fraction.data .< 1)
    ij_ice, ij_water = ocean_points[1], ocean_points[2]
    po.sea_ice_volume.data .= 0
    po.sea_ice_volume.data[ij_ice, :] .= 1
    po.sea_ice_concentration.data .= 0
    po.sea_ice_concentration.data[ij_ice, :] .= 0.8
    ℵ = po.sea_ice_concentration.data[ij_ice, 1]
    T_ice[ij_ice] = 245
    T_ice[ij_water] = 250
    vars.parameterizations.surface_shortwave_down .= 100
    vars.parameterizations.surface_longwave_down .= 200
    vars.parameterizations.surface_air_temperature .= 250
    vars.parameterizations.surface_pressure .= 1.0e5
    vars.grid.humidity .= 5.0e-4        # the lowermost layer's humidity the humidity flux used
    set_ice_exchange!(vars, model, 10)
    c_heat, c_humidity = ice_exchange(vars, model, ij_ice)
    @test 0.009 < c_heat <= 0.01 && 0.009 < c_humidity <= 0.01   # 0.01 damped

    SpeedyWeather.sea_ice_surface_temperature!(vars, sea_ice, model)

    # the ice point: the surface balance with this step's radiation and the exchange of the surface fluxes,
    # starting from the previous ice surface temperature, emitting with the radiation's ocean emissivity, with the
    # ice albedo of the albedo scheme (no ice albedo array) and the thickness V/ℵ
    albedo_ice = SpeedyWeather.sea_ice_albedo(model.albedo)
    @test albedo_ice == model.albedo.ocean.albedo_ice
    @test SpeedyWeather.ocean_emissivity(model) == model.radiation.longwave.radiative_transfer.emissivity_ocean
    NF = eltype(T_ice)
    ϵσ = NF(SpeedyWeather.ocean_emissivity(model) * model.atmosphere.stefan_boltzmann)
    T, F_c, surplus = SpeedyWeather.sea_ice_surface_balance(
        (1 - albedo_ice) * 100 + 200, sea_ice.conductivity / (1.0f0 / 0.8f0), ϵσ,
        NF(model.atmosphere.heat_capacity) * c_heat, NF(SpeedyWeather.latent_heat_condensation(model.atmosphere)) * c_humidity,
        250.0f0, 5.0f-4, 1.0f5, model.atmosphere, sea_ice.freezing_temperature, sea_ice.minimum_temperature,
        sea_ice.melting_temperature, 245.0f0,
        sea_ice.newton_steps,
    )
    @test T_ice[ij_ice] ≈ T rtol = 1.0e-6
    @test pp.sea_ice_top_melt[ij_ice] ≈ ℵ * surplus atol = 1.0e-6

    # open water: reset to freezing (new ice starts there), no top melt
    @test T_ice[ij_water] == sea_ice.freezing_temperature
    @test pp.sea_ice_top_melt[ij_water] == 0

    # emissivity of the longwave schemes the ice emits with, zero without surface emission
    @test SpeedyWeather.ocean_emissivity(JeevanjeeRadiation(spectral_grid)) == JeevanjeeRadiation(spectral_grid).emissivity_ocean
    @test SpeedyWeather.ocean_emissivity(UniformCooling(spectral_grid)) == 0
    @test SpeedyWeather.ocean_emissivity(ShallowWaterModel(spectral_grid)) == 0
end

@testset "Sea ice freezing and melting conserve energy" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    model = PrimitiveWetModel(spectral_grid; ocean = SlabOcean(spectral_grid))
    simulation = initialize!(model)
    vars = simulation.variables
    sea_ice = model.sea_ice
    sst = vars.prognostic.ocean.sea_surface_temperature
    V = vars.prognostic.ocean.sea_ice_volume
    ℵ = vars.prognostic.ocean.sea_ice_concentration
    ocean = model.land_sea_mask.land_fraction.data .< 1
    C = model.ocean.heat_capacity_mixed_layer
    ρL = sea_ice.density * sea_ice.latent_heat_fusion
    T_f = sea_ice.freezing_temperature
    # ocean heat minus latent heat in ice
    energy() = (C .* Float64.(sst.data) .- ρL .* Float64.(V.data))[ocean, :]
    vars.parameterizations.ocean.sea_ice_top_melt .= 0      # no top melt unless set
    h₀ = sea_ice.lead_closing_thickness

    # freezing from open water, 1 K below freezing: the ice closes open water as ice of thickness h₀
    sst.data .= T_f - 1
    V.data .= 0
    ℵ.data .= 0
    E0 = energy()
    filter!(vars, sea_ice, model)
    @test energy() ≈ E0 rtol = 1.0e-6
    @test all(sst.data[ocean, :] .== T_f)
    @test V.data[ocean, :] ≈ fill(C / ρL, count(ocean), size(V, 2)) rtol = 1.0e-3
    @test ℵ.data[ocean, :] ≈ fill(min(C / ρL / h₀, 1), count(ocean), size(V, 2)) rtol = 1.0e-3

    # freezing on partial cover closes open water first
    sst.data .= T_f - 0.1f0
    V.data .= 0.5
    ℵ.data .= 0.5
    filter!(vars, sea_ice, model)
    ΔV = C * 0.1 / ρL
    @test ℵ.data[ocean, :] ≈ fill(min(0.5 + ΔV / h₀, 1), count(ocean), size(V, 2)) rtol = 1.0e-3

    # as in Hibler (1979) the ice grown at the base by the heat conducted through the ice (here 1 m thick, 20 K colder
    # at its surface) thickens the ice at constant concentration, only freezing beyond it closes open water
    T_ice = vars.prognostic.ocean.sea_ice_surface_temperature
    T_ice.data .= T_f - 20
    Δt = SpeedyWeather.time_step(model.time_stepping, :ocean, vars.prognostic.clock)
    conductive_growth = 0.5 * sea_ice.conductivity * 20 / 1 * Δt / ρL
    for factor in (0.5, 3)
        sst.data .= T_f - factor * conductive_growth * ρL / C
        ΔV = C * Float64(T_f - first(sst.data[ocean, :])) / ρL              # with the rounding of the temperature
        Δℵ = max(ΔV - conductive_growth, 0) / h₀
        @test (ΔV > conductive_growth) == (factor > 1)
        V.data .= 0.5
        ℵ.data .= 0.5
        E0 = energy()
        filter!(vars, sea_ice, model)
        @test energy() ≈ E0 rtol = 1.0e-6
        @test V.data[ocean, :] ≈ fill(0.5 + factor * conductive_growth, count(ocean), size(V, 2)) rtol = 1.0e-4
        @test ℵ.data[ocean, :] ≈ fill(0.5 + Δℵ, count(ocean), size(V, 2)) rtol = 1.0e-5
    end
    T_ice.data .= T_f

    # freezing beyond full cover thickens the ice, the water never stays below freezing
    sst.data .= T_f - 5
    V.data .= 2.5
    ℵ.data .= 1
    filter!(vars, sea_ice, model)
    @test all(V.data[ocean, :] .> 2.5)
    @test all(ℵ.data[ocean, :] .== 1)
    @test all(sst.data[ocean, :] .== T_f)

    # bottom melt: the ocean pays the latent heat, never more ice than present
    sst.data .= T_f + 2
    V.data .= 0.1
    ℵ.data .= 1
    E0 = energy()
    filter!(vars, sea_ice, model)
    @test energy() ≈ E0 rtol = 1.0e-6
    @test all(0 .<= V.data[ocean, :] .< 0.1)
    @test all(sst.data[ocean, :] .< T_f + 2)
    # the area shrinks by Hibler's melt law: V/ℵ² kept
    melted = ocean[:, 1] .& (V.data[:, 1] .> 0)
    @test V.data[melted, 1] ./ ℵ.data[melted, 1] .^ 2 ≈ fill(0.1f0, count(melted)) rtol = 1.0e-3

    # the basal flux γ (SST - T_f) per ice area melts its energy in ice volume, as far as the SST can take the
    # payment (a step of 7e-4 K here, so within a few percent for the rounding of the SST to 3e-5 K)
    Δt = SpeedyWeather.time_step(model.time_stepping, :ocean, vars.prognostic.clock)
    γ = SpeedyWeather.basal_melt_coefficient(model.ocean, sea_ice)
    ℵ₁ = 0.8f0
    sst.data .= T_f + 1
    V.data .= 1
    ℵ.data .= ℵ₁
    filter!(vars, sea_ice, model)
    @test 1 .- V.data[ocean, :] ≈ fill(γ * ℵ₁ * Δt / ρL, count(ocean), size(V, 2)) rtol = 0.05

    # Icepack's γ = ρ_w c_w c_h u* (c_h = 0.006, u* = 0.005 m/s) with the slab ocean's ρ_w c_w
    @test γ ≈ model.ocean.density * model.ocean.specific_heat_capacity * 0.006 * 0.005
    @test γ ≈ 125.52 rtol = 1.0e-4
    @test SpeedyWeather.basal_melt_coefficient(nothing, sea_ice) ≈ 125.52 rtol = 1.0e-4     # without a slab ocean

    # top melt beyond the ice present (negative volume after the time step) warms the ocean instead
    sst.data .= T_f + 1
    V.data .= -0.01
    E0 = energy()
    filter!(vars, sea_ice, model)
    @test energy() ≈ E0 rtol = 1.0e-6
    @test all(V.data[ocean, :] .== 0)
    @test all(ℵ.data[ocean, :] .== 0)

    # Float32 near freezing: the payment for the melt can be below one step of the SST and round away, the ice then
    # melts only as much as the SST change pays for, so the ice does not melt for free
    for warm in (0.01f0, 0.1f0)
        sst.data .= T_f + warm
        V.data .= 1
        ℵ.data .= 1
        E0 = energy()
        nsteps = 200
        for _ in 1:nsteps
            filter!(vars, sea_ice, model)
        end
        # conserved up to the rounding of the ice volume (Float32, about 36 J/m² per step at 1 m), without the cap
        # the SST's rounding (about 6000 J/m² per step) would leak
        @test maximum(abs, energy() .- E0) <= nsteps * ρL * eps(1.0f0)
        # the ice melted is what the SST paid
        @test 1 .- V.data[ocean, :] ≈ C .* (T_f + warm .- sst.data[ocean, :]) ./ ρL rtol = 1.0e-3 atol = 1.0e-6
        @test all(sst.data[ocean, :] .>= T_f)
    end
    # warm enough to resolve each step's payment, the melt follows the basal flux, the water above freezing decaying
    # by (1 - γℵΔt/C) every step (ℵ changes negligibly)
    ℵ₁ = 1
    sst.data .= T_f + 0.1f0
    V.data .= 1
    ℵ.data .= ℵ₁
    nsteps = 200
    for _ in 1:nsteps
        filter!(vars, sea_ice, model)
    end
    melt = C * 0.1 * (1 - (1 - γ * ℵ₁ * Δt / C)^nsteps) / ρL
    @test 1 .- V.data[ocean, :] ≈ fill(melt, count(ocean), size(V, 2)) rtol = 0.05    # the SST's rounding

    # no change above freezing without ice, nor at freezing with ice
    sst.data .= T_f + 1
    V.data .= 0
    ℵ.data .= 0
    filter!(vars, sea_ice, model)
    @test all(sst.data[ocean, :] .== T_f + 1)
    sst.data .= T_f
    V.data .= 1
    filter!(vars, sea_ice, model)
    @test all(V.data[ocean, :] .== 1)

    # a concentration without volume (e.g. set or restarted after initialization) is ice of initial_thickness
    sst.data .= T_f
    V.data .= 0
    ℵ.data .= 0.4
    filter!(vars, sea_ice, model)
    @test V.data[ocean, :] ≈ fill(0.4 * sea_ice.initial_thickness, count(ocean), size(V, 2))
    @test all(ℵ.data[ocean, :] .≈ 0.4)
    @test all(V.data[.!ocean, :] .== 0) && all(ℵ.data[.!ocean, :] .== 0)

    # and a volume without concentration is ice of initial_thickness too, also when the water is just below freezing
    # (which closes open water: without the concentration first, that tiny closing would make the ice ~100 m thick)
    for T in (T_f, T_f - 0.01f0)
        sst.data .= T
        V.data .= 0.4 * sea_ice.initial_thickness
        ℵ.data .= 0
        filter!(vars, sea_ice, model)
        @test all(0.4 .<= ℵ.data[ocean, :] .< 0.42)     # + the ice frozen in open water (0.0068 m) closing it
        @test all(0.95 * sea_ice.initial_thickness .< V.data[ocean, :] ./ ℵ.data[ocean, :] .<= 1.01 * sea_ice.initial_thickness)
    end

    # over a prescribed ocean the ice grows with a nominal 50 m mixed layer, the SST is unchanged
    model = PrimitiveWetModel(spectral_grid; ocean = SeasonalOceanClimatology(spectral_grid))
    vars = initialize!(model).variables
    @test !haskey(vars.tendencies, :ocean)          # no ocean tendencies, neither of the SST nor of the sea ice
    sst = vars.prognostic.ocean.sea_surface_temperature
    vars.prognostic.ocean.sea_ice_volume .= 0
    vars.prognostic.ocean.sea_ice_concentration .= 0
    vars.parameterizations.ocean.sea_ice_top_melt .= 0
    sst.data .= T_f - 1
    filter!(vars, model.sea_ice, model)
    ocean = model.land_sea_mask.land_fraction.data .< 1
    @test all(sst.data[ocean, :] .== T_f - 1)
    @test vars.prognostic.ocean.sea_ice_volume.data[ocean, :] ≈
        fill(model.sea_ice.prescribed_ocean_heat_capacity / ρL, count(ocean), 1) rtol = 1.0e-5

    # the prescribed SST stays below freezing: the deficit sets a minimum volume that does not accumulate,
    # so the ice does not depend on the number (or length) of time steps
    V_first = copy(vars.prognostic.ocean.sea_ice_volume.data)
    for _ in 1:100
        filter!(vars, model.sea_ice, model)
    end
    @test vars.prognostic.ocean.sea_ice_volume.data == V_first
    # a larger deficit gives full cover, but never thicker ice than that
    sst.data .= T_f - 10
    filter!(vars, model.sea_ice, model)
    @test all(vars.prognostic.ocean.sea_ice_volume.data[ocean, :] .≈ model.sea_ice.initial_thickness)
    @test all(vars.prognostic.ocean.sea_ice_concentration.data[ocean, :] .≈ 1)
    # thicker ice (e.g. from an earlier interactive run) is kept, not thinned
    vars.prognostic.ocean.sea_ice_volume.data[ocean, :] .= 4
    filter!(vars, model.sea_ice, model)
    @test all(vars.prognostic.ocean.sea_ice_volume.data[ocean, :] .== 4)
end

@testset "Slab ocean pays the top melt" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    model = PrimitiveWetModel(spectral_grid; ocean = SlabOcean(spectral_grid))
    vars = initialize!(model).variables
    ocean = model.land_sea_mask.land_fraction.data .< 1
    dsst = vars.tendencies.ocean.sea_surface_temperature

    vars.parameterizations.ocean.sea_ice_top_melt .= 0
    SpeedyWeather.timestep!(vars, model.ocean, model)
    dsst0 = copy(dsst.data)

    vars.parameterizations.ocean.sea_ice_top_melt .= 10
    SpeedyWeather.timestep!(vars, model.ocean, model)
    @test (dsst0 .- dsst.data)[ocean] ≈ fill(10 / model.ocean.heat_capacity_mixed_layer, count(ocean)) rtol = 1.0e-3

    # and after the time step the top melt is removed from the ice volume (here of ice in the warm summer sun), the
    # area shrinking by Hibler's melt law; at freezing no bottom melt or freezing
    po = vars.prognostic.ocean
    po.sea_ice_volume .= 1
    po.sea_ice_concentration .= 0.8
    vars.parameterizations.surface_shortwave_down .= 1000
    vars.parameterizations.surface_longwave_down .= 350
    vars.parameterizations.surface_air_temperature .= 280
    vars.parameterizations.surface_pressure .= 1.0e5
    SpeedyWeather.timestep!(vars, model.sea_ice, model)
    top_melt = vars.parameterizations.ocean.sea_ice_top_melt.data
    @test all(top_melt[ocean] .> 0)
    @test !haskey(vars.tendencies.ocean, :sea_ice_volume)     # no tendency, the volume changes in filter!
    @test !haskey(vars.tendencies.ocean, :sea_ice_concentration)
    po.sea_surface_temperature .= model.sea_ice.freezing_temperature
    filter!(vars, model.sea_ice, model)
    Δt = SpeedyWeather.time_step(model.time_stepping, :ocean, vars.prognostic.clock)
    V_new = 1 .- top_melt[ocean] .* Δt ./ (model.sea_ice.density * model.sea_ice.latent_heat_fusion)
    @test po.sea_ice_volume.data[ocean, 1] ≈ max.(V_new, 0) rtol = 1.0e-4
    @test po.sea_ice_concentration.data[ocean, 1] ≈ 0.8f0 .* sqrt.(clamp.(V_new, 0, 1)) rtol = 1.0e-4
end

@testset "Drag over sea ice" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    model = PrimitiveWetModel(spectral_grid)
    vars = initialize!(model).variables
    drag = model.boundary_layer.drag
    @test drag isa BulkRichardsonDrag
    sea_ice = model.sea_ice
    po, pp = vars.prognostic.ocean, vars.parameterizations.ocean
    ij = findfirst(model.land_sea_mask.land_fraction.data .== 0)
    vars.grid.temperature .= 260
    vars.grid.humidity .= 1.0e-3
    vars.parameterizations.surface_wind_speed .= 5
    vars.parameterizations.surface_pressure .= 1.0e5
    z = 50.0f0
    ΔΦ₀ = model.planet.gravity * z
    C_neutral = SpeedyWeather.neutral_transfer_coefficient(z, sea_ice.roughness_length, sea_ice.roughness_length, drag.von_Karman)

    # ice warmer than the air (unstable): the neutral drag with the ice roughness
    po.sea_ice_concentration.data[ij, :] .= 0.5
    po.sea_ice_surface_temperature[ij] = 270
    Ri = SpeedyWeather.sea_ice_drag!(ij, vars, sea_ice, 0.1f0, z, ΔΦ₀, drag, model)
    @test pp.sea_ice_drag[ij] ≈ C_neutral           # for heat and humidity
    @test !haskey(pp, :sea_ice_drag_heat) && !haskey(pp, :sea_ice_drag_humidity)
    @test Ri < 0.1f0 / 2                            # the mean of open water and the unstable ice

    # ice much colder than the air (stable): less drag, at least the minimum
    po.sea_ice_surface_temperature[ij] = 220
    SpeedyWeather.sea_ice_drag!(ij, vars, sea_ice, 0.1f0, z, ΔΦ₀, drag, model)
    @test drag.drag_min <= pp.sea_ice_drag[ij] < C_neutral

    # without ice the ocean part's Ri is that of open water, exactly
    po.sea_ice_concentration.data[ij, :] .= 0
    @test SpeedyWeather.sea_ice_drag!(ij, vars, sea_ice, 0.1f0, z, ΔΦ₀, drag, model) == 0.1f0

    # sea ice without a surface temperature: open water only, nothing stored
    @test SpeedyWeather.sea_ice_drag!(ij, vars, PrescribedSeaIce(), 0.1f0, z, ΔΦ₀, drag, model) == 0.1f0
    @test SpeedyWeather.sea_ice_drag!(ij, vars, nothing, 0.1f0, z, ΔΦ₀, drag, model) == 0.1f0

    # constant drag: the ocean's drag over the ice
    constant = ConstantDrag(spectral_grid, ocean_drag = 2.0e-3)
    SpeedyWeather.boundary_layer_drag!(ij, vars, constant, model)
    @test pp.sea_ice_drag[ij] == 2.0f-3
end

@testset "Sensible and latent heat over sea ice" begin
    # tiles: open water from its surface, ice from its own, weighted by the concentration
    @test SpeedyWeather.tiled_flux(0.0f0, 2.0f0, 280.0f0, 3.0f0, 250.0f0, 260.0f0) == (2.0f0 * 20, 2.0f0)
    @test SpeedyWeather.tiled_flux(1.0f0, 2.0f0, 280.0f0, 3.0f0, 250.0f0, 260.0f0) == (3.0f0 * -10, 3.0f0)
    @test all(SpeedyWeather.tiled_flux(0.5f0, 2.0f0, 280.0f0, 3.0f0, 250.0f0, 260.0f0) .≈ (5.0f0, 2.5f0))

    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    for sea_ice in (ThermodynamicSeaIce(spectral_grid), PrescribedSeaIce())
        model = PrimitiveWetModel(spectral_grid; sea_ice)
        vars = initialize!(model).variables
        po, pp = vars.prognostic.ocean, vars.parameterizations.ocean
        ij = findfirst(model.land_sea_mask.land_fraction.data .== 0)
        ρ, V, d_water, d_ice = 1.3f0, 5.0f0, 1.5f-3, 1.0f-3
        vars.parameterizations.surface_air_density .= ρ
        vars.parameterizations.surface_wind_speed .= V
        vars.parameterizations.surface_pressure .= 1.0e5
        vars.parameterizations.surface_air_temperature .= 260
        vars.grid.humidity .= 1.0e-3
        po.sea_surface_temperature .= 271.35
        po.sea_ice_concentration .= 0.5
        pp.boundary_layer_drag_heat .= d_water
        pp.boundary_layer_drag_humidity .= d_water
        heat = model.surface_heat_flux.ocean
        humidity = model.surface_humidity_flux.ocean
        cₚ = model.atmosphere.heat_capacity
        q_sat(T) = SpeedyWeather.saturation_humidity(T, 1.0f5, model.atmosphere)
        damping(conductance, scheme) = SpeedyWeather.surface_flux_damping(scheme.time_integration, conductance, 1.0f5, model)

        if sea_ice isa ThermodynamicSeaIce      # tiled, from the ice surface temperature, no insulation
            po.sea_ice_surface_temperature .= 250
            pp.sea_ice_drag .= d_ice
            SpeedyWeather.surface_heat_flux!(ij, vars, heat, model)
            SpeedyWeather.surface_humidity_flux!(ij, vars, humidity, model)
            c_water, c_ice = ρ * d_water * V, ρ * d_ice * V
            D = damping((c_water + c_ice) / 2, heat)
            @test pp.sensible_heat_flux[ij] ≈ D * cₚ * (c_water * (271.35f0 - 260) + c_ice * (250 - 260)) / 2 rtol = 1.0e-5
            c_heat, c_humidity = ice_exchange(vars, model, ij)      # as the ice surface balance recomputes it
            @test c_heat ≈ D * c_ice rtol = 1.0e-5
            D = damping((c_water + c_ice) / 2, humidity)
            @test pp.surface_humidity_flux[ij] ≈
                D * (c_water * (q_sat(271.35f0) - 1.0f-3) + c_ice * (q_sat(250.0f0) - 1.0f-3)) / 2 rtol = 1.0e-5
            @test c_humidity ≈ D * c_ice rtol = 1.0e-5
            # the recomputed exchange is exactly the ice part of the fluxes just computed: rebuild them from it
            T_w, T_i, T_a = 271.35f0, 250.0f0, 260.0f0
            D_heat = damping((c_water + c_ice) / 2, heat)
            @test c_heat == D_heat * c_ice
            @test pp.sensible_heat_flux[ij] ≈ cₚ * ((D_heat * c_water) * (T_w - T_a) + c_heat * (T_i - T_a)) / 2 rtol = 1.0e-6
            @test c_humidity == D * c_ice
            @test !haskey(pp, :sea_ice_heat_conductance) && !haskey(pp, :sea_ice_humidity_conductance)
            @test !haskey(pp, :sea_ice_air_humidity)  # the ice surface reads the grid humidity
        else                                    # no ice surface temperature: the insulation factor as before
            @test !haskey(po, :sea_ice_surface_temperature)
            SpeedyWeather.surface_heat_flux!(ij, vars, heat, model)
            insulation = 1 + 0.5f0 / heat.sea_ice_insulation
            c = ρ * d_water * V / insulation
            @test pp.sensible_heat_flux[ij] ≈ damping(c, heat) * cₚ * c * (271.35f0 - 260) rtol = 1.0e-5
        end
    end
end

@testset "Sea ice albedo tiled in the ocean albedo" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    for ocean_albedo in (OceanSeaIceAlbedo(spectral_grid), JinOceanAlbedo(spectral_grid))
        albedo = OceanLandAlbedo(spectral_grid; ocean = ocean_albedo)
        model = PrimitiveWetModel(spectral_grid; albedo)
        vars = initialize!(model).variables
        vars.parameterizations.cos_zenith .= 0.5
        vars.parameterizations.surface_wind_speed .= 5
        ij = 1
        mean_albedo(ℵ) = (
            vars.prognostic.ocean.sea_ice_concentration .= ℵ;
            SpeedyWeather.parameterization!(ij, vars, albedo, model); vars.parameterizations.ocean.albedo[ij]
        )
        α_water = mean_albedo(0)
        @test SpeedyWeather.sea_ice_albedo(albedo) == ocean_albedo.albedo_ice               # the ice tile, no array
        @test !haskey(vars.parameterizations.ocean, :sea_ice_albedo)
        @test mean_albedo(1) ≈ ocean_albedo.albedo_ice                                      # full cover: the ice
        @test mean_albedo(0.5) ≈ (α_water + ocean_albedo.albedo_ice) / 2                    # linear in ℵ
    end

    # an ocean albedo without sea ice: no ice tile, the ice surface balance uses the ocean albedo
    model = PrimitiveWetModel(spectral_grid; albedo = OceanLandAlbedo(spectral_grid; ocean = GlobalConstantAlbedo(spectral_grid)))
    vars = initialize!(model).variables
    @test !haskey(vars.parameterizations.ocean, :sea_ice_albedo)
    @test isnothing(SpeedyWeather.sea_ice_albedo(model.albedo))
end

@testset "Sea ice output variables" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    model = PrimitiveWetModel(spectral_grid)
    simulation = initialize!(model)
    vars = simulation.variables
    vars.prognostic.ocean.sea_ice_volume .= 1.5
    vars.prognostic.ocean.sea_ice_surface_temperature .= 250
    volume = OutputVariables.SeaIceVolume()
    surface_temperature = OutputVariables.SeaIceSurfaceTemperature()
    @test volume isa SpeedyWeather.AbstractOutputVariable
    @test OutputVariables.path(volume, simulation) === vars.prognostic.ocean.sea_ice_volume
    @test OutputVariables.path(surface_temperature, simulation) === vars.prognostic.ocean.sea_ice_surface_temperature
    @test surface_temperature.transform(250.0f0) ≈ 250 - 273.15     # written in ˚C
    @test volume.unit == "m"
end

@testset "Sea ice surface temperature in restart files" begin
    spectral_grid = SpectralGrid(truncation = 15, nlayers = 4)
    model = PrimitiveWetModel(spectral_grid)
    model.feedback.verbose = false
    simulation = initialize!(model)
    run!(simulation, steps = 4)
    T_ice = simulation.variables.prognostic.ocean.sea_ice_surface_temperature
    T_ice .= 240 .+ 30 .* rand(spectral_grid.npoints)
    # and the volume and concentration (prognostic, so restarted with the other prognostic variables)
    po = simulation.variables.prognostic.ocean
    po.sea_ice_concentration.data .= rand(size(po.sea_ice_concentration.data)...)
    po.sea_ice_volume.data .= 2 .* po.sea_ice_concentration.data
    concentration, volume = copy(po.sea_ice_concentration.data), copy(po.sea_ice_volume.data)

    path = mktempdir()
    restart = WriteVariablesRestartFile(path = joinpath(path, "run_0001"), write_only_with_output = false)
    SpeedyWeather.finalize!(restart, simulation.variables, model)

    model2 = PrimitiveWetModel(spectral_grid, initial_conditions = StartFromFile(; path))
    simulation2 = initialize!(model2)
    @test simulation2.variables.prognostic.ocean.sea_ice_surface_temperature == T_ice
    @test simulation2.variables.prognostic.ocean.sea_ice_concentration.data == concentration
    @test simulation2.variables.prognostic.ocean.sea_ice_volume.data == volume
end

@testset "Sea ice surface balance converges as Icepack requires" begin
    # Icepack's criteria (Bitz and Lipscomb 1999): |ΔT| ≤ 5e-4 K and energy error ≤ 1e-3 W/m² (or one Float32 ulp of
    # the ice surface temperature), against the Float64 root by bisection, from the starts seen in runs and beyond
    atm32, atm64 = SpeedyWeather.EarthAtmosphere(Float32), SpeedyWeather.EarthAtmosphere(Float64)
    σ, T_f, T_m, p = 5.67e-8, 271.35, 273.15, 1.0e5
    cₚ = Float64(atm64.heat_capacity)
    Lᵥ = Float64(SpeedyWeather.latent_heat_condensation(atm64))
    q_sat(T) = SpeedyWeather.saturation_humidity(T, p, atm64)
    function check(A, G, ϵσ, H, LCQ, T_a, q_a, T_start, nsteps)
        f(T) = ϵσ * T^4 + G * (T - T_f) + H * (T - T_a) + LCQ * (q_sat(T) - q_a) - A
        lo, hi = 100.0, 400.0
        for _ in 1:200
            mid = (lo + hi) / 2
            f(mid) > 0 ? (hi = mid) : (lo = mid)
        end
        root = min((lo + hi) / 2, T_m)
        T = SpeedyWeather.sea_ice_surface_balance(
            Float32.((A, G, ϵσ, H, LCQ, T_a, q_a, p))..., atm32, Float32(T_f), 150.0f0, Float32(T_m), Float32(T_start), nsteps
        )[1]
        energy_error = root >= T_m ? abs(max(-f(Float64(T)), 0) - max(-f(T_m), 0)) : abs(f(Float64(T)))
        slope = 4ϵσ * root^3 + G + H + LCQ * SpeedyWeather.grad_saturation_humidity(root, p, atm64)
        return isfinite(T) && abs(T - root) <= 5.0e-4 && energy_error <= max(1.0e-3, eps(Float32(root)) * slope)
    end
    # thin to thick ice, calm to windy, dry to saturated air, polar night to melting, starts ±40 K and at freezing
    cases = [
        (A, G, ϵ * σ, H, Lᵥ * H / cₚ, T_a, RH * q_sat(T_a), start)
            for ϵ in (0.98, 0.65), G in (0.1, 0.8, 10.0), H in (0.0, 8.0, 50.0), RH in (0.5, 1.0),
            T_a in (200.0, 240.0, 270.0, 280.0), A in (50.0, 300.0, 650.0), start in (-40.0, -15.0, 15.0, 40.0, NaN)
    ]
    # start from the previous ice surface temperature (root ± δ), or (NaN) from freezing as new ice does
    function start_temperature(A, G, ϵσ, H, LCQ, T_a, q_a, δ)
        isnan(δ) && return T_f
        f(T) = ϵσ * T^4 + G * (T - T_f) + H * (T - T_a) + LCQ * (q_sat(T) - q_a) - A
        lo, hi = 100.0, 400.0
        for _ in 1:200
            mid = (lo + hi) / 2
            f(mid) > 0 ? (hi = mid) : (lo = mid)
        end
        return (lo + hi) / 2 + δ
    end
    passed(nsteps) = count(cases) do (A, G, ϵσ, H, LCQ, T_a, q_a, δ)
        check(A, G, ϵσ, H, LCQ, T_a, q_a, start_temperature(A, G, ϵσ, H, LCQ, T_a, q_a, δ), nsteps)
    end
    @test passed(6) == length(cases)            # the default number of Newton steps
    @test passed(4) < length(cases)             # 4 are not enough for some cases: the test can fail
end

@testset "Ice surface temperature bounded below for unphysical inputs" begin
    # a negative surface shortwave radiation (seen from the two-band shortwave at a low sun) at -72°C air over thick
    # ice, the Earth-run point that blew up: the balance has no solution above 0 K, Newton goes to negative
    # temperatures where the saturation humidity is Inf, and then NaN
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    sea_ice = ThermodynamicSeaIce(spectral_grid, conductivity = 2)      # as in that run
    model = PrimitiveWetModel(spectral_grid; ocean = SlabOcean(spectral_grid), sea_ice)
    vars = initialize!(model).variables
    @test sea_ice.minimum_temperature == 150
    atmosphere = model.atmosphere
    G = sea_ice.conductivity / SpeedyWeather.sea_ice_thickness(2.86f0, 1.0f0, sea_ice.minimum_thickness)
    ϵσ = Float32(0.98 * 5.67e-8)
    cH, LcQ = Float32(atmosphere.heat_capacity * 5.4e-5), Float32(SpeedyWeather.latent_heat_condensation(atmosphere) * 5.4e-5)
    T_f, T_m = sea_ice.freezing_temperature, sea_ice.melting_temperature
    balance(A, T_min, T_start) = SpeedyWeather.sea_ice_surface_balance(
        A, G, ϵσ, cH, LcQ, 201.7f0, 2.1f-5, 97437.0f0, atmosphere, T_f, T_min, T_m, T_start, sea_ice.newton_steps,
    )
    A = (1 - 0.6f0) * -618.0f0 + 26.0f0           # absorbed radiation, negative
    for T_start in (181.0f0, 55.8f0, 30.0f0)
        T, F_c, surplus = balance(A, sea_ice.minimum_temperature, T_start)
        @test T == sea_ice.minimum_temperature
        @test isfinite(F_c) && surplus == 0
    end
    @test !isfinite(balance(A, -Inf32, 55.8f0)[1])  # the same without the bound

    # physical inputs are not affected: the bound is far below the solution
    for A in (20.0f0, 100.0f0, 300.0f0), T_start in (181.0f0, 250.0f0, T_f)
        @test balance(A, sea_ice.minimum_temperature, T_start) === balance(A, -Inf32, T_start)
    end

    # in the model: ice stays finite and at the bound, the ocean below too
    po, pp, p = vars.prognostic.ocean, vars.parameterizations.ocean, vars.parameterizations
    ij = findfirst(model.land_sea_mask.land_fraction.data .< 1)
    po.sea_ice_volume.data .= 0
    po.sea_ice_volume.data[ij, :] .= 2.86
    po.sea_ice_concentration.data .= po.sea_ice_volume.data .> 0
    po.sea_ice_surface_temperature[ij] = 55.8
    p.surface_shortwave_down .= -618
    p.surface_longwave_down .= 26
    p.surface_air_temperature .= 201.7
    p.surface_pressure .= 97437
    vars.grid.humidity .= 2.1e-5
    set_ice_exchange!(vars, model, 0.054)     # about 5.4e-5 kg/m²/s
    SpeedyWeather.sea_ice_surface_temperature!(vars, sea_ice, model)
    @test po.sea_ice_surface_temperature[ij] == sea_ice.minimum_temperature
    @test all(isfinite, pp.sea_ice_top_melt.data)
    SpeedyWeather.sea_ice_timestep!(vars, model)                # the sea ice step, then the ocean with its ice
    SpeedyWeather.ocean_timestep!(vars, model)
    filter!(vars, sea_ice, model)                               # the top melt is removed from the volume
    @test all(isfinite, po.sea_ice_volume.data) && all(isfinite, po.sea_surface_temperature.data)
end

@testset "Basal melt does not cool the water below freezing" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    model = PrimitiveWetModel(spectral_grid; ocean = SlabOcean(spectral_grid))
    vars = initialize!(model).variables
    sea_ice = model.sea_ice
    T_f = sea_ice.freezing_temperature
    sst = vars.prognostic.ocean.sea_surface_temperature
    V = vars.prognostic.ocean.sea_ice_volume
    ocean = model.land_sea_mask.land_fraction.data .< 1
    for (warm, volume) in ((0.01, 5.0), (0.5, 5.0), (2.0, 0.1), (2.0, 5.0), (10.0, 0.01))
        sst.data .= T_f + warm
        V.data .= volume
        filter!(vars, sea_ice, model)
        @test all(sst.data[ocean, :] .>= T_f)
        @test all(V.data[ocean, :] .>= 0)
    end
end

@testset "Open water without ice: fluxes and drag as without sea ice" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    function surface(sea_ice, ℵ, T_i)
        model = PrimitiveWetModel(spectral_grid; sea_ice)
        vars = initialize!(model).variables
        ij = findfirst(model.land_sea_mask.land_fraction.data .== 0)
        # lowermost layer 800 m above the surface (the geopotential is only computed in a time step)
        g = model.planet.gravity
        vars.dynamics.geopotential.data[ij, :] .= g * (model.orography.orography[ij] + 800)
        vars.grid.temperature .= 265
        vars.grid.humidity .= 1.5e-3
        vars.parameterizations.surface_air_temperature .= 266
        vars.parameterizations.surface_air_density .= 1.3
        vars.parameterizations.surface_wind_speed .= 6
        vars.parameterizations.surface_pressure .= 1.0e5
        vars.prognostic.ocean.sea_surface_temperature .= 272
        haskey(vars.prognostic.ocean, :sea_ice_concentration) && (vars.prognostic.ocean.sea_ice_concentration .= ℵ)
        haskey(vars.prognostic.ocean, :sea_ice_surface_temperature) && (vars.prognostic.ocean.sea_ice_surface_temperature .= T_i)
        SpeedyWeather.boundary_layer_drag!(ij, vars, model.boundary_layer.drag, model)
        SpeedyWeather.surface_heat_flux!(ij, vars, model.surface_heat_flux.ocean, model)
        SpeedyWeather.surface_humidity_flux!(ij, vars, model.surface_humidity_flux.ocean, model)
        p, po = vars.parameterizations, vars.parameterizations.ocean
        # the atmosphere receives exactly the stored ocean fluxes (weighted by the ocean fraction)
        pₛ, ocean_fraction = 1.0f5, 1 - model.land_sea_mask.land_fraction[ij]
        dTdt = SpeedyWeather.get_tendency_step(vars.tendencies.grid.temperature, model.time_stepping, model.surface_heat_flux.ocean)
        dqdt = SpeedyWeather.get_tendency_step(vars.tendencies.grid.humidity, model.time_stepping, model.surface_humidity_flux.ocean)
        @test dTdt[ij, end] ≈ SpeedyWeather.surface_flux_to_tendency(ocean_fraction * po.sensible_heat_flux[ij] / model.atmosphere.heat_capacity, pₛ, model) rtol = 1.0e-5
        @test dqdt[ij, end] ≈ SpeedyWeather.surface_flux_to_tendency(ocean_fraction * po.surface_humidity_flux[ij], pₛ, model) rtol = 1.0e-5
        return (
            Ri = p.surface_bulk_richardson[ij], momentum = po.boundary_layer_drag_momentum[ij],
            heat = po.boundary_layer_drag_heat[ij], humidity = po.boundary_layer_drag_humidity[ij],
            sensible = po.sensible_heat_flux[ij], evaporation = po.surface_humidity_flux[ij],
        )
    end
    no_sea_ice = surface(nothing, 0, 0)
    @test surface(ThermodynamicSeaIce(spectral_grid), 0, 230) == no_sea_ice      # bit for bit, whatever T_i
    @test surface(ThermodynamicSeaIce(spectral_grid), 0, 270) == no_sea_ice

    # with ice the momentum drag stays that of open water (no ice roughness for momentum in this version),
    # only the Richardson number of the mixing and the heat and humidity fluxes change
    cold_ice = surface(ThermodynamicSeaIce(spectral_grid), 0.5, 230)
    @test cold_ice.momentum == no_sea_ice.momentum
    @test cold_ice.heat == no_sea_ice.heat              # the open water's own drag, the ice has its own
    @test cold_ice.Ri > no_sea_ice.Ri                   # cold ice: more stable
    @test cold_ice.sensible < no_sea_ice.sensible
end

@testset "Restart file without an ice surface temperature" begin
    # e.g. written with PrescribedSeaIce (or before this version): the concentration is restored, the ice surface
    # starts at freezing
    spectral_grid = SpectralGrid(truncation = 15, nlayers = 4)
    model = PrimitiveWetModel(spectral_grid; sea_ice = PrescribedSeaIce())
    model.feedback.verbose = false
    simulation = initialize!(model)
    run!(simulation, steps = 2)
    @test !haskey(simulation.variables.prognostic.ocean, :sea_ice_surface_temperature)
    path = mktempdir()
    restart = WriteVariablesRestartFile(path = joinpath(path, "run_0001"), write_only_with_output = false)
    SpeedyWeather.finalize!(restart, simulation.variables, model)

    sea_ice = ThermodynamicSeaIce(spectral_grid)
    model2 = PrimitiveWetModel(spectral_grid; sea_ice, initial_conditions = StartFromFile(; path))
    simulation2 = initialize!(model2)
    @test all(simulation2.variables.prognostic.ocean.sea_ice_surface_temperature.data .== sea_ice.freezing_temperature)
end

@testset "Ice surface balance closes after the sea ice step" begin
    # independent of the code's assembly: absorbed radiation - emission - sensible - latent + conduction = top melt
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    model = PrimitiveWetModel(spectral_grid; ocean = SlabOcean(spectral_grid))
    vars = initialize!(model).variables
    sea_ice, atmosphere = model.sea_ice, model.atmosphere
    po, pp, p = vars.prognostic.ocean, vars.parameterizations.ocean, vars.parameterizations
    ij = findfirst(model.land_sea_mask.land_fraction.data .< 1)
    po.sea_ice_volume.data[ij, :] .= 1
    po.sea_ice_concentration.data[ij, :] .= 0.8
    ℵ = po.sea_ice_concentration.data[ij, 1]
    h = SpeedyWeather.sea_ice_thickness(1.0f0, ℵ, sea_ice.minimum_thickness)
    ϵσ = SpeedyWeather.ocean_emissivity(model) * atmosphere.stefan_boltzmann
    cₚ, Lᵥ = atmosphere.heat_capacity, SpeedyWeather.latent_heat_condensation(atmosphere)
    T_f = sea_ice.freezing_temperature
    for (shortwave, longwave, T_air, q_air, conductance) in
        ((0, 150, 240, 1.0f-4, 0.002), (300, 250, 260, 1.0f-3, 0.01), (50, 220, 255, 2.0f-4, 0.0), (900, 320, 276, 4.0f-3, 0.01))
        p.surface_shortwave_down[ij] = shortwave
        p.surface_longwave_down[ij] = longwave
        p.surface_air_temperature[ij] = T_air
        p.surface_pressure[ij] = 1.0e5
        vars.grid.humidity .= q_air         # the lowermost layer's, read by the ice surface balance
        set_ice_exchange!(vars, model, conductance / 1.0e-3, ij = ij:ij)
        c_heat, c_humidity = ice_exchange(vars, model, ij)
        po.sea_ice_surface_temperature[ij] = T_f
        SpeedyWeather.sea_ice_surface_temperature!(vars, sea_ice, model)
        T = Float64(po.sea_ice_surface_temperature[ij])
        q_sat = SpeedyWeather.saturation_humidity(T, 1.0e5, atmosphere)
        net = (1 - SpeedyWeather.sea_ice_albedo(model.albedo)) * shortwave + longwave - ϵσ * T^4 - cₚ * c_heat * (T - T_air) -
            Lᵥ * c_humidity * (q_sat - q_air) + sea_ice.conductivity / h * (T_f - T)
        @test net ≈ pp.sea_ice_top_melt[ij] / ℵ atol = 0.05             # [W/m²] of ice
        @test T <= sea_ice.melting_temperature
    end
end

# energy of the slab ocean and the sea ice (ocean heat minus latent heat in ice) changes exactly by the surface fluxes
# the atmosphere receives, also with the ice surface balance solved after the radiation and fluxes
mutable struct SeaIceEnergyLedger <: SpeedyWeather.AbstractCallback
    weights::Vector{Float64}        # area weights of the ocean part of each grid point
    energy::Float64
    residuals::Vector{Float64}
end

function sea_ice_energy(ledger::SeaIceEnergyLedger, vars, model)
    ocean = vars.prognostic.ocean
    C = model.ocean.heat_capacity_mixed_layer
    sst = ocean.sea_surface_temperature.data[:, 1]
    haskey(ocean, :sea_ice_volume) || return sum(ledger.weights .* C .* sst)     # e.g. PrescribedSeaIce
    ρL = model.sea_ice.density * model.sea_ice.latent_heat_fusion
    return sum(ledger.weights .* (C .* sst .- ρL .* ocean.sea_ice_volume.data[:, 1]))
end

SpeedyWeather.initialize!(ledger::SeaIceEnergyLedger, vars, model) = (ledger.energy = sea_ice_energy(ledger, vars, model); nothing)
SpeedyWeather.finalize!(::SeaIceEnergyLedger, args...) = nothing

function SpeedyWeather.callback!(ledger::SeaIceEnergyLedger, vars, model)
    p, po = vars.parameterizations, vars.parameterizations.ocean
    Lᵥ = SpeedyWeather.latent_heat_condensation(model.atmosphere)
    Δt = SpeedyWeather.time_step(model.time_stepping, :ocean, vars.prognostic.clock)
    flux = p.surface_shortwave_down.data .- po.surface_shortwave_up.data .- po.surface_longwave_up.data .+
        p.surface_longwave_down.data .- Lᵥ .* po.surface_humidity_flux.data .- po.sensible_heat_flux.data
    energy = sea_ice_energy(ledger, vars, model)
    push!(ledger.residuals, (energy - ledger.energy) / Δt - sum(ledger.weights .* flux))
    ledger.energy = energy
    return nothing
end

@testset "Energy closure with the ice surface balance" begin
    # also fails with the sea ice and ocean time steps swapped (the ocean would use the previous step's top melt)
    @testset for SeaIce in (ThermodynamicSeaIce, PrescribedSeaIce)
        spectral_grid = SpectralGrid(NF = Float64, truncation = 21, nlayers = 5)
        sea_ice = SeaIce === PrescribedSeaIce ? PrescribedSeaIce() : ThermodynamicSeaIce(spectral_grid)
        model = PrimitiveWetModel(spectral_grid; ocean = SlabOcean(spectral_grid), sea_ice)
        model.feedback.verbose = false
        simulation = initialize!(model)
        vars = simulation.variables
        land_fraction = model.land_sea_mask.land_fraction.data
        ocean = vars.prognostic.ocean
        # ice (ℵ = 0.9) where the water is within 1 K of freezing
        T_f = SeaIce === PrescribedSeaIce ? 271.35 : sea_ice.freezing_temperature
        cold = (land_fraction .< 1) .& (ocean.sea_surface_temperature.data[:, 1] .< T_f + 1)
        @test count(cold) > 0
        haskey(ocean, :sea_ice_volume) && (ocean.sea_ice_volume.data[cold, :] .= 0.9 * sea_ice.initial_thickness)
        ocean.sea_ice_concentration.data[cold, :] .= 0.9

        grid = spectral_grid.grid
        solid_angles = SpeedyWeather.RingGrids.get_solid_angles(grid)
        weights = zeros(length(land_fraction))
        for (j, ring) in enumerate(SpeedyWeather.RingGrids.eachring(grid))
            weights[ring] .= solid_angles[j] / 4π
        end
        weights .*= (1 .- land_fraction) .* (land_fraction .< 1)

        ledger = SeaIceEnergyLedger(weights, 0.0, Float64[])
        add!(model.callbacks, :energy_ledger => ledger)
        run!(simulation, period = Day(2))

        residuals = ledger.residuals[3:end]     # the first two steps start the time stepping
        @test maximum(abs, residuals) < 1.0e-7  # [W/m²] of planet, Float64 round-off (about 2.5e-8)
        @test any(vars.prognostic.ocean.sea_ice_concentration.data .> 0)
    end
end

@testset "Sea ice with a leapfrogged ocean" begin
    # every ocean time level is adjusted every time step, so each loses one time step of top melt, as the leapfrogged
    # ocean pays it on average (each of its levels steps over 2Δt every other step)
    for time_stepping in (Leapfrog, spectral_grid -> Leapfrog(spectral_grid, ocean = nothing))
        spectral_grid = SpectralGrid(truncation = 21, nlayers = 4)
        model = PrimitiveWetModel(spectral_grid; time_stepping = time_stepping(spectral_grid))
        simulation = initialize!(model)
        run!(simulation, steps = 3)
        @test simulation.model.feedback.nans_detected == false
        vars = simulation.variables
        V = vars.prognostic.ocean.sea_ice_volume
        nlevels = size(V.data, 2)
        ocean = model.land_sea_mask.land_fraction.data .< 1
        vars.prognostic.ocean.sea_surface_temperature.data .= model.sea_ice.freezing_temperature
        V.data .= 1
        vars.prognostic.ocean.sea_ice_concentration.data .= 0.9
        vars.parameterizations.ocean.sea_ice_top_melt .= 100
        filter!(vars, model.sea_ice, model)
        Δt_ocean = SpeedyWeather.time_step(model.time_stepping, :ocean, vars.prognostic.clock)
        ρL = model.sea_ice.density * model.sea_ice.latent_heat_fusion
        @test 1 .- V.data[ocean, :] ≈ fill(100 * Δt_ocean / nlevels / ρL, count(ocean), nlevels) rtol = 1.0e-3
        @test 100 * Δt_ocean / nlevels ≈ 100 * model.time_stepping.Δt rtol = 1.0e-5
    end
end

@testset "Sea ice over a prescribed ocean with a leapfrogged ocean" begin
    # a prescribed SST has no time levels, while the ice has two under a leapfrogged ocean: both levels read the one SST
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 4)
    for Ocean in (SeasonalOceanClimatology, ConstantOceanClimatology)
        model = PrimitiveWetModel(
            spectral_grid; ocean = Ocean(spectral_grid),
            time_stepping = Leapfrog(spectral_grid, ocean = nothing)
        )
        simulation = initialize!(model)
        run!(simulation, steps = 3)
        @test simulation.model.feedback.nans_detected == false
        vars = simulation.variables
        sst = vars.prognostic.ocean.sea_surface_temperature
        V = vars.prognostic.ocean.sea_ice_volume
        ℵ = vars.prognostic.ocean.sea_ice_concentration
        @test size(V.data, 2) == 2 && ndims(sst.data) == 1
        ocean = model.land_sea_mask.land_fraction.data .< 1
        sst.data .= model.sea_ice.freezing_temperature - 1
        V.data .= 0
        ℵ.data .= 0
        vars.parameterizations.ocean.sea_ice_top_melt .= 0
        filter!(vars, model.sea_ice, model)
        @test all(V.data[ocean, 1] .> 0) && V.data[:, 1] == V.data[:, 2] && ℵ.data[:, 1] == ℵ.data[:, 2]
        @test all(sst.data .== model.sea_ice.freezing_temperature - 1)     # a prescribed SST is not changed
    end
end
