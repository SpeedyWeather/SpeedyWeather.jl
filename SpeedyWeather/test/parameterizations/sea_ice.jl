@testset "Sea ice thickness, volume and concentration" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5)
    sea_ice = ThermodynamicSeaIce(spectral_grid)
    (; thin_ice_thickness, pack_ice_thickness) = sea_ice

    @test SpeedyWeather.sea_ice_thickness(0, sea_ice) == thin_ice_thickness
    @test SpeedyWeather.sea_ice_thickness(1, sea_ice) == pack_ice_thickness

    # the concentration is the exact inverse of the volume, also for a fixed thickness (pack = thin)
    @testset for sea_ice in (sea_ice, ThermodynamicSeaIce(spectral_grid, pack_ice_thickness = 0.2))
        ℵs = Float32.(0:0.01:1)
        Vs = SpeedyWeather.sea_ice_volume.(ℵs, Ref(sea_ice))
        @test all(diff(Vs) .> 0)
        @test SpeedyWeather.sea_ice_concentration.(Vs, Ref(sea_ice)) ≈ ℵs atol = 1.0e-6
        @test SpeedyWeather.sea_ice_concentration(-1.0f0, sea_ice) == 0
        @test SpeedyWeather.sea_ice_concentration(10.0f0, sea_ice) == 1
    end

    # beyond full cover the ice thickens: h = V, continuous at V = pack_ice_thickness
    h(V) = SpeedyWeather.sea_ice_thickness_from_volume(V, sea_ice)
    @test h(4.0f0) ≈ 4
    @test h(pack_ice_thickness) ≈ pack_ice_thickness
    @test h(pack_ice_thickness - 1.0f-4) ≈ pack_ice_thickness atol = 1.0e-3
    @test h(0.0f0) == thin_ice_thickness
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
        SpeedyWeather.sea_ice_surface_balance(A, G, ϵσ, cH, LcQ, T_a, q_a, pₛ, atmosphere, T_f, T_m, T_start, nsteps)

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
    po.sea_ice_concentration.data .= SpeedyWeather.sea_ice_concentration.(po.sea_ice_volume.data, Ref(sea_ice))
    ℵ = po.sea_ice_concentration.data[ij_ice, 1]
    T_ice[ij_ice] = 245
    T_ice[ij_water] = 250
    vars.parameterizations.surface_shortwave_down .= 100
    vars.parameterizations.surface_longwave_down .= 200
    vars.parameterizations.surface_air_temperature .= 250
    vars.parameterizations.surface_pressure .= 1.0e5
    pp.sea_ice_albedo .= 0.6
    pp.sea_ice_air_humidity .= 5.0e-4
    pp.sea_ice_heat_conductance .= 0.01
    pp.sea_ice_humidity_conductance .= 0.01

    SpeedyWeather.sea_ice_surface_temperature!(vars, sea_ice, model)

    # the ice point: the surface balance with this step's radiation and the exchange of the surface fluxes,
    # starting from the previous ice surface temperature, emitting with the radiation's ocean emissivity
    @test SpeedyWeather.ocean_emissivity(model) == model.radiation.longwave.radiative_transfer.emissivity_ocean
    NF = eltype(T_ice)
    ϵσ = NF(SpeedyWeather.ocean_emissivity(model) * model.atmosphere.stefan_boltzmann)
    T, F_c, surplus = SpeedyWeather.sea_ice_surface_balance(
        (1 - 0.6f0) * 100 + 200, sea_ice.conductivity / SpeedyWeather.sea_ice_thickness_from_volume(1.0f0, sea_ice), ϵσ,
        NF(model.atmosphere.heat_capacity * 0.01f0), NF(SpeedyWeather.latent_heat_condensation(model.atmosphere) * 0.01f0),
        250.0f0, 5.0f-4, 1.0f5, model.atmosphere, sea_ice.freezing_temperature, sea_ice.melting_temperature, 245.0f0,
        sea_ice.newton_steps,
    )
    @test T_ice[ij_ice] ≈ T rtol = 1.0e-6
    @test pp.sea_ice_conductive_flux[ij_ice] ≈ ℵ * F_c rtol = 1.0e-5      # per ocean area
    @test pp.sea_ice_top_melt[ij_ice] ≈ ℵ * surplus atol = 1.0e-6

    # open water: reset to freezing (new ice starts there), no conduction or top melt
    @test T_ice[ij_water] == sea_ice.freezing_temperature
    @test pp.sea_ice_conductive_flux[ij_water] == 0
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
    residual = vars.prognostic.ocean.sea_ice_sst_residual    # SST change not yet applied
    # ocean heat (including the SST change carried over) minus latent heat in ice
    energy() = (C .* (Float64.(sst.data) .+ Float64.(residual.data)) .- ρL .* Float64.(V.data))[ocean, :]

    # freezing from open water, 1 K below freezing: as main's freeze rate (0.5 per K) at first freeze-up
    sst.data .= T_f - 1
    V.data .= 0
    E0 = energy()
    filter!(vars, sea_ice, model)
    @test energy() ≈ E0 rtol = 1.0e-6
    @test all(sst.data[ocean, :] .== T_f)
    @test all(x -> isapprox(x, 0.5, atol = 0.01), ℵ.data[ocean, :])

    # freezing beyond full cover thickens the ice, the water never stays below freezing
    sst.data .= T_f - 5
    V.data .= sea_ice.pack_ice_thickness
    filter!(vars, sea_ice, model)
    @test all(V.data[ocean, :] .> sea_ice.pack_ice_thickness)
    @test all(ℵ.data[ocean, :] .== 1)
    @test all(sst.data[ocean, :] .== T_f)

    # bottom melt: the ocean pays the latent heat, never more ice than present
    sst.data .= T_f + 2
    V.data .= 0.1
    E0 = energy()
    filter!(vars, sea_ice, model)
    @test energy() ≈ E0 rtol = 1.0e-6
    @test all(0 .<= V.data[ocean, :] .< 0.1)
    @test all(sst.data[ocean, :] .< T_f + 2)

    # the basal flux γ (SST - T_f) per ice area melts exactly its energy in ice volume
    Δt = SpeedyWeather.time_step(model.time_stepping, :ocean, vars.prognostic.clock)
    γ = SpeedyWeather.basal_melt_coefficient(model.ocean, sea_ice)
    ℵ₁ = SpeedyWeather.sea_ice_concentration(1.0f0, sea_ice)
    sst.data .= T_f + 1
    V.data .= 1
    filter!(vars, sea_ice, model)
    @test 1 .- V.data[ocean, :] ≈ fill(γ * ℵ₁ * Δt / ρL, count(ocean), size(V, 2)) rtol = 1.0e-3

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

    # Float32 near freezing: the payment for the melt is below one step of the SST, the SST change is carried over
    # so the ice does not melt for free, and the melt still follows the basal flux
    residual.data .= 0
    sst.data .= T_f + 0.01f0
    V.data .= 1
    E0 = energy()
    nsteps = 200
    for _ in 1:nsteps
        filter!(vars, sea_ice, model)
    end
    @test energy() ≈ E0 rtol = 1.0e-9                   # without carrying, a leak of about 1e-6 relative here
    @test all(sst.data[ocean, :] .< T_f + 0.01f0)        # the SST was charged
    # the ocean pays, so the water above freezing decays by (1 - γℵΔt/C) every step (ℵ changes negligibly)
    melt = C * 0.01 * (1 - (1 - γ * ℵ₁ * Δt / C)^nsteps) / ρL
    @test 1 .- V.data[ocean, :] ≈ fill(melt, count(ocean), size(V, 2)) rtol = 0.01
    @test all(abs.(residual.data[ocean, :]) .<= eps(T_f))  # at most one step of the SST is owed at any time
    residual.data .= 0

    # no change above freezing without ice, nor at freezing with ice
    sst.data .= T_f + 1
    V.data .= 0
    filter!(vars, sea_ice, model)
    @test all(sst.data[ocean, :] .== T_f + 1)
    sst.data .= T_f
    V.data .= 1
    filter!(vars, sea_ice, model)
    @test all(V.data[ocean, :] .== 1)

    # over a prescribed ocean the ice grows with a nominal 50 m mixed layer, the SST is unchanged
    model = PrimitiveWetModel(spectral_grid; ocean = SeasonalOceanClimatology(spectral_grid))
    vars = initialize!(model).variables
    @test !haskey(vars.tendencies.ocean, :sea_surface_temperature)
    sst = vars.prognostic.ocean.sea_surface_temperature
    vars.prognostic.ocean.sea_ice_volume .= 0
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
    @test all(vars.prognostic.ocean.sea_ice_volume.data[ocean, :] .≈ model.sea_ice.pack_ice_thickness)
    @test all(vars.prognostic.ocean.sea_ice_concentration.data[ocean, :] .≈ 1)
    # thicker ice (e.g. from an earlier interactive run) is kept, not thinned
    vars.prognostic.ocean.sea_ice_volume.data[ocean, :] .= 4
    filter!(vars, model.sea_ice, model)
    @test all(vars.prognostic.ocean.sea_ice_volume.data[ocean, :] .== 4)
end

@testset "Thickness helpers with pack thinner than thin ice" begin
    # no NaN if pack_ice_thickness < thin_ice_thickness: pack is taken as at least thin
    for V in (0.0f0, 0.1f0, 0.5f0, 3.0f0)
        ℵ = SpeedyWeather.sea_ice_concentration(V, 0.5f0, 0.2f0)
        @test isfinite(ℵ) && 0 <= ℵ <= 1
        @test isfinite(SpeedyWeather.sea_ice_thickness_from_volume(V, 0.5f0, 0.2f0))
    end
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

    # and the sea ice volume tendency is the top melt in ice volume, here of ice in the warm summer sun
    po = vars.prognostic.ocean
    po.sea_ice_volume .= 1
    po.sea_ice_concentration .= SpeedyWeather.sea_ice_concentration(1.0f0, model.sea_ice)
    vars.parameterizations.surface_shortwave_down .= 1000
    vars.parameterizations.surface_longwave_down .= 350
    vars.parameterizations.surface_air_temperature .= 280
    vars.parameterizations.surface_pressure .= 1.0e5
    SpeedyWeather.timestep!(vars, model.sea_ice, model)
    top_melt = vars.parameterizations.ocean.sea_ice_top_melt.data
    @test all(top_melt[ocean] .> 0)
    dV = vars.tendencies.ocean.sea_ice_volume.data
    @test dV[ocean, 1] ≈ -top_melt[ocean] / (model.sea_ice.density * model.sea_ice.latent_heat_fusion) rtol = 1.0e-5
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
    @test pp.sea_ice_drag_heat[ij] ≈ C_neutral
    @test pp.sea_ice_drag_humidity[ij] == pp.sea_ice_drag_heat[ij]
    @test Ri < 0.1f0 / 2                            # the mean of open water and the unstable ice

    # ice much colder than the air (stable): less drag, at least the minimum
    po.sea_ice_surface_temperature[ij] = 220
    SpeedyWeather.sea_ice_drag!(ij, vars, sea_ice, 0.1f0, z, ΔΦ₀, drag, model)
    @test drag.drag_min <= pp.sea_ice_drag_heat[ij] < C_neutral

    # without ice the ocean part's Ri is that of open water, exactly
    po.sea_ice_concentration.data[ij, :] .= 0
    @test SpeedyWeather.sea_ice_drag!(ij, vars, sea_ice, 0.1f0, z, ΔΦ₀, drag, model) == 0.1f0

    # sea ice without a surface temperature: open water only, nothing stored
    @test SpeedyWeather.sea_ice_drag!(ij, vars, PrescribedSeaIce(), 0.1f0, z, ΔΦ₀, drag, model) == 0.1f0
    @test SpeedyWeather.sea_ice_drag!(ij, vars, nothing, 0.1f0, z, ΔΦ₀, drag, model) == 0.1f0

    # constant drag: the ocean's drag over the ice
    constant = ConstantDrag(spectral_grid, ocean_drag = 2.0e-3)
    SpeedyWeather.boundary_layer_drag!(ij, vars, constant, model)
    @test pp.sea_ice_drag_heat[ij] == pp.sea_ice_drag_humidity[ij] == 2.0f-3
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
            pp.sea_ice_drag_heat .= d_ice
            pp.sea_ice_drag_humidity .= d_ice
            SpeedyWeather.surface_heat_flux!(ij, vars, heat, model)
            SpeedyWeather.surface_humidity_flux!(ij, vars, humidity, model)
            c_water, c_ice = ρ * d_water * V, ρ * d_ice * V
            D = damping((c_water + c_ice) / 2, heat)
            @test pp.sensible_heat_flux[ij] ≈ D * cₚ * (c_water * (271.35f0 - 260) + c_ice * (250 - 260)) / 2 rtol = 1.0e-5
            @test pp.sea_ice_heat_conductance[ij] ≈ D * c_ice rtol = 1.0e-5
            D = damping((c_water + c_ice) / 2, humidity)
            @test pp.surface_humidity_flux[ij] ≈
                D * (c_water * (q_sat(271.35f0) - 1.0f-3) + c_ice * (q_sat(250.0f0) - 1.0f-3)) / 2 rtol = 1.0e-5
            @test pp.sea_ice_humidity_conductance[ij] ≈ D * c_ice rtol = 1.0e-5
            @test pp.sea_ice_air_humidity[ij] ≈ 1.0f-3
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
        @test vars.parameterizations.ocean.sea_ice_albedo[ij] == ocean_albedo.albedo_ice     # the ice tile
        @test mean_albedo(1) ≈ ocean_albedo.albedo_ice                                      # full cover: the ice
        @test mean_albedo(0.5) ≈ (α_water + ocean_albedo.albedo_ice) / 2                    # linear in ℵ
    end

    # an ocean albedo without sea ice: no ice tile, the ice surface balance uses the ocean albedo
    model = PrimitiveWetModel(spectral_grid; albedo = OceanLandAlbedo(spectral_grid; ocean = GlobalConstantAlbedo(spectral_grid)))
    vars = initialize!(model).variables
    @test !haskey(vars.parameterizations.ocean, :sea_ice_albedo)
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

    path = mktempdir()
    restart = WriteVariablesRestartFile(path = joinpath(path, "run_0001"), write_only_with_output = false)
    SpeedyWeather.finalize!(restart, simulation.variables, model)

    model2 = PrimitiveWetModel(spectral_grid, initial_conditions = StartFromFile(; path))
    simulation2 = initialize!(model2)
    @test simulation2.variables.prognostic.ocean.sea_ice_surface_temperature == T_ice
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
    C = SpeedyWeather.ocean_heat_capacity(model.ocean, model.sea_ice)
    ρL = model.sea_ice.density * model.sea_ice.latent_heat_fusion
    sst = ocean.sea_surface_temperature.data[:, 1] .+ ocean.sea_ice_sst_residual.data[:, 1]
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
    spectral_grid = SpectralGrid(NF = Float64, truncation = 21, nlayers = 5)
    model = PrimitiveWetModel(spectral_grid; ocean = SlabOcean(spectral_grid))
    model.feedback.verbose = false
    simulation = initialize!(model)
    vars = simulation.variables
    sea_ice = model.sea_ice
    land_fraction = model.land_sea_mask.land_fraction.data
    ocean = vars.prognostic.ocean
    # ice (ℵ = 0.9) where the water is within 1 K of freezing
    cold = (land_fraction .< 1) .& (ocean.sea_surface_temperature.data[:, 1] .< sea_ice.freezing_temperature + 1)
    @test count(cold) > 0
    ocean.sea_ice_volume.data[cold, :] .= SpeedyWeather.sea_ice_volume(0.9, sea_ice)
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
    @test maximum(abs, residuals) < 1.0e-6  # [W/m²] of planet, Float64 round-off
    @test any(vars.prognostic.ocean.sea_ice_concentration.data .> 0)
end
