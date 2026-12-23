@testset "LearnedWindSlowdown roughness option" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)

    for use_computed_roughness in (false, true)
        wind_slowdown = LearnedWindSlowdown(spectral_grid; use_computed_roughness)
        surface_condition = SurfaceCondition(spectral_grid; wind_slowdown)
        boundary_layer = BoundaryLayer(spectral_grid; surface_condition)
        model = PrimitiveWetModel(spectral_grid; boundary_layer)
        simulation = initialize!(model)
        run!(simulation, steps = 2)

        # recompute the surface wind with different roughness left over from a "previous" time step
        (; variables) = simulation
        (; parameterizations) = variables
        fill!(parameterizations.momentum_roughness, 1.0e-3)
        SpeedyWeather.parameterization_tendencies!(variables, model)
        surface_wind_speed = copy(parameterizations.surface_wind_speed)
        fill!(parameterizations.momentum_roughness, 0.5)
        SpeedyWeather.parameterization_tendencies!(variables, model)

        @test all(isfinite, parameterizations.surface_wind_speed)

        # fixed roughness by default: no dependency on the previous time step
        # computed roughness: surface wind depends on the previous time step's roughness
        independent = surface_wind_speed == parameterizations.surface_wind_speed
        @test independent == !use_computed_roughness
    end
end

@testset "SubgridWindGust" begin
    # unresolved wind decreases with resolution, zero at and below the reference spacing
    radius = SpeedyWeather.DEFAULT_RADIUS
    for (truncation, speed) in ((32, 1.57), (64, 1.25), (128, 0.99), (256, 0.78))
        for NF in (Float32, Float64)
            wind_gust = SubgridWindGust{NF}(; truncation)
            subgrid = SpeedyWeather.subgrid_wind_speed(wind_gust, NF(radius))
            @test subgrid isa NF
            @test subgrid ≈ speed atol = 0.01
        end
    end
    @test SpeedyWeather.subgrid_wind_speed(SubgridWindGust{Float32}(truncation = 10_000), Float32(radius)) == 0

    spectral_grid = SpectralGrid(truncation = 42, nlayers = 8)
    model = PrimitiveWetModel(spectral_grid)
    (; surface_condition) = model.boundary_layer
    (; wind_gust) = surface_condition
    @test wind_gust isa SubgridWindGust     # default
    @test wind_gust.truncation == 42        # follows the spectral grid

    simulation = initialize!(model)
    vars = simulation.variables
    T_skin, pₛ = 300.0f0, 1.0f5
    vars.prognostic.ocean.sea_surface_temperature .= T_skin
    vars.prognostic.ocean.sea_ice_concentration .= 0
    vars.prognostic.land.soil_temperature .= T_skin
    Tᵥ_skin = SpeedyWeather.virtual_temperature(T_skin, SpeedyWeather.saturation_humidity(T_skin, pₛ, model.atmosphere), model.atmosphere)
    gust(wind_gust, ij, Tᵥ) = SpeedyWeather.calc_wind_gust(ij, vars, wind_gust, model, surface_condition, pₛ, Tᵥ)

    land_fraction = model.land_sea_mask.land_fraction
    ocean, land = findfirst(==(0), land_fraction.data), findfirst(==(1), land_fraction.data)
    coast = findfirst(f -> 0.3 < f < 0.7, land_fraction.data)
    subgrid = SpeedyWeather.subgrid_wind_speed(wind_gust, model.planet.radius)
    beljaars = BeljaarsWindGust(spectral_grid, min_gust = 0)

    # unstable: convective gusts in quadrature, sqrt(ΔTᵥ) over ocean and Beljaars over land
    ΔTᵥ = 4
    Tᵥ = Tᵥ_skin - ΔTᵥ
    convective²(ij) = (1 - land_fraction[ij]) * ΔTᵥ + land_fraction[ij] * gust(beljaars, ij, Tᵥ)^2
    for ij in (ocean, land, coast)
        @test gust(wind_gust, ij, Tᵥ) ≈ sqrt(subgrid^2 + convective²(ij)) rtol = 1.0e-3
    end
    @test gust(wind_gust, ocean, Tᵥ) > gust(wind_gust, coast, Tᵥ) > gust(wind_gust, land, Tᵥ)

    # stable: unresolved wind only, or a tiny positive gust without it
    no_subgrid = SubgridWindGust(spectral_grid, subgrid_velocity = 0)
    for ij in (ocean, land, coast)
        @test gust(wind_gust, ij, Tᵥ_skin + 1) ≈ subgrid
        @test 0 < gust(no_subgrid, ij, Tᵥ_skin + 1) < 1.0e-3
    end
end
