@testset "Longwave radiation" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    @testset for LW in (Nothing, UniformCooling, JeevanjeeRadiation, OneBandGreyLongwave, OneBandLongwave)
        longwave = LW(spectral_grid)
        model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; longwave))

        initialize!(model.radiation, model)

        vars = Variables(model)

        ij = rand(1:model.spectral_grid.npoints)
        SpeedyWeather.parameterization!(ij, vars, model.radiation.longwave, model)
    end
end

@testset "Longwave Transmissivity" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)

    @testset for T in (FriersonLongwaveTransmissivity, ByrneOGormanLongwaveTransmissivity, TransparentLongwaveTransmissivity)
        transmissivity = T(spectral_grid)
        longwave = OneBandLongwave(spectral_grid; transmissivity)
        model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; longwave))
        @test model.radiation.longwave === longwave
        initialize!(model.radiation, model)

        vars = Variables(model)

        # transmissivity depends on pressure thickness and thereofre surface pressure should be nonzero
        vars.parameterizations.surface_pressure .= 1.0e5
        t = SpeedyWeather.transmissivity!(1, vars, model.radiation.longwave.transmissivity, model)
        for ij in 2:model.spectral_grid.npoints
            SpeedyWeather.transmissivity!(ij, vars, model.radiation.longwave.transmissivity, model)
        end

        @test all(0 .< t .<= 1)
    end
end

@testset "Byrne and O'Gorman humidity-dependent longwave transmissivity" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 8)
    transmissivity = ByrneOGormanLongwaveTransmissivity(spectral_grid)
    (; dry_absorption, water_vapor_absorption, co2_sensitivity, reference_co2) = transmissivity
    longwave = OneBandLongwave(spectral_grid; transmissivity)
    model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; longwave))
    vars = initialize!(model).variables     # initialize! sets CO₂ from model.greenhouse_gases
    vars.parameterizations.surface_pressure .= 1.0e5

    # dry: only the dry optical depth over the column, at the default CO₂
    co2 = vars.prognostic.greenhouse_gases.co2[]
    @test co2 == SpeedyWeather.DEFAULT_CO2
    τ_dry = dry_absorption + co2_sensitivity * log(co2 / reference_co2)
    @test τ_dry == dry_absorption      # the reference is the default CO₂
    vars.grid.humidity .= 0
    t_dry = copy(SpeedyWeather.transmissivity!(1, vars, transmissivity, model)[1, :])
    @test prod(t_dry) ≈ exp(-τ_dry) rtol = 1.0e-5

    # moist: lower transmissivity in every layer
    vars.grid.humidity .= 0.005
    t_moist = copy(SpeedyWeather.transmissivity!(1, vars, transmissivity, model)[1, :])
    @test all(t_moist .< t_dry)
    @test prod(t_moist) ≈ exp(-(τ_dry + water_vapor_absorption * 0.005)) rtol = 1.0e-4

    # doubling CO₂ adds co2_sensitivity * log(2) to the column optical depth
    vars.prognostic.greenhouse_gases.co2[] = 2co2
    t_2xco2 = SpeedyWeather.transmissivity!(1, vars, transmissivity, model)[1, :]
    @test all(t_2xco2 .< t_moist)
    @test prod(t_2xco2) ≈ prod(t_moist) * exp(-co2_sensitivity * log(2)) rtol = 1.0e-4

    # default for the wet model
    @test PrimitiveWetModel(spectral_grid).radiation.longwave.transmissivity isa ByrneOGormanLongwaveTransmissivity

    # without greenhouse gases: CO₂ at the reference concentration
    model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; longwave), greenhouse_gases = nothing)
    vars = initialize!(model).variables
    vars.parameterizations.surface_pressure .= 1.0e5
    vars.grid.humidity .= 0
    t_ref = SpeedyWeather.transmissivity!(1, vars, transmissivity, model)[1, :]
    @test prod(t_ref) ≈ exp(-dry_absorption) rtol = 1.0e-5
end 

@testset "Stratospheric longwave emission" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 8)
    model = PrimitiveWetModel(spectral_grid)
    initialize!(model.radiation.longwave, model)
    @test model.radiation.longwave.radiative_transfer.stratospheric_emissivity > 0     # on for wet model
    @test PrimitiveDryModel(spectral_grid).radiation.longwave.radiative_transfer.stratospheric_emissivity == 0

    # compare with and without stratospheric emission for the same state
    function column(ϵ)
        radiative_transfer = OneBandLongwaveRadiativeTransfer(spectral_grid, stratospheric_emissivity = ϵ)
        longwave = OneBandLongwave(spectral_grid; radiative_transfer)
        model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; longwave))
        simulation = initialize!(model)
        vars = simulation.variables
        vars.parameterizations.surface_pressure .= 1.0e5
        vars.grid.temperature .= 250
        vars.tendencies.grid.temperature .= 0
        ij = 1
        SpeedyWeather.parameterization!(ij, vars, model.radiation.longwave, model)
        dTdt = SpeedyWeather.get_tendency_step(vars.tendencies.grid.temperature, model.time_stepping, model.radiation.longwave)
        return Array(dTdt[ij, :]), vars.parameterizations.outgoing_longwave[ij], model
    end

    dTdt0, olr0, model = column(0)
    dTdt1, olr1, _ = column(0.05)
    coordinates = model.geometry.vertical_coordinates
    stratosphere = [SpeedyWeather.pressure_above(k, 1.0e5, coordinates) < 14000 for k in 1:spectral_grid.nlayers]

    @test all(dTdt1[stratosphere] .< dTdt0[stratosphere])          # cools the stratosphere
    @test dTdt1[.!stratosphere] ≈ dTdt0[.!stratosphere]             # troposphere unchanged
    @test olr1 > olr0                                               # emitted to space

    # energy conservation: extra OLR equals column-integrated extra cooling
    cₚ = model.atmosphere.heat_capacity
    g = model.planet.gravity
    Δp = [SpeedyWeather.pressure_thickness(k, 1.0e5, coordinates) for k in 1:spectral_grid.nlayers]
    @test sum((dTdt0 .- dTdt1) .* Δp) * cₚ / g ≈ olr1 - olr0 rtol = 1.0e-3
end

@testset "Surface longwave emission over sea ice" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    @testset for LW in (JeevanjeeRadiation, OneBandLongwave)
        longwave = LW(spectral_grid)
        # PrescribedSeaIce: the ice emits at the surface air temperature (ThermodynamicSeaIce: see below)
        model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; longwave), sea_ice = PrescribedSeaIce())
        simulation = initialize!(model)
        vars = simulation.variables
        @test haskey(vars.prognostic.ocean, :sea_ice_concentration)

        ϵ = model.radiation.longwave isa JeevanjeeRadiation ? model.radiation.longwave.emissivity_ocean :
            model.radiation.longwave.radiative_transfer.emissivity_ocean
        σ = model.atmosphere.stefan_boltzmann
        ij = 1
        function surface_longwave_up(sea_ice_concentration, surface_air_temperature; sea_surface_temperature = 271)
            vars.parameterizations.surface_pressure .= 1.0e5
            vars.grid.temperature .= 250
            vars.prognostic.ocean.sea_surface_temperature .= sea_surface_temperature
            vars.prognostic.ocean.sea_ice_concentration .= sea_ice_concentration
            vars.parameterizations.surface_air_temperature .= surface_air_temperature
            SpeedyWeather.parameterization!(ij, vars, model.radiation.longwave, model)
            return vars.parameterizations.ocean.surface_longwave_up[ij]
        end

        @test surface_longwave_up(0, 243) ≈ ϵ * σ * 271^4       # open water emits at the sea surface temperature
        @test surface_longwave_up(1, 243) ≈ ϵ * σ * 243^4       # sea ice at the (colder) surface air temperature
        @test surface_longwave_up(1, 280) ≈ ϵ * σ * 271^4       # but never warmer than the water underneath
        @test surface_longwave_up(0.5, 243) ≈ ϵ * σ * (271^4 / 2 + 243^4 / 2)     # mean of the water and ice emission

        # no ice: exactly the open-water emission, for any surface air temperature
        @test surface_longwave_up(0, 200) == ϵ * σ * 271^4
        @test surface_longwave_up(0, 300) == ϵ * σ * 271^4

        # bounds, monotonicity and number format of the emission temperature
        sst = vars.prognostic.ocean.sea_surface_temperature
        NF = eltype(sst)
        T_eff(ℵ, Ta, S) = (
            sst .= S; vars.prognostic.ocean.sea_ice_concentration .= ℵ;
            vars.parameterizations.surface_air_temperature .= Ta;
            SpeedyWeather.ocean_surface_emission_temperature(ij, vars, sst, 0, ϵ, model.radiation.longwave, model)
        )
        @test T_eff(0.5, 243, 271) isa NF
        for ℵ in (0, 0.25, 0.5, 1), Ta in (230, 260, 271, 290), S in (271, 280)
            T = T_eff(ℵ, Ta, S)
            @test min(S, Ta) - 1.0e-3 <= T <= S + 1.0e-3                     # between the ice and the water
            @test T_eff(min(ℵ + 0.25, 1), Ta, S) <= T + 1.0e-3                # more ice: not warmer
            @test T_eff(ℵ, Ta + 5, S) >= T - 1.0e-3                           # warmer air: not colder
            @test T_eff(ℵ, Ta + 5, S) - T <= ℵ * 5 + 1.0e-3                   # ... by at most ℵ ΔTa
        end

        # land isolation and energy closure: the land emission does not depend on the sea ice, and the upward
        # longwave the atmosphere receives is the land-sea weighted sum of what land and ocean models lose
        land_fraction = model.land_sea_mask.land_fraction
        function all_columns(ℵ)
            vars.parameterizations.surface_pressure .= 1.0e5
            vars.grid.temperature .= 250
            sst .= 271
            vars.prognostic.land.soil_temperature .= 280
            vars.prognostic.ocean.sea_ice_concentration .= ℵ
            vars.parameterizations.surface_air_temperature .= 243
            for ij in eachindex(land_fraction)
                SpeedyWeather.parameterization!(ij, vars, model.radiation.longwave, model)
            end
            return copy(vars.parameterizations.land.surface_longwave_up.data),
                copy(vars.parameterizations.ocean.surface_longwave_up.data),
                copy(vars.parameterizations.surface_longwave_up.data)
        end
        land_open, ocean_open, total_open = all_columns(0)
        land_ice, ocean_ice, total_ice = all_columns(1)
        @test land_ice == land_open
        @test all(ocean_ice .< ocean_open)
        lf = land_fraction.data
        @test total_ice ≈ lf .* land_ice .+ (1 .- lf) .* ocean_ice
        @test total_open ≈ lf .* land_open .+ (1 .- lf) .* ocean_open

        # no Jensen gap: the emission is the area-weighted mean of the water and ice emission, εσ[(1-ℵ)SST⁴ + ℵTa⁴],
        # not the emission at the mean temperature, and the flux-equivalent temperature T* gives the same flux
        for (ℵ, Ta) in ((0.5, 241), (0.5, 211), (0.3, 261), (0.8, 231))
            mean_emission = ϵ * σ * ((1 - ℵ) * 271^4 + ℵ * Ta^4)
            @test surface_longwave_up(ℵ, Ta) ≈ mean_emission rtol = 1.0e-5
            @test ϵ * σ * T_eff(ℵ, Ta, 271)^4 ≈ mean_emission rtol = 1.0e-5
            @test SpeedyWeather.ocean_surface_emission_temperature⁴(ij, vars, sst, 0, ϵ, model.radiation.longwave, model) ≈
                T_eff(ℵ, Ta, 271)^4 rtol = 1.0e-5
        end

        # open water: exactly the sea surface temperature (no fourth root round-off) and its fourth power
        sst .= 271.3
        vars.prognostic.ocean.sea_ice_concentration .= 0
        vars.parameterizations.surface_air_temperature .= 243
        @test SpeedyWeather.ocean_surface_emission_temperature(ij, vars, sst, 0, ϵ, model.radiation.longwave, model) == sst[ij]
        # (computed as a square of squares, which can differ from ^4 in the last bit)
        sst² = sst[ij] * sst[ij]
        @test SpeedyWeather.ocean_surface_emission_temperature⁴(ij, vars, sst, 0, ϵ, model.radiation.longwave, model) == sst² * sst²
        @test SpeedyWeather.ocean_surface_emission_temperature⁴(ij, vars, sst, 0, ϵ, model.radiation.longwave, model) ≈ sst[ij]^4
    end

    # the sea ice model of a model, or nothing for models without one
    @test SpeedyWeather.get_sea_ice(PrimitiveWetModel(spectral_grid)) isa ThermodynamicSeaIce
    @test SpeedyWeather.get_sea_ice(PrimitiveWetModel(spectral_grid; sea_ice = PrescribedSeaIce())) isa PrescribedSeaIce
    @test SpeedyWeather.get_sea_ice(PrimitiveWetModel(spectral_grid; sea_ice = nothing)) === nothing
    @test SpeedyWeather.get_sea_ice(ShallowWaterModel(spectral_grid)) === nothing      # no sea ice field at all

    # the emission temperature dispatches on the sea ice model
    model = PrimitiveWetModel(spectral_grid)
    simulation = initialize!(model)
    vars = simulation.variables
    sst = vars.prognostic.ocean.sea_surface_temperature
    sst .= 271
    vars.prognostic.ocean.sea_ice_concentration .= 1
    vars.parameterizations.surface_air_temperature .= 243
    lw = model.radiation.longwave
    @test model.sea_ice isa ThermodynamicSeaIce
    @test SpeedyWeather.ocean_surface_emission(1, vars, sst, 0, 1, PrescribedSeaIce(), lw, model).temperature⁴ ≈ 243^4
    # sea_ice = nothing with a manually set concentration also blends
    @test SpeedyWeather.ocean_surface_emission(1, vars, sst, 0, 1, nothing, lw, model).temperature⁴ ≈ 243^4

    # PrescribedSeaIce: the concentration has no time step dimension
    model = PrimitiveWetModel(spectral_grid; sea_ice = PrescribedSeaIce())
    simulation = initialize!(model)
    vars = simulation.variables
    sst = vars.prognostic.ocean.sea_surface_temperature
    sst .= 271
    vars.prognostic.ocean.sea_ice_concentration .= 1
    vars.parameterizations.surface_air_temperature .= 243
    @test SpeedyWeather.ocean_surface_emission_temperature(1, vars, sst, 0, 1, model.radiation.longwave, model) ≈ 243

    # the surface air temperature is computed (boundary layer) before the radiation uses it
    @test findfirst(==(:boundary_layer), model.parameterizations) < findfirst(==(:radiation), model.parameterizations)
    dry_model = PrimitiveDryModel(spectral_grid)
    @test findfirst(==(:boundary_layer), dry_model.parameterizations) < findfirst(==(:radiation), dry_model.parameterizations)

    # ... and this order is checked when the sea ice model is initialized
    swapped = (:radiation, :boundary_layer)
    for sea_ice in (ThermodynamicSeaIce(spectral_grid), PrescribedSeaIce())
        @test_throws ArgumentError initialize!(PrimitiveWetModel(spectral_grid; sea_ice, parameterizations = swapped))
        @test initialize!(PrimitiveWetModel(spectral_grid; sea_ice, parameterizations = (:radiation,))) isa Simulation
    end
    @test initialize!(PrimitiveWetModel(spectral_grid; sea_ice = nothing, parameterizations = swapped)) isa Simulation
end

@testset "Surface longwave emission over ThermodynamicSeaIce" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    @testset for LW in (JeevanjeeRadiation, OneBandLongwave)
        longwave = LW(spectral_grid)
        model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; longwave))
        @test model.sea_ice isa ThermodynamicSeaIce
        vars = initialize!(model).variables
        ϵ = model.radiation.longwave isa JeevanjeeRadiation ? model.radiation.longwave.emissivity_ocean :
            model.radiation.longwave.radiative_transfer.emissivity_ocean
        σ = model.atmosphere.stefan_boltzmann
        sea_ice = model.sea_ice
        po, pp = vars.prognostic.ocean, vars.parameterizations.ocean
        ij = 1
        # ice surface temperature from the ice surface energy balance
        function emission(ℵ; temperature = 250, shortwave = 0)
            vars.parameterizations.surface_pressure .= 1.0e5
            vars.grid.temperature .= temperature
            vars.prognostic.ocean.sea_surface_temperature .= 271.35
            po.sea_ice_volume .= SpeedyWeather.sea_ice_volume(ℵ, sea_ice)
            po.sea_ice_concentration .= ℵ
            vars.parameterizations.surface_shortwave_down .= shortwave  # zero: polar night
            pp.sea_ice_albedo .= 0.6
            vars.parameterizations.surface_air_temperature .= temperature
            SpeedyWeather.parameterization!(ij, vars, model.radiation.longwave, model)
            return pp.surface_longwave_up[ij], pp.sea_ice_surface_temperature[ij], vars.parameterizations.surface_longwave_down[ij]
        end
        ϵσ = ϵ * σ
        T_f = sea_ice.freezing_temperature

        U, T_i, D = emission(0)
        sst² = 271.35f0 * 271.35f0                                      # fourth power as a square of squares, as in the code
        @test U == ϵσ * (sst² * sst²)                                   # no ice: exactly the open water emission
        @test U ≈ ϵσ * 271.35f0^4

        U, T_i, D = emission(1)
        @test T_i < T_f                                                 # cold ice surface
        G = sea_ice.conductivity / sea_ice.pack_ice_thickness
        @test ϵσ * T_i^4 ≈ D + G * (T_f - T_i) rtol = 1.0e-5           # ice surface balance with this step's downward longwave
        @test U ≈ ϵσ * T_i^4 rtol = 1.0e-5                              # full cover emits at the ice surface temperature
        @test pp.sea_ice_conductive_flux[ij] ≈ G * (T_f - T_i) rtol = 1.0e-5
        @test abs(pp.sea_ice_top_melt[ij]) < 1.0e-2                     # no melt below freezing (Newton residual only)

        U, T_i, D = emission(0.5)
        @test U ≈ ϵσ * (271.35f0^4 / 2 + T_i^4 / 2) rtol = 1.0e-5      # flux-equivalent, no Jensen gap

        U, T_i, D = emission(1, temperature = 300, shortwave = 1000)    # summer: ice surface capped at melting
        @test T_i == sea_ice.melting_temperature
        @test pp.sea_ice_top_melt[ij] > 0
        absorbed = (1 - 0.6f0) * 1000 + D
        @test pp.sea_ice_top_melt[ij] ≈ absorbed + pp.sea_ice_conductive_flux[ij] - ϵσ * T_i^4 rtol = 1.0e-5
    end
end
