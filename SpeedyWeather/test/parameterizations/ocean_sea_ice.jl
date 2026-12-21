using Dates

@testset "Ocean and sea ice models" begin

    spectral_grid = SpectralGrid(truncation = 32, nlayers = 5)

    # just test that these parameters can be set
    SlabOcean(spectral_grid)
    ThermodynamicSeaIce(spectral_grid, freezing_temperature = 273.15)

    @testset for OceanModel in (
            SeasonalOceanClimatology,
            ConstantOceanClimatology,
            AquaPlanet,
            SlabOcean,
            PrescribedOcean,
        )

        @testset for SeaIceModel in (
                ThermodynamicSeaIce,
                PrescribedSeaIce,
                Nothing,
            )

            ocean = OceanModel(spectral_grid)
            sea_ice = SeaIceModel(spectral_grid)
            albedo = OceanLandAlbedo(ocean = OceanSeaIceAlbedo(spectral_grid), land = AlbedoClimatology(spectral_grid))

            model = PrimitiveDryModel(spectral_grid; ocean, sea_ice, albedo)
            model.feedback.verbose = false
            simulation = initialize!(model, time = DateTime(2000, 5, 1))

            # PrescribedOcean does not initialize SST set to something reasonable if it is all zeros
            if all(simulation.variables.prognostic.ocean.sea_surface_temperature .== 0)
                simulation.variables.prognostic.ocean.sea_surface_temperature .= 285
            end

            run!(simulation, period = Day(1))

            @test simulation.model.feedback.nans_detected == false
            @test haskey(simulation.variables.prognostic.ocean, :sea_surface_temperature)

            @test ArrayDimensions.hastime(simulation.variables.prognostic.ocean.sea_surface_temperature) == (ocean isa SpeedyWeather.AbstractDynamicOcean)
            sst = get_step(simulation.variables.prognostic.ocean.sea_surface_temperature, 1)
            @test ndims(sst) == 1
            @test all(0 .<= sst .<= 330)

            if sea_ice isa Nothing
                @test !haskey(simulation.variables.prognostic.ocean, :sea_ice_concentration)
            else
                @test ArrayDimensions.hastime(simulation.variables.prognostic.ocean.sea_ice_concentration) == (sea_ice isa SpeedyWeather.AbstractDynamicSeaIce)
                sic = get_step(simulation.variables.prognostic.ocean.sea_ice_concentration, 1)
                @test ndims(sic) == 1
                @test all(0 .<= sic .<= 1)
            end
        end
    end
end

@testset "ThermodynamicSeaIce: melting, freezing and energy conservation" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8, NF = Float64)
    model = PrimitiveWetModel(spectral_grid; ocean = SlabOcean(spectral_grid), sea_ice = ThermodynamicSeaIce(spectral_grid))
    simulation = initialize!(model)
    vars = simulation.variables
    (; freeze_rate, melt_rate, freezing_temperature) = model.sea_ice
    sst = view(vars.prognostic.ocean.sea_surface_temperature.data, :, 1)
    ℵ = view(vars.prognostic.ocean.sea_ice_concentration.data, :, 1)
    dsst = view(vars.tendencies.ocean.sea_surface_temperature.data, :, 1)
    dℵ = view(vars.tendencies.ocean.sea_ice_concentration.data, :, 1)
    ocean = model.land_sea_mask.land_fraction.data .< 1
    land = .!ocean
    npoints = length(ocean)

    # states below and above freezing, without ice, with some ice, full cover and melted beyond the ice present
    sst_states = freezing_temperature .+ mod.((0:(npoints - 1)) .* 0.61, 4) .- 3      # -3 to +1 K from freezing
    ice_states = mod.((0:(npoints - 1)) .* 0.37, 1.2) .- 0.2                            # -0.2 to 1

    # melting: only existing ice melts, and an interactive ocean pays 1/freeze_rate Kelvin per unit concentration
    sst .= sst_states
    ℵ .= max.(ice_states, 0)
    dsst .= 0
    SpeedyWeather.sea_ice_timestep!(vars, model)
    melting = ocean .& (ℵ .> 0) .& (sst .> freezing_temperature)
    @test any(melting)
    @test dℵ[melting] ≈ -melt_rate .* (sst[melting] .- freezing_temperature)
    @test all(dℵ[ocean .& (ℵ .== 0)] .== 0)     # no melt without ice
    @test all(dsst[ocean .& (ℵ .== 0)] .== 0)   # ... so warm open water is not charged
    @test dsst[ocean] ≈ dℵ[ocean] ./ freeze_rate

    # freezing (filter!): SST - ℵ/freeze_rate is conserved, a deficit at full cover stays in the ocean,
    # melt beyond the ice present gives its heat back
    sst .= sst_states
    ℵ .= ice_states
    conserved = sst .- ℵ ./ freeze_rate
    filter!(vars, model.sea_ice, model)
    @test sst[ocean] .- ℵ[ocean] ./ freeze_rate ≈ conserved[ocean] atol = 1.0e-12
    @test all(0 .<= ℵ .<= 1)
    @test all(sst[ocean .& (ℵ .< 1)] .>= freezing_temperature - 1.0e-12)   # open water is not below freezing
    @test any(ocean .& (sst .< freezing_temperature))                       # ... but the ocean under full cover can be
    @test all(ℵ[ocean .& (sst .< freezing_temperature - 1.0e-12)] .== 1)
    @test sst[land] == sst_states[land]                                     # land untouched

    # prescribed ocean: the SST below freezing sets a minimum concentration, independent of the time step
    model = PrimitiveWetModel(spectral_grid; ocean = ConstantOceanClimatology(spectral_grid), sea_ice = ThermodynamicSeaIce(spectral_grid))
    simulation = initialize!(model)
    vars = simulation.variables
    sst = vars.prognostic.ocean.sea_surface_temperature
    ℵ = vars.prognostic.ocean.sea_ice_concentration
    ocean = model.land_sea_mask.land_fraction.data .< 1
    sst .= freezing_temperature - 0.4
    ℵ .= 0.1
    filter!(vars, model.sea_ice, model)
    ℵ_once = copy(ℵ.data)
    filter!(vars, model.sea_ice, model)                 # a second time step with the same SST
    @test ℵ.data == ℵ_once
    @test all(ℵ.data[ocean, :] .≈ max(0.1, freeze_rate * 0.4))
    @test all(sst .== freezing_temperature - 0.4)       # a prescribed SST is not changed
end

# Energy ledger of the slab ocean and the sea ice: after every time step SST - ℵ/freeze_rate changes by
# Δt/C times the surface fluxes the slab ocean is charged, and the ocean's upward longwave is that of the
# open water and the ice at the colder of SST and surface air temperature (#1403, #1406)
mutable struct SeaIceEnergyLedger <: SpeedyWeather.AbstractCallback
    conserved::Vector{Float64}          # SST - ℵ/freeze_rate of the previous step
    sst::Vector{Float64}                # SST and concentration of the previous step, which the radiation used
    concentration::Vector{Float64}
    max_residual::Float64               # [K] largest change of SST - ℵ/f not explained by the surface fluxes
    max_emission_error::Float64         # largest relative error of the ocean's upward longwave
    nsteps::Int                         # steps checked
end

SeaIceEnergyLedger() = SeaIceEnergyLedger(Float64[], Float64[], Float64[], 0, 0, 0)

function store_sea_ice_ledger!(ledger::SeaIceEnergyLedger, vars, model)
    ledger.sst = Array(vars.prognostic.ocean.sea_surface_temperature.data[:, 1])
    ledger.concentration = Array(vars.prognostic.ocean.sea_ice_concentration.data[:, 1])
    ledger.conserved = ledger.sst .- ledger.concentration ./ model.sea_ice.freeze_rate
    return nothing
end

SpeedyWeather.initialize!(ledger::SeaIceEnergyLedger, vars::Variables, model::AbstractModel) = store_sea_ice_ledger!(ledger, vars, model)
SpeedyWeather.finalize!(::SeaIceEnergyLedger, ::Variables, ::AbstractModel) = nothing

function SpeedyWeather.callback!(ledger::SeaIceEnergyLedger, vars::Variables, model::AbstractModel)
    clock = vars.prognostic.clock
    # the first two steps of the leapfrog start step the ocean with a reduced time step
    if clock.step_counter > 2
        Δt = SpeedyWeather.time_step(model.time_stepping, :ocean, clock)
        C = model.ocean.heat_capacity_mixed_layer
        Lᵥ = SpeedyWeather.latent_heat_condensation(model.atmosphere)
        p = vars.parameterizations
        net_flux = p.surface_shortwave_down.data .- p.ocean.surface_shortwave_up.data .- p.ocean.surface_longwave_up.data .+
            p.surface_longwave_down.data .- Lᵥ .* p.ocean.surface_humidity_flux.data .- p.ocean.sensible_heat_flux.data
        sst = vars.prognostic.ocean.sea_surface_temperature.data[:, 1]
        ℵ = vars.prognostic.ocean.sea_ice_concentration.data[:, 1]
        ocean = model.land_sea_mask.land_fraction.data .< 1
        residual = (sst .- ℵ ./ model.sea_ice.freeze_rate) .- ledger.conserved .- Δt .* net_flux ./ C
        ledger.max_residual = max(ledger.max_residual, maximum(abs, residual[ocean]))

        # the upward longwave the radiation computed (and the slab ocean paid) from the previous step's state
        ϵσ = model.radiation.longwave.radiative_transfer.emissivity_ocean * model.atmosphere.stefan_boltzmann
        T_ice = min.(ledger.sst, p.surface_air_temperature.data)
        expected = ϵσ .* ((1 .- ledger.concentration) .* ledger.sst .^ 4 .+ ledger.concentration .* T_ice .^ 4)
        emission_error = abs.(p.ocean.surface_longwave_up.data .- expected) ./ expected
        ledger.max_emission_error = max(ledger.max_emission_error, maximum(emission_error[ocean]))
        ledger.nsteps += 1
    end
    store_sea_ice_ledger!(ledger, vars, model)
    return nothing
end

@testset "Slab ocean and ThermodynamicSeaIce conserve energy in a model run" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8, NF = Float64)
    model = PrimitiveWetModel(spectral_grid)    # SlabOcean, ThermodynamicSeaIce and OneBandLongwave by default
    @test model.ocean isa SlabOcean && model.sea_ice isa ThermodynamicSeaIce
    @test model.radiation.longwave isa OneBandLongwave
    ledger = SeaIceEnergyLedger()
    add!(model, :sea_ice_energy_ledger => ledger)
    simulation = initialize!(model, time = DateTime(2000, 1, 1))

    # almost full ice poleward of 50˚: it freezes to full cover in the northern winter (with the ocean cooling
    # below freezing underneath) and melts in the southern summer
    ocean = model.land_sea_mask.land_fraction.data .< 1
    _, latds = RingGrids.get_londlatds(spectral_grid.grid)
    seeded = 0.995
    concentration = simulation.variables.prognostic.ocean.sea_ice_concentration
    concentration.data[:, 1] .= ifelse.(ocean .& (abs.(latds) .> 50), seeded, 0.0)

    run!(simulation, period = Day(3))
    @test simulation.model.feedback.nans_detected == false
    @test ledger.nsteps > 50
    @test ledger.max_residual < 1.0e-9           # [K] per time step, round-off in Float64
    @test ledger.max_emission_error < 1.0e-10    # sea ice emits at the colder of SST and air temperature (#1403)

    # melting, freezing to full cover and a deficit under full cover all happened
    ℵ = concentration.data[:, 1]
    sst = simulation.variables.prognostic.ocean.sea_surface_temperature.data[:, 1]
    @test any(0 .< ℵ[ocean] .< seeded)
    @test any(ℵ[ocean] .== 1)
    @test any(sst[ocean] .< model.sea_ice.freezing_temperature)
end

@testset "Monthly interpolation of climatologies" begin
    # months and weight as computed with Dates' month arithmetic, 2000 is a leap year
    times = DateTime(2000, 1, 1):Hour(13):DateTime(2002, 1, 1)
    @test all(times) do time
        this_month, next_month, weight = SpeedyWeather.monthly_interpolation(time)
        this_month == Dates.month(time) && next_month == mod1(this_month + 1, 12) &&
            weight == Dates.days(time - Dates.firstdayofmonth(time)) / Dates.daysinmonth(time)
    end
    @test SpeedyWeather.monthly_interpolation(DateTime(2000, 2, 29, 12)) == (2, 3, 28 / 29)
    @test SpeedyWeather.monthly_interpolation(DateTime(2001, 12, 31, 23)) == (12, 1, 30 / 31)
    @test SpeedyWeather.monthly_interpolation(DateTime(2100, 2, 15)) == (2, 3, 14 / 28)  # not a leap year

    # weight in the precision of the interpolated variable, as it's a kernel argument (no Float64 on Metal)
    @test SpeedyWeather.monthly_interpolation(DateTime(2000, 2, 29, 12), Float32) === (2, 3, 28.0f0 / 29.0f0)
end

@testset "Coastal ocean initial conditions without land fallback" begin
    # the SST climatology is NaN over land, coastal ocean points have to interpolate from the
    # surrounding ocean, not fall back to the land value. Excluding the Antarctic ice shelves
    # (Ross, Weddell Sea), ocean in the land-sea mask but without any SST data nearby
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    model = PrimitiveWetModel(spectral_grid)
    simulation = initialize!(model)
    (; sea_surface_temperature) = simulation.variables.prognostic.ocean
    _, latds = RingGrids.get_londlatds(spectral_grid.grid)
    mostly_ocean = (model.land_sea_mask.land_fraction.data .<= 0.5) .& (latds .> -75)
    @test !any(sea_surface_temperature.data[mostly_ocean, :] .== model.ocean.land_temperature)
end
