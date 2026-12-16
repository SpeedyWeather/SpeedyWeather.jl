# NumericalRadiation's schemes through the extension SpeedyWeatherNumericalRadiationExt:
# both construct, models build with them, one column update and a few time steps give
# finite, physically signed output. The full tests of the coupling live in NumericalRadiation.
using NumericalRadiation

spectral_grid = SpectralGrid(truncation = 16, nlayers = 8)
NF = spectral_grid.NF
nlayers, npoints = spectral_grid.nlayers, spectral_grid.npoints

# idealised column state: temperature increasing towards the surface (k = 1 is the top),
# moist, warm ocean and land surfaces, sun at 60° zenith angle
function set_test_state!(variables, model)
    variables.parameterizations.surface_pressure .= 100000        # [Pa]
    for k in 1:model.spectral_grid.nlayers
        variables.grid.temperature[:, k, :] .= 220 + 9 * (k - 1)   # all time steps
        variables.grid.humidity[:, k, :] .= 0.005
    end
    variables.prognostic.ocean.sea_surface_temperature .= 295
    variables.prognostic.land.soil_temperature .= 285
    variables.parameterizations.ocean.albedo .= 0.06
    variables.parameterizations.land.albedo .= 0.3
    variables.parameterizations.cos_zenith .= 0.5
    variables.tendencies.grid.temperature .= 0
    return nothing
end

@testset "Extension is active" begin
    @test Base.get_extension(SpeedyWeather, :SpeedyWeatherNumericalRadiationExt) !== nothing
end

@testset "AnalyticBandLongwave" begin
    longwave = AnalyticBandLongwave(spectral_grid)
    @test longwave isa NumericalRadiation.AnalyticBandLongwave{NF}
    @test AnalyticBandLongwave(spectral_grid; diffusivity = 1.5).diffusivity == NF(1.5)
    @test AnalyticBandLongwave(spectral_grid; ocean_emissivity = 0.98, land_emissivity = 0.97).land_emissivity == NF(0.97)

    # longwave only, no other parameterizations
    radiation = Radiation(spectral_grid; shortwave = nothing, longwave)
    model = PrimitiveWetModel(spectral_grid; radiation, parameterizations = (:radiation,), greenhouse_gases = nothing)
    initialize!(model.radiation, model)
    variables = Variables(model)
    set_test_state!(variables, model)
    SpeedyWeather.column_parameterizations!(variables, model)

    @test all(isfinite, variables.tendencies.grid.temperature)
    @test any(!=(zero(NF)), variables.tendencies.grid.temperature)
    @test all(>(zero(NF)), variables.parameterizations.outgoing_longwave)

    # without a CO₂ component the scheme uses the default CO₂: same result as prescribing it
    olr = copy(variables.parameterizations.outgoing_longwave)
    model_co2 = PrimitiveWetModel(spectral_grid; radiation, parameterizations = (:radiation,),
                                  greenhouse_gases = (; co2 = CO2(spectral_grid)))
    initialize!(model_co2.radiation, model_co2)
    variables_co2 = Variables(model_co2)
    set_test_state!(variables_co2, model_co2)
    variables_co2.prognostic.greenhouse_gases.co2[] = SpeedyWeather.DEFAULT_CO2
    SpeedyWeather.column_parameterizations!(variables_co2, model_co2)
    @test variables_co2.parameterizations.outgoing_longwave == olr
end

@testset "ClearSkyEcCKDRadiation" begin
    radiation = ClearSkyEcCKDRadiation(spectral_grid)     # the reference 32x32 tables (ecrad_data artifact)
    @test radiation isa NumericalRadiation.ClearSkyEcCKDRadiation{NF}
    @test eltype(radiation.gas_optics) === NF
    @test radiation.surface_emissivity == NF(0.98)
    @test NumericalRadiation.gas_names(radiation.gas_optics) == (:dry_air, :H₂O, :O₃, :CO₂)
    @test ClearSkyEcCKDRadiation(spectral_grid; mole_fractions = (; CO₂ = 400e-6)).mole_fractions.CO₂ == NF(400e-6)

    model = PrimitiveWetModel(spectral_grid; radiation, parameterizations = (:radiation,))
    initialize!(model.radiation, model)
    variables = Variables(model)
    W = variables.parameterizations.ecckd
    @test size(W.longwave_optical_depth) == (npoints, nlayers, 32)
    @test size(W.shortwave_optical_depth) == (npoints, nlayers, 32)
    @test size(W.longwave_up) == (npoints, nlayers + 1)

    set_test_state!(variables, model)
    SpeedyWeather.column_parameterizations!(variables, model)

    P = variables.parameterizations
    layer_pressures, interface_pressures = Array(W.layer_pressures), Array(W.interface_pressures)
    @test all(interface_pressures[:, nlayers + 1] .≈ 100000)                # surface pressure [Pa]
    @test all(interface_pressures[:, 1:nlayers] .< layer_pressures .< interface_pressures[:, 2:end])
    @test all(isfinite, W.interface_temperatures)
    @test all(isfinite, variables.tendencies.grid.temperature)
    @test all(>(zero(NF)), P.outgoing_longwave)
    @test all(>(zero(NF)), P.outgoing_shortwave)                         # Rayleigh + surface reflection
    @test all(P.surface_shortwave_down .< model.planet.solar_constant * 0.5)
    @test all(P.outgoing_shortwave .< P.surface_shortwave_down)
end

@testset "Full model time steps" begin
    model = PrimitiveWetModel(spectral_grid; radiation = ClearSkyEcCKDRadiation(spectral_grid))
    simulation = initialize!(model)
    run!(simulation, steps = 2)
    @test all(isfinite, simulation.variables.parameterizations.outgoing_longwave)
    @test all(isfinite, simulation.variables.prognostic.temperature)
end

@testset "Surface longwave emission over sea ice" begin
    @testset for radiation in (
            Radiation(spectral_grid; shortwave = nothing, longwave = AnalyticBandLongwave(spectral_grid)),
            ClearSkyEcCKDRadiation(spectral_grid),
        )
        # PrescribedSeaIce: the ice emits at the surface air temperature (here colder than the sea surface)
        model = PrimitiveWetModel(spectral_grid; radiation, parameterizations = (:radiation,), sea_ice = PrescribedSeaIce())
        initialize!(model.radiation, model)
        variables = Variables(model)
        @test haskey(variables.prognostic.ocean, :sea_ice_concentration)

        function surface_longwave_up(sea_ice_concentration)
            set_test_state!(variables, model)       # sea surface temperature 295 K everywhere, above the air
            variables.prognostic.ocean.sea_ice_concentration .= sea_ice_concentration
            variables.parameterizations.surface_air_temperature .= 250
            SpeedyWeather.column_parameterizations!(variables, model)
            return Array(variables.parameterizations.ocean.surface_longwave_up), Array(variables.parameterizations.land.surface_longwave_up)
        end
        ocean_open, land_open = surface_longwave_up(0)
        ocean_ice, land_ice = surface_longwave_up(1)
        @test all(ocean_ice .< ocean_open)          # ice at 250 K emits less than open water at 295 K
        @test land_ice == land_open                 # land unaffected

        # ThermodynamicSeaIce: the ice emits at its surface temperature of the previous sea ice time step,
        # which the radiation only reads, with the scheme's ocean emissivity also in the ice surface balance
        model = PrimitiveWetModel(spectral_grid; radiation, parameterizations = (:radiation,))
        @test model.sea_ice isa ThermodynamicSeaIce
        @test SpeedyWeather.ocean_emissivity(model) ==
            (radiation isa ClearSkyEcCKDRadiation ? radiation.surface_emissivity : radiation.longwave.ocean_emissivity)
        initialize!(model.radiation, model)
        variables = Variables(model)
        (; ocean) = variables.prognostic
        function ice_longwave_up(T_i)
            set_test_state!(variables, model)
            ocean.sea_surface_temperature .= model.sea_ice.freezing_temperature
            ocean.sea_ice_concentration .= 1
            ocean.sea_ice_volume .= model.sea_ice.pack_ice_thickness
            ocean.sea_ice_surface_temperature .= T_i
            SpeedyWeather.column_parameterizations!(variables, model)
            @test all(ocean.sea_ice_surface_temperature .== T_i)     # read only
            return Array(variables.parameterizations.ocean.surface_longwave_up)
        end
        cold, warm = ice_longwave_up(240), ice_longwave_up(260)
        @test all(isfinite, cold)
        @test all(cold .< warm)                     # the ice emits at its own surface temperature
    end
end
