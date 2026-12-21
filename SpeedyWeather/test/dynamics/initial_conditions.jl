@testset "RandomVorticity" begin
    spectral_grid = SpectralGrid(nlayers = 1)

    # Test with default parameters
    ic = RandomVorticity(spectral_grid)
    model = BarotropicModel(spectral_grid)
    vars = SpeedyWeather.Variables(model)
    initialize!(vars, ic, model)
    vor = vars.prognostic.vorticity

    # Check vorticity is non-zero and has no NaNs
    @test !all(vor .== 0)
    @test !any(isnan.(vor))

    # Test different parameters produce different results``
    ic_custom = RandomVorticity(spectral_grid; power = -2, amplitude = 1.0e-5, max_wavenumber = 15)
    model_custom = BarotropicModel(spectral_grid)
    vars_custom = SpeedyWeather.Variables(model_custom)
    initialize!(vars_custom, ic_custom, model_custom)
    vor_custom = vars_custom.prognostic.vorticity

    @test !any(isnan.(vor_custom))
    @test vor_custom != vor  # Different parameters should give different results
end

@testset "RandomVelocity" begin
    spectral_grid = SpectralGrid(nlayers = 1)

    # Test with default parameters
    ic = RandomVelocity(spectral_grid)
    model = BarotropicModel(spectral_grid)
    vars = Variables(model)
    initialize!(vars, ic, model)
    vor = vars.prognostic.vorticity

    # Check vorticity is non-zero and has no NaNs
    @test !all(vor .== 0)
    @test !any(isnan.(vor))

    # Test different parameters produce different results
    ic_custom = RandomVelocity(spectral_grid; max_speed = 40, truncation = 10)
    model_custom = BarotropicModel(spectral_grid)
    vars_custom = Variables(model_custom)
    initialize!(vars_custom, ic_custom, model_custom)
    vor_custom = vars_custom.prognostic.vorticity

    @test !any(isnan.(vor_custom))
    @test vor_custom != vor  # Different parameters should give different results
end

@testset "ZonalJet" begin
    spectral_grid = SpectralGrid(nlayers = 1)

    # Test with default parameters (Galewsky jet)
    ic = ZonalJet(spectral_grid)
    model = ShallowWaterModel(spectral_grid)
    vars = Variables(model)
    initialize!(vars, ic, model)
    vor = vars.prognostic.vorticity
    η = vars.prognostic.η

    # Check vorticity and pressure are initialized
    @test !all(vor .== 0)
    @test !any(isnan.(vor))
    @test !all(η .== 0)
    @test !any(isnan.(η))

    # Test different parameters produce different results
    ic_custom = ZonalJet(spectral_grid; latitude = 30, width = 15, umax = 60)
    model_custom = ShallowWaterModel(spectral_grid)
    vars_custom = Variables(model_custom)
    initialize!(vars_custom, ic_custom, model_custom)
    vor_custom = vars_custom.prognostic.vorticity

    @test !any(isnan.(vor_custom))
    @test vor_custom != vor  # Different parameters should give different results
end

@testset "ZonalWind" begin
    spectral_grid = SpectralGrid(nlayers = 8)

    # Test with default parameters (Jablonowski)
    ic = ZonalWind(spectral_grid)
    model = PrimitiveDryModel(spectral_grid)
    vars = Variables(model)
    initialize!(vars, ic, model)
    vor = vars.prognostic.vorticity
    div = vars.prognostic.divergence

    # Check vorticity and divergence are initialized
    @test !all(vor .== 0)
    @test !any(isnan.(vor))
    @test !all(div .== 0)
    @test !any(isnan.(div))

    # Test different parameters produce different results
    ic_custom = ZonalWind(spectral_grid; u₀ = 40, perturb_uₚ = 2)
    model_custom = PrimitiveDryModel(spectral_grid)
    vars_custom = Variables(model_custom)
    initialize!(vars_custom, ic_custom, model_custom)
    vor_custom = vars_custom.prognostic.vorticity

    @test !any(isnan.(vor_custom))
    @test vor_custom != vor  # Different parameters should give different results
end

@testset "RossbyHaurwitzWave" begin
    spectral_grid = SpectralGrid(nlayers = 1)

    # Test with ShallowWater model
    ic = RossbyHaurwitzWave(spectral_grid)
    model = ShallowWaterModel(spectral_grid)
    vars = Variables(model)
    initialize!(vars, ic, model)
    vor = vars.prognostic.vorticity
    η = vars.prognostic.η

    # Check vorticity and pressure are initialized
    @test !all(vor .== 0)
    @test !any(isnan.(vor))
    @test !all(η .== 0)
    @test !any(isnan.(η))

    # Test different parameters produce different results
    ic_custom = RossbyHaurwitzWave(spectral_grid; m = 6)
    model_custom = ShallowWaterModel(spectral_grid)
    vars_custom = Variables(model_custom)
    initialize!(vars_custom, ic_custom, model_custom)
    vor_custom = vars_custom.prognostic.vorticity

    @test !any(isnan.(vor_custom))
    @test vor_custom != vor  # Different wavenumber should give different results
end

@testset "JablonowskiTemperature" begin
    spectral_grid = SpectralGrid(nlayers = 8)

    # Test with default parameters
    ic = JablonowskiTemperature(spectral_grid)
    model = PrimitiveWetModel(spectral_grid)
    vars = Variables(model)
    initialize!(vars, ic, model)
    temp = vars.prognostic.temperature

    # Check temperature is initialized
    @test !all(temp .== 0)
    @test !any(isnan.(temp))

    # Test different parameters produce different results
    ic_custom = JablonowskiTemperature(spectral_grid; ΔT = 4.8e5)
    model_custom = PrimitiveWetModel(spectral_grid)
    vars_custom = Variables(model_custom)
    initialize!(vars_custom, ic_custom, model_custom)
    temp_custom = vars_custom.prognostic.temperature

    @test !any(isnan.(temp_custom))
    @test temp_custom != temp  # Different parameters should give different results

    # stably stratified with the JW lapse rate also in the dry model (dry-adiabatic lapse_rate(atmosphere)),
    # global-mean T ∝ σ^(R_dry*Γ/g) with R_dry*Γ/g < κ in the troposphere
    model_dry = PrimitiveDryModel(spectral_grid)
    vars_dry = Variables(model_dry)
    initialize!(vars_dry, ic, model_dry)
    temp_dry = SpeedyWeather.get_step(vars_dry.prognostic.temperature, 1)
    T_mean = real.(Array(temp_dry[1, :]))       # l=m=0 coefficient ∝ global mean, normalisation cancels below
    σ = Array(model_dry.geometry.σ_levels_full)
    k = findall(σ .> 0.3)                       # troposphere
    dlnT_dlnσ = diff(log.(T_mean[k])) ./ diff(log.(σ[k]))
    @test all(dlnT_dlnσ .< 0.8 * model_dry.atmosphere.κ)

    # lapse rate option is used
    vars_lapse = Variables(model_dry)
    initialize!(vars_lapse, JablonowskiTemperature(spectral_grid; lapse_rate = 0.0065), model_dry)
    @test SpeedyWeather.get_step(vars_lapse.prognostic.temperature, 1) != temp_dry
end

@testset "BalancedZonalState" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    @test PrimitiveWetModel(spectral_grid).initial_conditions.zonal isa BalancedZonalState    # default

    # without orography σ = p/p₀ so the profiles can be tested in σ
    model = PrimitiveWetModel(spectral_grid; orography = NoOrography(spectral_grid))

    # no perturbation, its spectral ringing would spoil the comparison with the analytic vorticity
    ic = BalancedZonalState(spectral_grid, perturb_uₚ = 0)
    vars = Variables(model)
    initialize!(vars, ic, model)
    S = model.spectral_transform
    temp = transform(SpeedyWeather.get_step(vars.prognostic.temperature, 1), S)
    vor = transform(SpeedyWeather.get_step(vars.prognostic.vorticity, 1), S)
    @test !any(isnan.(temp))
    @test !any(isnan.(vor))

    (; R_dry) = model.atmosphere
    T₀, Γ = model.atmosphere.reference_temperature, SpeedyWeather.lapse_rate(model.atmosphere)
    (; gravity, radius) = model.planet
    σ = model.geometry.σ_levels_full
    φ = model.geometry.latds

    # area-weighted global mean via zonal means and the quadrature weights of the rings
    weights = RingGrids.get_quadrature_weights(spectral_grid.grid)
    temp_zonal_mean = zonal_mean(temp)

    for k in 1:spectral_grid.nlayers
        # global mean temperature is the prescribed profile T̄(σ)
        T̄ = max(T₀ * σ[k]^(R_dry * Γ / gravity), ic.Tmin)
        @test sum(temp_zonal_mean[:, k] .* weights) / sum(weights) ≈ T̄ rtol = 1.0e-3

        # vorticity of u = U(σ)sin²(2φ) in the southern hemisphere away from the perturbation
        U, _ = SpeedyWeather.balanced_zonal_wind(-log(σ[k]), ic.u₀, ic.H, -log(ic.σ_jet), ic.jet_decay)
        ij = findfirst(φ .< -30)
        ζ = -4U / radius * sind(φ[ij]) * cosd(φ[ij]) * (2 - 5sind(φ[ij])^2)
        @test vor[ij, k] ≈ ζ rtol = 0.02
    end

    # jet peaks in the upper troposphere, wind decays above
    Ujet = [SpeedyWeather.balanced_zonal_wind(-log(σk), ic.u₀, ic.H, -log(ic.σ_jet), ic.jet_decay)[1] for σk in σ]
    @test 0.1 < σ[argmax(Ujet)] < 0.4
    @test Ujet[1] < maximum(Ujet) / 4

    # σ_jet = 0 recovers the monotonic profile U = u₀ tanh(z / H)
    U, dUdz = SpeedyWeather.balanced_zonal_wind(3.0, 56.0, 2.0, -log(0.0), 1.5)
    @test U ≈ 56tanh(1.5)
    @test dUdz ≈ 28 * (1 - tanh(1.5)^2)

    # warmer tropics than poles near the surface
    tropics, poles = abs.(φ) .< 10, abs.(φ) .> 80
    @test sum(temp[tropics, end]) / count(tropics) > sum(temp[poles, end]) / count(poles) + 30
end

@testset "BalancedZonalState on orography" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    model = PrimitiveWetModel(spectral_grid)
    ic = BalancedZonalState(spectral_grid)
    vars = Variables(model)
    initialize!(model.orography, model)
    initialize!(vars, ic, model)
    S = model.spectral_transform
    temp = transform(SpeedyWeather.get_step(vars.prognostic.temperature, 1), S)
    lnpₛ = transform(SpeedyWeather.get_step(vars.prognostic.pressure, 1), S)

    (; R_dry) = model.atmosphere
    T₀, Γ = model.atmosphere.reference_temperature, SpeedyWeather.lapse_rate(model.atmosphere)
    (; gravity) = model.planet
    p₀ = model.atmosphere.reference_pressure
    σ = model.geometry.σ_levels_full
    z = model.orography.orography

    # surface pressure hydrostatic with T₀ - Γz, lower where the orography is high
    ij = argmax(z)
    @test z[ij] > 3000
    @test exp(lnpₛ[ij]) ≈ p₀ * (1 - Γ * z[ij] / T₀)^(gravity / (R_dry * Γ)) rtol = 0.01

    # temperature is the same function of p = σpₛ everywhere: compare the lowest layer on the
    # highest orography with the layer of about the same pressure on the ocean
    ij_ocean = findfirst(abs.(z .- 0) .< 1 .&& abs.(model.geometry.latds .- model.geometry.latds[ij]) .< 3)
    p_mountain = σ[end] * exp(lnpₛ[ij])
    k = argmin(abs.(σ .* exp(lnpₛ[ij_ocean]) .- p_mountain))
    @test abs(temp[ij, end] - temp[ij_ocean, k]) < 5

    # not the σ-level temperature of the ocean, which would be ≈ T₀Γz/T₀ warmer
    @test temp[ij_ocean, end] - temp[ij, end] > 10
end

@testset "PressureOnOrography" begin
    spectral_grid = SpectralGrid(nlayers = 8)

    # Test with PrimitiveDry model
    ic = PressureOnOrography(spectral_grid)
    model = PrimitiveDryModel(spectral_grid)
    vars = Variables(model)
    initialize!(vars, ic, model)
    pres = vars.prognostic.pressure

    # Check pressure is initialized
    @test !all(pres .== 0)
    @test !any(isnan.(pres))

    # Test with PrimitiveWet model
    model_wet = PrimitiveWetModel(spectral_grid)
    vars_wet = Variables(model_wet)
    initialize!(vars_wet, ic, model_wet)
    pres_wet = vars_wet.prognostic.pressure

    @test !all(pres_wet .== 0)
    @test !any(isnan.(pres_wet))

    # Different models should give same results for pressure
    @test pres_wet == pres
end

@testset "ConstantPressure" begin
    spectral_grid = SpectralGrid(nlayers = 8)

    # Test with PrimitiveDry model
    ic = ConstantPressure(spectral_grid)
    model = PrimitiveDryModel(spectral_grid)
    vars = Variables(model)
    initialize!(vars, ic, model)
    pres = vars.prognostic.pressure

    # Check pressure is initialized to constant value
    @test !any(isnan.(pres))

    # only the l = m = 0 coefficient is non-zero: the log of the reference pressure (normalized)
    pres_step = get_step(pres, 1)
    lnp₀ = log(model.atmosphere.reference_pressure) * model.spectral_transform.norm_sphere
    @test pres_step.data[1] ≈ lnp₀
    @test all(iszero, pres_step.data[2:end])

    # Test with ShallowWater model (should do nothing)
    spectral_grid_sw = SpectralGrid(nlayers = 1)
    ic_sw = ConstantPressure(spectral_grid_sw)
    model_sw = ShallowWaterModel(spectral_grid_sw)
    vars_sw = Variables(model_sw)
    initialize!(vars_sw, ic_sw, model_sw)
    η = vars_sw.prognostic.η

    @test all(η .≈ 0)
    @test !any(isnan.(η))
end

@testset "ConstantRelativeHumidity" begin
    spectral_grid = SpectralGrid(nlayers = 8)

    # Test with default relative humidity
    # we need a nonzero temperature to set the humidity, so we use the Jablonowski temperature
    # important to have temp therefore first in the named tuple!
    ic = (; temp = JablonowskiTemperature(spectral_grid), humid = ConstantRelativeHumidity(spectral_grid))
    model = PrimitiveWetModel(spectral_grid)
    vars = Variables(model)
    initialize!(vars, ic, model)
    humid = vars.prognostic.humidity

    # Check humidity is initialized
    @test !all(humid .== 0)
    @test !any(isnan.(humid))

    # Test different parameters produce different results
    ic_custom = (; temp = JablonowskiTemperature(spectral_grid), humid = ConstantRelativeHumidity(spectral_grid; relhumid_ref = 0.5))
    model_custom = PrimitiveWetModel(spectral_grid)
    vars_custom = Variables(model_custom)
    initialize!(vars_custom, ic_custom, model_custom)
    humid_custom = vars_custom.prognostic.humidity

    @test !any(isnan.(humid_custom))
    @test humid_custom != humid  # Different relative humidity should give different results
end

@testset "ConstantRelativeHumidity vertical profile" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    model = PrimitiveWetModel(spectral_grid)
    humid_ic = ConstantRelativeHumidity(spectral_grid; relhumid_ref = 0.7, σ_moist = 0.3, σ_dry = 0.1)
    ic = (; zonal = BalancedZonalState(spectral_grid), pres = ConstantPressure(spectral_grid), humid = humid_ic)
    vars = Variables(model)
    initialize!(vars, ic, model)

    S = model.spectral_transform
    temp = transform(SpeedyWeather.get_step(vars.prognostic.temperature, 1), S)
    humid = transform(SpeedyWeather.get_step(vars.prognostic.humidity, 1), S)
    pₛ = model.atmosphere.reference_pressure
    σ = model.geometry.σ_levels_full

    for k in 1:spectral_grid.nlayers
        RH = [humid[ij, k] / SpeedyWeather.saturation_humidity(temp[ij, k], σ[k] * pₛ, model.atmosphere) for ij in eachindex(temp[:, k])]
        RH_mean = sum(RH) / length(RH)
        if σ[k] >= 0.3
            @test RH_mean ≈ 0.7 rtol = 0.02
        elseif σ[k] <= 0.1
            @test maximum(abs, humid[:, k]) < 1.0e-6
        else    # linearly decreasing
            @test RH_mean ≈ 0.7 * (σ[k] - 0.1) / (0.3 - 0.1) rtol = 0.05
        end
    end
end

@testset "No initial precipitation burst" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    model = PrimitiveWetModel(spectral_grid)
    model.feedback.verbose = false
    simulation = initialize!(model)
    run!(simulation, period = Day(1))

    P = simulation.variables.output         # no output so accumulated over the whole run
    rain = P.rain_convection .+ P.rain_large_scale .+ P.snow_large_scale     # accumulated [m]
    weights = RingGrids.get_quadrature_weights(spectral_grid.grid)
    global_mean_rain = sum(zonal_mean(rain) .* weights) / sum(weights) * 1000  # [mm] in 1 day
    @test global_mean_rain < 3
end

@testset "RandomWaves" begin
    spectral_grid = SpectralGrid(nlayers = 1)

    # Test with default parameters
    ic = RandomWaves(spectral_grid)
    model = ShallowWaterModel(spectral_grid)
    vars = Variables(model)
    initialize!(vars, ic, model)
    η = vars.prognostic.η

    # Check pressure is initialized
    @test !all(η .== 0)
    @test !any(isnan.(η))

    # Test different parameters produce different results
    ic_custom = RandomWaves(spectral_grid; amplitude = 1000, lmin = 5, lmax = 20)
    model_custom = ShallowWaterModel(spectral_grid)
    vars_custom = Variables(model_custom)
    initialize!(vars_custom, ic_custom, model_custom)
    η_custom = vars_custom.prognostic.η

    @test !any(isnan.(η_custom))
    @test η_custom != η   # Different parameters should give different results
end

@testset "StartFromRest" begin
    spectral_grid = SpectralGrid(nlayers = 8)

    # Test with PrimitiveDry model
    ic = StartFromRest(spectral_grid)
    model = PrimitiveDryModel(spectral_grid)
    vars = Variables(model)
    initialize!(vars, ic, model)
    pres = vars.prognostic.pressure
    temp = vars.prognostic.temperature

    # Check pressure and temperature are initialized
    @test !all(iszero.(pres))
    @test !all(iszero.(temp))

    # Test with PrimitiveWet model
    model_wet = PrimitiveWetModel(spectral_grid)
    vars_wet = Variables(model_wet)
    initialize!(vars_wet, ic, model_wet)
    humid = vars_wet.prognostic.humidity

    @test !all(iszero.(humid))
end

@testset "Retrograde rotation" begin
    spectral_grid = SpectralGrid(nlayers = 8)
    rotation = SpeedyWeather.DEFAULT_ROTATION
    prognostic(vars, var) = copy(SpeedyWeather.get_step(getproperty(vars.prognostic, var), 1))

    # a retrograde planet starts from the mirror image (Ω, u) -> (-Ω, -u) of the prograde initial
    # state: same temperature, opposite vorticity. Without perturbation, which isn't mirrored
    jets = (
        BalancedZonalState = ((; zonal = BalancedZonalState(spectral_grid; perturb_uₚ = 0)), PrimitiveWetModel),
        ZonalWind = ((; vordiv = ZonalWind(spectral_grid; perturb_uₚ = 0), temp = JablonowskiTemperature(spectral_grid)), PrimitiveDryModel),
    )
    @testset "$name" for (name, (initial_conditions, Model)) in pairs(jets)
        states = map((rotation, -rotation)) do rotation
            model = Model(spectral_grid; planet = Earth(spectral_grid; rotation), initial_conditions)
            vars = initialize!(model).variables
            (; vor = prognostic(vars, :vorticity), temp = prognostic(vars, :temperature))
        end
        prograde, retrograde = states
        @test retrograde.vor ≈ -prograde.vor
        @test retrograde.temp ≈ prograde.temp
    end

    # the jet-balanced temperature of StartFromRest is the same on a retrograde planet,
    # previously the poles started ~60 K warmer than the tropics and the model blew up
    temps = map((rotation, -rotation)) do rotation
        model = PrimitiveWetModel(
            spectral_grid; planet = Earth(spectral_grid; rotation),
            initial_conditions = StartFromRest(spectral_grid)
        )
        prognostic(initialize!(model).variables, :temperature)
    end
    @test temps[2] ≈ temps[1]

    # the ZonalRidge orography is the same too
    orographies = map((rotation, -rotation)) do rotation
        model = PrimitiveDryModel(
            spectral_grid; planet = Earth(spectral_grid; rotation),
            orography = ZonalRidge(spectral_grid)
        )
        initialize!(model)
        copy(model.orography.orography)
    end
    @test orographies[2] ≈ orographies[1]

    # and a retrograde simulation runs
    model = PrimitiveWetModel(
        spectral_grid; planet = Earth(spectral_grid; rotation = -rotation),
        initial_conditions = StartFromRest(spectral_grid)
    )
    simulation = initialize!(model)
    run!(simulation, period = Day(10))
    @test !simulation.model.feedback.nans_detected
end
