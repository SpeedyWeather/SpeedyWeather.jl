function init_shortwave_state!(vars, model)
    vars.grid.temperature .= 280
    vars.grid.humidity .= 1.0e-3
    vars.grid.pressure .= 1.0e5
    vars.parameterizations.cloud_top .= model.spectral_grid.nlayers + 1
    vars.parameterizations.rain_rate .= 0
    # surfaces with direct (black-sky) and diffuse (white-sky) albedo, e.g. JinOceanAlbedo or LearnedLandAlbedo,
    # are blended into the albedo by the shortwave scheme, so set those too
    for (surface, albedo) in ((vars.parameterizations.ocean, 0.5), (vars.parameterizations.land, 0.3))
        surface.albedo .= albedo
        haskey(surface, :black_sky_albedo) && (surface.black_sky_albedo .= albedo)
        haskey(surface, :white_sky_albedo) && (surface.white_sky_albedo .= albedo)
    end
    vars.parameterizations.surface_pressure .= 1.0e5
    return nothing
end

@testset "Shortwave radiation" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    @testset for SW in (Nothing, TransparentShortwave, OneBandShortwave, OneBandGreyShortwave, TwoBandShortwave)
        sw = SW(spectral_grid)
        model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; shortwave = sw))

        initialize!(model.radiation, model)

        vars = Variables(model)
        init_shortwave_state!(vars, model)

        SpeedyWeather.parameterization!(vars, model.solar_zenith, model)
        SpeedyWeather.parameterization!(vars, model.radiation, model)

        for ij in 1:model.spectral_grid.npoints
            SpeedyWeather.parameterization!(ij, vars, model.radiation.shortwave, model)
        end

        # top of atmosphere radiation down, including the Sun-planet distance of the default KeplerOrbit
        trd = model.planet.solar_constant * SpeedyWeather.solar_distance_factor(vars) * vars.parameterizations.cos_zenith

        if !(sw isa Nothing)
            osr = vars.parameterizations.outgoing_shortwave
            ssrd = vars.parameterizations.surface_shortwave_down
            @test all(0 .<= osr .<= ssrd .<= trd)
            @test all(isfinite.(osr))
            @test all(isfinite.(ssrd))
        end

        if !(sw isa Nothing)
            @test any(vars.parameterizations.outgoing_shortwave .> 0)
            @test any(vars.parameterizations.surface_shortwave_down .> 0)
        else
            @test !haskey(vars.parameterizations, :outgoing_shortwave)
            @test all(vars.parameterizations.surface_shortwave_down .== 0)
        end
    end
end

@testset "Shortwave radiation transmissivity" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    @testset for T in (TransparentShortwaveTransmissivity, BackgroundShortwaveTransmissivity)
        transmissivity = T(spectral_grid)
        sw = OneBandShortwave(spectral_grid; transmissivity = transmissivity)
        model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; shortwave = sw))

        initialize!(model.radiation, model)

        vars = Variables(model)
        init_shortwave_state!(vars, model)
        vars.parameterizations.cos_zenith .= 1

        clouds = SpeedyWeather.clouds!(1, vars, model.radiation.shortwave.clouds, model)
        t = SpeedyWeather.transmissivity!(1, vars, clouds, model.radiation.shortwave.transmissivity, model)
        for ij in 1:model.spectral_grid.npoints
            clouds = SpeedyWeather.clouds!(ij, vars, model.radiation.shortwave.clouds, model)
            t = SpeedyWeather.transmissivity!(ij, vars, clouds, model.radiation.shortwave.transmissivity, model)
        end
        @test all(0 .< t .<= 1)
    end
end

@testset "Shortwave radiation clouds" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    @testset for C in (DiagnosticClouds, NoClouds)
        clouds = C(spectral_grid)
        sw = OneBandShortwave(spectral_grid; clouds = clouds)
        model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; shortwave = sw))

        initialize!(model.radiation, model)

        vars = Variables(model)
        init_shortwave_state!(vars, model)
        vars.parameterizations.cos_zenith .= 1

        ij = rand(1:model.spectral_grid.npoints)
        clouds_state = SpeedyWeather.clouds!(ij, vars, model.radiation.shortwave.clouds, model)
        @test 0 <= clouds_state.cloud_cover <= 1
        @test 1 <= clouds_state.cloud_top <= model.spectral_grid.nlayers + 1
        SpeedyWeather.parameterization!(ij, vars, model.radiation.shortwave, model)
    end
end

@testset "Stratocumulus cover over very cold land" begin
    # saturation humidity is close to zero in very cold air, so that little humidity is a relative humidity >> 1
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    @testset for SW in (OneBandShortwave, TwoBandShortwave)
        model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; shortwave = SW(spectral_grid)))
        initialize!(model.radiation, model)
        model.land_sea_mask.land_fraction .= 1

        vars = Variables(model)
        init_shortwave_state!(vars, model)
        vars.grid.temperature .= 175
        vars.parameterizations.cos_zenith .= 1

        clouds = model.radiation.shortwave.clouds
        stratocumulus_cover = map(1:spectral_grid.npoints) do ij
            SpeedyWeather.parameterization!(ij, vars, model.radiation.shortwave, model)
            SpeedyWeather.clouds!(ij, vars, clouds, model).stratocumulus_cover
        end
        @test all(0 .< stratocumulus_cover .<= clouds.stratocumulus_cover_max)
        @test all(vars.parameterizations.surface_shortwave_down .>= 0)
    end
end

@testset "Cloud cover with humidity smoothing" begin
    # relative humidity averaged over a fixed σ window: unchanged for uniform relative humidity,
    # a single thin saturated layer creates less cloud cover at high vertical resolution
    # thickness = nothing for NoHumiditySmoothing
    function cloud_cover(nlayers, thickness, rh_profile; Coordinates = FriersonSigmaCoordinates)
        spectral_grid = SpectralGrid(truncation = 21; nlayers)
        humidity_smoothing = isnothing(thickness) ? NoHumiditySmoothing() : HumiditySmoothing(spectral_grid; thickness)
        clouds = DiagnosticClouds(spectral_grid; humidity_smoothing)
        sw = TwoBandShortwave(spectral_grid; clouds)
        geometry = Geometry(spectral_grid; vertical_coordinates = Coordinates(spectral_grid))
        model = PrimitiveWetModel(spectral_grid; geometry, radiation = Radiation(spectral_grid; shortwave = sw))
        initialize!(model.radiation, model)
        vars = Variables(model)
        init_shortwave_state!(vars, model)      # surface pressure 1e5 Pa
        humid = SpeedyWeather.get_prognostic_step(vars.grid.humidity, model.time_stepping, clouds)
        temp = SpeedyWeather.get_prognostic_step(vars.grid.temperature, model.time_stepping, clouds)
        ij = 1
        σ = SpeedyWeather.sigma_full(model.geometry.vertical_coordinates)
        for k in 1:nlayers
            pₖ = SpeedyWeather.pressure(k, 1.0e5, model.geometry.vertical_coordinates)
            humid[ij, k] = rh_profile(σ[k], k, σ) * SpeedyWeather.saturation_humidity(temp[ij, k], pₖ, model.atmosphere)
        end
        return SpeedyWeather.clouds!(ij, vars, model.radiation.shortwave.clouds, model).cloud_cover
    end

    uniform(σₖ, k, σ) = 0.8
    thin_layer(σₖ, k, σ) = k == argmin(abs.(σ .- 0.5)) ? 1.0 : 0.5     # one saturated layer at σ ≈ 0.5

    @test DiagnosticClouds(SpectralGrid()).humidity_smoothing isa NoHumiditySmoothing
    @testset for nlayers in (8, 48)
        @test cloud_cover(nlayers, 1 / 8, uniform) ≈ cloud_cover(nlayers, nothing, uniform)
    end
    # at L8 the window of 1/8 contains the layer only: unchanged
    @test cloud_cover(8, 1 / 8, thin_layer) ≈ cloud_cover(8, nothing, thin_layer)
    # at L48 the saturated layer is averaged with its drier neighbours
    @test cloud_cover(48, 1 / 8, thin_layer) < cloud_cover(48, nothing, thin_layer)
    # the window is in σ = A + B also for hybrid coordinates: at surface pressure = reference pressure
    # their pressure levels are those of sigma coordinates with the same σ levels
    @test cloud_cover(48, 1 / 8, thin_layer; Coordinates = CubicSigmaPressureCoordinates) ≈
        cloud_cover(48, 1 / 8, thin_layer; Coordinates = SigmaCoordinates)

    # a smooth humid layer thinner than the window: the mass-weighted window overlap gives about the same
    # cloud cover at any number of layers (including layers by their centre varied by ~30% from L31 to L100)
    humid_layer(σₖ, k, σ) = 0.6 + 0.35 * exp(-((σₖ - 0.5) / 0.04)^2)
    covers = [cloud_cover(nlayers, 1 / 8, humid_layer) for nlayers in (31, 48, 64, 100)]
    @test maximum(covers) / minimum(covers) < 1.1
end

@testset "Humidity smoothing window weights" begin
    pₛ = 9.0e4
    for Coordinates in (SigmaCoordinates, CubicSigmaPressureCoordinates), nlayers in (8, 31, 100)
        vc = Coordinates(SpectralGrid(; nlayers, NF = Float64))
        # the weights of a window inside the column add up to the mass of the window
        for (σ_lo, σ_hi) in ((0.3, 0.425), (0.5, 0.51), (0.0, 1.0))
            weights = [SpeedyWeather.window_weight(j, σ_lo, σ_hi, pₛ, vc) for j in 1:nlayers]
            @test all(weights .>= 0)
            Coordinates == SigmaCoordinates && @test sum(weights) ≈ (σ_hi - σ_lo) * pₛ
        end
        # the full column: every layer with its full mass
        @test [SpeedyWeather.window_weight(j, 0.0, 1.0, pₛ, vc) for j in 1:nlayers] ≈
            [SpeedyWeather.pressure_thickness(j, pₛ, vc) for j in 1:nlayers]
    end
end

@testset "Two-band shortwave transmissivity" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; shortwave = TwoBandShortwave(spectral_grid)))
    initialize!(model.radiation.shortwave, model)

    vars = Variables(model)
    init_shortwave_state!(vars, model)
    vars.parameterizations.cos_zenith .= 1

    for ij in 1:model.spectral_grid.npoints
        clouds = SpeedyWeather.clouds!(ij, vars, model.radiation.shortwave.clouds, model)
        t = SpeedyWeather.transmissivity!(ij, vars, clouds, model.radiation.shortwave.transmissivity, model)
        @test t.zenith_factor == 1
    end
    @test all(0 .< vars.scratch.grid.a .<= 1)   # visible
    @test all(0 .< vars.scratch.grid.b .<= 1)   # near infrared
    # near-infrared band is more strongly absorbed by water vapor
    @test all(vars.scratch.grid.b .< vars.scratch.grid.a)
end

@testset "Ozone" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    @testset for ozone in (SeasonalOzone(spectral_grid), NoOzone(spectral_grid))
        sw = TwoBandShortwave(spectral_grid; ozone)
        model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; shortwave = sw))
        simulation = initialize!(model)
        vars = simulation.variables
        vars.parameterizations.surface_pressure .= 1.0e5
        SpeedyWeather.parameterization!(vars, model.radiation, model)

        nlayers = spectral_grid.nlayers
        absorption = [SpeedyWeather.ozone_absorption(ij, k, vars, ozone, model) for ij in 1:spectral_grid.npoints, k in 1:nlayers]
        @test all(0 .<= absorption .< 1)

        if ozone isa NoOzone
            @test all(absorption .== 0)
        else
            # only absorbed in the stratosphere, total is upper + lower stratosphere
            pₛ = vars.parameterizations.surface_pressure
            coordinates = model.geometry.vertical_coordinates
            p_top = [SpeedyWeather.pressure_above(k, pₛ[ij], coordinates) for ij in 1:spectral_grid.npoints, k in 1:nlayers]
            @test all(absorption[p_top .>= ozone.pressure_lower] .== 0)
            lower = vars.parameterizations.ozone_absorption_lower.data
            @test vec(sum(absorption, dims = 2)) ≈ ozone.absorption * ozone.upper_fraction .+ lower

            # more ozone absorption towards the poles than at the equator
            @test maximum(lower) > minimum(lower) >= 0
        end
    end
end

@testset "Ozone seasonal cycle synchronized with solar declination" begin
    spectral_grid = SpectralGrid(truncation = 31, nlayers = 8)

    # ratio of lower stratospheric ozone absorption in the northernmost over southernmost ring
    function north_south_ratio(time; kwargs...)
        planet = Earth(spectral_grid; kwargs...)
        model = PrimitiveWetModel(spectral_grid; planet, radiation = Radiation(spectral_grid; shortwave = TwoBandShortwave(spectral_grid)))
        simulation = initialize!(model; time)
        vars = simulation.variables
        SpeedyWeather.parameterization!(vars, model.radiation, model)
        lower = vars.parameterizations.ozone_absorption_lower
        return lower[1] / lower[end]
    end

    @test north_south_ratio(DateTime(2000, 1, 1)) > 1                   # northern winter
    @test north_south_ratio(DateTime(2000, 7, 1)) ≈ 1                   # northern summer, symmetric
    @test north_south_ratio(DateTime(2000, 1, 1), axial_tilt = 0) ≈ 1   # no seasons without tilt
    @test north_south_ratio(DateTime(2000, 1, 1), axial_tilt = -23.4) ≈ 1   # flipped seasons

    # seasons follow the planet's equinox, shifted by half a year here
    @test north_south_ratio(DateTime(2000, 7, 1), equinox = DateTime(2000, 9, 20)) > 1
end

@testset "Diagnostic clouds in cold, dry air and from snow" begin
    spectral_grid = SpectralGrid(truncation = 31, nlayers = 8)
    model = PrimitiveWetModel(spectral_grid)
    clouds = model.radiation.shortwave.clouds
    initialize!(clouds, model)
    vars = Variables(model)
    init_shortwave_state!(vars, model)
    nlayers = spectral_grid.nlayers
    ij = 1

    # cold air with humidity below the q threshold but RH > threshold: clouds form at the cloud base
    vars.grid.temperature .= 240
    vars.grid.humidity .= clouds.specific_humidity_threshold_min / 2
    state = SpeedyWeather.clouds!(ij, vars, clouds, model)
    @test state.cloud_cover > 0
    @test state.cloud_top == clouds.cloud_base[]

    # completely dry air, snow alone creates clouds
    vars.grid.humidity .= 0
    vars.parameterizations.cloud_top .= nlayers + 1
    @test SpeedyWeather.clouds!(ij, vars, clouds, model).cloud_cover == 0
    vars.parameterizations.snow_rate .= 1 / (86400 * 1000)     # 1 mm/day
    @test SpeedyWeather.clouds!(ij, vars, clouds, model).cloud_cover ≈ clouds.precipitation_weight
end

@testset "Free troposphere layers for any vertical resolution" begin
    for nlayers in (1, 2, 3, 4, 8, 16, 32, 64)
        spectral_grid = SpectralGrid(truncation = 21, nlayers = nlayers)
        model = PrimitiveWetModel(spectral_grid)
        clouds = model.radiation.shortwave.clouds
        initialize!(clouds, model)
        layer_top, cloud_base = clouds.layer_top[], clouds.cloud_base[]
        coordinates = model.geometry.vertical_coordinates
        @test (layer_top, cloud_base) == SpeedyWeather.free_troposphere_layers(clouds, coordinates)
        σ = [SpeedyWeather.sigma(k, coordinates) for k in 1:nlayers]

        @test 1 <= layer_top <= cloud_base <= nlayers
        nlayers > 1 && @test cloud_base < nlayers       # clouds never in the surface layer

        # σ boundaries are respected unless that would leave no layer for clouds
        if nlayers >= 4
            @test σ[layer_top] >= clouds.σ_tropopause
            @test σ[cloud_base] <= clouds.σ_boundary_layer
            @test σ[cloud_base + 1] > clouds.σ_boundary_layer || cloud_base == nlayers - 1
        end

        # equally spaced 8 σ layers as in SPEEDY: top two layers stratosphere, lowest boundary layer
        if nlayers == 8
            model = PrimitiveWetModel(spectral_grid; geometry = Geometry(spectral_grid; vertical_coordinates = SigmaCoordinates(spectral_grid)))
            initialize!(clouds, model)
            @test (clouds.layer_top[], clouds.cloud_base[]) == (2, 7)
        end
    end
end

@testset "Ozone heating independent of surface pressure" begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 8)
    ozone = SeasonalOzone(spectral_grid)
    model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; shortwave = TwoBandShortwave(spectral_grid; ozone)))
    simulation = initialize!(model)
    vars = simulation.variables
    SpeedyWeather.parameterization!(vars, model.radiation, model)
    coordinates = model.geometry.vertical_coordinates

    # absorption per layer pressure thickness (∝ heating rate) in the top layer and column total
    ij = 1
    column(pₛ) = (
        vars.parameterizations.surface_pressure[ij] = pₛ;
        [SpeedyWeather.ozone_absorption(ij, k, vars, ozone, model) for k in 1:spectral_grid.nlayers]
    )
    heating(a, pₛ) = a[1] / SpeedyWeather.pressure_thickness(1, pₛ, coordinates)

    sea_level, mountain = column(100000), column(70000)
    @test sum(sea_level) ≈ sum(mountain)                                   # same ozone column
    @test heating(mountain, 70000) <= 1.1 * heating(sea_level, 100000)     # not concentrated in thinner layers
end

@testset "Diagnostic cloud top at level of maximum relative humidity" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; shortwave = OneBandShortwave(spectral_grid)))
    initialize!(model.radiation, model)
    vars = Variables(model)
    init_shortwave_state!(vars, model)

    # relative humidity per layer, all above rh_min but maximum in layer 5
    ij = 1
    for k in 1:8    # nonzero geopotential for cloud top height, increasing upwards
        vars.dynamics.geopotential[ij, k] = 1000 * (9 - k)
    end
    relative_humidity = [0.9, 0.5, 0.6, 0.7, 0.95, 0.8, 0.5, 0.99]
    for k in 1:8
        p = model.geometry.σ_levels_full[k] * 1.0e5
        qsat = SpeedyWeather.saturation_humidity(280.0f0, p, model.atmosphere)
        vars.grid.humidity[ij, k, :] .= relative_humidity[k] * qsat
    end

    # layer 1 (top) and 8 (surface) excluded, so maximum in layer 5 not the highest layer above rh_min
    clouds_state = SpeedyWeather.clouds!(ij, vars, model.radiation.shortwave.clouds, model)
    @test clouds_state.cloud_top == 5
    @test clouds_state.cloud_cover ≈ ((0.95 - 0.3) / (1 - 0.3))^2 rtol = 1.0e-4

    # cloud cover and cloud top height [m] from geopotential stored for output
    @test vars.parameterizations.cloud_cover[ij] == clouds_state.cloud_cover
    g = model.planet.gravity
    @test vars.parameterizations.cloud_top_height[ij] == vars.dynamics.geopotential[ij, 5] / g

    # precipitation cloud top higher than humidity cloud top wins
    vars.parameterizations.cloud_top[ij] = 3
    @test SpeedyWeather.clouds!(ij, vars, model.radiation.shortwave.clouds, model).cloud_top == 3
    @test vars.parameterizations.cloud_top_height[ij] == vars.dynamics.geopotential[ij, 3] / g

    # no cloud: height 0
    vars.grid.humidity[ij, :, :] .= 0
    vars.parameterizations.cloud_top[ij] = 9
    @test SpeedyWeather.clouds!(ij, vars, model.radiation.shortwave.clouds, model).cloud_top == 9
    @test vars.parameterizations.cloud_top_height[ij] == 0
end

@testset "Diagnostic cloud cover from precipitation" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; shortwave = OneBandShortwave(spectral_grid)))
    initialize!(model.radiation, model)
    vars = Variables(model)
    init_shortwave_state!(vars, model)
    vars.grid.humidity .= 0     # no cloud cover from humidity

    (; precipitation_weight, precipitation_max) = model.radiation.shortwave.clouds
    ij = 1
    mm_per_day = 1 / (1000 * 86400)     # [m/s], rain rate is in m/s

    # cloud cover = weight * √(rain rate in mm/day), capped at precipitation_max
    for (rain_rate, precipitation) in ((0, 0), (1, 1), (4, 4), (50, precipitation_max))
        vars.parameterizations.rain_rate[ij] = rain_rate * mm_per_day
        cloud_cover = SpeedyWeather.clouds!(ij, vars, model.radiation.shortwave.clouds, model).cloud_cover
        @test cloud_cover ≈ precipitation_weight * sqrt(precipitation) rtol = 1.0e-5
    end
end
