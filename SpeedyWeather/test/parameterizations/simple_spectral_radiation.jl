# clouds with prescribed properties to test their translation to the Simple Spectral Model
@kwdef struct PrescribedTestClouds{NF} <: SpeedyWeather.AbstractShortwaveClouds
    cloud_cover::NF
    stratocumulus_cover::NF
    cloud_top::Int = 4
    cloud_base::Int = 7
    cloud_albedo::NF = 0.43
    stratocumulus_albedo::NF = 0.5
end
SpeedyWeather.initialize!(::PrescribedTestClouds, ::SpeedyWeather.AbstractModel) = nothing
SpeedyWeather.variables(::PrescribedTestClouds) = ()
SpeedyWeather.clouds!(ij, vars, C::PrescribedTestClouds, model) =
    NamedTuple{fieldnames(PrescribedTestClouds)}(ntuple(i -> getfield(C, i), Val(6)))

# one column of a wet model with 8 equally spaced σ layers and the constants of python_SSM
function simple_spectral_column(NF; cos_zenith = 0.5, cloud_cover = 0, stratocumulus_cover = 0, co2 = 360, kwargs...)
    spectral_grid = SpectralGrid(; NF, truncation = 5, nlayers = 8)
    clouds = PrescribedTestClouds{NF}(; cloud_cover, stratocumulus_cover)
    radiation = SimpleSpectralRadiation(spectral_grid; clouds, kwargs...)
    model = PrimitiveWetModel(
        spectral_grid; radiation,
        planet = Earth(spectral_grid, gravity = 9.80665, solar_constant = 1360),
        atmosphere = EarthAtmosphere(spectral_grid, mol_mass_dry_air = 29, mol_mass_vapor = 18, heat_capacity = 1004.64),
        geometry = Geometry(spectral_grid, vertical_coordinates = SigmaCoordinates(spectral_grid, collect(0:(1 / 8):1))),
    )
    initialize!(model.radiation, model)
    vars = Variables(model)

    temperature = [205, 215, 230, 245, 258, 269, 279, 288]
    humidity = [3.0e-6, 2.0e-5, 2.0e-4, 8.0e-4, 2.0e-3, 4.0e-3, 7.0e-3, 1.1e-2]
    for k in 1:8
        vars.grid.temperature[:, k, :] .= temperature[k]
        vars.grid.humidity[:, k, :] .= humidity[k]
    end
    vars.parameterizations.surface_pressure .= 1.0e5
    vars.parameterizations.cos_zenith .= cos_zenith
    haskey(vars.parameterizations, :solar_distance_factor) && (vars.parameterizations.solar_distance_factor[] = 1)
    for surface in (vars.parameterizations.ocean, vars.parameterizations.land)
        surface.albedo .= 0.1
        haskey(surface, :black_sky_albedo) && (surface.black_sky_albedo .= 0.1)
        haskey(surface, :white_sky_albedo) && (surface.white_sky_albedo .= 0.1)
    end
    vars.prognostic.ocean.sea_surface_temperature .= 290
    vars.prognostic.land.soil_temperature .= 290
    vars.prognostic.greenhouse_gases.co2[] = co2

    SpeedyWeather.parameterization!(1, vars, model.radiation, model)
    dTdt = SpeedyWeather.get_tendency_step(vars.tendencies.grid.temperature, model.time_stepping, model.radiation)
    P = vars.parameterizations
    fluxes = [
        P.outgoing_longwave[1], P.surface_longwave_down[1], P.surface_longwave_up[1],
        P.outgoing_shortwave[1], P.surface_shortwave_down[1], P.surface_shortwave_up[1],
    ]
    return fluxes, dTdt[1, :] * 86400, vars, model
end

@testset "SimpleSpectralRadiation: reproduces python_SSM" begin
    # fluxes [W/m²] and heating rates [K/day] calculated with python_SSM (commit 19adaac) at 41 + 41 wavenumbers
    references = (
        (; cloud_cover = 0, stratocumulus_cover = 0) => (
            [271.802, 329.092, 399.614, 114.756, 541.403, 54.1403],
            [-0.4762, -0.4513, -1.4903, -1.528, -1.0007, -0.5887, -0.6982, -2.0856],
        ),
        (; cloud_cover = 0.5, stratocumulus_cover = 0.1) => (
            [229.52, 364.631, 400.325, 262.542, 390.608, 39.0608],
            [-0.4799, -0.4646, -1.5361, -3.4325, -0.8265, -0.1079, -0.0691, -1.714],
        ),
    )
    @testset for NF in (Float32, Float64), (clouds, (fluxes, heating)) in references
        fluxes_julia, heating_julia, vars, model = simple_spectral_column(
            NF; clouds..., number_of_wavenumbers_longwave = 41, number_of_wavenumbers_shortwave = 41,
        )
        @test eltype(fluxes_julia) == NF
        @test fluxes_julia ≈ fluxes atol = 3.0e-3
        @test heating_julia ≈ heating atol = 5.0e-4
        SpeedyWeather.parameterization!(1, vars, model.radiation, model)
        @test 0 == @allocated SpeedyWeather.parameterization!(1, vars, model.radiation, model)
    end
end

@testset "SimpleSpectralRadiation: energy, night, CO₂" begin
    @testset for cos_zenith in (0.5, 0, -0.5), cloud_cover in (0, 1)
        (olr, lw_down, lw_up, osr, sw_down, sw_up), heating, _ = simple_spectral_column(Float64; cos_zenith, cloud_cover)
        incoming = 1360 * max(cos_zenith, 0)
        # net flux into the atmosphere = column-integrated heating
        absorbed = (incoming - osr - olr) - (sw_down - sw_up + lw_down - lw_up)
        @test sum(heating) / 86400 * 1004.64 * 1.0e5 / 8 / 9.80665 ≈ absorbed rtol = 1.0e-8
        cos_zenith > 0 || @test osr == sw_down == sw_up == 0
    end

    olr(co2) = simple_spectral_column(Float32; co2)[1][1]
    @test olr(360) - olr(720) > 1               # radiative forcing [W/m²]
    @test olr(180) > olr(360)
end

@testset "SimpleSpectralRadiation: clouds" begin
    clear, overcast, half = (simple_spectral_column(Float64; cloud_cover)[1] for cloud_cover in (0, 1, 0.5))
    @test overcast[1] < clear[1]                # clouds reduce outgoing longwave
    @test overcast[2] > clear[2]                # increase longwave down
    @test overcast[4] > clear[4]                # increase reflected shortwave
    @test half ≈ (clear + overcast) / 2         # independent columns

    # stratocumulus only covers what is left by other clouds
    @test simple_spectral_column(Float64; cloud_cover = 1, stratocumulus_cover = 0.5)[1] ≈ overcast

    # the water path diagnosed from the albedo gives that albedo for diffuse radiation without absorption
    optics = SpeedyWeather.SimpleSpectralCloudOptics{Float64}(scattering_albedo = 1)
    @testset for albedo in (0.1, 0.43, 0.9)
        g = optics.asymmetry
        τ = optics.shortwave_extinction * SpeedyWeather.albedo_to_water_path(albedo, optics)
        R, T, = SpeedyWeather.two_stream_layer(0.0, (1 - g^2) * τ, g / (1 + g), 0.5)
        @test R ≈ albedo rtol = 1.0e-4
        @test R + T ≈ 1 rtol = 1.0e-4
    end
end

@testset "SimpleSpectralRadiation: solvers" begin
    # accurate in single precision, including thin, conservative and near-resonant (λμ₀ = 1) layers
    for τ in (1.0e-6, 1.0e-3, 0.1, 1, 10, 100), co_albedo in (0, 1.0e-6, 1.0e-3, 0.1, 0.5, 0.9, 1), μ₀ in (0.01, 0.4999, 0.5, 0.7, 1)
        args = (τ * co_albedo, τ * (1 - co_albedo), 0.4, μ₀)
        double = SpeedyWeather.two_stream_layer(Float64.(args)...)
        single = SpeedyWeather.two_stream_layer(Float32.(args)...)
        @test all(isapprox.(single, double, atol = 2.0e-3))
        R, T, R₀, T₀, t₀ = single
        @test R + T <= 1 + 1.0f-4
        @test 0 <= R₀ + T₀ + Float32(μ₀) * t₀ <= Float32(μ₀) * (1 + 1.0f-3)
    end

    # Planck fluxes sum to the Stefan-Boltzmann law, temperatures outside of the table are clamped, NaN stays NaN
    spectral_grid = SpectralGrid(truncation = 5, nlayers = 8)
    longwave = SimpleSpectralLongwave(spectral_grid)
    broadband(T) = sum(SpeedyWeather.planck_flux(iν, T, longwave) for iν in eachindex(longwave.wavenumber))
    @test broadband(250.2f0) ≈ 5.67051e-8 * 250.2^4 rtol = 2.0e-3
    @test broadband(50.0f0) == broadband(100.0f0)
    @test broadband(500.0f0) == broadband(400.0f0)
    @test isnan(broadband(NaN32))
end

@testset "SimpleSpectralRadiation: spectroscopy" begin
    S = SimpleSpectralSpectroscopy()
    @testset for wavenumbers in (SpeedyWeather.longwave_wavenumbers(41, S), SpeedyWeather.shortwave_wavenumbers(41, S))
        @test length(wavenumbers) == 41
        @test first(wavenumbers.edges) == 0
        @test issorted(wavenumbers.edges)
    end
    @test_throws DimensionMismatch WavenumberGrid([1.0, 2.0], [0.0, 3.0])
    @test_throws ArgumentError WavenumberGrid([1.0, 2.0], [0.0, 3.0, 2.0])

    # number of wavenumbers, and options are passed on
    spectral_grid = SpectralGrid(truncation = 5, nlayers = 8)
    radiation = SimpleSpectralRadiation(spectral_grid)
    @test length(radiation.longwave.wavenumber) == length(SimpleSpectralLongwave(spectral_grid).wavenumber) == 31
    @test length(radiation.shortwave.wavenumber) == length(SimpleSpectralShortwave(spectral_grid).wavenumber) == 21
    radiation = SimpleSpectralRadiation(spectral_grid, number_of_wavenumbers_longwave = 11, number_of_wavenumbers_shortwave = 7)
    @test length(radiation.longwave.wavenumber) == 11
    @test length(radiation.shortwave.wavenumber) == 7
    @test sum(radiation.shortwave.solar_fraction) ≈ 1

    # without the continuum the atmosphere is more transparent, on the same wavenumbers
    longwave(SG, spectroscopy) = SimpleSpectralLongwave(SG; spectroscopy, wavenumbers = SpeedyWeather.longwave_wavenumbers(41))
    SG = SpectralGrid(NF = Float64, truncation = 5, nlayers = 8)
    with = simple_spectral_column(Float64, longwave = longwave(SG, S))[1]
    without = simple_spectral_column(Float64, longwave = longwave(SG, SimpleSpectralSpectroscopy(continuum = [0, 0])))[1]
    @test without[1] > with[1]
end

@testset "SimpleSpectralRadiation: update interval" begin
    spectral_grid = SpectralGrid(truncation = 16, nlayers = 8)
    radiation = SimpleSpectralRadiation(spectral_grid)
    @test radiation.update_interval == Hour(1)
    @test radiation.clouds isa NoClouds             # clear-sky by default
    model = PrimitiveWetModel(spectral_grid; radiation, parameterizations = (:radiation,))
    vars = initialize!(model).variables
    vars.parameterizations.surface_pressure .= 1.0e5
    vars.grid.temperature .= 250
    vars.grid.humidity .= 1.0e-3
    clock = vars.prognostic.clock
    dTdt = SpeedyWeather.get_tendency_step(vars.tendencies.grid.temperature, model.time_stepping, radiation)
    (; outgoing_longwave, simple_spectral) = vars.parameterizations

    # the interval in time steps follows from the time step in initialize!, 0 is every time step
    for interval in (Hour(1), Hour(6), Second(0))
        other = SimpleSpectralRadiation(spectral_grid, update_interval = interval)
        initialize!(other, model)
        n = max(1, round(Int, Millisecond(interval) / model.time_stepping.Δt_millisec))
        @test other.update_every_n_steps[] == n
    end

    radiation.update_every_n_steps[] = 3
    olr = Float32[]
    for step in 0:6
        clock.time_step_counter = step
        vars.grid.temperature .= 250 + step         # a warming atmosphere
        dTdt .= 0
        SpeedyWeather.parameterization!(vars, radiation, model)
        SpeedyWeather.column_parameterizations!(vars, model)
        push!(olr, outgoing_longwave[1])
        @test dTdt == simple_spectral.heating       # heating on every time step
        @test any(!=(0), dTdt)
    end
    @test olr[1] == olr[2] == olr[3] != olr[4]      # but only updated every 3 time steps
    @test olr[4] == olr[5] == olr[6] != olr[7]
end

@testset "SimpleSpectralRadiation: in models" begin
    spectral_grid = SpectralGrid(truncation = 16, nlayers = 8)
    models = (
        PrimitiveWetModel(spectral_grid; radiation = SimpleSpectralRadiation(spectral_grid), greenhouse_gases = nothing),
        PrimitiveWetModel(spectral_grid; radiation = SimpleSpectralRadiation(spectral_grid, clouds = DiagnosticClouds(spectral_grid))),
        PrimitiveDryModel(spectral_grid; radiation = SimpleSpectralRadiation(spectral_grid)),
    )
    @testset for model in models
        simulation = initialize!(model)
        run!(simulation, steps = 4)
        @test all(isfinite, simulation.variables.grid.temperature)
        @test all(>(0), simulation.variables.parameterizations.outgoing_longwave)
        @test any(>(0), simulation.variables.parameterizations.outgoing_shortwave)
    end
end
