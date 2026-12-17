using NCDatasets, Dates

@testset "Output for BarotropicModel" begin
    tmp_output_path = mktempdir(pwd(), prefix = "tmp_testruns_")  # Cleaned up when the process exits
    period = Day(1)

    for Grid in (FullGaussianGrid, FullClenshawGrid, OctahedralGaussianGrid, OctahedralClenshawGrid, HEALPixGrid, OctaHEALPixGrid)
        spectral_grid = SpectralGrid(nlayers = 1)
        output = NetCDFOutput(spectral_grid, path = tmp_output_path)
        model = BarotropicModel(spectral_grid; output)
        model.feedback.verbose = false
        simulation = initialize!(model)
        run!(simulation, output = true; period)
        @test simulation.model.feedback.nans_detected == false

        # read netcdf file and check that all variables exist
        ds = NCDataset(joinpath(model.output.run_path, model.output.filename))
        for key in keys(output.variables)
            @test haskey(ds, key)

            # test dimensions
            nx, ny, nz, nt = size(ds[key])
            @test (nx, ny) == RingGrids.matrix_size(output.field2D)
            @test nz == spectral_grid.nlayers
            @test nt == Int(period / output.interval) + 1
        end
    end
end

@testset "Output for ShallowWaterModel" begin
    tmp_output_path = mktempdir(pwd(), prefix = "tmp_testruns_")  # Cleaned up when the process exits
    period = Day(1)

    for output_NF in (Float32, Float64)
        spectral_grid = SpectralGrid(nlayers = 1)
        output = NetCDFOutput(spectral_grid, ShallowWater, path = tmp_output_path; output_NF)
        model = ShallowWaterModel(spectral_grid; output)
        model.feedback.verbose = false
        simulation = initialize!(model)
        run!(simulation, output = true; period)
        @test simulation.model.feedback.nans_detected == false

        # read netcdf file and check that all variables exist
        ds = NCDataset(joinpath(model.output.run_path, model.output.filename))
        for key in keys(output.variables)
            @test haskey(ds, key)

            # test output number format, NCDatasets returns Union{Missing, Float32} for Float32 so do <: to check
            @test output_NF <: eltype(ds[key][:])
        end

        # add divergence output
        div_output = OutputVariables.Divergence()
        add!(output.variables, div_output)
        run!(simulation, output = true; period)
        ds = NCDataset(joinpath(model.output.run_path, model.output.filename))
        @test haskey(ds, div_output.name)

        # add orography output
        orog_output = OutputVariables.Orography()
        add!(output.variables, orog_output)
        run!(simulation, output = true; period)
        ds = NCDataset(joinpath(model.output.run_path, model.output.filename))
        @test haskey(ds, orog_output.name)

        nx, ny = size(ds[orog_output.name])
        @test (nx, ny) == RingGrids.matrix_size(output.field2D)

        # delete divergence output
        delete!(output, div_output.name)
        run!(simulation, output = true; period)
        ds = NCDataset(joinpath(model.output.run_path, model.output.filename))
        @test ~haskey(ds, div_output.name)
    end
end

@testset "Output for PrimitiveDryModel" begin
    tmp_output_path = mktempdir(pwd(), prefix = "tmp_testruns_")  # Cleaned up when the process exits
    period = Day(1)

    # test also output at various resolutions
    for nlat_half in (24, 32, 48, 64)
        spectral_grid = SpectralGrid(nlayers = 8)
        output_grid = RingGrids.full_grid_type(typeof(spectral_grid.grid))(nlat_half)
        output = NetCDFOutput(spectral_grid, PrimitiveDry, path = tmp_output_path; output_grid)
        model = PrimitiveDryModel(spectral_grid; output)
        model.feedback.verbose = false
        simulation = initialize!(model)
        run!(simulation, output = true; period)
        @test simulation.model.feedback.nans_detected == false

        # read netcdf file and check that all variables exist
        ds = NCDataset(joinpath(model.output.run_path, model.output.filename))
        for key in keys(output.variables)
            @test haskey(ds, key)
        end

        nx, ny, nz, nt = size(ds[:vor])
        @test nx == 2ny
        @test ny == 2nlat_half
    end
end

@testset "Output for PrimitiveWetModel" begin
    tmp_output_path = mktempdir(pwd(), prefix = "tmp_testruns_")  # Cleaned up when the process exits
    period = Day(1)

    # test also output at various resolutions
    spectral_grid = SpectralGrid(nlayers = 8)
    for interval in (Hour(1), Minute(120), Hour(3), Hour(6), Day(1))
        output = NetCDFOutput(spectral_grid, PrimitiveWet, path = tmp_output_path; interval)
        model = PrimitiveWetModel(spectral_grid; output)
        model.feedback.verbose = false
        simulation = initialize!(model)
        run!(simulation, output = true; period)
        @test simulation.model.feedback.nans_detected == false

        # read netcdf file and check that all variables exist
        ds = NCDataset(joinpath(model.output.run_path, model.output.filename))
        for key in keys(output.variables)
            @test haskey(ds, key)

            # test time
            nt = size(ds[key])[end]
            @test nt == Int(period / output.interval) + 1
        end
    end

    # test outputting other model defaults
    output = NetCDFOutput(spectral_grid, PrimitiveWet, path = tmp_output_path)
    model = PrimitiveWetModel(spectral_grid; output)
    model.feedback.verbose = false

    # Add surface variables output for testing them
    add!(
        model,
        OutputVariables.ZonalVelocity10m(),
        OutputVariables.MeridionalVelocity10m(),
        OutputVariables.SurfaceTemperature(),
        OutputVariables.PrecipitableWater(),
        #         OutputVariables.MeanSeaLevelPressure(),   # this should be default now
        #         OutputVariables.SurfacePressure(),        # don't output surface pressure too
    )

    # add tuples of output variables through various interfaces to model/output w/out splatting ...
    add!(model, OutputVariables.Precipitation())
    add!(model, OutputVariables.Precipitation()...)
    add!(model.output, OutputVariables.Precipitation())
    add!(model.output, OutputVariables.Precipitation()...)

    simulation = initialize!(model)
    run!(simulation, output = true; period)

    @test simulation.model.feedback.nans_detected == false
    ds = NCDataset(joinpath(model.output.run_path, model.output.filename))

    # test
    @test haskey(ds, "temp")
    @test haskey(ds, "humid")
    @test ~haskey(ds, "pres")   # with MSLP as default this should not be contained in the nc file
    @test haskey(ds, "mslp")    # but this variable

    # Test reasonable scale for mean
    p₀ = model.atmosphere.reference_pressure / 100      # Pa -> hPa
    mslp = ds["mslp"].var[:, :, end]    # variable at last time step `.var` to read the raw data ignoring any mask

    # should be within ~800 to ~1200hPa
    @test all(0.8 .< mslp ./ p₀ .< 1.2)

    # also for the initial conditions, before the surface air temperature is computed
    mslp_initial = ds["mslp"].var[:, :, 1]
    @test all(0.8 .< mslp_initial ./ p₀ .< 1.2)

    # cloud top height in [m] (not layer index), 0 for no cloud, below top-layer geopotential height
    @test ds["cloud_top"].attrib["units"] == "m"
    cloud_top = ds["cloud_top"].var[:, :, end]
    @test all(0 .<= cloud_top .< 30_000)
    @test maximum(cloud_top) > 1000
    cloud_cover = ds["cloud_cover"].var[:, :, end]
    @test all(0 .<= cloud_cover .<= 1)

    # precipitable water [kg/m²], column-integrated on the model grid
    @test ds["pw"].attrib["units"] == "kg/m^2"
    pw = ds["pw"].var[:, :, end]
    @test all(0 .<= pw .< 150)
    @test maximum(pw) > 10

    ## test u10, v10 existence
    @test haskey(ds, "u")
    @test haskey(ds, "u10")
    @test haskey(ds, "v")
    @test haskey(ds, "v10")

    # Check that in most cases that u10 < u
    @test sum(abs.(ds["u10"].var[:, :, end]) .< abs.(ds["u"].var[:, :, end, end])) / length(ds["u10"].var[:, :, end]) > 0.9
    @test sum(abs.(ds["v10"].var[:, :, end]) .< abs.(ds["v"].var[:, :, end, end])) / length(ds["v10"].var[:, :, end]) > 0.9

    ## surface temperature should be within 60-130% of
    T₀ = model.atmosphere.reference_temperature     # in K
    Tsurf = ds["tsurf"].var[:, :, end] .+ 273.15    # last timestep from ˚C to K
    @test all(0.6 .< (Tsurf ./ T₀) .< 1.3)
end

@testset "Restart from restart file" begin
    tmp_output_path = mktempdir(pwd(), prefix = "tmp_testruns_")  # Cleaned up when the process exits

    spectral_grid = SpectralGrid()
    output = NetCDFOutput(spectral_grid, PrimitiveDry, path = tmp_output_path, id = "restart-test")
    model = PrimitiveDryModel(spectral_grid; output)
    model.feedback.verbose = false
    simulation = initialize!(model)
    run!(simulation, output = true; period = Day(1))

    initial_conditions = StartFromFile(path = tmp_output_path, id = "restart-test")
    model_new = PrimitiveDryModel(spectral_grid; initial_conditions)
    model_new.feedback.verbose = false
    simulation_new = initialize!(model_new)

    progn_old = simulation.variables.prognostic
    progn_new = simulation_new.variables.prognostic

    for varname in (:vorticity, :divergence, :temperature, :pressure)
        var_old = getfield(progn_old, varname)
        var_new = getfield(progn_new, varname)
        @test all(var_old .== var_new)
    end
end

@testset "Restart from restart file without output" begin
    tmp_output_path = mktempdir(pwd(), prefix = "tmp_restart_")  # Cleaned up when the process exits

    spectral_grid = SpectralGrid()
    model = PrimitiveDryModel(spectral_grid)
    model.feedback.verbose = false
    simulation = initialize!(model)
    add!(model, :restart_file => WriteVariablesRestartFile(path = tmp_output_path, write_only_with_output = false, filename = "myrestart.jld2"))
    run!(simulation, period = Day(1))

    initial_conditions = StartFromFile(run_folder = tmp_output_path, filename = "myrestart.jld2")
    model_new = PrimitiveDryModel(spectral_grid; initial_conditions)
    simulation_new = initialize!(model_new)

    progn_old = simulation.variables.prognostic
    progn_new = simulation_new.variables.prognostic

    for varname in (:vorticity, :divergence, :temperature, :pressure)
        var_old = getfield(progn_old, varname)
        var_new = getfield(progn_new, varname)
        @test all(var_old .== var_new)
    end
end

@testset "Time axis" begin

    function manual_time_axis(startdate, dt, n_time_steps)
        time_axis = zeros(typeof(startdate), n_time_steps + 1)
        for i in 0:n_time_steps
            time_axis[i + 1] = startdate + dt * i
        end
        time_axis
    end

    tmp_output_path = mktempdir(pwd(), prefix = "tmp_testruns_")  # Cleaned up when the process exits

    spectral_grid = SpectralGrid(nlayers = 1)
    startdate = DateTime(2000, 1, 1, 0, 0, 30, 517)
    output = NetCDFOutput(spectral_grid; path = tmp_output_path, id = "dense-output-test", interval = Hour(0), startdate)
    particle_advection = ParticleAdvection2D(spectral_grid, nparticles = 1)
    model = BarotropicModel(spectral_grid; output, particle_advection)
    tracker = ParticleTracker(spectral_grid, schedule = Schedule(every = Second(1)))
    add!(model.callbacks, tracker)
    model.feedback.verbose = false
    simulation = initialize!(model; time = startdate)
    run!(simulation, output = true; period = Day(1))

    progn = simulation.variables.prognostic
    tmp_read_path = joinpath(model.output.run_path, model.output.filename)
    expected_times = manual_time_axis(startdate, model.time_stepping.Δt_millisec, progn.clock.n_time_steps)
    for path in (tmp_read_path, joinpath(model.output.run_path, tracker.filename))
        NCDataset(path) do ds
            @test ds["time"][:] == expected_times
        end
    end

    # do a simulation with the adjust_Δt_with_output turned on
    output = NetCDFOutput(spectral_grid, path = tmp_output_path, id = "adjust_dt_with_output-test", interval = Minute(70))
    time_stepping = Leapfrog(spectral_grid, adjust_with_output = true)
    model = BarotropicModel(spectral_grid; output, time_stepping)
    model.feedback.verbose = false
    simulation = initialize!(model)
    run!(simulation, output = true; period = Day(1))
    t = SpeedyWeather.load_trajectory("time", model)
    @test all(y -> y == diff(t)[1], diff(t)) # all elements equal
    @test diff(t)[1] == Millisecond(Minute(70))

    # this is a nonsense simulation with way too large timesteps, but it's here to test the time axis output
    # for future tests: This simulation blows up because of too large time steps but only a warning is thrown
    # at the moment, no error
    # 1kyrs simulation
    time_stepping = Leapfrog(spectral_grid, Δt_at_T32 = Day(3650))
    output = NetCDFOutput(spectral_grid, path = tmp_output_path, id = "long-output-test", interval = Day(3650))
    model = BarotropicModel(spectral_grid; output, time_stepping)
    model.feedback.verbose = false
    simulation = initialize!(model)
    run!(simulation, output = true, period = Day(365000))

    progn = simulation.variables.prognostic
    tmp_read_path = joinpath(model.output.run_path, model.output.filename)
    t = NCDataset(tmp_read_path)["time"][:]
    @test t == manual_time_axis(model.output.startdate, model.time_stepping.Δt_millisec, progn.clock.n_time_steps)
    @test t == SpeedyWeather.load_trajectory("time", model)
end

@testset "get_output_path" begin
    tmp_output_path = mktempdir(pwd(), prefix = "tmp_testruns_")

    # output inactive: should throw an error
    spectral_grid = SpectralGrid(nlayers = 1)
    model = BarotropicModel(spectral_grid)
    simulation = initialize!(model)
    @test_throws ErrorException SpeedyWeather.get_output_path(simulation)

    # output active: should return the correct path
    output = NetCDFOutput(spectral_grid, path = tmp_output_path)
    model = BarotropicModel(spectral_grid; output)
    simulation = initialize!(model)
    run!(simulation, output = true, period = Day(1))
    expected_path = joinpath(simulation.model.output.run_path, simulation.model.output.filename)
    @test SpeedyWeather.get_output_path(simulation) == expected_path
    @test isfile(SpeedyWeather.get_output_path(simulation))
end

@testset "set!(output, model; interval)" begin
    tmp_output_path = mktempdir(pwd(), prefix = "tmp_testruns_")

    spectral_grid = SpectralGrid(nlayers = 1)
    output = NetCDFOutput(spectral_grid, path = tmp_output_path, interval = Hour(6))
    model = BarotropicModel(spectral_grid; output)
    simulation = initialize!(model)
    run!(simulation, output = true, period = Day(1))

    Δt_ms = model.time_stepping.Δt_millisec.value

    # change interval to a clean multiple of the model time step (no rounding)
    new_interval_ms = 4 * Δt_ms
    new_interval = Millisecond(new_interval_ms)
    @test_logs set!(model.output, model; interval = new_interval)   # no @info log
    @test model.output.core.output_every_n_steps == 4
    @test Millisecond(model.output.interval).value == new_interval_ms

    # counters reset by re-initialization
    @test model.output.core.output_counter == 1

    # change to a different multiple
    set!(model.output, model; interval = Millisecond(2 * Δt_ms))
    @test model.output.core.output_every_n_steps == 2
    @test Millisecond(model.output.interval).value == 2 * Δt_ms

    # request an interval that is NOT a multiple of the model time step:
    # use Δt + 1ms to force rounding back to a single time step (and an @info)
    non_multiple = Millisecond(Δt_ms + 1)
    @test_logs (:info,) set!(model.output, model; interval = non_multiple)
    @test model.output.core.output_every_n_steps == 1
    @test Millisecond(model.output.interval).value == Δt_ms

    # check that run! after set! uses the new output frequency
    period = Day(1)
    set!(model.output, model; interval = Hour(2))   # = 3 * Δt at default settings
    expected_n = round(Int, Millisecond(Hour(2)).value / Δt_ms)
    @test model.output.core.output_every_n_steps == expected_n
    run!(simulation, output = true; period)
    ds = NCDataset(joinpath(model.output.run_path, model.output.filename))
    nt = size(ds["vor"])[end]
    @test nt == Int(Millisecond(period).value ÷ Millisecond(model.output.interval).value) + 1
end

@testset "Output interpolator has pole-average buffers for all output layers" begin
    # so that the batched interpolation of every output field writes into the locator's buffers
    pole_buffer_length(output) = length(output.interpolator.locator.north_pole_average)
    spectral_grid = SpectralGrid(nlayers = 8)

    @test pole_buffer_length(NetCDFOutput(spectral_grid, PrimitiveWet)) == 8
    @test pole_buffer_length(NetCDFOutput(spectral_grid, PrimitiveWet, nlayers_soil = 12)) == 12

    # pressure-level output interpolates fields with the number of pressure levels
    p = [850, 500, 200] .* 100.0
    output = NetCDFOutput(spectral_grid, PrimitiveWet, layers = SpeedyWeather.PressureLayers(spectral_grid, p))
    @test pole_buffer_length(output) == max(length(p), SpeedyWeather.DEFAULT_NLAYERS_SOIL)
end

@testset "Output scratch fields on CPU are written from directly" begin
    spectral_grid = SpectralGrid(truncation = 15, nlayers = 2)
    output = NetCDFOutput(spectral_grid, PrimitiveWet)

    # on CPU the host copies are the scratch fields themselves, so nothing is copied
    @test output.host2D === output.field2D
    @test output.host3D === output.field3D
    @test output.host3Dland === output.field3Dland

    # the interpolator is built from the model grid, on the model's architecture
    @test SpeedyWeather.ismatching(spectral_grid.architecture, output.interpolator.locator.ij_as)
    @test SpeedyWeather.scratch_fields(output, OutputVariables.Temperature()) === (output.field3D, output.host3D)
    @test SpeedyWeather.scratch_fields(output, OutputVariables.SurfacePressure()) === (output.field2D, output.host2D)
end

@testset "Sea ice output" begin
    tmp_output_path = mktempdir(pwd(), prefix = "tmp_testruns_")  # Cleaned up when the process exits
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    @testset for sea_ice in (PrescribedSeaIce(), ThermodynamicSeaIce(spectral_grid))
        thermodynamic = sea_ice isa ThermodynamicSeaIce
        output = NetCDFOutput(spectral_grid, PrimitiveWet, path = tmp_output_path)
        model = PrimitiveWetModel(spectral_grid; sea_ice, output)
        model.feedback.verbose = false
        add!(model, OutputVariables.SeaIceConcentration())
        thermodynamic && add!(model, OutputVariables.SeaIceVolume(), OutputVariables.SeaIceSurfaceTemperature())
        simulation = initialize!(model)

        # sea ice on all ocean points: prescribed concentration, or the volume of thermodynamic ice at freezing
        ocean = simulation.variables.prognostic.ocean
        ℵ = 0.5f0
        if thermodynamic
            ocean.sea_surface_temperature .= sea_ice.freezing_temperature
            ocean.sea_ice_volume .= SpeedyWeather.sea_ice_volume(ℵ, sea_ice)
        end
        ocean.sea_ice_concentration .= ℵ
        run!(simulation, output = true, period = Day(1))

        ds = NCDataset(joinpath(model.output.run_path, model.output.filename))
        sic = filter(!isnan, collect(skipmissing(ds["sic"][:, :, end])))     # scaled by the ocean fraction
        @test !isempty(sic)
        @test all(0 .<= sic .<= 1)
        if thermodynamic        # the concentration follows the volume, still ice after a day at freezing
            @test maximum(sic) > 0.3
            siv = filter(!isnan, collect(skipmissing(ds["siv"][:, :, end])))
            @test all(siv .>= 0) && maximum(siv) > 0
            sist = filter(!isnan, collect(skipmissing(ds["sist"][:, :, end])))
            @test all(-90 .< sist .<= 0.01)         # [˚C], at most melting (the values: "Sea ice output on the model grid")
        else                    # prescribed: unchanged
            @test maximum(sic) ≈ ℵ atol = 1.0e-3
            @test !haskey(ds, "siv")
        end
        close(ds)
    end
end

@testset "Sea ice output on the model grid" begin
    tmp_output_path = mktempdir(pwd(), prefix = "tmp_testruns_")
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 5, Grid = FullGaussianGrid)
    sea_ice = ThermodynamicSeaIce(spectral_grid)
    output = NetCDFOutput(spectral_grid, PrimitiveWet, path = tmp_output_path)
    model = PrimitiveWetModel(spectral_grid; sea_ice, output)
    model.feedback.verbose = false
    add!(model, OutputVariables.SeaIceConcentration(), OutputVariables.SeaIceVolume(), OutputVariables.SeaIceSurfaceTemperature())
    simulation = initialize!(model)
    ocean = simulation.variables.prognostic.ocean
    ocean.sea_surface_temperature .= sea_ice.freezing_temperature
    ocean.sea_ice_volume .= SpeedyWeather.sea_ice_volume(0.5f0, sea_ice)
    ocean.sea_ice_concentration .= 0.5
    run!(simulation, output = true, period = model.output.interval)     # one output step after the start

    ds = NCDataset(joinpath(model.output.run_path, model.output.filename))
    @test length(ds["time"]) == 2           # the initial state and the final state compared below
    land_fraction = model.land_sea_mask.land_fraction
    to_matrix(field) = Matrix(SpeedyWeather.RingGrids.Field(Float32.(field.data[:, 1]), field.grid))
    ocean_part = to_matrix(land_fraction)
    sic = coalesce.(ds["sic"][:, :, end], NaN32)
    ℵ = to_matrix(ocean.sea_ice_concentration)
    expected = ℵ .* (1 .- ocean_part)
    @test size(sic) == size(expected)
    # concentration scaled by the ocean fraction (lossy compression to 10 mantissa bits), zero on land; the file
    # and the model grid share the latitude order
    @test sic ≈ expected atol = 5.0e-3
    @test all(iszero, (ℵ .* (1 .- ocean_part))[ocean_part .== 1])
    siv = coalesce.(ds["siv"][:, :, end], NaN32)
    V = to_matrix(ocean.sea_ice_volume)
    @test siv ≈ V rtol = 5.0e-3
    sist = coalesce.(ds["sist"][:, :, end], NaN32)
    T_i = to_matrix(ocean.sea_ice_surface_temperature) .- 273.15f0
    @test sist ≈ T_i atol = 0.25         # [˚C]
    close(ds)

    # without sea ice, asking for the concentration still works: none written, or zero
    output = NetCDFOutput(spectral_grid, PrimitiveWet, path = tmp_output_path)
    model = PrimitiveWetModel(spectral_grid; sea_ice = nothing, output)
    model.feedback.verbose = false
    add!(model, OutputVariables.SeaIceConcentration())
    simulation = initialize!(model)
    run!(simulation, output = true, steps = 3)
    ds = NCDataset(joinpath(model.output.run_path, model.output.filename))
    @test !haskey(ds, "sic") || all(x -> ismissing(x) || isnan(x) || iszero(x), ds["sic"][:, :, end])
    close(ds)
end
