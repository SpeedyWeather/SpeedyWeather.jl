# run a model without progress output, returns the simulation
function run_quietly(model; kwargs...)
    model.feedback.verbose = false
    simulation = initialize!(model)
    run!(simulation; kwargs...)
    return simulation
end

# convection on all columns of the current state, through the column loop of the model, from zero tendencies
# and precipitation; returns copies of the tendencies and of the convective rain and snow rates [m/s]
function convect!(vars, convection, model)
    temp_tend = SpeedyWeather.get_tendency_step(vars.tendencies.grid.temperature, model.time_stepping, convection)
    humid_tend = SpeedyWeather.get_tendency_step(vars.tendencies.grid.humidity, model.time_stepping, convection)
    (; rain_rate, snow_rate, rain_rate_convection, snow_rate_convection, cloud_top) = vars.parameterizations
    foreach(x -> fill!(x, 0), (temp_tend, humid_tend, rain_rate, snow_rate, rain_rate_convection, snow_rate_convection))
    fill!(cloud_top, model.geometry.nlayers + 1)
    SpeedyWeather._column_parameterizations_cpu!(vars, (; convection), model)
    return (
        dT = copy(temp_tend), dq = copy(humid_tend),
        rain = copy(rain_rate_convection), snow = copy(snow_rate_convection),
    )
end

@testset "Convection" begin

    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)

    @testset for Convection in (
            Nothing,
            BettsMillerConvection,
            BettsMillerDryConvection,
            ConvectiveHeating,
        )

        @testset for Model in (
                PrimitiveDryModel,
                PrimitiveWetModel,
            )

            # that combination is not defined
            if ~(Convection == BettsMillerConvection && Model == PrimitiveDryModel)
                run_quietly(Model(spectral_grid; convection = Convection(spectral_grid)), steps = 36)
            end
        end
    end

    @testset "Betts-Miller relaxation time resolution scaling" begin
        for truncation in (32, 64, 128)
            SG = SpectralGrid(; truncation, nlayers = 8)
            @test SpeedyWeather.relaxation_time(BettsMillerConvection(SG)) ≈ 4 * 3600 * 32 / truncation  # default: scaled
            convection = BettsMillerConvection(SG; resolution_scaling = false)
            @test SpeedyWeather.relaxation_time(convection) == 4 * 3600                                 # constant
        end

        # runs with the scaling off
        convection = BettsMillerConvection(spectral_grid; resolution_scaling = false)
        simulation = run_quietly(PrimitiveWetModel(spectral_grid; convection), steps = 36)
        @test all(isfinite, simulation.variables.prognostic.temperature)
    end

    @testset "Entrainment functors" begin
        for NF in (Float32, Float64)
            ne = NoEntrainment()
            for σ in NF.((0, 0.3, 0.7, 1))
                @test ne(σ) == 0
                @test (@inferred ne(σ)) == 0
            end

            LinearEntrainment(NF)                   # constructor
            le = LinearEntrainment{NF}(; σ_entrainment = 0.5, surface_entrainment = 0.8)
            @test le(NF(1)) ≈ NF(0.8)               # surface: full surface_entrainment
            @test le(NF(0.5)) == 0                  # at σ_entrainment: zero
            @test le(NF(0.2)) == 0                  # above σ_entrainment: zero
            @test le(NF(0.75)) < le(NF(1))          # monotonically non-decreasing in σ
            @test le(NF(0.5)) <= le(NF(0.75)) <= le(NF(1))
            @test (@inferred le(NF(0.8))) isa NF

            ConstantEntrainment(NF)                 # constructor only
            ce = ConstantEntrainment{NF}(; entrainment_rate = 0.3)
            for σ in NF.((0, 0.3, 0.7, 1))
                @test ce(σ) ≈ NF(0.3)
            end
            @test (@inferred ce(NF(0.5))) isa NF

            # mixed fraction over a σ distance, independent of the number of layers, see #1426
            Δσ_ref = ce.reference_layer_thickness
            @test ce(NF(0.5), Δσ_ref) ≈ NF(0.3)             # reference distance: entrainment_rate
            @test ne(NF(0.5), NF(0.1)) == 0
            @test ce(NF(0.5), NF(0)) == 0                   # no distance: no mixing
            @test (@inferred ce(NF(0.5), NF(0.1))) isa NF
            # n thin layers dilute as much as one thick layer
            for n in (2, 8, 100)
                remaining_thin = (1 - ce(NF(0.5), Δσ_ref / n))^n
                @test remaining_thin ≈ 1 - ce(NF(0.5), Δσ_ref)
            end
            @test le(NF(1), Δσ_ref) ≈ NF(0.8)
            @test le(NF(0.4), NF(0.1)) == 0                 # above σ_entrainment: zero
        end
    end

    @testset "Adapt" begin
        # adapt is what moves the model to GPU, NF has to survive it even if no field uses it
        spectral_grid = SpectralGrid(truncation = 15, nlayers = 8)
        for entrainment in (NoEntrainment(), LinearEntrainment(spectral_grid))
            for convection in (
                    BettsMillerConvection(spectral_grid; entrainment),
                    BettsMillerDryConvection(spectral_grid; entrainment),
                )
                adapted = SpeedyWeather.Adapt.adapt(Array, convection)
                @test typeof(adapted) == typeof(convection)
                @test adapted.entrainment == convection.entrainment
            end
        end

        @test BettsMillerConvection(spectral_grid).parcel isa SurfaceParcel     # default
        for parcel in (SurfaceParcel(), MostUnstableParcel(spectral_grid), MixedLayerParcel(spectral_grid))
            convection = BettsMillerConvection(spectral_grid; parcel)
            adapted = SpeedyWeather.Adapt.adapt(Array, convection)
            @test typeof(adapted) == typeof(convection)
            @test adapted.parcel == parcel
            @test isbits(parcel)
        end
    end

    @testset "Entrainment and parcel start in a model" begin
        spectral_grid = SpectralGrid(truncation = 15, nlayers = 8)
        for entrainment in (NoEntrainment(), LinearEntrainment(spectral_grid), ConstantEntrainment(spectral_grid))
            convection = BettsMillerConvection(spectral_grid; entrainment)
            simulation = run_quietly(PrimitiveWetModel(spectral_grid; convection), steps = 12)
            @test all(isfinite, simulation.variables.prognostic.temperature)

            convection = BettsMillerDryConvection(spectral_grid; entrainment)
            simulation = run_quietly(PrimitiveDryModel(spectral_grid; convection), steps = 12)
            @test all(isfinite, simulation.variables.prognostic.temperature)
        end

        # 24 layers so that the mixed layer has several layers (default: SurfaceParcel, above)
        spectral_grid = SpectralGrid(truncation = 15, nlayers = 24)
        for parcel in (MostUnstableParcel(spectral_grid), MixedLayerParcel(spectral_grid))
            convection = BettsMillerConvection(spectral_grid; parcel)
            simulation = run_quietly(PrimitiveWetModel(spectral_grid; convection), steps = 12)
            @test all(isfinite, simulation.variables.prognostic.temperature)
        end
    end
end

@testset "Convection on a spun-up state" begin
    # direct, deterministic comparisons on the *same* atmospheric snapshot (rather than comparing independent
    # model runs, which diverge chaotically); convect! and pseudo_adiabat! leave the state (vars.grid) unchanged.
    # Spun up so that some (also polar) columns convect, Float64 for the column water budget
    spectral_grid = SpectralGrid(truncation = 15, nlayers = 8, NF = Float64)
    simulation = run_quietly(PrimitiveWetModel(spectral_grid), steps = 20)
    model, vars = simulation.model, simulation.variables

    (; nlayers, npoints) = spectral_grid
    temp = SpeedyWeather.get_prognostic_step(vars.grid.temperature, model.time_stepping, model.convection)
    humid = SpeedyWeather.get_prognostic_step(vars.grid.humidity, model.time_stepping, model.convection)
    geopotential = vars.dynamics.geopotential
    pₛ = vars.parameterizations.surface_pressure
    σ = model.geometry.σ_levels_full

    @testset "Entrainment has an effect" begin
        RH = model.convection.relative_humidity
        temp_ref_none = similar(vars.scratch.grid.a)
        humid_ref_none = similar(vars.scratch.grid.b)
        temp_ref_ent = similar(vars.scratch.grid.a)
        humid_ref_ent = similar(vars.scratch.grid.b)
        entrainment = ConstantEntrainment(spectral_grid; entrainment_rate = 0.3)

        any_different = false
        deeper_with_entrainment = 0
        for ij in 1:npoints
            lzb_none = SpeedyWeather.pseudo_adiabat!(
                ij, temp_ref_none, humid_ref_none, temp, humid, geopotential,
                pₛ[ij], σ, model.atmosphere, RH, NoEntrainment(),
            )
            lzb_ent = SpeedyWeather.pseudo_adiabat!(
                ij, temp_ref_ent, humid_ref_ent, temp, humid, geopotential,
                pₛ[ij], σ, model.atmosphere, RH, entrainment,
            )
            # entrainment dilutes the rising parcel with environmental air, which generally
            # reduces its buoyancy, so the LZB with entrainment is usually not above (i.e. not a
            # smaller layer index than) the LZB without entrainment. But T and q are mixed linearly
            # while the virtual temperature T(1+μq) is their product: for a parcel colder but
            # moister than its environment the mixture's Tᵥ can exceed both, so a marginally
            # non-buoyant parcel can become buoyant. Allow such rare columns
            deeper_with_entrainment += lzb_ent < lzb_none
            any_different |= temp_ref_ent[ij, :] != temp_ref_none[ij, :]
        end
        @test deeper_with_entrainment <= npoints ÷ 100
        @test any_different   # entrainment must actually change the reference profile somewhere
    end

    @testset "Reference profile invariants" begin
        temp_ref_profile = vars.scratch.grid.a
        humid_ref_profile = vars.scratch.grid.b

        for ij in (1, npoints ÷ 2, npoints)
            lzb = SpeedyWeather.pseudo_adiabat!(
                ij, temp_ref_profile, humid_ref_profile, temp, humid, geopotential,
                pₛ[ij], σ, model.atmosphere, model.convection.relative_humidity, model.convection.entrainment,
            )
            @test 1 <= lzb <= nlayers
            @test !any(isnan, view(temp_ref_profile, ij, :))
            @test !any(isnan, view(humid_ref_profile, ij, :))
            for k in 1:(lzb - 1)
                @test temp_ref_profile[ij, k] == temp[ij, k]
                @test humid_ref_profile[ij, k] == humid[ij, k]
            end
        end

        temp_ref_profile_dry = vars.scratch.grid.a
        for ij in (1, npoints ÷ 2, npoints)
            temp_parcel = temp[ij, nlayers]
            lzb = SpeedyWeather.dry_adiabat!(
                ij, temp_ref_profile_dry, temp, temp_parcel, σ, model.atmosphere, NoEntrainment(),
            )
            @test 1 <= lzb <= nlayers
            @test !any(isnan, view(temp_ref_profile_dry, ij, :))
            for k in 1:(lzb - 1)
                @test temp_ref_profile_dry[ij, k] == temp[ij, k]
            end
        end
    end

    @testset "Convective snow" begin
        @test model.convection.snow == true     # default
        @test haskey(vars.output, :snow_convection)
        @test haskey(vars.parameterizations, :snow_rate_convection)
        @test haskey(vars.parameterizations, :snow_rate)

        snow_on = convect!(vars, model.convection, model)
        snow_off = convect!(vars, BettsMillerConvection(spectral_grid; snow = false), model)
        @test all(iszero, snow_off.snow)        # snow = false: never snows
        @test any(>(0), snow_on.snow)           # some (polar) column does snow by default
        # snow only swaps rain <-> snow after the convective rain is fully computed, so the total
        # is exactly conserved (not merely approximately) between the two configurations
        @test snow_on.rain .+ snow_on.snow == snow_off.rain
    end

    @testset "Column water budget" begin
        # water removed from the column by convection must equal convective precipitation,
        # i.e. rain + snow = -∫ dq/dt dσ ⋅ pₛΔt/(gρ), see #1275
        (; dq, rain, snow) = convect!(vars, model.convection, model)
        Δσ = model.geometry.σ_levels_thick
        (; Δt) = model.time_stepping
        g = model.planet.gravity
        ρ = model.atmosphere.water_density
        precip = Δt * (rain .+ snow)
        @test any(precip .> 0)

        for ij in 1:npoints
            column_drying = -sum(dq[ij, k] * Δσ[k] for k in eachindex(Δσ)) * pₛ[ij] * Δt / (g * ρ)
            @test precip[ij] ≈ column_drying atol = 1.0e-12
        end
    end
end

@testset "Betts-Miller parcel start" begin
    # 24 layers: a mixed layer of several layers, and room above the surface layer for an elevated start
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 24)
    simulation = run_quietly(PrimitiveWetModel(spectral_grid), period = Day(1))   # spin up so that columns convect
    model, vars = simulation.model, simulation.variables

    (; nlayers, npoints) = spectral_grid
    (; atmosphere) = model
    σ = model.geometry.σ_levels_full
    Δσ = model.geometry.σ_levels_thick
    temp = SpeedyWeather.get_prognostic_step(vars.grid.temperature, model.time_stepping, model.convection)
    humid = SpeedyWeather.get_prognostic_step(vars.grid.humidity, model.time_stepping, model.convection)
    geopotential = vars.dynamics.geopotential
    pₛ = vars.parameterizations.surface_pressure
    start(parcel, ij) = SpeedyWeather.parcel_start(ij, temp, humid, geopotential, σ, Δσ, parcel, atmosphere)

    rain_surface = convect!(vars, model.convection, model).rain     # default: SurfaceParcel
    @test any(>(0), rain_surface)

    @testset "Start level and parcel" begin
        # the lowermost layer, also for the most unstable parcel with no layer in the search range
        surface = SurfaceParcel()
        @test all(ij -> start(surface, ij) == (nlayers, temp[ij, nlayers], humid[ij, nlayers]), 1:npoints)
        no_search = MostUnstableParcel(spectral_grid; σ_search = 1)
        @test all(ij -> start(no_search, ij) == start(surface, ij), 1:npoints)

        # the highest moist static energy in the search range, the lowermost layer on ties
        most_unstable = MostUnstableParcel(spectral_grid)
        cₚ, Lᵥ = atmosphere.heat_capacity, atmosphere.latent_heat_condensation
        search_range = nlayers:-1:findfirst(≥(most_unstable.σ_search), σ)    # bottom-up, argmax returns the first
        @test all(1:npoints) do ij
            moist_static_energy = [cₚ * temp[ij, k] + geopotential[ij, k] + Lᵥ * humid[ij, k] for k in search_range]
            k₀ = search_range[argmax(moist_static_energy)]
            start(most_unstable, ij) == (k₀, temp[ij, k₀], humid[ij, k₀])
        end

        # the topmost layer of the mixed layer; constant potential temperature and humidity in a column
        # give the temperature of that layer and the humidity
        mixed_layer = MixedLayerParcel(spectral_grid)
        temp_column = [300 * σ[k]^atmosphere.κ for _ in 1:1, k in 1:nlayers]
        humid_column = fill(0.01f0, 1, nlayers)
        mixed_start(parcel) = SpeedyWeather.parcel_start(1, temp_column, humid_column, nothing, σ, Δσ, parcel, atmosphere)
        k₀, temp_parcel, humid_parcel = mixed_start(mixed_layer)
        @test k₀ == findfirst(≥(1 - mixed_layer.depth), σ)
        @test k₀ < nlayers                      # more than the lowermost layer
        @test temp_parcel ≈ temp_column[1, k₀]
        @test humid_parcel ≈ 0.01f0
        @test mixed_start(MixedLayerParcel(spectral_grid; depth = 0))[1] == nlayers    # at least the lowermost layer
    end

    @testset "Convection only between LZB and start level, $(nameof(typeof(parcel)))" for parcel in (
            MostUnstableParcel(spectral_grid), MixedLayerParcel(spectral_grid),
        )
        convection = BettsMillerConvection(spectral_grid; parcel)
        (; dT, dq, rain) = convect!(vars, convection, model)

        # convection doesn't collapse, as it did with the mixed layer imposed as the reference profile below
        # the start level, see docs/dev/2026-12/2026-12-07-betts-miller-parcel-start.md: in ≥ 80 % of the
        # columns the surface parcel rains in (93–98 % at T32 L24 after 1 and 2 days of spin-up)
        @test count(>(0), rain) >= 4 * count(>(0), rain_surface) ÷ 5

        # below the start level k₀ and above the level of zero buoyancy (LZB): reference profiles are the
        # environment, no tendencies. pseudo_adiabat! after convect!, which uses the same scratch arrays
        temp_ref, humid_ref = vars.scratch.grid.a, vars.scratch.grid.b
        environment_outside = true
        elevated_and_raining = 0
        for ij in 1:npoints
            parcel_ij = start(parcel, ij)
            k₀ = parcel_ij[1]
            lzb = SpeedyWeather.pseudo_adiabat!(
                ij, temp_ref, humid_ref, temp, humid, geopotential, pₛ[ij], σ, atmosphere,
                convection.relative_humidity, convection.entrainment, parcel_ij,
            )
            outside = vcat(1:(lzb - 1), (k₀ + 1):nlayers)
            environment_outside &= lzb <= k₀ &&
                all(k -> temp_ref[ij, k] == temp[ij, k] && humid_ref[ij, k] == humid[ij, k], outside) &&
                all(k -> dT[ij, k] == 0 && dq[ij, k] == 0, outside)
            elevated_and_raining += (k₀ < nlayers) & (rain[ij] > 0)
        end
        @test environment_outside
        @test elevated_and_raining > 0          # also tested on convecting columns
    end

    @testset "Elevated convection" begin
        # a cold and dry lowermost layer in all columns: in the columns that rained, the surface parcel is not
        # buoyant anymore, the most unstable parcel starts above the lowermost layer and convects in many of
        # them, not in all (≈ 60 % at T32, also with 8 layers): in the others the convection was driven by
        # the lowermost layer alone. Statistics over all columns, a single column depends on the spin-up,
        # which differs between machines. The geopotential is not recomputed: its change (≈ 1 m) is
        # negligible against 3 K in the moist static energy
        raining = filter(ij -> rain_surface[ij] > 0, 1:npoints)
        temp_surface, humid_surface = temp[:, nlayers], humid[:, nlayers]
        temp[:, nlayers] .-= 3
        humid[:, nlayers] .*= 0.6f0

        surface = convect!(vars, model.convection, model)
        most_unstable = MostUnstableParcel(spectral_grid)
        (; dT, dq, rain, snow) = convect!(vars, BettsMillerConvection(spectral_grid; parcel = most_unstable), model)
        elevated = filter(raining) do ij     # rain or snow: the colder lowermost layer can turn rain into snow
            surface.rain[ij] + surface.snow[ij] == 0 && rain[ij] + snow[ij] > 0 && start(most_unstable, ij)[1] < nlayers
        end
        @test count(ij -> surface.rain[ij] + surface.snow[ij] > 0, raining) <= length(raining) ÷ 10
        @test length(elevated) >= 2 * length(raining) ÷ 5
        @test all(ij -> dT[ij, nlayers] == dq[ij, nlayers] == 0, elevated)

        temp[:, nlayers] .= temp_surface        # restore the state
        humid[:, nlayers] .= humid_surface
    end
end
