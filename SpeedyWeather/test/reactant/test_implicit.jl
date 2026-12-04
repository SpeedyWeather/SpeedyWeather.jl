# The implicit solver's reference temperature profile and operators are recomputed when the time step
# changed or when its schedule executes. With Reactant `reinitialize!` (SpeedyWeatherReactantExt) decides
# this on the traced clock and rebuilds in a traced conditional, compared here against the CPU.

"""Initialized PrimitiveWetModel simulation on `arch` whose implicit solver uses `schedule` and a reference
temperature of type `ReferenceTemperature` (recomputed on the schedule)."""
function implicit_test_simulation(arch, schedule; ReferenceTemperature = GlobalMeanReferenceTemperature)
    spectral_grid = SpectralGrid(; architecture = arch, nlayers = nlayers_for_model(PrimitiveWetModel), truncation = TRUNCATION)
    reference_temperature = ReferenceTemperature{spectral_grid.NF}()
    implicit = ImplicitPrimitiveEquation(spectral_grid; schedule = deepcopy(schedule), reference_temperature)
    return initialize!(create_model(PrimitiveWetModel, arch; implicit))
end

function set_temperature_profiles!(implicit, vars, reference, average)
    implicit.temp_profile .= reference
    vars.dynamics.average_temperature_profile .= average
    return nothing
end

"""Reference temperature profile of the implicit solver after `reinitialize!` on time step
`time_step_counter`, starting from a reference profile of 250 K and a global-mean profile of 300 K.
A leapfrog step (time step 2Δt) with the time step the implicit solver was initialized with, so that
only the schedule decides whether the reference profile is updated."""
function reference_temperature_after_reinitialize!(simulation, time_step_counter)
    vars, model = SpeedyWeather.unpack(simulation)
    (; implicit, time_stepping, architecture) = model
    NF = eltype(implicit.temp_profile)

    copy!(vars.prognostic.clock, Clock(step_counter = 2, time_step_counter = time_step_counter, Δt = time_stepping.Δt_millisec))
    implicit.Δt[] = SpeedyWeather.scalar_ref(architecture, 2 * time_stepping.Δt)[]
    @maybe_jit architecture set_temperature_profiles!(implicit, vars, NF(250), NF(300))
    @maybe_jit architecture SpeedyWeather.reinitialize!(implicit, model, vars)
    return Array(on_architecture(SpeedyWeather.CPU(), implicit.temp_profile))
end

@testset "Implicit reference temperature on schedule: $(nameof(typeof(schedule)))" for (schedule, cases) in (
        (StepSchedule(2), ((4, true), (3, false))),
        (PeriodicSchedule(every = Hour(2)), ((3, true), (4, false))),       # every 3 time steps of 40 min
        (PeriodicSchedule(every = Second(0)), ((3, false), (4, false))),    # never
    )
    simulation_cpu = implicit_test_simulation(SpeedyWeather.CPU(), schedule)
    simulation_reactant = implicit_test_simulation(ReactantDevice(), schedule)

    @testset "time step $time_step_counter" for (time_step_counter, scheduled) in cases
        reference_cpu = reference_temperature_after_reinitialize!(simulation_cpu, time_step_counter)
        reference_reactant = reference_temperature_after_reinitialize!(simulation_reactant, time_step_counter)
        @test all(==(scheduled ? 300 : 250), reference_cpu)
        @test reference_reactant == reference_cpu
    end
end

# with `MaximumReferenceTemperature`, whose reduction over the grid temperature is in the conditional too
@testset "Implicit operators rebuilt only on update" begin
    schedule = PeriodicSchedule(every = Day(1))     # not on the time step tested
    simulation_cpu = implicit_test_simulation(SpeedyWeather.CPU(), schedule; ReferenceTemperature = MaximumReferenceTemperature)
    simulation_reactant = implicit_test_simulation(ReactantDevice(), schedule; ReferenceTemperature = MaximumReferenceTemperature)
    vars_cpu, model_cpu = SpeedyWeather.unpack(simulation_cpu)
    vars, model = SpeedyWeather.unpack(simulation_reactant)
    (; implicit, time_stepping, architecture) = model
    NF = eltype(implicit.temp_profile)
    host_S⁻¹(implicit) = Array(on_architecture(SpeedyWeather.CPU(), implicit.S⁻¹))[1:TRUNCATION, :, :]   # last degree unused

    # a leapfrog step (2Δt) with the solver last initialized with 2Δt: no update, S⁻¹ (here not an inverse) is left as is
    for v in (vars_cpu, vars)
        copy!(v.prognostic.clock, Clock(step_counter = 2, time_step_counter = 1, Δt = time_stepping.Δt_millisec))
    end
    implicit.Δt[] = SpeedyWeather.scalar_ref(architecture, 2 * time_stepping.Δt)[]
    implicit.S⁻¹ .= NF(7)
    @maybe_jit architecture SpeedyWeather.reinitialize!(implicit, model, vars)
    @test all(==(7), host_S⁻¹(implicit))

    # the time step changed: update, S⁻¹ rebuilt as on the CPU (LU there, Gauss-Jordan with Reactant)
    implicit.Δt[] = SpeedyWeather.scalar_ref(architecture, zero(NF))[]
    model_cpu.implicit.Δt[] = 0
    @maybe_jit architecture SpeedyWeather.reinitialize!(implicit, model, vars)
    SpeedyWeather.reinitialize!(model_cpu.implicit, model_cpu, vars_cpu)
    @test host_S⁻¹(implicit) ≈ host_S⁻¹(model_cpu.implicit) rtol = 1.0e-5
    @test Array(on_architecture(SpeedyWeather.CPU(), implicit.temp_profile)) ≈ model_cpu.implicit.temp_profile
end
