# Does rebuilding the implicit operators only on update (a traced conditional) save compute compared to
# rebuilding them on every time step (the previous code)? PrimitiveWetModel with Reactant. `REBUILD_EVERY_STEP[]`,
# read when tracing, chooses between both versions of the traced `reinitialize!`, so that both programs
# can be compiled in one process and their timed calls alternate (which one goes first alternates too).
#   julia --project=SpeedyWeather/benchmark benchmark_rebuild.jl <backend> <truncation> <nlayers> <steps per call> [rounds]
# with <backend> "cpu" or "gpu" (`Reactant.set_default_backend`), e.g. `gpu 64 8 200 10`
using CUDA                  # Reactant needs CUDA.jl loaded to raise KernelAbstractions kernels, also on the CPU
using SpeedyWeather, Reactant, Statistics, Printf
import SpeedyWeather: ReactantDevice, reinitialize!, time_step!

const BACKEND = get(ARGS, 1, "cpu")
const TRUNCATION = parse(Int, get(ARGS, 2, "32"))
const NLAYERS = parse(Int, get(ARGS, 3, "8"))
const NSTEPS = parse(Int, get(ARGS, 4, "100"))
const ROUNDS = parse(Int, get(ARGS, 5, "5"))
Reactant.set_default_backend(BACKEND)
@info "Reactant backend $BACKEND" Reactant.devices()
const REBUILD_EVERY_STEP = Ref(false)

const Ext = Base.get_extension(SpeedyWeather, :SpeedyWeatherReactantExt)
@eval Ext function SpeedyWeather.reinitialize!(
        implicit::ImplicitPrimitiveEquation,
        update::Reactant.TracedRNumber{Bool},
        Δt,
        model::SpeedyWeather.PrimitiveEquation,
        vars::SpeedyWeather.Variables,
    )
    Δt_scaled, temp_average, temp_grid, geometry, geopotential, atmosphere, adiabatic_conversion =
        operator_inputs(implicit, Δt, model, vars)
    if Main.REBUILD_EVERY_STEP[]
        # the previous code: blend the reference profile, rebuild and invert on every time step
        (; temp_profile) = implicit
        Tₖ = SpeedyWeather.reference_temperature(implicit.reference_temperature, temp_average, temp_grid)
        temp_profile .= ifelse.(update, Tₖ, temp_profile)
        initialize!(implicit, Δt_scaled, temp_profile, geometry, geopotential, atmosphere, adiabatic_conversion)
    else
        # the new code: rebuild only if update
        @trace track_numbers = false if update
            rebuild_operators!(implicit, Δt_scaled, temp_average, temp_grid, geometry, geopotential, atmosphere, adiabatic_conversion)
        end
    end
    return nothing
end

variant_name(rebuild_every_step) = rebuild_every_step ? "every step" : "on update"
wait_for(simulation) = Int(simulation.variables.prognostic.clock.time_step_counter)   # device → host, waits

function new_simulation()
    spectral_grid = SpectralGrid(; architecture = ReactantDevice(), truncation = TRUNCATION, nlayers = NLAYERS)
    simulation = initialize!(PrimitiveWetModel(spectral_grid; feedback = nothing))
    initialize!(simulation, steps = NSTEPS)
    return simulation
end

# 1. ISOLATED: n leapfrog steps of the clock and `reinitialize!` only (past the leapfrog start, so the
# conditional never rebuilds). The clock is stepped so that XLA can't hoist the rebuild out of the loop.
# Only `simulation` is captured, as in `time_steps!`: before tracing, `@trace` checks whether a captured
# value holds traced data, and that check fails on the array types stored in `SpectralGrid` when it reaches
# `model` first (ReactantCore 0.1.28)
function reinitialize_steps!(simulation, n)
    @trace track_numbers = false for _ in 1:n
        reinitialize_and_step_clock!(simulation)
    end
    return nothing
end

function reinitialize_and_step_clock!(simulation)
    (; variables, model) = simulation
    reinitialize!(model, variables)
    time_step!(variables.prognostic.clock, model.time_stepping)
    return nothing
end

function isolated(rebuild_every_step; n = 1000)
    REBUILD_EVERY_STEP[] = rebuild_every_step
    simulation = new_simulation()
    compiled! = @compile compile_options = SpeedyWeather.reactant_compile_options() reinitialize_steps!(simulation, 3)
    compiled!(simulation, 3); wait_for(simulation)                  # leapfrog start: Δt/2, Δt, 2Δt
    compiled_n! = @compile compile_options = SpeedyWeather.reactant_compile_options() reinitialize_steps!(simulation, n)
    times = map(1:ROUNDS) do _
        (@elapsed (compiled_n!(simulation, n); wait_for(simulation))) / n
    end
    @printf("T%d L%d, isolated reinitialize!, %-10s: %7.2f μs per step (median of %d, min %.2f, max %.2f)\n", TRUNCATION, NLAYERS,
        variant_name(rebuild_every_step), 1.0e6 * median(times), ROUNDS, 1.0e6 * minimum(times), 1.0e6 * maximum(times))
    return nothing
end

isolated(true)
isolated(false)

# 2. WHOLE TIME STEP: both time loops compiled, then timed calls alternating
programs = map((true, false)) do rebuild_every_step
    REBUILD_EVERY_STEP[] = rebuild_every_step
    simulation = new_simulation()
    compile_time = @elapsed compiled! = @compile compile_options = SpeedyWeather.reactant_compile_options() SpeedyWeather.time_steps!(simulation, NSTEPS)
    @printf("T%d L%d, %-10s: compiled in %.0f s\n", TRUNCATION, NLAYERS, variant_name(rebuild_every_step), compile_time)
    compiled!(simulation, NSTEPS); wait_for(simulation)          # incl. the leapfrog start, not timed
    (; rebuild_every_step, simulation, compiled!, times = Float64[])
end

for round in 1:ROUNDS, program in (isodd(round) ? programs : reverse(programs))    # alternate who goes first
    push!(program.times, (@elapsed (program.compiled!(program.simulation, NSTEPS); wait_for(program.simulation))) / NSTEPS)
end

for program in programs
    @printf("T%d L%d, %-10s: %7.3f ms per step (median of %d calls of %d steps, min %.3f, max %.3f)\n",
        TRUNCATION, NLAYERS, variant_name(program.rebuild_every_step), 1000 * median(program.times), ROUNDS, NSTEPS,
        1000 * minimum(program.times), 1000 * maximum(program.times))
end
every_step, on_update = (median(program.times) for program in programs)
@printf("T%d L%d: on update / every step = %.3f, saved %.3f ms per step\n", TRUNCATION, NLAYERS, on_update / every_step, 1000 * (every_step - on_update))
