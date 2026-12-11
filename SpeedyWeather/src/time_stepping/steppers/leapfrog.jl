export Leapfrog

abstract type AbstractLeapfrog <: AbstractTimeStepper end

"""Leapfrog time stepping defined by the following fields
$(TYPEDFIELDS)"""
mutable struct Leapfrog{NF, S, B, MS, O, L, N} <: AbstractLeapfrog
    "[OPTION] Time step for T32, scale linearly to spectral resolution `truncation`"
    Δt_at_T32::S

    "[OPTION] Adjust `Δt_at_T32` with the output `interval` to output exactly after integer time steps"
    adjust_with_output::B

    "[OPTION] Robert (1966) time filter coefficient to suppress the computational mode"
    robert_filter::NF

    "[OPTION] Williams time filter (Amezcua 2011) coefficient for 3rd order acc"
    williams_filter::NF

    "[DERIVED] Time step Δt in milliseconds at specified resolution"
    Δt_millisec::MS

    "[DERIVED] Time step Δt [s] at specified resolution"
    Δt::NF

    "[OPTION] Time stepper for the ocean (incl sea ice) variables, `nothing` for leapfrog as the atmosphere"
    ocean::O

    "[OPTION] Time stepper for the land variables, `nothing` for leapfrog as the atmosphere"
    land::L

    "[OPTION] Additive Wiener noise added to the tendencies every time step, `nothing` for none, see `StochasticLeapfrog`"
    noise::N
end

Adapt.adapt_structure(to, L::Leapfrog) = Adapt.adapt_structure(to, LeapfrogCore(L.Δt_millisec, L.Δt))

# HOW MANY STEPS DO VARIABLES NEED?
# leapfrogging always needs 2 steps (in spectral, and for ocean/land if leapfrogged)
prognostic_steps(::AbstractLeapfrog) = 2
# but in 2D only 1 step in grid space
prognostic_grid_steps(::AbstractLeapfrog, ::Union{<:Barotropic, <:ShallowWater}) = 1
# but the parameterizations are evaluated at the previous step so 2
prognostic_grid_steps(::AbstractLeapfrog, ::PrimitiveEquation) = 2
# always only one step for tendencies
tendency_steps(::AbstractLeapfrog) = 1

# WHICH STEP TO READ WHEN
# in Leapfrog use the current (=2nd) step to do the transforms
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::SpeedyTransforms.AbstractSpectralTransform) = 2

# but in Barotropc/ShallowWater models the 2nd one doesn't exist on the grid and the 1st is considered to be the current step
@inline which_prognostic_step(var::AbstractField, ::AbstractLeapfrog, ::SpeedyTransforms.AbstractSpectralTransform, ::TwoDModels) = 1
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::AbstractForcing) = 2

# drags are evaluated at the previous step, a forward step over 2Δt (at the current step
# a damping term excites the leapfrog's computational mode)
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::AbstractDrag) = 1

# the speed-limit drag is a relaxation that is exact with step 1
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::SpeedLimitDrag) = 1

# in Leapfrog use the current (=2nd) in the dynamical core
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::AbstractDynamicalCoreComponent) = 2

# the linear terms in the dynamical core have to be evaluated at the previous time step
# they are then moved forward within the implicit corrections
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::AbstractGeopotential) = 1
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::LinearDynamicalCore) = 1

# but in Barotropc/ShallowWater models the 2nd one doesn't exist on the grid and the 1st is considered to be the current step
@inline which_prognostic_step(var::AbstractField, ::AbstractLeapfrog, ::AbstractDynamicalCoreComponent, ::TwoDModels) = 1

@inline which_prognostic_step(var, ::AbstractLeapfrog, ::AbstractHorizontalDiffusion) = 1
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::DiffusiveVerticalAdvection) = 1
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::DispersiveVerticalAdvection) = 2

# Parameterizations should always be evaluated on the previous time step for Euler forward
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::AbstractParameterization) = 1

# the hole filling tendency adds the fill of the previous step, the step leapfrog steps forward from
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::AbstractHoleFilling) = 1

# ocean, sea ice or land components read the 1st step: prescribed ones have no step dimension,
# with the default `EulerForward` for ocean and land there is only 1 step, and with `ocean/land = nothing`
# (leapfrogged) the 1st step is the previous one, consistent with the parameterizations
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::AbstractOcean) = 1
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::AbstractSeaIce) = 1
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::AbstractLandComponent) = 1

# particle advection using u, v at current not previous time step
@inline which_prognostic_step(var, ::AbstractLeapfrog, ::AbstractParticleAdvection) = 2

# dispatch over timestepper to decide between implicit or explicit diffusion
@inline implicit_diffusion(::AbstractHorizontalDiffusion, ::Nothing, ::AbstractLeapfrog) = true
@inline implicit_diffusion(::AbstractHorizontalDiffusion, ::AbstractImplicit, ::AbstractLeapfrog) = true

# particle advection reads u, v, use 1st and only step in 2D models, but 2nd and current step in 3D models
@inline which_prognostic_step(var::AbstractField, ::AbstractLeapfrog, ::AbstractParticleAdvection) = 2
@inline which_prognostic_step(var::AbstractField, ::AbstractLeapfrog, ::AbstractParticleAdvection, ::TwoDModels) = 1

# copy prognostic variables' 1st step to 2nd, that way which_prognostic_step can always be 2.
function initialize!(vars::Variables, ::AbstractLeapfrog, ::AbstractModel)
    # time step variables are dynamically defined by existence in tendencies
    # but statically compiled into the *_names generators shared with the drivers
    initialize_steps_unrolled!(vars)
    return nothing
end

# copy step 1 -> step 2 for one variable; steps bound individually via get_step
@inline function copy_step_forward!(var)
    nsteps(var) > 1 || return nothing           # e.g. ocean/land variables with EulerForward
    var_old = get_step(var, 1)
    var_new = get_step(var, 2)
    var_new .= var_old
    return nothing
end

@generated function initialize_steps_unrolled!(vars::Variables{Po, G, T}) where {Po, G, T}
    calls = Expr[]
    for name in _tendency_names(T)
        push!(calls, :(copy_step_forward!(getfield(vars.prognostic, $(QuoteNode(name))))))
    end
    for namespace in (:tracers, :ocean, :land), name in _namespace_names(T, namespace)
        push!(
            calls, :(
                copy_step_forward!(
                    getfield(getfield(vars.prognostic, $(QuoteNode(namespace))), $(QuoteNode(name)))
                )
            )
        )
    end
    return Expr(:block, calls..., :(return nothing))
end

"""$(TYPEDSIGNATURES)
Retain the previous time step of the grid prognostic variables before the new spectral state is
transformed to the grid: copy the 2nd (current) grid step to the 1st (previous) step whenever
the leapfrog update has also moved the previous spectral step forward, such that the 1st grid
step is always the grid-point equivalent of the 1st spectral step. The previous step is read by
the parameterizations, vertical advection and the geopotential (which enters the semi-implicit
dynamics). During the leapfrog start (Euler step and first leapfrog step, `lf == 1`) the previous
spectral step is not advanced and so the previous grid step is left unchanged. Branch-free (`ifelse`)
when the clock is traced with Reactant."""
function move_prognostic_grid_variables_back!(
        vars::Variables,
        time_stepping::Leapfrog,
        model::AbstractModel,
        clock::Clock,
    )
    lf = prognostic_step(time_stepping, clock)
    return move_prognostic_grid_variables_back!(vars, time_stepping, model; move = lf == 2)
end

# other leapfrog-like time steppers: always move the grid variables back, ignoring the clock
function move_prognostic_grid_variables_back!(
        vars::Variables,
        time_stepping::AbstractLeapfrog,
        model::AbstractModel,
        ::Clock,
    )
    return move_prognostic_grid_variables_back!(vars, time_stepping, model)
end

"""$(TYPEDSIGNATURES)
Copy the grid prognostic variables from the 2nd (current) to the 1st (previous) step to retain
them as the previous time step. With `move = false` the 1st step is left unchanged."""
function move_prognostic_grid_variables_back!(
        vars::Variables,
        time_stepping::AbstractLeapfrog,
        model::AbstractModel;
        move = true,
    )
    # The atmospheric grid prognostics (vorticity, divergence, temperature, [humidity], pressure/η)
    # live in the `:grid` fuse parent and the velocities (u, v) in the `:uv_dpres_grad_grid` fuse
    # parent. Together these cover exactly `tendency_and_uv_names`, so a single contiguous copy from
    # the current step (2nd) to the previous step (1st) per fuse parent replaces the per-variable loop.
    # For primitive equation models `:uv_dpres_grad_grid` also holds ∇ln(pₛ) (`dpres_dx`, `dpres_dy`),
    # which is copied along but not used from the previous step.
    # Unrolled: the fuse parents differ in type, a loop over them would dispatch dynamically and allocate
    copy_step_back!(parent(vars.fused.grid), move)
    copy_step_back!(parent(vars.fused.uv_dpres_grad_grid), move)
    # tracers, ocean and land grid variables are not part of the atmospheric fuse — copy
    # per-variable, unrolled per name (literal-Symbol getfield; steps bound individually)
    move_grid_tracers_back!(vars, move)
    # the humidity added by the hole filling belongs to the grid humidity of the same step
    haskey(vars.dynamics, :humidity_hole_fill) && copy_step_back!(vars.dynamics.humidity_hole_fill, move)
    # does not have to be done for ocean/land as they don't have spectral variables
    # the grid variables are already in prognostic and the time stepper takes care
    # of moving them back during the update
    return nothing
end

# copy step 2 -> step 1 for one variable (retain current step as the previous one);
# with `move = false` leave the 1st step unchanged. `copyto!` and not broadcasting: broadcasting
# first copies the source when it might alias the destination, and on GPU two steps always might,
# as contiguous views of a GPU array are arrays sharing its allocation (see `Base.mightalias`).
# That copy is the size of a step and allocated on every time step.
@inline function copy_step_back!(var, move::Bool = true)
    if move
        copyto!(get_step(var, 1), get_step(var, 2))
    end
    return nothing
end

# with Reactant `move` is traced (it depends on the clock), so select branch-free
@inline function copy_step_back!(var, move)
    var_old = get_step(var, 1)
    var_new = get_step(var, 2)
    var_old .= ifelse.(move, var_new, var_old)
    return nothing
end

@generated function move_grid_tracers_back!(vars::Variables{Po, G, T}, move = true) where {Po, G, T}
    calls = [
        :(copy_step_back!(getfield(vars.grid.tracers, $(QuoteNode(name))), move))
            for name in _namespace_names(T, :tracers)
    ]
    return Expr(:block, calls..., :(return nothing))
end

# for leapfrog do first semi-implicit corrections then horizontal diffusion
function diffusion_and_implicit!(vars, ::AbstractLeapfrog, ::AbstractImplicit, model)
    implicit_correction!(vars, model)
    horizontal_diffusion!(vars, model)
    return nothing
end

"""$(TYPEDSIGNATURES)
Immutable core struct used to adapt only the time step fields for use in kernels"""
struct LeapfrogCore{NF, MS} <: AbstractLeapfrog
    "[DERIVED] Time step Δt in milliseconds at specified resolution"
    Δt_millisec::MS

    "[DERIVED] Time step Δt [s] at specified resolution"
    Δt::NF
end

Adapt.@adapt_structure LeapfrogCore

"""$(TYPEDSIGNATURES)
Generator function for a Leapfrog struct using `spectral_grid`
for the resolution information."""
function Leapfrog(
        spectral_grid::SpectralGrid;
        Δt_at_T32 = Minute(40),
        adjust_with_output = true,
        robert_filter = 0.1,
        williams_filter = 0.53,
        ocean = EulerForward(spectral_grid; Δt_at_T32, adjust_with_output),
        land = EulerForward(spectral_grid; Δt_at_T32, adjust_with_output),
        noise = nothing,
    )
    (; NF, truncation) = spectral_grid

    # compute time step
    Δt_millisec::Millisecond = get_Δt_millisec(Second(Δt_at_T32), truncation, DEFAULT_RADIUS, adjust_with_output)
    Δt::NF = Δt_millisec.value / 1000

    return Leapfrog(
        Second(Δt_at_T32), adjust_with_output, NF(robert_filter), NF(williams_filter), Δt_millisec, Δt,
        ocean, land, noise,
    )
end

"""$(TYPEDSIGNATURES)
Initialize leapfrogging `L` by recalculating the time step given the output time step
`interval` from `model.output`. Recalculating will slightly adjust the time step to
be a divisor such that an integer number of time steps matches exactly with the output
time step."""
function initialize!(L::Leapfrog, model::AbstractModel)
    calculate_Δt!(L, model)         # common among several time steppers, also sets ocean/land Δt
    initialize!(L.noise, model)     # Wiener noise, if any: seeds its random processes
    return nothing
end

# the noise (if any) defines the variables for its random patterns, see `StochasticLeapfrog`
variables(L::Leapfrog, model::AbstractModel) = variables(L.noise, model)

# ocean and land use the time steppers in the respective fields, `nothing` means leapfrog like the atmosphere
time_stepper(L::Leapfrog, ::Val{:ocean}) = something(L.ocean, L)
time_stepper(L::Leapfrog, ::Val{:land}) = something(L.land, L)

# the first Euler step and the first leapfrog step only advance the clock by Δt/2,
# so non-leapfrog time steppers for ocean and land step Δt/2 there too
time_step_scale(::Leapfrog, ::AbstractTimeStepper, clock::Clock) = ifelse(clock.step_counter <= 1, 2, 1)
time_step_scale(::Leapfrog, ::AbstractLeapfrog, clock::Clock) = 1   # leapfrog does this itself

"""$(TYPEDSIGNATURES) Leapfrog is spun up with 1 Euler forward step that doesn't count for clock + output"""
spin_up_steps(::AbstractLeapfrog) = 1

function time_step!(clock::Clock, time_stepping::Leapfrog)
    Δt = time_stepping.Δt_millisec  # ::Millisecond, integer based
    i = clock.step_counter          # 0-based as the clock is only stepped below
    first_step = i == 0
    second_step = i == 1

    step_scale = ifelse(first_step, 0.5, 1.0)       # first Euler step at Δt/2
    rewind_scale = ifelse(second_step, 0.5, 0.0)    # second step: Leapfrog at Δt, later steps: Leapfrog at 2Δt but clock by Δt
    increase_counter = ifelse(first_step, 0, 1)

    # rotation and orbit time are dilated, so rewind them by their dilated Δt/2
    Δt_rewind = dilate(Δt, rewind_scale)
    clock.time -= Δt_rewind
    clock.rotation_time -= dilate(Δt_rewind, clock.rotation_dilation)
    clock.orbit_time -= dilate(Δt_rewind, clock.orbit_dilation)
    time_step!(clock, dilate(Δt, step_scale); increase_counter)
    return nothing
end

# for any AbstractLeapfrog: inside kernels the Leapfrog is adapted to a LeapfrogCore
default_time_step(L::AbstractLeapfrog) = 2 * L.Δt
function time_step(L::Leapfrog, clock::Clock)
    (; Δt) = L
    return ifelse(
        clock.step_counter == 0, Δt / 2,        # first step Euler with Δt/2
        ifelse(
            clock.step_counter == 1, Δt,        # 2nd step leapfrog with Δt
            default_time_step(L)                # later steps leapfrog with 2Δt
        )
    )
end

# the clock passes Δt/2 on the 1st Euler step and on the 2nd leapfrog step (Δt but rewinds Δt/2),
# then Δt on every later step, see `time_step!(::Clock, ::Leapfrog)`
clock_increment(L::Leapfrog, clock::Clock) = ifelse(clock.step_counter <= 1, L.Δt / 2, L.Δt)

"""$(TYPEDSIGNATURES)
Wiener scaling `1/√Δt` (see `AdditiveWienerNoise`) for a leapfrog step, `Δt` is half its time
step: a leapfrog step of 2Δt advances each of its two interleaved sequences by 2Δt, but the clock
and the physical mode (the mean of the two) by Δt, which then receives the variance `a²Δt` per
step. On the first leapfrog step (of Δt from the initial state) this is Δt/2, consistent with the
clock. The Euler start (Δt/2) gets Δt/4, more noise than for an Euler step, but its midpoint state
is only used for the tendencies of the first leapfrog step and discarded afterwards."""
wiener_scale(::AbstractLeapfrog, Δt) = 1 / sqrt(Δt / 2)

# on 1st Euler step + 2nd Leapfrog step disable filters; with RAW filters afterwards
prognostic_step(::Leapfrog, clock::Clock) = ifelse(clock.step_counter <= 1, 1, 2)

function update_prognostic!(
        var::AbstractArray,
        tendency::AbstractArray,
        clock::Clock,
        time_stepping::Leapfrog,
        implicit::Union{Nothing, AbstractImplicit},
        ::AbstractModel,
        scale::Number = 1,
    )
    Δt = time_step(time_stepping, clock)
    Δt /= scale                                     # scale time step on the fly *1/radius for atmospheric variables
    lf = prognostic_step(time_stepping, clock)      # leapfrog prognostic step index, 1 or 2
    var_old = get_step(var, 1)                      # no tuple (get_steps) here: a tuple of step views
    var_new = get_step(var, 2)                      # breaks Enzyme's type analysis on Julia >= 1.11
    var_tend = get_tendency_step(tendency, time_stepping, time_stepping)

    # lf selects var_old (t) or var_new (t+dt) inside the kernel to dis/enable the Williams filter
    # (not as a view here as lf depends on the clock, which is traced with Reactant)
    @boundscheck size(var_old) == size(var_new) == size(var_tend) || throw(BoundsError())

    (; robert_filter, williams_filter) = time_stepping          # coefficients for filters

    # LEAP FROG time step with or without Robert+Williams filter
    # Robert time filter to compress computational mode, Williams filter for 3rd order accuracy
    # see Williams (2009), Eq. 7-9
    # for lf == 1 (time steps 1 or 2) no filters applied (w1=w2=0)
    # for lf == 2 (later steps) Robert+Williams filter is applied
    w1 = (lf - 1) * robert_filter * williams_filter / 2         # = ν*α/2 in Williams (2009, Eq. 8)
    w2 = (lf - 1) * robert_filter * (1 - williams_filter) / 2   # = ν(1-α)/2 in Williams (2009, Eq. 9)

    launch!(
        architecture(var_tend), SpectralWorkOrder, size(var_tend), leapfrog_kernel!,
        var_old, var_new, lf, var_tend, Δt, w1, w2
    )
    return nothing
end

@kernel inbounds = true function leapfrog_kernel!(var_old, var_new, lf, tendency, Δt, w1, w2)
    lmk = @index(Global, Linear)    # every harmonic lm, every vertical layer k
    old = var_old[lmk]
    var_lf = ifelse(lf == 1, old, var_new[lmk])     # on either t or t+dt, read before writing
    new = old + Δt * tendency[lmk]
    update = old - 2var_lf + new
    var_old[lmk] = var_lf + w1 * update
    var_new[lmk] = new - w2 * update
end
