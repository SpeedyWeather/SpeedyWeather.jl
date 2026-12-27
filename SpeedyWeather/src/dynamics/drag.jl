abstract type AbstractDrag <: AbstractModelComponent end

# function barrier for all drags to unpack model.drag
function drag!(
        vars::Variables,
        model::AbstractModel,
    )
    return drag!(vars, model.drag, model)
end

# NO DRAG
drag!(vars, drag::Nothing, args...) = nothing

export LinearDrag

"""Linear boundary layer drag following Held and Suarez, 1996 BAMS
$(TYPEDFIELDS)"""
@parameterized @kwdef struct LinearDrag{NF, VectorType} <: AbstractDrag
    "[OPTION] Sigma coordinate below which linear drag is applied"
    @param σb::NF = 0.7 (bounds = 0 .. 1,)

    "[OPTION] Time scale for linear drag coefficient at σ=1 (=1/kf in HS96)"
    time_scale::Second = Day(1)

    "[DERIVED] Precomputed drag coefficients for each layer"
    drag_coefs::VectorType
end

"""
$(TYPEDSIGNATURES)
Generator function using `nlayers` from `SG::SpectralGrid`"""
LinearDrag(SG::SpectralGrid; kwargs...) = LinearDrag{SG.NF, SG.VectorType}(drag_coefs = zeros(SG.NF, SG.nlayers); kwargs...)

"""
$(TYPEDSIGNATURES)
Precomputes the drag coefficients for the `LinearDrag` scheme."""
function initialize!(drag::LinearDrag, model::PrimitiveEquation)

    (; σb, time_scale, drag_coefs) = drag
    (; nlayers) = model.geometry
    coord = model.geometry.vertical_coordinates
    kf = 1 / Second(time_scale).value

    # drag only below σb, lin increasing to kf at σ=1
    σ = Array(coord.σ_full)[1:nlayers]      # on the CPU: no scalar indexing of a GPU array
    copyto!(drag_coefs, @. kf * max(0, (σ - σb) / (1 - σb)))
    return nothing
end

"""
$(TYPEDSIGNATURES)
Compute tendency for boundary layer drag of a `column` and add to its tendencies fields"""
function drag!(
        vars::Variables,
        drag::LinearDrag,
        model::AbstractModel,
    )
    u = get_prognostic_step(vars.grid.u, model.time_stepping, drag)
    v = get_prognostic_step(vars.grid.v, model.time_stepping, drag)
    Fu = get_tendency_step(vars.tendencies.grid.u, model.time_stepping, drag)
    Fv = get_tendency_step(vars.tendencies.grid.v, model.time_stepping, drag)

    @. Fu -= drag.drag_coefs' .* u
    @. Fv -= drag.drag_coefs' .* v

    return nothing
end

export QuadraticDrag
@parameterized @kwdef struct QuadraticDrag{NF} <: AbstractDrag
    "[OPTION] drag coefficient [1]"
    @param drag::NF = 1.0e-5 (bounds = Nonnegative,)
end

QuadraticDrag(SG::SpectralGrid; kwargs...) = QuadraticDrag{SG.NF}(; kwargs...)

initialize!(::QuadraticDrag, ::AbstractModel) = nothing

"""
$(TYPEDSIGNATURES)
Quadratic drag for the momentum equations.

    F = -c_D/H*|(u, v)|*(u, v)

with `c_D` the non-dimensional drag coefficient as defined in `drag::QuadraticDrag`.
`c_D` and layer thickness `H` are precomputed in `initialize!(::QuadraticDrag, ::AbstractModel)`
and scaled by the radius as are the momentum equations."""
function drag!(
        vars::Variables,
        scheme::QuadraticDrag,
        model::AbstractModel,
    )
    u = get_prognostic_step(vars.grid.u, model.time_stepping, scheme)
    v = get_prognostic_step(vars.grid.v, model.time_stepping, scheme)
    k = size(u, 2)            # drag only on surface layer

    Fu = get_tendency_step(vars.tendencies.grid.u, model.time_stepping, scheme)
    Fv = get_tendency_step(vars.tendencies.grid.v, model.time_stepping, scheme)

    # total drag coefficient
    c = scheme.drag / model.atmosphere.layer_thickness

    launch!(
        architecture(Fu), LinearWorkOrder, (size(Fu, 1),), quadratic_drag_kernel!,
        Fu, Fv, u, v, c, k
    )
    return nothing
end

@kernel inbounds = true function quadratic_drag_kernel!(
        Fu, Fv, u, v, c, k
    )
    ij = @index(Global, Linear)

    # Calculate speed at surface layer k
    speed = sqrt(u[ij, k]^2 + v[ij, k]^2)

    # Apply quadratic drag, -= as the tendencies already contain forcing
    Fu[ij, k] -= c * speed * u[ij, k]
    Fv[ij, k] -= c * speed * v[ij, k]
end

export SpeedLimitDrag

"""Drag on the horizontal wind above a speed limit, quadratic in the excess speed and
antiparallel to the flow, see `drag!(::Variables, ::SpeedLimitDrag, ::AbstractModel)`.
$(TYPEDFIELDS)"""
@parameterized @kwdef struct SpeedLimitDrag{NF, FI <: AbstractRelaxationIntegration} <: AbstractDrag
    "[OPTION] drag coefficient [1/m]"
    @param drag::NF = 1.0e-4 (bounds = Nonnegative,)

    "[OPTION] Speed limit above which drag kicks in [m/s]"
    @param speed_limit::NF = 80 (bounds = Nonnegative,)

    "[OPTION] Time integration, damping the drag for large `Δt*drag*excess`. `ImplicitRelaxation()` is exact for this drag"
    time_integration::FI = ImplicitRelaxation()
end

SpeedLimitDrag(SG::SpectralGrid; time_integration = ImplicitRelaxation(), kwargs...) =
    SpeedLimitDrag{SG.NF, typeof(time_integration)}(; time_integration, kwargs...)
initialize!(::SpeedLimitDrag, ::AbstractModel) = nothing

"""
$(TYPEDSIGNATURES)
Speed limit drag for the momentum equations.

    (Fu, Fv) = -c*max(0, |(u, v)| - speed_limit)^2 * (u, v)/|(u, v)| * φ(z)

with `c` the drag coefficient [1/m] (`drag`), kicking in only above a certain speed limit.
The drag is quadratic in the excess speed above the limit and antiparallel to the flow,
so it only decelerates and never rotates it. Without other tendencies the excess speed
`e` decays as `de/dt = -c*e^2`, a relaxation of the speed towards the speed limit on the
time scale `τ = 1/(c*e)`. As for the surface fluxes, the explicit drag is multiplied by a
damping factor `φ(z)` of `scheme.time_integration` with `z = Δt/τ = Δt*c*e` and `Δt`
the time step (2Δt for leapfrog), so that the drag does not decelerate the wind beyond
the speed limit for large `c`, `e` or `Δt`. With `ImplicitRelaxation()`, `φ = 1/(1 + z)`, this
is the exact solution `e(Δt) = e/(1 + c*e*Δt)` of the quadratic drag. With leapfrog the
drag is evaluated at the previous time step as the other drags, a forward step over 2Δt
for which φ is derived."""
function drag!(
        vars::Variables,
        scheme::SpeedLimitDrag,
        model::AbstractModel,
    )
    u = get_prognostic_step(vars.grid.u, model.time_stepping, scheme)
    v = get_prognostic_step(vars.grid.v, model.time_stepping, scheme)

    Fu = get_tendency_step(vars.tendencies.grid.u, model.time_stepping, scheme)
    Fv = get_tendency_step(vars.tendencies.grid.v, model.time_stepping, scheme)

    (; drag, speed_limit, time_integration) = scheme
    Δt = default_time_step(model.time_stepping)     # 2Δt for leapfrog

    launch!(
        architecture(Fu), RingGridWorkOrder, size(Fu), speed_limit_drag_kernel!,
        Fu, Fv, u, v, drag, speed_limit, time_integration, Δt
    )
    return nothing
end

@kernel inbounds = true function speed_limit_drag_kernel!(
        Fu, Fv, u, v, c, speed_limit, time_integration, Δt
    )
    ij, k = @index(Global, NTuple)

    uij = u[ij, k]
    vij = v[ij, k]
    speed = sqrt(uij^2 + vij^2)
    excess = max(0, speed - speed_limit)    # zero below the limit

    # damping factor for the relaxation of the excess speed towards zero on the time scale 1/(c*excess)
    damping = relaxation(time_integration, Δt * c * excess)

    # -c*excess^2 * (u, v)/speed, i.e. antiparallel to the flow. Scaling the unit vector
    # (u, v)/speed rather than (sign(u), sign(v)) keeps the drag opposite to the velocity;
    # the latter points along the quadrant diagonal and is √2 too large for a 45° flow.
    # The numerator is zero for excess = 0, so only the denominator is guarded (against zero wind)
    scale = c * excess^2 * damping / ifelse(excess > 0, speed, one(speed))

    # -= as the tendencies already contain forcing
    Fu[ij, k] -= scale * uij
    Fv[ij, k] -= scale * vij
end

export SpongeDrag

"""Rayleigh sponge layer at the model top damping the horizontal wind towards zero,
optionally combined with another drag (by default `SpeedLimitDrag`, the default drag
of the primitive equation models) as the model has only one drag component.
The damping rate increases from zero at `σ_sponge` to `1/time_scale` at the model top `σ = 0`
with a sin² ramp in σ, see `initialize!(::SpongeDrag, ::PrimitiveEquation)`. The sponge absorbs
vertically propagating waves before they reflect off the model lid and damps spurious
jets in the uppermost layers that otherwise can grow in long or high-resolution simulations.
$(TYPEDFIELDS)"""
@parameterized @kwdef struct SpongeDrag{NF, VectorType, D, FI <: AbstractRelaxationIntegration} <: AbstractDrag
    "[OPTION] Sigma level above which (σ < σ_sponge) the sponge acts [1]"
    @param σ_sponge::NF = 0.05 (bounds = 0 .. 1,)

    "[OPTION] Damping time scale at the model top σ = 0"
    time_scale::Second = Hour(6)

    "[OPTION] Time integration of the damping. `ImplicitRelaxation()` is unconditionally stable"
    time_integration::FI = ImplicitRelaxation()

    "[OPTION] Drag applied in addition to the sponge, e.g. `SpeedLimitDrag`, or `nothing`"
    @component drag::D

    "[DERIVED] Damping rate [1/s] per layer"
    drag_coefs::VectorType
end

"""
$(TYPEDSIGNATURES)
Generator function using `nlayers` from `SG::SpectralGrid`, combined with `drag`
(default `SpeedLimitDrag`, `nothing` for the sponge only)."""
function SpongeDrag(
        SG::SpectralGrid;
        drag = SpeedLimitDrag(SG),
        time_integration = ImplicitRelaxation(),
        kwargs...
    )
    drag_coefs = zeros(SG.NF, SG.nlayers)
    return SpongeDrag{SG.NF, SG.VectorType, typeof(drag), typeof(time_integration)}(;
        drag, time_integration, drag_coefs, kwargs...
    )
end

"""
$(TYPEDSIGNATURES)
Precomputes the damping rates `r = sin²(π/2 * (σ_sponge - σ)/σ_sponge)/time_scale` for
layers with σ < σ_sponge (zero below) of the `SpongeDrag` and initializes the additional drag."""
function initialize!(drag::SpongeDrag, model::PrimitiveEquation)
    initialize!(drag.drag, model)
    (; σ_sponge, time_scale, drag_coefs) = drag
    (; nlayers) = model.geometry
    coord = model.geometry.vertical_coordinates
    r = 1 / Second(time_scale).value
    σ = Array(coord.σ_full)[1:nlayers]      # on the CPU: no scalar indexing of a GPU array
    copyto!(drag_coefs, r .* sinpi.(max.(0, (σ_sponge .- σ) ./ σ_sponge) ./ 2) .^ 2)
    return nothing
end

"""
$(TYPEDSIGNATURES)
Sponge drag `(Fu, Fv) = -r*φ(Δt*r)*(u, v)` with damping rate `r` per layer and the factor `φ`
of `drag.time_integration` (`φ = 1/(1 + Δt*r)` for `ImplicitRelaxation`) with `Δt` the time step
(2Δt for leapfrog, the drag being evaluated at the previous time step), plus the additional drag."""
function drag!(
        vars::Variables,
        drag::SpongeDrag,
        model::AbstractModel,
    )
    drag!(vars, drag.drag, model)

    u = get_prognostic_step(vars.grid.u, model.time_stepping, drag)
    v = get_prognostic_step(vars.grid.v, model.time_stepping, drag)
    Fu = get_tendency_step(vars.tendencies.grid.u, model.time_stepping, drag)
    Fv = get_tendency_step(vars.tendencies.grid.v, model.time_stepping, drag)

    Δt = default_time_step(model.time_stepping)     # 2Δt for leapfrog
    launch!(
        architecture(Fu), RingGridWorkOrder, size(Fu), sponge_drag_kernel!,
        Fu, Fv, u, v, drag.drag_coefs, drag.time_integration, Δt
    )
    return nothing
end

@kernel inbounds = true function sponge_drag_kernel!(
        Fu, Fv, u, v, drag_coefs, time_integration, Δt
    )
    ij, k = @index(Global, NTuple)
    r = drag_coefs[k]
    r_eff = r * relaxation(time_integration, Δt * r)

    # -= as the tendencies already contain forcing
    Fu[ij, k] -= r_eff * u[ij, k]
    Fv[ij, k] -= r_eff * v[ij, k]
end

export LinearVorticityDrag
@parameterized @kwdef struct LinearVorticityDrag{NF} <: AbstractDrag
    "[OPTION] drag coefficient [1/s]"
    @param c::NF = 1.0e-7 (bounds = Nonnegative,)
end

LinearVorticityDrag(SG::SpectralGrid; kwargs...) = LinearVorticityDrag{SG.NF}(; kwargs...)
initialize!(::LinearVorticityDrag, ::AbstractModel) = nothing

"""$(TYPEDSIGNATURES)
Linear drag for the vorticity equations of the form F = -cξ
with c drag coefficient [1/s]."""
function drag!(
        vars::Variables,
        drag::LinearVorticityDrag,
        model::AbstractModel,
    )
    vor_tend = get_tendency_step(vars.tendencies.vorticity, model.time_stepping, drag)
    vor = get_prognostic_step(vars.prognostic.vorticity, model.time_stepping, drag)
    vor_tend .-= drag.c * vor
    return nothing
end

export JetDrag
@parameterized @kwdef struct JetDrag{NF, SpectralVariable2D} <: SpeedyWeather.AbstractDrag
    "[OPTION] Relaxation time scale τ"
    time_scale::Second = Day(6)

    "[OPTION] Jet strength [m/s]"
    @param u₀::NF = 20

    "[OPTION] latitude of Gaussian jet [˚N]"
    @param latitude::NF = 30 (bounds = -90 .. 90,)

    "[OPTION] Width of Gaussian jet [˚]"
    @param width::NF = 6 (bounds = Positive,)

    # TO BE INITIALISED
    "Relaxation back to reference vorticity"
    ζ₀::SpectralVariable2D
end

function JetDrag(SG::SpectralGrid; kwargs...)
    ζ₀ = zeros(Complex{SG.NF}, SG.spectrum)
    return JetDrag{SG.NF, SG.SpectralVariable2D}(; ζ₀, kwargs...)
end

function initialize!(drag::JetDrag, model::AbstractModel)
    (; spectral_grid, geometry) = model
    (; grid, NF) = spectral_grid
    u = zeros(NF, grid)

    lat = geometry.latds

    for ij in eachindex(u)
        u[ij] = drag.u₀ * exp(-(lat[ij] - drag.latitude)^2 / (2 * drag.width^2))
    end

    û = transform(u, model.spectral_transform)
    v̂ = zero(û)
    curl!(drag.ζ₀, û, v̂, model.spectral_transform)
    return nothing
end

function drag!(
        vars::Variables,
        drag::JetDrag,
        model::AbstractModel,
    )
    vor = get_prognostic_step(vars.prognostic.vorticity, model.time_stepping, drag)
    vor_tend = get_tendency_step(vars.tendencies.vorticity, model.time_stepping, drag)
    (; ζ₀) = drag

    # drag coefficient r as inverse time scale [1/s]
    r = inv(drag.time_scale.value)
    k = size(vor, 2)   # drag only on surface layer

    # GPU kernel launch
    arch = architecture(vars.grid.u)
    launch!(
        arch, LinearWorkOrder, (size(vor_tend, 1),), jet_drag_kernel!,
        vor_tend, vor, ζ₀, r, k
    )
    return nothing
end

@kernel inbounds = true function jet_drag_kernel!(
        vor_tend, vor, ζ₀, r, k
    )
    lm = @index(Global, Linear)
    vor_tend[lm, k] -= r * (vor[lm, k] - ζ₀[lm])
end
