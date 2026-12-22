abstract type AbstractOceanHeatTransport <: AbstractModelComponent end

export NoOceanHeatTransport, OceanHeatDiffusion

"""No horizontal heat transport in the slab ocean mixed layer. The
sea surface temperature tendency of [`SlabOcean`](@ref) then only consists of the surface fluxes."""
struct NoOceanHeatTransport <: AbstractOceanHeatTransport end
NoOceanHeatTransport(::SpectralGrid) = NoOceanHeatTransport()

variables(::NoOceanHeatTransport, ::AbstractModel) = ()
initialize!(::NoOceanHeatTransport, ::AbstractOcean, ::AbstractModel) = nothing
heat_transport!(dsst, vars, ::NoOceanHeatTransport, ocean, model) = nothing
heat_transport_changed!(::NoOceanHeatTransport, ::AbstractOcean, ::AbstractModel) = nothing

"""Horizontal diffusion of the mixed-layer temperature of a [`SlabOcean`](@ref), a simple
parameterization of ocean heat transport by eddies and currents. Conservative finite-volume
discretization on ring grids, precomputed at `initialize!` with `RingGrids.diffusion_stencil` and the ocean fraction
`1 - land_fraction` as weight. Heat (not temperature) is conserved,
there is no flux through coastlines (every face is weighted by the smaller ocean fraction
of its two cells). The transport continues under sea ice: with [`ThermodynamicSeaIce`](@ref) heat converging under
the ice warms the mixed layer above freezing, which melts the ice from below, and heat diverging freezes new ice at the
freezing temperature. The latent heat is taken from or given to the mixed layer, so heat is conserved there too.

The control volumes are ring-boxes, not the `get_vertices` cells: each grid point owns its longitude interval within its
ring and the latitudes between two edges that follow the quadrature weights, so that the cell areas equal
`RingGrids.get_solid_angles` (conservation holds in the same integral the model's global means use). On reduced grids a cell borders up to 3 cells of the
next ring, so the shared face is split into segments at all cell edges of both rings. The flux across a segment uses the
temperature of each ring linearly interpolated in longitude to the segment's midpoint, then differenced across the rings
(up to 2 cells per side per segment). It is not a two-point flux between cell centres, which does not converge on
octahedral and HEALPix grids as the line between the centres is not normal to the face. The interpolated flux converges at
about second order for smooth fields (see `RingGrids.diffusion_stencil`). Limitation: on the HEALPix and OctaHEALPix grids zonal
wavenumber 1 has an error of about 26%, concentrated in the two rings next to each pole (4 or 8 points per ring).
To be used like

    ocean = SlabOcean(spectral_grid, heat_transport = OceanHeatDiffusion(spectral_grid))

The transport is set by the depth-integrated diffusivity `diffusivity_depth` [m³/s], the flux is
`density * specific_heat_capacity * diffusivity_depth * ∇T`, so the transport does not depend on the mixed-layer
depth `H` and the diffusivity is `D = diffusivity_depth / H`. The default 1.25e6 m³/s is Codron's (2012, Clim. Dyn.,
doi:10.1007/s00382-011-1031-3) 25000 m²/s for a 50 m layer. Alternatively set `diffusivity` [m²/s] directly, independent
of the depth. Both are independent of the planet's radius.

The diffusivity can be lower (or higher) in the southern than in the northern hemisphere: `southern_ratio` is the southern
relative to the northern diffusivity, which is then the one set with `diffusivity_depth` or `diffusivity`. The diffusivity
is constant poleward of `transition_latitude` in both hemispheres and linear in the sine of latitude between. On Earth, the
Atlantic carries heat into the Arctic while the circumpolar current shields Antarctica, which a uniform diffusivity can't
represent. The default ratio of 1 is a uniform diffusivity, as it should be for planets with other continents or none. The
default [`SlabOcean`](@ref) sets a higher `diffusivity_depth` and a `southern_ratio` for Earth.

The stencil is built from the land-sea mask at `initialize!`
and rebuilt by `set!(model; land_sea_mask)` and `set!(model; Δt)`.
Any grid with iso-latitude rings and equidistant longitudes per ring is supported, rings at the poles are not.
The stencil is built on the CPU and then moved to the architecture of the model in its number format, so
the component works on GPUs too (`SlabOcean(spectral_grid, heat_transport = OceanHeatDiffusion(spectral_grid))` with a
GPU `spectral_grid`).
The scheme is explicit in time, so at `initialize!` the number of substeps per ocean time step is chosen such that
the stability number is below 0.5. With one substep a single kernel adds the tendency to the sea surface temperature
tendency, with several substeps each one is a kernel launch as it needs the neighbours' values of the previous one.
Fields and options are $(TYPEDFIELDS)"""
@kwdef mutable struct OceanHeatDiffusion{NF, MatrixInt, MatrixNF, VectorNF} <: AbstractOceanHeatTransport
    "[OPTION] Depth-integrated diffusivity, diffusivity times mixed-layer depth [m³/s]"
    diffusivity_depth::NF = 1.25e6

    "[OPTION] Diffusivity [m²/s], overrides `diffusivity_depth` if not `NaN`"
    diffusivity::NF = NaN

    "[OPTION] Diffusivity in the southern relative to the northern hemisphere, 1 for a uniform diffusivity"
    southern_ratio::NF = 1

    "[OPTION] Latitude [˚] poleward of which the diffusivity is constant in each hemisphere, if `southern_ratio` is not 1"
    transition_latitude::NF = 30

    "[OPTION] Largest stability number (stable below 1) allowed per substep"
    max_stability::NF = 0.5

    "[DERIVED] Diffusivity used [m²/s], in the northern hemisphere if `southern_ratio` is not 1"
    diffusivity_used::NF = NaN

    "[DERIVED] Number of explicit substeps per ocean time step"
    substeps::Int = 1

    "[DERIVED] Stencil: linear indices of the grid points each grid point's tendency depends on, padded with itself"
    columns::MatrixInt = zeros(Int, 0, 0)

    "[DERIVED] Stencil: weights for `columns` [1/s], zero for padding, rows sum to zero"
    weights::MatrixNF = zeros(NF, 0, 0)

    "[DERIVED] Area of every grid cell [m²]"
    area::VectorNF = zeros(NF, 0)

    "[DERIVED] Largest sum of absolute stencil weights [1/s], bounds the largest eigenvalue"
    max_rate::NF = 0
end

"""$(TYPEDSIGNATURES) Generator using the number format, array type and architecture of `spectral_grid`: the stencil
arrays are allocated on that architecture (empty until `initialize!`) and `initialize!` fills them there in that number format."""
function OceanHeatDiffusion(SG::SpectralGrid; kwargs...)
    (; NF, architecture) = SG
    columns = on_architecture(architecture, zeros(Int, 0, 0))
    weights = on_architecture(architecture, zeros(NF, 0, 0))
    area = on_architecture(architecture, zeros(NF, 0))
    return OceanHeatDiffusion{NF, typeof(columns), typeof(weights), typeof(area)}(;
        columns, weights, area, kwargs...
    )
end

# work arrays for the temperature increment of the explicit substeps
variables(::OceanHeatDiffusion, ::AbstractModel) = (
    ScratchVariable(:heat_transport_increment, Grid2D(), namespace = :ocean, desc = "Temperature increment of ocean heat transport", units = "K"),
    ScratchVariable(:heat_transport_increment_next, Grid2D(), namespace = :ocean, desc = "Temperature increment of ocean heat transport", units = "K"),
)

"""$(TYPEDSIGNATURES) Diffusivity [m²/s] of `heat_transport` at latitude `latd` [˚]: `diffusivity_used` in the north,
`southern_ratio` times that in the south, linear in the sine of latitude between -`transition_latitude` and `transition_latitude`."""
function diffusivity_at_latitude(heat_transport::OceanHeatDiffusion, latd)
    diffusivity_north = Float64(heat_transport.diffusivity_used)        # Float64 as the stencil is built with it
    southern_ratio = Float64(heat_transport.southern_ratio)
    northern_fraction = clamp((1 + sind(latd) / sind(Float64(heat_transport.transition_latitude))) / 2, 0, 1)
    return diffusivity_north * (southern_ratio + (1 - southern_ratio) * northern_fraction)
end

function initialize!(heat_transport::OceanHeatDiffusion{NF}, ocean::AbstractOcean, model::AbstractModel) where {NF}
    (; diffusivity, diffusivity_depth, southern_ratio, transition_latitude) = heat_transport
    southern_ratio >= 0 || throw(ArgumentError("southern_ratio of OceanHeatDiffusion has to be ≥ 0, got $southern_ratio"))
    0 < transition_latitude <= 90 ||
        throw(ArgumentError("transition_latitude of OceanHeatDiffusion has to be in (0˚, 90˚], got $transition_latitude"))
    diffusivity_used = isnan(diffusivity) ? diffusivity_depth / ocean.mixed_layer_depth : diffusivity
    heat_transport.diffusivity_used = diffusivity_used

    # the stencil is built on the CPU (Float64) and then moved to the architecture of the model in its number format
    arch = architecture(model.land_sea_mask.land_fraction)
    ocean_fraction = 1 .- Array(model.land_sea_mask.land_fraction.data)
    stencil_diffusivity = southern_ratio == 1 ? Float64(diffusivity_used) : latd -> diffusivity_at_latitude(heat_transport, latd)
    columns, weights, area = RingGrids.diffusion_stencil(
        model.spectral_grid.grid;
        weight = ocean_fraction, diffusivity = stencil_diffusivity, radius = Float64(model.geometry.radius[])
    )

    heat_transport.max_rate = NF(maximum(sum(abs, weights, dims = 2)))
    heat_transport.columns = on_architecture(arch, columns)
    heat_transport.weights = on_architecture(arch, NF.(weights))
    heat_transport.area = on_architecture(arch, NF.(area))

    # explicit Euler is stable if Δt * (largest eigenvalue magnitude) < 2, which max_rate (Gershgorin) bounds,
    # substep such that the stability number is below max_stability, fixed here so that it is a constant later,
    # using the time step of the ocean, which can differ from the atmosphere's (e.g. 2Δt when leapfrogging)
    Δt_ocean = default_time_step(time_stepper(model.time_stepping, :ocean))
    number = stability_number(heat_transport, Δt_ocean)
    heat_transport.substeps = max(1, ceil(Int, number / heat_transport.max_stability))
    return nothing
end

# rebuild the stencil if it has been built already, called by set!(model; land_sea_mask, Δt)
function heat_transport_changed!(heat_transport::OceanHeatDiffusion, ocean::AbstractOcean, model::AbstractModel)
    size(heat_transport.columns, 1) > 0 && initialize!(heat_transport, ocean, model)
    return nothing
end

"""$(TYPEDSIGNATURES) Stability number of the explicit time stepping of `heat_transport` with time step `Δt` [s],
stable if below 1, before substepping. The Gershgorin bound `max_rate` is close to the largest eigenvalue of the stencil,
so this estimate is nearly tight."""
stability_number(heat_transport::OceanHeatDiffusion, Δt) = Δt * heat_transport.max_rate / 2

function heat_transport!(dsst, vars, heat_transport::OceanHeatDiffusion, ocean, model)
    sst = get_prognostic_step(vars.prognostic.ocean.sea_surface_temperature, time_stepper(model.time_stepping, :ocean), ocean)
    (; land_fraction) = model.land_sea_mask
    (; columns, weights, substeps) = heat_transport
    @boundscheck size(columns, 1) == length(dsst) || throw(BoundsError(columns, length(dsst)))   # initialize! called?
    NF = eltype(weights)
    Δt = NF(time_step(model.time_stepping, :ocean, vars.prognostic.clock))   # NF, not Float64, as kernel argument for GPUs
    arch = architecture(dsst)

    if substeps == 1    # one kernel, adds the tendency directly
        launch!(
            arch, LinearWorkOrder, size(dsst), ocean_heat_diffusion_tendency_kernel!,
            dsst, sst, land_fraction, columns, weights
        )
        return nothing
    end

    # explicit substeps of the temperature increment, kept as increment to avoid cancellation of
    # the (small) increment against the temperature itself in low precision. Every substep needs the
    # neighbours' increments of the previous one, so each is its own kernel launch
    Δt_substep = Δt / substeps
    increment = vars.scratch.ocean.heat_transport_increment
    increment_next = vars.scratch.ocean.heat_transport_increment_next
    increment .= 0
    for _ in 1:substeps
        launch!(
            arch, LinearWorkOrder, size(dsst), ocean_heat_diffusion_kernel!,
            increment_next, increment, sst, land_fraction, columns, weights, Δt_substep
        )
        increment, increment_next = increment_next, increment
    end
    launch!(arch, LinearWorkOrder, size(dsst), ocean_heat_tendency_kernel!, dsst, increment, land_fraction, inv(Δt))
    return nothing
end

# one explicit Euler step of the diffusion of sst, written to the tendency directly (single substep)
@kernel inbounds = true function ocean_heat_diffusion_tendency_kernel!(dsst, sst, land_fraction, columns, weights)
    ij = @index(Global, Linear)         # every grid point ij
    if land_fraction[ij] < 1            # at least partially ocean
        tendency = zero(eltype(dsst))
        for m in axes(weights, 2)
            column = columns[ij, m]
            tendency += weights[ij, m] * sst[column]
        end
        dsst[ij] += tendency
    end
end

@kernel inbounds = true function ocean_heat_diffusion_kernel!(increment_next, increment, sst, land_fraction, columns, weights, Δt)
    ij = @index(Global, Linear)         # every grid point ij
    if land_fraction[ij] < 1            # at least partially ocean
        tendency = zero(eltype(increment))
        for m in axes(weights, 2)
            column = columns[ij, m]
            tendency += weights[ij, m] * (sst[column] + increment[column])
        end
        increment_next[ij] = increment[ij] + Δt * tendency
    end
end

@kernel inbounds = true function ocean_heat_tendency_kernel!(dsst, increment, land_fraction, Δt⁻¹)
    ij = @index(Global, Linear)
    if land_fraction[ij] < 1
        dsst[ij] += Δt⁻¹ * increment[ij]
    end
end
