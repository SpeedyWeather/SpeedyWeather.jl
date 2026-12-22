"""$(TYPEDSIGNATURES)
Precompute a conservative finite-volume stencil of horizontal diffusion on a ring `grid`, for a planet of `radius` [m]
and a `diffusivity` [m²/s] (defaults: unit sphere, unit diffusivity). Returns `columns`, `weights` (both `npoints × n`,
the tendency of a field `T` is `dT[i] = sum_m weights[i, m] * T[columns[i, m]]`, padded with the point itself and weight
zero) and the cell `area` [m²] (computed on a sphere of that `radius`).

The optional `weight` is the fraction in [0, 1] of every grid cell that takes part (a `Field`, or any array with one
element per grid point; default: all cells fully). A face between two cells is weighted by the smaller of their fractions,
so that no flux goes through a face of a cell with fraction zero, and `dT` is a diffusion of the quantity `weight * T`
per area. Rows of `weights` sum to zero (a uniform field stays uniform) and
`sum(area .* weight .* dT) = 0` (conservative) for any `T`. For cells with weight zero all weights are zero, and such cells
do not enter the stencil of any other cell.

The `diffusivity` can also be a function of latitude [˚] that returns the diffusivity [m²/s], for `∇⋅(diffusivity * ∇T)`. It is
evaluated at the latitude of the ring for faces within a ring and at the latitude of the shared edge for faces between rings.
It scales the flux through a face, so the diffusion stays conservative and a uniform field uniform for any function.

The control volumes are "ring-boxes": every grid point owns the longitudes `λ ± Δλ/2` of its ring between two latitude
edges, which follow the quadrature weights: starting at `sin(φ) = 1` at the north pole, `sin(φ_edge)` decreases by the solid
angle of the ring over `2π` per ring (`±π/2` for the first and last edge). The `area` of every cell therefore equals
`radius^2 * get_solid_angles(grid)`, so conservation holds in the same integral that the model's global means use (and the
cells of the HEALPix grids have equal area). An `ArgumentError` is thrown if these edges would not lie strictly between the
rings. These boxes tile the sphere on every ring grid, they are not the cells of `get_vertices`. Faces between rings do not conform, a cell borders 1 to 3 cells of the next
ring. The shared face is split into segments at all cell edges of both rings, so every segment lies within one cell per side.
The flux across a segment is `diffusivity * (T_south - T_north) / Δφ` per unit length, where both `T`s are the values of
their ring linearly interpolated in longitude to the midpoint of the segment (a combination of 2 cells per side), and `Δφ` is
the latitude difference of the two rings. The flux is credited to the cell that contains the segment on either side. A
two-point flux between the cell centres is not used: on reduced grids (octahedral, HEALPix) the line between the centres is not
normal to the segment, and the two-point flux does not converge with resolution (for the octahedral grid and the harmonic of
degree 3 the error grows from 9% to 25% for `nlat_half` = 12 to 96), whereas the interpolated flux converges at about second
order for this harmonic (3.0%, 1.4%, 0.68%, 0.34% at `nlat_half` = 12, 24, 48, 96). As the latitude edges are not half way
between the rings, the flux between two rings is centred only to first order in latitude: the zonally symmetric harmonic of
degree 2 converges at first order (0.94%, 0.39%, 0.18%, 0.09%). The limitation is zonal wavenumber 1 on the HEALPix and
OctaHEALPix grids, with an error of about 26% concentrated in the two rings next to each pole, which have only 4 or 8
points.

Any grid with iso-latitude rings and equidistant longitudes per ring is supported, grids with rings at the poles throw an
`ArgumentError`. The stencil is built on the CPU, use `on_architecture` to move the results to another device."""
function diffusion_stencil(grid::AbstractGrid; weight = nothing, diffusivity = 1, radius::Real = 1)
    Grid = nonparametric_type(typeof(grid))
    nlat_half = grid.nlat_half
    nlat = get_nlat(Grid, nlat_half)
    rings = eachring(Grid, nlat_half)
    npoints = last(rings[end])
    londs, latds = get_londlatds(Grid, nlat_half)
    lats = [deg2rad(latds[first(ring)]) for ring in rings]          # latitude per ring
    all(abs.(lats) .< π / 2 - 1.0e-9) || throw(ArgumentError("diffusion_stencil does not support grids with rings at the poles"))
    nlons = [length(ring) for ring in rings]
    lon0 = [deg2rad(londs[first(ring)]) for ring in rings]          # longitude of 1st point per ring

    # latitude edges of the ring-boxes from the solid angles: sin(φ_edge) decreases by (solid angle of the ring) / 2π per ring
    # from 1 at the north pole, so that the area of every cell equals get_solid_angles (times radius²)
    ring_solid_angle = get_solid_angles(Grid, nlat_half) .* nlons
    sin_edges = 1 .- [0; cumsum(ring_solid_angle)] ./ 2π
    abs(sin_edges[end] + 1) < 1.0e-8 || throw(ArgumentError("solid angles of $Grid do not sum to 4π"))
    sin_edges[end] = -1                                             # no gap at the south pole from round-off
    lat_edges = asin.(clamp.(sin_edges, -1, 1))
    all(diff(lat_edges) .< 0) && all(lat_edges[1:(end - 1)] .> lats .> lat_edges[2:end]) ||
        throw(ArgumentError("latitude edges from the solid angles of $Grid do not interlace with its rings"))

    fraction = weight_fraction(weight, npoints)                    # fraction of each cell taking part
    rates = [Dict{Int, Float64}() for _ in 1:npoints]                # rates[a][b]: coefficient of T_b in dQ_a/dt, in unit-sphere
    area = zeros(npoints)

    # a number scales all weights at the end, a function of latitude [˚] scales the flux through every face
    uniform_diffusivity = diffusivity isa Real ? diffusivity : 1
    face_diffusivity = diffusivity isa Real ? Returns(1) : diffusivity

    # exchange of the quantity between cells a, b: rate_a += c (T_b - T_a), rate_b += c (T_a - T_b)
    add!(row, column, value) = rates[row][column] = get(rates[row], column, 0.0) + value
    function exchange!(a, b, c)
        (c == 0 || a == b) && return nothing
        for (i, j) in ((a, b), (b, a))
            rates[i][i] = get(rates[i], i, 0.0) - c
            rates[i][j] = get(rates[i], j, 0.0) + c
        end
        return nothing
    end

    for j in 1:nlat
        Δλ = 2π / nlons[j]
        area[rings[j]] .= Δλ * (sin_edges[j] - sin_edges[j + 1]) * radius^2

        # zonal faces between neighbouring cells in the ring, face length Δφ, distance cos(φ) Δλ
        c0 = face_diffusivity(latds[first(rings[j])]) * (lat_edges[j] - lat_edges[j + 1]) / (cos(lats[j]) * Δλ)
        for k in 1:nlons[j]
            a, b = first(rings[j]) + k - 1, first(rings[j]) + mod(k, nlons[j])
            exchange!(a, b, c0 * min(fraction[a], fraction[b]))
        end

        # meridional faces to the next ring south, interpolate both rings to the midpoints of the face segments
        j == nlat && continue
        faces = (rings[j], rings[j + 1])
        Δλs = (2π / nlons[j], 2π / nlons[j + 1])
        offsets = (lon0[j], lon0[j + 1])
        edges = Float64[]                                           # longitudes of cell edges, both rings
        for r in 1:2, k in 0:(nlons[j + r - 1] - 1)
            push!(edges, mod(offsets[r] + (k - 0.5) * Δλs[r], 2π))
        end
        sort!(edges)
        push!(edges, edges[1] + 2π)
        distance = lats[j] - lats[j + 1]
        edge_diffusivity = face_diffusivity(rad2deg(lat_edges[j + 1]))
        for s in 1:(length(edges) - 1)
            length_s = edges[s + 1] - edges[s]
            length_s < 1.0e-12 && continue
            λ = (edges[s] + edges[s + 1]) / 2
            stencils = ntuple(2) do r                               # interpolation of ring r to λ, weighted by the fraction
                position = (λ - offsets[r]) / Δλs[r]
                west = floor(Int, position)
                frac = position - west
                cells = (first(faces[r]) + mod(west, nlons[j + r - 1]), first(faces[r]) + mod(west + 1, nlons[j + r - 1]))
                interpolation_weights = ((1 - frac) * fraction[cells[1]], frac * fraction[cells[2]])
                total = interpolation_weights[1] + interpolation_weights[2]
                inside = first(faces[r]) + mod(floor(Int, position + 0.5), nlons[j + r - 1])   # cell containing λ
                (cells, interpolation_weights ./ ifelse(total > 0, total, 1.0), inside)
            end
            face_weight = min(fraction[stencils[1][3]], fraction[stencils[2][3]])
            c = edge_diffusivity * face_weight * cos(lat_edges[j + 1]) * length_s / distance
            c == 0 && continue
            # flux F = c (T_south - T_north) of interpolated values, into the cell of the north ring and out of
            # the cell of the south ring that contain the segment
            north, south = stencils[1][3], stencils[2][3]
            for (cell, factor) in zip(stencils[1][1], stencils[1][2])
                factor == 0 && continue                                # cells with fraction zero don't enter (their values may be NaN)
                add!(north, cell, -c * factor)
                add!(south, cell, c * factor)
            end
            for (cell, factor) in zip(stencils[2][1], stencils[2][2])
                factor == 0 && continue
                add!(north, cell, c * factor)
                add!(south, cell, -c * factor)
            end
        end
    end

    # tendency of T = rate / (fraction * area), with area on the unit sphere replaced by R² area, diffusivity / R²
    width = maximum(length.(rates))
    columns = repeat(collect(1:npoints), 1, width)
    weights = zeros(npoints, width)
    for i in 1:npoints
        fraction[i] > 0 || continue
        for (m, (col, val)) in enumerate(sort!(collect(rates[i])))
            columns[i, m] = col
            weights[i, m] = uniform_diffusivity * val / (fraction[i] * area[i])
        end
    end
    return columns, weights, area
end


# fraction of each cell taking part, as Float64 vector on the CPU
weight_fraction(::Nothing, npoints) = ones(npoints)
function weight_fraction(weight, npoints)
    fraction = Float64.(Array(weight isa AbstractField ? weight.data : weight))
    length(fraction) == npoints || throw(DimensionMismatch("weight has $(length(fraction)) elements, grid has $npoints points"))
    return clamp.(vec(fraction), 0, 1)
end
