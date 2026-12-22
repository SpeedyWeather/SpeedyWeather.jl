# ERA5 (native grid, pressure levels) -> fields on the model's sigma layers and horizontal grid.
# Order of operations (surface pressure in era5_surface_pressure.jl, the vertical interpolation in SpeedyWeather's vertical_interpolation.jl):
#   1. surface pressure for the model (orography-consistent, or raw)
#   2. at native resolution, interpolate each column onto the model's sigma layers at p = σ·ps_target
#   3. truncate everything spectrally to the model resolution

"""Truncate a native-grid (nlon, nlat[, nlev]) array on the pole-less ERA5 grid (`ERA5Grid`) spectrally to the model's resolution and
return it as a field on the model grid. `native_transform` is `SpectralTransform` of a `FullClenshawField` of that grid."""
function native_to_model(model, native_transform, a)
    spectral_grid = model.spectral_grid
    L = transform(FullClenshawField(Float32.(a), input_as = Matrix), native_transform)      # the native transform is planned in Float32
    Lm = ndims(a) == 2 ? zeros(spectral_grid.SpectralVariable2D, spectral_grid.spectrum) : zeros(spectral_grid.SpectralVariable3D, spectral_grid.spectrum, size(a, 3))
    copyto!(Lm, L)                                              # copies the overlapping (= truncated) set of coefficients
    return transform(Lm, model.spectral_transform)
end

"""The native ERA5 grid without its pole rows, derived from the latitudes and longitudes of the slice: a regular lat-lon grid
that is exactly a `FullClenshawGrid(nlat_half)` (0.25° ERA5: 1440 x 719, `nlat_half = 360`), which the spectral transform
and `masked_to_model` rely on. `rows` are the indices of the non-pole latitudes in the arrays of the slice."""
struct ERA5Grid
    rows::UnitRange{Int}
    latd::Vector{Float64}       # [˚N], north to south
    lond::Vector{Float64}       # [˚E]
    nlat_half::Int
end

function era5_grid(slice::ERA5Slice)
    lat, lon = Float64.(slice.group["latitude"][:]), Float64.(slice.group["longitude"][:])
    issorted(lat, rev = true) || throw(ArgumentError("ERA5 latitudes need to run from north to south"))
    inner = findall(abs.(lat) .< 90)                            # drop the pole rows
    nlat = length(inner)
    isodd(nlat) || throw(ArgumentError("ERA5 grid without pole rows has $nlat latitudes, expected an odd number (FullClenshawGrid)"))
    nlat_half = (nlat + 1) ÷ 2
    rows = first(inner):last(inner)
    isapprox(lat[rows], RingGrids.get_latd(FullClenshawGrid, nlat_half), atol = 1.0e-4) ||
        throw(ArgumentError("ERA5 latitudes without pole rows are not those of a FullClenshawGrid(nlat_half = $nlat_half)"))
    isapprox(lon, range(0, step = 360 / length(lon), length = length(lon)), atol = 1.0e-4) && length(lon) == 4nlat_half ||
        throw(ArgumentError("ERA5 longitudes are not 4*nlat_half = $(4nlat_half) equidistant points from 0˚E"))
    return ERA5Grid(rows, lat[rows], lon, nlat_half)
end

"""
Ocean-only box average of a native (nlon, nlat) field on the pole-less `native` grid onto the model grid, which can be any
`RingGrids` grid: every valid (non-NaN) native cell contributes to the model grid point nearest to it (nearest ring, then nearest
longitude on that ring), weighted by cos(lat); no spectral ringing at coasts or ice edges. Model grid points without any valid
native cell are filled with the mean of their filled neighbours (`fill_value = nothing`; the longitude neighbours on the ring
and on the two adjacent rings) or with `fill_value`. Returns a `Field` on the model grid."""
function masked_to_model(model, native::ERA5Grid, a; fill_value = nothing)
    grid = model.spectral_grid.grid
    rings = RingGrids.eachring(grid)
    londs, _ = RingGrids.get_londlatds(grid)                    # longitude of every grid point, in ring order
    latm = RingGrids.get_latd(grid)                             # ring latitudes, north to south
    nrings, npoints = length(rings), length(londs)

    # grid point on ring j nearest to longitude lond [˚E], and its neighbour `step` points along the ring
    function nearest_in_ring(j, lond, step = 0)
        ring = rings[j]
        n = length(ring)
        return ring[1] + mod(round(Int, (lond - londs[ring[1]]) / (360 / n)) + step, n)
    end

    edges = [90.0; (latm[1:(end - 1)] .+ latm[2:end]) ./ 2; -90.0]                  # descending ring cell edges
    jrow = [clamp(findfirst(<(l), edges) - 1, 1, nrings) for l in native.latd]
    num, den = zeros(Float64, npoints), zeros(Float64, npoints)
    for jn in axes(a, 2), i in axes(a, 1)
        x = a[i, jn]
        isnan(x) && continue
        w = cosd(native.latd[jn])
        ij = nearest_in_ring(jrow[jn], native.lond[i])
        num[ij] += w * x
        den[ij] += w
    end
    out = num ./ den                                            # NaN where den == 0
    if fill_value === nothing
        all(isnan, out) && throw(ArgumentError("masked_to_model: no valid (non-NaN) native cell, nothing to fill from"))
        whichring = RingGrids.whichring(grid)
        while any(isnan, out)                                   # grow into empty points from valid neighbours
            new = copy(out)
            for ij in eachindex(out)
                isnan(out[ij]) || continue
                j = whichring[ij]
                total, count = 0.0, 0
                for step in -1:1, jj in (j - 1):(j + 1)         # neighbours: ±1 point on this ring and on both adjacent rings
                    (step == 0 && jj == j) && continue
                    1 <= jj <= nrings || continue
                    x = out[nearest_in_ring(jj, londs[ij], step)]
                    isnan(x) || (total += x; count += 1)
                end
                count > 0 && (new[ij] = total / count)
            end
            out = new
        end
    else
        out[isnan.(out)] .= fill_value
    end
    return Field(Float32.(out), grid)
end

"""
Prepare the atmospheric fields of the cached ERA5 hour `slice` (an `ERA5Slice`) for `model` (a PrimitiveWetModel) as set up in the
initial condition `ic`: returns (; temperature, humidity, u, v, pressure, sst, sea_ice, info) with fields on the model grid,
`pressure` = log(ps [Pa]) consistent with the MODEL's orography. Pole rows of ERA5 are dropped so that the data is exactly
a FullClenshawGrid (see `ERA5Grid`)."""
function prepare_era5(model, slice::ERA5Slice, ic::ERA5InitialCondition)
    native = era5_grid(slice)
    (; nsub, weighting, target, surface_pressure) = ic
    lapse_rate = Float32(ic.lapse_rate)
    spectral_transform = model.spectral_transform
    g = model.planet.gravity
    R = model.atmosphere.R_dry
    σ_half = Array(model.geometry.σ_levels_half)

    lev = era5_levels(slice) .* 100                             # hPa -> Pa, ascending
    rd2(v) = slice[v][:, native.rows]                           # drop pole rows
    rd3(v) = slice[v][:, native.rows, :]
    ps, zs = rd2(:pressure), rd2(:surface_geopotential)
    sst_native, ice_native = rd2(:sea_surface_temperature), rd2(:sea_ice_concentration)
    T, q, u, v = rd3(:temperature), rd3(:humidity), rd3(:u), rd3(:v)

    # native spectral transform, planned once; truncate to the model's spectrum, transform onto the model grid
    native_transform = SpectralTransform(FullClenshawField(zs, input_as = Matrix))
    on_model(a) = native_to_model(model, native_transform, a)

    # surface pressure: orography-consistent (default, era5_surface_pressure.jl) or ERA5's raw ps truncated (naive, for comparison only)
    pressure = surface_pressure == :raw ? raw_pressure(on_model, ps) :
        orography_consistent_pressure(model, on_model, T, lev, ps, zs; lapse_rate, R, g)

    # the pressure the model's layers sit on, as a smooth field on the native grid (model-resolution ps expanded onto the native grid)
    if target == :model
        Lps = transform(pressure, spectral_transform)
        Lnat = zeros(ComplexF32, native_transform.spectrum)                # native spectrum, zero beyond the model truncation
        copyto!(Lnat, Lps)
        ps_target = exp.(Float32.(Matrix(transform(Lnat, native_transform))))
    else                                                        # :era5, sample on ERA5's own terrain-following surfaces
        ps_target = ps
    end

    # vertical: native columns -> sigma layers at p = σ·ps_target
    vertical(F; temperature = false) = pressure_to_sigma(F, lev, ps, ps_target, σ_half; nsub, weighting, temperature, lapse_rate, R, g)
    Tσ, fT = vertical(T; temperature = true)
    qσ, _ = vertical(q)
    uσ, _ = vertical(u)
    vσ, fuv = vertical(v)

    temperature, humidity = on_model(Tσ), on_model(qσ)
    humidity .= max.(humidity, 0)
    sst = masked_to_model(model, native, sst_native)
    sea_ice = masked_to_model(model, native, ice_native; fill_value = 0.0f0)
    info = (; extrapolated_fraction_T = fT, extrapolated_fraction_uv = fuv, nsub, weighting, target, surface_pressure)
    return (; temperature, humidity, u = on_model(uσ), v = on_model(vσ), pressure, sst, sea_ice, info)
end
