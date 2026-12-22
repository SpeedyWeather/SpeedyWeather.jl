module SpeedyWeatherZarrExt

using SpeedyWeather
using Zarr
using SpeedyWeather: TYPEDSIGNATURES, ERA5InitialCondition, PrimitiveWet, pressure_to_sigma, check_era5_initial_condition
using SpeedyWeather.RingGrids: FullClenshawField, FullClenshawGrid
using SpeedyWeather.SpeedyTransforms: SpectralTransform, transform

import SpeedyWeather: ZarrOutput, HEALPixOutput, AbstractZarrOutput,
    AbstractOutput, AbstractOutputVariable,
    AbstractSimulation, AbstractModel, Barotropic, OutputWriterCore,
    OUTPUT_VARIABLES_DICT, OutputVariablesDict, DEFAULT_NLAYERS_SOIL,
    DEFAULT_OUTPUT_NF, DEFAULT_OUTPUT_INTERVAL,
    Variables, Simulation, SpectralGrid, Field,
    initialize!, finalize!, output!, write_array!, define_variable!, set!, add!, add_default!,
    define_dimension!, vertical_dimension_name, get_nlayers, get_dimension_length, define_coordinate!,
    define_vertical_coordinate!,
    get_indices, get_flat_indices, scale!, get_soil_layers,
    get_lond, get_latd, get_npoints, get_nlat, on_architecture, CPU,
    AbstractFullGrid, warn_nonexisting_variables,
    run_folder_name, output_scratch_fields, cf_time_units

import SpeedyWeather.RingGrids
import SpeedyWeather.RingGrids: HEALPixGrid, get_londlatds, whichring, grids_match
import SpeedyWeather: round!
import SpeedyWeather.OutputVariables: is3D, is_land, hastime, path_or_nothing, exists_in_simulation,
    DEFAULT_MISSING_VALUE, DEFAULT_COMPRESSION_LEVEL, DEFAULT_KEEPBITS
import SpeedyWeather.Printf
import SpeedyWeather.Dates: DateTime, Period, Second, Millisecond

include("shared.jl")            # utilities shared by all Zarr-backed writers
include("zarr_output.jl")       # ZarrOutput: rectangular lon/lat layout
include("healpix_output.jl")    # HEALPixOutput: flat HEALPix (RING) layout

include("era5_cache.jl")                # ERA5InitialCondition: local Zarr cache of the ARCO-ERA5 store
include("era5_surface_pressure.jl")     # surface pressure consistent with the model orography
include("era5_prepare.jl")              # pressure -> sigma layers, spectral truncation, SST and sea ice averaging
include("era5_land.jl")                 # soil temperature, soil moisture, snow depth
include("era5_initial_condition.jl")    # initialize!(vars, ::ERA5InitialCondition, model)

end # module
