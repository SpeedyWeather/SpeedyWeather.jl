module SpeedyWeather

# STRUCTURE
using DocStringExtensions: TYPEDEF, TYPEDFIELDS
using SpeedyWeatherInternals.Utils: TYPEDSIGNATURES
using StyledStrings

# NUMERICS
import FastGaussQuadrature
import Primes
import Random
import LinearAlgebra: LinearAlgebra, Diagonal
export rotate, rotate!

# GPU, PARALLEL
import KernelAbstractions: KernelAbstractions, @kernel, @index, synchronize
import GPUArrays: GPUArrays, @allowscalar
import Adapt: Adapt, adapt, adapt_structure
import GPUArrays: @allowscalar
import ReactantCore: @trace
import Base: @propagate_inbounds

using SpeedyWeatherInternals
using SpeedyWeatherInternals.Architectures
using SpeedyWeatherInternals.KernelLaunching
import SpeedyWeatherInternals.Utils: reactant_compile_options, REACTANT_EXCLUDED_PASSES
import SpeedyWeatherInternals.Architectures: AbstractArchitecture, AbstractCPU, CPU, GPU,
    on_architecture, architecture, array_type, ismatching, nonparametric_type
export CPU, GPU, ReactantDevice, on_architecture, architecture        # export device functions
export SpeedyWeatherInternals, Architectures, KernelLaunching, ArrayDimensions

# INPUT OUTPUT
import TOML
import Dates: Dates, DateTime, TimePeriod, Period, Millisecond, Second, Minute, Hour, Day,
    Week, Month, Year, value, year, month, day, hour, minute, second
import Printf: Printf, @sprintf
import Random: randstring
import NCDatasets: NCDatasets, NCDataset, defDim, defVar
import JLD2: jldopen, jldsave, JLDFile
import CodecZlib
import BitInformation: round, round!
import ProgressMeter

# to avoid a `using Dates` to pass on DateTime arguments
export DateTime, Millisecond, Second, Minute, Hour, Day, Week, Month, Year, Century, Millenium

# UTILITIES
export Utils
import SpeedyWeatherInternals.Utils: Utils, @maybe_jit, _jit, print_fields, readable_secs, set_scalar!, scalar_ref

# PARAMETER HANDLING
using DomainSets.IntervalSets
using SpeedyWeatherInternals.ParameterEditing
import SpeedyWeatherInternals.ParameterEditing: parameters
export ParameterTable, parameters, stripparams       # export user-facing parameter handling types and methods

# Export heavily methoded functions
export initialize!, finalize!

# DATA STRUCTURES
# LowerTriangularArrays for spherical harmonics
using LowerTriangularArrays
export LowerTriangularArrays,
    LowerTriangularArray,
    LowerTriangularMatrix

export Spectrum

# indexing styles for LowerTriangularArray/Matrix
export OneBased, ZeroBased
export eachmatrix, eachharmonic, eachorder

# RingGrids
using RingGrids

export RingGrids
export AbstractGrid, AbstractFullGrid, AbstractReducedGrid
export AbstractField, AbstractField2D, AbstractField3D
export Field, Field2D, Field3D,
    FullClenshawField, FullGaussianField,
    FullHEALPixField, FullOctaHEALPixField,
    OctahedralGaussianField, OctahedralClenshawField,
    HEALPixField, OctaHEALPixField,
    OctaminimalGaussianField

export ColumnField, ColumnField2D, ColumnField3D, ColumnField4D,
    FullColumnField, ReducedColumnField, transpose!

export FullClenshawGrid, FullGaussianGrid,
    FullHEALPixGrid, FullOctaHEALPixGrid,
    OctahedralGaussianGrid, OctahedralClenshawGrid,
    HEALPixGrid, OctaHEALPixGrid,
    OctaminimalGaussianGrid

export eachring, eachlayer, eachgridpoint
export AnvilInterpolator
export spherical_distance
export zonal_mean

# SpeedyTransforms
using SpeedyTransforms

export SpeedyTransforms, SpectralTransform
export MatrixSpectralTransform
export transform, transform!
export curl, divergence, curl!, divergence!
export ∇, ∇², ∇⁻², ∇!, ∇²!, ∇⁻²!
export laplace, inverse_laplace, laplace!, inverse_laplace!
export gradient, gradient!
export power_spectrum

import SpeedyTransforms: AbstractSpectralTransform, prettymemory

# to be defined in GeoMakie extension
export animate, globe, globe!
function animate end

# output variables, e.g. OutputVariables.Temperature()
export OutputVariables

# deprecated, use OutputVariables.Terrarium, to be defined in Terrarium extension
export TerrariumOutput

# constructor to be extended by packages that define parameterizations
export Parameterization

# abstract types
include("variables/abstract_types.jl")
include("models/abstract_models.jl")
include("parameterizations/abstract_types.jl")
include("time_stepping/abstract_types.jl")
include("time_stepping/relaxation_integration.jl")

# GEOMETRY CONSTANTS ETC
include("dynamics/spectral_grid.jl")
include("dynamics/vertical_coordinates.jl")
include("dynamics/geometry.jl")
include("dynamics/coriolis.jl")
include("dynamics/planet.jl")
include("parameterizations/thermodynamics.jl")   # before atmosphere: default saturation vapor pressure
include("dynamics/atmosphere.jl")
include("dynamics/adiabatic_conversion.jl")
include("dynamics/spectral_smoothing.jl")
include("dynamics/orography.jl")
include("parameterizations/land_sea_mask.jl")

# VARIABLES
include("variables/dimensions.jl")
include("variables/variables.jl")
include("dynamics/tracers.jl")
include("dynamics/particles.jl")
include("time_stepping/clock.jl")
include("time_stepping/schedules.jl")
include("variables/set.jl")

# MODEL COMPONENTS
include("dynamics/forcing.jl")
include("dynamics/drag.jl")
include("dynamics/geopotential.jl")
include("dynamics/virtual_temperature.jl")
include("dynamics/initial_conditions.jl")
include("dynamics/horizontal_diffusion.jl")
include("dynamics/vertical_advection.jl")
include("dynamics/subcycled_vertical_advection.jl")
include("dynamics/scaling.jl")
include("dynamics/tendencies.jl")
include("dynamics/tendencies_sequential.jl")
include("dynamics/hole_filling.jl")
include("dynamics/particle_advection.jl")
include("dynamics/random_process.jl")

# TIME STEPPING
include("time_stepping/time_integration.jl")
include("time_stepping/steps.jl")
include("time_stepping/random_process.jl")
include("time_stepping/steppers/general.jl")
include("time_stepping/steppers/euler_forward.jl")
include("time_stepping/steppers/leapfrog.jl")
include("time_stepping/steppers/stochastic_leapfrog.jl")
include("time_stepping/steppers/ncycle_lorenz.jl")
include("time_stepping/transform.jl")
include("time_stepping/implicit/implicit_shallow_water.jl")
include("time_stepping/implicit/implicit_primitive_equations.jl")

# PARAMETERIZATIONS
include("parameterizations/general.jl")
include("parameterizations/tendencies.jl")
include("parameterizations/vertical_diffusion.jl")
include("parameterizations/large_scale_condensation.jl")
include("parameterizations/surface_fluxes/boundary_layer.jl")
include("parameterizations/surface_fluxes/surface_roughness.jl")
include("parameterizations/surface_fluxes/surface_condition.jl")
include("parameterizations/surface_fluxes/neutral_wind.jl")
include("parameterizations/surface_fluxes/drag.jl")
include("parameterizations/surface_fluxes/momentum.jl")
include("parameterizations/surface_fluxes/heat.jl")
include("parameterizations/surface_fluxes/humidity.jl")
include("parameterizations/entrainment.jl")
include("parameterizations/parcel_start.jl")
include("parameterizations/convection.jl")
include("parameterizations/radiation/albedo/general.jl")
include("parameterizations/radiation/albedo/land_scattering.jl")
include("parameterizations/radiation/albedo/ocean_scattering.jl")
include("parameterizations/radiation/albedo/land_albedo.jl")
include("parameterizations/radiation/albedo/ocean_albedo.jl")
include("parameterizations/radiation/zenith.jl")
include("parameterizations/radiation/ozone.jl")
include("parameterizations/radiation/shortwave_radiation.jl")
include("parameterizations/radiation/shortwave_transmissivity.jl")
include("parameterizations/radiation/clouds.jl")
include("parameterizations/radiation/longwave_radiation.jl")
include("parameterizations/radiation/longwave_transmissivity.jl")
include("parameterizations/radiation/radiation.jl")
include("parameterizations/radiation/greenhouse_gases.jl")
include("parameterizations/radiation/simple_spectral/spectroscopy.jl")
include("parameterizations/radiation/simple_spectral/clouds.jl")
include("parameterizations/radiation/simple_spectral/longwave.jl")
include("parameterizations/radiation/simple_spectral/shortwave.jl")
include("parameterizations/radiation/simple_spectral/radiation.jl")
include("parameterizations/stochastic_physics.jl")

# OCEAN AND LAND
include("parameterizations/ocean_heat_transport.jl")
include("parameterizations/ocean.jl")
include("parameterizations/sea_ice.jl")
include("parameterizations/land/land.jl")
include("parameterizations/land/geometry.jl")
include("parameterizations/land/thermodynamics.jl")
include("parameterizations/land/soil_temperature.jl")
include("parameterizations/land/soil_moisture.jl")
include("parameterizations/land/snow.jl")
include("parameterizations/land/vegetation.jl")
include("parameterizations/land/rivers.jl")

# OUTPUT
include("output/callbacks.jl")
include("output/diagnostics.jl")
include("output/feedback.jl")
include("output/vertical_interpolation.jl")
include("output/writers/general.jl")
include("output/writers/output_writer_core.jl")
include("output/writers/output_layers.jl")
include("output/writers/netcdf_output.jl")
include("output/writers/variables_output.jl")
include("output/writers/zarr_output.jl")
include("output/writers/healpix_output.jl")
include("output/variables/output_variables.jl")
include("output/restart.jl")
include("output/particle_tracker.jl")

# MODELS
include("models/simulation.jl")
include("models/barotropic.jl")
include("models/shallow_water.jl")
include("models/primitive_dry.jl")
include("models/primitive_wet.jl")
include("models/set.jl")
end
