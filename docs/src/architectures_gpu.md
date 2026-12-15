# GPU and Architectures

!!! warning "Work in progress"
    The GPU support of SpeedyWeather.jl is still work in progress and some parts of this documentation
    might not be always updated to the latest state. We will extend this documentation over time.
    Don't hesitate to contact us via GitHub issues or mail when you have questions or want to collaborate.

Most of SpeedyWeather.jl supports GPU acceleration. All of our models can run GPUs, however as our
development of this is still very recent, there still might be issues with the GPU models and do
not consider them fully optimized yet. If you encounter any issues, please report them via GitHub issues.
Our development focuses on CUDA GPUs, but other architectures are thinkable in the future as well,
as our approach relies on the device agnostic `KernelAbstractions.jl`. An experimental port to AMD
GPUs using the `AMDGPU` package is available; some AMD-specific performance optimizations exist
(e.g. GPU graphs, see below) but are not enabled by default yet, pending broader hardware verification.
There is also support for Apple's `Metal` package, letting you run SpeedyWeather.jl on the GPU of
Apple Silicon Macs; this is convenient for local development and small experiments, but Metal has
no double-precision (Float64) support, so use `NF = Float32` (the default) throughout when using it.
The SpeedyWeather.jl submodule `Architectures` encodes all the information of the device we run our models on.
In order to initialize a model on a GPU, we need to load the `CUDA`, `AMDGPU`, or `Metal` package and
pass the architecture to the model constructor. For example, to initialize a barotropic model on a
GPU, we can do the following:  

```julia
using SpeedyWeather, CUDA # For AMD GPUs use `AMDGPU`, for Apple Silicon use `Metal`
architecture = SpeedyWeather.GPU()
spectral_grid = SpectralGrid(truncation = 64, nlayers = 8, architecture = architecture)           

model = PrimitiveWetModel(spectral_grid=spectral_grid)
simulation = initialize!(model)
run!(simulation, period=Day(10))
```

## GPU Graphs

On GPU, the batched Fourier transform with FFTs (part of the spectral transform; `dft_bands = 0`, see the
previous section for when that is the default) can be accelerated with
GPU graphs (CUDA graphs / HIP graphs). With reduced ring grids used, rings / latitudes have different
numbers of grid points per latitude. 
This means that the Fourier transform can't be computed as just one large batched FFT. 
Launching many FFTs for a single transform causes significant launch overheads on GPU.
The GPU graphs eliminate that by capturing and replaying these launches. 
The fused gather/FFT/scatter loop is captured once and
replayed with a single launch on every subsequent call, instead of re-issuing many small
kernel/FFT launches per step. This mainly helps at lower resolutions, where the transform is
launch-bound rather than compute-bound.

It is controlled by the `gpu_graphs` keyword of `SpectralTransform`, whose default is
backend-dependent (`SpeedyTransforms.default_gpu_graphs`) rather than always on. Models don't
expose `gpu_graphs` directly, so enable or disable it by constructing your own transform and
passing it to the model:

```julia
spectral_transform = SpectralTransform(spectral_grid; gpu_graphs = true)
model = PrimitiveWetModel(spectral_grid; spectral_transform)
```

On **CUDA**, GPU graphs are enabled by default for the FFTs.

On **AMDGPU**, the HIP-graphs implementation mirrors the CUDA one but is **disabled by default**.
It has been verified stable on datacenter/CDNA hardware (e.g. LUMI), but caused failures on the
consumer RDNA cards our CI currently runs on, so it isn't trusted as a default yet. To try it
explicitly on hardware you trust, pass `gpu_graphs = true` as shown above.

On **Metal**, `gpu_graphs` is **disabled by default** and not currently supported; the Fourier
transform instead batches north/south ring pairs into single Metal Performance Shaders Graph
(`MPSGraph`) calls to reduce CPU/GPU communication overhead.

A captured graph is only valid for the buffers it was captured with, so graphs are cached per
set of buffers: the grid field and the scratch memory of the transform (`vars.scratch.transform_memory`
in a simulation). Every new set of variables for the same model, e.g. from another `initialize!(model)`
or a `deepcopy` of the variables, therefore captures new graphs. Graphs of freed variables stay
cached; after many re-initializations the cache is full (`SpeedyTransforms.MAX_GRAPHS` graphs per
direction and transform size) and transforms on new buffers run without graphs, which is correct but
slower. `SpeedyTransforms.clear_fourier_graph_cache!()` empties the cache.

## Legendre transform in bands of orders on GPUs

The Legendre transform of the `SpectralTransform` runs on GPUs as one kernel per direction, with one
thread per latitude ring, order and layer. With the keyword `legendre_bands` it is instead a few batched
matrix multiplications of the GPU's BLAS library (cuBLAS, rocBLAS or Metal Performance Shaders, called
through `NNlib.batched_mul!`), one per band of consecutive orders, see
[Legendre transform in bands of orders](@ref legendre_bands). A matrix multiplication reads the Legendre
polynomials once for all layers, which makes the Legendre transform several times faster at high
resolution: on an Nvidia H100 a transform there and back of 73 layers takes 5.6 instead of 7.0 ms at T256,
15 instead of 28 ms at T512 and 44 instead of 150 ms at T1024. A `PrimitiveWetModel` with 8 layers then
runs at 89 instead of 78 simulated years per day at T256 and at 17 instead of 11 at T512, with 24 layers
at 65 instead of 49 and at 11 instead of 5.7 (all with FFTs as the Fourier transform, `dft_bands = 0`).

As for the GPU graphs the default is backend-dependent (`SpeedyTransforms.default_legendre_bands`):

- On **CUDA** and **Metal** the bands are the default from T128 on (1 band at T128, 4 up to T512, 16
  above).
- On **AMDGPU** the bands are implemented but have not been measured, so the kernels without bands stay the
  default. Pass `legendre_bands` to try them.

```julia
spectral_transform = SpectralTransform(spectral_grid; legendre_bands = 4)    # 0: kernels without bands
model = PrimitiveWetModel(spectral_grid; spectral_transform)
```

The bands need scratch memory for the operands and results of the matrix multiplications, proportional
to the number of layers (271 MB at T512 for 73 layers), and less memory for the Legendre polynomials than
the kernels without bands (213 instead of 405 MB at T512).

## Architectures Utilities 

In order to easily transfer our structures between CPU (e.g. for plotting and output) and GPU,
we have the following utilities that can make use of the `architecture` object defined above
and the `on_architecture` function, e.g. as follows: 

```julia
using SpeedyWeather, CUDA # For AMD GPUs use `AMDGPU`, for Apple Silicon use `Metal`
nlat_half = 6
arch_cpu = SpeedyWeather.CPU()
arch_gpu = SpeedyWeather.GPU()

grid_cpu = HEALPixGrid(nlat_half, arch_cpu)
grid_gpu = on_architecture(arch_gpu, grid_cpu)

field_cpu = rand(grid_cpu)
field_gpu = on_architecture(arch_gpu, field_cpu)

spectrum_cpu = Spectrum(truncation=43, architecture=arch_cpu)
spectrum_gpu = on_architecture(arch_gpu, spectrum_cpu)

spec_cpu = rand(spectrum_cpu)
spec_gpu = on_architecture(arch_gpu, spec_cpu)
```

Be aware that directly calling e.g. `CuArray`, `ROCArray`, `MtlArray` or `adapt` on the data structres
is not recommended, as it can lead to unexpected behavior, e.g. mismatching internal architecture
representations when launching kernels and other operations. Please use the `on_architecture`
function instead for all transfer between devices. See also the [GPU](@ref) section of
`LowerTriangularArrays` for details on the GPU support of spectral arrays, and 
[SpeedyTransforms](@ref) for spectral transforms on GPU.

## Multithreading 

For multithreaded CPU execution the Reactant version can be used on CPU (see below). By default it makes use of all CPU threads the Julia process is started with. 

## Reactant Support 

!!! warning "Work in progress"
    The Reactant support of SpeedyWeather.jl is still work in progress and considered experimental.

SpeedyWeather.jl is compatible with the MLIR/XLA optimizer Reactant.jl that enables to run an optimized OpenXLA
accelearted version of our model (this is the same library that powers e.g. JAX numerics).
It also enables to run the model on CPU, different GPUs and even TPU architectures. 
All models (`BarotropicModel`, `ShallowWaterModel`, `PrimitiveDryModel`, `PrimitiveWetModel`)
run with Reactant, use the `ReactantDevice` architecture and set your device within Reactant with
`Reactant.set_default_backend`:

```julia
using Reactant, CUDA   # CUDA is needed for Reactant to compile KernelAbstractions kernels
using SpeedyWeather

spectral_grid = SpectralGrid(architecture = SpeedyWeather.ReactantDevice(), nlayers = 8)
model = PrimitiveWetModel(spectral_grid)
simulation = initialize!(model)
run!(simulation, period = Day(10))
```

With `ReactantDevice` the models use the `SpectralTransform` by default. On Reactant it doesn't use
FFTs or scratch memory; both of its stages are matrix multiplies that XLA compiles together with
the rest of the time step:

- The Fourier transform is a truncated discrete Fourier transform. It computes only the orders that the
  Legendre transform uses, as matrix multiplies batched over the latitude rings, in bands of rings of
  similar length (see [Truncated discrete Fourier transform](@ref truncated_dft)). Its matrices need
  memory that grows with the cube of the truncation: 175 MB at T256, 1.4 GB at T512 and 9.0 GB at T1024
  in Float32 on the default grid, which limits the resolution that fits on a device. There are no FFTs
  on Reactant: XLA can't put them into its CUDA graphs, which would split a compiled time step on GPUs
  into many separately launched kernels, one FFT per latitude on a reduced grid.
- The Legendre transform is a matrix multiply per direction too, batched over the spherical harmonic
  order, in bands of consecutive orders.

`run!` compiles the time loop with Reactant into programs that run many time steps at once
(a traced loop, see `SpeedyWeather.time_steps!`), as calling a compiled function from Julia costs
more time than a time step takes on the GPU at lower resolutions. Output can't be written from
inside a compiled program, so the time steps between two outputs are one program and the output
is written between the programs. Without output (`run!(simulation, output = false)`, the default)
the whole run is one program. With output, the spin-up steps of the time stepper at the start
and a remainder (if the run isn't a whole number of output intervals) use a compiled single time
step, so at most two programs are compiled per `run!`. A program of several time steps takes about
twice as long to compile as a single time step. The progress meter and the check for NaNs (with
`Feedback(debug = true)`, the default) are updated after every program, not every time step. SpeedyWeather compiles with `raise = true` (and without the optimization patterns listed in `SpeedyWeather.REACTANT_EXCLUDED_PASSES`, workarounds for bugs in Reactant; compile your own programs with `SpeedyWeather.reactant_compile_options()` to get the same options): Reactant
raises the KernelAbstractions kernels to StableHLO, the operations of the XLA compiler, which on
GPUs is needed for correct results. Not all model components are compatible yet
(e.g. particle advection). The setups we use in the CI to compare the results with Reactant to
those on the CPU are in `SpeedyWeather/test/reactant/`, on CUDA GPUs our GPU tests check that a
`BarotropicModel` runs without NaNs with both transforms (`SpeedyWeather/test/GPU/reactant.jl`).

### Precision of matrix products on GPUs

On NVIDIA GPUs with TF32 support (Ampere and newer, e.g. A40, A100, H100) XLA runs Float32 matrix
products in TF32 by default, which rounds the inputs to 11 significant bits: relative errors of about
1e-4 per product instead of about 1e-7 in Float32. This concerns the matrix products of the
`MatrixSpectralTransform`, those of the `SpectralTransform` (its Legendre transform and its Fourier
transform as truncated DFT, see above) and those that XLA creates from loops in raised kernels (e.g. the
vertical matrix-vector products of the semi-implicit time stepping).

A model runs stably with TF32 transforms but its results deviate from those in Float32 (e.g.
on the CPU or with CUDA.jl).

**The matrix products of the `SpectralTransform` are therefore in Float32 by default**, independent of
the default of the device, see [Truncated discrete Fourier transform](@ref truncated_dft). Nothing needs
to be set for a model with the default transform. With `SpectralTransform(spectral_grid; full_precision
= false)` they are in the default precision of the device, which makes a time step of the
`PrimitiveWetModel` on an H100 10% (T128, 8 layers) to 14% (T512, 24 layers) faster.

## Benchmarks

See the [Benchmarks](@ref benchmarks_page) page for SYPD numbers across architectures
(CPU, GPU, Reactant), one section per architecture, and comparison figures of
the PrimitiveWet resolution sweep.
