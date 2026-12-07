# VARIANTS: the setups (architecture, spectral transform, backend packages) that the verification
# runs compare. Everything variant-specific lives in this file. A new setup (e.g. Reactant on the
# CPU, the dense matrix transform, an AMD or Apple GPU, other band settings) is one new entry here,
# `run.jl` and `compare_jw.jl` pick it up without further changes.
#
# Every entry is a NamedTuple with
#   label            the name in tables and figures, e.g. "Reactant GPU"
#   description      one line for the logs and the results file
#   packages         backend packages to load before `using SpeedyWeather` (so that its extensions
#                    register the device array types), e.g. [:CUDA] or [:CUDA, :Reactant]
#   setup            called once after the packages are loaded, e.g. to choose Reactant's backend
#   architecture     () -> architecture, called after `setup`
#   transform        spectral_grid -> spectral transform, ALWAYS explicit: the model default
#                    depends on the architecture (e.g. the dense matrix transform on GPU() up to T100)
#   device           () -> String describing the device, for the results file
#   include          files (relative to VERIFICATION_DIRECTORY) included after the packages are
#                    loaded, for backend-specific methods that need macros of a backend package
#
# Functions in `setup`, `architecture` and `device` that use a backend package refer to it as
# `Main.<Package>`: it is only loaded (into `Main`) once the variant is chosen.

# the root of the verification scripts (this file's directory), the tests are in its subdirectories
const VERIFICATION_DIRECTORY = @__DIR__

const VARIANTS = Dict(
    "cpu" => (;
        label = "CPU",
        description = "CPU: KernelAbstractions CPU kernels, FFTW, Legendre loops (default SpectralTransform)",
        packages = Symbol[],
        setup = () -> nothing,
        architecture = () -> SpeedyWeather.CPU(),
        transform = spectral_grid -> SpectralTransform(spectral_grid),
        device = () -> cpu_device(),
        include = String[],
    ),
    "cuda" => (;
        label = "CUDA",
        description = "CUDA.jl GPU: KernelAbstractions kernels, cuFFT with graphs (default SpectralTransform)",
        packages = [:CUDA],
        setup = () -> nothing,
        architecture = () -> SpeedyWeather.GPU(),
        transform = spectral_grid -> SpectralTransform(spectral_grid),
        device = () -> cuda_device(),
        include = String[],
    ),
    "reactant-gpu" => (;
        label = "Reactant GPU",
        description = "Reactant on the GPU: banded Legendre, truncated DFT in bands (default SpectralTransform)",
        packages = [:CUDA, :Reactant],      # CUDA for Reactant's raising of KernelAbstractions kernels
        setup = () -> reactant_backend!("gpu"),
        architecture = () -> SpeedyWeather.ReactantDevice(),
        transform = spectral_grid -> SpectralTransform(spectral_grid),
        device = () -> reactant_device(),
        include = ["backends/reactant.jl"],
    ),
    "reactant-gpu-shift" => (;
        label = "Reactant GPU, zonal-mean shift",
        description = "Reactant on the GPU with the zonal-mean shift of the truncated DFT (SpectralTransform with dft_shift = true), otherwise as reactant-gpu",
        packages = [:CUDA, :Reactant],
        setup = () -> reactant_backend!("gpu"),
        architecture = () -> SpeedyWeather.ReactantDevice(),
        transform = spectral_grid -> SpectralTransform(spectral_grid; dft_shift = true),
        device = () -> reactant_device(),
        include = ["backends/reactant.jl"],
    ),
    "reactant-cpu" => (;
         label = "Reactant CPU",
         description = "Reactant on the CPU (default SpectralTransform)",
         packages = [:CUDA, :Reactant],
         setup = () -> reactant_backend!("cpu"),
         architecture = () -> SpeedyWeather.ReactantDevice(),
         transform = spectral_grid -> SpectralTransform(spectral_grid),
         device = () -> reactant_device(),
         include = ["backends/reactant.jl"],
     ),
     "cuda-matrix" => (;
         label = "CUDA, matrix transform",
         description = "CUDA.jl GPU with the dense matrix transform",
         packages = [:CUDA],
         setup = () -> nothing,
         architecture = () -> SpeedyWeather.GPU(),
         transform = spectral_grid -> MatrixSpectralTransform(spectral_grid),
         device = () -> cuda_device(),
         include = String[],
     ),
)

# DEVICE DESCRIPTIONS AND BACKEND SETUP used by the entries above
cpu_device() = strip(Sys.cpu_info()[1].model) * " ($(Threads.nthreads()) Julia threads)"

function cuda_device()
    CUDA = Main.CUDA
    return "$(CUDA.name(CUDA.device())), CUDA runtime $(CUDA.runtime_version()), driver $(CUDA.driver_version()), " *
        "math mode $(CUDA.math_mode())"
end

function reactant_device()
    Reactant = Main.Reactant
    device = Reactant.XLA.default_device(Reactant.XLA.default_backend())
    platform = Reactant.XLA.platform_name(Reactant.XLA.default_backend())
    return "$(Reactant.XLA.device_kind(device)) (XLA platform $platform)"
end

# Choose Reactant's backend ("cpu", "gpu" or "tpu"); on "gpu" check that the GPU client is CUDA,
# as these variants are labelled for NVIDIA GPUs
function reactant_backend!(backend::String)
    Reactant = Main.Reactant
    Reactant.set_default_backend(backend)
    if backend == "gpu"
        platform = Reactant.XLA.platform_name(Reactant.XLA.default_backend())
        platform == "cuda" || error("Reactant's GPU client is `$platform`, expected `cuda`.")
    end
    return nothing
end
