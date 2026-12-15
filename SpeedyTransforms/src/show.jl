# from BenchmarkTools.jl but using KB instead of KiB etc
function prettymemory(b)
    if b < 1.0e3
        return string(b, " bytes")
    elseif b < 1.0e6
        value, units = b * 1.0e-3, "KB"
    elseif b < 1.0e9
        value, units = b * 1.0e-6, "MB"
    else
        value, units = b * 1.0e-9, "GB"
    end
    return string(@sprintf("%.2f", value), " ", units)
end

# memory of the data of an array: `sizeof` of a Reactant array is the size of its wrapper, not of its data
nbytes(A::AbstractArray) = length(A) * sizeof(eltype(A))
nbytes(::Nothing) = 0
# of the Legendre transform in bands of orders: the matrices, the scratch memory of its kernels is counted
# with the scratch memory
nbytes(bands::LegendreBands) = sum(nbytes, bands.polynomials; init = 0)
# of the Fourier transform as truncated DFT in bands of rings: the matrices, on Reactant with their copies
# for the other direction (all fields of its workspace that are tuples of arrays); the scratch memory of the
# kernels is counted with the scratch memory
nbytes(bands::FourierBands) = sum(nbytes, bands.matrices; init = 0) + nbytes(bands.workspace)
nbytes(::FourierBandsWorkspace) = 0
nbytes(workspace::NamedTuple) = sum(nbytes, Iterators.flatten(matrices for matrices in values(workspace) if matrices isa Tuple); init = 0)
# "in 1 band of rings", "in 4 bands of orders", nothing without bands
bands_string(::Nothing, of::String) = ""
bands_string(bands::Union{LegendreBands, FourierBands}, of::String) = (n = length(bands.bands); " in $n band$(n == 1 ? "" : "s") of $of")
# scratch memory of the kernels of the Legendre transform in bands of orders
scratch_nbytes(::Nothing) = 0
scratch_nbytes(bands::LegendreBands) = scratch_nbytes(bands.workspace)
scratch_nbytes(workspace::LegendreBandsWorkspace) = nbytes(workspace.operands) + nbytes(workspace.results)
# ... and of the truncated DFT in bands of rings (none on Reactant)
scratch_nbytes(bands::FourierBands) = scratch_nbytes(bands.workspace)
scratch_nbytes(workspace::FourierBandsWorkspace) = nbytes(workspace.pairs) + nbytes(workspace.orders)
scratch_nbytes(workspace) = 0

function Base.show(io::IO, S::SpectralTransform{NF, AR, AT}) where {NF, AR, AT}
    (; spectrum, grid, nlayers, architecture) = S
    (; lmax, mmax) = spectrum   # 1-based max degree/order of harmonics
    (; nlat_half) = grid
    Grid = nonparametric_type(grid)

    # add information about size of Legendre polynomials and scratch memory
    # (including the transposed copy the GPU inverse transform reads and the dense copy on Reactant,
    # empty on CPU)
    polysize_str = prettymemory(
        Base.summarysize(S.legendre_polynomials) + nbytes(S.legendre_polynomials_transposed) +
            nbytes(S.legendre_polynomials_dense) + nbytes(S.legendre_bands)
    )
    polysize_str *= bands_string(S.legendre_bands, "orders")
    memorysize_str = prettymemory(
        nbytes(S.scratch_memory.north) +      # add all scratch_memories
            nbytes(S.scratch_memory.south) +
            nbytes(S.scratch_memory.column.north) +
            nbytes(S.scratch_memory.column.south) +
            scratch_nbytes(S.legendre_bands) + scratch_nbytes(S.dft_bands)
    )

    dealias = get_dealiasing(mmax, nlat_half)
    truncations = ["<linear", "linear", "quadratic", "cubic", ">cubic"]
    truncation = truncations[clamp(floor(Int, dealias) + 1, 1, 5)]
    dealiasing = @sprintf("%.3g", dealias)

    param_str = "{$NF, $AT}"
    println(io, styled"{warning:SpectralTransform}{note:$param_str}")
    println(io, styled"├ {info:Spectral}:     T$mmax, $(lmax)x$(mmax) LowerTriangularMatrix{note:\{Complex\{$NF\}\}}")
    println(io, styled"├ {info:Grid}:         Field{note:\{$NF\}}, $(RingGrids.get_nlat(grid))-ring $Grid")
    println(io, styled"├ {info:Truncation}:   dealiasing = $dealiasing {note:($truncation)}")
    # Fourier transform as truncated DFT: always on Reactant, elsewhere with `dft_bands > 0` (otherwise FFTs)
    if architecture isa ReactantDevice || !isnothing(S.dft_bands)
        dft_size_str = prettymemory(nbytes(S.fourier_matrix_forward) + nbytes(S.fourier_matrix_inverse) + nbytes(S.dft_bands))
        bands_str = bands_string(S.dft_bands, "rings")
        println(io, styled"├ {info:Fourier}:      truncated DFT$bands_str, matrices $dft_size_str")
    end
    println(io, styled"├ {info:Legendre}:     Polynomials $polysize_str, shortcut: $(short_name(S.LegendreShortcut))")
    # precision of the matrix products of the transform, only used on Reactant
    if architecture isa ReactantDevice
        precision_str = S.full_precision ? "full" : "default of the device"
        println(io, styled"├ {info:Precision}:    matrix products in $precision_str precision")
    end
    println(io, styled"├ {info:Architecture}: $architecture")
    print(io, styled"└ {info:Memory}:       for $nlayers layers {note:($memorysize_str)}")
    return nothing
end

function Base.summary(io::IO, M::ScratchMemory)
    AT = nonparametric_type(typeof(M.north))
    NF = eltype(M.north)
    return print(io, Base.dims2string((size(M.north)..., 2)), " ScratchMemory{$AT{$NF,...}, ...}")
end

function Base.show(io::IO, S::MatrixSpectralTransform{NF, AR, AT}) where {NF, AR, AT}
    (; spectrum, grid, nlayers, architecture) = S
    (; lmax, mmax) = spectrum   # 1-based max degree/order of harmonics
    (; nlat_half) = grid
    Grid = nonparametric_type(grid)

    # add information about size of Legendre polynomials and scratch memory
    matrixsize_str = prettymemory(Base.sizeof(S.forward_stacked) + Base.sizeof(S.backward_stacked))
    scratchsize_str = prettymemory(Base.sizeof(S.scratch_memory))

    dealias = get_dealiasing(mmax, nlat_half)
    truncations = ["<linear", "linear", "quadratic", "cubic", ">cubic"]
    truncation = truncations[clamp(floor(Int, dealias) + 1, 1, 5)]
    dealiasing = @sprintf("%.3g", dealias)

    param_str = "{$NF, $AT}"
    println(io, styled"{warning:MatrixSpectralTransform}{note:$param_str}")
    println(io, styled"├ {info:Spectral}:     T$mmax, $(lmax)x$(mmax) LowerTriangularMatrix{note:\{Complex\{$NF\}\}}")
    println(io, styled"├ {info:Grid}:         Field{note:\{$NF\}}, $(RingGrids.get_nlat(grid))-ring $Grid")
    println(io, styled"├ {info:Truncation}:   dealiasing = $dealiasing {note:($truncation)}")
    println(io, styled"├ {info:Architecture}: $architecture")
    print(io, styled"└ {info:Memory}:       $matrixsize_str matrices, $scratchsize_str scratch ($nlayers layers)")
    return nothing
end
