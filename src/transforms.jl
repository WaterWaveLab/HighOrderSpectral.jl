# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Each transform transfers one real scalar field. Forward coefficients are
# normalized by the node count and the backward transform is unnormalized.
struct NativeFFT{F,B}
    forward::F
    backward::B
end

function transform_backend(x::Array{T}, z) where {T<:Union{Float32,Float64}}
    dims = ntuple(identity, ndims(x))
    f = FFTW.plan_rfft(x, dims; num_threads=1)
    b = FFTW.plan_brfft(z, size(x, 1), dims; num_threads=1)
    NativeFFT(f, b)
end

forward_raw!(out, plan::NativeFFT, x) = mul!(out, plan.forward, x)
backward_raw!(out, plan::NativeFFT, z) = mul!(out, plan.backward, z)

# Van Loan (Loan1992), Theorem 1.3.3, p. 21. After bit reversal the even
# and odd transforms combine with one root of unity per butterfly.
struct RadixTwo{T}
    reversal::Vector{Int}
    roots::Vector{Complex{T}}
end

function RadixTwo(::Type{T}, n::Int) where {T}
    bits = trailing_zeros(n)
    reversal = [1 + Int(bitreverse(UInt(j)) >> (8sizeof(Int) - bits)) for j in 0:n-1]
    roots = Complex{T}[cispi(-T(2j) / n) for j in 0:n÷2-1]
    RadixTwo(reversal, roots)
end

function radix_two!(x, plan::RadixTwo)
    n = length(x)
    @inbounds for i in 1:n
        j = plan.reversal[i]
        if i < j
            x[i], x[j] = x[j], x[i]
        end
    end
    half = 1
    while half < n
        width = 2half
        stride = n ÷ width
        @inbounds for first in 1:width:n, k in 0:half-1
            i = first + k
            a = x[i]
            b = plan.roots[1 + k * stride] * x[i + half]
            x[i] = a + b
            x[i + half] = a - b
        end
        half = width
    end
    x
end

struct FourierLine{T}
    n::Int
    radix::RadixTwo{T}
    work::Vector{Complex{T}}
    chirp::Vector{Complex{T}}
    kernel::Vector{Complex{T}}
end

function FourierLine(::Type{T}, n) where {T}
    m = ispow2(n) ? n : nextpow(2, 2n - 1)
    radix = RadixTwo(T, m)
    work = zeros(Complex{T}, m)
    chirp = Complex{T}[]
    kernel = Complex{T}[]
    if m != n
        # Bluestein's chirp factorization, Loan1992, pp. 209–210.
        chirp = [cispi(-T(widemul(j, j) % (2n)) / n) for j in 0:n-1]
        kernel = zeros(Complex{T}, m)
        kernel[1] = one(T)
        for j in 1:n-1
            kernel[1+j] = kernel[1+m-j] = conj(chirp[1+j])
        end
        radix_two!(kernel, radix)
        kernel ./= m
    end
    FourierLine(n, radix, work, chirp, kernel)
end

function transform_line!(x, first, stride, line::FourierLine{T}) where {T}
    n, work = line.n, line.work
    @inbounds for j in 1:n
        work[j] = x[first + (j-1)*stride]
    end
    if isempty(line.chirp)
        radix_two!(work, line.radix)
    else
        @inbounds for j in 1:n
            work[j] *= line.chirp[j]
        end
        @inbounds for j in n+1:length(work)
            work[j] = zero(T)
        end
        radix_two!(work, line.radix)
        @. work = conj(work * line.kernel)
        radix_two!(work, line.radix)
        @inbounds for j in 1:n
            work[j] = line.chirp[j] * conj(work[j])
        end
    end
    @inbounds for j in 1:n
        x[first + (j-1)*stride] = work[j]
    end
end

struct GenericFFT{T,D}
    full::Array{Complex{T},D}
    lines::NTuple{D,FourierLine{T}}
end

function transform_backend(x::Array{T,D}, z) where {T,D}
    GenericFFT(similar(x, Complex{T}), ntuple(a -> FourierLine(T, size(x,a)), D))
end

function transform_axes!(plan::GenericFFT)
    x = plan.full
    stride = 1
    for line in plan.lines
        block = stride * line.n
        for first in 1:block:length(x), offset in 0:stride-1
            transform_line!(x, first + offset, stride, line)
        end
        stride = block
    end
end

function forward_raw!(out, plan::GenericFFT, x)
    copyto!(plan.full, x)
    transform_axes!(plan)
    @inbounds for I in CartesianIndices(out)
        out[I] = plan.full[I]
    end
    out
end

function backward_raw!(out, plan::GenericFFT{T,D}, z) where {T,D}
    full = plan.full
    @inbounds for I in CartesianIndices(full)
        if I[1] <= size(z, 1)
            full[I] = conj(z[I])
        else
            reflected = CartesianIndex(ntuple(a -> mod(1 - I[a], size(full,a)) + 1, Val(D)))
            full[I] = z[reflected]
        end
    end
    transform_axes!(plan)
    @. out = real(full)
    out
end

mutable struct RealTransforms{T,D,B}
    backend::B
    invnodes::T
    scratch::Array{Complex{T},D}
    forward::Int
    backward::Int
end

packed_size(sizes) = ntuple(i -> i == 1 ? sizes[1] ÷ 2 + 1 : sizes[i], length(sizes))

function RealTransforms(::Type{T}, sizes) where {T}
    x = zeros(T, sizes)
    z = zeros(Complex{T}, packed_size(sizes))
    RealTransforms(transform_backend(x, z), inv(T(length(x))), z, 0, 0)
end

function forward!(out, fft::RealTransforms, x)
    forward_raw!(out, fft.backend, x)
    out .*= fft.invnodes
    fft.forward += 1
    out
end

# A multidimensional FFTW complex-to-real plan may consume its input.
function backward!(out, fft::RealTransforms, disposable)
    backward_raw!(out, fft.backend, disposable)
    fft.backward += 1
    out
end
