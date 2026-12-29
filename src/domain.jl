# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    PeriodicDomain(n, length; T=float(typeof(length)))
    PeriodicDomain((nx, ny), (Lx, Ly); T=float(promote_type(typeof(Lx), typeof(Ly))))

Construct a one- or two-dimensional periodic horizontal grid whose first axis
is packed for real Fourier transforms (`spectral_size = (nx ÷ 2 + 1, ...)`).
Nodes start at zero (`j * L / N` for `j = 0:N-1`) and omit the repeated
periodic endpoint.

Choose odd node counts along every axis (for example `33, 65, 129, 257`) to
obtain a strict translation-invariant Fourier band with no Nyquist mode and
exact semi-discrete horizontal momentum conservation. Even counts remain
supported for comparisons with even-grid codes.

Fields: `sizes`, `lengths`, `spectral_size`, `modes`, `wavenumbers`, `weights`
(continuous interpolant Parseval weights in the packed layout).

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> PeriodicDomain(9,2pi).sizes == (9,)
true
```
"""
struct PeriodicDomain{T<:AbstractFloat,D} <: B.AbstractWaveDomain{D,T}
    sizes::NTuple{D,Int}
    lengths::NTuple{D,T}
    spectral_size::NTuple{D,Int}
    modes::NTuple{D,Vector{Int}}
    wavenumbers::NTuple{D,Vector{T}}
    weights::Array{T,D}
    twopi::T
end

isnyquist(k, n) = iseven(n) && abs(k) == n ÷ 2

function PeriodicDomain(sizes::NTuple{D,Int}, lengths::NTuple{D,Real};
                        T::Type{<:AbstractFloat}=float(promote_type(typeof.(lengths)...))) where {D}
    D in (1, 2) || throw(ArgumentError("PeriodicDomain supports 1 or 2 horizontal dimensions (got D=$D)"))
    isconcretetype(T) || throw(ArgumentError("choose a concrete floating-point type for T (got $T)"))
    all(n -> n >= 2, sizes) || throw(ArgumentError("each direction needs at least 2 nodes (got sizes=$sizes; odd sizes such as 33, 65, 129 give exact momentum conservation)"))
    box = T.(lengths)
    all(l -> isfinite(l) && l > 0, box) || throw(ArgumentError("domain lengths must be finite and positive (got lengths=$lengths)"))
    dims = packed_size(sizes)
    modes = ntuple(D) do a
        n = sizes[a]
        [j <= n÷2 ? j : j-n for j in 0:dims[a]-1]
    end
    twopi = 2T(pi)
    k = ntuple(a -> (twopi / box[a]) .* modes[a], D)
    all(v -> all(isfinite,v),k) || throw(ArgumentError("wavenumbers overflow, rescale the lengths"))
    isfinite(prod(box)) && prod(box) > 0 || throw(ArgumentError("domain measure is out of range"))
    weights = zeros(T, dims)
    for I in CartesianIndices(weights)
        kx = modes[1][I[1]]
        weight = iszero(kx) || isnyquist(kx, sizes[1]) ? one(T) : T(2)
        for a in 1:D
            isnyquist(modes[a][I[a]], sizes[a]) && (weight /= 2)
        end
        weights[I] = weight
    end
    PeriodicDomain{T,D}(sizes, box, dims, modes, k, weights, twopi)
end

PeriodicDomain(n::Int, length::Real; kw...) = PeriodicDomain((n,), (length,); kw...)
Base.eltype(::PeriodicDomain{T}) where {T} = T

# A retained Nyquist cosine is the sum of its two signed representatives.
# Negative first-axis modes are implicit in the Hermitian packed layout.
struct BandEntry{T}
    coarse::Int
    fine::Int
    reflected::Int
    share::T
end

function band_map(d::PeriodicDomain{T,D}, fine_sizes) where {T,D}
    entries = BandEntry{T}[]
    fine = LinearIndices(packed_size(fine_sizes))
    coarse = LinearIndices(d.spectral_size)
    for I in CartesianIndices(d.spectral_size)
        kx = I[1] - 1
        xsplits = isnyquist(kx, d.sizes[1])
        ky = D == 2 ? d.modes[2][I[2]] : 0
        ysplits = D == 2 && isnyquist(ky, d.sizes[2])
        share = inv(T(2)^(Int(xsplits) + Int(ysplits)))
        for sign in 1:(ysplits ? 2 : 1)
            y = sign == 1 ? ky : -ky
            j = D == 1 ? fine[1+kx] : fine[1+kx, 1+mod(y, fine_sizes[2])]
            mirror = D == 1 ? j : fine[1+kx, 1+mod(-y, fine_sizes[2])]
            push!(entries, BandEntry(coarse[I], j, xsplits ? mirror : 0, share))
        end
    end
    entries
end

function lift!(fine, entries, coarse)
    fill!(fine, 0)
    @inbounds for e in entries
        fine[e.fine] = coarse[e.coarse] * e.share
    end
    fine
end

function restrict!(coarse, entries, fine)
    fill!(coarse, 0)
    @inbounds for e in entries
        value = fine[e.fine]
        if !iszero(e.reflected)
            value += conj(fine[e.reflected])
        end
        coarse[e.coarse] += value
    end
    coarse
end

function flat_symbols(d::PeriodicDomain{T,D}, depth) where {T,D}
    lap = zeros(T, d.spectral_size)
    flat = similar(lap)
    grad = ntuple(a -> similar(lap), D)
    for I in CartesianIndices(lap)
        k = ntuple(a -> d.wavenumbers[a][I[a]], Val(D))
        κ = D == 1 ? abs(k[1]) : hypot(k[1],k[2])
        lap[I] = sum(abs2, k)
        flat[I] = isinf(depth) ? κ : κ * tanh(κ * depth)
        for a in 1:D
            grad[a][I] = isnyquist(d.modes[a][I[a]], d.sizes[a]) ? zero(T) : k[a]
        end
    end
    all(isfinite, lap) && all(isfinite, flat) || throw(ArgumentError("flat symbols overflow, rescale the lengths"))
    (; flat, lap, grad)
end

"""
    WaveState(problem)
    WaveState(problem, eta_samples, psi_samples)
    WaveState(eta_spectrum, psi_spectrum)

Store the Fourier-series normalized spectra `eta` and `psi` on the domain's
packed real-transform layout (`eta[1]` is the spatial mean elevation; a cosine
`a * cos(k_m * x)` at interior mode `m` has `eta[m + 1] = a / 2`).

Passing real nodal arrays `eta_samples` and `psi_samples` transforms them
automatically via `spectrum!` and enforces all Hermitian real-field symmetries.
Passing raw complex spectra directly requires zero imaginary parts on the mean
and Nyquist modes and conjugate symmetry on the `kx = 0` column in 2D.

Elevation is positive upwards in metres. Potential has units of square metres per second. Both arrays must have independent storage. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> size(u.eta) == (5,) && isreal(u.eta[1])
true
```
"""
struct WaveState{T<:AbstractFloat,D} <: B.AbstractWaveState{D,T}
    eta::Array{Complex{T},D}
    psi::Array{Complex{T},D}
    function WaveState(eta::Array{Complex{T},D}, psi::Array{Complex{T},D}) where {T<:AbstractFloat,D}
        size(eta) == size(psi) || throw(DimensionMismatch("eta and psi spectra must have identical sizes (got $(size(eta)) and $(size(psi)))"))
        Base.mightalias(eta, psi) && throw(ArgumentError("elevation and potential require separate arrays (do not alias eta and psi)"))
        new{T,D}(eta, psi)
    end
end

empty_state(d::PeriodicDomain{T}) where {T} =
    WaveState(zeros(Complex{T}, d.spectral_size), zeros(Complex{T}, d.spectral_size))
