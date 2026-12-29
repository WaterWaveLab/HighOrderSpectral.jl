# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    West()

Truncate both surface equations at the stated total degree.

The order counts total powers of the two surface fields. The autonomous semidiscrete system is Hamiltonian. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> p.truncation isa West
true
```
"""
struct West end

"""
    DommermuthYue()

Truncate the vertical velocity and retain its complete outer products.

The full products include degrees above the chosen order. The mean elevation can change, even at order one. The vertical expansion follows [Dommermuth and Yue (1987)](@cite:Dommermuth1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> HOSProblem(p.domain; truncation=DommermuthYue()).truncation isa DommermuthYue
true
```
"""
struct DommermuthYue end

mutable struct Cell{T}
    value::T
end
Base.getindex(c::Cell) = c.value
Base.setindex!(c::Cell, v) = (c.value = v)

function positive_product(a::Int, b::Int, extra::Int=0)
    a > (typemax(Int)-extra) ÷ b && throw(OverflowError("grid size overflow"))
    a*b + extra
end

struct TaylorWork{T,D}
    powers::Vector{Array{T,D}}
    traces::Vector{Array{T,D}}
    speeds::Vector{Array{T,D}}
    moment::Array{T,D}
    p::NTuple{D,Array{T,D}}
    slope2::Array{T,D}
    cross::Array{T,D}
    p2::Array{T,D}
    field::Array{T,D}
    eta::Array{Complex{T},D}
    psi::Array{Complex{T},D}
    trace::Array{Complex{T},D}
    flux::Array{Complex{T},D}
end

function TaylorWork(d::PeriodicDomain{T,D}, m) where {T,D}
    field() = zeros(T, d.sizes)
    spec() = zeros(Complex{T}, d.spectral_size)
    TaylorWork([field() for _ in 1:max(1,m-1)], [field() for _ in 2:m],
               [field() for _ in 1:m], field(), ntuple(a -> field(), D),
               field(), field(), field(), field(), spec(), spec(), spec(), spec())
end

struct Propagator{A}
    cosine::A
    upper::A
    lower::A
end

mutable struct TimeWork{T,S,A}
    stage::S
    rate::S
    sum::S
    half::Propagator{A}
    whole::Propagator{A}
    dt::T
end

function TimeWork(d::PeriodicDomain{T}) where {T}
    field() = zeros(T, d.spectral_size)
    propagator() = Propagator(field(), field(), field())
    TimeWork(empty_state(d), empty_state(d), empty_state(d), propagator(), propagator(), T(NaN))
end

struct PaddedWorkspace{T,D,P,S}
    grid::PeriodicDomain{T,D}
    order::Int
    padded_fft::P
    band::Vector{BandEntry{T}}
    symbols::S
    scale::T
    vertical::Vector{Array{T,D}}
    degree::Array{Int,D}
    work::TaylorWork{T,D}
end

function pad_sizes(d::PeriodicDomain{T}, factor) where {T}
    map(d.sizes) do n
        lower = positive_product(factor, n ÷ 2, 1)
        T <: Union{Float32,Float64} ? nextprod((2,3,5,7), lower) : nextpow(2, lower)
    end
end

function PaddedWorkspace(d::PeriodicDomain{T,D}, sizes, h, order) where {T,D}
    padded = PeriodicDomain(sizes, d.lengths; T=T)::PeriodicDomain{T,D}
    symbols = flat_symbols(padded, h)
    # The flat vertical multipliers are E_1 = G_0, E_2 = -Δ,
    # E_{j+2} = (-Δ) E_j (Dommermuth1987, Eq. (2.12)).
    # Match (κ₀ η)^j / j! to E_j / κ₀^j. Never form a dimensional high power.
    scale = max(one(T), sqrt(maximum(symbols.lap)))
    vertical = [symbols.flat ./ scale]
    order >= 2 && push!(vertical, (symbols.lap ./ scale) ./ scale)
    for j in 3:order
        push!(vertical, vertical[2] .* vertical[j-2])
    end
    all(a -> all(isfinite,a),vertical) || throw(ArgumentError("nonfinite vertical symbol"))
    degree = Array{Int}(undef, padded.spectral_size)
    for I in CartesianIndices(degree)
        degree[I] = maximum(ntuple(a -> cld(abs(padded.modes[a][I[a]]), d.sizes[a]÷2), Val(D)))
    end
    PaddedWorkspace(padded, order, RealTransforms(T,sizes), band_map(d,sizes),
                    symbols, scale, vertical, degree, TaylorWork(padded,order))
end

"""
    HOSProblem(domain; order=3, depth=Inf, gravity=981//100, density=1, truncation=West())

Preallocate FFT plans, exact dealiasing workspaces, and flat vertical
multipliers for one HOS water-wave simulation.

Keywords: `order` (`M ⩾ 1`, default `3`), `depth` (`d > 0` or `Inf`, default
`Inf`), `gravity` (finite positive `g`, default exact `981//100 = 9.81`),
`density` (finite positive `ρ`, default `1`), and `truncation` (`West()`,
default consistent Hamiltonian truncation, or `DommermuthYue()`, velocity-only
truncation). Any mutually consistent system of length and time units works
identically.

Concurrency: `HOSProblem` owns mutable scratch buffers and rejects concurrent
calls from multiple tasks or threads; construct a separate `HOSProblem` for
each concurrent task. Fields include `domain`, `padded`, `depth`, `gravity`,
`order`, and `truncation`.

The overload `HOSProblem(box; order=3, truncation=West())` inherits depth, gravity and density from a WaterWaveBase periodic box. Explicit overrides take precedence. The native density defaults to one. With SI lengths and times use kilograms per cubic metre. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> p.density == 1 && p.order == 3
true
```
"""
struct HOSProblem{T<:AbstractFloat,D,C,F,P,S} <: B.AbstractWaveProblem{D,T}
    domain::PeriodicDomain{T,D}
    padded::PeriodicDomain{T,D}
    depth::T
    gravity::T
    density::T
    order::Int
    truncation::C
    base_fft::F
    base::S
    spatial::P
    velocity_size::NTuple{D,Int}
    velocity_work::Cell{Union{Nothing,P}}
    time::TimeWork{T,WaveState{T,D},Array{T,D}}
    diagnostic::Array{Complex{T},D}
    force_calls::Cell{Int}
    busy::Threads.Atomic{Bool}
    runner::Threads.Atomic{UInt}
end

@inline function acquire_workspace!(p::HOSProblem)
    Threads.atomic_cas!(p.busy, false, true) && throw(ArgumentError(
        "HOSProblem is already in use by another concurrent task or thread. " *
        "Allocate one HOSProblem per concurrent task or thread because each problem holds mutable scratch arrays."
    ))
    nothing
end

@inline release_workspace!(p::HOSProblem) = (p.busy[] = false; nothing)

function HOSProblem(d::PeriodicDomain{T,D}; order::Int=3, depth=Inf,
                    gravity=981//100, density=one(T), truncation::Union{West,DommermuthYue}=West()) where {T,D}
    h, g, ρ = T(depth), T(gravity), T(density)
    isfinite(ρ) && ρ > 0 || throw(ArgumentError("density must be finite and positive"))
    isinf(h) && !isinf(depth) && throw(ArgumentError("depth conversion overflow, rescale the lengths"))
    order >= 1 || throw(ArgumentError("HOS order must be at least 1 (got order=$order)"))
    h > 0 || throw(ArgumentError("water depth must be positive or Inf (got depth=$depth)"))
    isfinite(g) && g > 0 || throw(ArgumentError("gravity must be finite and positive (got gravity=$gravity)"))
    # A degree-r product can reach the retained band through an alias only
    # when N ⩽ (r+1)K (West1987, Eqs. (21)–(24), with both endpoints kept).
    # On a surviving path every intermediate frequency v also has 2|v| < N.
    # Its j factors give |v| ⩽ jK and those remaining give |v| ⩽ (r-j+1)K.
    twice = positive_product(2, order)
    factor = truncation isa West ? order+1 : positive_product(2, order, 3)
    sizes = pad_sizes(d,factor)
    spatial = PaddedWorkspace(d,sizes,h,order)
    full_sizes = factor >= twice ? sizes : pad_sizes(d,twice)
    extra = Cell{Union{Nothing,typeof(spatial)}}(nothing)
    HOSProblem(d, spatial.grid, h, g, ρ, order, truncation, RealTransforms(T,d.sizes),
               flat_symbols(d,h), spatial, full_sizes, extra, TimeWork(d),
               zeros(Complex{T}, d.spectral_size), Cell(0), Threads.Atomic{Bool}(false), Threads.Atomic{UInt}(0))
end

function velocity_workspace(p)
    p.velocity_size == p.padded.sizes && return p.spatial
    extra = p.velocity_work[]
    if isnothing(extra)
        extra = PaddedWorkspace(p.domain, p.velocity_size, p.depth, p.order)
        p.velocity_work[] = extra
    end
    extra
end

"""
    velocity_grid(problem)

Return the grid resolving every harmonic of the vertical velocity through degree M.

The vertical expansion follows [Dommermuth and Yue (1987)](@cite:Dommermuth1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> first(velocity_grid(p).sizes) > 2p.order*4
true
```
"""
velocity_grid(p::HOSProblem) = guarded(() -> velocity_workspace(p).grid, p)

WaveState(p::HOSProblem) = empty_state(p.domain)

function WaveState(p::HOSProblem{T,D}, eta::Array{T,D}, psi::Array{T,D}) where {T,D}
    u = WaveState(p)
    spectrum!(u.eta, p, eta)
    spectrum!(u.psi, p, psi)
    u
end

function check_size(x, dims)
    size(x) == dims || throw(DimensionMismatch("expected array size $dims, got $(size(x)) (match domain.sizes for physical arrays or domain.spectral_size for packed spectra)"))
end

"""
    spectrum!(out, problem, x)

Transform physical nodal values `x` (size `problem.domain.sizes`) in place into
Fourier-series normalized packed coefficients `out` (size
`problem.domain.spectral_size`), where `out[1]` is the spatial average. Leaves
`x` untouched and returns `out`.

Use independent problems for concurrent calls. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> spectrum!(u.eta,p,ones(9))[1] ≈ 1
true
```
"""
function spectrum!(out::Array{Complex{T},D}, p::HOSProblem{T,D}, x::Array{T,D}) where {T,D}
    check_size(x, p.domain.sizes)
    check_size(out, p.domain.spectral_size)
    disjoint(out,x)
    guarded(() -> forward!(out, p.base_fft, x), p)
end

"""
    physical!(out, problem, z)

Evaluate a packed Fourier-series normalized spectrum `z` (size
`problem.domain.spectral_size`) in place at the physical grid nodes `out` (size
`problem.domain.sizes`). Leaves `z` untouched and returns `out`.

Use independent problems for concurrent calls. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> physical!(zeros(9),p,u.eta)[1] ≈ 0.02
true
```
"""
function physical!(out::Array{T,D}, p::HOSProblem{T,D}, z::Array{Complex{T},D}) where {T,D}
    check_size(out, p.domain.sizes)
    check_size(z, p.domain.spectral_size)
    disjoint(out,z)
    check_real(p.domain,z)
    guarded(() -> _physical!(out,p,z), p)
end

"""
    transform_counts(problem)

Return `(forward, backward)` cumulative counts of scalar real Fourier
transforms executed on the evolution and full-velocity grids since construction
or the last `reset_counts!(problem)`.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> rhs!(similar(u),p,u);

julia> transform_counts(p).forward > 0
true
```
"""
function transform_counts(p::HOSProblem)
    f = p.spatial.padded_fft
    extra = p.velocity_work[]
    isnothing(extra) && return (forward=f.forward, backward=f.backward)
    (forward=f.forward+extra.padded_fft.forward, backward=f.backward+extra.padded_fft.backward)
end

"""
    rhs_evaluations(problem)

Return the cumulative count of full or nonlinear force evaluations on `problem`
since construction or the last `reset_counts!(problem)`.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> rhs!(similar(u),p,u);

julia> rhs_evaluations(p) == 1
true
```
"""
rhs_evaluations(p::HOSProblem) = p.force_calls[]

"""
    reset_counts!(problem)

Reset `rhs_evaluations(problem)` and `transform_counts(problem)` to zero.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> rhs!(similar(u),p,u); reset_counts!(p);

julia> rhs_evaluations(p) == 0
true
```
"""
function reset_counts!(p::HOSProblem)
    p.force_calls[] = 0
    f = p.spatial.padded_fft
    f.forward = f.backward = 0
    extra = p.velocity_work[]
    if !isnothing(extra)
        extra.padded_fft.forward = extra.padded_fft.backward = 0
    end
    nothing
end

@inline function guarded(f, p)
    acquire_workspace!(p)
    try
        f()
    finally
        release_workspace!(p)
    end
end

@inline function disjoint(a, b)
    Base.mightalias(a,b) && throw(ArgumentError("input and output must have separate storage"))
    nothing
end
function check_real(d::PeriodicDomain{T,D}, z) where {T,D}
    # Rounding of a generic complex transform can leave a small antisymmetric residue.
    ny = D == 1 ? 1 : d.sizes[2]
    for x in 1:(iseven(d.sizes[1]) ? 2 : 1)
        i = x == 1 ? 1 : d.spectral_size[1]
        for j in 1:ny÷2+1
            a, b = z[i,j], conj(z[i,mod(1-j,ny)+1])
            a == b && continue
            isfinite(a) && isfinite(b) || continue  # handled separately by state diagnostics
            abs(a-b) <= 128eps(T)*max(one(T),abs(a),abs(b)) ||
                throw(ArgumentError("non-Hermitian real-transform boundary at ($i,$j)"))
        end
    end
    nothing
end
function check_state(p, u, input=true)
    check_size(u.eta, p.domain.spectral_size)
    check_size(u.psi, p.domain.spectral_size)
    disjoint(u.eta,u.psi)
    if input
        check_real(p.domain,u.eta)
        check_real(p.domain,u.psi)
    end
    nothing
end
disjoint(a, u::WaveState) = (disjoint(a,u.eta); disjoint(a,u.psi))
function check_pair(p, out, u)
    check_state(p,u)
    check_state(p,out,false)
    disjoint(out.eta,u)
    disjoint(out.psi,u)
end
_physical!(out,p,z) = backward!(out, p.base_fft, copyto!(p.base_fft.scratch,z))
finite_wave(u) = all(isfinite,u.eta) && all(isfinite,u.psi)
Base.copy(u::WaveState) = WaveState(copy(u.eta),copy(u.psi))
Base.similar(u::WaveState) = WaveState(similar(u.eta),similar(u.psi))
components(u::WaveState) = (u.eta,u.psi)

function HOSProblem(d::B.PeriodicBoxDomain{D,T}; depth=d.depth, gravity=d.gravity,
                    density=d.density, order=3, truncation=West()) where {D,T}
    HOSProblem(PeriodicDomain(d.sizes,d.lengths; T); depth,gravity,density,order,truncation)
end

function Base.deepcopy_internal(p::HOSProblem{T}, dict::IdDict) where T
    get!(dict,p) do
        d = PeriodicDomain(p.domain.sizes, p.domain.lengths; T)
        HOSProblem(d; p.depth, p.gravity, p.density, p.order, p.truncation)
    end
end
