# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export VariableBedHOSProblem, visco_potential_damping, bed_potential!

_vb_real(x, name) =
    x isa Real && !(x isa Bool) || throw(ArgumentError("$name must be a real number, not Bool"))

function bed_parameters(T, depth, gravity, density, viscosity, surface_tension)
    _vb_real(depth, "depth")
    _vb_real(gravity, "gravity")
    _vb_real(density, "density")
    _vb_real(viscosity, "viscosity")
    _vb_real(surface_tension, "surface tension")
    depth > 0 || throw(ArgumentError("depth must be positive"))
    gravity > 0 || throw(ArgumentError("gravity must be positive"))
    density > 0 || throw(ArgumentError("density must be positive"))
    viscosity >= 0 || throw(ArgumentError("viscosity must be nonnegative"))
    surface_tension >= 0 || throw(ArgumentError("surface tension must be nonnegative"))
    h, g, ρ, ν, σ = T(depth), T(gravity), T(density), T(viscosity), T(surface_tension)
    h > 0 && (isfinite(h) || isinf(depth)) ||
        throw(ArgumentError("depth must be positive and representable or Inf"))
    isfinite(g) && g > 0 || throw(ArgumentError("gravity must be finite and positive"))
    isfinite(ρ) && ρ > 0 || throw(ArgumentError("density must be finite and positive"))
    isfinite(ν) && ν >= 0 || throw(ArgumentError("viscosity must be finite and nonnegative"))
    isfinite(σ) && σ >= 0 || throw(ArgumentError("surface tension must be finite and nonnegative"))
    h, g, ρ, ν, σ
end

function bed_decay(k, h, ν, restoring, include_bottom)
    T = typeof(k)
    (iszero(k) || iszero(ν)) && return zero(T)
    surface = 2 * (ν * k) * k
    (!include_bottom || isinf(h)) && return surface
    x = k * h
    # Keep tiny kh and huge kh free of underflow and overflow.
    if x <= sqrt(eps(T)) / 4
        # For small x, tanh(x) ≈ x and k / sinh(2x) ≈ 1 / (2h), so
        # k * sqrt(ν * ω / 2) / sinh(2x) ≈ sqrt(ν/2) * restoring^(1/4) * sqrt(k) / (2 h^(3/4)).
        h_34 = sqrt(h) * sqrt(sqrt(h))
        bottom = (sqrt(ν / 2) * sqrt(sqrt(restoring)) / 2) * (sqrt(k) / h_34)
        return surface + bottom
    end
    e = exp(-2x)
    iszero(e) && return surface
    sr = (4x * e) / (-expm1(-4x))
    tr = tanh(x) / x
    h_34 = sqrt(h) * sqrt(sqrt(h))
    bottom = (sr * sqrt(ν / 2) * sqrt(sqrt(restoring)) * sqrt(sqrt(tr)) / 2) * (sqrt(k) / h_34)
    surface + bottom
end

"""
    visco_potential_damping(k, depth, viscosity; gravity=981//100,
                            surface_tension=0, density=1, include_bottom=true)

Return the amplitude decay rate in inverse seconds for a wave of angular
wavenumber `k ⩾ 0` in radians per metre. Supply positive depth in metres
(or `Inf`), kinematic viscosity `ν` in square metres per second, gravity in
metres per second squared, surface tension `σ` in newtons per metre and density
`ρ` in kilograms per cubic metre. The mean has zero rate.

The local free-surface terms of [Dutykh and Dias (2007)](@cite:DutykhDias2007),
Eqs. (16) and (17), give `2νk²`. The bottom term uses the long-time harmonic
limit of [Dutykh (2009)](@cite:Dutykh2008a), Eq. (22) and Section 4.1.
With `ω² = (g + σk²/ρ) k tanh(kd)`, the rate is
`γ = 2νk² + k √(νω/2) / sinh(2kd)`. Set `include_bottom=false` to omit
the second term, which vanishes in deep water. This weak-viscosity model
keeps the leading boundary-layer attenuation at the inviscid frequency.
It omits the frequency shift and the transient bottom memory integral.
A linear mode of the resulting system decays exactly as `exp(−γt)`.

```jldoctest
julia> using HighOrderSpectral

julia> visco_potential_damping(2, Inf, 1e-6) ≈ 8e-6
true

julia> visco_potential_damping(2, 0.5, 1e-6) > 8e-6
true
```
"""
function visco_potential_damping(k::Real, depth::Real, viscosity::Real;
                                 gravity=981//100, surface_tension=0, density=1,
                                 include_bottom::Bool=true)
    _vb_real(k, "wavenumber")
    k >= 0 || throw(ArgumentError("wavenumber must be nonnegative"))
    T = float(promote_type(typeof(k), typeof(depth), typeof(viscosity),
                           typeof(gravity), typeof(surface_tension), typeof(density)))
    h, g, ρ, ν, σ = bed_parameters(T, depth, gravity, density, viscosity, surface_tension)
    κ = T(k)
    isfinite(κ) && κ >= 0 || throw(ArgumentError("wavenumber must be finite and nonnegative"))
    rate = bed_decay(κ, h, ν, g + (σ / ρ * κ) * κ, include_bottom)
    isfinite(rate) || throw(DomainError(k, "visco-potential damping rate exceeds the representable range in $T"))
    rate
end

# The bottom unknown is Q = ∂z φ_bed(−h)/κ₀, where κ₀ is the padding scale.
# Store the two families of dimensionless vertical derivatives at z = −h.
struct BedTaylor{T,D}
    powers::Vector{Array{T,D}}
    free::Vector{Array{T,D}}
    induced::Vector{Array{T,D}}
    trace::Array{T,D}
    terms::Vector{Array{Complex{T},D}}
    total::Array{Complex{T},D}
    normal::Array{Complex{T},D}
end

function BedTaylor(op, β::Array{Complex{T},D}, h, mb) where {T,D}
    w, fft, s = op.work, op.padded_fft, op.scale
    b = backward!(similar(w.field), fft, lift!(fft.scratch, op.band, β))
    b .*= s
    powers = [b]
    for j in 2:mb
        push!(powers, powers[end] .* b ./ j)
    end
    all(a -> all(isfinite,a), powers) ||
        throw(ArgumentError("bottom powers overflow, reduce the bottom order or relief"))
    lap = op.symbols.lap
    sech_h, trace = similar(lap), similar(lap)
    for i in eachindex(lap)
        k = sqrt(lap[i])
        e = exp(-k * h)
        sech_h[i] = 2e / (1 + e*e)
        trace[i] = iszero(k) ? zero(T) : -tanh(k*h) * (s/k)
    end
    free, induced = [sech_h], [trace]
    scaled_lap = (lap ./ s) ./ s
    mb > 2 && push!(induced, ones(T, size(lap)))
    for j in 3:mb
        isodd(j) && push!(free, free[end] .* scaled_lap)
        j < mb && push!(induced, induced[j-2] .* scaled_lap)
    end
    BedTaylor(powers, free, induced, trace, [similar(w.psi) for _ in 1:mb],
              similar(w.psi), similar(w.psi))
end

"""
    VariableBedHOSProblem(domain; bathymetry, order=3, bottom_order=2,
        depth=nothing, gravity=981//100, density=1, truncation=West(),
        viscosity=0, surface_tension=0)

Evolve periodic surface elevation and surface potential over a fixed bed in
one or two horizontal dimensions. Give `bathymetry` as a positive finite
still-water depth, a nodal array of size `domain.sizes`, or a function
`d(x)` or `d(x,y)`. Coordinates start at zero and exclude the right endpoint.
The reference depth `h` defaults to the mean of these samples. Positive
relief `β = h − d` raises the bed. The free surface is at `z = η` and the
bed at `z = −h + β`. Keep the water column `d + η` positive.

The independent Taylor orders `order = M ⩾ 1` and `bottom_order = M_b ⩾ 1`
follow [Gouin, Ducrozet and Ferrant (2016)](@cite:Gouin2016a), Eqs. (8)–(11)
and (17)–(21). Each surface degree uses the entire bottom expansion, with
the horizontal divergence in [Liu and Yue (1998)](@cite:Liu1998a), Eq. (5.4).
The padded Fourier grid resolves products contributing to the retained band.
Its cost grows with both orders. Use smooth periodic data and check convergence
in both orders and grid size. Positive depth alone does not ensure convergence
of the Taylor series. Use [`bed_potential!`](@ref) to inspect the correction.

The common surface cutoff of [West et al. (1987)](@cite:West1987) conserves
volume and, at zero viscosity, the truncated Hamiltonian in continuous time.
The velocity cutoff `DommermuthYue()` retains the outer products in Eq. (2.8)
of [Dommermuth and Yue (1987)](@cite:Dommermuth1987) and can change both.
A nonuniform bed can exchange horizontal momentum with the water.

Use consistent units, for instance metres, seconds, kilograms, density `ρ`
in kilograms per cubic metre and surface tension `σ` in newtons per metre.
The restoring acceleration is `g + σk²/ρ` in the linear propagator. The
curvature expansion keeps surface degrees through `M`. Positive kinematic
`viscosity` adds [`visco_potential_damping`](@ref) on both fields at depth
`h`. The bed coupling remains in the explicitly integrated force even at
`order=1`. Each calculation needs a separate problem with its own workspace.

```jldoctest
julia> using HighOrderSpectral

julia> d = PeriodicDomain(17, 2pi);

julia> p = VariableBedHOSProblem(d; bathymetry=x -> 1 - cos(2x)/8, gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> evolve!(u, p, 0.1; step=0.01);

julia> iszero(excess_volume(p, u)) && energy(p, u) > 0
true
```
"""
struct VariableBedHOSProblem{T<:AbstractFloat,D,C,H,P} <: B.AbstractWaveProblem{D,T}
    domain::PeriodicDomain{T,D}
    depth::T
    gravity::T
    density::T
    order::Int
    truncation::C
    bottom_order::Int
    viscosity::T
    surface_tension::T
    depths::Array{T,D}
    mean_depth::T
    relief::Array{Complex{T},D}
    restoring::Array{T,D}
    decay::Array{T,D}
    core::H
    spatial::P
    bed::Union{Nothing,BedTaylor{T,D}}
    runner::Threads.Atomic{UInt}
end

function bed_samples(d::PeriodicDomain{T,D}, f) where {T,D}
    a = Array{T}(undef, d.sizes)
    if f isa Real
        _vb_real(f, "bathymetry")
        f > 0 || throw(ArgumentError("bathymetry must give finite positive still-water depths"))
        fill!(a, T(f))
    elseif f isa AbstractArray
        check_size(f, d.sizes)
        for I in CartesianIndices(a)
            v = f[I]
            _vb_real(v, "bathymetry")
            v > 0 || throw(ArgumentError("bathymetry must give finite positive still-water depths"))
            a[I] = T(v)
        end
    else
        dx = d.lengths ./ d.sizes
        for I in CartesianIndices(a)
            x = ntuple(j -> (I[j]-1)*dx[j], Val(D))
            v = f(x...)
            _vb_real(v, "bathymetry")
            v > 0 || throw(ArgumentError("bathymetry must give finite positive still-water depths"))
            a[I] = T(v)
        end
    end
    all(x -> isfinite(x) && x > 0, a) ||
        throw(ArgumentError("bathymetry must give finite positive still-water depths"))
    a
end

function VariableBedHOSProblem(d::PeriodicDomain{T,D}; bathymetry, order::Int=3,
                               bottom_order::Int=2, depth=nothing, gravity=981//100,
                               density=1, truncation::Union{West,DommermuthYue}=West(),
                               viscosity=0, surface_tension=0) where {T,D}
    bottom_order >= 1 || throw(ArgumentError("bottom_order must be at least one"))
    depths = bed_samples(d, bathymetry)
    uniform = all(==(first(depths)), depths)
    mean_depth = uniform ? first(depths) : sum(depths)/length(depths)
    h, g, ρ, ν, σ = bed_parameters(T, something(depth,mean_depth), gravity,
                                   density, viscosity, surface_tension)
    isfinite(h) || throw(ArgumentError("a Taylor expansion at the bed requires finite depth"))
    core = HOSProblem(d; order, depth=h, gravity=g, density=ρ, truncation)
    restoring = @. g + (σ/ρ) * core.base.lap
    decay = @. bed_decay(sqrt(core.base.lap), h, ν, restoring, true)
    all(isfinite,restoring) && all(isfinite,decay) ||
        throw(ArgumentError("nonfinite capillary or viscous multiplier"))
    β = zeros(Complex{T}, d.spectral_size)
    if uniform
        β[1] = h - first(depths)
    else
        forward!(β, core.base_fft, h .- depths)
    end
    op, bed = core.spatial, nothing
    if !all(iszero, β)
        # Each vertical solve can insert M_b bed factors. A degree i
        # velocity has at most i(1+M_b) factors. A surviving frequency v
        # after j of r factors obeys |v| ⩽ min(j,r-j+1)K on each axis.
        # Padding beyond (r+1)K thus covers intermediate derivatives too.
        bands = uniform ? order : positive_product(order, bottom_order, order)
        factor = truncation isa West ? positive_product(1,bands,1) :
                                      positive_product(2,bands,3)
        sizes = pad_sizes(d, factor)
        if sizes != op.grid.sizes
            op = PaddedWorkspace(d, sizes, h, order)
        end
        bed = BedTaylor(op, β, h, bottom_order)
    end
    reset_counts!(core)
    op.padded_fft.forward = op.padded_fft.backward = 0
    VariableBedHOSProblem(d, h, g, ρ, order, truncation, bottom_order, ν, σ,
                          depths, mean_depth, β, restoring, decay, core, op, bed, core.runner)
end

function VariableBedHOSProblem(box::B.PeriodicBoxDomain{D,T}; gravity=box.gravity,
                               density=box.density, kw...) where {D,T}
    VariableBedHOSProblem(PeriodicDomain(box.sizes, box.lengths; T); gravity, density, kw...)
end

function Base.deepcopy_internal(p::VariableBedHOSProblem, dict::IdDict)
    get!(dict,p) do
        VariableBedHOSProblem(deepcopy(p.domain); bathymetry=p.depths, p.depth, p.order,
            p.bottom_order, p.gravity, p.density, p.truncation, p.viscosity, p.surface_tension)
    end
end

function Base.show(io::IO, p::VariableBedHOSProblem{T,D}) where {T,D}
    print(io, "VariableBedHOSProblem{", T, ", ", D, "}(N=")
    _show_tuple(io, p.domain.sizes)
    print(io, ", M=", p.order, ", M_b=", p.bottom_order, ", depth=", _fmt(p.depth),
          ", g=", _fmt(p.gravity), ", ν=", _fmt(p.viscosity),
          ", σ=", _fmt(p.surface_tension), ", ", p.truncation, ")")
end

acquire_workspace!(p::VariableBedHOSProblem) = acquire_workspace!(p.core)
release_workspace!(p::VariableBedHOSProblem) = release_workspace!(p.core)
WaveState(p::VariableBedHOSProblem) = WaveState(p.core)
WaveState(p::VariableBedHOSProblem{T,D}, η::Array{T,D}, ψ::Array{T,D}) where {T,D} =
    WaveState(p.core, η, ψ)
spectrum!(out, p::VariableBedHOSProblem, x) = spectrum!(out, p.core, x)
physical!(out, p::VariableBedHOSProblem, z) = physical!(out, p.core, z)
rhs_evaluations(p::VariableBedHOSProblem) = rhs_evaluations(p.core)
function transform_counts(p::VariableBedHOSProblem)
    f = p.spatial.padded_fft
    (forward=f.forward, backward=f.backward)
end
function reset_counts!(p::VariableBedHOSProblem)
    reset_counts!(p.core)
    f = p.spatial.padded_fft
    f.forward = f.backward = 0
    nothing
end

# Gouin et al. (2016), Eqs. (18)–(21), in divergence form. Laplace's
# equation combines ∇β ⋅ ∇φ and the vertical Taylor term into a single
# divergence, preserving the zero mode exactly. The jth power multiplies
# the (j−1)st vertical derivative from bottom degree n−j.
function bottom_normal!(b::BedTaylor, op, A, degree)
    w, fft, s = op.work, op.padded_fft, op.scale
    fill!(b.total, 0)
    for n in eachindex(b.terms)
        term = b.terms[n]
        fill!(term, 0)
        for j in 1:n
            if j == n
                iseven(j) && continue
                source, symbol = A, b.free[(j+1)÷2]
            else
                source, symbol = b.terms[n-j], b.induced[j]
            end
            @. b.normal = symbol * source
            power = b.powers[j]
            for k in op.symbols.grad
                field = derivative_values!(w.field, op, b.normal, k)
                @. field = (field / s) * power
                z = forward!(fft.scratch, fft, field)
                @. term += im * (k / s) * z
            end
        end
        @inbounds for i in eachindex(term)
            op.degree[i] > degree+n && (term[i] = 0)
        end
        b.total .+= term
    end
    # The bed basis vanishes at z = 0. Its odd derivatives there are
    # powers of −Δ times sech(kh) ∂z φ_bed(−h).
    transfer = b.free[1]
    @. b.normal = transfer * b.total
    b.normal
end

# The surface trace triangle uses A₁ = ψ. Each derivative contributes
# both to A_{i+j} and to W_{i+j−1}. Keep the linear bed contribution
# separately for the interaction representation used by WaveTimeSteppers.
function bed_triangle!(op, b::BedTaylor, u, save_bed=false)
    lift_state!(op,u)
    w, fft, s, m = op.work, op.padded_fft, op.scale, op.order
    if m > 1
        η = backward!(w.powers[1], fft, copyto!(fft.scratch, w.eta))
        η .*= s
        for j in 2:m-1
            previous, current = w.powers[j-1], w.powers[j]
            @. current = previous * η / j
        end
    end
    foreach(a -> fill!(a, 0), w.traces)
    foreach(a -> fill!(a, 0), w.speeds)
    fill!(w.flux, 0)
    for i in 1:m
        degree = i + (i-1) * length(b.terms)
        if i == 1
            A = w.psi
        else
            A = forward!(w.trace, fft, w.traces[i-1])
            @inbounds for k in eachindex(A)
                op.degree[k] > degree && (A[k] = 0)
            end
        end
        normal = bottom_normal!(b, op, A, degree)
        if save_bed
            @. w.flux += b.trace * b.total
        elseif i == 1
            @. w.flux = s * normal
        end
        save_bed && i == m && break
        first_derivative = op.vertical[1]
        @. normal += first_derivative * A
        for j in 1:m-i+1
            if j == 1
                v = backward!(w.field, fft, copyto!(fft.scratch, normal))
            elseif isodd(j)
                v = multiplier_values!(w.field, op, normal, op.vertical[j-1])
            else
                v = multiplier_values!(w.field, op, A, op.vertical[j])
            end
            if i+j <= m
                trace, power = w.traces[i+j-1], w.powers[j]
                @. trace -= power * v
            end
            speed = w.speeds[i+j-1]
            if j == 1
                @. speed += s * v
            else
                previous = w.powers[j-1]
                @. speed += s * previous * v
            end
        end
    end
    w
end

"""
    bed_potential!(out, problem::VariableBedHOSProblem, state)

Fill `out` with the packed Fourier coefficients of `φ_bed(x, −h)`, the
bottom-induced potential at the reference plane. The output has the size
and normalization of `state.psi` and must be stored separately from both
state fields. Units are square metres per second in SI.

The splitting of [Liu and Yue (1998)](@cite:Liu1998a), Eqs. (5.5) and (5.6),
gives `φ_bed(0) = 0`. A bottom derivative `q = ∂z φ_bed(−h)` contributes
`−tanh(kh) q/k` at the reference bed and `sech(kh) q` to the surface
derivative at zero. The mean of `q` vanishes by periodicity. The result sums
all surface and bottom orders of [Gouin et al. (2016)](@cite:Gouin2016a),
Eq. (21). It excludes the incident flat-bed potential. Compare successive
`bottom_order` values with the same reference depth and surface state.

```jldoctest
julia> using HighOrderSpectral

julia> p = VariableBedHOSProblem(PeriodicDomain(17, 2pi);
           bathymetry=x -> 1 - cos(2x)/10, order=1, bottom_order=1);

julia> u = WaveState(p); u.psi[2] = 0.5;

julia> b = bed_potential!(similar(u.psi), p, u);

julia> iszero(b[1]) && abs(b[4]) > 0
true
```
"""
function bed_potential!(out::Array{Complex{T},D}, p::VariableBedHOSProblem{T,D},
                        u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    check_size(out,p.domain.spectral_size)
    disjoint(out,u)
    isnothing(p.bed) && return fill!(out,0)
    guarded(p) do
        w = bed_triangle!(p.spatial, p.bed, u, true)
        restrict!(out,p.spatial.band,w.flux)
    end
end

function surface_velocity!(out::Array{Complex{T},D}, p::VariableBedHOSProblem{T,D},
                           u::WaveState{T,D}) where {T,D}
    isnothing(p.bed) && return surface_velocity!(out,p.core,u)
    check_state(p,u)
    check_size(out,p.domain.spectral_size)
    disjoint(out,u)
    guarded(p) do
        w = bed_triangle!(p.spatial, p.bed, u)
        copyto!(w.field,w.speeds[1])
        for j in 2:p.order
            w.field .+= w.speeds[j]
        end
        project_field!(out,p.spatial,w.field)
    end
end

# Form η_t = (1+|∇η|²) W − ∇η⋅∇ψ. The linear flat flux is part of L.
# The common cutoff also defines G(η)ψ in the kinetic energy for either
# surface truncation, as for the flat HOSProblem.
function bed_flux!(out, op, west)
    w, m = op.work, op.order
    if !west || m >= 2
        @. w.field = -w.cross
        for i in 2:m
            w.field .+= w.speeds[i]
        end
        for i in 1:(west ? m-2 : m)
            speed = w.speeds[i]
            @. w.field += w.slope2 * speed
        end
        w.flux .+= forward!(op.padded_fft.scratch, op.padded_fft, w.field)
    end
    restrict!(out, op.band, w.flux)
    west && (out[1] = 0)
    out
end

function _dirichlet_neumann!(out, p::VariableBedHOSProblem, u)
    isnothing(p.bed) && return _dirichlet_neumann!(out,p.core,u)
    op = p.spatial
    bed_triangle!(op,p.bed,u)
    p.order > 1 && gradients!(op,true)
    bed_flux!(out,op,true)
    @. out += p.core.base.flat * u.psi
    out
end
function dirichlet_neumann!(out::Array{Complex{T},D}, p::VariableBedHOSProblem{T,D},
                            u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    check_size(out,p.domain.spectral_size)
    disjoint(out,u)
    guarded(() -> _dirichlet_neumann!(out,p,u),p)
end

function bed_bernoulli!(out, op, west)
    w, m = op.work, op.order
    west && m == 1 && return fill!(out, 0)
    if west
        # West et al. (1987), Eqs. (12) and (13).
        @. w.field = -w.p2 / 2
        unit = one(eltype(w.field))
        for i in 1:m÷2, j in i:m-i
            a, b = w.speeds[i], w.speeds[j]
            weight = i == j ? unit/2 : unit
            if i+j <= m-2
                @. w.field += weight * a * b * (1 + w.slope2)
            else
                @. w.field += weight * a * b
            end
        end
    else
        fill!(w.moment,0)
        for v in w.speeds
            w.moment .+= v
        end
        @. w.field = ((1 + w.slope2) * w.moment^2 - w.p2) / 2
    end
    project_field!(out,op,w.field)
end


# The same polynomial in s = |∇η|² generates the capillary pressure and
# the surface energy. Its coefficients c_j are those of (1+s)^(−1/2).
function capillary_terms!(op, u, integral)
    w, fft = op.work, op.padded_fft
    lift!(w.eta, op.band, u.eta)
    fill!(w.slope2,0)
    for (a,k) in enumerate(op.symbols.grad)
        slope = derivative_values!(w.p[a], op, w.eta, k)
        @. w.slope2 += slope * slope
    end
    fill!(w.field,0)
    fill!(w.moment,1)
    c = one(eltype(w.field))
    for j in 1:(op.order-1)÷2
        c *= -(2j-1) / oftype(c, 2j)
        w.moment .*= w.slope2
        factor = integral ? c/(j+1) : c
        @. w.field += factor * w.moment
    end
    if integral
        @. w.field = w.slope2 * (1 + w.field) / 2
        return sum(w.field) * prod(op.grid.lengths) / length(w.field)
    end
    # The linear curvature is included in the exact propagator.
    fill!(w.flux,0)
    for (a,k) in enumerate(op.symbols.grad)
        slope = w.p[a]
        @. w.moment = w.field * slope
        z = forward!(fft.scratch, fft, w.moment)
        @. w.flux += im * k * z
    end
    w.flux
end

function _nonlinear_rates!(du, p::VariableBedHOSProblem, u)
    op = p.spatial
    if isnothing(p.bed)
        _nonlinear_rates!(du,p.core,u)
    else
        p.core.force_calls[] += 1
        west = p.truncation isa West
        bed_triangle!(op,p.bed,u)
        (!west || p.order > 1) && gradients!(op,true)
        bed_flux!(du.eta, op, west)
        bed_bernoulli!(du.psi, op, west)
    end
    if !iszero(p.surface_tension) && p.order >= 3
        z = restrict!(p.core.diagnostic, op.band, capillary_terms!(op,u,false))
        @. du.psi += (p.surface_tension / p.density) * z
    end
    du
end
function nonlinear_rates!(du::WaveState{T,D}, p::VariableBedHOSProblem{T,D},
                          u::WaveState{T,D}) where {T,D}
    check_pair(p,du,u)
    guarded(() -> _nonlinear_rates!(du,p,u),p)
end
function rhs!(du::WaveState{T,D}, p::VariableBedHOSProblem{T,D},
              u::WaveState{T,D}) where {T,D}
    nonlinear_rates!(du,p,u)
    @. du.eta += p.core.base.flat * u.psi - p.decay * u.eta
    @. du.psi -= p.restoring * u.eta + p.decay * u.psi
    du
end
residual(p::VariableBedHOSProblem, u::WaveState) = rhs!(WaveState(p),p,u)

B.domain(p::VariableBedHOSProblem) = B.domain(p.core)
B.surface_representation(::VariableBedHOSProblem) = B.GraphSurface()
function B.capabilities(p::VariableBedHOSProblem{T,D}) where {T,D}
    conservative = iszero(p.viscosity) && p.truncation isa West
    B.SolverCapabilities(horizontal_dimension=D, domain_type=typeof(B.domain(p)),
        surface=B.GraphSurface(), variable_bed=true, well_balanced=true,
        surface_tension=true, arbitrary_precision=true, time_reversible=iszero(p.viscosity),
        conserves_energy=conservative,
        conserves_momentum=conservative && isnothing(p.bed) && all(isodd,p.domain.sizes))
end
bathymetry(p::VariableBedHOSProblem) = copy(p.depths)
function bathymetry(p::VariableBedHOSProblem{T,D}, x::Vararg{Real,D}) where {T,D}
    # Evaluate the same real trigonometric interpolant as on the padded
    # grid, splitting each Nyquist endpoint into two half cosines.
    d = p.domain
    coords = ntuple(Val(D)) do a
        _vb_real(x[a], "coordinate")
        v = T(x[a])
        isfinite(v) || throw(ArgumentError("coordinate must be finite"))
        rem(v, d.lengths[a])
    end
    value = zero(T)
    for I in CartesianIndices(p.relief)
        z = p.relief[I]
        for a in 1:D
            θ = coords[a] * d.wavenumbers[a][I[a]]
            if isnyquist(d.modes[a][I[a]],d.sizes[a])
                z *= cos(θ)
            else
                z *= cis(θ)
                a == 1 && I[1] > 1 && (z *= 2)
            end
        end
        value += real(z)
    end
    p.depth - value
end

surface_nodes(p::VariableBedHOSProblem,u::WaveState) = surface_nodes(p.core,u)
surface_elevation(p::VariableBedHOSProblem,u::WaveState) = surface_elevation(p.core,u)
surface_potential(p::VariableBedHOSProblem,u::WaveState) = surface_potential(p.core,u)
function dirichlet_neumann(p::VariableBedHOSProblem{T,D},u::WaveState{T,D}) where {T,D}
    z = if p.truncation isa West
        dirichlet_neumann!(similar(u.eta),p,u)
    else
        rate = nonlinear_rates!(similar(u),p,u)
        @. rate.eta += p.core.base.flat * u.psi
        rate.eta
    end
    physical!(zeros(T,p.domain.sizes),p,z)
end
function normal_velocity(p::VariableBedHOSProblem{T,D},u::WaveState{T,D}) where {T,D}
    f = dirichlet_neumann(p,u)
    metric = ones(T,size(f))
    for k in p.core.base.grad
        s = physical!(similar(f),p,im .* k .* u.eta)
        @. metric += s*s
    end
    @. f /= sqrt(metric)
    f
end

excess_volume(p::VariableBedHOSProblem,u::WaveState) = excess_volume(p.core,u)
volume(p::VariableBedHOSProblem,u::WaveState) =
    p.mean_depth * prod(p.domain.lengths) + excess_volume(p,u)
momentum(p::VariableBedHOSProblem,u::WaveState) = momentum(p.core,u)
function _potential(p::VariableBedHOSProblem,u)
    V = _potential(p.core,u)
    iszero(p.surface_tension) && return V
    V + p.surface_tension * capillary_terms!(p.spatial,u,true)
end
function _kinetic(p::VariableBedHOSProblem,u)
    flux = _dirichlet_neumann!(p.core.diagnostic,p,u)
    p.density * interpolant_pair(p.domain,u.psi,flux)/2
end
function potential_energy(p::VariableBedHOSProblem{T,D},u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    guarded(() -> _potential(p,u),p)
end
function kinetic_energy(p::VariableBedHOSProblem{T,D},u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    guarded(() -> _kinetic(p,u),p)
end
function energy(p::VariableBedHOSProblem{T,D},u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    guarded(() -> _energy(p,u),p)
end
function conserved_quantities(p::VariableBedHOSProblem, u::WaveState)
    check_state(p,u)
    p.truncation isa West || return NamedTuple()
    caps = B.capabilities(p)
    c = (excess_volume=excess_volume(p,u),)
    caps.conserves_energy && (c = (; c...,energy=energy(p,u)))
    c = (; c...,volume=volume(p,u))
    caps.conserves_momentum ? (; c...,momentum=momentum(p,u)) : c
end

function diagnostics(p::VariableBedHOSProblem{T,D},u::WaveState{T,D}) where {T,D}
    # Keep the native high-band monitor in the reference gravity metric.
    d = diagnostics(p.core,u)
    d.finite_input || return (; d...,min_depth=T(NaN))
    K, V, vol = kinetic_energy(p,u), potential_energy(p,u), volume(p,u)
    min_depth = minimum(p.depths .+ surface_elevation(p,u))
    finite = d.finite && all(isfinite,(K,V,K+V,vol,min_depth))
    (; d...,finite,volume=vol,energy=K+V,kinetic_energy=K,potential_energy=V,min_depth)
end
function _vb_wet(p::VariableBedHOSProblem, u::WaveState)
    dmin = minimum(p.depths .+ surface_elevation(p, u))
    isfinite(dmin) && dmin > 0 ||
        throw(DomainError(dmin, "the water column must stay positive at every grid node"))
    nothing
end
function reverse_flow!(u::WaveState,p::VariableBedHOSProblem)
    iszero(p.viscosity) || throw(ArgumentError("time reversal requires zero viscosity"))
    reverse_flow!(u,p.core)
end


# Put the reference dispersion and amplitude decay into a single modal
# block. Scattering couples modes and therefore belongs to the force.
function descriptor(p::VariableBedHOSProblem,a,gauge)
    (; descriptor(p.core,a,gauge)..., bathymetry=copy(p.depths), p.bottom_order,
       p.viscosity, p.surface_tension)
end
function semilinear(p::VariableBedHOSProblem,a,gauge)
    iszero(p.viscosity) || a === nothing ||
        throw(ArgumentError("viscous evolution does not support an adjustment ramp"))
    damping = -p.decay
    L = W.PairLinear(damping,p.core.base.flat,-p.restoring,damping)
    conserved = B.capabilities(p).conserves_energy && a === nothing
    W.SemilinearProblem(HOSForce(p,a),L; energy=conserved ? (x -> invariant(p,x)) : nothing,
                        model=descriptor(p,a,gauge))
end
time_problem(p::VariableBedHOSProblem) = semilinear(p,nothing,false)

_vb_default_method(p::VariableBedHOSProblem) =
    iszero(p.viscosity) ? LawsonCashKarp54() : W.LawsonDP54()

function bed_method(p,method)
    !iszero(p.viscosity) && method isa Relaxation &&
        throw(ArgumentError("energy relaxation requires zero viscosity"))
    unwrap_method(p,method,nothing)
end
function TimeStepper(p::VariableBedHOSProblem{T,D},u::WaveState{T,D};
                     method=_vb_default_method(p),kw...) where {T,D}
    check_state(p,u)
    _vb_wet(p,u)
    m,gauge = bed_method(p,method)
    x = gauge ? GaugeState(u) : u
    s = TimeStepper(semilinear(p,nothing,gauge),x;method=m,kw...)
    gauge ? GaugeStepper(s,x) : s
end
TimeStepper(p::VariableBedHOSProblem;kw...) = TimeStepper(p,WaveState(p);kw...)
TimeStepper(p::VariableBedHOSProblem,m::Union{W.TimeMethod,Relaxation};kw...) =
    TimeStepper(p;method=m,kw...)

function step!(u::WaveState{T,D},p::VariableBedHOSProblem{T,D},dt::Real,
               s::SolverStepper) where {T,D}
    _vb_real(dt, "time step")
    verify_owner(p,s,u)
    _vb_wet(p,u)
    res = with_run(() -> step!(u,s,dt),p)
    _vb_wet(p,u)
    res
end
function step!(u::WaveState{T,D},p::VariableBedHOSProblem{T,D},dt::Real,
               method::Union{W.TimeMethod,Relaxation}=LawsonRK4()) where {T,D}
    _vb_real(dt, "time step")
    isfinite(dt) || throw(ArgumentError("time step must be finite"))
    check_state(p,u)
    _vb_wet(p,u)
    iszero(dt) && return u
    step!(u,p,dt,TimeStepper(p,u;method))
end
function adaptive_step!(u::WaveState{T,D},p::VariableBedHOSProblem{T,D},dt::Real,
                        s::SolverStepper; controller=PIController(),kw...) where {T,D}
    _vb_real(dt, "time step")
    verify_owner(p,s,u)
    _vb_wet(p,u)
    res = with_run(() -> adaptive_step!(u,s,dt;controller,kw...),p)
    _vb_wet(p,u)
    res
end

function peak_period(p::VariableBedHOSProblem{T,D},u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    best, index = zero(T), 0
    for i in eachindex(u.eta)
        G = p.core.base.flat[i]
        iszero(G) && continue
        e = p.domain.weights[i] * (p.restoring[i]*abs2(u.eta[i]) + G*abs2(u.psi[i]))
        if e > best
            best, index = e, i
        end
    end
    iszero(best) && throw(ArgumentError("a still surface has no peak period"))
    p.domain.twopi / sqrt(p.restoring[index] * p.core.base.flat[index])
end
default_tolerances(p::VariableBedHOSProblem,u::WaveState,rtol,period) =
    default_tolerances(p.core,u,rtol,period)

function evolve!(u::WaveState{T,D},p::VariableBedHOSProblem{T,D},
                 span::Union{Real,Tuple{Real,Real}}; method=_vb_default_method(p),
                 period=nothing,adaptive=nothing,step=nothing,rtol=nothing,
                 atol=nothing,first_step=nothing,max_step=nothing,controller=nothing,
                 kw...) where {T,D}
    if span isa Tuple
        _vb_real(span[1], "start time")
        _vb_real(span[2], "end time")
    else
        _vb_real(span, "duration")
    end
    for (nm, val) in (("period", period), ("step", step), ("rtol", rtol),
                      ("first_step", first_step), ("max_step", max_step))
        isnothing(val) || _vb_real(val, nm)
    end
    check_state(p,u)
    finite_wave(u) || throw(DomainError(span,"nonfinite initial wave state"))
    _vb_wet(p,u)
    m,gauge = bed_method(p,method)
    adaptive = something(adaptive,isnothing(step) && W.has_error_estimate(m))
    adaptive && !isnothing(step) && throw(ArgumentError("fixed step conflicts with adaptive evolution"))
    if !adaptive && !all(isnothing,(rtol,atol,max_step,controller))
        throw(ArgumentError("fixed steps do not take adaptive control options"))
    end
    if period === nothing && (adaptive || (isnothing(step) && isnothing(first_step)))
        if all(iszero,Iterators.drop(u.eta,1)) && all(iszero,Iterators.drop(u.psi,1))
            period = max(T(abs(span isa Tuple ? span[2]-span[1] : span)),one(T))
        else
            period = peak_period(p,u)
        end
    end
    P = T(something(period,one(T)))
    isfinite(P) && P > 0 || throw(ArgumentError("period must be finite and positive"))
    res = if adaptive
        r = T(something(rtol,T(1)/10^6))
        floors = absolute_tolerances(atol,p.core,u,r,P)
        cap = T(something(max_step,P/16))
        m isa Relaxation && (cap /= T(11)/10)
        run_wave!(u,p,span,nothing,gauge;method=m,rtol=r,
            atol=gauge ? gauge_floor(floors,T) : floors,
            first_step=something(first_step,P/32),max_step=cap,
            controller=something(controller,PIController()),kw...)
    else
        run_wave!(u,p,span,nothing,gauge;method=m,step=something(step,first_step,P/32),kw...)
    end
    _vb_wet(p,u)
    res
end
function evolve!(u::WaveState{T,D},p::VariableBedHOSProblem{T,D},
                 r::EvolutionRestart{T};kw...) where {T,D}
    gauge = check_restart(p,u,r)
    _vb_wet(p,u)
    haskey(kw,:method) && throw(ArgumentError("resume with the stored method"))
    res = run_wave!(u,p,r,nothing,gauge;kw...)
    _vb_wet(p,u)
    res
end

function time_reversal_check(u::WaveState{T,D},p::VariableBedHOSProblem{T,D},
                             duration::Real;kw...) where {T,D}
    _vb_real(duration, "duration")
    iszero(p.viscosity) || throw(ArgumentError("time reversal requires zero viscosity"))
    any(k -> haskey(kw,k), (:saveat,:stop_after)) &&
        throw(ArgumentError("time reversal requires two complete trajectories"))
    isfinite(duration) || throw(ArgumentError("duration must be finite"))
    check_state(p,u)
    v = copy(u)
    V, E, I = excess_volume(p,u), energy(p,u), momentum(p,u)
    fwd = evolve!(v,p,duration;kw...)
    volume_drift = excess_volume(p,v)-V
    scaled(a,b) = iszero(b) ? a : a/b
    energy_drift = scaled(energy(p,v)-E,E)
    mag(x) = D == 1 ? abs(x) : hypot(x...)
    momentum_drift = scaled(mag(momentum(p,v) .- I),mag(I))
    reverse_flow!(v)
    bwd = evolve!(v,p,fwd.time;kw...)
    reverse_flow!(v)
    error_norm(a,b) = scaled(maximum(abs,a-b),maximum(abs,b))
    eta_error, psi_error = error_norm(v.eta,u.eta), error_norm(v.psi,u.psi)
    (;return_error=max(eta_error,psi_error),eta_error,psi_error,
      energy_drift,volume_drift,momentum_drift,forward_time=fwd.time,backward_time=bwd.time,
      forward_accepted=fwd.accepted,forward_rejected=fwd.rejected,
      backward_accepted=bwd.accepted,backward_rejected=bwd.rejected)
end
