# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The Fourier basis solves F'' = κ²F, F(0) = 1 and F'(-h) = 0.
function surface_factors(κ, η, depth)
    depth > 0 || throw(DomainError(depth, "positive depth required"))
    η >= -depth || throw(DomainError(η, "surface below the bed"))
    iszero(κ) && return (one(κ*η), zero(κ*η))
    leading = exp(κ*η)
    isinf(depth) && return (leading, κ*leading)
    # Factoring out exp(κη) avoids overflow at large κh and gives zero at the bed.
    distance = 2κ*(η + depth)
    base = leading / (1 + exp(-2κ*depth))
    return (base*(1 + exp(-distance)), -κ*base*expm1(-distance))
end

# Clamond2018b, p. 495, gives c₀² = (g/κ)tanh(κh). With ω = κc₀,
# the two linear surface conditions determine the potential and its phase.
"""Linear elevation, surface potential and velocity at (x,t)."""
function linear_wave(k::NTuple{D}, x::NTuple{D}, t; amplitude, depth, g=one(amplitude),
                     phase=zero(amplitude), standing=false) where D
    T = float(promote_type(typeof(amplitude),typeof(depth),typeof(g),eltype(k),eltype(x),typeof(t),typeof(phase)))
    κ = sqrt(sum(abs2,T.(k)))
    κ > 0 && g > 0 || throw(ArgumentError("a nonzero wave vector and positive gravity are required"))
    fz = κ*tanh(κ*depth)
    ω = sqrt(g*κ*tanh(κ*depth))
    θ = sum(T.(k) .* T.(x)) + T(phase)
    scale = amplitude*g/ω
    if standing
        s, c = sincos(θ)
        st, ct = sincos(ω*t)
        η = amplitude*c*ct
        ψ = -scale*c*st
        horizontal = scale*s*st
    else
        s, c = sincos(θ - ω*t)
        η = amplitude*c
        ψ = scale*s
        horizontal = scale*c
    end
    return (; eta=η, psi=ψ, eta_t=standing ? -amplitude*ω*c*st : amplitude*ω*s, u=map(ki -> ki*horizontal, k), w=fz*ψ, omega=ω)
end

"""Period means in the linear theory, with energy and momentum through quadratic order."""
function linear_invariants(k::NTuple{D}; amplitude, depth, g=one(amplitude), standing=false) where D
    T = float(promote_type(typeof(amplitude),typeof(depth),typeof(g),eltype(k)))
    κ = sqrt(sum(abs2,T.(k)))
    κ > 0 && depth > 0 && g > 0 || throw(ArgumentError("positive wave number, depth and gravity required"))
    ω = sqrt(g*κ*tanh(κ*depth))
    energy = g*amplitude^2/(standing ? 4 : 2)
    return (; mass=zero(energy), energy, momentum=map(ki -> standing ? zero(energy) : ki*energy/ω, k))
end

"""One horizontal Fourier term (cosine and sine amplitudes of the potential at z=0)."""
struct HarmonicMode{D,K,T}
    k::NTuple{D,K}
    cosine::T
    sine::T
    function HarmonicMode(k::NTuple{D,K}, cosine::Real, sine::Real) where {D,K}
        a, b = promote(cosine,sine)
        new{D,K,typeof(a)}(k,a,b)
    end
end

"""A graph mean + amplitude*cos(q⋅x + phase) on the torus of side 2π."""
struct CosineGraph{D,T}
    mean::T
    amplitude::T
    q::NTuple{D,Int}
    phase::T
    function CosineGraph(mean::Real, amplitude::Real, q::NTuple{D,Int}, phase::Real=zero(amplitude)) where D
        any(!iszero, q) || throw(ArgumentError("the graph wave vector must be nonzero"))
        y, a, θ = promote(mean,amplitude,phase)
        new{D,typeof(y)}(y,a,q,θ)
    end
end

function graph_surface(graph::CosineGraph, x)
    T = float(promote_type(typeof(graph.phase),eltype(x)))
    s, c = sincos(sum(graph.q .* T.(x)) + graph.phase)
    return (graph.mean + graph.amplitude*c, map(q -> -graph.amplitude*q*s, graph.q))
end

"""Return the trace, surface velocities and flux on a prescribed graph."""
function surface_trace(modes, x::NTuple{D}, η, slope, depth) where D
    isempty(modes) && throw(ArgumentError("supply at least one harmonic mode"))
    T = float(promote_type(typeof(first(modes).cosine),eltype(first(modes).k),typeof(η),eltype(x),typeof(depth)))
    φ = zero(T)
    u = ntuple(_ -> φ, D)
    w = φ
    for m in modes
        length(m.k) == D || throw(DimensionMismatch())
        κ = sqrt(sum(abs2,T.(m.k)))
        f, fz = surface_factors(κ, η, depth)
        s, c = sincos(sum(T.(m.k) .* T.(x)))
        a = m.cosine*c + m.sine*s
        b = (m.sine*c - m.cosine*s)*f
        φ += a*f
        u = u .+ m.k .* b
        w += a*fz
    end
    return (; eta=η, psi=φ, gradpsi=u .+ w .* slope, u, w, flux=w-sum(u .* slope))
end

"""Exact integrands per horizontal area for any smooth graph, from Green's identity.

Their period averages give excess mass, kinetic and gravitational energies and
horizontal impulse. Pass the result of surface_trace at the same physical point.
"""
function invariant_densities(trace, slope; g=one(trace.eta))
    kinetic = trace.psi*trace.flux/2
    potential = g*trace.eta^2/2
    return (; mass=trace.eta, kinetic, potential, energy=kinetic+potential,
            momentum=map(s -> -trace.psi*s, slope))
end

# The positive power series of I_n(|x|) bounds its omitted tail by a geometric
# series once the successive term ratio is below one half.
function besseli_integer(n, x)
    a = abs(x)/2
    term = one(a)
    for j in 1:n
        term *= a/j
    end
    result = term
    for j in 1:10000
        ratio = a^2/(j*(n+j))
        term *= ratio
        result += term
        isfinite(result) || error("Bessel series overflow, use a wider exponent range")
        if ratio <= 1/2 && abs(term)*ratio <= eps(one(result))*abs(result)/2
            return x < 0 && isodd(n) ? -result : result
        end
    end
    error("Bessel series did not converge")
end

# The horizontal average of exp(i m⋅x + b cos(q⋅x + θ)) only sees m = l q.
function graph_moment(m, q, θ, b)
    j = findfirst(!iszero, q)
    l, remainder = divrem(m[j], q[j])
    if !iszero(remainder) || m != l .* q
        return zero(complex(b))
    end
    return besseli_integer(abs(l), b)*cis(-l*θ)
end

# Express each cosine/sine term as travelling complex exponentials at the mean
# height of the graph. The reflected exponential enforces the Neumann bed.
function exponential_terms(modes, graph, depth, ::Type{T}) where T
    D = length(graph.q)
    terms = Tuple{NTuple{D,Int},T,Complex{T}}[]
    for mode in modes
        all(isinteger, mode.k) || throw(ArgumentError("integer wave vectors required on the 2π torus"))
        k = Int.(mode.k)
        κ = sqrt(T(sum(abs2, k)))
        if iszero(κ)
            push!(terms, (k, zero(T), Complex{T}(mode.cosine)))
            continue
        end
        c = complex(T(mode.cosine), -T(mode.sine))/2
        denominator = 1 + exp(-2κ*depth)
        for sign in (1, -1)
            a = sign == 1 ? c : conj(c)
            push!(terms, (sign .* k, κ, a*exp(κ*graph.mean)/denominator))
            if isfinite(depth)
                push!(terms, (sign .* k, -κ, a*exp(-κ*(2depth+graph.mean))/denominator))
            end
        end
    end
    return terms
end

"""Exact period means for the manufactured cosine graph, evaluated by a Bessel series.

Green's identity gives K = mean(ψGψ)/2. Horizontal integration by parts gives
P = -mean(ψ∇η). The fluid mass is the excess above still water, for unit density.
"""
function manufactured_invariants(modes, graph::CosineGraph{D}, depth; g=one(graph.mean)) where D
    depth > 0 && graph.mean-abs(graph.amplitude) > -depth || throw(DomainError(depth, "graph crosses bed"))
    T = promote_type(typeof(float(graph.mean)), typeof(float(g)), typeof(first(modes).cosine))
    terms = exponential_terms(modes, graph, depth, T)
    q, θ, a = graph.q, graph.phase, graph.amplitude
    moment(k,b) = graph_moment(k,q,θ,b*a)
    sine(k,b) = (cis(θ)*moment(k .+ q,b) - cis(-θ)*moment(k .- q,b))/(2im)
    p = zeros(T,D)
    kinetic = zero(T)
    for (k,r,c) in terms
        p .+= real(c*a*sine(k,r)) .* q
        for (j,s,d) in terms
            m, b = k .+ j, r+s
            slope_term = im*a*sum(j .* q)*sine(m,b)
            kinetic += real(c*d*(s*moment(m,b)+slope_term))/2
        end
    end
    potential = g*(graph.mean^2 + a^2/2)/2
    return (; mass=graph.mean, kinetic, potential, energy=kinetic+potential, momentum=Tuple(p))
end
