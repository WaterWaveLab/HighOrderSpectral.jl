# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Compact, informative display methods for all public types so that terminal
# output and automated tools see physical summaries instead of raw work arrays.

@inline _fmt(x::AbstractFloat) = sprint(show, x; context=:compact => true)
@inline _fmt(x) = x

function _show_tuple(io::IO, t::Tuple)
    print(io, "(")
    for (i, x) in enumerate(t)
        i > 1 && print(io, ", ")
        print(io, _fmt(x))
    end
    length(t) == 1 && print(io, ",")
    print(io, ")")
end

function Base.show(io::IO, d::PeriodicDomain{T,D}) where {T,D}
    strict = all(isodd, d.sizes)
    print(io, "PeriodicDomain{", T, ", ", D, "}(")
    _show_tuple(io, d.sizes)
    print(io, ", ")
    _show_tuple(io, d.lengths)
    print(io, "; strict_band=", strict, ")")
end

function Base.show(io::IO, ::MIME"text/plain", d::PeriodicDomain{T,D}) where {T,D}
    strict = all(isodd, d.sizes)
    band_note = strict ? "strict odd band, exact momentum symmetry" :
                         "even band, Nyquist mode retained; use odd sizes for exact momentum"
    println(io, "PeriodicDomain{", T, ", ", D, "} (", band_note, ")")
    print(io, "  grid sizes     : "); _show_tuple(io, d.sizes)
    print(io, " -> packed spectrum "); _show_tuple(io, d.spectral_size); println(io)
    print(io, "  box lengths    : "); _show_tuple(io, d.lengths); println(io)
    print(io, "  mode ranges    : ")
    for a in 1:D
        a > 1 && print(io, ", ")
        k = d.sizes[a] ÷ 2
        lo = isodd(d.sizes[a]) ? -k : -(k - 1)
        print(io, a == 1 ? "x" : "y", " in ", lo, ":", k)
    end
end

function Base.show(io::IO, p::HOSProblem{T,D}) where {T,D}
    print(io, "HOSProblem{", T, ", ", D, "}(N=")
    _show_tuple(io, p.domain.sizes)
    print(io, ", M=", p.order, ", depth=", _fmt(p.depth), ", g=", _fmt(p.gravity),
          ", ", p.truncation, ")")
end

function Base.show(io::IO, ::MIME"text/plain", p::HOSProblem{T,D}) where {T,D}
    strict = all(isodd, p.domain.sizes)
    counts = transform_counts(p)
    println(io, "HOSProblem{", T, ", ", D, "}")
    print(io, "  domain         : N="); _show_tuple(io, p.domain.sizes)
    print(io, ", L="); _show_tuple(io, p.domain.lengths)
    println(io, strict ? " (strict odd band)" : " (even band, Nyquist kept)")
    print(io, "  discretization : order M=", p.order, ", truncation=", p.truncation, ", padded=")
    _show_tuple(io, p.padded.sizes); println(io)
    println(io, "  physics        : depth=", _fmt(p.depth), ", gravity=", _fmt(p.gravity))
    println(io, "  counters       : rhs_evaluations=", rhs_evaluations(p),
            ", transforms=(forward=", counts.forward, ", backward=", counts.backward, ")")
    print(io, "  concurrency    : single-task workspace (allocate one HOSProblem per concurrent task)")
end

function Base.show(io::IO, u::WaveState{T,D}) where {T,D}
    ok = finite_wave(u)
    print(io, "WaveState{", T, ", ", D, "}(")
    _show_tuple(io, size(u.eta))
    if ok
        print(io, "; mean_eta=", _fmt(real(u.eta[1])),
              ", max_eta_hat=", _fmt(maximum(abs, u.eta)))
    else
        print(io, "; NONFINITE")
    end
    print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", u::WaveState{T,D}) where {T,D}
    ok = finite_wave(u)
    status = ok ? "all finite" : "CONTAINS NONFINITE VALUES"
    print(io, "WaveState{", T, ", ", D, "} (packed Fourier spectrum, size ")
    _show_tuple(io, size(u.eta))
    println(io, ", ", status, ")")
    println(io, "  mean elevation : ", _fmt(real(u.eta[1])))
    println(io, "  mean potential : ", _fmt(real(u.psi[1])))
    println(io, "  max |eta_hat|  : ", ok ? _fmt(maximum(abs, u.eta)) : NaN)
    print(io,   "  max |psi_hat|  : ", ok ? _fmt(maximum(abs, u.psi)) : NaN)
end
