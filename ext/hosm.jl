# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

hosm_size(p) = (p.domain.sizes[1], get(p.domain.sizes, 2, 1))

struct HOSMFields{T,D}
    metres::T
    seconds::T
    traces::Vector{Array{Complex{T},D}}
    folded::Array{Complex{T},D}
    eta::Array{T,D}
    psi::Array{T,D}
    phi::Array{T,D}
end

function HOSMFields(p::HOSProblem{T}, length_scale, time_scale) where T
    l, s = T(length_scale), T(time_scale)
    isfinite(l) && l > 0 && isfinite(s) && s > 0 ||
        throw(ArgumentError("HOSM length_scale and time_scale must be finite and positive"))
    isapprox(p.gravity*l/s^2, T(981//100); rtol=8eps(T)) ||
        throw(ArgumentError("HOSM requires SI gravity 9.81 m/s^2, but gravity*length_scale/time_scale^2 = $(p.gravity*l/s^2) (got gravity=$(p.gravity), length_scale=$length_scale, time_scale=$time_scale; for dimensionless gravity=1 set length_scale=9.81, time_scale=1.0)"))
    isfinite(l^2/s) && l^2/s > 0 && all(isfinite,p.domain.lengths .* l) &&
        (isinf(p.depth) || isfinite(p.depth*l)) || throw(ArgumentError("HOSM conversion out of range"))
    dims = velocity_grid(p).spectral_size
    traces = [zeros(Complex{T}, dims) for i in 1:p.order]
    eta = zeros(T, p.domain.sizes)
    HOSMFields(l, s, traces, zeros(Complex{T}, p.domain.spectral_size), eta, similar(eta), similar(eta))
end

function write_grid(file, p, w)
    nx, ny = hosm_size(p)
    T = eltype(p.domain)
    x = (0:nx-1) .* (p.domain.lengths[1]/nx * w.metres)
    y = ny == 1 ? T[0] : (0:ny-1) .* (p.domain.lengths[2]/ny * w.metres)
    g = create_group(file, "grid")
    g["x"] = [xi for yi in y, xi in x]
    g["y"] = [yi for yi in y, xi in x]
    a = attrs(file)
    a["length_scale"], a["time_scale"] = w.metres, w.seconds
    a["depth"], a["gravity"] = p.depth * w.metres, p.gravity * w.metres/w.seconds^2
end

# Fourier modes separated by a grid size agree at every output node. Fold
# all trace harmonics onto those nodes, including both signed representatives
# when they coincide at zero or at a Nyquist mode of the coarser grid.
@inline function add_mode!(folded, sizes, k, value)
    i = mod(k[1], sizes[1]) + 1
    if i <= size(folded, 1)
        I = ntuple(a -> mod(k[a], sizes[a]) + 1, length(sizes))
        folded[I...] += value
    end
end

function plane_potential!(w, p, u)
    p.order == 1 && return copyto!(w.phi, w.psi)
    grid = velocity_grid(p)
    flat_traces!(w.traces, p, u)
    total = first(w.traces)
    for j in 2:p.order
        total .+= w.traces[j]
    end
    fill!(w.folded, 0)
    for I in CartesianIndices(total)
        k = ntuple(a -> grid.modes[a][I[a]], ndims(total))
        add_mode!(w.folded, p.domain.sizes, k, total[I])
        if !iszero(k[1]) && !HOS.isnyquist(k[1], grid.sizes[1])
            add_mode!(w.folded, p.domain.sizes, .-k, conj(total[I]))
        end
    end
    physical!(w.phi, p, w.folded)
end

function physical_fields!(w, p, u)
    physical!(w.eta, p, u.eta)
    physical!(w.psi, p, u.psi)
    plane_potential!(w, p, u)
    w.eta .*= w.metres
    potential_scale = w.metres^2 / w.seconds
    w.psi .*= potential_scale
    w.phi .*= potential_scale
    all(a -> all(isfinite,a),(w.eta,w.psi,w.phi)) || throw(ArgumentError("nonfinite HOSM fields"))
    map(a -> reshape(a, hosm_size(p)), (w.eta, w.psi, w.phi))
end
