# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""Leading deep-water temporal growth. The sideband offset μ is a fraction of carrier wavenumber."""
function benjamin_feir(ε, μ; omega=one(ε))
    ε >= 0 && omega > 0 || throw(ArgumentError("nonnegative steepness and positive frequency required"))
    # Benjamin1967a, (53)-(54), pp. 427-428: their frequency offset δ = |μ|/2
    # to leading order. This is a growth rate for amplitude, not for energy.
    δ = abs(μ)/2
    return omega*δ*sqrt(max(zero(δ),2ε^2-δ^2))/2
end

# McLean1982, (4)-(5); Deconinck2011, (4.3)-(4.13); Deconinck2006, (14)-(19).
# H = x_α δη and v is the trace of the Eulerian perturbation potential on the
# undisturbed Stokes surface. Linearizing in its moving frame gives
# H_t = -∂α(AH) + G_strip v, v_t = -A ∂α v - bH,
# A = (u-c)/x_α, b = (1+A∂αw)/x_α. Here the gravity and carrier wavenumber are one.
# Bloch multiplication shifts ∂α to i(j+μ). Writing v=i s and λ=iγ gives
# the real matrix below, since A and b are even about the crest.
function hill_matrix(wave::StokesWave{T}, μ, cutoff, samples) where T
    cutoff >= 2 && samples > 4cutoff && samples >= 2length(wave.cosine) ||
        throw(ArgumentError("resolve the base wave and both sides of the Hill convolution"))
    grid = FourierGrid(T,samples)
    c = vcat(zero(T),wave.cosine,zeros(T,samples÷2-length(wave.cosine)))
    cx = copy(c)
    cx[1] = 1
    for m in 1:length(wave.cosine)
        cx[m+1] *= m/tanh(m*wave.strip)
    end
    xa = cosine_grid(grid,cx)
    za = cosine_grid(grid,c; derivative=true)
    adv = -wave.speed ./ (xa.^2 .+ za.^2)
    vertical = adv .* za
    freq = vcat(0:samples÷2-1,0,-samples÷2+1:-1)
    wa = real.(fourier(grid, (im .* freq) .* fourier(grid,vertical); inverse=true))
    pressure = (1 .+ adv .* wa) ./ xa
    A = real.(fourier(grid,adv)) ./ samples
    B = real.(fourier(grid,pressure)) ./ samples
    modes = -cutoff:cutoff
    n = length(modes)
    mat = zeros(T,2n,2n)
    for (i,l) in enumerate(modes), (j,m) in enumerate(modes)
        ij = mod(l-m,samples)+1
        mat[i,j] = -(l+μ)*A[ij]
        mat[i+n,j] = B[ij]
        mat[i+n,j+n] = -(m+μ)*A[ij]
    end
    for (i,l) in enumerate(modes)
        p = abs(l+μ)
        mat[i,i+n] = iszero(p) ? zero(T) : p*tanh(p*wave.strip)
    end
    return mat
end

"""Longitudinal Benjamin–Feir eigenvalue λ in the moving frame (k=g=1).

The returned mode lies in the carrier-sideband frequency window. Truncation
error is assessed by independently increasing the Hill cutoff and base grid.
"""
function hill_growth(wave::StokesWave{T}, μ::Real; cutoff=18,
                     samples=nextpow(2,max(2length(wave.cosine),8cutoff+1)), with_mode=false) where T
    direction = sign(T(μ))
    μ = abs(T(μ))
    0 < μ <= 1/2 || throw(ArgumentError("use a nonzero Floquet offset up to one half"))
    mat = hill_matrix(wave,μ,cutoff,samples)
    # The flat-state carrier sidebands collide near the moving-frame group
    # frequency. Isolate this branch from higher-frequency resonances.
    E = eigen(Float64.(mat))
    candidates = findall(z -> 0 < real(z) < Float64(μ*wave.speed), E.values)
    isempty(candidates) && error("the carrier sidebands are outside the frequency window")
    idx = candidates[argmin(imag.(E.values[candidates]))]
    γ = Complex{T}(E.values[idx])
    v = Complex{T}.(E.vectors[:,idx])
    # Binary64 only locates the branch. Refine the eigenpair with bordered
    # Newton iterations in the requested arithmetic, fixing its largest entry.
    pivot = argmax(abs.(v))
    v ./= v[pivot]
    n = length(v)
    scale = max(one(T),opnorm(mat,Inf))
    for _ in 1:12
        residual = mat*v-γ*v
        defect = norm(residual,Inf)/(scale*norm(v,Inf))
        if defect <= 16eps(one(T))
            λ = im*γ
            values = (; growth=real(λ), frequency=direction*imag(λ), residual=defect)
            with_mode || return values
            last = 2cutoff+1
            H, potential = v[1:last], im .* v[last+1:end]
            if direction < 0
                H, potential = conj.(reverse(H)), conj.(reverse(potential))
            end
            return (; values..., mu=direction*μ, cutoff, H, potential)
        end
        jac = zeros(Complex{T},n+1,n+1)
        jac[1:n,1:n] .= mat
        for i in 1:n
            jac[i,i] -= γ
        end
        jac[1:n,end] .= -v
        jac[end,pivot] = 1
        correction = jac \ vcat(-residual,zero(γ))
        v .+= correction[1:n]
        γ += correction[end]
    end
    error("Hill eigenpair did not converge in the requested precision")
end

"""Complex surface perturbations at physical x for a mode from hill_growth(...; with_mode=true).

Multiply the field by exp(λt) and take its real part to obtain the growing
solution in the moving frame.
"""
function hill_perturbation(wave::StokesWave{T}, mode, x) where T
    p = surface_point(wave,T(x))
    α = p.alpha+(x-p.x)
    phase = [cis((j+mode.mu)*α) for j in -mode.cutoff:mode.cutoff]
    η = sum(mode.H .* phase)/p.xa
    ψ = sum(mode.potential .* phase)+p.w*η
    return (; eta=η, psi=ψ)
end
