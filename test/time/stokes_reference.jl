# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Integrate in conformal coordinates to project the independent physical
# travelling wave onto the retained modes, without sampling aliasing.
function projected_stokes(wave, K; quadrature=128)
    T = typeof(wave.speed)
    η, ψ = zeros(Complex{T},K+1),zeros(Complex{T},K+1)
    for j in 0:quadrature-1
        point = References.conformal_surface(wave,2T(pi)*j/quadrature)
        phase = cis(-point.x)
        weight = complex(point.xa/quadrature)
        for k in 0:K
            η[k+1] += point.z*weight
            ψ[k+1] += point.phi*weight
            weight *= phase
        end
    end
    # Reflection fixes the real/imaginary parity. Both physical means vanish.
    η .= real.(η)
    ψ .= im .* imag.(ψ)
    η[1] = ψ[1] = 0
    WaveState(η,ψ)
end

# Independent Taylor solution of the order-two Fourier Galerkin equations.
# The product kernels follow from G₁ψ = −G₀(ηG₀ψ) − ∂ₓ(η∂ₓψ) and
# Nψ = ((G₀ψ)²−ψₓ²)/2. Retain both frequency signs after every full product.
function reference_series(u::WaveState{T},depth; degree=40) where T
    K = length(u.eta)-1
    η = zeros(Complex{T},2K+1,degree+1)
    ψ = similar(η)
    idx(k) = k+K+1
    d(k) = k==0 ? zero(T) : abs(k)*tanh(abs(k)*depth)
    for k in -K:K
        η[idx(k),1] = k<0 ? conj(u.eta[1-k]) : u.eta[1+k]
        ψ[idx(k),1] = k<0 ? conj(u.psi[1-k]) : u.psi[1+k]
    end
    for n in 0:degree-1, k in -K:K
        a, b = d(k)*ψ[idx(k),n+1],-η[idx(k),n+1]
        for j in max(-K,k-K):min(K,k+K)
            l = k-j
            wη = k*j-d(k)*d(j)
            wψ = (l*j+d(l)*d(j))/2
            for m in 0:n
                a += wη*η[idx(l),m+1]*ψ[idx(j),n-m+1]
                b += wψ*ψ[idx(l),m+1]*ψ[idx(j),n-m+1]
            end
        end
        η[idx(k),n+2],ψ[idx(k),n+2] = a/(n+1),b/(n+1)
    end
    η[K+1:end,:],ψ[K+1:end,:]
end

function series_value(series,t; terms=size(series[1],2))
    fields = map(series) do a
        v = copy(a[:,terms])
        for j in terms-1:-1:1
            @views @. v = v*t + a[:,j]
        end
        v
    end
    WaveState(fields...)
end

function translated_wave(u,c,t)
    factors = [cis(-k*c*t) for k in 0:length(u.eta)-1]
    WaveState(u.eta.*factors,u.psi.*factors)
end

wave_error(a,b) = max(maximum(abs,a.eta-b.eta),maximum(abs,a.psi-b.psi))
wave_norm(u) = max(maximum(abs,u.eta),maximum(abs,u.psi))
copy_state(u) = WaveState(copy(u.eta),copy(u.psi))
