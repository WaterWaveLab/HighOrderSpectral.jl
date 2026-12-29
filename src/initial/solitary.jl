# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The exponential tail is the first evanescent mode of the steady linear
# problem. Its pole is the unique root of tan(q)/q = F² in (0,π/2).
function solitary_decay(F2::T) where T
    lo, hi = zero(T), T(pi)/2
    for _ in 1:precision(T)+8
        q = (lo+hi)/2
        (q == lo || q == hi) && break
        if tan(q) < q*F2
            lo = q
        else
            hi = q
        end
    end
    (lo+hi)/2
end

"""
    solitary_wave(problem; amplitude, center=Lx/2, nodes=..., tol=32eps(T),
                  maxiter=4000, quadrature=0)

Place a right-going solitary gravity wave of dimensional crest elevation
`amplitude` in a box of finite depth `d`. The amplitude-constrained Babenko
iteration uses [Clamond and Dutykh (2013)](@cite:Clamond2013), equations (2.4) to (3.2). The mean
elevation (the pulse volume divided by the box length) is retained.

The returned `state` has a periodic potential and travels at `speed`. The
isolated wave has a potential jump. Removing its equivalent uniform current
gives `speed = isolated_speed + return_current`, where `return_current < 0`.
Compare the tabulated Froude number with `isolated_speed/sqrt(g*d)`.

The returned `decay_rate = κ` solves `tan(κd)/(κd) = isolated_speed²/(gd)`.
In the conformal period `A`, neighbouring tails give a midpoint elevation
`tail_estimate ≈ 2C exp(−κA/2)/(1−exp(−κA))`. The prefactor is estimated
from a resolved shoulder of the computed profile. This is an asymptotic
estimate of overlap in elevation. The change of frame is algebraic in box
length and is reported separately. Enlarge the box to reduce overlap and
increase `nodes` to resolve a sharp crest. A narrow physical Fourier band
can independently truncate the projected crest.



```jldoctest
julia> using HighOrderSpectral

julia> q = HOSProblem(PeriodicDomain(65,60.0); depth=1, gravity=1);

julia> solitary_wave(q; amplitude=0.2).isolated_speed > 1
true
```
"""
function solitary_wave(p::HOSProblem{T}; amplitude, center=p.domain.lengths[1]/2,
                       nodes=nothing, tol=32eps(T), maxiter::Integer=4000, quadrature=0) where T
    h = p.depth
    isfinite(h) || throw(ArgumentError("a pure gravity solitary wave requires finite depth (got depth=Inf; set finite depth > 0 in HOSProblem)"))
    a = T(amplitude)/h
    isfinite(a) && a > 0 || throw(ArgumentError("the solitary crest amplitude must be finite and positive (got amplitude=$amplitude)"))
    length_x = p.domain.lengths[1]
    L = length_x/h
    isfinite(L) && 0 < L < typemax(Int)/32 || throw(ArgumentError("box aspect ratio out of range"))
    automatic = isnothing(nodes)
    n = automatic ? max(256,nextpow(2,ceil(Int,8L*sqrt(3a/(1+a))))) : nodes
    check_profile_controls(n,T(tol),maxiter,T(center),quadrature)
    for _ in 1:6
        profile = solitary_profile(a,L,n,T(tol),maxiter)
        if profile.resolved
            (; y, A, F2, mapped_speed, eta) = profile
            c = sqrt(p.gravity*h*F2)
            speed = sqrt(p.gravity*h)*mapped_speed/(1+y[1])
            state = project_travelling(p,h .* y,h,h*A,speed;
                                       mode=1,center,quadrature,tol,zero_mean=false)
            q = solitary_decay(F2)
            # At a shoulder αs, both nearest images have the same prefactor.
            # Their ratio cancels the prefactor and all repeated images.
            j = clamp(round(Int,min(A/4,8/q)*n/A),1,n÷2-1)
            distance = j*A/n
            overlap = h*eta[j+1]*2exp(-q*(A/2-distance))/(1+exp(-q*(A-2distance)))
            return (; state, speed, isolated_speed=c, return_current=speed-c,
                    decay_rate=q/h, tail_estimate=overlap)
        end
        automatic || error("increase nodes to resolve the solitary crest (Fourier tail $(profile.tail), Bernoulli residual $(profile.residual))")
        n *= 2
    end
    error("the solitary crest remains unresolved after grid refinement at this amplitude and box length")
end

function solitary_profile(a::T,L,nodes,tol,maxiter) where T
    plan = RealTransforms(T,(Int(nodes),))
    q0 = sqrt(3a/(1+a))
    stable_sech(x) = 2exp(-abs(x))/(1+exp(-2abs(x)))
    eta = [a*stable_sech(q0*L*min(j,nodes-j)/(2nodes))^2 for j in 0:nodes-1]
    for _ in 1:maxiter
        y = even_spectrum(plan,eta)
        # The map x(α) has mean slope 1 + <η>/h. Choose its conformal
        # period so the physical period is exactly the prescribed box.
        stretch = 1+y[1]
        A = L/stretch
        k = (2T(pi)/A) .* (0:nodes÷2)
        C = [iszero(m) ? one(T) : m/tanh(m) for m in k]
        Cy = profile_values(plan,C .* y)
        nonlinear = even_spectrum(plan,eta .* Cy) ./ C .+ even_spectrum(plan,eta.^2) ./ 2
        # At the crest, F²a = (C⁻¹η)(0) + N(η)(0) determines F²
        # without inverting the possibly multivalued speed-amplitude curve.
        F2 = profile_values(plan,y ./ C .+ nonlinear)[1]/a
        isfinite(F2) && F2 > 1 || error("the solitary iteration left the supercritical branch at this box length and amplitude")
        next = profile_values(plan,nonlinear ./ (F2 .- inv.(C)))
        next .*= a/next[1]
        all(isfinite,next) || error("nonfinite solitary-wave iterate")
        if maximum(abs,next-eta) <= tol*a
            xa = 1 .+ Cy
            ya = profile_values(plan,im .* k .* y)
            minimum(xa) > 0 || error("the solitary wave is outside the graph branch")
            # On an infinite line this constant is F². Periodic images
            # perturb it. In the finite cell Bernoulli fixes the true
            # conformal velocity scale via (B − 2η)|zα|² = constant.
            kinetic = (F2 .- 2 .* eta) .* (xa.^2 .+ ya.^2)
            scale2 = sum(kinetic)/nodes
            scale2 > 0 && eta[1]-eta[nodes÷2+1] > tol*a ||
                error("enlarge the box to resolve a localized solitary crest")
            residual = maximum(abs, kinetic .- scale2)
            tail = sum(abs, @view y[3nodes÷8+1:end])
            resolved = tail <= 8a*max(tol,eps(T))*sqrt(T(nodes)) &&
                       residual <= 64max(tol,nodes*eps(T))*(1+F2)
            return (; resolved, tail, residual, y, A, F2, mapped_speed=sqrt(scale2), eta)
        end
        eta = next
    end
    error("the amplitude-constrained solitary iteration did not converge in $maxiter iterations")
end
