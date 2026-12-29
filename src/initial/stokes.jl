# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The zero physical mean fixes the conformal mean and the strip thickness.
# Clamond and Dutykh (2018), equations (5.7) through (5.9).
function periodic_strip!(C, a, depth, strip)
    T = eltype(a)
    for _ in 1:32
        C[1] = inv(strip)
        moment, derivative = zero(T), one(T)
        for m in 1:length(a)-1
            C[m+1] = m/tanh(m*strip)
            power = (m == length(a)-1 ? 1 : 2)*abs2(a[m+1])
            iszero(power) && continue
            moment += power*C[m+1]
            derivative -= power*(C[m+1]^2 - T(m)^2)
        end
        isinf(depth) && return strip, -moment
        isfinite(derivative) && !iszero(derivative) || error("singular conformal depth update")
        change = ((strip-depth)+moment)/derivative
        abs(change) <= 4eps(T)*strip && return strip, -moment
        strip -= change
        isfinite(strip) && strip > 0 || error("no positive conformal depth for this Stokes iterate")
    end
    error("the conformal depth did not converge")
end

"""
    stokes_wave(problem; steepness, mode=1, center=0, nodes=nothing,
                tol=nothing, maxiter=4000, max_nodes=65536, quadrature=0)

Return the `state`, `speed`, Bernoulli constant `bernoulli` and resolution diagnostics for a right-going gravity wave of height
`H_w = 2 steepness/k` at `k = 2π mode/Lx`. The crest is at `center`. A
rectangular domain carries the same wave on each transverse line. The wave
has zero Eulerian current and zero mean elevation. The moving-frame constant
uses the convention `B = |∇φ − c eₓ|² + 2gη`.

The height-normalized conformal iteration of [Clamond and Dutykh (2018)](@cite:Clamond2018b),
sections 5.3 to 5.5, solves the full steady Euler equations. The default
doubles the conformal grid from 256 nodes until the Fourier tail and
Bernoulli residual are resolved. Set `nodes` for a fixed grid. Fourier coefficients of
both physical fields are integrated with the conformal Jacobian and checked
by doubling the quadrature size. The HOS order enters only during evolution.

The automatic grid doubles up to `max_nodes=65536`. For Float64 steepness at least 0.44 its default tolerance is 1e−11. Otherwise it is 16 machine epsilons. An explicit tolerance always takes precedence. The returned `tail` has length units, `bernoulli_residual` has squared-speed units and `min_dx_dxi` is the minimum horizontal Jacobian. The fields `conformal_nodes` and `iterations` describe the final solve. Check physical grid resolution separately.

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> stokes_wave(p; steepness=0.03).speed > 1
true
```
"""
function stokes_wave(p::HOSProblem{T}; steepness, mode::Integer=1, center=0, nodes=nothing,
                     tol=nothing, maxiter::Integer=4000, max_nodes::Integer=65536, quadrature=0) where T
    1 <= mode <= p.domain.sizes[1]÷2 || throw(ArgumentError("mode=$mode must lie in 1:$(p.domain.sizes[1]÷2) for longitudinal grid size N=$(p.domain.sizes[1])"))
    e = T(steepness)
    isfinite(e) && e >= 0 || throw(ArgumentError("steepness must be finite and nonnegative (got steepness=$steepness)"))
    automatic = isnothing(nodes)
    n = automatic ? 256 : nodes
    max_nodes >= 256 || throw(ArgumentError("max_nodes must be at least 256"))
    tol = T(something(tol, automatic && e >= T(44)/100 && T == Float64 ? T(1e-11) : 16eps(T)))
    !iszero(e) && 2mode == p.domain.sizes[1] &&
        throw(ArgumentError("a travelling carrier needs both phases, use more longitudinal nodes"))
    check_profile_controls(n,T(tol),maxiter,T(center),quadrature)
    k = p.domain.wavenumbers[1][mode+1]
    depth = k*p.depth
    unit = sqrt(p.gravity/k)
    if iszero(e)
        c = unit*sqrt(tanh(depth))
        return (; state=WaveState(p), speed=c, bernoulli=c^2, bernoulli_residual=zero(T),
                tail=zero(T), min_dx_dxi=one(T), conformal_nodes=0, iterations=0)
    end
    while true
        profile = try
            periodic_profile(e,depth,n,tol,maxiter)
        catch err
            err isa ErrorException && automatic && n <= max_nodes÷2 || rethrow()
            n *= 2
            continue
        end
        if profile.resolved
            c = unit*sqrt(profile.c2)
            state = project_travelling(p,profile.a ./ k,profile.strip/k,p.domain.lengths[1]/mode,c;
                                       mode,center,quadrature,tol,zero_mean=true)
            return (; state, speed=c, bernoulli=profile.B*(p.gravity/k),
                    bernoulli_residual=profile.residual*(p.gravity/k),tail=profile.tail/k,
                    profile.min_dx_dxi,conformal_nodes=n,profile.iterations)
        end
        automatic && n <= max_nodes÷2 || error("increase nodes to resolve the Stokes surface (Fourier tail $(profile.tail), Bernoulli residual $(profile.residual))")
        n *= 2
    end
end

function periodic_profile(e::T,depth,nodes,tol,maxiter) where T
    plan = RealTransforms(T,(Int(nodes),))
    height = 2e
    trough = 1+nodes÷2
    U = [e*(1+cospi(2T(j)/nodes)) for j in 0:nodes-1]
    C = zeros(T,trough)
    strip = depth
    for iterations in 1:maxiter
        a = even_spectrum(plan,U)
        strip, mean_y = periodic_strip!(C,a,depth,strip)
        delta = mean_y-a[1]
        ratio = isinf(depth) ? one(T) : (depth+delta)/strip
        CU = profile_values(plan,C .* a)
        square = even_spectrum(plan,U.^2)
        Cs = profile_values(plan,C .* square)
        jump = CU[1]-CU[trough]
        B = 2delta + (height*(ratio+CU[1]) + (Cs[1]-Cs[trough])/2)/jump
        nonlinear = even_spectrum(plan,U .* CU)
        b = zero(a)
        for j in 2:length(b)
            b[j] = (square[j]*C[j]/2+nonlinear[j])/((B-2delta)*C[j]-ratio)
        end
        next = profile_values(plan,b)
        next .-= next[trough]
        next .*= height/next[1]
        all(isfinite,next) || error("nonfinite Stokes iterate at this depth and steepness")
        if maximum(abs,next-U) <= tol*height
            xa = @. 1 + CU - C[1]*a[1]
            a[1] = mean_y
            ya = profile_values(plan,[im*m*a[m+1] for m in 0:length(a)-1])
            minimum(xa) > 0 && B > 0 || error("the converged Stokes wave is outside the graph branch")
            J = xa.^2 .+ ya.^2
            c2 = B/(sum(xa ./ J)/nodes)
            residual = maximum(abs, c2 ./ J .+ 2 .* (U .+ delta) .- B)
            tail = sum(abs, @view a[3nodes÷8+1:end])
            resolved = tail <= 8height*max(tol,eps(T))*sqrt(T(nodes)) &&
                       residual <= 64max(tol,nodes*eps(T))*(1+abs(B))
            return (; resolved, tail, residual, a, strip, c2, B, min_dx_dxi=minimum(xa), iterations)
        end
        U = next
    end
    error("the height-normalized Stokes iteration did not converge in $maxiter iterations")
end
