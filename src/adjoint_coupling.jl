# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

import WaterWaveBase: adjoint_action
export adjoint_action, adjoint_action!, trajectory_adjoint
export OffshoreHandoff, extract_offshore_boundary, nonlinear_wave_decomposition

function _incident_check(p::HOSProblem{T,D}, u) where {T,D}
    u isa WaveState{T,D} || throw(ArgumentError(
        "use a WaveState with the problem's precision and dimension"))
    check_state(p,u)
    finite_wave(u) || throw(ArgumentError("wave spectra must be finite"))
    nothing
end

"""
    adjoint_action(problem, state, cotangent)

Return the real adjoint of `jacobian_action` applied to a cotangent of the
two surface rates. Pair each field of the Fourier interpolants by
`prod(p.domain.lengths) * sum(p.domain.weights .* real.(conj.(a) .* b))`
and add the two pairings. The packed spectrum counts opposite modes together
and splits each even-grid Nyquist cosine equally between its two signs.
With SI input the output is dual to elevation in m and potential in m²/s.

The reverse sweep uses the same padded products and degree projections
as the tangent. It preserves the distinct cutoffs of
[West et al. (1987)](@cite:West1987) and
[Dommermuth and Yue (1987)](@cite:Dommermuth1987). Give concurrent calls
independent problems. Neither input is overwritten.

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1, order=1);

julia> u = WaveState(p); w = WaveState(p); w.psi[2] = 1;

julia> adjoint_action(p,u,w).eta[2] == -1
true
```
"""
adjoint_action(p::HOSProblem,u::WaveState,w::WaveState) =
    adjoint_action!(WaveState(p),p,u,w)

"""
    adjoint_action!(out, problem, state, cotangent)

Write the Parseval adjoint of the surface Jacobian into `out` and return
it. Keep its storage separate from both inputs. The backward substitution
transposes the trace recurrence of
[Dommermuth and Yue (1987)](@cite:Dommermuth1987), Eqs. (2.5)–(2.7).
The pairing, units and precision are those of `adjoint_action`.

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(7,2pi); order=2, gravity=1);

julia> u = WaveState(p); w = WaveState(p); w.eta[2] = 1;

julia> adjoint_action!(similar(u),p,u,w).psi[2] ≈ 1
true
```
"""
function adjoint_action!(out::WaveState,p::HOSProblem{T,D},u::WaveState,
                         λ::WaveState) where {T,D}
    out isa WaveState{T,D} || throw(ArgumentError("match the output to the problem"))
    _incident_check(p,u)
    _incident_check(p,λ)
    check_state(p,out,false)
    disjoint(out.eta,u)
    disjoint(out.psi,u)
    disjoint(out.eta,λ)
    disjoint(out.psi,λ)
    guarded(() -> _hos_pullback!(out,p,u,λ,false),p)
end

# On the padded collocation grid the dual of synthesis is the normalised
# forward transform. Only the coarse interpolant needs Nyquist splitting.
function _pull_seed(op,z,remove_mean)
    fft = op.padded_fft
    lift!(fft.scratch,op.band,z)
    remove_mean && (fft.scratch[1] = 0)
    backward!(similar(op.work.field),fft,fft.scratch)
end

# Rebuild the homogeneous speeds from the saved flat traces. The last
# order matters for the second truncation and the kinematic equation.
function _speed_degrees!(op,traces)
    w, s = op.work, op.scale
    for i in eachindex(traces), j in 0:op.order-i
        x = multiplier_values!(w.field,op,traces[i],op.vertical[j+1])
        y = w.speeds[i+j]
        if iszero(j)
            @. y += s*x
        else
            q = w.powers[j]
            @. y += s*(q*x)
        end
    end
end

# Multipliers for δU_i and δ|∇η|². In the West square the two ordered
# contributions to δU_i have equal weights, each with a factor of 1/2.
function _speed_seeds!(op,a,b,west)
    w, m = op.work, op.order
    S, U, σ = w.slope2, w.speeds, w.moment
    fill!(σ,0)
    if west
        bars = [copy(a) for _ in 1:m]
        for i in 1:m
            v, r = U[i], bars[i]
            if i+2 <= m
                @. σ += a*v
                @. r += a*S
            end
            for j in 1:m-i
                y = U[j]
                if i+j+2 <= m
                    @. σ += b*v*y/2
                    @. r += b*y*(1+S)
                else
                    @. r += b*y
                end
            end
        end
        return bars
    end
    v = U[1]
    for i in 2:m
        v .+= U[i]
    end
    @. σ = a*v + b*v*v/2
    r = @. (a+b*v)*(1+S)
    fill(r,m)
end

# Each vertical multiplier V_j acts twice, once in the speed at i+j-1
# and once with opposite sign in trace i+j. Combine these before the FFT.
# The physical row adjoints overwrite the no longer needed primal rows.
function _trace_pullback!(op,traces,bars)
    w, fft, m, s = op.work, op.padded_fft, op.order, op.scale
    αbar, row, zbar = w.cross, w.p2, w.trace
    fill!(αbar,0)
    for i in m:-1:1
        fill!(zbar,0)
        for j in 1:m-i+1
            r = i+j-1
            v = bars[r]
            symbol = op.vertical[j]
            x = multiplier_values!(w.field,op,traces[i],symbol)
            q = j == 1 ? one(s) : w.powers[j-1]
            @. row = s*q*v
            if j > 1
                prev = j == 2 ? one(s) : w.powers[j-2]
                @. αbar += s*prev*v*x
            end
            if r < m
                λ, power = w.traces[r], w.powers[j]
                @. row -= power*λ
                @. αbar -= q*λ*x
            end
            tmp = forward!(fft.scratch,fft,row)
            @. zbar += symbol*tmp
        end
        if i > 1
            for k in eachindex(zbar)
                op.degree[k] > i && (zbar[k] = 0)
            end
            backward!(w.traces[i-1],fft,zbar)
        end
    end
    forward!(w.flux,fft,αbar)
    w.flux .*= s
    nothing
end

function _hos_pullback!(out,p,u,λ,nonlinear)
    west = p.truncation isa West
    if west && p.order == 1
        if nonlinear
            fill!(out.eta,0)
            fill!(out.psi,0)
        else
            @. out.eta = -p.gravity*λ.psi
            @. out.psi = p.base.flat*λ.eta
            finite_wave(out) || throw(DomainError(p.order,"nonfinite surface adjoint"))
        end
        return out
    end
    op = p.spatial
    w, fft = op.work, op.padded_fft
    lift_surface!(op,u,p.depth)
    traces = [similar(w.trace) for _ in 1:p.order]
    triangle!(op,false,traces)
    gradients!(op,true)
    _speed_degrees!(op,traces)
    a = _pull_seed(op,λ.eta,west)
    b = _pull_seed(op,λ.psi,false)
    bars = _speed_seeds!(op,a,b,west)
    _trace_pullback!(op,traces,bars)
    for (k,y) in zip(op.symbols.grad,w.p)
        x = derivative_values!(w.field,op,w.eta,k)
        @. w.cross = 2*w.moment*x - a*y
        @. w.p2 = a*x+b*y
        tmp = forward!(fft.scratch,fft,w.cross)
        @. w.flux -= im*k*tmp
        forward!(tmp,fft,w.p2)
        @. w.trace += im*k*tmp
    end
    restrict!(out.eta,op.band,w.flux)
    restrict!(out.psi,op.band,w.trace)
    isinf(p.depth) && (out.eta[1] = 0)
    if nonlinear
        @. out.psi -= p.base.flat*λ.eta
    else
        @. out.eta -= p.gravity*λ.psi
    end
    finite_wave(out) || throw(DomainError(p.order,"nonfinite surface adjoint"))
    out
end

# The off-diagonal entries of the gravity-wave propagator have different
# units. A transpose exchanges them. Running time backwards alone does not.
function _propagate_dual!(u,e,sign)
    for i in eachindex(u.eta)
        a, b = u.eta[i], u.psi[i]
        u.eta[i] = e.cosine[i]*a + sign*e.lower[i]*b
        u.psi[i] = e.cosine[i]*b + sign*e.upper[i]*a
    end
    u
end

function _wave_copy!(v,u)
    copyto!(v.eta,u.eta)
    copyto!(v.psi,u.psi)
    v
end

# Record only the three internal states needed by the current reversal.
# The input is stage one. The endpoint is returned in p.time.stage.
function _record_four!(p,u,h,lawson,stages)
    t = p.time
    if lawson && h != t.dt
        set_propagator!(t.half,p,h/2)
        set_propagator!(t.whole,p,h)
        t.dt = h
    end
    rate! = lawson ? _nonlinear_rates! : _rhs!
    rate!(t.rate,p,u)
    _wave_copy!(t.sum,t.rate)
    for i in 2:4
        x = stages[i-1]
        e = i == 4 ? t.whole : t.half
        a = i == 4 ? h : h/2
        @. x.eta = u.eta + a*t.rate.eta
        @. x.psi = u.psi + a*t.rate.psi
        lawson && propagate!(x,e,1)
        rate!(t.rate,p,x)
        lawson && propagate!(t.rate,e,-1)
        b = i == 4 ? 1 : 2
        @. t.sum.eta += b*t.rate.eta
        @. t.sum.psi += b*t.rate.psi
    end
    @. t.stage.eta = u.eta + (h/6)*t.sum.eta
    @. t.stage.psi = u.psi + (h/6)*t.sum.psi
    lawson && propagate!(t.stage,t.whole,1)
    finite_wave(t.stage) || throw(DomainError(h,"nonfinite trajectory, reduce the step"))
    t.stage
end

# Let kᵢ = E(−cᵢh) N(E(cᵢh)(u + aᵢh kᵢ₋₁)). Each kᵢ feeds the
# endpoint and the next stage. Accumulate both seeds before pulling back.
function _reverse_four!(λ,p,u,h,lawson,stages)
    t = p.time
    lawson && _propagate_dual!(λ,t.whole,1)
    _wave_copy!(t.sum,λ)
    fill!(t.rate.eta,0)
    fill!(t.rate.psi,0)
    for i in 4:-1:1
        b = (i == 1 || i == 4) ? h/6 : 2*(h/6)
        @. t.rate.eta += b*λ.eta
        @. t.rate.psi += b*λ.psi
        e = i == 4 ? t.whole : t.half
        lawson && i > 1 && _propagate_dual!(t.rate,e,-1)
        x = i == 1 ? u : stages[i-1]
        _hos_pullback!(t.stage,p,x,t.rate,lawson)
        lawson && i > 1 && _propagate_dual!(t.stage,e,1)
        t.sum.eta .+= t.stage.eta
        t.sum.psi .+= t.stage.psi
        if i > 1
            a = i == 4 ? h : h/2
            @. t.rate.eta = a*t.stage.eta
            @. t.rate.psi = a*t.stage.psi
        end
    end
    finite_wave(t.sum) || throw(DomainError(h,"nonfinite trajectory adjoint"))
    _wave_copy!(λ,t.sum)
end

function _hos_number(T,x,name)
    x isa Real && !(x isa Bool) && isfinite(x) ||
        throw(ArgumentError("give a finite real $name"))
    y = T(x)
    isfinite(y) && (!iszero(y) || iszero(x)) ||
        throw(ArgumentError("$name is outside the problem precision"))
    y
end

function _trajectory_count(T,duration,step)
    h = _hos_number(T,step,"step")
    h > 0 || throw(ArgumentError("use a strictly positive step"))
    span = _hos_number(T,duration,"duration")
    iszero(span) && return 0,zero(T)
    count = abs(span)/h
    count < T(typemax(Int) ÷ 4) || throw(ArgumentError("too many time steps"))
    # Respect decimal inputs near a whole count even after conversion to T.
    uncertainty(x) = x isa AbstractFloat ? max(T(eps(x)),eps(T(x))) : eps(T(x))
    n = max(1,round(Int,count))
    tol = min(2*(uncertainty(duration)+count*uncertainty(step)),n*h/1000)
    (count-n)*h > tol && (n += 1)
    n,span/n
end

function _trajectory_plan(n,checkpoints)
    if checkpoints isa B.CheckpointingPlan
        checkpoints.steps == n || throw(ArgumentError("the plan must match the step count"))
        return checkpoints
    end
    slots = isnothing(checkpoints) ? max(0,n-1) : checkpoints
    slots isa Integer && !(slots isa Bool) && slots >= 0 && (n <= 1 || slots > 0) ||
        throw(ArgumentError("give a positive integer checkpoint budget for multiple steps"))
    n == 0 ? nothing : B.CheckpointingPlan(n,min(slots,n-1))
end

"""
    trajectory_adjoint(problem, initial_state, duration, terminal_cotangent;
                       step, method=LawsonRK4(), checkpoints=nothing)

Differentiate an autonomous, fixed-step trajectory in reverse. Use the
Parseval pairing of `adjoint_action` at both endpoints. The terminal
cotangent specifies the derivative of a scalar objective with respect to
the final elevation and potential. Both inputs remain unchanged.

Give a signed duration and positive maximum step in seconds. Equal steps
land on the endpoint. Choose the integrating factor `LawsonRK4()` of
[Lawson (1967)](@cite:Lawson1967), Eq. (3.3), or `ClassicalRK4()` from
WaveTimeSteppers. The reverse pass transposes each of the four discrete
stages, including the linear propagators and the mean mode.

Give a positive integer budget or a matching `WaterWaveBase.CheckpointingPlan`
for the binomial schedule of [Griewank and Walther (2000)](@cite:Griewank2000),
pp. 23–25. Omit the budget to keep all required step starts. The result
contains `gradient`, `final_state`, the peak number `checkpoints_used` of
saved states, the trajectory length `forward_steps` in steps and the extra
`recomputations` of unrecorded steps beyond the first traversal. Each reverse
action also evaluates its own stages once. A single step needs no saved state.

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(7,2pi); order=2, gravity=1);

julia> u = WaveState(p); w = WaveState(p); w.psi[1] = 1;

julia> r = trajectory_adjoint(p,u,1,w; step=1/4, checkpoints=2);

julia> (r.forward_steps, r.checkpoints_used, r.gradient.eta[1] ≈ -1)
(4, 2, true)
```
"""
function trajectory_adjoint(p::HOSProblem{T},initial_state::WaveState,duration,
                            terminal_cotangent::WaveState;step,method=LawsonRK4(),
                            checkpoints=nothing) where T
    _incident_check(p,initial_state)
    _incident_check(p,terminal_cotangent)
    method isa Union{LawsonRK4,W.ClassicalRK4} ||
        throw(ArgumentError("choose LawsonRK4() or ClassicalRK4() for discrete adjoints"))
    n,h = _trajectory_count(T,duration,step)
    plan = _trajectory_plan(n,checkpoints)
    gradient = copy(terminal_cotangent)
    final_state = copy(initial_state)
    n == 0 && return (;gradient,final_state,checkpoints_used=0,
                      forward_steps=0,recomputations=0)
    lawson = method isa LawsonRK4
    guarded(p) do
        stages = ntuple(_ -> WaveState(p),3)
        slots = [WaveState(p) for _ in 1:min(n-1,plan.checkpoints)]
        x = copy(initial_state)
        peak = advances = 0
        for action in B.checkpoint_schedule(plan)
            if action.kind === :store
                _wave_copy!(slots[action.slot],x)
                peak = max(peak,action.slot)
            elseif action.kind === :restore
                _wave_copy!(x,slots[action.slot])
            elseif action.kind === :advance
                for _ in action.step+1:action.target
                    if lawson
                        _direct_step!(x,p,h)
                    else
                        _wave_copy!(x,_record_four!(p,x,h,false,stages))
                    end
                    advances += 1
                end
            else
                endpoint = _record_four!(p,x,h,lawson,stages)
                action.target == n && _wave_copy!(final_state,endpoint)
                _reverse_four!(gradient,p,x,h,lawson,stages)
            end
        end
        (;gradient,final_state,checkpoints_used=peak,forward_steps=n,
          recomputations=advances-(n-1))
    end
end

"""
    OffshoreHandoff

Read one incident snapshot for a local boundary solver. The vectors
`x, y, z` locate points in metres and `t` is their common time in seconds.
The vector `normal` stores unit triples in the same order. The fields
`eta_I` (m) and `psi_I` (m²/s) live on the incident surface. The vectors
`phi_I` (m²/s), `phi_t_I` (m²/s²), `u_I, v_I, w_I` (m/s) and
`du_I_dt, dv_I_dt, dw_I_dt` (m/s²) are evaluated at the specified points.
The time derivatives hold the spatial coordinates fixed. The second
horizontal component vanishes on a line.

The normal derivative `dphi_I_dn` is positive along the supplied normal.
At a rigid stationary wall the scattered field must cancel this velocity,
as in [Ducrozet et al. (2014)](@cite:Ducrozet2014), Eq. (5c).
The dynamic pressure `p_I` in Pa excludes the still-water contribution
`−ρgz`. Use `extract_offshore_boundary` for each time in a wave record.

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(7,2pi); depth=1);

julia> b = extract_offshore_boundary(p,WaveState(p),0,[-1,-0.5]; t=2);

julia> (b isa OffshoreHandoff, b.t, b.dphi_I_dn == zeros(2))
(true, 2.0, true)
```
"""
struct OffshoreHandoff{T<:AbstractFloat}
    x::Vector{T}
    y::Vector{T}
    z::Vector{T}
    t::T
    normal::Vector{NTuple{3,T}}
    eta_I::Vector{T}
    psi_I::Vector{T}
    phi_I::Vector{T}
    phi_t_I::Vector{T}
    u_I::Vector{T}
    v_I::Vector{T}
    w_I::Vector{T}
    du_I_dt::Vector{T}
    dv_I_dt::Vector{T}
    dw_I_dt::Vector{T}
    dphi_I_dn::Vector{T}
    p_I::Vector{T}
end

function _offshore_points(T,x,y,z)
    coordinates = (x,y,z)
    for a in coordinates
        a isa Union{Real,Tuple,AbstractVector} ||
            throw(ArgumentError("use scalars or vectors for boundary coordinates"))
    end
    n = maximum(a -> a isa Real ? 1 : length(a),coordinates)
    n > 0 || throw(ArgumentError("give at least one boundary point"))
    map(coordinates) do a
        a isa Real && return fill(_hos_number(T,a,"coordinate"),n)
        length(a) == n || throw(DimensionMismatch("match all coordinate vector lengths"))
        T[_hos_number(T,v,"coordinate") for v in a]
    end
end

function _offshore_normals(T,D,normal,n)
    normals = isnothing(normal) ? ntuple(i -> i == 1 ? one(T) : zero(T),D+1) : normal
    normals isa Union{Tuple,AbstractVector} ||
        throw(ArgumentError("use a normal or one normal per boundary point"))
    constant = all(x -> x isa Real,normals)
    constant || length(normals) == n ||
        throw(DimensionMismatch("give one normal per boundary point"))
    map(1:n) do i
        vec = constant ? normals : normals[i]
        vec isa Union{Tuple,AbstractVector} && length(vec) == D+1 ||
            throw(DimensionMismatch("a normal needs $(D+1) components, vertical last"))
        a = _hos_number(T,vec[1],"normal component")
        b = D == 1 ? zero(T) : _hos_number(T,vec[2],"normal component")
        c = _hos_number(T,vec[end],"normal component")
        scale = max(abs(a),abs(b),abs(c))
        isfinite(scale) && scale > 0 ||
            throw(ArgumentError("the boundary normal must have finite positive length"))
        as,bs,cs = a/scale,b/scale,c/scale
        lengthscale = hypot(hypot(as,bs),cs)
        (as/lengthscale,bs/lengthscale,cs/lengthscale)
    end
end

# Differentiate the actual flat-plane traces, including their moving
# Dirichlet data. The height here is absolute even in infinite depth.
function _incident_traces(p,u,rate)
    op = velocity_workspace(p)
    w, fft = op.work, op.padded_fft
    traces = [similar(w.trace) for _ in 1:p.order]
    _flat_traces!(traces,p,u)
    lift!(fft.scratch,op.band,rate.eta)
    α = backward!(similar(w.field),fft,fft.scratch)
    α .*= op.scale
    rates = trace_tangent(p,rate,op,traces,α)
    op,traces,rates,α
end

# Combine scales before exponentiating when the bare exponential can
# overflow at a crest or underflow beneath a large-amplitude mode.
function _continued_mode(a,r)
    iszero(a) && return a
    if -64 <= r <= 64 || (r < 0 && abs(real(a)) <= 1 && abs(imag(a)) <= 1)
        return a*exp(r)
    end
    signed(x) = iszero(x) ? x : copysign(exp(log(abs(x))+r),x)
    complex(signed(real(a)),signed(imag(a)))
end

function _boundary_point!(b,i,p,op,φ,χ)
    d = op.grid
    T = eltype(d)
    two = T(2)
    h,z = p.depth,b.z[i]
    z >= -h || throw(DomainError(z,"boundary point lies below the bed"))
    X = rem(b.x[i],d.lengths[1])/d.lengths[1]
    line = length(d.sizes) == 1
    Y = line ? zero(T) : rem(b.y[i],d.lengths[2])/d.lengths[2]
    η = ψ = potential = time_rate = phase_scale = zero(T)
    u = v = w = ut = vt = wt = zero(T)
    for I in CartesianIndices(φ)
        op.degree[I] <= p.order || continue
        kx = d.wavenumbers[1][I[1]]
        ky = line ? zero(T) : d.wavenumbers[2][I[2]]
        k = hypot(kx,ky)
        mx = d.modes[1][I[1]]
        my = line ? 0 : d.modes[2][I[2]]
        # Every retained band lies strictly inside the padded Nyquist.
        phase = (iszero(mx) ? one(T) : two)*cispi(two*(mx*X+my*Y))
        if op.degree[I] <= 1
            η += real(phase*op.work.eta[I])
            ψ += real(phase*op.work.psi[I])
            # Converting grid coordinates back to phases incurs rounding
            # proportional to the mode number. A flat surface has no slack.
            phase_scale += (abs(mx)+abs(my))*abs(phase)*abs(op.work.eta[I])
        end
        if iszero(k)
            potential += real(φ[I])
            time_rate += real(χ[I])
            continue
        end
        # Factor out exp(kz). The remaining exponentials decay on
        # the whole wet interval, and expm1 gives exactly zero at the bed.
        if isinf(h)
            c, s = one(T),k
        else
            e = -two*(k*(h+z))
            den = one(T)+exp(-two*(k*h))
            c = (one(T)+exp(e))/den
            s = -k*expm1(e)/den
        end
        f = phase*_continued_mode(φ[I],k*z)
        g = phase*_continued_mode(χ[I],k*z)
        potential += c*real(f)
        time_rate += c*real(g)
        u -= kx*c*imag(f)
        v -= ky*c*imag(f)
        w += s*real(f)
        ut -= kx*c*imag(g)
        vt -= ky*c*imag(g)
        wt += s*real(g)
    end
    z <= η || (isfinite(phase_scale) && z-η <= 16eps(T)*phase_scale) ||
        throw(DomainError(z,"boundary point lies above the incident surface at $η"))
    nx,ny,nz = b.normal[i]
    flux = nx*u + ny*v + nz*w
    half = inv(two)
    kinetic = (u*half)*u + (v*half)*v + (w*half)*w
    pressure = -p.density*(time_rate+kinetic)
    all(isfinite,(η,ψ,potential,time_rate,u,v,w,ut,vt,wt,flux,pressure)) ||
        throw(DomainError(z,"unresolved harmonic continuation, check height and spectrum"))
    b.eta_I[i],b.psi_I[i] = η,ψ
    b.phi_I[i],b.phi_t_I[i] = potential,time_rate
    b.u_I[i],b.v_I[i],b.w_I[i] = u,v,w
    b.du_I_dt[i],b.dv_I_dt[i],b.dw_I_dt[i] = ut,vt,wt
    b.dphi_I_dn[i],b.p_I[i] = flux,pressure
    nothing
end

"""
    extract_offshore_boundary(p, state, x, z; t=0, normal=nothing, y_coords=nothing)
    extract_offshore_boundary(p, state, x, y, z; t=0, normal=nothing)

Sample a periodic incident wave at paired boundary coordinates. A scalar
coordinate repeats along the other vectors. Give a vertical wall by fixing
`x` or a horizontal plane by fixing `z`. On a rectangle the four-argument
call uses `y=0` unless `y_coords` is given. Supply one nonzero normal
`(nx,nz)` or `(nx,ny,nz)`, or a vector of normals, pointing out of the
local fluid. Normals are normalised and default to the positive x direction.
The value `t` in seconds labels the given state without evolving it.

For each point with `−depth ⩽ z ⩽ eta_I`, continue the flat traces of
[Dommermuth and Yue (1987)](@cite:Dommermuth1987), Eqs. (2.11)–(2.12).
Time differentiation of the trace recurrence gives the Eulerian partial
derivatives. The pressure is `−ρ(φ_t + |∇φ|²/2)` in the HOS potential
gauge. The harmonic continuation is exact for the retained traces. Its
accuracy above the reference plane depends on spectral decay and order.
Dry points raise `DomainError` beyond the roundoff in Fourier evaluation
at surface nodes. Use the returned `OffshoreHandoff` in
the solid boundary condition of [Ducrozet et al. (2014)](@cite:Ducrozet2014).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); order=1, depth=2);

julia> u = WaveState(p); u.psi[2] = -0.5im;

julia> b = extract_offshore_boundary(p,u,0,[-2,0]; normal=(1,0));

julia> (iszero(b.w_I[1]), b.dphi_I_dn[2] ≈ 1)
(true, true)
```
"""
function extract_offshore_boundary(p::HOSProblem{T,D},u::WaveState,x,z;
                                   t=0,normal=nothing,y_coords=nothing) where {T,D}
    _incident_check(p,u)
    D == 1 && !isnothing(y_coords) && throw(ArgumentError("a line has no y coordinate"))
    time = _hos_number(T,t,"time")
    X,Y,Z = _offshore_points(T,x,something(y_coords,zero(T)),z)
    n = length(X)
    normals = _offshore_normals(T,D,normal,n)
    b = OffshoreHandoff(X,Y,Z,time,normals,ntuple(_ -> Vector{T}(undef,n),12)...)
    guarded(p) do
        rate = _rhs!(WaveState(p),p,u)
        op,traces,rates,_ = _incident_traces(p,u,rate)
        φ, χ = traces[1],rates[1]
        for j in 2:p.order
            φ .+= traces[j]
            χ .+= rates[j]
        end
        for i in eachindex(X)
            _boundary_point!(b,i,p,op,φ,χ)
        end
        b
    end
end

extract_offshore_boundary(p::HOSProblem{T,2},u::WaveState,x,y,z;
                          t=0,normal=nothing) where T =
    extract_offshore_boundary(p,u,x,z;t,normal,y_coords=y)

function _scatter_field(p::HOSProblem{T,D},field) where {T,D}
    if field isa AbstractArray{<:Real}
        check_size(field,p.domain.sizes)
        a = map(x -> _hos_number(T,x,"surface sample"),Array(field))
        return spectrum!(zeros(Complex{T},p.domain.spectral_size),p,a)
    end
    field isa AbstractArray{Complex{T},D} ||
        throw(ArgumentError("give real nodal data or packed spectra of the problem precision"))
    check_size(field,p.domain.spectral_size)
    copy(Array(field))
end

# A trace on the incident graph differs from the same harmonic field
# restricted to the total graph. For q_j(a) = a^j/j! compute the difference
# q_j(a+b)-q_j(a) recursively, without subtracting two nearly equal powers.
# Differentiate that difference, leaving the unknown rate of the scattered
# elevation factored out until the total kinematic condition has been used.
function _incident_shift!(p,u,s,rate,total)
    op,traces,rates,αt = _incident_traces(p,u,rate)
    w = op.work
    change, change_t, vertical = ntuple(_ -> zero(w.field),3)
    β = _pull_seed(op,s.eta,false)
    β .*= op.scale
    α = w.powers[1]
    prev, diff = zero(α),zero(α)
    for j in 1:p.order-1
        q = j == 1 ? one(op.scale) : w.powers[j-1]
        @. diff = (prev*(α+β)+q*β)/j
        for i in 1:p.order-j
            x = multiplier_values!(w.field,op,traces[i],op.vertical[j])
            y = multiplier_values!(w.moment,op,rates[i],op.vertical[j])
            @. change += diff*x
            @. change_t += diff*y + prev*αt*x
            @. vertical += (q+prev)*x
        end
        prev,diff = diff,prev
    end
    tmp = similar(u.psi)
    project_field!(tmp,op,change)
    total.psi .+= tmp
    rhs = _rhs!(WaveState(p),p,total)
    βt = _pull_seed(op,rhs.eta-rate.eta,false)
    @. change_t += op.scale*vertical*βt
    project_field!(tmp,op,change_t)
    rate.psi .+= tmp
    rhs
end

"""
    nonlinear_wave_decomposition(p, incident, scattered_eta, scattered_psi;
                                 trace=:canonical)
    nonlinear_wave_decomposition(p, incident, scattered; trace=:canonical)

Resolve the scattered surface forcing of
[Ducrozet et al. (2014)](@cite:Ducrozet2014), §2.2, Eqs. (3)–(5).
Give a `WaveState` or separate elevation (m) and potential (m²/s) as real
nodal arrays or packed complex spectra. The results are packed states.
The elevation rates have units m/s and the potential rates m²/s².

With `trace=:canonical` the two inputs add in the canonical variables
of [Craig and Sulem (1993)](@cite:Craig1993). The scattered potential
then includes the change in the incident trace due to surface displacement.
With `trace=:total_surface` supply the scattered potential evaluated on the
total graph, as in Eq. (4). The solver transfers the incident potential to
that graph through the retained Taylor degree and includes its chain rule
in `rhs_incident`. Both conventions retain the full nonlinear interactions.

The result contains `total`, `rhs_total`, `rhs_incident`, `rhs_scattered`
and `interaction`. The scattered rate is the difference of the total and
incident rates. Subtracting the isolated scattered rate gives `interaction`.
The split uses one common periodic discretisation. A local body solver must
also impose its own wall condition using `extract_offshore_boundary`.

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(7,2pi); order=3, gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> f = nonlinear_wave_decomposition(p,u,WaveState(p));

julia> iszero(f.rhs_scattered.eta) && iszero(f.rhs_scattered.psi)
true
```
"""
function nonlinear_wave_decomposition(p::HOSProblem,u::WaveState,η,ψ;trace=:canonical)
    s = WaveState(_scatter_field(p,η),_scatter_field(p,ψ))
    nonlinear_wave_decomposition(p,u,s;trace)
end

function nonlinear_wave_decomposition(p::HOSProblem,u::WaveState,s::WaveState;
                                      trace=:canonical)
    _incident_check(p,u)
    _incident_check(p,s)
    trace in (:canonical,:total_surface) ||
        throw(ArgumentError("choose :canonical or :total_surface for the incident trace"))
    guarded(p) do
        total = WaveState(u.eta+s.eta,u.psi+s.psi)
        rhs_incident = _rhs!(WaveState(p),p,u)
        rhs_total = if trace === :total_surface && p.order > 1
            _incident_shift!(p,u,s,rhs_incident,total)
        else
            _rhs!(WaveState(p),p,total)
        end
        rhs_scattered, interaction = if p.order == 1 && p.truncation isa West
            _rhs!(WaveState(p),p,s), WaveState(p)
        else
            sc = WaveState(rhs_total.eta-rhs_incident.eta,
                           rhs_total.psi-rhs_incident.psi)
            inter = _rhs!(WaveState(p),p,s)
            @. inter.eta = sc.eta-inter.eta
            @. inter.psi = sc.psi-inter.psi
            sc, inter
        end
        all(finite_wave,(total,rhs_incident,rhs_total,rhs_scattered,interaction)) ||
            throw(DomainError(p.order,"nonfinite incident or scattered wave field"))
        (;total,rhs_total,rhs_incident,rhs_scattered,interaction)
    end
end
