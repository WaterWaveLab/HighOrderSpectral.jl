# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    peak_period(problem, state)

Return the linear period `2π/ω` of the Fourier mode that carries the largest
linear energy `g|η̂|² + |k| tanh(|k|d) |ψ̂|²`, the mean excluded, where
`ω² = g|k| tanh(|k|d)`. A still surface has no peak period.

The returned period has time units. At equal weights the first packed index wins. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> peak_period(p,u) ≈ 2pi
true
```
"""
function peak_period(p::HOSProblem{T,D}, u::WaveState{T,D}) where {T,D}
    i = peak_index(p,u)
    p.domain.twopi / sqrt(p.gravity * p.base.flat[i])
end

function peak_index(p::HOSProblem{T},u) where T
    check_state(p,u)
    best, index = zero(T), 0
    @inbounds for i in eachindex(u.eta)
        d = p.base.flat[i]
        iszero(d) && continue
        e = p.domain.weights[i] * (p.gravity * abs2(u.eta[i]) + d * abs2(u.psi[i]))
        if e > best
            best, index = e, i
        end
    end
    iszero(best) && throw(ArgumentError("a still surface has no peak period; pass `period`"))
    index
end

"""
    reverse_flow!(state)

Reverse every fluid velocity, `ψ ↦ −ψ`. The water-wave equations and both
truncations of the package are invariant under `(η, ψ, t) ↦ (η, −ψ, −t)`:
the vertical velocity is odd in `ψ` and the potential rate is even. Advancing
by a time `T`, reversing, advancing by `T` again and reversing therefore
returns the exact flow to its initial state.

The two-argument form `reverse_flow!(state, problem)` also checks the packed layout. Elevation and its mean are unchanged. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> u.psi[2] = 0.03im;

julia> reverse_flow!(u,p).psi[2] == -0.03im
true
```
"""
reverse_flow!(u::WaveState) = (u.psi .= .-u.psi; u)

elevation_rms(p, u) = sqrt(sum(p.domain.weights .* abs2.(u.eta)))

"""
    default_tolerances(problem, state, rtol, period)

Return the absolute tolerances `(a_η, a_ψ)` that `evolve!` uses when none is
given. Let `E = Σ_{k≠0} w_k (g|η̂_k|² + |k| tanh(|k|d) |ψ̂_k|²)` be the linear
energy of the oscillating modes, with the weights `w_k` of Parseval's identity;
it is twice the linear energy per unit area divided by the density. Then
`a_η = rtol √(E/2g) / 100` and `a_ψ = a_η g/ω_p` with `ω_p = 2π/period`.
The length `√(E/2g)` is the root mean square elevation of a linear sea of the
same energy, and `g/ω_p` is the ratio of potential to elevation in a linear
wave at the peak frequency, so that each tolerance carries the units of its
field. Neither depends on the mean level or the mean potential, and both are
positive for every state but a still surface.

The first floor has elevation units and the second has potential units. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> a = default_tolerances(p,u,1e-6,2pi);

julia> a[1] ≈ a[2]
true
```
"""
function default_tolerances(p::HOSProblem{T,D}, u::WaveState{T,D}, rtol, period) where {T,D}
    check_state(p,u)
    r, P = T(rtol), T(period)
    isfinite(r) && r >= 0 || throw(ArgumentError("the relative tolerance must be finite and nonnegative"))
    isfinite(P) && P > 0 || throw(ArgumentError("period must be finite and positive (got period=$P)"))
    energy = zero(T)
    @inbounds for i in eachindex(u.eta)
        d = p.base.flat[i]
        iszero(d) && continue
        energy += p.domain.weights[i] * (p.gravity * abs2(u.eta[i]) + d * abs2(u.psi[i]))
    end
    a = r * sqrt(energy / (2p.gravity)) / 100
    (a, a * p.gravity * P / (p.domain.twopi))
end

# A number given to `evolve!` is an elevation tolerance, which the potential
# receives multiplied by g/ω_p; a pair is used as given.
function absolute_tolerances(atol, p::HOSProblem{T}, u, rtol, period) where T
    pair = if atol === nothing
        default_tolerances(p, u, rtol, period)
    elseif atol isa Real
        (T(atol), T(atol) * p.gravity * T(period) / (p.domain.twopi))
    else
        length(atol) == 2 || throw(ArgumentError("atol must be a number or a pair (elevation, potential)"))
        (T(atol[1]), T(atol[2]))
    end
    all(a -> isfinite(a) && a >= 0, pair) ||
        throw(ArgumentError("absolute tolerances must be finite and nonnegative"))
    pair
end

function check_restart(p,u,r::EvolutionRestart)
    check_state(p,u)
    gauge = r.state isa GaugeState
    model = r.model
    model isa NamedTuple && haskey(model,:adjustment) &&
        isequal(descriptor(p,model.adjustment,gauge),model) ||
        throw(ArgumentError("restart belongs to a different equation or precision"))
    check_state(p,wave(r.state))
    same_wave(u,decoded(r.state)) || throw(ArgumentError(
        "state differs from the accepted restart endpoint, begin a new run at the saved time"))
    r.method isa Relaxation && unwrap_method(p,r.method,model.adjustment)
    gauge
end

function run_wave!(u,p,target,a,gauge;observe=nothing,kw...)
    x = if target isa EvolutionRestart && gauge
        deepcopy(target.state)
    else
        gauge ? GaugeState(u) : u
    end
    q = semilinear(p,a,gauge)
    observer = if gauge && observe !== nothing
        (v,t) -> observe(decode(v),t)
    else
        observe
    end
    r = with_run(() -> evolve!(x,q,target;observe=observer,kw...),p)
    gauge || return r
    decode!(u,x)
    W.Evolution(r.time,r.accepted,r.rejected,r.evaluations,r.smallest,r.largest,
                r.sample_times,map(decode,r.samples),GaugeStepper(r.stepper,x),r.restart)
end

function evolve!(u::WaveState{T,D},p::HOSProblem{T,D},r::EvolutionRestart{T};kw...) where {T,D}
    gauge = check_restart(p,u,r)
    haskey(kw,:method) && throw(ArgumentError("resume with the stored method or begin a new run"))
    run_wave!(u,p,r,r.model.adjustment,gauge;kw...)
end

"""
    evolve!(state, problem, span; method=LawsonCashKarp54(), period=nothing,
            rtol=1e-6, atol=nothing, Ta=nothing, ramp_power=2, epoch=0, kwargs...)
    evolve!(state, problem, restart; kwargs...)

Advance the wave over a duration or a pair of absolute times, or resume a matching accepted endpoint. Return a WaveTimeSteppers evolution with times, samples, step statistics and restart data. Positive time advances the solution. The default adaptive PI controller uses the peak period P, first step P/32, maximum P/16 and `default_tolerances`. Relaxation reserves a factor 1.1 in the step cap. Pass `step` for fixed time increments, `saveat` for sample times, `stop_after` to pause after a count of accepted steps for checkpoint continuation, or `Ta` for nonlinear adjustment. A scalar absolute tolerance is in elevation units. A pair sets elevation and potential floors independently.

Use independent problems for concurrent calls. The optional nonlinear adjustment follows [Dommermuth (2000)](@cite:Dommermuth2000).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> r = evolve!(u,p,0.1;saveat=[0.05]);

julia> r.time == 0.1 && length(r.samples) == 1
true
```
"""
function evolve!(u::WaveState{T,D},p::HOSProblem{T,D},span::Union{Real,Tuple{Real,Real}};
                 method=LawsonCashKarp54(),period=nothing,adaptive=nothing,
                 Ta=nothing,ramp_power=2,start_time=nothing,epoch=nothing,
                 step=nothing,rtol=nothing,atol=nothing,first_step=nothing,max_step=nothing,
                 controller=nothing,kw...) where {T,D}
    check_state(p,u)
    finite_wave(u) || throw(DomainError(span,"nonfinite initial wave state"))
    span isa Tuple && start_time !== nothing && throw(ArgumentError("the endpoints give the start already"))
    !isnothing(epoch) && !isnothing(start_time) && throw(ArgumentError("specify only one adjustment epoch"))
    a = adjustment(T,Ta,ramp_power,something(epoch,start_time,zero(T)))
    m,gauge = unwrap_method(p,method,a)
    adaptive = something(adaptive,isnothing(step) && W.has_error_estimate(m))
    adaptive && !isnothing(step) && throw(ArgumentError("fixed step conflicts with adaptive evolution"))
    if !adaptive && (!isnothing(rtol) || !isnothing(atol) || !isnothing(max_step) || !isnothing(controller))
        throw(ArgumentError("fixed steps do not take adaptive control options"))
    end
    needs_period = adaptive || (isnothing(step) && isnothing(first_step))
    if period === nothing && needs_period
        # A spatially constant wave has just its exact linear shear.
        if all(iszero,Iterators.drop(u.eta,1)) && all(iszero,Iterators.drop(u.psi,1))
            duration = span isa Tuple ? span[2]-span[1] : span
            period = max(T(abs(duration)),one(T))
        else
            period = peak_period(p,u)
        end
    end
    P = T(something(period,one(T)))
    isfinite(P) && P > 0 || throw(ArgumentError("period must be finite and positive"))
    if adaptive
        r = T(something(rtol,T(1)/10^6))
        floors = absolute_tolerances(atol,p,u,r,P)
        cap = T(something(max_step,P/16))
        m isa Relaxation && (cap /= T(11)/10)
        run_wave!(u,p,span,a,gauge;method=m,rtol=r,atol=gauge ? gauge_floor(floors,T) : floors,
            first_step=something(first_step,P/32),max_step=cap,
            controller=something(controller,PIController()),kw...)
    else
        run_wave!(u,p,span,a,gauge;method=m,step=something(step,first_step,P/32),kw...)
    end
end
