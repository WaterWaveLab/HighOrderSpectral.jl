# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

struct DommermuthAdjustment{T}
    Ta::T
    power::Int
    epoch::T
end

function adjustment(::Type{T},Ta,power,epoch) where T
    (Ta === nothing || iszero(Ta)) && return nothing
    a,t = T(Ta),T(epoch)
    isfinite(a) && a > 0 && isfinite(t) && power isa Integer && power > 0 ||
        throw(ArgumentError("adjustment requires finite positive Ta, positive integer ramp_power and finite epoch"))
    DommermuthAdjustment(a,Int(power),t)
end

struct HOSForce{P,A}
    problem::P
    adjustment::A
end

# Only stage evaluations of the task holding the outer lock use unlocked kernels.
@inline owns_run(p) = p.runner[] == objectid(current_task())
@inline function with_run(f, p)
    acquire_workspace!(p)
    try
        p.runner[] = objectid(current_task())
        f()
    finally
        p.runner[] = 0
        release_workspace!(p)
    end
end

function (f::HOSForce)(du::WaveState,u::WaveState,t)
    p = f.problem
    if owns_run(p)
        check_pair(p,du,u)
        _nonlinear_rates!(du,p,u)
    else
        nonlinear_rates!(du,p,u)
    end
    a = f.adjustment
    if a !== nothing
        T = typeof(a.Ta)
        χ = T(-expm1(-(max(zero(t),a.epoch+t)/a.Ta)^a.power))
        du.eta .*= χ
        du.psi .*= χ
    end
    nothing
end

"""
    MeanGauge(method=LawsonCashKarp54())

Integrate the spatially constant nonlinear potential rate separately during a one-step Lawson evolution. The mean elevation still drives the linear potential. Samples and the final wave include the accumulated shift.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> r = evolve!(u,p,0.1; method=MeanGauge());

julia> isfinite(potential_shift(r.stepper))
true
```
"""
struct MeanGauge{M<:W.TimeMethod} <: W.TimeMethod
    method::M
    function MeanGauge(method::M=LawsonCashKarp54()) where {M<:W.TimeMethod}
        method isa Union{LawsonRK4,W.LawsonRK43,W.LawsonBS32,LawsonCashKarp54,
            W.LawsonDP54,W.LawsonTsit54,W.LawsonVerner,W.LawsonRungeKutta,
            W.GeneralizedLawson,W.ModifiedLawson} || throw(ArgumentError(
                "MeanGauge takes a one-step Lawson method"))
        new{M}(method)
    end
end
W.method_order(m::MeanGauge) = W.method_order(m.method)
W.has_error_estimate(m::MeanGauge) = W.has_error_estimate(m.method)
Base.show(io::IO,m::MeanGauge) = print(io,"MeanGauge(",m.method,")")

struct GaugeState{S,V}
    u::S
    z::V
end
GaugeState(u::WaveState{T}) where T = GaugeState(copy(u),zeros(T,1))
Base.similar(x::GaugeState) = GaugeState(similar(x.u),similar(x.z))
components(x::GaugeState) = (x.u.eta,x.u.psi,x.z)
function (f::HOSForce)(du::GaugeState,u::GaugeState,t)
    f(du.u,u.u,t)
    du.z[1] = real(du.u.psi[1])
    du.u.psi[1] = 0
    nothing
end

function decode!(out,x)
    copyto!(out.eta,x.u.eta)
    copyto!(out.psi,x.u.psi)
    out.psi[1] += x.z[1]
    out
end
decode(x::GaugeState) = decode!(similar(x.u),x)
decoded(x::GaugeState) = decode(x)
decoded(x::WaveState) = x
wave(x::WaveState) = x
wave(x::GaugeState) = x.u
same_wave(a,b) = isequal(a.eta,b.eta) && isequal(a.psi,b.psi)

function invariant(p,x)
    u = wave(x)
    check_state(p,u)
    k = owns_run(p) ? _kinetic(p,u) : kinetic_energy(p,u)
    e = k + _potential(p,u)
    isfinite(e) && k >= 0 || throw(DomainError(k,
        "energy relaxation requires a finite energy and nonnegative truncated kinetic energy"))
    e
end
bits(::Type{T}) where T = precision(T)
bits(::Type{BigFloat}) = precision(BigFloat)
function descriptor(p::HOSProblem{T},a,gauge) where T
    (;p.domain.sizes,p.domain.lengths,p.depth,p.gravity,p.density,p.order,
      truncation=nameof(typeof(p.truncation)), adjustment=a,
      representation=gauge ? :mean_gauge : :packed, precision_bits=bits(T), codec_version=2)
end
function semilinear(p::HOSProblem{T},a,gauge) where T
    L = W.PairLinear(zero(T),p.base.flat,-p.gravity,zero(T))
    conserved = p.truncation isa West && a === nothing
    W.SemilinearProblem(HOSForce(p,a),L; energy=conserved ? (u -> invariant(p,u)) : nothing,
                        model=descriptor(p,a,gauge))
end
"""
    time_problem(problem; Ta=nothing, ramp_power=2, epoch=0)

Build a WaveTimeSteppers semilinear problem with the two-field gravity-wave propagator. A positive adjustment time `Ta` multiplies the nonlinear rate at stage time `t` by `1 − exp(−(max(0,t+epoch)/Ta)^ramp_power)`. All times use the simulation time unit. The energy callback is available only for autonomous West evolution.

Use independent problems for concurrent calls. The optional nonlinear adjustment follows [Dommermuth (2000)](@cite:Dommermuth2000).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> time_problem(p; Ta=4).model.adjustment.Ta == 4
true
```
"""
function time_problem(p::HOSProblem{T};Ta=nothing,ramp_power=2,epoch=zero(T)) where T
    semilinear(p,adjustment(T,Ta,ramp_power,epoch),false)
end

function unwrap_method(p,m,a)
    relaxed = m isa Relaxation
    base = relaxed ? m.method : m
    base isa W.TimeMethod || throw(ArgumentError("pass a time method instance"))
    base isa W.OptimizedLawson && throw(ArgumentError(
        "OptimizedLawson needs diagonal normal modes. The paired real fields use PairLinear."))
    base isa Union{W.PreissmannBox,W.LieGroupMethod} && throw(ArgumentError(
        "$(nameof(typeof(base))) requires a different geometric problem. HOS uses semilinear paired spectra."))
    relaxed && base isa W.LawsonAdamsBashforth && throw(ArgumentError(
        "Relaxation changes the length of a step and cannot use constant-step Adams history"))
    if relaxed && (!(p.truncation isa West) || a !== nothing)
        throw(ArgumentError("Relaxation requires autonomous West equations without adjustment"))
    end
    base isa MeanGauge || return m,false
    (relaxed ? Relaxation(base.method;frame=m.frame) : base.method),true
end

struct GaugeStepper{K,X,S}
    inner::K
    state::X
    sample::X
    endpoint::S
end
function GaugeStepper(inner,x)
    GaugeStepper(inner,x,similar(x),decode(x))
end
current_time(s::GaugeStepper) = current_time(s.inner)
"""
    potential_shift(stepper)

Return the accumulated nonlinear mean potential, in length squared per time, added to the internal potential by `MeanGauge`. Other steppers return zero.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> r = evolve!(u,p,0.1; method=MeanGauge());

julia> isfinite(potential_shift(r.stepper))
true
```
"""
potential_shift(s::GaugeStepper) = s.state.z[1]
potential_shift(s::TimeStepper) = zero(s.last_step)
function sync!(s,u)
    if !same_wave(u,s.endpoint)
        copyto!(s.state.u.eta,u.eta)
        copyto!(s.state.u.psi,u.psi)
        s.state.z[1] = 0
    end
end
function accept_gauge!(s,u)
    decode!(u,s.state)
    copyto!(s.endpoint.eta,u.eta)
    copyto!(s.endpoint.psi,u.psi)
    u
end
function step!(u::WaveState,s::GaugeStepper,h::Real)
    check_state(owner(s),u)
    sync!(s,u)
    step!(s.state,s.inner,h)
    accept_gauge!(s,u)
end
function gauge_floor(atol,T)
    atol isa Real && return (T(atol),T(atol),one(T))
    length(atol) == 2 || throw(ArgumentError("give one tolerance or a pair"))
    (T(atol[1]),T(atol[2]),one(T))
end
function adaptive_step!(u::WaveState{T},s::GaugeStepper,h::Real;
                        rtol=T(1)/10^6,atol=nothing,kw...) where T
    p = owner(s)
    check_state(p,u)
    sync!(s,u)
    a = isnothing(atol) ? default_tolerances(p,u,rtol,peak_period(p,u)) : atol
    r = adaptive_step!(s.state,s.inner,h;rtol,atol=gauge_floor(a,T),kw...)
    accept_gauge!(s,u)
    r
end
function interpolate!(out::WaveState,s::GaugeStepper,t::Real)
    check_state(owner(s),out,false)
    interpolate!(s.sample,s.inner,t)
    decode!(out,s.sample)
end
function TimeStepper(p::HOSProblem{T,D},u::WaveState{T,D};method=LawsonCashKarp54(),
                     Ta=nothing,ramp_power=2,epoch=zero(T),kw...) where {T,D}
    check_state(p,u)
    a = adjustment(T,Ta,ramp_power,epoch)
    m,gauge = unwrap_method(p,method,a)
    x = gauge ? GaugeState(u) : u
    s = TimeStepper(semilinear(p,a,gauge),x;method=m,kw...)
    gauge ? GaugeStepper(s,x) : s
end
TimeStepper(p::HOSProblem;kw...) = TimeStepper(p,WaveState(p);kw...)
TimeStepper(p::HOSProblem,m::Union{W.TimeMethod,Relaxation};kw...) = TimeStepper(p;method=m,kw...)

const SolverStepper = Union{TimeStepper,GaugeStepper}
function verify_owner(p,s,u)
    owner(s) === p || throw(ArgumentError("stepper belongs to a different problem"))
    check_state(p,u)
end
function step!(u::WaveState{T,D},p::HOSProblem{T,D},h::Real,s::SolverStepper) where {T,D}
    verify_owner(p,s,u)
    with_run(() -> step!(u,s,h),p)
end
function adaptive_step!(u::WaveState{T,D},p::HOSProblem{T,D},h::Real,s::SolverStepper;
                        controller=PIController(),kw...) where {T,D}
    verify_owner(p,s,u)
    with_run(() -> adaptive_step!(u,s,h;controller,kw...),p)
end
adaptive_step!(u::WaveState{T,D},p::HOSProblem{T,D},h::Real,s::SolverStepper,c;kw...) where {T,D} =
    adaptive_step!(u,p,h,s;controller=c,kw...)
