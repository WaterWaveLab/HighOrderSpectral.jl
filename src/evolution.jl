# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function interpolant_pair(d::PeriodicDomain{T}, a, b) where {T}
    total = zero(T)
    @inbounds for k in eachindex(a, b, d.weights)
        total += d.weights[k] * real(conj(a[k]) * b[k])
    end
    total * prod(d.lengths)
end

"""
    excess_volume(problem, state)

Return signed volume relative to still water, the horizontal measure times the mean elevation. Positive values denote added fluid. The units are cubic metres in SI, per unit transverse width for one horizontal dimension.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> u.eta[1] = -0.1;

julia> excess_volume(p,u) ≈ -0.2pi
true
```
"""
function excess_volume(p::HOSProblem{T,D}, u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    real(u.eta[1]) * prod(p.domain.lengths)
end
"""
    volume(problem, state)

Add the resting column to the excess volume. The result is positive infinity at infinite depth. The units are cubic metres in SI, per unit transverse width on a line.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> isinf(volume(p,u))
true
```
"""
function volume(p::HOSProblem{T,D}, u::WaveState{T,D}) where {T,D}
    excess = excess_volume(p,u)
    isinf(p.depth) ? T(Inf) : p.depth * prod(p.domain.lengths) + excess
end

_potential(p,u) = p.density * p.gravity * interpolant_pair(p.domain,u.eta,u.eta)/2
function _kinetic(p,u)
    flux = _dirichlet_neumann!(p.diagnostic,p,u)
    p.density * interpolant_pair(p.domain,u.psi,flux)/2
end
_energy(p,u) = _potential(p,u) + _kinetic(p,u)
"""
    potential_energy(problem, state)

Integrate `ρgη²/2` relative to still water. The energy is nonnegative and includes density. In SI it is measured in joules, per unit transverse width on a line.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> potential_energy(p,u) ≈ 0.0002pi
true
```
"""
function potential_energy(p::HOSProblem{T,D}, u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    guarded(() -> _potential(p,u),p)
end
"""
    kinetic_energy(problem, state)

Return the signed polynomial `ρ ⟨ψ, G_M ψ⟩ / 2`, where `G_M = G_0 + … + G_(M-1)` is the projected Dirichlet–Neumann flux truncated at order `M`. For steep, underresolved or large waves truncation may destroy positivity. A negative result signals breakdown of the approximation. Units are joules in SI, per unit transverse width on a line.

Use independent problems for concurrent calls. The flux expansion uses the surface operator of [Craig and Sulem (1993)](@cite:Craig1993).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> iszero(kinetic_energy(p,u))
true
```
"""
function kinetic_energy(p::HOSProblem{T,D}, u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    guarded(() -> _kinetic(p,u),p)
end
"""
    energy(problem, state)

Sum gravitational and signed polynomial kinetic energy including density. This is the Hamiltonian of the West truncation. Kinetic positivity is perturbative and relaxation rejects invalid energies. Units are joules in SI, per unit transverse width on a line.

Use independent problems for concurrent calls. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> energy(p,u) ≈ potential_energy(p,u)
true
```
"""
function energy(p::HOSProblem{T,D}, u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    guarded(() -> _energy(p,u),p)
end

"""
    momentum(problem, state)

Return the components of the integrated horizontal momentum ρ ∫ η ∇ψ dx.

The result includes density and is a scalar on a line or a pair on a rectangle. Positive momentum points along an increasing coordinate. In SI units the integral is measured in kg m/s, per unit transverse width for one horizontal dimension. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> momentum(p,u) == 0.0
true
```
"""
function momentum(p::HOSProblem{T,D}, u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    result = ntuple(Val(D)) do a
        total = zero(T)
        k = p.base.grad[a]
        @inbounds for i in eachindex(k)
            total -= p.domain.weights[i] * k[i] * imag(conj(u.eta[i]) * u.psi[i])
        end
        p.density * total * prod(p.domain.lengths)
    end
    D == 1 ? result[1] : result
end

function set_propagator!(e, p, dt)
    @inbounds for i in eachindex(e.cosine)
        symbol = p.base.flat[i]
        ω = sqrt(p.gravity * symbol)
        s, c = sincos(dt * ω)
        # At zero wavenumber the matrix exponential is a shear.
        ratio = iszero(ω) ? dt : s / ω
        e.cosine[i] = c
        e.upper[i] = symbol * ratio
        e.lower[i] = -p.gravity * ratio
    end
end

function propagate!(u, e, sign)
    @inbounds for i in eachindex(u.eta)
        a, b = u.eta[i], u.psi[i]
        u.eta[i] = e.cosine[i] * a + sign * e.upper[i] * b
        u.psi[i] = e.cosine[i] * b + sign * e.lower[i] * a
    end
    u
end

function stage!(out, u, rate, h, e)
    @. out.eta = u.eta + h * rate.eta
    @. out.psi = u.psi + h * rate.psi
    propagate!(out, e, 1)
end

"""
    step!(state, problem, dt, method=LawsonRK4())

Advance by one signed time step. The gravity-wave propagator is exact on
each Fourier mode, including the mean. A nonfinite endpoint raises a
`DomainError` before the input state is updated.

The three-argument form uses Lawson RK4. A fourth argument may be a WaveTimeSteppers stepper constructed for this same problem. Positive time advances the wave. Only a successful step changes the wave. Use independent problems for concurrent calls. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> step!(u,p,0.01);

julia> real(u.psi[2]) < 0
true
```
"""
function step!(u::WaveState{T,D}, p::HOSProblem{T,D}, dt::Real,
               ::LawsonRK4=LawsonRK4()) where {T,D}
    check_state(p,u)
    h = T(dt)
    iszero(h) && !iszero(dt) && throw(ArgumentError("step underflows in the problem precision"))
    guarded(() -> _direct_step!(u,p,h),p)
end

function _direct_step!(u,p,h)
    dt = h
    isfinite(h) || throw(ArgumentError("the time step must be finite (got dt=$dt)"))
    if iszero(h)
        all(isfinite,u.eta) && all(isfinite,u.psi) || throw(DomainError(h,"nonfinite wave state passed to step! (inspect diagnostics(problem, state))"))
        return u
    end
    t = p.time
    if h != t.dt
        set_propagator!(t.half, p, h/2)
        set_propagator!(t.whole, p, h)
        t.dt = h
    end
    if p.order == 1 && p.truncation isa West
        copyto!(t.stage.eta, u.eta)
        copyto!(t.stage.psi, u.psi)
        propagate!(t.stage, t.whole, 1)
    else
        # See Cox2002, Eq. (30), and Montanelli2020, Eq. (2.13). Apply classical RK4 to
        # v'(s) = exp(-sL) N(exp(sL)v(s)), restarting s at each step.
        _nonlinear_rates!(t.rate, p, u)
        copyto!(t.sum.eta, t.rate.eta)
        copyto!(t.sum.psi, t.rate.psi)
        for stage in 2:4
            e = stage == 4 ? t.whole : t.half
            stage!(t.stage, u, t.rate, stage == 4 ? h : h/2, e)
            _nonlinear_rates!(t.rate, p, t.stage)
            propagate!(t.rate, e, -1)
            weight = stage == 4 ? 1 : 2
            @. t.sum.eta += weight * t.rate.eta
            @. t.sum.psi += weight * t.rate.psi
        end
        stage!(t.stage, u, t.sum, h/6, t.whole)
    end
    if !(all(isfinite, t.stage.eta) && all(isfinite, t.stage.psi))
        throw(DomainError(h, "the time step h=$h produced a nonfinite wave state. Reduce step or max_step, tighten rtol, check grid resolution N=$(p.domain.sizes) and order M=$(p.order), or ramp nonlinearity with Ta for steep seas"))
    end
    copyto!(u.eta, t.stage.eta)
    copyto!(u.psi, t.stage.psi)
    u
end
