# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    diagnostics(problem, state)

Compute a structured physical and numerical summary of `state` without modifying
it. Returns a named tuple with fields:

- The flag `finite_input` checks all Fourier coefficients. The flag `finite` also checks the computed quantities.
- `strict_band`: `true` if every horizontal grid size is odd (no Nyquist mode).
- `eta_min`, `eta_max`: minimum and maximum physical free-surface elevation.
- `eta_rms`: root-mean-square oscillating surface elevation (`4 * eta_rms` is
  the significant wave height `Hs`).
- `max_slope`: maximum physical surface slope `max |∇η|` on the state grid.
- `volume`, `energy`, `momentum`: integrals of the truncated state, with invariant status given by `conserved_quantities`.
- `upper_band_share`: fraction of oscillating linear wave energy carried in the
  upper quarter of the Fourier band (`|m_a| >= 3/4 * (N_a ÷ 2)` along any axis).
  Sustained growth here warns of under-resolution or band-edge instability.
- `nyquist_share`: fraction of oscillating linear wave energy carried on Nyquist
  modes (identically zero when `strict_band == true`).

Calling `diagnostics` evaluates `energy(problem, state)` once and therefore
invokes `dirichlet_neumann!`. If `state` contains nonfinite entries, the
function returns `finite = false` with `NaN` metrics instead of throwing.

The flag `finite_input` checks the input separately. The flag `finite` also checks computed diagnostics, allowing infinite total volume in deep water. The signed `excess_volume` omits the resting column. The two energy components include density. The aliases `high_mode_fraction` and `nyquist_fraction` give the upper-band and end-mode shares. Use independent problems for concurrent calls. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> diagnostics(p,u).eta_max ≈ 0.02
true
```
"""
function diagnostics(p::HOSProblem{T,D}, u::WaveState{T,D}) where {T,D}
    check_size(u.eta, p.domain.spectral_size)
    check_size(u.psi, p.domain.spectral_size)
    strict = all(isodd, p.domain.sizes)
    check_state(p,u)
    if !finite_wave(u)
        nan = T(NaN)
        return (; finite=false, finite_input=false, strict_band=strict, eta_min=nan, eta_max=nan,
                eta_rms=nan, max_slope=nan, volume=nan, energy=nan,
                excess_volume=nan, potential_energy=nan, kinetic_energy=nan,
                high_mode_fraction=nan, nyquist_fraction=nan,
                momentum=D == 1 ? nan : ntuple(_ -> nan, Val(D)),
                upper_band_share=nan, nyquist_share=nan)
    end

    eta_phys = physical!(zeros(T, p.domain.sizes), p, u.eta)
    eta_min, eta_max = extrema(eta_phys)

    tmp = similar(u.eta)
    @. tmp = im * p.base.grad[1] * u.eta
    eta_x = physical!(zeros(T, p.domain.sizes), p, tmp)
    max_slope = if D == 1
        maximum(abs, eta_x)
    else
        @. tmp = im * p.base.grad[2] * u.eta
        eta_y = physical!(zeros(T, p.domain.sizes), p, tmp)
        maximum(i -> hypot(eta_x[i], eta_y[i]), eachindex(eta_x, eta_y))
    end

    eta_var = zero(T)
    total_lin = zero(T)
    upper_lin = zero(T)
    nyquist_lin = zero(T)
    sizes = p.domain.sizes
    modes = p.domain.modes
    @inbounds for I in CartesianIndices(u.eta)
        d = p.base.flat[I]
        iszero(d) && continue
        w = p.domain.weights[I]
        e_eta = w * abs2(u.eta[I])
        eta_var += e_eta
        em = p.gravity * e_eta + w * d * abs2(u.psi[I])
        total_lin += em
        on_nyq = false
        in_upper = false
        for a in 1:D
            m = modes[a][I[a]]
            n = sizes[a]
            kmax = n ÷ 2
            isnyquist(m, n) && (on_nyq = true)
            kmax > 0 && 4 * abs(m) >= 3 * kmax && (in_upper = true)
        end
        on_nyq && (nyquist_lin += em)
        in_upper && (upper_lin += em)
    end

    eta_rms = sqrt(eta_var)
    upper_band_share = iszero(total_lin) ? zero(T) : upper_lin / total_lin
    nyquist_share = iszero(total_lin) ? zero(T) : nyquist_lin / total_lin

    K,V = kinetic_energy(p,u),potential_energy(p,u)
    mom, vol, excess = momentum(p,u),volume(p,u),excess_volume(p,u)
    finite = all(isfinite,(eta_min,eta_max,eta_rms,max_slope,K,V,K+V,excess,
                           upper_band_share,nyquist_share,total_lin)) &&
             all(isfinite,mom) && (isinf(p.depth) || isfinite(vol))
    (; finite, finite_input=true, strict_band=strict, eta_min, eta_max, eta_rms, max_slope,
       volume=vol, excess_volume=excess, energy=K+V, kinetic_energy=K, potential_energy=V,
       momentum=mom, high_mode_fraction=upper_band_share, nyquist_fraction=nyquist_share,
       upper_band_share, nyquist_share)
end

"""
    time_reversal_check(state, problem, duration; kwargs...)

Measure round-trip error using time reversal. Check outward phase separately.

The Zakharov equations have the symmetry `(η, ψ, t) -> (η, -ψ, -t)`.

This function does not modify `state`. It copies `state`, advances forward over
`duration` using `evolve!` with `kwargs...`, measures the midpoint invariant
drifts, reverses the velocity potential (`reverse_flow!`), advances over the
actual reached forward duration, reverses again, and measures the return error
against the initial state.

Returns a named tuple with fields `return_error` (`max(eta_error, psi_error)`),
`eta_error`, `psi_error`, `energy_drift` (`(H1 - H0) / H0` when `H0 != 0`),
`volume_drift` (`V1 - V0`), `momentum_drift` (`||I1 - I0|| / ||I0||` when
`||I0|| != 0`), `forward_time`, `backward_time`, `forward_accepted`,
`forward_rejected`, `backward_accepted`, and `backward_rejected`.

Keywords accepted by `evolve!` are forwarded, except `Ta` (time-dependent
adjustment breaks time-reversal symmetry), `saveat`, and `stop_after`.

The signed volume drift refers to excess volume. The reported times use the time unit of gravity. Both runs must finish. Use independent problems for concurrent calls. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> time_reversal_check(u,p,0.1).return_error < 1e-8
true
```
"""
function time_reversal_check(u::WaveState{T,D}, p::HOSProblem{T,D}, duration::Real;
                             kwargs...) where {T,D}
    check_size(u.eta, p.domain.spectral_size)
    check_size(u.psi, p.domain.spectral_size)
    if haskey(kwargs, :Ta) && !isnothing(kwargs[:Ta]) && !iszero(kwargs[:Ta])
        throw(ArgumentError(
            "time_reversal_check requires time-reversible equations without Dommermuth adjustment Ta (got Ta=$(kwargs[:Ta])). " *
            "Complete the adjustment ramp first with evolve!, then call time_reversal_check on the adjusted state."
        ))
    end
    if haskey(kwargs, :saveat) || haskey(kwargs, :stop_after)
        throw(ArgumentError(
            "time_reversal_check does not accept saveat or stop_after; call evolve! directly for sampled or paused trajectories."
        ))
    end

    span = T(duration)
    isfinite(span) || throw(ArgumentError("duration must be finite (got $duration)"))

    work = WaveState(copy(u.eta), copy(u.psi))
    V0 = excess_volume(p, work)
    H0 = energy(p, work)
    I0 = momentum(p, work)

    if iszero(span)
        z = zero(T)
        return (; return_error=z, eta_error=z, psi_error=z,
                energy_drift=z, volume_drift=z, momentum_drift=z,
                forward_time=z, backward_time=z,
                forward_accepted=0, forward_rejected=0,
                backward_accepted=0, backward_rejected=0)
    end

    run_kw = if haskey(kwargs, :period) && !isnothing(kwargs[:period])
        kwargs
    else
        merge((; period=peak_period(p, work)), NamedTuple(kwargs))
    end

    fwd = evolve!(work, p, span; run_kw...)
    V1 = excess_volume(p, work)
    H1 = energy(p, work)
    I1 = momentum(p, work)

    volume_drift = V1 - V0
    energy_drift = iszero(H0) ? H1 - H0 : (H1 - H0) / H0
    I0_norm = D == 1 ? abs(I0) : hypot(I0[1], I0[2])
    dI_norm = D == 1 ? abs(I1 - I0) : hypot(I1[1] - I0[1], I1[2] - I0[2])
    momentum_drift = iszero(I0_norm) ? dI_norm : dI_norm / I0_norm

    reverse_flow!(work)
    bwd = evolve!(work, p, fwd.time; run_kw...)
    reverse_flow!(work)

    fwd.time == span == bwd.time || error("time reversal requires equal complete durations")
    eta_scale = maximum(abs, u.eta)
    psi_scale = maximum(abs, u.psi)
    eta_diff = maximum(i -> abs(work.eta[i] - u.eta[i]), eachindex(u.eta))
    psi_diff = maximum(i -> abs(work.psi[i] - u.psi[i]), eachindex(u.psi))
    eta_error = iszero(eta_scale) ? eta_diff : eta_diff / eta_scale
    psi_error = iszero(psi_scale) ? psi_diff : psi_diff / psi_scale
    return_error = max(eta_error, psi_error)

    (; return_error, eta_error, psi_error, energy_drift, volume_drift, momentum_drift,
       forward_time=fwd.time, backward_time=bwd.time,
       forward_accepted=fwd.accepted, forward_rejected=fwd.rejected,
       backward_accepted=bwd.accepted, backward_rejected=bwd.rejected)
end
