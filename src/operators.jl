# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function lift_state!(p, u)
    lift!(p.work.eta, p.band, u.eta)
    lift!(p.work.psi, p.band, u.psi)
end

# In infinite depth a constant elevation shifts only the reference plane
# (West1987, p. 11806, Eqs. (18) and (19)). Remove it before forming powers
# that would cancel in the surface rates. The fixed-plane traces still use
# lift_state! directly, and the linear gravity term uses the original state.
function lift_surface!(op, u, depth)
    lift_state!(op, u)
    isinf(depth) && (op.work.eta[1] = 0)
    nothing
end

function multiplier_values!(out, p, spectrum, multiplier)
    tmp = p.padded_fft.scratch
    @. tmp = multiplier * spectrum
    backward!(out, p.padded_fft, tmp)
end

function derivative_values!(out, p, spectrum, k)
    tmp = p.padded_fft.scratch
    @. tmp = im * k * spectrum
    backward!(out, p.padded_fft, tmp)
end

# Sweep the flat traces in increasing degree. A single physical derivative
# E_j A_i contributes to the next traces, velocities and layer integrals.
# The trace and speed recurrences are Dommermuth1987, Eqs. (2.5b), (2.7).
function triangle!(p, cumulative_flux, saved_traces=nothing)
    w, m, fft = p.work, p.order, p.padded_fft
    q = w.powers
    backward!(q[1], fft, copyto!(fft.scratch, w.eta))
    q[1] .*= p.scale
    for j in 2:m-1
        previous, current = q[j-1], q[j]
        @. current = previous * q[1] / j
    end
    foreach(a -> fill!(a, 0), w.traces)
    foreach(a -> fill!(a, 0), w.speeds)
    fill!(w.moment, 0)
    fill!(w.flux, 0)
    for i in 1:m
        if i == 1
            trace_hat = w.psi
        else
            trace_hat = forward!(w.trace, fft, w.traces[i-1])
            # Fourier multiplication cannot create modes outside i input bands.
            # Removing roundoff there avoids magnifying it in later derivatives.
            @inbounds for k in eachindex(trace_hat)
                if p.degree[k] > i
                    trace_hat[k] = 0
                end
            end
            if isnothing(saved_traces) && (cumulative_flux || i == m)
                @. w.flux += p.symbols.flat * trace_hat
            end
            if isnothing(saved_traces) && i < m && (cumulative_flux || i+1 == m)
                trace = w.traces[i-1]
                @. w.moment += q[1] * trace
            end
        end
        isnothing(saved_traces) || copyto!(saved_traces[i],trace_hat)
        for j in 1:m-i
            v = multiplier_values!(w.field, p, trace_hat, p.vertical[j])
            trace = w.traces[i+j-1]
            speed = w.speeds[i+j-1]
            power = q[j]
            @. trace -= power * v
            isnothing(saved_traces) || continue
            if j == 1
                @. speed += p.scale * v
            else
                previous = q[j-1]
                @. speed += p.scale * (previous * v)
            end
            if i+j < m && (cumulative_flux || i+j+1 == m)
                nextpower = q[j+1]
                @. w.moment += nextpower * v
            end
        end
    end
    if m >= 3 && isnothing(saved_traces)
        # The layer integral is Q = ∫₀^η φ dz. For total degree r ⩾ 3 the flux is G₀ A_r − ΔQ_r,
        # where Q_r = Σ_j (η^j/j!) E_{j−1} A_{r−j}.
        moment_hat = forward!(fft.scratch, fft, w.moment)
        @. w.flux += p.symbols.lap * (moment_hat / p.scale)
    end
    nothing
end

"""
    flat_traces!(spectra, problem, state)

Write the M flat-plane potential traces, one normalized spectrum per degree,
to caller-owned arrays of size `velocity_grid(problem).spectral_size`.
Each trace extends harmonically from height zero with the mode factors of
[Dommermuth and Yue (1987)](@cite:Dommermuth1987), Eqs. (2.11) and (2.12). The arrays retain all signed modes
needed to evaluate this extension repeatedly.

The coefficients have potential units, length squared per time. Their sum is the flat-plane potential used in the HOSM export. Use independent problems for concurrent calls. The vertical expansion follows [Dommermuth and Yue (1987)](@cite:Dommermuth1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> z = [zeros(ComplexF64,velocity_grid(p).spectral_size) for _ in 1:p.order];

julia> all(iszero,flat_traces!(z,p,u))
true
```
"""
function flat_traces!(spectra::AbstractVector{Array{Complex{T},D}}, p::HOSProblem{T,D},
                      u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    for i in eachindex(spectra)
        disjoint(spectra[i],u)
        for j in firstindex(spectra):i-1
            disjoint(spectra[i],spectra[j])
        end
    end
    guarded(() -> _flat_traces!(spectra,p,u),p)
end
function _flat_traces!(spectra,p,u)
    length(spectra) == p.order || throw(DimensionMismatch("flat_traces! requires one spectrum array per HOS degree (expected $(p.order), got $(length(spectra)))"))
    op = velocity_workspace(p)
    for z in spectra
        check_size(z, op.grid.spectral_size)
    end
    lift_state!(op,u)
    if p.order == 1
        copyto!(spectra[1],op.work.psi)
    else
        triangle!(op,false,spectra)
    end
    spectra
end

function gradients!(p, need_slope)
    w = p.work
    fill!(w.p2, 0)
    if need_slope
        fill!(w.slope2, 0)
        fill!(w.cross, 0)
    end
    for a in eachindex(w.p)
        k = p.symbols.grad[a]
        b = derivative_values!(w.p[a], p, w.psi, k)
        @. w.p2 += b * b
        if need_slope
            s = derivative_values!(w.field, p, w.eta, k)
            @. w.slope2 += s * s
            @. w.cross += s * b
        end
    end
end

# The quadratic transport is −div(η ∇ψ). Differentiate before restricting
# to keep both signs of every retained Nyquist cosine.
function horizontal_flux!(p)
    w, fft = p.work, p.padded_fft
    eta = w.powers[1]
    for a in eachindex(w.p)
        k, b = p.symbols.grad[a], w.p[a]
        @. w.field = (eta / p.scale) * b
        z = forward!(fft.scratch, fft, w.field)
        @. w.flux -= im * k * z
    end
end

"""
    dirichlet_neumann!(out, problem, state)

Return the Galerkin projection of the normal flux through total degree M.
This operator is linear in the potential and symmetric in the interpolant
inner product. It is the elevation rate for West's time evolution.

The result is a packed spectrum in length per time, positive upward. For velocity truncation the actual elevation rate is available through `dirichlet_neumann`. Use independent problems for concurrent calls. The flux expansion uses the surface operator of [Craig and Sulem (1993)](@cite:Craig1993).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> iszero(dirichlet_neumann!(similar(u.eta),p,u))
true
```
"""
function dirichlet_neumann!(out::Array{Complex{T},D}, p::HOSProblem{T,D},
                            u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    check_size(out, p.domain.spectral_size)
    disjoint(out,u)
    guarded(() -> _dirichlet_neumann!(out,p,u),p)
end
function _dirichlet_neumann!(out,p,u)
    if p.order == 1
        @. out = p.base.flat * u.psi
    else
        op = p.spatial
        lift_surface!(op, u, p.depth)
        triangle!(op, true)
        gradients!(op, false)
        horizontal_flux!(op)
        w = op.work
        @. w.flux += op.symbols.flat * w.psi
        restrict!(out, op.band, w.flux)
    end
    out[1] = 0
    out
end

# Recover the highest vertical velocity from the normal flux. Degrees one
# and two have simpler formulas since the slope square starts at degree two.
function top_speed!(p)
    w, fft, m = p.work, p.padded_fft, p.order
    top = w.speeds[m]
    if m == 1
        multiplier_values!(top, p, w.psi, p.symbols.flat)
    elseif m == 2
        multiplier_values!(w.field, p, w.psi, p.symbols.lap)
        backward!(top, fft, copyto!(fft.scratch,w.flux))
        eta = w.powers[1]
        @. top += (eta / p.scale) * w.field
    else
        # The highest flux has support at most m input bands.
        @inbounds for k in eachindex(w.flux)
            fft.scratch[k] = p.degree[k] <= m ? w.flux[k] : zero(eltype(w.flux))
        end
        backward!(top, fft, fft.scratch)
        lower = w.speeds[m-2]
        @. top -= w.slope2 * lower
    end
end

function velocity_sum!(p, u, depth)
    w = p.work
    lift_surface!(p, u, depth)
    p.order > 1 && triangle!(p, false)
    if p.order >= 3
        fill!(w.slope2, 0)
        for k in p.symbols.grad
            slope = derivative_values!(w.field, p, w.eta, k)
            @. w.slope2 += slope * slope
        end
    end
    top_speed!(p)
    copyto!(w.field, w.speeds[1])
    for m in 2:p.order
        w.field .+= w.speeds[m]
    end
    w.field
end

"""
    surface_velocity_grid!(out, problem, state)

Evaluate the full, uncut vertical velocity at the nodes of `velocity_grid(problem)`.

The output is a real array of upward speeds in length per time on the full padded velocity grid. Use independent problems for concurrent calls. The vertical expansion follows [Dommermuth and Yue (1987)](@cite:Dommermuth1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> iszero(surface_velocity_grid!(zeros(velocity_grid(p).sizes),p,u))
true
```
"""
function surface_velocity_grid!(out::Array{T,D}, p::HOSProblem{T,D}, u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    check_size(out, p.velocity_size)
    disjoint(out,u)
    guarded(() -> _surface_velocity_grid!(out,p,u),p)
end
function _surface_velocity_grid!(out,p,u)
    copyto!(out, velocity_sum!(velocity_workspace(p),u,p.depth))
end

"""
    surface_velocity!(out, problem, state)

Return the orthogonal projection of the surface vertical velocity onto the state band.

The result is a packed spectrum of upward speed in length per time, including both signed representatives of each retained end mode. Use independent problems for concurrent calls. The vertical expansion follows [Dommermuth and Yue (1987)](@cite:Dommermuth1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> iszero(surface_velocity!(similar(u.eta),p,u))
true
```
"""
function surface_velocity!(out::Array{Complex{T},D}, p::HOSProblem{T,D}, u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    check_size(out, p.domain.spectral_size)
    disjoint(out,u)
    guarded(() -> _surface_velocity!(out,p,u),p)
end
function _surface_velocity!(out,p,u)
    if p.order == 1
        @. out = p.base.flat * u.psi
    else
        op = p.spatial
        speed = velocity_sum!(op,u,p.depth)
        restrict!(out, op.band, forward!(op.padded_fft.scratch, op.padded_fft, speed))
    end
    out
end

function project_field!(out, p, field)
    restrict!(out, p.band, forward!(p.padded_fft.scratch, p.padded_fft, field))
end

function west_rates!(du, p)
    w, m = p.work, p.order
    if m == 1
        fill!(du.eta, 0)
        fill!(du.psi, 0)
        return
    end
    triangle!(p, m <= 3)
    gradients!(p, m >= 4)
    if m <= 3
        horizontal_flux!(p)
    else
        # The last flux comes from the layer integral. The preceding fluxes
        # share one forward transform. The linear flux stays spectral.
        @. w.field = -w.cross
        for i in 2:m-1
            w.field .+= w.speeds[i]
        end
        for i in 1:m-3
            speed = w.speeds[i]
            @. w.field += w.slope2 * speed
        end
        w.flux .+= forward!(p.padded_fft.scratch, p.padded_fft, w.field)
    end
    restrict!(du.eta, p.band, w.flux)
    du.eta[1] = 0

    # See West1987, Eqs. (12)–(14), and Schaffer2008, Eqs. (4.1)–(4.3).
    # Off-diagonal velocity pairs occur twice in the Bernoulli square.
    @. w.field = -w.p2 / 2
    unit = one(eltype(w.field))
    for i in 1:m÷2, j in i:m-i
        a, b = w.speeds[i], w.speeds[j]
        weight = i == j ? unit/2 : unit
        if i+j <= m-2
            @. w.field += weight * a * b * (1 + w.slope2)
        else
            @. w.field += weight * a * b
        end
    end
    project_field!(du.psi, p, w.field)
end

function dy_rates!(du, p)
    w, m = p.work, p.order
    m > 1 && triangle!(p, false)
    gradients!(p, true)
    top_speed!(p)
    fill!(w.moment, 0)
    for i in 2:m
        w.moment .+= w.speeds[i]
    end
    u = w.speeds[1]
    # Dommermuth1987, Eq. (2.8). The mean of this finite-order elevation
    # rate can differ from zero. The flat linear flux is added spectrally.
    @. w.field = w.moment + w.slope2 * (u + w.moment) - w.cross
    project_field!(du.eta, p, w.field)
    @. w.field = ((1 + w.slope2) * (u + w.moment) * (u + w.moment) - w.p2) / 2
    project_field!(du.psi, p, w.field)
end

function nonlinear_rates!(du::WaveState{T,D}, p::HOSProblem{T,D}, u::WaveState{T,D}) where {T,D}
    check_pair(p,du,u)
    guarded(() -> _nonlinear_rates!(du,p,u),p)
end
function _nonlinear_rates!(du,p,u)
    p.force_calls[] += 1
    if !(p.truncation isa West && p.order == 1)
        lift_surface!(p.spatial, u, p.depth)
    end
    if p.truncation isa West
        west_rates!(du,p.spatial)
    else
        dy_rates!(du,p.spatial)
    end
    du
end

"""
    rhs!(du, problem, state)

Write the two Zakharov rates, including the linear gravity terms, to a
separate state. The Bernoulli gauge is fixed with zero applied pressure,
so the spatially uniform potential evolves. All work arrays are reused.
Float32 and Float64 evaluations allocate zero Julia heap bytes after
compilation. BigFloat arithmetic allocates its variable-precision scalars.

The rates have units of length per time and squared speed, respectively. Use independent problems for concurrent calls. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> rhs!(similar(u),p,u).psi[2] ≈ -0.01
true
```
"""
function rhs!(du::WaveState{T,D}, p::HOSProblem{T,D}, u::WaveState{T,D}) where {T,D}
    check_pair(p,du,u)
    guarded(() -> _rhs!(du,p,u),p)
end
function _rhs!(du,p,u)
    _nonlinear_rates!(du,p,u)
    @. du.eta += p.base.flat * u.psi
    @. du.psi -= p.gravity * u.eta
    du
end
