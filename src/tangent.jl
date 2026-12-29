# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Differentiate each homogeneous trace before forming the Bernoulli square.
# The same padded band and degree projection as for the primal rates apply.
"""
    residual(problem, state)

Evaluate the autonomous surface equations in a new wave state. The two spectra represent upward elevation rate and potential rate in length per time and squared speed.

Use independent problems for concurrent calls. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> residual(p,u).psi[2] ≈ -0.01
true
```
"""
residual(p::HOSProblem{T,D},u::WaveState{T,D}) where {T,D} = rhs!(WaveState(p),p,u)
"""
    jacobian_action(problem, state, direction)

Differentiate `residual` along a real perturbation of both surface fields. The new state holds Fourier coefficients of the two rates in length per time and squared speed for a dimensionless perturbation parameter.

Use independent problems for concurrent calls. The flux expansion uses the surface operator of [Craig and Sulem (1993)](@cite:Craig1993).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> jacobian_action(p,u,u).psi[2] ≈ -0.01
true
```
"""
jacobian_action(p::HOSProblem{T,D},u::WaveState{T,D},v::WaveState{T,D}) where {T,D} =
    jacobian_action!(WaveState(p),p,u,v)

"""
    jacobian_action!(out, problem, state, direction)

Differentiate every retained degree of the surface expansion, with a real perturbation parameter. Store the upward elevation rate and potential rate in `out`, which must be disjoint from both inputs. The rates have units of length per time and squared speed.

Use independent problems for concurrent calls. The flux expansion uses the surface operator of [Craig and Sulem (1993)](@cite:Craig1993).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> jacobian_action!(similar(u),p,u,u).psi[2] ≈ -0.01
true
```
"""
function jacobian_action!(out::WaveState{T,D}, p::HOSProblem{T,D},
                          u::WaveState{T,D}, v::WaveState{T,D}) where {T,D}
    check_pair(p,out,u)
    check_pair(p,out,v)
    guarded(() -> _jacobian!(out,p,u,v),p)
end

function _jacobian!(out,p,u,v)
    op, m = p.spatial, p.order
    if m == 1 && p.truncation isa West
        @. out.eta = p.base.flat * v.psi
        @. out.psi = -p.gravity * v.eta
        return out
    end
    w, fft, scale = op.work, op.padded_fft, op.scale
    lift_state!(op,u)
    traces = [similar(w.trace) for _ in 1:m]
    triangle!(op,false,traces)
    rates = trace_tangent(p,v,op,traces)
    a = lift!(similar(w.eta),op.band,v.eta)
    b = rates[1]
    α = backward!(similar(w.field),fft,copyto!(fft.scratch,a))
    α .*= scale
    S, dS, dC, dQ = ntuple(_ -> zero(w.field),4)
    for k in op.symbols.grad
        x,y,dx,dy = map(z -> derivative_values!(similar(w.field),op,z,k),(w.eta,w.psi,a,b))
        @. S += x*x
        @. dS += 2*x*dx
        @. dC += x*dy + dx*y
        @. dQ += 2*y*dy
    end
    U, dU = w.speeds, [zero(w.field) for _ in 1:m]
    for i in 1:m, j in 0:m-i
        r = i+j
        x = multiplier_values!(w.field,op,traces[i],op.vertical[j+1])
        dx = multiplier_values!(w.moment,op,rates[i],op.vertical[j+1])
        if j == 0
            @. U[r] += scale*x
            @. dU[r] += scale*dx
        else
            q = w.powers[j]
            prev = j == 1 ? one(scale) : w.powers[j-1]
            @. U[r] += scale*(q*x)
            @. dU[r] += scale*(q*dx + prev*α*x)
        end
    end
    de, dp = w.cross, w.p2
    @. de = -dC
    @. dp = -dQ/2
    if p.truncation isa West
        for i in 1:m
            @. de += dU[i]
            if i <= m-2
                @. de += dS*U[i] + S*dU[i]
            end
            for j in 1:m-i
                @. dp += U[i]*dU[j]
                if i+j <= m-2
                    @. dp += S*U[i]*dU[j] + dS*U[i]*U[j]/2
                end
            end
        end
    else
        for i in 2:m
            U[1] .+= U[i]
            dU[1] .+= dU[i]
        end
        @. de += (1+S)*dU[1] + dS*U[1]
        @. dp += (1+S)*U[1]*dU[1] + dS*U[1]*U[1]/2
    end
    project_field!(out.eta,op,de)
    project_field!(out.psi,op,dp)
    p.truncation isa West && (out.eta[1] = 0)
    @. out.psi -= p.gravity*v.eta
    out
end

# Differentiate the triangular solve with respect to a general perturbation.
function trace_tangent(p, du, op, traces)
    fft, w = op.padded_fft, op.work
    rates = [similar(w.trace) for _ in 1:p.order]
    lift!(rates[1], op.band, du.psi)
    p.order == 1 && return rates
    δη = similar(w.field)
    backward!(δη, fft, lift!(fft.scratch, op.band, du.eta))
    δη .*= op.scale
    for row in w.traces
        fill!(row, 0)
    end
    for i in 1:p.order
        adot = rates[i]
        if i > 1
            forward!(adot, fft, w.traces[i-1])
            @inbounds for k in eachindex(adot)
                op.degree[k] > i && (adot[k] = 0)
            end
        end
        for j in 1:p.order-i
            dest = w.traces[i+j-1]
            multiplier_values!(w.field, op, adot, op.vertical[j])
            power = w.powers[j]
            @. dest -= power * w.field
            multiplier_values!(w.field, op, traces[i], op.vertical[j])
            if j == 1
                @. dest -= δη * w.field
            else
                previous = w.powers[j-1]
                @. dest -= δη * previous * w.field
            end
        end
    end
    rates
end
