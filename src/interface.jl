# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

B.domain(p::HOSProblem{T,D}) where {T,D} =
    B.PeriodicBoxDomain{D,T}(p.domain.lengths,p.domain.sizes,p.depth,p.gravity,p.density)
B.surface_representation(::Union{HOSProblem,PeriodicDomain}) = B.GraphSurface()
"""
    bathymetry(problem[, coordinates...])

Return the still-water depth below `z = 0`, positive downwards, in the same
length unit as the horizontal coordinates. For `HOSProblem` and `MELHOSProblem`
the bed is flat (defaulting to infinite depth); for `VariableBedHOSProblem`
calling `bathymetry(problem)` returns the nodal depth array and
`bathymetry(problem, coordinates...)` evaluates the smooth spectral bathymetry
at the requested point.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> isinf(bathymetry(p,0.0))
true
```
"""
bathymetry(p::HOSProblem) = p.depth
bathymetry(p::HOSProblem{T,D}, ::Vararg{Real,D}) where {T,D} = p.depth
function B.capabilities(p::HOSProblem{T,D}) where {T,D}
    west = p.truncation isa West
    B.SolverCapabilities(horizontal_dimension=D, domain_type=typeof(B.domain(p)),
        surface=B.GraphSurface(), arbitrary_precision=true, time_reversible=true,
        conserves_energy=west, conserves_momentum=west && all(isodd,p.domain.sizes))
end
"""
    conserved_quantities(problem, state)

Return named excess volume and energy for West evolution, with total volume at finite depth and horizontal momentum on odd grids. Volume is relative to still water only for `excess_volume`. Energy and momentum include density. Integrals on a line are per unit transverse width. Velocity truncation returns an empty named tuple.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> conserved_quantities(p,u).energy == energy(p,u)
true
```
"""
function conserved_quantities(p::HOSProblem{T,D},u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    p.truncation isa West || return NamedTuple()
    c = (excess_volume=excess_volume(p,u), energy=energy(p,u))
    isfinite(p.depth) && (c = (; c...,volume=volume(p,u)))
    all(isodd,p.domain.sizes) ? (; c...,momentum=momentum(p,u)) : c
end

"""
    surface_elevation(problem, state)

Evaluate elevation on the periodic grid. The returned array is independent and measures length upward from still water.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> surface_elevation(p,u)[1] ≈ 0.02
true
```
"""
function surface_elevation(p::HOSProblem{T,D},u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    physical!(zeros(T,p.domain.sizes),p,u.eta)
end
"""
    surface_potential(problem, state)

Evaluate the velocity potential on the surface grid in length squared per time. The new array retains the spatially uniform potential.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> iszero(surface_potential(p,u))
true
```
"""
function surface_potential(p::HOSProblem{T,D},u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    physical!(zeros(T,p.domain.sizes),p,u.psi)
end
"""
    surface_nodes(problem, state)

Return new coordinate and elevation arrays `(x, eta)` or `(X, Y, eta)` of equal shape. Each axis runs from zero in steps of `L/N`, omitting the repeated endpoint. Elevation is positive upward. Coordinates and elevation share a length unit.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> x,η = surface_nodes(p,u);

julia> first(x) == 0 && first(η) ≈ 0.02
true
```
"""
function surface_nodes(p::HOSProblem{T,D},u::WaveState{T,D}) where {T,D}
    η = surface_elevation(p,u)
    coords = ntuple(Val(D)) do a
        [(i[a]-1)*(p.domain.lengths[a]/p.domain.sizes[a]) for i in CartesianIndices(η)]
    end
    (coords...,η)
end
"""
    dirichlet_neumann(problem, state)

Return physical flux per horizontal area, positive upward in length per time. West truncation uses the projected surface operator. Velocity truncation uses the full elevation rate of that model.

The flux expansion uses the surface operator of [Craig and Sulem (1993)](@cite:Craig1993).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> iszero(dirichlet_neumann(p,u))
true
```
"""
function dirichlet_neumann(p::HOSProblem{T,D},u::WaveState{T,D}) where {T,D}
    f = p.truncation isa West ? dirichlet_neumann!(similar(u.eta),p,u) : residual(p,u).eta
    physical!(zeros(T,p.domain.sizes),p,f)
end
"""
    normal_velocity(problem, state)

Divide the elevation rate by `√(1 + |∇η|²)` at each physical node. The result is outward normal speed in length per time.

The flux expansion uses the surface operator of [Craig and Sulem (1993)](@cite:Craig1993).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> iszero(normal_velocity(p,u))
true
```
"""
function normal_velocity(p::HOSProblem{T,D},u::WaveState{T,D}) where {T,D}
    f = dirichlet_neumann(p,u)
    metric = ones(T,size(f))
    for k in p.base.grad
        slope = physical!(similar(f),p,im .* k .* u.eta)
        @. metric += slope * slope
    end
    @. f /= sqrt(metric)
    f
end
reverse_flow!(u::WaveState{T,D},p::HOSProblem{T,D}) where {T,D} =
    (check_state(p,u); reverse_flow!(u))

"""
    wave_regime(problem, state; amplitude=nothing)

Classify the peak linear energy mode using its wavenumber and the water depth. Supply an optional amplitude in length units. The mean is excluded and a still surface has no peak.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> wave_regime(p,u;amplitude=0.02).regime == :deep
true
```
"""
function wave_regime(p::HOSProblem{T,D},u::WaveState{T,D}; amplitude=nothing) where {T,D}
    i = peak_index(p,u)
    B.wave_regime(sqrt(p.base.lap[i]),p.depth; amplitude)
end

function target_precision(::Type{R}, ::Type{T}, values) where {R<:AbstractFloat,T}
    isconcretetype(R) || throw(ArgumentError("a concrete target precision is required"))
    if T == BigFloat
        bits = maximum(precision,values)
        B.unit_roundoff(R) <= BigFloat(2)^(-bits) ||
            throw(ArgumentError("precision escalation would lose stored BigFloat bits"))
    elseif B.unit_roundoff(R) > B.unit_roundoff(T)
        throw(ArgumentError("precision escalation cannot narrow $T to $R"))
    end
end
reround(::Type{R},x) where R = R(x)
reround(::Type{BigFloat},x) = BigFloat(x;precision=precision(BigFloat))
function B.escalate_precision(d::PeriodicDomain{T},::Type{R}) where {T,R<:AbstractFloat}
    target_precision(R,T,d.lengths)
    PeriodicDomain(d.sizes,map(x -> reround(R,x),d.lengths); T=R)
end
function B.escalate_precision(p::HOSProblem{T,D},u::WaveState{T,D},::Type{R}) where {T,D,R<:AbstractFloat}
    check_state(p,u)
    d = B.escalate_precision(p.domain,R)
    if T == BigFloat
        target_precision(R,T,(p.depth,p.gravity,p.density))
        for a in components(u)
            target_precision(R,T,Iterators.flatten(((real(z),imag(z)) for z in a)))
        end
    end
    q = HOSProblem(d; p.order, p.truncation, depth=reround(R,p.depth),
                   gravity=reround(R,p.gravity),density=reround(R,p.density))
    convert_field(a) = map(z -> complex(reround(R,real(z)),reround(R,imag(z))),a)
    q, WaveState(convert_field(u.eta),convert_field(u.psi))
end

function B.symmetries(p::HOSProblem{T,D}) where {T,D}
    continuous = D == 2 && all(isodd,p.domain.sizes) ? (B.Translation2D(),) :
        Tuple(B.Translation1D(a) for a in 1:D if isodd(p.domain.sizes[a]))
    (continuous..., ntuple(B.SpatialReflection,D)...,
     (B.ShiftReflect(a,b) for a in 1:D for b in 1:D)..., B.TimeReversal())
end
function check_axis(p,a; continuous=false)
    1 <= a <= length(p.domain.sizes) || throw(ArgumentError("axis outside domain"))
    continuous && iseven(p.domain.sizes[a]) && throw(ArgumentError(
        "arbitrary translations require odd grid sizes along each translated axis"))
end
function translation(p,u,a,δ)
    check_state(p,u)
    check_axis(p,a;continuous=true)
    k = p.base.grad[a]
    factor = isnothing(δ) ? -im .* k : cis.(-eltype(p.domain)(δ) .* k)
    WaveState(factor .* u.eta,factor .* u.psi)
end
B.apply_symmetry(p::HOSProblem,s::B.Translation1D,u::WaveState,δ::Real) = translation(p,u,s.axis,δ)
B.symmetry_generator(p::HOSProblem,s::B.Translation1D,u::WaveState) = translation(p,u,s.axis,nothing)
B.apply_symmetry(p::HOSProblem{T,2},::B.Translation2D,u::WaveState{T,2},δ::Tuple{Real,Real}) where T =
    translation(p,translation(p,u,1,δ[1]),2,δ[2])
B.symmetry_generator(p::HOSProblem{T,2},::B.Translation2D,u::WaveState{T,2}) where T =
    (translation(p,u,1,nothing),translation(p,u,2,nothing))
function B.apply_symmetry(p::HOSProblem{T,D},s::B.SpatialReflection,u::WaveState{T,D}) where {T,D}
    check_state(p,u)
    check_axis(p,s.axis)
    out = similar(u)
    for (z,f) in zip(components(out),components(u)), j in axes(f,2), i in axes(f,1)
        w = f[i,1+mod(1-j,size(f,2))]
        z[i,j] = s.axis == 1 ? conj(w) : w
    end
    out
end
function B.apply_symmetry(p::HOSProblem,s::B.ShiftReflect,u::WaveState)
    check_axis(p,s.shift_axis)
    out = B.apply_symmetry(p,B.SpatialReflection(s.reflect_axis),u)
    a = s.shift_axis
    for z in components(out), i in CartesianIndices(z)
        isodd(p.domain.modes[a][i[a]]) && (z[i] = -z[i])
    end
    out
end
B.apply_symmetry(p::HOSProblem,::B.TimeReversal,u::WaveState) = reverse_flow!(copy(u),p)
