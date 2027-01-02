# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

export MELHOSProblem, MELWaveState, mel_particles, mel_regrid!, mel_rhs!

"""
    MELHOSProblem(domain; order=3, depth=Inf, gravity=981//100, density=1,
                  truncation=West(), velocity_mode=:lagrangian)
    MELHOSProblem(eulerian::HOSProblem; velocity_mode=:lagrangian)

Track a periodic free surface by its horizontal displacements, height and
potential in one or two horizontal dimensions. Lengths and depth use the same
units. Gravity is positive and depth is positive downwards, possibly infinite.
A WaterWaveBase periodic box supplies its own physical defaults.

The material equations are those of [Fouques and Pákozdi (2020)](@cite:Fouques2020),
equations (12) and (13). Here a Fourier interpolant and a Newton solve invert
the horizontal map at each stage. This graph formulation replaces their
double Taylor expansion in equations (17) and (18) and extends the marker
equations to two horizontal axes. The embedded `p.eulerian` evaluates the
Dirichlet–Neumann operator of [West et al. (1987)](@cite:West1987) or the
velocity truncation of [Dommermuth and Yue (1987)](@cite:Dommermuth1987).

The horizontal marker speed is the fluid speed for `:lagrangian`, half of
it for `:semi_lagrangian` and zero for `:eulerian`. The latter two choices
include the corresponding tangential transport in both surface equations.
The map must remain one-to-one. Use `mel_regrid!` before severe compression
or loss of resolution. Direct Fourier evaluation costs quadratic work in
the number of markers and linear storage beyond the HOS workspace.
The marker equations use explicit time stepping. Resolve the shortest waves
as well as the motion of the markers. No smoothing is applied automatically.
Use `diagnostics(p,s)` to monitor volume, momentum and energy on the uniform
grid. These are physical invariants of the full water-wave problem. Finite
HOS order and marker interpolation can produce drift, so this model returns
an empty `conserved_quantities(p,s)` and makes no exact conservation claim.

```jldoctest
julia> using HighOrderSpectral

julia> p = MELHOSProblem(PeriodicDomain(17,2pi); depth=1, gravity=1);

julia> bathymetry(p) == 1 && p.eulerian.truncation isa West
true
```
"""
struct MELHOSProblem{T,D,H<:HOSProblem{T,D}} <: B.AbstractWaveProblem{D,T}
    eulerian::H
    velocity_mode::Symbol
    function MELHOSProblem(e::HOSProblem{T,D}; velocity_mode=:lagrangian) where {T,D}
        velocity_mode isa Symbol &&
            velocity_mode in (:lagrangian, :semi_lagrangian, :eulerian) ||
            throw(ArgumentError("choose :lagrangian, :semi_lagrangian or :eulerian"))
        new{T,D,typeof(e)}(e,velocity_mode)
    end
end

function MELHOSProblem(d::Union{PeriodicDomain,B.PeriodicBoxDomain};
                       order=3, truncation=West(), velocity_mode=:lagrangian,
                       depth=d isa PeriodicDomain ? Inf : d.depth,
                       gravity=d isa PeriodicDomain ? 981//100 : d.gravity,
                       density=d isa PeriodicDomain ? 1 : d.density)
    order isa Int || throw(ArgumentError("order must be a positive Int"))
    truncation isa Union{West,DommermuthYue} ||
        throw(ArgumentError("choose West() or DommermuthYue()"))
    all(x -> x isa Real && !(x isa Bool), (depth,gravity,density)) ||
        throw(ArgumentError("give real depth, gravity and density"))
    MELHOSProblem(HOSProblem(d; order,depth,gravity,density,truncation); velocity_mode)
end

function Base.show(io::IO, p::MELHOSProblem)
    print(io,"MELHOSProblem(",p.eulerian,"; velocity_mode=:",p.velocity_mode,")")
end

"""
    MELWaveState(p::MELHOSProblem)
    MELWaveState(p, eta, psi; dx=nothing)
    MELWaveState(p, wave::WaveState)

Create independent nodal arrays on the reference grid. Omit both fields for
rest, supply real arrays, constants or functions of the coordinates, or pass
an Eulerian HOS state such as `stokes_wave(p.eulerian; steepness=0.1).state`.
The default labels are uniformly spaced. With an initial displacement `dx`
the two supplied fields are **marker values**, indexed by the reference
coordinates. Give one array per horizontal direction in a tuple. A vector
alone also suffices on a line.

The convention follows [Fouques and Pákozdi (2020)](@cite:Fouques2020),
equation (1). Each `s.dx[a]` is a periodic displacement in length units.
The lifted position is `ξ[a] + s.dx[a]` including any accumulated drift.
The arrays `s.z` and `s.phi` hold elevation positive upwards and potential
in length squared per time. Use `WaveState(p,s)` for the corresponding
Eulerian Fourier coefficients. Surface accessors return uniform grid values
in the surface variables of [West et al. (1987)](@cite:West1987) and
[Dommermuth and Yue (1987)](@cite:Dommermuth1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = MELHOSProblem(PeriodicDomain(17,2pi); gravity=1);

julia> s = MELWaveState(p, x -> cos(x)/20, x -> sin(x)/20);

julia> iszero(s.dx[1]) && surface_elevation(p,s)[1] ≈ 0.05
true
```
"""
struct MELWaveState{T<:AbstractFloat,D} <: B.AbstractWaveState{D,T}
    dx::NTuple{D,Array{T,D}}
    z::Array{T,D}
    phi::Array{T,D}
    function MELWaveState(dx::NTuple{D,Array{T,D}}, z::Array{T,D},
                          phi::Array{T,D}) where {T<:AbstractFloat,D}
        fields = (dx...,z,phi)
        for i in eachindex(fields)
            check_size(fields[i],size(z))
            for j in 1:i-1
                disjoint(fields[i],fields[j])
            end
        end
        new{T,D}(dx,z,phi)
    end
end

components(s::MELWaveState) = (s.dx...,s.z,s.phi)
Base.similar(s::MELWaveState) = MELWaveState(map(similar,s.dx),similar(s.z),similar(s.phi))
Base.copy(s::MELWaveState) = MELWaveState(map(copy,s.dx),copy(s.z),copy(s.phi))

function _mel_separate(out,s)
    for a in components(out), b in components(s)
        disjoint(a,b)
    end
end

function Base.copyto!(out::MELWaveState{T,D}, s::MELWaveState{T,D}) where {T,D}
    out === s && return out
    _mel_separate(out,s)
    foreach(a -> check_size(a,size(s.z)),components(out))
    foreach(a -> check_size(a,size(s.z)),components(s))
    foreach(copyto!,components(out),components(s))
    out
end

function Base.show(io::IO, s::MELWaveState{T,D}) where {T,D}
    print(io,"MELWaveState{",T,",",D,"}(",join(size(s.z)," × ")," markers)")
end

@inline _mel_label(d::PeriodicDomain{T,D}, I) where {T,D} =
    ntuple(a -> (I[a]-1)*(d.lengths[a]/d.sizes[a]),Val(D))

function _mel_field(d::PeriodicDomain{T}, f) where T
    if f isa AbstractArray
        check_size(f,d.sizes)
        all(axis -> first(axis) == 1,axes(f)) ||
            throw(ArgumentError("marker arrays must use one-based indexing"))
    elseif !(f isa Real || applicable(f,zero.(d.lengths)...))
        throw(ArgumentError("give a real field, a nodal array, or a function of position"))
    end
    values = Array{T}(undef,d.sizes)
    for I in CartesianIndices(values)
        y = f isa AbstractArray ? f[I] : f isa Real ? f : f(_mel_label(d,I)...)
        y isa Real && !(y isa Bool) || throw(ArgumentError("expected real marker data"))
        values[I] = T(y)
    end
    values
end

function _mel_wet(e,z)
    all(isfinite,z) || throw(DomainError(:z,"nonfinite surface elevation"))
    minimum(z) > -e.depth || throw(DomainError(minimum(z),"surface reaches the bed"))
end

function _mel_check(p,s)
    for field in components(s)
        check_size(field,p.eulerian.domain.sizes)
        all(isfinite,field) || throw(DomainError(:markers,"nonfinite marker data"))
    end
    _mel_wet(p.eulerian,s.z)
end

function _mel_validate(p,s)
    _mel_check(p,s)
    _mel_map(p,s)
    nothing
end

function MELWaveState(p::MELHOSProblem{T,D}, eta=0, psi=0; dx=nothing) where {T,D}
    d = p.eulerian.domain
    disp = if isnothing(dx)
        ntuple(_ -> zeros(T,d.sizes),Val(D))
    else
        inputs = D == 1 && !(dx isa Tuple) ? (dx,) : dx
        inputs isa Tuple && length(inputs) == D ||
            throw(DimensionMismatch("give one displacement per horizontal direction"))
        map(f -> _mel_field(d,f),inputs)
    end
    s = MELWaveState(disp,_mel_field(d,eta),_mel_field(d,psi))
    _mel_validate(p,s)
    s
end

function MELWaveState(p::MELHOSProblem{T,D}, wave::WaveState{T,D}) where {T,D}
    e = p.eulerian
    check_state(e,wave)
    MELWaveState(p,surface_elevation(e,wave),surface_potential(e,wave))
end

# Packed real series. Double interior positive x modes once, then take the
# real part. An even end mode is a cosine in its own axis, including when
# both axes are even. Its off-grid derivative is generally nonzero.
function _mel_pack_spectrum(e::HOSProblem{T}, f) where T
    c = copy(f)
    m = (e.domain.sizes[1]-1) ÷ 2 + 1
    for I in CartesianIndices(c)
        2 <= I[1] <= m && (c[I] *= 2)
    end
    all(isfinite,c) || throw(DomainError(:series,"nonfinite Fourier coefficients"))
    c
end

function _mel_series(e::HOSProblem{T}, values) where T
    d = e.domain
    c = spectrum!(Array{Complex{T}}(undef,d.spectral_size),e,values)
    _mel_pack_spectrum(e,c)
end

function _mel_basis(d::PeriodicDomain{T,D}) where {T,D}
    arrays = ntuple(a -> Vector{Complex{T}}(undef,d.spectral_size[a]),Val(D))
    (; value=arrays, slope=map(similar,arrays))
end

function _mel_basis!(b,d,x,derivative)
    for a in eachindex(x)
        n = d.sizes[a]
        k = d.wavenumbers[a]
        v, g = b.value[a], b.slope[a]
        phase = cis(d.twopi*(rem(x[a],d.lengths[a])/d.lengths[a]))
        v[1] = one(eltype(v))
        g[1] = zero(eltype(g))
        @inbounds for j in 2:n÷2+1
            v[j] = v[j-1]*phase
            derivative && (g[j] = im*k[j]*v[j])
        end
        if iseven(n)
            j = n÷2+1
            derivative && (g[j] = real(g[j]))
            v[j] = real(v[j])
        end
        @inbounds for j in n÷2+2:length(v)
            v[j] = conj(v[n-j+2])
            derivative && (g[j] = conj(g[n-j+2]))
        end
    end
    b
end

@inline function _mel_sum(c::AbstractVector, v)
    s = zero(eltype(c))
    @inbounds for i in eachindex(c)
        s += c[i]*v[1][i]
    end
    real(s)
end

@inline function _mel_sum(c::AbstractMatrix, v)
    s = zero(eltype(c))
    @inbounds for j in axes(c,2)
        t = zero(eltype(c))
        for i in axes(c,1)
            t += c[i,j]*v[1][i]
        end
        s += t*v[2][j]
    end
    real(s)
end

@inline _mel_det(A::Tuple{T}) where T = A[1]
@inline _mel_det(A) = A[1]*A[4]-A[2]*A[3]
@inline _mel_solve(A,r::Tuple{T}) where T = (r[1]/A[1],)
@inline function _mel_solve(A,r)
    det = _mel_det(A)
    ((A[4]*r[1]-A[2]*r[2])/det,(A[1]*r[2]-A[3]*r[1])/det)
end

# The Jacobian is stored in row-major order. The Fourier coefficients of
# the uniform drift have been removed so even many laps cost one inversion.
@inline function _mel_jacobian(b,c::Tuple{C}) where C
    (1+_mel_sum(c[1],b.slope),)
end
@inline function _mel_jacobian(b,c)
    x = (b.slope[1],b.value[2])
    y = (b.value[1],b.slope[2])
    (1+_mel_sum(c[1],x),_mel_sum(c[1],y),_mel_sum(c[2],x),1+_mel_sum(c[2],y))
end

_mel_fold() = throw(DomainError(:markers,
    "horizontal map folds or is too close to singular to invert safely"))

# Enclose every entry of the gradient by summing the absolute Fourier
# coefficients. If that does not suffice, cover the torus by boxes and
# bound variations from the centre using absolute second derivatives.
function _mel_bounds(d::PeriodicDomain{T,D},c,radii=nothing) where {T,D}
    ntuple(Val(D*D)) do l
        i, j = (l-1)÷D+1, (l-1)%D+1
        s = zero(T)
        for I in CartesianIndices(c[i])
            term = abs(c[i][I])*abs(d.wavenumbers[j][I[j]])
            if !isnothing(radii)
                term *= sum(a -> abs(d.wavenumbers[a][I[a]])*radii[a],1:D)
            end
            s += term
        end
        s
    end
end

@inline _mel_margin(A,r::Tuple{T}) where T = A[1]-r[1]
@inline function _mel_margin(A,r)
    _mel_det(A) - abs(A[1])*r[4] - abs(A[4])*r[1] - r[1]*r[4] -
        abs(A[2])*r[3] - abs(A[3])*r[2] - r[2]*r[3]
end

function _mel_orientation(d::PeriodicDomain{T,D},c,b) where {T,D}
    bound = _mel_bounds(d,c)
    id = D == 1 ? (one(T),) : (one(T),zero(T),zero(T),one(T))
    tol = 32eps(T)*(1+maximum(bound))^D
    isfinite(tol) || _mel_fold()
    _mel_margin(id,bound) > tol && return
    # At a fixed level every box has the same radii. Only subdivide boxes
    # whose determinant enclosure straddles zero.
    centres = [d.lengths ./ 2]
    radii = first(centres)
    for _ in 1:48
        error = _mel_bounds(d,c,radii)
        pending = empty(centres)
        for x in centres
            _mel_basis!(b,d,x,true)
            A = _mel_jacobian(b,c)
            _mel_det(A) > tol || _mel_fold()
            _mel_margin(A,error) > tol && continue
            for I in CartesianIndices(ntuple(_ -> 2,Val(D)))
                push!(pending,ntuple(a -> x[a]+(2I[a]-3)*radii[a]/2,Val(D)))
            end
            length(pending) > 65536 && _mel_fold()
        end
        isempty(pending) && return
        centres = pending
        radii = radii ./ 2
    end
    _mel_fold()
end

function _mel_map(p,s)
    all(iszero,s.dx) && return nothing
    e = p.eulerian
    d = e.domain
    offset = map(first,s.dx)
    if all(v -> allequal(v),s.dx)
        c = map(_ -> zeros(Complex{eltype(d)},d.spectral_size),s.dx)
        drift = rem.(offset,d.lengths)
        return (; c,drift,b=_mel_basis(d))
    end
    c = map((v,o) -> _mel_series(e,v .- o),s.dx,offset)
    drift = map((v,o,L) -> rem(rem(o,L)+rem(real(v[1]),L),L),c,offset,d.lengths)
    for v in c
        v[1] = zero(eltype(v))
    end
    b = _mel_basis(d)
    _mel_orientation(d,c,b)
    (; c,drift,b)
end

function _mel_inverse(d::PeriodicDomain{T},m,x) where T
    target = x .- rem.(m.drift,d.lengths)
    y = target
    # Work on the lift, so a step across a periodic seam is continuous.
    # Scale the residual by each period, including in a long narrow box.
    for _ in 1:36
        _mel_basis!(m.b,d,y,true)
        r = (y .- target) .+ map(c -> _mel_sum(c,m.b.value),m.c)
        err = maximum(abs,r ./ d.lengths)
        err <= 4eps(T) && return m.b.value
        A = _mel_jacobian(m.b,m.c)
        _mel_det(A) > 0 || _mel_fold()
        step = _mel_solve(A,r)
        for trial in 1:24
            z = y .- step
            _mel_basis!(m.b,d,z,false)
            q = (z .- target) .+ map(c -> _mel_sum(c,m.b.value),m.c)
            if maximum(abs,q ./ d.lengths) < err
                y = z
                break
            end
            trial == 24 && throw(DomainError(x,"marker inversion stalled, regrid earlier"))
            step = step ./ 2
        end
    end
    throw(DomainError(x,"marker inversion did not converge, regrid earlier"))
end

function _mel_grid(p::MELHOSProblem{T,D},s::MELWaveState{T,D}) where {T,D}
    _mel_check(p,s)
    m = _mel_map(p,s)
    isnothing(m) && return (s.z,s.phi)
    e = p.eulerian
    z, phi = similar(s.z), similar(s.phi)
    height, potential = _mel_series(e,s.z), _mel_series(e,s.phi)
    for I in CartesianIndices(z)
        v = _mel_inverse(e.domain,m,_mel_label(e.domain,I))
        z[I] = _mel_sum(height,v)
        phi[I] = _mel_sum(potential,v)
    end
    _mel_wet(e,z)
    all(isfinite,phi) || throw(DomainError(:phi,"nonfinite reconstructed potential"))
    z,phi
end

WaveState(p::MELHOSProblem{T,D},s::MELWaveState{T,D}) where {T,D} =
    WaveState(p.eulerian,_mel_grid(p,s)...)

"""
    mel_regrid!(state, p::MELHOSProblem)

Redistribute the markers on the uniform horizontal grid, returning `state`.
The inverse map is solved by damped Newton iteration with the derivative
of the trigonometric interpolant. Both height and potential are evaluated
at the same inverse labels before the displacements are reset. This
implements the change of coordinates discussed by
[Fouques and Pákozdi (2020)](@cite:Fouques2020), equations (23) to (25),
by direct inversion. The redistribution is the same for the expansions
of [West et al. (1987)](@cite:West1987) and
[Dommermuth and Yue (1987)](@cite:Dommermuth1987).

The operation preserves the reconstructed nodal fields to rounding accuracy.
It changes particle identities and discards the accumulated drift. Regrid
while the shortest scales in label space are still resolved. A folded or
numerically singular horizontal map raises `DomainError`.

```jldoctest
julia> using HighOrderSpectral

julia> p = MELHOSProblem(PeriodicDomain(17,2pi));

julia> s = MELWaveState(p, x -> cos(x+0.3), 0; dx=0.3);

julia> mel_regrid!(s,p);

julia> iszero(s.dx[1]) && s.z[1] ≈ 1
true
```
"""
function mel_regrid!(s::MELWaveState{T,D},p::MELHOSProblem{T,D}) where {T,D}
    z,phi = _mel_grid(p,s)
    copyto!(s.z,z)
    copyto!(s.phi,phi)
    for x in s.dx
        fill!(x,zero(T))
    end
    s
end

# The normal flux G = w - u⋅∇η and the trace gradient ∇ψ = u + w∇η
# determine all surface velocity components. Evaluate gradients directly
# from the recovered spectra at displaced markers so even-grid Nyquist
# cosines retain their exact off-node sine derivative.
function _mel_trace(p::MELHOSProblem{T,D},s) where {T,D}
    e = p.eulerian
    d = e.domain
    q = WaveState(p,s)
    if all(iszero,s.dx)
        gradient(f) = ntuple(Val(D)) do a
            physical!(zeros(T,d.sizes),e,im .* e.base.grad[a] .* f)
        end
        return (dirichlet_neumann(e,q),gradient(q.eta)...,gradient(q.psi)...)
    end
    G = dirichlet_neumann(e,q)
    cG = _mel_series(e,G)
    cη = _mel_pack_spectrum(e,q.eta)
    cψ = _mel_pack_spectrum(e,q.psi)
    fields = (G,ntuple(_ -> similar(G),Val(D))...,ntuple(_ -> similar(G),Val(D))...)
    b = _mel_basis(d)
    for I in CartesianIndices(s.z)
        x = _mel_label(d,I) .+ rem.(map(a -> a[I],s.dx),d.lengths)
        _mel_basis!(b,d,x,true)
        fields[1][I] = _mel_sum(cG,b.value)
        if D == 1
            fields[2][I] = _mel_sum(cη,b.slope)
            fields[3][I] = _mel_sum(cψ,b.slope)
        else
            bx = (b.slope[1],b.value[2])
            by = (b.value[1],b.slope[2])
            fields[2][I] = _mel_sum(cη,bx)
            fields[3][I] = _mel_sum(cη,by)
            fields[4][I] = _mel_sum(cψ,bx)
            fields[5][I] = _mel_sum(cψ,by)
        end
    end
    fields
end

function _mel_rates!(rate,p::MELHOSProblem{T,D},s,fraction) where {T,D}
    fields = _mel_trace(p,s)
    for I in eachindex(s.z)
        slope = ntuple(a -> fields[1+a][I],Val(D))
        grad = ntuple(a -> fields[1+D+a][I],Val(D))
        w = (fields[1][I]+sum(grad .* slope))/(1+sum(abs2,slope))
        u = grad .- w .* slope
        slip = (fraction-one(T)) .* u
        for a in 1:D
            rate.dx[a][I] = fraction*u[a]
        end
        rate.z[I] = w + sum(slip .* slope)
        rate.phi[I] = (sum(abs2,u)+w^2)/2 - p.eulerian.gravity*s.z[I] +
                      sum(slip .* grad)
    end
    all(a -> all(isfinite,a),components(rate)) ||
        throw(DomainError(:rate,"nonfinite marker velocity or potential rate"))
    rate
end

"""
    mel_rhs!(rate, p::MELHOSProblem, state)

Write the right-hand side into independent storage `rate = similar(state)`.
The material equations of [Fouques and Pákozdi (2020)](@cite:Fouques2020),
equations (12) and (13), give `Ẋ = u`, `Ż = w` and
`Φ̇ = (|u|² + w²)/2 − gZ`. The kinetic term has a positive sign because
the potential is differentiated along a fluid particle. For a marker with
horizontal speed `v`, add `(v − u)⋅∇η` and `(v − u)⋅∇ψ` to the last two
rates and set `Ẋ = v`.

The uniform HOS flux `G` is per horizontal area and comes from the expansion
of [West et al. (1987)](@cite:West1987) or the velocity approximation of
[Dommermuth and Yue (1987)](@cite:Dommermuth1987). The reconstruction uses
`w = (G + ∇ψ⋅∇η)/(1 + |∇η|²)` and `u = ∇ψ − w∇η`. The horizontal map must
have positive Jacobian everywhere. An unresolved or folded map raises
`DomainError`. The material Bernoulli products are evaluated at the markers.
Consequently discrete volume and energy are convergence diagnostics even
with the West flux. The finite-order marker scheme does not impose
exact conservation of the Eulerian HOS Hamiltonian.

```jldoctest
julia> using HighOrderSpectral

julia> p = MELHOSProblem(PeriodicDomain(17,2pi); gravity=1);

julia> s = MELWaveState(p, 0, x -> sin(x)/10);

julia> r = mel_rhs!(similar(s),p,s);

julia> r.dx[1][1] ≈ 0.1 && r.phi[1] ≈ 0.005
true
```
"""
function mel_rhs!(rate::MELWaveState{T,D}, p::MELHOSProblem{T,D},
                  s::MELWaveState{T,D}) where {T,D}
    foreach(v -> check_size(v,p.eulerian.domain.sizes),components(rate))
    _mel_separate(rate,s)
    fraction = p.velocity_mode === :lagrangian ? one(T) :
               p.velocity_mode === :eulerian ? zero(T) : one(T)/2
    _mel_rates!(rate,p,s,fraction)
end

"""
    mel_particles(p::MELHOSProblem, state)

Return copies of the lifted marker positions `x`, elevation `z`, potential
`phi`, horizontal fluid velocity `u` and upward fluid velocity `w`. The
horizontal quantities are vectors on a line and tuples of two arrays on
a plane. Positions include the mean drift of equation (1) of
[Fouques and Pákozdi (2020)](@cite:Fouques2020). Velocities have units of
length per time and always describe the fluid, even for fixed markers.
The flux used for velocity recovery follows the selected truncation of
[West et al. (1987)](@cite:West1987) or
[Dommermuth and Yue (1987)](@cite:Dommermuth1987).

```jldoctest
julia> using HighOrderSpectral

julia> p = MELHOSProblem(PeriodicDomain(9,2pi); velocity_mode=:eulerian);

julia> a = mel_particles(p,MELWaveState(p,0,sin));

julia> a.x[1] == 0 && a.u[1] ≈ 1
true
```
"""
function mel_particles(p::MELHOSProblem{T,D},s::MELWaveState{T,D}) where {T,D}
    r = _mel_rates!(similar(s),p,s,one(T))
    d = p.eulerian.domain
    x = ntuple(Val(D)) do a
        [_mel_label(d,I)[a]+s.dx[a][I] for I in CartesianIndices(s.z)]
    end
    (; x=D == 1 ? x[1] : x, z=copy(s.z), phi=copy(s.phi),
       u=D == 1 ? r.dx[1] : r.dx, w=r.z)
end

B.domain(p::MELHOSProblem) = B.domain(p.eulerian)
B.surface_representation(::MELHOSProblem) = B.GraphSurface()
bathymetry(p::MELHOSProblem) = bathymetry(p.eulerian)
bathymetry(p::MELHOSProblem{T,D},x::Vararg{Real,D}) where {T,D} = bathymetry(p.eulerian,x...)
function B.capabilities(p::MELHOSProblem{T,D}) where {T,D}
    B.SolverCapabilities(horizontal_dimension=D, domain_type=typeof(B.domain(p)),
        surface=B.GraphSurface(), arbitrary_precision=true, time_reversible=true,
        conserves_energy=false, conserves_momentum=false)
end

function surface_nodes(p::MELHOSProblem{T,D},s::MELWaveState{T,D}) where {T,D}
    z = surface_elevation(p,s)
    d = p.eulerian.domain
    labels = ntuple(a -> [_mel_label(d,I)[a] for I in CartesianIndices(z)],Val(D))
    (labels...,z)
end
surface_elevation(p::MELHOSProblem,s::MELWaveState) = copy(first(_mel_grid(p,s)))
surface_potential(p::MELHOSProblem,s::MELWaveState) = copy(last(_mel_grid(p,s)))

for name in (:volume,:excess_volume,:kinetic_energy,:potential_energy,:energy,:momentum,
             :diagnostics,:dirichlet_neumann,:normal_velocity,:peak_period)
    @eval $name(p::MELHOSProblem,s::MELWaveState) = $name(p.eulerian,WaveState(p,s))
end

function conserved_quantities(p::MELHOSProblem{T,D},s::MELWaveState{T,D}) where {T,D}
    _mel_validate(p,s)
    NamedTuple()
end

function reverse_flow!(s::MELWaveState)
    s.phi .= .-s.phi
    s
end
function reverse_flow!(s::MELWaveState{T,D},p::MELHOSProblem{T,D}) where {T,D}
    _mel_validate(p,s)
    reverse_flow!(s)
end

struct MELForce{P}
    problem::P
end
(f::MELForce)(rate,s,t) = mel_rhs!(rate,f.problem,s)
time_problem(p::MELHOSProblem) = W.SemilinearProblem(MELForce(p))
residual(p::MELHOSProblem,s::MELWaveState) = mel_rhs!(similar(s),p,s)

function TimeStepper(p::MELHOSProblem{T,D},s::MELWaveState{T,D};
                     method=LawsonCashKarp54(),kw...) where {T,D}
    _mel_validate(p,s)
    haskey(kw,:start_time) && _mel_time(T,kw[:start_time])
    TimeStepper(time_problem(p),s;method,kw...)
end
TimeStepper(p::MELHOSProblem;kw...) = TimeStepper(p,MELWaveState(p);kw...)
TimeStepper(p::MELHOSProblem,m::W.TimeMethod;kw...) = TimeStepper(p;method=m,kw...)

function _mel_time(::Type{T},t) where T
    t isa Real && !(t isa Bool) && isfinite(T(t)) && (iszero(t) || !iszero(T(t))) ||
        throw(ArgumentError("time must be real, finite and representable"))
    T(t)
end

function step!(s::MELWaveState{T,D},p::MELHOSProblem{T,D},h::Real,
               integrator::TimeStepper) where {T,D}
    q = integrator.problem
    q isa W.SemilinearProblem && q.nonlinear!.evaluate! isa MELForce &&
        q.nonlinear!.evaluate!.problem === p ||
        throw(ArgumentError("the stepper belongs to a different problem"))
    _mel_check(p,s)
    step!(s,integrator,_mel_time(T,h))
    _mel_validate(p,s)
    s
end
function step!(s::MELWaveState{T,D},p::MELHOSProblem{T,D},h::Real,
               method::W.TimeMethod=LawsonRK4()) where {T,D}
    step!(s,p,h,TimeStepper(p,s;method))
end

function evolve!(s::MELWaveState{T,D},p::MELHOSProblem{T,D},
                 span::Union{Real,Tuple{Real,Real}}; method=LawsonCashKarp54(),
                 period=nothing, adaptive=nothing, step=nothing, first_step=nothing,
                 max_step=nothing, rtol=nothing, atol=nothing, kw...) where {T,D}
    _mel_validate(p,s)
    haskey(kw,:start_time) && _mel_time(T,kw[:start_time])
    for t in (span isa Tuple ? span : (span,))
        _mel_time(T,t)
    end
    for h in (period,step,first_step,max_step,rtol)
        isnothing(h) || _mel_time(T,h) > 0 ||
            throw(ArgumentError("give positive step lengths, period and tolerance"))
    end
    adaptive isa Union{Nothing,Bool} || throw(ArgumentError("adaptive must be a Bool"))
    if !isnothing(atol)
        for tol in (atol isa Tuple ? atol : (atol,))
            _mel_time(T,tol) >= 0 || throw(ArgumentError("negative absolute tolerance"))
        end
    end
    adaptive = something(adaptive,isnothing(step) && W.has_error_estimate(method))
    adaptive && !isnothing(step) && throw(ArgumentError("fixed and adaptive steps conflict"))
    if !adaptive && !all(isnothing,(rtol,atol,max_step))
        throw(ArgumentError("fixed steps do not take adaptive tolerances or max_step"))
    end
    # Gravity-wave stability on the highest retained mode supplies a cap
    # even for a spatially constant initial condition with no peak period.
    e = p.eulerian
    ω = sqrt(e.gravity*maximum(e.base.flat))
    cap = inv(ω)
    isnothing(period) || (cap = min(cap,T(period)/16))
    opts = if adaptive
        r = T(something(rtol,1//10^7))
        a = something(atol,ntuple(i -> r*max(maximum(abs,components(s)[i]),
                         sqrt(eps(T)))/100,Val(D+2)))
        h = T(something(max_step,cap))
        (; rtol=r,atol=a,max_step=h,first_step=something(first_step,h/4))
    else
        (; step=something(step,first_step,cap/4))
    end
    run = evolve!(s,time_problem(p),span;method,opts...,kw...)
    _mel_validate(p,s)
    run
end

function time_reversal_check(s::MELWaveState{T,D},p::MELHOSProblem{T,D},
                             duration::Real;kw...) where {T,D}
    any(k -> haskey(kw,k),(:saveat,:stop_after,:start_time)) &&
        throw(ArgumentError("time reversal needs two complete unsampled durations"))
    t = _mel_time(T,duration)
    a = copy(s)
    v, h, m = excess_volume(p,s), energy(p,s), momentum(p,s)
    f = evolve!(a,p,t;kw...)
    scale(x,y) = iszero(y) ? x : x/y
    volume_drift = excess_volume(p,a)-v
    energy_drift = scale(energy(p,a)-h,h)
    length_m(x) = D == 1 ? abs(x) : hypot(x...)
    momentum_drift = scale(length_m(momentum(p,a) .- m),length_m(m))
    reverse_flow!(a)
    b = evolve!(a,p,t;kw...)
    reverse_flow!(a)
    f.time == t == b.time || error("time reversal needs equal complete durations")
    error_in(x,y) = scale(maximum(abs,x-y),maximum(abs,y))
    eta_error = error_in(a.z,s.z)
    psi_error = error_in(a.phi,s.phi)
    dx_error = maximum(map(error_in,a.dx,s.dx))
    return_error = max(dx_error,eta_error,psi_error)
    (; return_error,dx_error,eta_error,psi_error,energy_drift,volume_drift,momentum_drift,
       forward_time=f.time,backward_time=b.time,
       forward_accepted=f.accepted,forward_rejected=f.rejected,
       backward_accepted=b.accepted,backward_rejected=b.rejected)
end
