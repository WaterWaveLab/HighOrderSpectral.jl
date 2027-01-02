# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module AdjointCouplingTests

using Test
using HighOrderSpectral
using DoubleFloats: Double64
import WaveTimeSteppers as W
import WaterWaveBase as B

const precisions = (Float32,Float64,Double64,BigFloat)
const closures = (West(),DommermuthYue())
const H = HighOrderSpectral

limit(::Type{Float32}) = 2f-6
limit(::Type{Float64}) = 1e-15
limit(::Type{Double64}) = Double64(10)^(-31)
limit(::Type{BigFloat}) = BigFloat(10)^(-75)

function model(T,dims,m,tr,depth)
    lengths = ntuple(i -> T(5+i),length(dims))
    HOSProblem(PeriodicDomain(dims,lengths;T); order=m,truncation=tr,
               depth=T(depth),gravity=T(5)/2,density=T(1000))
end

# Independent signed Fourier sum. A Nyquist cosine splits between both
# signs on each even axis. Do not use the package's pairing or weights.
function pair(p,a,b)
    d = p.domain
    T = eltype(d)
    total = zero(T)
    for I in CartesianIndices(a.eta)
        weight = I[1] == 1 ? one(T) : T(2)
        for j in 1:ndims(a.eta)
            if 2*(I[j]-1) == d.sizes[j]
                weight /= j == 1 ? 4 : 2
            end
        end
        total += weight*real(conj(a.eta[I])*b.eta[I]+conj(a.psi[I])*b.psi[I])
    end
    total*prod(d.lengths)
end

shift(a,b,h) = WaveState(a.eta+h*b.eta,a.psi+h*b.psi)
same(a,b) = a.eta == b.eta && a.psi == b.psi
gap(a,b) = max(maximum(abs,a.eta-b.eta),maximum(abs,a.psi-b.psi))
size2(p,a) = sqrt(pair(p,a,a))
relative(p,jv,w,v,jw) = abs(pair(p,w,jv)-pair(p,jw,v))/
    (size2(p,w)*size2(p,jv)+size2(p,v)*size2(p,jw))

# Deterministic, dense, real inputs with nonzero means and endpoints.
function dense(p,seed,scale)
    T = eltype(p.domain)
    function values(s)
        x = zeros(T,p.domain.sizes)
        for j in eachindex(x)
            x[j] = T(mod(11j*j+(s+3)*j+7s,41)-20)/scale
        end
        x
    end
    WaveState(p,values(seed),values(seed+5))
end

function transpose_test(T,dims,m,tr,depth)
    p = model(T,dims,m,tr,depth)
    u,v,w = dense(p,1,512),dense(p,3,128),dense(p,8,128)
    saved = copy.((u,v,w))
    jv = jacobian_action(p,u,v)
    jw = B.adjoint_action(p,u,w)
    out = similar(w)
    @test adjoint_action!(out,p,u,w) === out
    @test same(out,jw)
    @test all(same.(saved,(u,v,w)))
    err = relative(p,jv,w,v,jw)
    @test err < limit(T)
    err
end

@testset "Real Parseval transpose including split endpoint modes" begin
    @test adjoint_action === B.adjoint_action
    for T in precisions
        worst = zero(T)
        for dims in ((7,),(3,3)), m in 1:5, tr in closures, depth in (1.25,Inf)
            worst = max(worst,transpose_test(T,dims,m,tr,depth))
        end
        for dims in ((6,),(4,3),(3,4),(4,4)), tr in closures, depth in (1.25,Inf)
            worst = max(worst,transpose_test(T,dims,3,tr,depth))
        end
        @info "Largest normalised adjoint defect" precision=T defect=Float64(worst)
    end
    p = model(Float64,(8,6),4,West(),Inf)
    u = dense(p,1,512)
    w = WaveState(p)
    w.eta[1] = 1
    @test same(adjoint_action(p,u,w),WaveState(p))
    w.psi[1] = 1
    @test adjoint_action(p,u,w).eta[1] == -p.gravity
end

# Binary fractions give identical initial data for the wide finite
# differences and the independent forward sensitivities.
function train(p,j)
    T = eltype(p.domain)
    u = WaveState(p)
    u.eta[1] = T(j-2)/128
    u.psi[1] = T(j+1)/256
    u.eta[2] = complex(T(4-j),T(2j-1))/128
    u.psi[2] = complex(T(2-j),T(-3+j))/64
    i = ndims(u.eta) == 1 ? CartesianIndex(3) : CartesianIndex(2,2)
    u.eta[i] = complex(T(-j),T(j+1))/256
    u.psi[i] = complex(T(j),T(4-j))/128
    u
end

# Advance the primal and tangent in the interaction representation.
# Compute the exponential directly including the zero-frequency shear.
function expwave(p,u,h)
    y = similar(u)
    for i in eachindex(u.eta)
        d = p.base.flat[i]
        ω = sqrt(p.gravity*d)
        c = cos(ω*h)
        s = iszero(ω) ? h : sin(ω*h)/ω
        y.eta[i] = c*u.eta[i]+s*d*u.psi[i]
        y.psi[i] = c*u.psi[i]-s*p.gravity*u.eta[i]
    end
    y
end

function forward_pair(p,u,v,h,method)
    function evaluate(x,y,c)
        if method isa W.ClassicalRK4
            return residual(p,x),jacobian_action(p,x,y)
        end
        a,b = expwave(p,x,c),expwave(p,y,c)
        f,g = residual(p,a),jacobian_action(p,a,b)
        for (r,z) in ((f,a),(g,b))
            @. r.eta -= p.base.flat*z.psi
            @. r.psi += p.gravity*z.eta
        end
        expwave(p,f,-c),expwave(p,g,-c)
    end
    k1,l1 = evaluate(u,v,zero(h))
    k2,l2 = evaluate(shift(u,k1,h/2),shift(v,l1,h/2),h/2)
    k3,l3 = evaluate(shift(u,k2,h/2),shift(v,l2,h/2),h/2)
    k4,l4 = evaluate(shift(u,k3,h),shift(v,l3,h),h)
    function combine(x,a,b,c,d)
        z = shift(shift(shift(shift(x,a,h/6),b,h/3),c,h/3),d,h/6)
        method isa W.ClassicalRK4 ? z : expwave(p,z,h)
    end
    combine(u,k1,k2,k3,k4),combine(v,l1,l2,l3,l4)
end

function wide_difference(dims,tr,depth,method)
    setprecision(BigFloat,512) do
        p = model(BigFloat,dims,3,tr,depth)
        u,v,w = ntuple(j -> train(p,j),3)
        function objective(δ)
            x = shift(u,v,δ)
            evolve!(x,p,10//64;method,step=1//64)
            pair(p,w,x)
        end
        δ = BigFloat(2)^(-90)
        (8*(objective(δ)-objective(-δ))-objective(2δ)+objective(-2δ))/(12δ)
    end
end

function trajectory_test(T,dims,tr,depth,method,reference)
    p = model(T,dims,3,tr,depth)
    u,v,w = ntuple(j -> train(p,j),3)
    before = copy.((u,v,w))
    h = one(T)/64
    plan = B.CheckpointingPlan(10,3)
    r = trajectory_adjoint(p,u,10h,w;step=h,method,checkpoints=3)
    full = trajectory_adjoint(p,u,10h,w;step=h,method)
    @test (r.forward_steps,r.checkpoints_used,r.recomputations) == (10,3,6)
    @test r.forward_steps-1+r.recomputations == plan.forward_steps
    @test (full.checkpoints_used,full.recomputations) == (9,0)
    @test same(r.final_state,full.final_state)
    @test same(r.gradient,full.gradient)
    @test all(same.(before,(u,v,w)))
    x,y = copy(u),copy(v)
    for j in 1:10
        x,y = forward_pair(p,x,y,h,method)
    end
    @test gap(x,r.final_state) < limit(T)
    endpoint = copy(u)
    evolve!(endpoint,p,10h;step=h,method)
    @test gap(endpoint,r.final_state) < limit(T)
    lhs,rhs = pair(p,w,y),pair(p,r.gradient,v)
    defect = abs(lhs-rhs)
    fd = abs(rhs-T(reference))
    @test defect < limit(T)
    @test fd < limit(T)
    defect,fd
end

@testset "Discrete step transpose, binomial replay and centred differences" begin
    for (dims,tr,h,method) in (((7,),West(),1.5,W.LawsonRK4()),
                               ((3,3),DommermuthYue(),Inf,W.LawsonRK4()),
                               ((7,),DommermuthYue(),1.5,W.ClassicalRK4()))
        reference = wide_difference(dims,tr,h,method)
        for T in precisions
            a,b = trajectory_test(T,dims,tr,h,method,reference)
            @info "Ten-step derivative" dims method precision=T tangent=Float64(a) difference=Float64(b)
        end
    end
    p = model(Float64,(7,),3,West(),Inf)
    u,w = train(p,1),train(p,3)
    exact = copy(u)
    for _ in 1:7
        step!(exact,p,-1/7)
    end
    a = trajectory_adjoint(p,u,-1,w;step=0.15,checkpoints=B.CheckpointingPlan(7,1))
    @test same(a.final_state,exact)
    @test (a.forward_steps,a.recomputations,a.checkpoints_used) == (7,15,1)
    r = trajectory_adjoint(p,u,0,w;step=1)
    @test same(r.gradient,w) && same(r.final_state,u)
    @test (r.forward_steps,r.recomputations,r.checkpoints_used) == (0,0,0)
    r = trajectory_adjoint(p,u,0.01,w;step=1,checkpoints=0)
    @test r.forward_steps == 1 && iszero(r.checkpoints_used)
    p = model(Float64,(7,),1,West(),Inf)
    w = WaveState(p)
    w.psi[1] = 1
    a = trajectory_adjoint(p,WaveState(p),0.3,w;step=0.1,checkpoints=1)
    @test a.forward_steps == 3
    @test a.gradient.eta[1] ≈ -0.3*p.gravity
    @test a.gradient.psi[1] == 1
end

function airy_test(T,D,depth)
    dims = ntuple(_ -> 7,D)
    d = PeriodicDomain(dims,ntuple(_ -> 2T(pi),D);T)
    p = HOSProblem(d;gravity=2,density=1000,depth,order=1)
    kx,ky = one(T),D == 1 ? zero(T) : T(2)
    k = hypot(kx,ky)
    ω = sqrt(p.gravity*k*tanh(k*p.depth))
    A = one(T)/32
    I = D == 1 ? CartesianIndex(2) : CartesianIndex(2,3)
    u = WaveState(p)
    u.eta[I] = A/2
    u.psi[I] = -im*(p.gravity*A/(2ω))
    x,y = one(T)/5,D == 1 ? zero(T) : one(T)/7
    z = -one(T)/2
    normal = D == 1 ? (3,4) : (1,2,2)
    at(a,b,c) = D == 1 ? extract_offshore_boundary(p,u,a,c;t=2,normal) :
        extract_offshore_boundary(p,u,a,b,c;t=2,normal)
    s = at(x,y,z)
    θ = kx*x+ky*y
    c = isinf(depth) ? exp(k*z) : cosh(k*(z+p.depth))/cosh(k*p.depth)
    r = isinf(depth) ? k*c : k*sinh(k*(z+p.depth))/cosh(k*p.depth)
    η,ψ = A*cos(θ),p.gravity*A/ω*sin(θ)
    U,V = (p.gravity*A/ω*c*cos(θ)).*(kx,ky)
    Wz = ψ*r
    flux = D == 1 ? (3U+4Wz)/5 : (U+2V+2Wz)/3
    P = p.density*(p.gravity*η*c-(U^2+V^2+Wz^2)/2)
    found = (only(s.eta_I),only(s.psi_I),only(s.phi_I),only(s.phi_t_I),
             only(s.u_I),only(s.v_I),only(s.w_I),only(s.dphi_I_dn),
             only(s.du_I_dt),only(s.dv_I_dt),only(s.dw_I_dt),only(s.p_I))
    expected = (η,ψ,ψ*c,-p.gravity*η*c,U,V,Wz,flux,
                p.gravity*A*kx*sin(θ)*c,p.gravity*A*ky*sin(θ)*c,-p.gravity*η*r,P)
    @test s isa OffshoreHandoff{T} && s.t == T(2)
    @test all(field -> eltype(field) == T,(s.x,s.y,s.z,s.p_I,s.u_I))
    err = maximum(abs(a-b)/max(one(T),abs(b)) for (a,b) in zip(found,expected))
    @test err < 4limit(T)
    if isfinite(depth)
        wall = at(x,y,T[-depth,z,0])
        @test iszero(first(wall.w_I)) && iszero(first(wall.dw_I_dt))
        @test wall.x == fill(x,3) && wall.y == fill(y,3)
    else
        deep = at(x,y,-T(10)^4)
        @test iszero(only(deep.phi_I)) || abs(only(deep.phi_I)) < eps(T)
    end
    # Exact differences on a separated harmonic give its three second
    # derivatives, avoiding truncation error in the Laplace test.
    δ = one(T)/8
    xx = kx*(only(at(x+δ,y,z).u_I)-only(at(x-δ,y,z).u_I))/(2sin(kx*δ))
    yy = D == 1 ? zero(T) :
        ky*(only(at(x,y+δ,z).v_I)-only(at(x,y-δ,z).v_I))/(2sin(ky*δ))
    zz = k*(only(at(x,y,z+δ).w_I)-only(at(x,y,z-δ).w_I))/(2sinh(k*δ))
    @test abs(xx+yy+zz) < limit(T)
    err
end

@testset "Incident potential, velocity, Eulerian acceleration and pressure" begin
    for T in precisions
        errors = [airy_test(T,D,h) for D in 1:2, h in (1.5,Inf)]
        @info "Largest scaled Airy discrepancy" precision=T defect=Float64(maximum(errors))
    end
    for tr in closures, dims in ((7,),(5,5)), h in (Inf,1.5)
        p = model(Float64,dims,4,tr,h)
        u = train(p,1)
        snapshot = copy(u)
        rate = residual(p,u)
        function sample(s)
            v = shift(u,rate,s)
            y_coords = length(dims) == 2 ? [0.3,0.9] : nothing
            extract_offshore_boundary(p,v,[0.4,1.3],-0.5;y_coords)
        end
        δ = 0.00025
        a,b,c,d,e = sample.((-2δ,-δ,0.0,δ,2δ))
        for (field,speed) in ((:phi_I,:phi_t_I),(:u_I,:du_I_dt),
                              (:v_I,:dv_I_dt),(:w_I,:dw_I_dt))
            f(x) = getproperty(x,field)
            diff = (8*(f(d)-f(b))-f(e)+f(a))/(12δ)
            @test maximum(abs,diff-getproperty(c,speed)) < 2e-11
        end
        @test c.p_I ≈ -p.density*(c.phi_t_I+(c.u_I.^2+c.v_I.^2+c.w_I.^2)/2)
        @test same(u,snapshot)
    end
    p = model(Float64,(8,),1,West(),1e6)
    u = WaveState(p)
    u.psi[end] = 1
    wall = extract_offshore_boundary(p,u,0,[-1e6,-1.0,0.0];normal=(0,-2))
    @test wall.phi_I ≈ [0,exp(-4*2pi/6),1]
    @test wall.dphi_I_dn == -wall.w_I
    @test all(isfinite,wall.p_I)
    # The original grid's Nyquist mode is a cosine away from grid points.
    x = [0.125,0.375]
    z = extract_offshore_boundary(p,u,x,0;normal=[(1,0),(0,1)])
    @test z.phi_I ≈ cos.((4*2pi/6).*x)
    @test z.dphi_I_dn == [z.u_I[1],z.w_I[2]]
    level = WaveState(p)
    level.eta[1] = 0.2
    level.psi[1] = 0.3
    b = extract_offshore_boundary(p,level,0,0.1)
    @test only(b.phi_I) == 0.3 && only(b.p_I) ≈ 500
    # The high mode is representable after continuation despite exp(800).
    q = HOSProblem(PeriodicDomain(7,2pi);order=1,gravity=1)
    l = WaveState(q)
    l.eta[1] = 810
    l.psi[2] = 1e-300
    b = extract_offshore_boundary(q,l,0,800)
    @test isapprox(only(b.phi_I),Float64(2*BigFloat(1e-300)*exp(big"800"));rtol=1e-12)
    @test isfinite(only(b.p_I))
    l.eta[1] = 0
    l.psi[2] = 1e300
    c = extract_offshore_boundary(q,l,0,-800)
    @test isapprox(only(c.phi_I),Float64(2*BigFloat(1e300)*exp(big"-800"));rtol=1e-12)
    @test_throws DomainError extract_offshore_boundary(q,WaveState(q),0,eps())
    # Pointwise synthesis and a grid FFT can round in opposite directions.
    for D in 1:2
        d = PeriodicDomain(ntuple(_ -> 8,D),ntuple(_ -> 2pi,D))
        p = HOSProblem(d;depth=1.5,order=3)
        u = WaveState(p)
        u.eta[2] = 0.01-0.005im
        D == 2 && (u.eta[2,3] = 0.009-0.003im)
        nodes = vec.(surface_nodes(p,u))
        wall = extract_offshore_boundary(p,u,nodes...)
        @test maximum(abs,wall.eta_I-nodes[end]) < 1e-15
        dry = (nodes[1:end-1]...,nodes[end] .+ 1e-12)
        @test_throws DomainError extract_offshore_boundary(p,u,dry...)
    end
end

function split_test(T,dims,tr,h)
    p = model(T,dims,3,tr,h)
    u,s = train(p,1),train(p,2)
    for trace in (:canonical,:total_surface)
        a = nonlinear_wave_decomposition(p,u,WaveState(p);trace)
        @test same(a.rhs_total,a.rhs_incident)
        @test same(a.rhs_scattered,WaveState(p))
        @test same(a.interaction,WaveState(p))
        b = nonlinear_wave_decomposition(p,u,s.eta,s.psi;trace)
        @test same(b.rhs_total,residual(p,b.total))
        @test gap(shift(b.rhs_incident,b.rhs_scattered,one(T)),b.rhs_total) < limit(T)
        @test gap(shift(residual(p,s),b.interaction,one(T)),b.rhs_scattered) < limit(T)
        @test size2(p,b.interaction) > T(1)/10^6
        if trace == :canonical
            @test same(b.total,shift(u,s,one(T)))
            @test same(b.rhs_incident,residual(p,u))
        else
            @test b.total.eta == u.eta+s.eta
            @test b.total.psi != u.psi+s.psi
        end
    end
end

function transferred_derivative(p,u,s)
    a = nonlinear_wave_decomposition(p,u,s;trace=:total_surface)
    i = residual(p,u)
    function trace_at(t)
        j = shift(u,i,t)
        k = shift(s,a.rhs_scattered,t)
        nonlinear_wave_decomposition(p,j,k;trace=:total_surface).total.psi-k.psi
    end
    dt = 0.0001
    diff = (8*(trace_at(dt)-trace_at(-dt))-trace_at(2dt)+trace_at(-2dt))/(12dt)
    maximum(abs,diff-a.rhs_incident.psi)
end

@testset "Nonlinear scattering on the incident and total surfaces" begin
    for T in precisions, tr in closures, dims in ((7,),(3,3)), h in (1.5,Inf)
        split_test(T,dims,tr,h)
    end
    # For an order-two reconstruction the exact transfer on the graph
    # adds η_S G₀ψ_I. Check its value and both time-derivative terms.
    p = HOSProblem(PeriodicDomain(13,2pi);order=2,depth=2,gravity=1)
    u,s = WaveState(p),WaveState(p)
    u.psi[2] = -0.125im
    u.eta[2] = 0.04
    s.eta[1] = 0.13
    s.psi[2] = -0.08im
    a = nonlinear_wave_decomposition(p,u,s;trace=:total_surface)
    i = residual(p,u)
    @test a.total.psi ≈ u.psi+s.psi+0.13*(p.base.flat.*u.psi)
    function flat(z)
        physical!(zeros(13),p,p.base.flat.*z.psi)
    end
    rate = surface_elevation(p,a.rhs_scattered).*flat(u) + 0.13flat(i)
    @test surface_potential(p,a.rhs_incident) ≈ surface_potential(p,i)+rate
    b = nonlinear_wave_decomposition(p,u,surface_elevation(p,s),surface_potential(p,s))
    @test gap(b.total,shift(u,s,1.0)) < 1e-15
    # Verify the entire transferred trace derivative along the split flow,
    # including mixed powers of incident and scattered elevations.
    @test transferred_derivative(p,u,s) < 2e-12
    for tr in closures, dims in ((7,),(4,5)), h in (1.5,Inf)
        q = model(Float64,dims,4,tr,h)
        @test transferred_derivative(q,train(q,1),train(q,2)) < 2e-12
    end
end

@testset "Admissible input, disjoint storage and workspace recovery" begin
    p = model(Float64,(7,),3,West(),1.5)
    u = train(p,1)
    v = train(p,2)
    x = WaveState(model(Float64,(5,),3,West(),1.5))
    y = WaveState(model(Float32,(7,),3,West(),1.5))
    @test_throws DimensionMismatch adjoint_action(p,x,u)
    @test_throws DimensionMismatch trajectory_adjoint(p,u,1,x;step=0.1)
    @test_throws DimensionMismatch extract_offshore_boundary(p,x,0,-1)
    @test_throws DimensionMismatch nonlinear_wave_decomposition(p,u,x)
    linear = model(Float64,(7,),1,West(),1.5)
    huge = WaveState(linear)
    huge.psi[1] = floatmax(Float64)
    @test_throws DomainError adjoint_action(linear,u,huge)
    @test_throws ArgumentError adjoint_action(p,u,y)
    @test_throws ArgumentError adjoint_action!(y,p,u,v)
    @test_throws ArgumentError adjoint_action!(v,p,u,v)
    @test_throws ArgumentError adjoint_action!(u,p,u,v)
    @test_throws ArgumentError adjoint_action!(WaveState(v.psi,copy(u.psi)),p,u,v)
    @test_throws ArgumentError trajectory_adjoint(p,u,1,v;step=0.1,method=W.ETDRK4())
    @test_throws ArgumentError trajectory_adjoint(p,u,1,v;step=0.1,
                                                 checkpoints=B.CheckpointingPlan(3,1))
    for invalid in (0,-2,true,1.5,Inf,NaN)
        @test_throws ArgumentError trajectory_adjoint(p,u,1,v;step=0.1,checkpoints=invalid)
    end
    for dt in (0,-0.1,NaN,-Inf,Inf,true)
        @test_throws ArgumentError trajectory_adjoint(p,u,1,v;step=dt)
    end
    for bad in (NaN,-Inf,Inf,true,false)
        @test_throws ArgumentError trajectory_adjoint(p,u,bad,v;step=0.1)
        @test_throws ArgumentError extract_offshore_boundary(p,u,bad,-1)
        @test_throws ArgumentError extract_offshore_boundary(p,u,0,bad)
        @test_throws ArgumentError extract_offshore_boundary(p,u,0,-1;t=bad)
        @test_throws ArgumentError extract_offshore_boundary(p,u,0,-1;normal=(bad,0))
        @test_throws ArgumentError nonlinear_wave_decomposition(p,u,fill(bad,7),zeros(7))
    end
    for value in (NaN,Inf,-Inf,im)
        a = copy(u)
        a.psi[1] = value
        @test_throws ArgumentError adjoint_action(p,a,v)
        @test_throws ArgumentError trajectory_adjoint(p,u,1,a;step=0.1)
        @test_throws ArgumentError extract_offshore_boundary(p,a,0,-1)
        @test_throws ArgumentError nonlinear_wave_decomposition(p,u,a)
    end
    @test_throws ArgumentError extract_offshore_boundary(p,u,0,-1;normal=(0,0))
    @test_throws ArgumentError extract_offshore_boundary(p,u,0,-1;y_coords=0)
    @test_throws DimensionMismatch extract_offshore_boundary(p,u,[1,2],[-1])
    @test_throws DimensionMismatch extract_offshore_boundary(p,u,0,-1;normal=(1,0,0))
    @test_throws DomainError extract_offshore_boundary(p,u,0,-2)
    @test_throws DomainError extract_offshore_boundary(p,u,0,0.5)
    @test_throws ArgumentError nonlinear_wave_decomposition(p,u,v;trace=:missing)
    @test_throws DimensionMismatch nonlinear_wave_decomposition(p,u,zeros(4),zeros(4))
    @test isfinite(only(extract_offshore_boundary(p,u,0,-1).p_I))
    # Audit B: subnormal/floatmax normals, half-square Bernoulli pressure, and linear West scattered accuracy.
    p1 = HOSProblem(PeriodicDomain(7,2pi); order=1, gravity=1, density=1)
    u1 = WaveState(p1); u1.psi[2] = -0.5im
    e_tiny = nextfloat(0.0)
    b_tiny = extract_offshore_boundary(p1,u1,0,0;normal=(e_tiny,e_tiny))
    @test isapprox(b_tiny.normal[1][1], inv(sqrt(2)); rtol=1e-14)
    @test isapprox(b_tiny.dphi_I_dn[1], inv(sqrt(2)); rtol=1e-14)
    b_max = extract_offshore_boundary(p1,u1,0,0;normal=(floatmax(Float64),floatmax(Float64)))
    @test isapprox(b_max.normal[1][1], inv(sqrt(2)); rtol=1e-14)
    u_fast = WaveState(p1); u_fast.psi[2] = -0.75e154im
    b_fast = extract_offshore_boundary(p1,u_fast,0,0)
    @test isapprox(b_fast.p_I[1], -1.125e308; rtol=1e-14)
    u_lin = WaveState(p1); u_lin.psi[2] = 0.5
    s_lin = WaveState(p1); s_lin.psi[2] = 2.0^(-55)
    f_lin = nonlinear_wave_decomposition(p1,u_lin,s_lin)
    @test f_lin.rhs_scattered.eta[2] == 2.0^(-55)
    @test iszero(f_lin.interaction.eta) && iszero(f_lin.interaction.psi)
end

end
