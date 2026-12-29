# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

if !isdefined(@__MODULE__,:References)
    include(joinpath(@__DIR__,"references","References.jl"))
end

module ReferenceSelfTests
using Test
using LinearAlgebra
using ..References

function linear_checks(::Type{T}) where T
    ε = eps(one(T))
    a, g = T(1)/17, T(7)/5
    for k in ((2,), (2,-3)), depth in (T(1)/2,T(Inf))
        x = ntuple(j -> T(j)/7,length(k))
        κ = sqrt(T(sum(abs2,k)))
        ω = sqrt(g*κ*tanh(κ*depth))
        t = T(3)/8
        f(q,t; standing=false) = linear_wave(q,x,t;amplitude=a,depth,g,standing)
        p = f(k,t)
        s = f(k,t;standing=true)
        r = f(map(-,k),t)
        @test p.omega isa T
        @test abs(p.omega-ω) <= 4ε*ω
        for key in (:eta,:eta_t,:psi,:w)
            @test abs(getproperty(s,key)-(getproperty(p,key)+getproperty(r,key))/2) <= 8ε
        end
        @test maximum(abs,s.u .- (p.u .+ r.u)./2) <= 8ε
        # Both linear boundary conditions hold at the still-water level.
        θ = sum(k .* x)-ω*t
        at_zero = f(k,t)
        @test abs(at_zero.w-a*ω*sin(θ)) <= 8ε
        @test abs(-a*g*cos(θ)+g*at_zero.eta) <= 8ε
        R = linear_invariants(k;amplitude=a,depth,g)
        @test R.mass == 0 && R.energy == g*a^2/2
        @test maximum(abs,R.momentum .- (g*a^2/(2ω)).*k) <= 8ε
        S = linear_invariants(k;amplitude=a,depth,g,standing=true)
        @test S.energy == R.energy/2 && all(iszero,S.momentum)
        if isfinite(depth)
            @test abs(s.eta_t-s.w) <= 8ε
        end
    end
    f = linear_wave((1000,),(T(0),),T(0);amplitude=a,depth=T(2))
    @test isfinite(only(f.u)) && only(f.u)>0
end

function manufactured_checks(::Type{T}, q::NTuple{D,Int}) where {T,D}
    ε = eps(one(T))
    graph = CosineGraph(T(1)/25,T(1)/6,q,T(1)/7)
    modes = [HarmonicMode(q,T(2)/3,-T(1)/5),
             HarmonicMode(2 .* q,T(1)/7,T(1)/4),
             HarmonicMode(ntuple(j->j,D),-T(1)/6,T(1)/9),
             HarmonicMode(ntuple(j->0,D),T(3)/10,zero(T))]
    for h in (T(4)/5,T(Inf))
        exact = manufactured_invariants(modes,graph,h)
        V = K = mass = flux = zero(T)
        P = ntuple(_->zero(T),D)
        n = 48
        points = ntuple(_->0:n-1,D)
        for indices in Iterators.product(points...)
            x = ntuple(j->2T(pi)*indices[j]/n,D)
            η, slope = graph_surface(graph,x)
            f = surface_trace(modes,x,η,slope,h)
            mass += η
            V += η^2/2
            K += f.psi*f.flux/2
            P = P .- f.psi .* slope
            flux += f.flux
        end
        npts = n^D
        # Trapezoidal sums on the cosine graph resolve the Bessel tail beyond
        # precision here. The summation length bounds accumulated rounding.
        tol = 6npts*ε
        @test abs(mass/npts-exact.mass) <= tol
        @test abs(flux/npts) <= tol
        @test abs(V/npts-exact.potential) <= tol
        @test abs(K/npts-exact.kinetic) <= tol && K>0
        @test maximum(abs,P./npts .- exact.momentum) <= tol
        @test abs(exact.energy-(K+V)/npts) <= tol

        # Differentiate the potential trace along the graph.
        x = ntuple(_->zero(T),D)
        η, slope = graph_surface(graph,x)
        trace = surface_trace(modes,x,η,slope,h)
        dens = invariant_densities(trace,slope)
        @test dens.mass == η && dens.energy == (η^2+trace.psi*trace.flux)/2
        @test dens.momentum == -trace.psi .* slope
        d = cbrt(ε)
        ψ(x) = surface_trace(modes,x,graph_surface(graph,x)...,h).psi
        @test abs(trace.flux+sum(trace.gradpsi .* slope) - trace.w*(1+sum(abs2,slope))) < 32ε
        for j in 1:D
            shift = ntuple(i->i==j ? d : zero(T),D)
            @test abs((ψ(x .+ shift)-ψ(x .- shift))/(2d)-trace.gradpsi[j]) < 24d^2
        end
        if isfinite(h)
            @test isapprox(References.surface_factors(one(T),η,h)[1],cosh(h+η)/cosh(h);rtol=4ε)
        end
    end
    # A flat bed and level surface give the diagonal kinetic quadratic form.
    flat = CosineGraph(zero(T),zero(T),q)
    flatmode = first(modes)
    κ = sqrt(T(sum(abs2,q)))
    expected = κ*tanh(κ)*(flatmode.cosine^2+flatmode.sine^2)/4
    I = manufactured_invariants([flatmode],flat,one(T))
    @test abs(I.kinetic-expected) <= 8ε
    @test all(iszero,I.momentum)
end

function stokes_checks(::Type{T}) where T
    ε = eps(one(T))
    for h in (T(1),T(Inf))
        w = stokes_wave(h,T(1)/20;nodes=256)
        @test w.speed isa T
        @test w.residual <= 128*16ε
        I = stokes_invariants(w)
        mass = flux = V = K = P = zero(T)
        for j in 0:127
            p = conformal_surface(w,2T(pi)*j/128)
            normal = p.w*p.xa - p.u*p.za
            @test abs(normal+w.speed*p.za) <= 12ε
            mass += p.z*p.xa
            flux += normal
            V += p.z^2*p.xa/2
            K += p.phi*normal/2
            P -= p.phi*p.za
        end
        @test maximum(abs,(mass/128,flux/128,V/128-I.potential,K/128-I.kinetic,
                           P/128-I.momentum,(V+K)/128-I.energy)) <= 128ε
        for α in (T(1)/7,T(2),T(4),T(3)/7,T(7)/3,T(5))
            p = conformal_surface(w,α)
            f = stokes_surface(w,p.x)
            @test maximum(abs,(p.u-f.u,p.w-f.w,p.phi-f.psi)) <= 24ε
            for x in (p.x,p.x+2T(pi))
                s = stokes_surface(w,x)
                @test abs(s.flux+w.speed*s.slope) <= 12ε
            end
        end
        crest = stokes_surface(w,zero(T))
        trough = stokes_surface(w,T(pi))
        @test abs(crest.eta-trough.eta-2w.steepness) <= 12ε
        @test crest.eta>0 && crest.u>0
        @test abs(crest.w) <= 12ε && abs(trough.w) <= 12ε
        if isfinite(h)
            @test trough.u < 0
        end
        flat = stokes_wave(h,zero(T))
        @test flat.speed == sqrt(tanh(h)) && stokes_surface(flat,T(1)).u==0
    end
end

# Fit a sine series to the Dirichlet trace, then test the resulting
# velocities at independent points on the same free surface.
function surface_collocation(h)
    T = BigFloat
    w = stokes_wave(h,T(1)/10;nodes=256)
    target = T[1//8,1//3,7//9,3,pi/2,3//7]
    errs = T[]
    for n in (16,32,48)
        x = [T(pi)*j/(n+1) for j in 1:n]
        surface = stokes_surface.(Ref(w),x)
        matrix = [sin(m*x[j])*References.surface_factors(T(m),surface[j].eta,h)[1]
                  for j in 1:n, m in 1:n]
        b = matrix \ getproperty.(surface,:psi)
        modes = [HarmonicMode((j,),zero(T),b[j]) for j in 1:n]
        err = zero(T)
        for xi in target
            f = stokes_surface(w,xi)
            a = surface_trace(modes,(xi,),f.eta,(f.slope,),h)
            err = max(err,abs(only(a.u)-f.u),abs(a.w-f.w))
        end
        push!(errs,err)
    end
    return errs
end

function fenton_checks()
    # Fifth order leaves a sixth-order absolute error. The factor-of-two
    # bracket allows the higher terms in the observed sixth-order coefficient.
    # In very shallow water sech(2h) rounds to one in binary64; the finite
    # coefficient combinations can still be evaluated in the Stokes regime.
    @test fenton_speed(1e-9,1e-30) ≈ Float64(fenton_speed(big"1e-9",big"1e-30")) rtol=8eps()
    @test fenton_surface(1e-9,1e-30,.27) ≈ Float64(fenton_surface(big"1e-9",big"1e-30",big".27")) rtol=8eps()
    for h in (1.25,Inf)
        errors = [Float64[] for _ in 1:4]
        for e in (.04,.02,.01)
            w = stokes_wave(h,e;nodes=128)
            push!(errors[1],abs(w.speed-fenton_speed(h,e)))
            xs = range(0,pi;length=17)
            push!(errors[2],maximum(abs(stokes_surface(w,x).eta-fenton_surface(h,e,x)) for x in xs))
            if isinf(h)
                vel = [stokes_surface(w,x) for x in xs]
                ref = [fenton_deep(e,x) for x in xs]
                push!(errors[3],maximum(abs(f.u-a.u) for (f,a) in zip(vel,ref)))
                push!(errors[4],maximum(abs(f.w-a.w) for (f,a) in zip(vel,ref)))
                @test maximum(abs(fenton_deep(e,x).eta-fenton_surface(h,e,x)) for x in xs) <= 4eps(e)
            end
        end
        for v in filter(!isempty,errors)
            @test all(r -> 32 < r < 128,v[1:2]./v[2:3])
        end
    end
end

function table_rows(name)
    lines = readlines(joinpath(@__DIR__,"data",name))
    return [parse.(Float64,split(s,',')) for s in lines[3:end]]
end

function numerical_tables()
    waves = Dict()
    for (h,e,n,c,crest,trough,P,V,K,x,y,u,vertical) in table_rows("ssgw_values.csv")
        w = get!(waves,(h,e)) do
            nodes = e <= .1 ? 256 : 2Int(n)
            stokes_wave(h,e;nodes)
        end
        I = stokes_invariants(w)
        s = stokes_surface(w,x)
        # SSGW's iteration stops at 1e-14. Differentiation of the resolved
        # spectrum and the inverse map magnify that uncertainty near a steep crest.
        scalartol = 32e-14
        velocitytol = 32e-14 + 4w.residual/max(c-u,.05)
        @test maximum(abs,(c-w.speed,crest-stokes_surface(w,0).eta,
                           trough+stokes_surface(w,pi).eta,P-I.momentum,V-I.potential,
                           K-I.kinetic,y-s.eta)) <= scalartol
        @test maximum(abs,(u-s.u,vertical-s.w)) <= velocitytol
    end
    relative = Float64[]
    for (h,e,μ,n,coarse,fine,rate,frequency,δ,independent,asymptotic) in table_rows("benjamin_feir.csv")
        w = stokes_wave(h,e;nodes=Int(n))
        λ = hill_growth(w,μ;cutoff=Int(coarse))
        # The tabulated Cauchy difference covers the lower cutoff. Rounding
        # a nonsymmetric eigensolve costs a few ulps of the largest frequency.
        tol = 2δ+32eps(Float64)*fine
        @test abs(complex(λ.growth-rate,λ.frequency-frequency)) <= tol
        @test independent < tol
        if isinf(h)
            @test benjamin_feir(e,μ) ≈ asymptotic rtol=8eps(Float64)
            e <= .02 && push!(relative,abs(rate/asymptotic-1))
        end
    end
    @test all(r -> 1.8 < r < 2.2, relative[2:end]./relative[1:end-1])
    w = stokes_wave(Inf,.1)
    μ = .18
    mode = hill_growth(w,μ;with_mode=true)
    mirror = hill_growth(w,-μ;with_mode=true)
    x = .47
    f = hill_perturbation(w,mode,x)
    shifted = hill_perturbation(w,mode,x+2pi)
    negative = hill_perturbation(w,mirror,x)
    for key in (:eta,:psi)
        @test abs(getproperty(shifted,key)-cis(2pi*μ)*getproperty(f,key)) < 40eps(Float64)
        @test abs(getproperty(negative,key)-conj(getproperty(f,key))) < 40eps(Float64)
    end
    @test mirror.frequency == -mode.frequency && mirror.growth == mode.growth
    @test benjamin_feir(.1,.2) ≈ .005
    @test benjamin_feir(.1,.3) == benjamin_feir(.1,0.) == 0
    # The four carrier branches at zero height follow flat-layer dispersion exactly.
    w0 = stokes_wave(2.,0.;nodes=64)
    mu = .17
    matrix = References.hill_matrix(w0,mu,4,64)
    exact = sort([w0.speed*k+s*sqrt(abs(k)*tanh(abs(k)*w0.depth))
                  for k in (-4:4) .+ mu for s in (-1,1)])
    @test maximum(abs,sort(real.(eigvals(matrix))).-exact) <= 48eps(Float64)
    # McLean1982, Table 2, p. 323: H/L and p were rounded to 0.001 and 0.01.
    # The two height endpoints bracket the printed longitudinal maximum at p=0.18.
    rates = [hill_growth(stokes_wave(Inf,pi*h),.18).growth for h in (.0315,.0325)]
    @test rates[1] < .00409 < rates[2]
end

@testset "Independent water-wave references" begin
    setprecision(BigFloat,128) do
        for T in (Float64,BigFloat)
            @testset "Linear theory and invariants $T" begin
                linear_checks(T)
            end
            @testset "Manufactured fields and integral identities $T" begin
                manufactured_checks(T,(1,))
                manufactured_checks(T,(1,-1))
            end
            @testset "Conformal wave and surface velocities $T" begin
                stokes_checks(T)
            end
        end
        @testset "Independent surface collocation" begin
            for h in (BigFloat(1),BigFloat(Inf))
                e = surface_collocation(h)
                @test e[2] < e[1]/100
                @test e[3] < 64eps(Float64)
            end
        end
        @testset "High-precision sideband eigenpair" begin
            w = stokes_wave(BigFloat(Inf),BigFloat(1)/25;nodes=128)
            μ = BigFloat(2)/25
            b = hill_growth(w,μ;cutoff=10)
            @test b.growth isa BigFloat && b.growth>0
            @test b.residual <= 16eps(BigFloat)
            a = hill_growth(stokes_wave(Inf,.04),.08;cutoff=10)
            @test abs(b.growth-a.growth) < 32eps(Float64)
        end
    end
    @testset "Fifth-order Stokes expansion" begin
        fenton_checks()
    end
    @testset "Independent numerical tables" begin
        numerical_tables()
    end
    @test HarmonicMode((1,),big"0.1",0).sine isa BigFloat
    @test CosineGraph(0,big"0.1",(1,),0).mean isa BigFloat
    @test linear_wave((3,),(0f0,),0f0;amplitude=.1f0,depth=1f0).omega isa Float32
    a = stokes_wave(Inf,.1)
    b = stokes_wave(Inf,.1;nodes=256,initial=a)
    @test abs(a.speed-b.speed) <= 64eps(Float64)
    @test_throws ErrorException stokes_wave(Inf,.2;maxiter=1)
    @test_throws ErrorException stokes_wave(Inf,.4;nodes=16)
end
end
