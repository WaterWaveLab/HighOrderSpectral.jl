# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Physical projection of conformal Stokes waves" begin
    for T in (Float64,Double64), (h, steepness) in ((2//5,1//40),(1,1//10),(Inf,1//5))
        a, depth = T(steepness), T(h)
        L, mode, g = 7T(pi), 2, T(7)/3
        p = HOSProblem(PeriodicDomain((49,5),(L,T(4));T);depth,gravity=g,order=2)
        k = 2T(pi)*mode/L
        center = L/13
        w = stokes_wave(p;steepness=a,mode,center)
        nodes = T == Double64 ? 1024 : 256
        ref = References.stokes_wave(k*depth,a;nodes)
        band = projected_stokes(ref,12;quadrature=2nodes)
        speed_unit = sqrt(g/k)
        @test w.speed isa T
        @test abs(w.speed/speed_unit-ref.speed) < 100eps(T)
        @test abs(w.bernoulli*k/g-ref.bernoulli) < 150eps(T)
        for (u,v,scale) in ((w.state.eta,band.eta,one(T)/k),(w.state.psi,band.psi,speed_unit/k))
            expected = zeros(Complex{T},size(u))
            for m in 1:12
                expected[1+mode*m,1] = scale*v[1+m]*cis(-m*k*center)
            end
            @test maximum(abs,u-expected) <= 100eps(T)*maximum(abs,expected)
        end
    end
    setprecision(BigFloat,144) do
        p = HOSProblem(PeriodicDomain(21,2big(pi));depth=2,gravity=1,order=1)
        e = big(1)/20
        w = stokes_wave(p;steepness=e,nodes=128)
        ref = References.stokes_wave(big(2.0),e;nodes=128)
        @test abs(w.speed-ref.speed) <= 128eps(BigFloat)
        @test maximum(abs,w.state.eta-projected_stokes(ref,10;quadrature=256).eta) <= 128eps(BigFloat)*e
    end
    p = HOSProblem(PeriodicDomain(8,2pi);depth=1,gravity=1)
    center = pi/9
    w = stokes_wave(p;steepness=.08,center)
    ref = References.stokes_wave(1.,.08)
    continuous = projected_stokes(ref,4;quadrature=256)
    @test abs(w.state.eta[end]-2real(continuous.eta[end]*cis(-4center))) < 1e-15
    @test abs(w.state.psi[end]-2real(continuous.psi[end]*cis(-4center))) < 1e-15
    flat = stokes_wave(p;steepness=0)
    @test flat.speed ≈ sqrt(tanh(1))
    @test all(iszero,flat.state.eta) && all(iszero,flat.state.psi)
    @test_throws ArgumentError stokes_wave(p;steepness=-.01)
    @test_throws ArgumentError stokes_wave(p;steepness=.01,mode=5)
    @test_throws ArgumentError stokes_wave(p;steepness=0,center=Inf)
    @test_throws ArgumentError stokes_wave(p;steepness=.1,quadrature=-1)
    @test_throws ErrorException stokes_wave(p;steepness=.1,maxiter=1)
end

@testset "Independent Stokes tables and fifth-order expansion" begin
    lines = readlines(joinpath(@__DIR__,"..","data","ssgw_values.csv"))[3:end]
    rows = [parse.(Float64,split(line,',')) for line in lines]
    for (h,e) in ((.4,.025),(1.,.1),(Inf,.1),(Inf,.4),(Inf,.43))
        p = HOSProblem(PeriodicDomain(e >= .4 ? 1025 : 257,2pi);depth=h,gravity=1,order=1)
        w = stokes_wave(p;steepness=e)
        points = filter(row -> (row[1],row[2]) == (h,e), rows)
        @test length(points) == 3
        for vals in points
            @test abs(w.speed-vals[4]) < 2e-12
            @test abs(elevation(p,w.state,vals[10])-vals[11]) < 2e-12
        end
    end
    for h in (1.,Inf)
        p = HOSProblem(PeriodicDomain(33,2pi);depth=h,gravity=1)
        errors = map((.04,.02)) do e
            w = stokes_wave(p;steepness=e)
            x = .53
            (abs(w.speed-References.fenton_speed(h,e)),
             abs(elevation(p,w.state,x)-References.fenton_surface(h,e,x)))
        end
        @test all(errors[2][j] < errors[1][j]/35 for j in 1:2)
    end
end

@testset "Translation of the Stokes state under HOS evolution" begin
    errors = map((4,6)) do order
        p = HOSProblem(PeriodicDomain(41,2pi);depth=1.5,gravity=1,order)
        w = stokes_wave(p;steepness=.09)
        u = deepcopy(w.state)
        t = 2.3*2pi/w.speed
        evolve!(u,p,t;rtol=1e-11,atol=1e-14)
        translation_errors(p,w.state,u,w.speed,t)
    end
    @test max(errors[2]...) < 3e-6
    @test max(errors[2]...) < max(errors[1]...)/12
    @info "Stokes relative spectral translation errors over 2.3 periods" errors
end
