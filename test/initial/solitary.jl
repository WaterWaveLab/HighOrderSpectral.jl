# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Solitary speed, physical profile and exponential overlap" begin
    # Clamond and Dutykh (2013), Table 1. The published independent input is F.
    a, F = .68196566738691572, 1.274236297977903
    p = HOSProblem(PeriodicDomain(1025,64.);depth=1,gravity=1,order=1)
    w = solitary_wave(p;amplitude=a)
    @test abs(w.isolated_speed-F) < 1e-12
    @test abs(elevation(p,w.state,32)-a) < 3e-11
    # The solid curve of Figure 2(a), read using its physical axis ticks.
    # The stroke has full vertical width 0.0042 in elevation/depth.
    for (x,eta) in zip((.5,1,2,3,4,5),(.5720,.4012,.1680,.0641,.0233,.0083))
        @test abs(elevation(p,w.state,32+x)-eta) < .0025
    end
    @test w.return_current < 0
    @test w.speed ≈ w.isolated_speed+w.return_current
    @test tan(w.decay_rate)/w.decay_rate ≈ w.isolated_speed^2

    tails = map((32.,48.,64.)) do L
        p = HOSProblem(PeriodicDomain(193,L);depth=1,gravity=1,order=1)
        w = solitary_wave(p;amplitude=.12)
        actual = elevation(p,w.state,0)
        @test abs(actual-w.tail_estimate) < .025actual
        (; actual, decay=w.decay_rate)
    end
    @test abs(2log(tails[1].actual/tails[3].actual)/32-tails[3].decay) < .002
    @test_throws ArgumentError solitary_wave(HOSProblem(PeriodicDomain(32,64.));amplitude=.1)
    @test_throws ArgumentError solitary_wave(p;amplitude=0)
    @test_throws ErrorException solitary_wave(p;amplitude=a,nodes=128)
end

@testset "Solitary-wave units and transverse symmetry" begin
    T = Double64
    h, g = T(3)/2, T(7)
    p = HOSProblem(PeriodicDomain(47,T(48));depth=1,gravity=1,order=1)
    wide = HOSProblem(PeriodicDomain((47,4),(48h,T(6)));depth=h,gravity=g,order=1)
    a = T(3)/25
    u = solitary_wave(p;amplitude=a,center=0)
    v = solitary_wave(wide;amplitude=h*a,center=0)
    unit = sqrt(g*h)
    @test abs(v.speed/unit-u.speed) < 32eps(T)
    @test abs(h*v.decay_rate-u.decay_rate) < 32eps(T)
    @test v.tail_estimate/h ≈ u.tail_estimate
    @test maximum(abs,v.state.eta[:,1]/h-u.state.eta) < 64eps(T)*a
    @test maximum(abs,v.state.psi[:,1]/(unit*h)-u.state.psi) < 64eps(T)*a
    @test all(iszero,v.state.eta[:,2:end]) && all(iszero,v.state.psi[:,2:end])
end

@testset "Solitary wave over ten transits" begin
    errors = map((4,6)) do order
        p = HOSProblem(PeriodicDomain(97,64.);depth=1,gravity=1,order)
        w = solitary_wave(p;amplitude=.12)
        u = deepcopy(w.state)
        transit = 64/w.speed
        r = evolve!(u,p,10transit;method=LawsonRK4(),step=.18,saveat=(transit/3,))
        sample = translation_errors(p,w.state,only(r.samples),w.speed,transit/3)
        @test max(sample...) < 4e-5
        translation_errors(p,w.state,u,w.speed,10transit)
    end
    @test max(errors[2]...) < 1e-6
    @test max(errors[2]...) < max(errors[1]...)/30
    @info "Solitary relative spectral translation errors after ten box transits" errors
end
