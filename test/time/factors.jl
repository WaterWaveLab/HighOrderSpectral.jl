# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

factor_choices(m) = (ModifiedLawson(m,0),ModifiedLawson(m,1),ModifiedLawson(m,2),
                     GeneralizedLawson(m,1),GeneralizedLawson(m,2),MeanGauge(m))

@testset "Polynomial moments, signed divided differences and Hermite derivatives" begin
    @test_throws ArgumentError ModifiedLawson(ClassicalRK4(),1)
    @test_throws ArgumentError ModifiedLawson(LawsonRK4(),3)
    @test_throws ArgumentError GeneralizedLawson(LawsonRK4(),0)
    @test_throws ArgumentError MeanGauge(ETDRK4())
    for q in 0:2, h in (-.25,.25), x in (0.,1e-12,0.999,1.,1.001,3.,10.)
        ω = x/abs(h)
        blocks = W.pair_block(1.,h,0.,ω^2,-1.,0.)
        for j in 1:q+1
            expected = phi(j,im*ω*h)
            @test abs(blocks[j+1].a-real(expected)) < 8eps()
            @test abs(-blocks[j+1].c-h*real(phi(j+1,im*ω*h))) < 8eps()
        end
    end
    p = HOSProblem(PeriodicDomain(5,2pi);order=2,gravity=1)
    for (h,j) in ((1.,1.),(.5,1.),(-.5,-.25))
        k = TimeStepper(p,GeneralizedLawson(LawsonRK4(),2)).kernel.polynomial
        value,slope,curvature = k.coefficients
        k.step,k.older_step = h,j
        polynomial(x) = 3+2x-4x^2
        for (u,t) in ((value,0.),(k.previous,-h),(k.older,-h-j))
            fill!(u.eta,polynomial(t))
            fill!(u.psi,im*polynomial(t))
        end
        @test W.divided_slopes!(k)==2
        @test all(==(2),slope.eta) && all(==(2im),slope.psi)
        @test all(==(-8),curvature.eta) && all(==(-8im),curvature.psi)

        # The interaction derivative is (x²,2x) at signed distance x from
        # the right endpoint. Thus N' = (0,2), N'' = (2+4d,0).
        s = TimeStepper(p,ModifiedLawson(LawsonRK4(),2))
        k = s.kernel.polynomial
        value,slope,curvature = k.coefficients
        for field in (value,k.previous,k.older)
            fill!(field.eta,0)
            fill!(field.psi,0)
        end
        k.step = h
        k.previous.eta[2],k.previous.psi[2] = h*h,-2h
        k.older.eta[2],k.older.psi[2] = h*h/3,-h
        # The previous force is stored in the original, unrotated frame.
        linear = HOSProblem(p.domain;order=1,gravity=1)
        step!(k.previous,linear,-h)
        @test W.hermite_slopes!(k,s.kernel,s.problem.linear)==2
        @test abs(slope.eta[2]) < 4eps()
        @test slope.psi[2] == 2
        @test curvature.eta[2] ≈ 2+4p.base.flat[2]
        @test abs(curvature.psi[2]) < 4eps()
    end
end

function factor_errors(p,u0,series,method,n; estimate=wave_norm)
    T = eltype(p.domain)
    u = copy_state(u0)
    s = TimeStepper(p,method)
    t = zero(T)
    for i in 1:n
        # Alternating lengths give a nonuniform mesh at every refinement.
        h = T(isodd(i) ? 3 : 5)/(4n)
        measured_step!(u,p,h,s)
        t += last_dt(s)
    end
    wave_error(u,series_value(series,t)),has_error_estimate(method) ? estimate(defect(s)) : zero(T)
end

@testset "Order on a variable mesh and exact linear waves for all one-step Lawson methods" begin
    T = Double64
    p = HOSProblem(PeriodicDomain(5,2T(pi);T);order=2,depth=T(1),gravity=1)
    u0 = two_mode_state(p)
    series = reference_series(u0,T(1);degree=48)
    for m in one_step_methods[2:11], method in factor_choices(m)
        @testset "$method" begin
            order = method_order(m)
            a,b = factor_errors(p,u0,series,method,16)
            c,d = factor_errors(p,u0,series,method,32)
            @test c <= max(100eps(T),a*2.0^(-order+.55))
            if !(m isa LawsonRK4)
                @test d <= max(100eps(T),b*2.0^(-order+.6))
                @test b > 0
            end
            linear_test(Float64,1.,method)
        end
    end
    for method in (Relaxation(ModifiedLawson(LawsonCashKarp54(),1)),
                   Relaxation(GeneralizedLawson(LawsonDP54(),2)),Relaxation(MeanGauge()))
        a,_ = factor_errors(p,u0,series,method,16)
        b,_ = factor_errors(p,u0,series,method,32)
        @test b < a/20
        linear_test(T,T(Inf),method)
    end
end

@testset "Reversal covariance, histories and force counts" begin
    p = HOSProblem(PeriodicDomain(9,2pi);order=3,depth=1.,gravity=1)
    for m in one_step_methods[2:11], method in factor_choices(m)
        u,v = two_mode_state(p),reverse_flow!(two_mode_state(p))
        s,r = TimeStepper(p,method),TimeStepper(p,method)
        tab = tableau(Float64,m)
        for (i,h) in enumerate((.13,.11,.08,.12))
            reset_counts!(p)
            measured_step!(u,p,h,s)
            forces = length(tab.c)-(tab.fsal && i>1)
            @test rhs_evaluations(p)==forces
            counts = transform_counts(p)
            @test counts.forward+counts.backward == 10forces
            interpolate!(WaveState(p),s,left(s)+h/3)
            measured_step!(v,p,-h,r)
            @test u.eta == v.eta && u.psi == -v.psi
            if has_error_estimate(method)
                @test defect(s).eta == defect(r).eta && defect(s).psi == -defect(r).psi
            else
                @test last_dt(s) == -last_dt(r)
            end
            @test potential_shift(s) == -potential_shift(r)
        end
    end
    for m in (ModifiedLawson(LawsonDP54(),2),GeneralizedLawson(LawsonDP54(),2),
              MeanGauge(ModifiedLawson(LawsonCashKarp54(),2)),
              Relaxation(MeanGauge(GeneralizedLawson(LawsonDP54(),2))))
        s,r = TimeStepper(p,m),TimeStepper(p,m)
        u,v = two_mode_state(p),two_mode_state(p)
        for h in (.12,.09,.1)
            step!(u,p,h,s)
            step!(v,p,h,r)
        end
        @test HOS.same_wave(interpolate!(WaveState(p),s,left(s)+.03),interpolate!(WaveState(p),r,left(r)+.03))
        @test_throws DomainError adaptive_step!(u,p,1.,s;rtol=1e-24,atol=1e-27,max_retries=0)
        @test HOS.same_wave(u,v)
        # A failed step overwrites the interpolation polynomial in WTS 0.3.
        # Both the accepted endpoint and the history for the next step survive.
        @test_throws ArgumentError interpolate!(WaveState(p),s,left(s)+.03)
        @test HOS.same_wave(u,interpolate!(WaveState(p),s,current_time(s)))
        step!(u,p,.07,s)
        step!(v,p,.07,r)
        @test HOS.same_wave(u,v)
        @test potential_shift(s)==potential_shift(r)
        u,v = two_mode_state(p),two_mode_state(p)
        all_steps = evolve!(u,p,1.;method=m,period=4.,saveat=[.07,.29,.73])
        part = evolve!(v,p,1.;method=m,period=4.,stop_after=3)
        rest = evolve!(v,p,part.restart)
        @test HOS.same_wave(u,v)
        @test all_steps.accepted==part.accepted+rest.accepted
        @test potential_shift(rest.stepper)==potential_shift(all_steps.stepper)
    end
end

@testset "Mean restoration and allocation-free factor stages" begin
    for T in (Float32,Float64,Double64)
        p = HOSProblem(PeriodicDomain((8,6),(2T(pi),2T(pi));T);order=3,depth=T(1),gravity=1)
        for method in (factor_choices(LawsonCashKarp54())...,MeanGauge(ModifiedLawson(LawsonDP54(),2)))
            allocation_checks(p,TimeStepper(p,method))
        end
    end
    p = HOSProblem(PeriodicDomain(9,2pi);order=3,depth=1.,gravity=1)
    for m in (LawsonDP54(),LawsonCashKarp54())
        u,v = two_mode_state(p),two_mode_state(p)
        u.eta[1] = v.eta[1] = .01
        u.psi[1] = v.psi[1] = .02
        a = evolve!(u,p,1.;adaptive=false,method=m,step=.1,period=6.,saveat=[.28])
        b = evolve!(v,p,1.;adaptive=false,method=MeanGauge(m),step=.1,period=6.,saveat=[.28])
        @test u.eta == v.eta && u.psi[2:end] == v.psi[2:end]
        @test wave_error(u,v) < 10eps()
        @test wave_error(only(a.samples),only(b.samples)) < 10eps()
        @test b.stepper.state.u.psi[1] ≈ .01
        @test abs(potential_shift(b.stepper)) > 1e-6
        @test abs(v.psi[1]-potential_shift(b.stepper)-.01) < 10eps()
    end
end

@testset "The driver agrees bit for bit with a direct Cash–Karp integration" begin
    p = HOSProblem(PeriodicDomain(9,2pi);order=3,depth=1.,gravity=1)
    u = WaveState(p)
    u.eta[2],u.psi[2],u.eta[3] = .06,-.05im,.007im
    v = copy_state(u)
    r = evolve!(u,p,1.25;period=6.,saveat=[.3,.7])
    @test r.stepper.method == LawsonCashKarp54()
    a = default_tolerances(p,v,1e-6,6.)
    comparison = evolve!(v,time_problem(p),1.25;method=LawsonCashKarp54(),controller=PIController(),
                         rtol=1e-6,atol=a,first_step=6/32,max_step=6/16,saveat=[.3,.7])
    @test r.rejected == comparison.rejected && r.accepted == comparison.accepted
    @test isequal(comparison.time,r.time)
    @test isequal(v.eta,u.eta) && isequal(v.psi,u.psi)
end

@testset "Quadratic subtraction changes the third-order pair's estimate" begin
    tab = tableau(Rational{Int},LawsonBS32())
    moment(weights,j) = sum(weights .* tab.c.^j)
    local_error = moment(tab.b,3)-1//4
    @test local_error == -1//48
    # For y' = t³ the numerical secant on the preceding unit interval
    # includes the local error. The last two defects are exact fractions.
    second = 6*(-1-2*(-1//4+local_error))
    @test second == -11//4
    @test moment(tab.defect,3)-second*moment(tab.defect,2)/2 == -1//8
    @test moment(tab.defect,3)+3*moment(tab.defect,2) == -37//192

    T = Double64
    p = HOSProblem(PeriodicDomain(5,2T(pi);T);order=2,depth=T(1),gravity=1)
    u = two_mode_state(p)
    ref = reference_series(u,T(1);degree=48)
    for method in (ModifiedLawson(LawsonBS32(),2),GeneralizedLawson(LawsonBS32(),2))
        a,b = factor_errors(p,u,ref,method,64)
        c,d = factor_errors(p,u,ref,method,128)
        @test 7 < a/c < 9
        # WaveTimeSteppers 0.3 keeps the polynomial on forced modes only.
        # The free harmonics retain a cubic defect. The mean potential has
        # the fourth-order defect of the subtracted pair on a fine mesh.
        @test 7.9 < b/d < 8.1
        mean_error(x) = abs(x.psi[1])
        _,e = factor_errors(p,u,ref,method,512;estimate=mean_error)
        _,f = factor_errors(p,u,ref,method,1024;estimate=mean_error)
        @test 15 < e/f < 17
    end
end

@testset "Reversing the mesh preserves the nonconstant modes" begin
    p = HOSProblem(PeriodicDomain(9,2pi);order=3,depth=1.,gravity=1)
    for f in (ModifiedLawson, GeneralizedLawson)
        u = two_mode_state(p)
        m = MeanGauge(f(LawsonDP54(),2))
        s = TimeStepper(p,m)
        step!(u,p,.11,s)
        step!(u,p,.08,s)
        old = potential_shift(s)
        v = copy_state(u)
        fresh = TimeStepper(p,m)
        for h in (-.07,-.06,-.09)
            step!(u,p,h,s)
            step!(v,p,h,fresh)
            # The fresh stepper adds its mean to an already rounded offset.
            @test isequal(u.eta,v.eta) && isequal(u.psi[2:end],v.psi[2:end])
            @test abs(u.psi[1]-v.psi[1]) <= 16eps(abs(old))
            @test abs(potential_shift(s)-old-potential_shift(fresh)) < 5eps()
        end
    end
end
