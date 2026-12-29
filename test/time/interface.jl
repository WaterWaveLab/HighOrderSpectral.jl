# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function oblique_state(p)
    T = eltype(p.domain)
    u = WaveState(p)
    u.eta[2,2] = T(2)/25
    u.psi[2,2] = im*T(1)/25
    u
end

function allocation_checks(p,s)
    T = eltype(p.domain)
    u, out = oblique_state(p),WaveState(p)
    # A short interior interval may lack an energy root in the interaction
    # frame. Use a resolved interior sample while measuring storage.
    m = inner(s).method
    h = m isa Relaxation && m.frame == :interaction ? T(1)/16 : T(11)/100
    for _ in 1:6
        step!(u,p,h,s)
    end
    # On Julia 1.10 with Pkg.test's forced --check-bounds=yes, upstream
    # WaveTimeSteppers 0.3 evaluate!(::PairFunction, ...) boxes Ref(f) during
    # PairLinear factor rebuilds (step-size changes, dense interpolation,
    # adaptive retries, and relaxation chords). Fixed-step HOS calls stay
    # strictly 0 bytes everywhere, and default --check-bounds=auto on Julia
    # 1.10 as well as all runs on Julia 1.11+ stay strictly 0 bytes.
    wts_box_limit = (VERSION < v"1.11" && Base.JLOptions().check_bounds == 1) ? 2048 : 0
    step_limit = m isa Relaxation ? wts_box_limit : 0
    @test (@allocated step!(u,p,h,s)) <= step_limit
    @test (@allocated step!(u,p,h/2,s)) <= wts_box_limit
    interpolate!(out,s,left(s)+h/4)
    step!(u,p,h,s)
    @test (@allocated interpolate!(out,s,left(s)+h/4)) <= wts_box_limit
    if has_error_estimate(inner(s).method)
        adaptive_step!(u,p,h,s,H211b())
        @test (@allocated adaptive_step!(u,p,h,s,H211b())) <= wts_box_limit
    end
end

@testset "Allocation-free steps, step-size changes, dense output and adaptive control" begin
    for T in (Float32,Float64,Double64)
        p = HOSProblem(PeriodicDomain((8,6),(2T(pi),2T(pi));T);order=3,gravity=1)
        for method in methods
            allocation_checks(p,TimeStepper(p,method))
        end
    end
end

# Compare the two entries of each real modal block with the defining
# entire series in independent, higher precision, including its nilpotent limit.
@testset "Exponential moments on both sides of the Taylor cutoff" begin
    setprecision(BigFloat,256) do
        for h in (-1.0,0.0,1.0), ω in (0.0,1e-20,0.999,1.0,1.001,8.0), j in 1:3
            actual = phi_block(j,h,ω)
            z = im*big(h)*big(ω)
            term = complex(inv(BigFloat(factorial(j))))
            v = term
            for n in 1:128
                term *= z/(j+n)
                v += term
            end
            q = iszero(ω) ? big(h)/factorial(j+1) : imag(v)/ω
            @test abs(real(actual)-real(v)) < 8eps()
            @test abs(imag(actual)-q) < 8eps()
        end
    end
end

function two_mode_state(p)
    T = eltype(p.domain)
    u = WaveState(p)
    u.eta[2],u.eta[3] = complex(T(3)/40,T(1)/50),T(1)/100
    u.psi[2],u.psi[3] = complex(T(1)/60,T(2)/25),complex(T(1)/50,-T(1)/25)
    u
end

@testset "The reusable Lawson RK4 step agrees with the original package entry" begin
    for truncation in (West(),DommermuthYue())
        p = HOSProblem(PeriodicDomain(5,2pi);order=3,depth=1.2,gravity=1,truncation)
        u, v = two_mode_state(p),two_mode_state(p)
        s = TimeStepper(p,LawsonRK4())
        for h in (0.13,0.13,0.07,-0.05)
            step!(u,p,h)
            step!(v,p,h,s)
            @test wave_error(u,v) < 50eps()
        end
    end
end

function dense_convergence(p,initial,series,s::TimeStepper)
    T = eltype(p.domain)
    order = method_order(inner(s).method)
    errors = T[]
    for h in (T(1)/8,T(1)/16)
        u, out = copy_state(initial),WaveState(p)
        step!(u,p,h,s)
        τ = 3last_dt(s)/8
        interpolate!(out,s,left(s)+τ)
        push!(errors,wave_error(out,series_value(series,τ)))
        @test wave_error(interpolate!(out,s,left(s)),initial) == 0
        @test wave_error(interpolate!(out,s,current_time(s)),u) == 0
    end
    @test log2(errors[1]/errors[2]) > min(order+1,max(4,order))-0.4
end

@testset "Prescribed sampling times retain the order of the solution" begin
    T = Double64
    p = HOSProblem(PeriodicDomain(5,2T(pi);T);order=2,gravity=1)
    initial = two_mode_state(p)
    series = reference_series(initial,T(Inf))
    for method in methods
        @testset "$method" begin
            dense_convergence(p,initial,series,TimeStepper(p,method))
        end
    end
end

@testset "A requested sample leaves the accepted history and the next state intact" begin
    p = HOSProblem(PeriodicDomain(5,2pi);order=2,gravity=1)
    h = -0.11
    for method in methods
        u, v = two_mode_state(p),two_mode_state(p)
        s, ref = TimeStepper(p,method),TimeStepper(p,method)
        out = WaveState(p)
        @test_throws ArgumentError interpolate!(out,s,0)
        for j in 1:5
            step!(u,p,h,s)
            step!(v,p,h,ref)
            saved = copy_state(s.right)
            for x in (0.8,0.2,0.5)
                interpolate!(out,s,left(s)+x*last_dt(s))
            end
            @test HOS.same_wave(s.right,saved)
            @test HOS.same_wave(u,v) && last_dt(s) == last_dt(ref)
        end
        @test_throws DomainError interpolate!(out,s,-h)
    end
end

@testset "Adams history and first-same-as-last stage reuse" begin
    p = HOSProblem(PeriodicDomain(5,2pi);order=2,gravity=1)
    u,du = two_mode_state(p),WaveState(p)
    h = 0.13
    reset_counts!(p)
    rhs!(du,p,u)
    cost = Tuple(transform_counts(p))
    for (method,first,following) in ((LawsonBS32(),4,3),(LawsonDP54(),7,6),(LawsonTsit54(),7,6),
            (LawsonAdamsBashforth(3),4,1),(LawsonAdamsBashforth(4),4,1))
        u, s = two_mode_state(p),TimeStepper(p,method)
        reset_counts!(p)
        step!(u,p,h,s)
        @test Tuple(transform_counts(p)) == first .* cost
        for _ in 1:4
            step!(u,p,h,s)
        end
        reset_counts!(p)
        step!(u,p,h,s)
        @test Tuple(transform_counts(p)) == following .* cost
        if method isa LawsonAdamsBashforth
            v = copy_state(u)
            step!(v,p,h/2,TimeStepper(p,LawsonRK4()))
            step!(u,p,h/2,s)
            @test HOS.same_wave(u,v)
        end
        u.psi[2] += 0.02im
        v = copy_state(u)
        step!(v,p,h,TimeStepper(p,method))
        step!(u,p,h,s)
        @test HOS.same_wave(u,v)
    end
end

@testset "Controllers use the accepted physical step and recover from rejected trials" begin
    p = HOSProblem(PeriodicDomain(5,2pi);order=2,gravity=1)
    initial = two_mode_state(p)
    for controller in (ElementaryController(),PIController(),H211b(),H211PI())
        for m in (LawsonBS32(),Relaxation(LawsonBS32()))
            u, s = copy_state(initial),TimeStepper(p,m)
            first = adaptive_step!(u,p,0.75,s,controller;atol=1e-8,rtol=0)
            @test first.rejected > 0 && 0 < first.taken < 0.75 && first.error <= 1
            @test first.next ≈ first.taken*clamp(0.9*first.error^(-1/3),0.2,1.0)
            old = copy_state(u)
            accepted_sample = interpolate!(WaveState(p),s,first.taken/3)
            @test_throws DomainError adaptive_step!(u,p,0.75,s,controller;atol=1e-25,rtol=0,max_retries=0)
            @test HOS.same_wave(u,old) && last_dt(s) == first.taken
            @test HOS.same_wave(accepted_sample,interpolate!(WaveState(p),s,first.taken/3))
            second = adaptive_step!(u,p,first.taken/2,s,controller;atol=1e-8,rtol=0)
            @test second.rejected == 0
            e,prev,r = second.error,first.error,second.taken/first.taken
            factor = if controller isa PIController
                prev^(1/15)*e^(-1/5)
            elseif controller isa H211b
                (prev*e)^(-1/12)*r^(-1/4)
            elseif controller isa H211PI
                (prev*e)^(-1/18)
            else
                e^(-1/3)
            end
            @test second.next ≈ second.taken*clamp(0.9*factor,0.2,5.0)
            if !(m isa Relaxation)
                v = copy_state(initial)
                work = TimeStepper(p,m)
                step!(v,p,first.taken,work)
                step!(v,p,second.taken,work)
                @test HOS.same_wave(u,v)
            end
        end
    end
    @test_throws ArgumentError TimeStepper(p,Relaxation(LawsonAdamsBashforth(3)))
    dy = HOSProblem(p.domain;truncation=DommermuthYue())
    @test_throws ArgumentError TimeStepper(dy,Relaxation(LawsonRK4()))
    s = TimeStepper(p,LawsonRK4())
    u = copy_state(initial)
    @test_throws ArgumentError adaptive_step!(u,p,0.1,s)
    @test_throws ArgumentError step!(u,dy,0.1,s)
    @test_throws ArgumentError step!(u,p,NaN,s)
    step!(u,p,0.0,s)
    @test HOS.same_wave(u,initial) && iszero(current_time(s))
    @test_throws ArgumentError interpolate!(WaveState(p),s,0.1)
    linear = HOSProblem(p.domain;order=1,gravity=1)
    r = TimeStepper(linear,Relaxation(ClassicalRK4()))
    step!(u,linear,0.75,r)
    @test 0.5 < last_dt(r)/0.75 < 1.5 && abs(last_dt(r)/0.75-1) > 1e-6
    saved = copy_state(u)
    saved_step = last_dt(r)
    @test_throws DomainError step!(u,linear,5.0,r)
    @test HOS.same_wave(u,saved) && last_dt(r) == saved_step
end

@testset "Closest energy root on the weak travelling train" begin
    T=Double64
    p=HOSProblem(PeriodicDomain(5,2T(pi);T);order=2,gravity=1)
    a=one(T)/100
    b=a^2/2
    for _ in 1:10
        b-=(2b*(1+b)*(1+2b)-a^2)/(2+12b+12b^2)
    end
    c=sqrt(1+b)
    u=WaveState(p)
    u.eta[2],u.eta[3],u.psi[2],u.psi[3]=a/2,b/2,-im*a/(2c),-im*c*b/2
    h=2T(pi)/16
    star=copy_state(u)
    raw=TimeStepper(p,LawsonCashKarp54())
    step!(star,p,h,raw)
    target=energy(p,u)
    function exact_rotation(v,dt)
        rotated=copy_state(v)
        for i in 1:3
            k=T(i-1)
            frequency=sqrt(k)
            sn,cs=sincos(frequency*dt)
            q=iszero(frequency) ? dt : sn/frequency
            rotated.eta[i],rotated.psi[i]=cs*v.eta[i]+k*q*v.psi[i],cs*v.psi[i]-q*v.eta[i]
        end
        rotated
    end
    v=exact_rotation(star,-h)
    chord(g)=exact_rotation(WaveState(u.eta.+g.*(v.eta.-u.eta),u.psi.+g.*(v.psi.-u.psi)),g*h)
    f(g)=energy(p,chord(g))-target
    @test wave_error(chord(one(T)),star)/wave_norm(star)<30eps(T)
    # Locate all sign changes independently of the package's Newton search.
    nodes=T.(collect(5000:15000))./10000
    values=f.(nodes)
    crossings=findall(i->signbit(values[i])!=signbit(values[i+1]),1:length(nodes)-1)
    midpoints=[(nodes[i]+nodes[i+1])/2 for i in crossings]
    @test length(crossings)>=2
    nearest=crossings[argmin(abs.(midpoints.-1))]
    lo,hi=nodes[nearest],nodes[nearest+1]
    @test one(T)<lo<hi<1+one(T)/1000
    for _ in 1:90
        mid=(lo+hi)/2
        if signbit(f(mid))==signbit(f(lo))
            lo=mid
        else
            hi=mid
        end
    end
    s=TimeStepper(p,Relaxation(LawsonCashKarp54();frame=:interaction))
    z=copy_state(u)
    reset_counts!(p)
    step!(z,p,h,s)
    @test abs(last_dt(s)/h-(lo+hi)/2)<T(1e-22)
    @test abs(energy(p,z)/target-1)<20eps(T)
    @test wave_error(z,chord(last_dt(s)/h))/wave_norm(z)<40eps(T)
    @test HOS.same_wave(z,interpolate!(WaveState(p),s,last_dt(s)))
    @test s.started && rhs_evaluations(p)==6
    linear=HOSProblem(p.domain;order=1,gravity=1)
    w=copy_state(u)
    neg=TimeStepper(linear,Relaxation(LawsonCashKarp54();frame=:interaction))
    step!(w,linear,-h,neg)
    @test last_dt(neg) == -h
    @test wave_error(w,exact_rotation(u,-h))/wave_norm(w)<40eps(T)
    @test_throws ArgumentError Relaxation(LawsonRK4();frame=:unknown)
end

@testset "Distant roots reject the trial and interaction steps reuse their storage" begin
    p=HOSProblem(PeriodicDomain(5,2pi);order=1,gravity=1)
    u=WaveState(p)
    u.eta[2],u.psi[2]=1,-im
    saved=copy_state(u)
    solver=TimeStepper(p,Relaxation(ClassicalRK4()))
    # The nonzero energy root for this single-mode RK4 step is exactly 6/5.
    @test_throws DomainError step!(u,p,2.0,solver)
    @test HOS.same_wave(u,saved) && iszero(solver.last_step)
    @test iszero(current_time(solver)) && solver.problem.nonlinear!.evaluations == 4
    for T in (Float64,Double64)
        q=HOSProblem(PeriodicDomain((8,6),(2T(pi),2T(pi));T);order=3,gravity=1)
        allocation_checks(q,TimeStepper(q,Relaxation(LawsonCashKarp54();frame=:interaction)))
    end
end

@testset "Local energy noise is separated from chord slope and curvature" begin
    for T in (Float64,Double64)
        x=one(T)
        smooth(y)=(y-x)*(1+(y-x)/8)
        noisy(y)=smooth(y)+(y==x ? 16eps(T) : zero(T))
        @test W.rounding_noise(smooth,x) <= eps(T)
        @test W.rounding_noise(noisy,x) >= 16eps(T)
        @test Relaxation(LawsonCashKarp54()).frame == :physical
        @test_throws MethodError Relaxation(LawsonCashKarp54();estimate_roundoff=true)
    end
end
