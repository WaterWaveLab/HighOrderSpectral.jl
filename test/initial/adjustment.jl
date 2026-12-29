# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Integrate the full physical equations independently with classical RK4.
# Recover the nonlinear part by subtracting the linear equations from rhs!.
function ramp_reference(p,u,t,h,n,Ta)
    function force(u,t)
        v = rhs!(WaveState(p),p,u)
        factor = 1-exp(-(t/Ta)^2)
        lin_eta = p.base.flat .* u.psi
        lin_psi = -p.gravity .* u.eta
        WaveState(lin_eta .+ factor.*(v.eta-lin_eta),lin_psi .+ factor.*(v.psi-lin_psi))
    end
    add(u,v,a) = WaveState(u.eta .+ a .* v.eta,u.psi .+ a .* v.psi)
    for j in 0:n-1
        start = t+j*h
        k1 = force(u,start)
        k2 = force(add(u,k1,h/2),start+h/2)
        k3 = force(add(u,k2,h/2),start+h/2)
        k4 = force(add(u,k3,h),start+h)
        u = WaveState(u.eta .+ h/6 .* (k1.eta+2k2.eta+2k3.eta+k4.eta),
                      u.psi .+ h/6 .* (k1.psi+2k2.psi+2k3.psi+k4.psi))
    end
    u
end

@testset "Adjustment uses physical stage times, retries and dense output" begin
    p = HOSProblem(PeriodicDomain(15,2pi);depth=1.3,gravity=1,order=3)
    u = WaveState(p)
    u.eta[2], u.psi[2] = .04, -.04im/sqrt(tanh(p.depth))
    Ta, t0 = .8, .3
    mid = ramp_reference(p,u,t0,1/1024,320,Ta)
    stop = ramp_reference(p,mid,t0+5/16,1/1024,704,Ta)
    for method in (ClassicalRK4(),LawsonRK4(),LawsonDP54(),ETDRK4(),LawsonAdamsBashforth(4))
        v = deepcopy(u)
        run = evolve!(v,p,1;Ta,start_time=t0,method,adaptive=false,step=1/32,saveat=(5/16+1/1024,))
        expected = ramp_reference(p,mid,t0+5/16,1/1024,1,Ta)
        @test wave_error(only(run.samples),expected) < 3e-8
        @test wave_error(v,stop) < 8e-8
    end
    v = deepcopy(u)
    r = evolve!(v,p,1;Ta,start_time=t0,first_step=1,max_step=1,atol=1e-14,rtol=1e-11,saveat=(5/16,))
    @test r.rejected > 0
    @test wave_error(only(r.samples),mid) < 5e-11
    @test wave_error(v,stop) < 5e-11
    restarted = deepcopy(u)
    for j in 0:1
        evolve!(restarted,p,.5;Ta,start_time=t0+j/2,method=LawsonRK4(),step=1/64)
    end
    @test wave_error(restarted,stop) < 1e-9
    off, default = deepcopy(u), deepcopy(u)
    evolve!(off,p,.3;Ta=0)
    evolve!(default,p,.3)
    @test off.eta == default.eta && off.psi == default.psi
    @test_throws ArgumentError evolve!(v,p,1;method=Relaxation(LawsonRK4()),Ta)
    @test_throws ArgumentError evolve!(v,p,1;Ta=-1)
end

@testset "Adjustment suppresses free high harmonics of an Airy wave" begin
    # Dommermuth (2000), section 3.1. Remove the carrier phase, so a steady
    # bound harmonic contributes zero fluctuating energy after adjustment.
    P = 2pi
    p = HOSProblem(PeriodicDomain(33,2pi);depth=Inf,gravity=1,order=6)
    scores = map((nothing,2P,4P)) do Ta
        u = WaveState(p)
        u.eta[2],u.psi[2] = .05,-.05im
        sample_times = range(18P,24P;length=193)
        r = evolve!(u,p,24P;Ta,period=P,rtol=1e-9,atol=1e-12,saveat=sample_times)
        energy = 0.
        bound = 0.
        for m in 2:5, (field,weight) in ((:eta,1),(:psi,m))
            values = [getproperty(v,field)[m+1]*(conj(v.eta[2])/abs(v.eta[2]))^m for v in r.samples]
            mean_value = sum(values)/length(values)
            energy += weight*sum(abs2,values .- mean_value)/length(values)
            bound += weight*abs2(mean_value)
        end
        (; energy, bound)
    end
    @test scores[3].energy < scores[2].energy < scores[1].energy/100
    @test scores[3].energy < scores[1].energy/1000
    @test scores[3].bound > scores[1].bound/2
    @info "Late fluctuating and bound harmonic energy for immediate, 2P and 4P starts" scores
end

@testset "A restart continues the adjustment from the time reached" begin
    p = HOSProblem(PeriodicDomain(15,2pi);depth=1.3,gravity=1,order=3)
    u = WaveState(p)
    u.eta[2], u.psi[2] = .04, -.04im/sqrt(tanh(p.depth))
    u.eta[3] = .006
    P = peak_period(p,u)
    whole, part = copy_state(u), copy_state(u)
    evolve!(whole,p,3P;Ta=P,start_time=0.2)
    first = evolve!(part,p,3P;Ta=P,start_time=0.2,stop_after=7)
    @test first.accepted == 7 && abs(first.time) < 3P
    @test first.restart.model.adjustment.Ta == P && first.restart.model.adjustment.epoch == 0.2
    rest = evolve!(part,p,first.restart)
    @test abs(rest.time-3P) <= 8eps(3P)
    @test maximum(abs,whole.eta-part.eta) <= 1e-13 && maximum(abs,whole.psi-part.psi) <= 1e-13
end
