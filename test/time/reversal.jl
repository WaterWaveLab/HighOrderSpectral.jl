# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The water-wave equations are invariant under (η, ψ, t) ↦ (η, −ψ, −t), so a
# run over a time T followed by a run over −T returns the exact flow to its
# start. The return error therefore measures the time integrator alone, from
# any initial state and without an exact solution. For a one-step method of
# order p the principal errors of the two legs cancel when p is even, so the
# return error decreases with the smallest odd order not below p.

energy_norm(p,u) = sqrt(sum(p.domain.weights .* (p.gravity .* abs2.(u.eta) .+ p.base.flat .* abs2.(u.psi))))
energy_distance(p,a,b) = energy_norm(p,WaveState(a.eta .- b.eta,a.psi .- b.psi))

function stokes_problem(depth,steepness;K=16,M=6)
    wave = References.stokes_wave(Float64(depth),Float64(steepness);nodes=256)
    projection = projected_stokes(wave,K)
    p = HOSProblem(PeriodicDomain(2K+1,2pi);order=M,depth=Float64(depth),gravity=1)
    p, WaveState(ComplexF64.(projection.eta),ComplexF64.(projection.psi))
end

function return_error(p,u0,duration;options...)
    u = copy_state(u0)
    evolve!(u,p,duration;options...)
    evolve!(u,p,-duration;options...)
    energy_distance(p,u,u0)/energy_norm(p,u0)
end

@testset "The default driver lands on the final time and keeps linear waves exact" begin
    p = HOSProblem(PeriodicDomain(32,2pi);order=1,depth=1.0,gravity=1)
    u0 = WaveState(p)
    u0.eta[2], u0.eta[4] = complex(0.03,0.01), complex(-0.004,0.002)
    u0.psi[3], u0.psi[6] = complex(0.0,0.02), complex(0.005,-0.001)
    P = peak_period(p,u0)
    @test P ≈ 2pi/sqrt(tanh(1.0))
    u = copy_state(u0)
    run = evolve!(u,p,100P;saveat=(0,25P,100P))
    @test abs(run.time-100P) <= 8eps(100P)
    @test run.largest ≈ P/16
    exact(t) = step!(copy_state(u0),p,t)
    @test energy_distance(p,u,exact(100P)) <= 1e-12*energy_norm(p,u0)
    @test energy_distance(p,run.samples[2],exact(25P)) <= 1e-12*energy_norm(p,u0)
    @test run.samples[1].eta == u0.eta && run.samples[3].eta == u.eta
    back = evolve!(u,p,-100P)
    @test abs(back.time+100P) <= 8eps(100P)
    @test energy_distance(p,u,u0) <= 1e-12*energy_norm(p,u0)
    @test_throws ArgumentError evolve!(copy_state(u0),p,P;saveat=(2P,))
    @test_throws ArgumentError peak_period(p,WaveState(p))
end

@testset "Equal steps of the driver are the steps of the stepper" begin
    p,u0 = stokes_problem(1,1//10;K=8,M=4)
    u, v = copy_state(u0), copy_state(u0)
    run = evolve!(u,p,1.0;method=LawsonRK4(),step=0.1)
    @test run.accepted == 10 && run.time == 1.0
    s = TimeStepper(p,LawsonRK4())
    for _ in 1:10
        step!(v,p,0.1,s)
    end
    @test u.eta == v.eta && u.psi == v.psi
end

@testset "Reversing the velocities is the same as stepping backwards" begin
    p,u0 = stokes_problem(1,1//10)
    P = peak_period(p,u0)
    @test P ≈ 2pi/sqrt(tanh(1.0))
    for options in ((;),(;method=LawsonRK4(),step=P/16),
                    (;method=LawsonCashKarp54(),adaptive=false,step=P/16),(;method=ETDRK4(),step=P/16))
        u, v = copy_state(u0), copy_state(u0)
        evolve!(u,p,3P;options...)
        evolve!(u,p,-3P;options...)
        evolve!(v,p,3P;options...)
        reverse_flow!(v)
        evolve!(v,p,3P;options...)
        reverse_flow!(v)
        @test energy_distance(p,u,v) <= 64eps()*energy_norm(p,u0)
    end
end

@testset "The return error decreases with the smallest odd order not below p" begin
    p,u0 = stokes_problem(1,1//10)
    P = peak_period(p,u0)
    for (method,steps,expected) in ((LawsonBS32(),(64,128),3),(LawsonRK4(),(32,64),5),
                                     (LawsonCashKarp54(),(128,256),5),(LawsonVerner(6),(16,32),7),
                                     (LawsonVerner(8),(16,32),9))
        e = [return_error(p,u0,10P;method,adaptive=false,step=P/n) for n in steps]
        @test abs(log2(e[1]/e[2])-expected) < 0.3
    end
end

@testset "The default adaptive pair returns in proportion to its tolerance" begin
    p,u0 = stokes_problem(Inf,1//10)
    P = peak_period(p,u0)
    @test P ≈ 2pi
    coarse, fine = return_error(p,u0,10P), return_error(p,u0,10P;rtol=1e-8)
    @test coarse < 1e-6
    @test 30 < coarse/fine < 300
end
