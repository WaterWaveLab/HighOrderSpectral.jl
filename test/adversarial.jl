# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module AdversarialTests

using Test, HighOrderSpectral, WaveTimeSteppers, HDF5
using DoubleFloats: Double64
const H = HighOrderSpectral

function sample(p)
    T = eltype(p.domain)
    u = WaveState(p)
    u.eta[2],u.psi[2] = T(1)/32,-im*T(1)/32
    u.eta[3],u.psi[3] = T(1)/512,-im*T(1)/640
    u
end
function allocation_test(p,u,s)
    h = eltype(p.domain)(1)/32
    step!(u,p,h,s)
    @test (@allocated step!(u,p,h,s)) == 0
    adaptive_step!(u,p,h,s;rtol=1e-6,atol=1e-9)
    @test (@allocated adaptive_step!(u,p,h,s;rtol=1e-6,atol=1e-9)) == 0
end
function rate_storage(p,u)
    v = similar(u)
    rhs!(v,p,u)
    @test (@allocated rhs!(v,p,u)) == 0
    H.nonlinear_rates!(v,p,u)
    @test (@allocated H.nonlinear_rates!(v,p,u)) == 0
    step!(u,p,1e-5)
    @test (@allocated step!(u,p,1e-5)) == 0
end

@testset "Allocation and equation restrictions" begin
    for T in (Float32,Float64)
        p = HOSProblem(PeriodicDomain(17,2T(pi);T);gravity=1)
        rate_storage(p,sample(p))
        for m in (LawsonCashKarp54(),MeanGauge(),ETDRK43(),ETDRK54(),ETDRK54FSAL(),
                  Relaxation(LawsonCashKarp54()))
            allocation_test(p,sample(p),TimeStepper(p,m))
        end
    end
    p = HOSProblem(PeriodicDomain(9,2pi);gravity=1)
    u = sample(p)
    for m in (PreissmannBox(),Magnus2(),StiefelMidpoint(),OptimizedLawson(LawsonRK4()))
        @test_throws ArgumentError TimeStepper(p,u;method=m)
    end
    @test_throws ArgumentError TimeStepper(p,u;method=Relaxation(LawsonAdamsBashforth(3)))
    m = Relaxation(LawsonCashKarp54())
    @test_throws ArgumentError TimeStepper(p,u;method=m,Ta=1)
    @test_throws ArgumentError TimeStepper(HOSProblem(p.domain;truncation=DommermuthYue()),m)
    @test_throws ArgumentError step!(u,p,0.1,TimeStepper(deepcopy(p)))
    @test_throws ArgumentError adaptive_step!(u,p,0.1,TimeStepper(deepcopy(p),MeanGauge()))
    @test_throws ArgumentError time_reversal_check(u,p,0.1;Ta=1)
    @test_throws ArgumentError time_reversal_check(u,p,0.1;stop_after=1)
    a,b = similar(u),similar(u)
    plain = time_problem(p)
    ramp = time_problem(p;Ta=0.4,epoch=0.125,ramp_power=3)
    plain.nonlinear!(a,u,0.1)
    for t in (-0.2,0.,0.12,0.37)
        ramp.nonlinear!(b,u,t)
        χ = -expm1(-(max(0,t+0.125)/0.4)^3)
        @test b.eta ≈ χ .* a.eta
        @test b.psi ≈ χ .* a.psi
    end
end

@testset "Workspace ownership, input sizes and real spectra" begin
    p = HOSProblem(PeriodicDomain(8,2pi);gravity=1)
    u = sample(p)
    v,s = similar(u),TimeStepper(p)
    g = velocity_grid(p)
    z,x = similar(u.psi),zeros(p.domain.sizes)
    w = zeros(g.sizes)
    spectra = [zeros(ComplexF64,g.spectral_size) for i in 1:p.order]
    operations = (()->rhs!(v,p,u),()->H.nonlinear_rates!(v,p,u),
                  ()->surface_velocity!(z,p,u),()->surface_velocity_grid!(w,p,u),
                  ()->dirichlet_neumann!(z,p,u),()->jacobian_action!(v,p,u,u),
                  ()->potential_energy(p,u),()->kinetic_energy(p,u),()->energy(p,u),
                  ()->spectrum!(z,p,x),()->physical!(x,p,u.eta),()->flat_traces!(spectra,p,u),
                  ()->step!(u,p,0.01),()->step!(u,p,0.01,s),()->adaptive_step!(u,p,0.01,s),
                  ()->evolve!(u,p,0.01),()->velocity_grid(p),()->diagnostics(p,u))
    p.busy[] = true
    try
        for op in operations
            @test_throws ArgumentError op()
            @test p.busy[]
        end
        @test !deepcopy(p).busy[]
    finally
        p.busy[] = false
    end
    @test_throws ArgumentError step!(u,p,NaN)
    @test !p.busy[]
    @test_throws DimensionMismatch flat_traces!(spectra[1:2],p,u)
    @test !p.busy[]
    @test_throws ArgumentError flat_traces!(fill(spectra[1],p.order),p,u)
    @test_throws ArgumentError dirichlet_neumann!(u.eta,p,u)
    @test_throws ArgumentError surface_velocity!(u.psi,p,u)
    @test_throws ArgumentError rhs!(u,p,u)
    @test_throws ArgumentError rhs!(WaveState(z,z),p,u)
    @test_throws ArgumentError energy(p,WaveState(u.eta,u.eta))
    @test_throws ArgumentError jacobian_action!(v,p,u,v)
    @test_throws DimensionMismatch WaveState(u.eta,z[1:end-1])
    @test_throws DimensionMismatch WaveState(z[1:end-1],u.psi)
    for field in (:eta,:psi)
        bad = WaveState(p)
        resize!(getfield(bad,field),4)
        for f in (volume,excess_volume,energy,diagnostics,surface_elevation,residual)
            @test_throws DimensionMismatch f(p,bad)
        end
    end
    for d in (p.domain,PeriodicDomain((8,6),(2pi,pi)))
        q = HOSProblem(d)
        for axis in (1,d.spectral_size[1]), j in (1,d.sizes[end]÷2+1,2)
            length(d.sizes) == 1 && j != 1 && continue
            for field in (:eta,:psi)
                state = WaveState(q)
                a = getfield(state,field)
                a[axis,j] = 0.01im
                @test_throws ArgumentError physical!(zeros(d.sizes),q,a)
                @test_throws ArgumentError residual(q,state)
                @test_throws ArgumentError jacobian_action(q,WaveState(q),state)
            end
        end
    end
end

@testset "Resolved clocks at short durations" begin
    for T in (Float32,Float64), sign in (-1,1)
        p = HOSProblem(PeriodicDomain(9,2T(pi);T);gravity=1,order=1)
        u = WaveState(p)
        u.eta[1] = 1
        h = sign*eps(T)
        run = evolve!(u,p,h;saveat=[h/2,h])
        @test run.time == h
        @test run.sample_times == [h/2,h]
        @test [real(s.psi[1]) for s in run.samples] == [-h/2,-h]
        @test real(u.psi[1]) == -h
    end
end

function scaled_rates(T,order,depth,truncation)
    p = HOSProblem(PeriodicDomain(5,2T(pi);T);order,depth,truncation,gravity=1)
    u = sample(p)
    op = p.spatial
    k = op.grid.wavenumbers[1][end]
    # At a fixed signed mode, E_j / κ₀^j equals (κ / κ₀)^j
    # times tanh(κh) for odd j and (κ / κ₀)^j for even j.
    for j in 1:order
        exact = (k/op.scale)^j * (isodd(j) ? tanh(k*p.depth) : one(T))
        @test isapprox(op.vertical[j][end],exact;rtol=64eps(T))
    end
    residual(p,u)
end

@testset "Scaled multipliers and finite rates" begin
    @test_throws ArgumentError HOSProblem(PeriodicDomain(9,1f0);depth=1e100)
    @test_throws ArgumentError PeriodicDomain(9,nextfloat(0f0))
    @test_throws ArgumentError HOSProblem(PeriodicDomain(9,1f-20))
    for c in (West(),DommermuthYue())
        p = HOSProblem(PeriodicDomain(9,2f0*Float32(pi)/1f4);order=10,gravity=1,depth=1,truncation=c)
        u = WaveState(p)
        u.eta[2],u.psi[2] = 1f-9,1f-10
        rates = residual(p,u)
        @test all(isfinite,rates.eta) && all(isfinite,rates.psi)
        @test real(rates.eta[2]) ≈ 1f-6
        @test all(isfinite,surface_velocity!(similar(u.psi),p,u))
        rate_storage(p,u)
    end
    for depth in (1e-6,1.,1000.,Inf), order in 1:10, c in (West(),DommermuthYue())
        ref = scaled_rates(BigFloat,order,depth,c)
        for T in (Float32,Float64,Double64)
            v = scaled_rates(T,order,depth,c)
            for (a,b) in zip(components(v),components(ref))
                @test maximum(abs,a-Complex{T}.(b)) < 256eps(T)
            end
        end
    end
    p = HOSProblem(PeriodicDomain(9,2pi);gravity=1)
    u = WaveState(p)
    u.eta[2] = 1e170
    d = diagnostics(p,u)
    @test d.finite_input && !d.finite
end

@testset "Steep waves and extreme spectral weights" begin
    p = HOSProblem(PeriodicDomain(257,2pi);gravity=1)
    w = stokes_wave(p;steepness=0.44)
    @test w.speed ≈ 1.09258716897523 atol=3e-12
    @test 256 < w.conformal_nodes <= 65536
    @test 0 < w.iterations <= 4000
    @test 0 < w.min_dx_dxi < 1
    @test w.tail < 1e-10 && w.bernoulli_residual < 1e-8
    @test_throws ErrorException stokes_wave(p;steepness=0.44,max_nodes=256)
    for gamma in (1e-300,1e300)
        r = random_sea(p;peak_period=2pi,significant_height=0.04,seed=123,gamma)
        @test diagnostics(p,r.state).eta_rms ≈ 0.01
    end
end

@testset "Accepted wave and model ownership" begin
    p = HOSProblem(PeriodicDomain(17,2pi);order=3,depth=1,gravity=1)
    u = sample(p)
    run = evolve!(u,p,1;stop_after=2)
    r,t = run.restart,run.time
    mktempdir() do dir
        path = joinpath(dir,"checkpoint.h5")
        for q in (HOSProblem(p.domain;gravity=1,depth=1,density=2),
                  HOSProblem(p.domain;gravity=1,depth=1,order=4),
                  HOSProblem(p.domain;gravity=1,depth=1,truncation=DommermuthYue()))
            @test_throws ArgumentError evolve!(copy(u),q,r)
            @test_throws ArgumentError save_state(path,q,u;time=t,restart=r)
        end
        stale = copy(u)
        stale.psi[2] += 1e-12
        @test_throws ArgumentError evolve!(stale,p,r)
        @test_throws ArgumentError save_state(path,p,stale;time=t,restart=r)
        @test_throws ArgumentError save_state(path,p,u;time=nextfloat(t),restart=r)
        for bad in (:time,:state,:model)
            save_state(path,p,u;time=t,restart=r)
            h5open(path,"r+") do f
                a = attrs(f)
                @test a["schema_format"] == "waterwavelab-hdf5"
                @test a["schema_version"] == "1.0.0"
                @test a["library"] == "HighOrderSpectral"
                @test attrs(f["restart"])["hos_codec_version"] == 2
                if bad === :time
                    f["state/time"][1] = nextfloat(t)
                elseif bad === :state
                    f["state/eta_real"][2,1] = nextfloat(real(u.eta[2]))
                else
                    attrs(f["restart/model/density"])["value"] = 2.0
                end
            end
            @test_throws ArgumentError load_state(path)
        end
    end
end

function prepare(path,p,options)
    u = sample(p)
    v = copy(u)
    r = evolve!(u,p,1.0;options...,max_step=1/16,saveat=[0.27,0.88])
    start = evolve!(v,p,1.0;options...,max_step=1/16,saveat=[0.27,0.88],stop_after=3)
    @test start.time < 1
    save_state(path,p,v;time=start.time,restart=start.restart)
    (;path,u,r.time,accepted=r.accepted-start.accepted,rejected=r.rejected-start.rejected)
end

@testset "Bitwise continuation in a fresh Julia process" begin
    p = HOSProblem(PeriodicDomain(17,2pi);order=3,depth=1.5,gravity=1,density=1025)
    choices = ((method=LawsonDP54(),controller=H211b()), (method=ETDRK54FSAL(),),
               (method=GeneralizedLawson(LawsonDP54(),2),),
               (method=Relaxation(LawsonCashKarp54()),), (method=MeanGauge(),),
               (method=LawsonCashKarp54(),Ta=0.5,epoch=0.1))
    mktempdir() do dir
        cases = [prepare(joinpath(dir,"run$i.h5"),p,opt) for (i,opt) in enumerate(choices)]
        project = dirname(Base.active_project())
        script = joinpath(@__DIR__,"resume_child.jl")
        run(`$(Base.julia_cmd()) --startup-file=no --threads=1 --project=$project $script $dir`)
        for c in cases
            final = load_state(c.path*".finished")
            @test isequal(final.time,c.time)
            @test final.attributes.accepted == c.accepted
            @test final.attributes.rejected == c.rejected
            for (x,y) in zip(components(final.state),components(c.u))
                @test reinterpret(UInt8,vec(x)) == reinterpret(UInt8,vec(y))
            end
        end
    end
end

end
