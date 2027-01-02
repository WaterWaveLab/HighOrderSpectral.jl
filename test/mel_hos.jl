# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module MELTests

using Test, HighOrderSpectral
using DoubleFloats: Double64
import WaterWaveBase as B, WaveTimeSteppers as W, WaterWaveTestSuite as S

const types = (Float32,Float64,Double64,BigFloat)
nodes(n) = (2pi/n) .* (0:n-1)
largest(x) = maximum(abs,x)

# Two independent quadratures isolate the columns of the linear operator.
# At zero height the kinematic equation is exactly linear in the potential.
# At zero velocity the potential rate is the hydrostatic term alone.
function airy(d)
    n, g = 17, 1.0
    p = MELHOSProblem(PeriodicDomain(n,2pi); depth=d,gravity=g,order=4)
    x = nodes(n)
    for k in (1,2,5)
        ω² = g*k*tanh(k*d)
        mode = cos.(k*x)
        v = MELWaveState(p,0,mode)
        a = mel_rhs!(similar(v),p,v)
        b = mel_rhs!(similar(v),p,MELWaveState(p,mode/2,0))
        @test a.z ≈ (ω²/g)*mode atol=5e-14
        @test a.dx[1] ≈ -k*sin.(k*x) atol=5e-14
        @test b.phi == -g*mode/2
        @test iszero(b.z) && iszero(b.dx[1])
        @test a.phi ≈ (a.dx[1].^2 + a.z.^2)/2 atol=5e-14
    end

    # The wave travels right. Relative to its initial position the particle
    # at the crest follows (a coth(kd) sin(ωt), a(cos(ωt) - 1)) for k = 1.
    a = 1e-4
    ω = sqrt(g*tanh(d))
    period = 2pi/ω
    s = MELWaveState(p,a*cos.(x),(a*g/ω)*sin.(x))
    run = evolve!(s,p,period;step=period/128,saveat=period .* [1/4,1/2,3/4,1])
    @test run.time == period
    @test length(run.samples) == 4
    for (j,r) in enumerate(run.samples)
        phase = x .- j*pi/2
        @test largest(r.z-a*cos.(phase)) < 6a^2
        @test largest(r.dx[1]-(a/tanh(d))*(sin.(x)-sin.(phase))) < 20a^2
        @test largest(surface_elevation(p,r)-a*cos.(phase)) < 6a^2
    end
    # Spatial averaging removes the free second harmonic of the Airy start.
    drift = sum(s.dx[1])/n
    expected = pi*a^2*(1+inv(tanh(d))^2)
    @test drift ≈ expected rtol=2e-7
    @test minimum(s.dx[1]) > 0
end

# Fouques and Pákozdi (2020), Appendix A at t = 0 and equation (26).
# Their fourth-order displacements prescribe the initial markers directly.
# All coefficients here are nondimensional with g = k = 1.
function fouques_error(ε)
    n = 25
    x = nodes(n)
    p = MELHOSProblem(PeriodicDomain(n,2pi);gravity=1,order=6)
    dx = @. -(ε + 3ε^3/2)*sin(x) - ε^4/3*sin(2x)
    z = @. ε^2/2 + ε^4 + (ε + ε^3/2)*cos(x) + ε^4/6*cos(2x)
    phi = @. ε*sin(x) - ε^4/6*sin(2x)
    u = @. ε^2 + 3ε^4/2 + (ε + ε^3)*cos(x) + 2ε^4/3*cos(2x)
    w = @. ε*sin(x) + ε^4/3*sin(2x)
    s = MELWaveState(p,z,phi;dx)
    v = mel_particles(p,s)
    r = mel_rhs!(similar(s),p,s)
    @test v.x ≈ x+dx
    @test v.z == z && v.phi == phi
    @test v.u ≈ r.dx[1] && v.w ≈ r.z
    @test r.phi ≈ (v.u.^2+v.w.^2)/2-z
    @test abs(sum(z)/n-ε^2/2-ε^4) < 1e-16
    @test abs(excess_volume(p,s)) < 10ε^6
    (largest(v.u-u),largest(v.w-w))
end

function steep_wave()
    n = 65
    p = MELHOSProblem(PeriodicDomain(n,2pi);gravity=1,order=11)
    e = p.eulerian
    wave = stokes_wave(e;steepness=0.25)
    s = MELWaveState(p,wave.state)
    start = copy(s)
    h = energy(p,s)
    v = excess_volume(p,s)
    t = pi/wave.speed
    dt = t/480
    r = time_reversal_check(s,p,t;step=dt)
    @test W.components(s) == W.components(start)
    @test r.return_error < 2e-9
    @test r.energy_drift ≈ 0 atol=2e-13
    @test r.volume_drift ≈ 0 atol=2e-14
    @test r.momentum_drift < 2e-13
    @test r.forward_time == r.backward_time == t
    @test r.forward_accepted == r.backward_accepted == 480
    @test r.forward_rejected == r.backward_rejected == 0

    evolve!(s,p,t;step=dt)
    evolve!(wave.state,e,t;step=dt)
    z = surface_elevation(p,s)
    phi = surface_potential(p,s)
    @test largest(z-surface_elevation(e,wave.state)) < 2e-8
    @test largest(phi-surface_potential(e,wave.state)) < 1e-8
    @test energy(p,s) ≈ h rtol=2e-13
    @test abs(excess_volume(p,s)-v) < 2e-14
    @test isinf(volume(p,s))
    @test energy(p,s) ≈ kinetic_energy(p,s)+potential_energy(p,s)
    @test diagnostics(p,s).finite
    @test diagnostics(p,s).energy ≈ h rtol=2e-13
    @test peak_period(p,s) > 0

    particles = mel_particles(p,s)
    gaps = diff(vcat(particles.x,particles.x[1]+2pi))*(n/2pi)
    @test 0.55 < minimum(gaps) < 0.60
    @test 1.70 < maximum(gaps) < 1.76
    @test abs(argmin(gaps)-argmax(s.z)) <= 1
    @test largest(particles.z-z) > 0.05
    @test mel_regrid!(s,p) === s
    @test iszero(s.dx[1])
    @test largest(s.z-z) < 2e-14
    @test largest(s.phi-phi) < 2e-14
    @test energy(p,s) ≈ h rtol=2e-13
    @test abs(excess_volume(p,s)-v) < 2e-14
    @test mel_particles(p,s).x == nodes(n)
end

function two_axes()
    # A fully coupled analytic change of coordinates with both cross terms.
    n = 21
    box = B.PeriodicBoxDomain((2pi,2pi),(n,n);depth=2.0,gravity=1.0,density=1.5)
    p = MELHOSProblem(box)
    @test B.domain(p) == box
    @test bathymetry(p,0,1) == 2
    @test B.surface_representation(p) isa B.GraphSurface
    @test B.capabilities(p).horizontal_dimension == 2
    @test B.capabilities(p).arbitrary_precision
    @test B.capabilities(p).time_reversible
    @test !B.capabilities(p).overturning
    x,y,_ = surface_nodes(p,MELWaveState(p))
    dx = (0.27sin.(y) .+ 2pi, -0.22sin.(x) .- 4pi)
    X,Y = x+dx[1], y+dx[2]
    z = @. 0.04cos(X)+0.03sin(Y)
    phi = @. 0.03sin(X)-0.02cos(Y)
    s = MELWaveState(p,z,phi;dx)
    a = mel_particles(p,s)
    @test a.x == (X,Y)
    @test length(a.u) == 2
    @test all(isfinite,a.w)
    @test surface_elevation(p,s) ≈ 0.04cos.(x)+0.03sin.(y) atol=1e-13
    @test surface_potential(p,s) ≈ 0.03sin.(x)-0.02cos.(y) atol=1e-13
    @test surface_nodes(p,s)[3] == surface_elevation(p,s)
    e = p.eulerian
    q = WaveState(p,s)
    @test volume(p,s) ≈ 2*(2pi)^2
    @test potential_energy(p,s) ≈ 1.5*(2pi)^2*(0.04^2+0.03^2)/4
    @test momentum(p,s) == momentum(e,q)
    @test dirichlet_neumann(p,s) ≈ dirichlet_neumann(e,q)
    @test normal_velocity(p,s) ≈ normal_velocity(e,q)
    @test all(iszero,mel_regrid!(s,p).dx)

    # A single travelling diagonal mode has equal velocity components.
    # The linear frequency depends on the Euclidean length of (1,1).
    n = 11
    p = MELHOSProblem(PeriodicDomain((n,n),(2pi,2pi));depth=1.25,gravity=1,order=4)
    x,y,_ = surface_nodes(p,MELWaveState(p))
    θ = x+y
    ω = sqrt(sqrt(2)*tanh(sqrt(2)*1.25))
    η = 1e-3*cos.(θ)
    ψ = (1e-3/ω)*sin.(θ)
    linear = mel_particles(p,MELWaveState(p,0,ψ))
    @test linear.w ≈ (ω^2)*ψ atol=5e-17
    @test linear.u[1] ≈ η/ω atol=5e-17
    @test linear.u[2] ≈ η/ω atol=5e-17
    s = MELWaveState(p,η,ψ)
    h = energy(p,s)
    run = evolve!(s,p,0.4;step=0.01)
    @test run.accepted == 40
    @test s.dx[1] ≈ s.dx[2] atol=1e-16
    @test maximum(s.dx[1]) > 3e-4
    @test largest(surface_elevation(p,s)-1e-3*cos.(θ .- ω*0.4)) < 2e-6
    @test abs(excess_volume(p,s)) < 5e-14
    @test energy(p,s) ≈ h rtol=2e-10
    @test time_reversal_check(s,p,0.1;step=0.01).return_error < 1e-10
end

function uniform(T)
    p = MELHOSProblem(PeriodicDomain(8,2T(pi);T);gravity=1)
    p,MELWaveState(p,T(1)/8,T(1)/16)
end
exact(T,t) = (zeros(T,8),fill(T(1)/8,8),fill(T(1)/16-T(t)/8,8))

function precision(T)
    n = 9
    L = 2T(pi)
    d = PeriodicDomain(n,L;T)
    p = MELHOSProblem(d;gravity=1,depth=T(3)/2)
    x = (L/n) .* (0:n-1)
    δ = T(3)/11
    s = MELWaveState(p,t -> cos(t+δ)/8,t -> sin(t+δ)/8;dx=δ)
    @test all(v -> eltype(v) === T,W.components(s))
    @test largest(surface_elevation(p,s)-cos.(x)/8) < 100eps(T)
    @test largest(surface_potential(p,s)-sin.(x)/8) < 100eps(T)
    @test energy(p,s) isa T
    r = mel_rhs!(similar(s),p,s)
    @test all(v -> eltype(v) === T,W.components(r))
    @test all(v -> all(isfinite,v),W.components(r))
    @test r.phi ≈ (r.dx[1].^2+r.z.^2)/2-s.z atol=50eps(T)
    mel_regrid!(s,p)
    a = mel_particles(p,MELWaveState(p,0,x -> sin(2x)/8))
    @test largest(a.u-cos.(2x)/4) < 100eps(T)
    @test largest(a.w-(tanh(T(3))/4)*sin.(2x)) < 100eps(T)
    step!(s,p,T(1)/40)
    @test diagnostics(p,s).finite
    @test largest(s.dx[1]) > T(1)/500
    @test all(v -> eltype(v) === T,W.components(s))
end

function plane_precision(T)
    # The cross mode (1,-2) exercises negative modes of the second axis.
    L = 2T(pi)
    p = MELHOSProblem(PeriodicDomain((6,7),(L,L);T);gravity=1,depth=1)
    ax,ay = T(1)/5,-T(2)/7
    x,y,_ = surface_nodes(p,MELWaveState(p))
    θ = x .+ ax .- 2 .* (y .+ ay)
    s = MELWaveState(p,0,sin.(θ)/8;dx=(ax,ay))
    @test all(v -> eltype(v) === T,W.components(s))
    @test largest(surface_potential(p,s)-sin.(x-2y)/8) < 200eps(T)
    r = mel_rhs!(similar(s),p,s)
    k = sqrt(T(5))
    @test largest(r.dx[1]-cos.(θ)/8) < 200eps(T)
    @test largest(r.dx[2]+cos.(θ)/4) < 200eps(T)
    @test largest(r.z-(k*tanh(k)/8)*sin.(θ)) < 200eps(T)
    @test r.phi ≈ (r.dx[1].^2+r.dx[2].^2+r.z.^2)/2 atol=200eps(T)
    @test energy(p,s) isa T
    @test energy(p,s) ≈ L^2*k*tanh(k)/256 rtol=200eps(T)
end

function energy_rate()
    # The order-one flux is G = |D|ψ. With η = 0 the material equations
    # give ψ_t = (G² - ψ_x²)/2. For ψ = A cos(x) + B cos(2x), orthogonality
    # gives ∫G ψ_t dx = π A² B. This checks both the transport sign and why
    # the small drift of the resolved Stokes test is a convergence result.
    n = 17
    p = MELHOSProblem(PeriodicDomain(n,2pi);gravity=1,order=1)
    a, b = 1/8, 1/32
    s = MELWaveState(p,0,x -> a*cos(x)+b*cos(2x))
    r = mel_rhs!(similar(s),p,s)
    ψt = r.phi-r.dx[1].^2
    @test 2pi/n*sum(r.z .* ψt) ≈ pi*a^2*b rtol=1e-13
    @test isempty(conserved_quantities(p,s))
    @test !B.capabilities(p).conserves_energy
    @test !B.capabilities(p).conserves_momentum
end

function controls()
    d = PeriodicDomain(16,2pi)
    x = nodes(16)
    for truncation in (West(),DommermuthYue())
        e = HOSProblem(d;truncation,gravity=1,depth=2)
        p = MELHOSProblem(e)
        @test p.eulerian === e
        @test occursin("MELHOSProblem",sprint(show,p))
        η,ψ = cos.(x)/10,sin.(x)/10
        s = MELWaveState(p,η,ψ)
        @test occursin("16 markers",sprint(show,s))
        @test surface_elevation(p,s) == η
        @test surface_potential(p,s) == ψ
        @test η !== s.z && ψ !== s.phi
        q = copy(s)
        @test W.components(s) == W.components(q)
        @test all(a !== b for (a,b) in zip(W.components(s),W.components(q)))
        reverse_flow!(q,p)
        @test q.phi == -ψ
        @test reverse_flow!(q) === q
        @test W.components(q) == W.components(s)
        @test copyto!(q,s) === q
        @test copyto!(q,q) === q
        @test conserved_quantities(p,s) isa NamedTuple
        v = mel_particles(p,s)
        for (mode,α) in ((:lagrangian,1),(:semi_lagrangian,0.5),(:eulerian,0))
            model = MELHOSProblem(e;velocity_mode=mode)
            r = B.residual(model,s)
            @test r.dx[1] ≈ α*v.u
            @test r.z ≈ v.w+(α-1)*v.u.*(-ψ)
            @test r.phi ≈ (v.u.^2+v.w.^2)/2-η+(α-1)*v.u.*η
            @test mel_particles(model,s).u ≈ v.u
            if iszero(α)
                @test r.z ≈ dirichlet_neumann(e,WaveState(p,s))
                @test iszero(step!(copy(s),model,0.01).dx[1])
            end
        end
        integrator = W.TimeStepper(p,s;method=W.LawsonRK4())
        @test step!(q,p,0.01,integrator) === q
        @test W.current_time(integrator) == 0.01
        step!(s,p,0.01)
        @test W.components(q) == W.components(s)
        @test_throws ArgumentError step!(s,MELHOSProblem(d),0.01,integrator)
        r = evolve!(q,p,(1,1.1);rtol=1e-9,atol=1e-11,max_step=0.02)
        @test r.time == 1.1 && r.accepted >= 5
        @test all(v -> all(isfinite,v),W.components(q))
        @test all(iszero,W.components(step!(MELWaveState(p),p,0.01)))
    end
end

function mapping()
    # A large translation must not be silently removed from particle paths.
    n = 16
    x = nodes(n)
    p = MELHOSProblem(PeriodicDomain(n,2pi))
    δ = 8pi+0.17
    ny = cos.(8x)
    s = MELWaveState(p,ny,sin.(x);dx=δ)
    @test mel_particles(p,s).x == x .+ δ
    @test surface_elevation(p,s) ≈ cos.(8*(x .- δ)) atol=8e-14
    @test surface_potential(p,s) ≈ sin.(x .- δ) atol=1e-14

    # A positive derivative can have a Fourier triangle bound above one.
    # Here X' = 1 + 0.9 cos(x) + 0.4 cos(2x) has minimum above 0.34.
    n = 65
    p = MELHOSProblem(PeriodicDomain(n,2pi))
    x = nodes(n)
    dx = 0.9sin.(x)+0.2sin.(2x)
    s = MELWaveState(p,cos.(x+dx),sin.(x+dx);dx)
    @test largest(surface_elevation(p,s)-cos.(x)) < 3e-14
    @test largest(surface_potential(p,s)-sin.(x)) < 3e-14
    @test mel_regrid!(s,p) === s
    @test mel_regrid!(s,p).z ≈ cos.(x)
end

function invalid()
    d = PeriodicDomain(16,2pi)
    for bad in (NaN,-Inf,-1,0,false,true)
        @test_throws ArgumentError MELHOSProblem(d;depth=bad)
        @test_throws ArgumentError MELHOSProblem(d;gravity=bad)
        @test_throws ArgumentError MELHOSProblem(d;density=bad)
    end
    for bad in (false,true,:wrong,0,1,Inf,NaN,nothing)
        @test_throws ArgumentError MELHOSProblem(d;velocity_mode=bad)
    end
    @test_throws ArgumentError MELHOSProblem(d;order=true)
    @test_throws ArgumentError MELHOSProblem(d;order=0)
    @test_throws ArgumentError MELHOSProblem(d;truncation=West)
    @test_throws ArgumentError MELHOSProblem(d;density=Inf)
    @test_throws ArgumentError MELHOSProblem(d;gravity=Inf)
    p = MELHOSProblem(d;depth=1)
    s = MELWaveState(p)
    @test_throws ArgumentError MELWaveState(p,true,0)
    @test_throws ArgumentError MELWaveState(p,"elevation",0)
    @test_throws ArgumentError MELWaveState(p,0,(x,y) -> x+y)
    @test_throws ArgumentError MELWaveState(p,0,falses(16))
    @test_throws ArgumentError MELWaveState(p,0,0;dx=false)
    @test_throws DimensionMismatch MELWaveState(p,zeros(15),zeros(16))
    @test_throws DimensionMismatch MELWaveState(p,0,0;dx=(zeros(16),zeros(16)))
    @test_throws DimensionMismatch MELWaveState(p,0,0;dx=zeros(1,16))
    @test_throws DomainError MELWaveState(p,-1,0)
    @test_throws DomainError MELWaveState(p,-1.1,0)
    @test_throws ArgumentError MELWaveState(s.dx,s.z,s.z)
    @test_throws ArgumentError mel_rhs!(s,p,s)
    other = MELWaveState(MELHOSProblem(PeriodicDomain(17,2pi)))
    @test_throws DimensionMismatch copyto!(other,s)
    @test_throws DimensionMismatch mel_rhs!(s,p,other)
    @test_throws DimensionMismatch mel_rhs!(other,p,s)
    @test_throws DimensionMismatch mel_regrid!(other,p)
    for bad in (Inf,-Inf,NaN)
        @test_throws DomainError MELWaveState(p,bad,0)
        @test_throws DomainError MELWaveState(p,0,bad)
        @test_throws DomainError MELWaveState(p,0,0;dx=bad)
        for j in 1:3
            broken = copy(s)
            W.components(broken)[j][1] = bad
            @test_throws DomainError mel_particles(p,broken)
            @test_throws DomainError mel_rhs!(similar(s),p,broken)
            @test_throws DomainError mel_regrid!(broken,p)
            @test_throws DomainError evolve!(broken,p,1)
        end
    end
    for bad in (true,false,NaN,Inf,-Inf)
        @test_throws ArgumentError step!(s,p,bad)
        @test_throws ArgumentError evolve!(s,p,bad)
        @test_throws ArgumentError evolve!(s,p,1;step=bad)
        @test_throws ArgumentError time_reversal_check(s,p,bad)
        @test_throws ArgumentError evolve!(s,p,1;atol=bad)
        @test_throws ArgumentError evolve!(s,p,1;rtol=bad)
        @test_throws ArgumentError evolve!(s,p,1;start_time=bad)
        @test_throws ArgumentError W.TimeStepper(p,s;start_time=bad)
    end
    @test_throws ArgumentError evolve!(s,p,1;step=0)
    @test_throws ArgumentError evolve!(s,p,1;adaptive=1)
    @test_throws ArgumentError evolve!(s,p,1;step=0.1,adaptive=true)
    @test_throws ArgumentError evolve!(s,p,1;step=0.1,rtol=1e-3)
    @test_throws ArgumentError time_reversal_check(s,p,1;saveat=[1])
    @test all(iszero,W.components(s))

    # The Nyquist cosine folds between nodes, despite strictly increasing
    # lifted samples. The identity plus sin(x) has a zero derivative at π.
    x = nodes(16)
    dx = 0.13cos.(8x)
    @test minimum(diff(x+dx)) > 0
    @test_throws DomainError MELWaveState(p,0,0;dx)
    for shift in (sin.(x),1.2sin.(x),dx)
        s.dx[1] .= shift
        before = copy(s)
        @test_throws DomainError surface_elevation(p,s)
        @test_throws DomainError W.TimeStepper(p,s)
        @test_throws DomainError evolve!(s,p,0)
        @test_throws DomainError mel_rhs!(similar(s),p,s)
        @test_throws DomainError mel_regrid!(s,p)
        @test W.components(s) == W.components(before)
    end
    plane = MELHOSProblem(PeriodicDomain((9,9),(2pi,2pi)))
    # Both diagonal derivatives are one, yet the determinant changes sign.
    @test_throws DomainError MELWaveState(plane,0,0;
        dx=((x,y)->1.1sin(y),(x,y)->1.1sin(x)))
end

@testset "Mixed Eulerian–Lagrangian HOS" begin
    @testset "Airy dispersion, ellipses and Stokes drift" begin
        airy(Inf)
        airy(0.9)
    end
    @testset "Fourth-order velocity of Fouques and Pákozdi" begin
        errors = fouques_error.([0.1,0.05,0.025,0.0125])
        for j in 1:2, i in 2:4
            @test 30 < errors[i-1][j]/errors[i][j] < 36
        end
    end
    @testset "Steep wave, conservation and reversibility" begin
        energy_rate()
        steep_wave()
    end
    @testset "Two horizontal axes" begin
        two_axes()
    end
    @testset "Particle map, tangential velocity and time stepping" begin
        controls()
        mapping()
    end
    @testset "Precision and solver contract" begin
        for T in types
            precision(T)
            plane_precision(T)
        end
        report = S.check_solver(uniform;times=(1//8,1//2),atol=T -> 500eps(T),
            observe=(p,s) -> W.components(s),exact,precision_types=types)
        S.passed(report) || show(stdout,MIME"text/plain"(),report)
        @test S.passed(report)
    end
    @testset "Input validation and folds" begin
        invalid()
    end
    @testset "Even-grid Nyquist off-node gradient and integer-lap invariance" begin
        # Audit B: displaced markers on an even grid must retain the Nyquist cosine derivative.
        p1 = MELHOSProblem(PeriodicDomain(8,2pi); order=1, gravity=1)
        a = pi/16
        s1 = MELWaveState(p1,0,x -> cos(4x)/cos(4a); dx=a)
        r1 = mel_rhs!(similar(s1),p1,s1)
        @test isapprox(r1.dx[1][1], -2sqrt(2); atol=1e-13)
        @test isapprox(r1.phi[1], 8.0; atol=1e-13)
        # 2D even grid along both axes (Nyquist potential and displaced height cosine).
        p2 = MELHOSProblem(PeriodicDomain((8,6),(2pi,2pi)); order=1, gravity=1)
        ay = pi/12
        s2 = MELWaveState(p2,(x,y) -> 0.01cos(4x)/cos(4a),(x,y) -> cos(3y)/cos(3ay); dx=(a,ay))
        r2 = mel_rhs!(similar(s2),p2,s2)
        q2 = WaveState(p2,s2)
        b2 = extract_offshore_boundary(p2.eulerian,q2,a,ay,0.0)
        @test isapprox(r2.dx[2][1,1], b2.v_I[1]; atol=1e-11)
        # Audit B: integer periodic laps must not corrupt nonzero modes.
        p32 = MELHOSProblem(PeriodicDomain(17,1f0); depth=2, gravity=1, order=1)
        z32 = Float32[sinpi(2f0*j/17) for j in 0:16]
        s32 = MELWaveState(p32,z32,0; dx=1f4)
        @test maximum(abs,surface_elevation(p32,s32) .- z32) < 1f-6
        s32big = MELWaveState(p32,z32,0; dx=1f8)
        @test maximum(abs,surface_elevation(p32,s32big) .- z32) < 1f-6
        p64 = MELHOSProblem(PeriodicDomain(17,1.0); depth=2, gravity=1, order=1)
        z64 = Float64[sinpi(2.0*j/17) for j in 0:16]
        s64 = MELWaveState(p64,z64,0; dx=1e12)
        @test maximum(abs,surface_elevation(p64,s64) .- z64) < 1e-14
    end
end

end
