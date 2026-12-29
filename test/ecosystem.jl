# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module EcosystemTests

using Test, HighOrderSpectral
using DoubleFloats: Double64
import WaterWaveBase as B, WaveTimeSteppers as W
import WaterWaveTestSuite as S, WaterWaveBenchmarks as M

const types = (Float32, Float64, Double64, BigFloat)
fields(u) = W.components(u)
function linear(T)
    p = HOSProblem(PeriodicDomain(9,2T(pi);T);order=1,gravity=1)
    u = WaveState(p)
    u.eta[2] = T(1)/16
    u.psi[2] = -im*T(1)/16
    p,u
end
function exact(T,t)
    z = zeros(Complex{T},5)
    z[2] = cis(-T(t))/16
    z,-im*z
end
function compare(result)
    if !S.passed(result)
        show(stdout,MIME"text/plain"(),result)
        println()
    end
    @test S.passed(result)
end

function temporal_error(n)
    p,u = linear(Float64)
    evolve!(u,p,1;method=W.ClassicalRK4(),step=1/n)
    maximum(abs,u.eta-exact(Float64,1)[1])
end
function spatial_error(n)
    p = HOSProblem(PeriodicDomain(n,2pi))
    # The mean of the Poisson kernel is one. Aliased harmonics give a
    # geometric tail whose exact sum is 2q^n/(1-q^n).
    q = 0.65
    x = (0:n-1) .* (2pi/n)
    f = @. (1-q^2)/(1-2q*cos(x)+q^2)
    δ = abs(spectrum!(WaveState(p).eta,p,f)[1]-1)
    @test δ ≈ 2q^n/(1-q^n)
    δ
end

@testset "Common solver contract" begin
    p,u = linear(Float64)
    advance(x) = fields(residual(p,WaveState(x...)))
    translate(x,s) = fields(B.apply_symmetry(p,B.Translation1D(1),WaveState(x...),s))
    seedwave(seed) = fields(random_sea(p;seed,peak_period=2pi,significant_height=0.08).state)
    n,t = [9,13,17,21],[4,8,16,32]
    extra = (order=S.check_order(t,temporal_error.(t),4),
             resolution=S.check_resolution(n,spatial_error.(n);rate=0.4),
             symmetry=S.check_symmetry(fields(u),advance,translate,(0.3,0.7);atol=1e-14),
             repeatability=S.check_repeatability(seedwave,941),
             help=S.check_help(HighOrderSpectral))
    for r in extra
        compare(r)
    end
    compare(S.check_solver(linear;times=(1//8,1//2),atol=T->100eps(T),
        observe=(p,u)->fields(u),exact,known=(energy=pi/64,momentum=pi/64,excess_volume=0.0),
        precision_types=types,extra,required=keys(extra)))
    compare(S.check_precision(exact(BigFloat,1//2);types,atol=100eps(BigFloat)) do T
        q,v = linear(T)
        for _ in 1:4
            step!(v,q,T(1)/8)
        end
        fields(v)
    end)
end

function sample(p,φ)
    n = p.domain.sizes
    x = [2pi*(i[1]-1)/n[1] for i in CartesianIndices(n)]
    y = length(n) == 2 ? [2pi*(i[2]-1)/n[2] for i in CartesianIndices(n)] : zero(x)
    WaveState(p, (@. 0.04cos(x+y+φ) + 0.03sin(2x-y) + 0.01cos(y+2φ)),
                 (@. 0.05sin(x-y+2φ) + 0.02cos(2x+y+φ) + 0.01sin(y+φ)))
end
function derivative(p)
    u,v = sample(p,0.4),sample(p,-0.9)
    dv = jacobian_action(p,u,v)
    f(x) = fields(residual(p,WaveState(x...)))
    compare(S.check_derivative(f,fields(u),fields(v),fields(dv);method=:central,step=1e-5,atol=3e-10))
    @test fields(jacobian_action!(similar(u),p,u,v)) == fields(dv)
end
function symmetry(p)
    u = sample(p,0.4)
    f(x) = fields(residual(p,WaveState(x...)))
    for s in B.symmetries(p)
        action(x,args...) = fields(B.apply_symmetry(p,s,WaveState(x...),args...))
        if s isa Union{B.Translation1D,B.Translation2D}
            pair = s isa B.Translation1D ? (0.3,0.7) : ((0.3,0.2),(0.1,-0.7))
            compare(S.check_symmetry(fields(u),f,action,pair;atol=1e-13))
            generators(x) = begin
                z = B.symmetry_generator(p,s,x)
                z isa Tuple ? z : (z,)
            end
            for (v,w) in zip(generators(u),generators(residual(p,u)))
                dv = jacobian_action(p,u,v)
                @test maximum(abs,dv.eta-w.eta) < 1e-13
                @test maximum(abs,dv.psi-w.psi) < 1e-13
            end
        elseif s isa B.TimeReversal
            # The vector field anticommutes with reversal. Its derivative
            # along a solution commutes and tests the order-two action too.
            accel(x) = fields(jacobian_action(p,WaveState(x...),WaveState(f(x)...)))
            compare(S.check_symmetry(fields(u),accel,action;order=2,atol=1e-13))
            @test f(action(fields(u))) == map(-,action(f(fields(u))))
        else
            compare(S.check_symmetry(fields(u),f,action;order=2,atol=1e-13))
        end
    end
end

@testset "Tangent and symmetry identities" begin
    for d in (PeriodicDomain(9,2pi),PeriodicDomain((7,5),(2pi,pi))),
        depth in (1.2,Inf), truncation in (West(),DommermuthYue()), order in 1:6
        p = HOSProblem(d;order,truncation,depth,gravity=1)
        derivative(p)
        order == 3 && symmetry(p)
    end
    d = PeriodicDomain((8,5),(2pi,pi))
    p = HOSProblem(d)
    symmetry(p)
    @test_throws ArgumentError B.apply_symmetry(p,B.Translation1D(1),WaveState(p),0.5)
end

@testset "Domain, fields, units and precision" begin
    box = B.PeriodicBoxDomain{2,Float64}((2pi,pi),(9,7),2.0,9.81,1025.0)
    p = HOSProblem(box)
    @test B.domain(p) == box
    @test B.surface_representation(p) == B.surface_representation(p.domain) == B.GraphSurface()
    @test bathymetry(p) == bathymetry(p,0.2,0.1) == 2
    u = sample(p,0.3)
    X,Y,z = surface_nodes(p,u)
    @test size(X) == size(Y) == size(z) == (9,7)
    @test X[2,3] ≈ 2pi/9 && Y[2,3] ≈ 2pi/7
    @test z == surface_elevation(p,u)
    @test volume(p,u) ≈ 4pi^2+excess_volume(p,u)
    @test length(momentum(p,u)) == 2
    @test keys(conserved_quantities(p,u)) == (:excess_volume,:energy,:volume,:momentum)
    q = HOSProblem(box;density=1)
    @test energy(p,u) ≈ 1025energy(q,u)
    @test all(isapprox.(momentum(p,u),1025 .* momentum(q,u)))
    @test isapprox(potential_energy(p,u),1025*9.81*pi^2*sum(abs2,z)/length(z))
    @test !B.capabilities(HOSProblem(PeriodicDomain(8,2pi))).conserves_momentum
    @test isempty(conserved_quantities(HOSProblem(box;truncation=DommermuthYue()),u))
    @test !B.capabilities(HOSProblem(box;truncation=DommermuthYue())).conserves_energy
    p,u = linear(Float32)
    @test wave_regime(p,u;amplitude=0.1f0) == B.wave_regime(1f0,Inf32;amplitude=0.1f0)
    @test_throws ArgumentError wave_regime(p,WaveState(p))
    for R in types
        q,v = B.escalate_precision(p,u,R)
        @test eltype(v.psi) == eltype(v.eta) == Complex{R}
        @test v.eta !== u.eta && v.psi !== u.psi && q.busy !== p.busy
        @test fields(v) == fields(u)
        @test eltype(q.domain) == R
    end
    @test_throws ArgumentError B.escalate_precision(p.domain,AbstractFloat)
    @test_throws ArgumentError B.escalate_precision(first(linear(Float64)).domain,Float32)
    setprecision(BigFloat,256) do
        p,u = linear(BigFloat)
        setprecision(BigFloat,128) do
            @test_throws ArgumentError B.escalate_precision(p,u,BigFloat)
        end
    end
end

@testset "Benchmark linear gravity wave" begin
    w = M.wave(:linear)
    p = HOSProblem(PeriodicDomain(17,2pi);gravity=9.81,depth=2,order=1)
    u = WaveState(p,M.on_grid(w,w.initial)...)
    step!(u,p,0.73)
    η,ψ = M.on_grid(w,M.exact_solution(w,0.73))
    @test maximum(abs,surface_elevation(p,u)-η) < 1e-14
    @test maximum(abs,surface_potential(p,u)-ψ) < 1e-14
end

end
