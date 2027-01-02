# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module VariableBedTests

using HighOrderSpectral
using DoubleFloats: Double64
using Test
import WaterWaveBase as B
import WaterWaveTestSuite as S
import WaveTimeSteppers as W

const types = (Float32, Float64, Double64, BigFloat)
const truncations = (West(), DommermuthYue())

function grid(T,D,n)
    PeriodicDomain(ntuple(_ -> n,D),ntuple(_ -> 2T(pi),D); T)
end

function sample(p,offset=0)
    T = eltype(p.domain)
    u = WaveState(p)
    u.eta[1] = T(1)/128
    u.eta[2] = complex(T(2+offset),T(1-offset))/128
    u.psi[2] = complex(T(1-offset),T(-3+offset))/128
    if ndims(u.eta) == 2
        u.eta[2,2] = complex(T(-1+offset),T(2+offset))/256
        u.psi[2,end] = complex(T(3+offset),T(1-offset))/256
    end
    u
end

@testset "Exact flat limit at every surface degree" begin
    for T in types, D in 1:2, truncation in truncations, order in 1:5
        d = grid(T,D,D == 1 ? 7 : 3)
        h = T(7)/10
        f = HOSProblem(d; order, truncation, depth=h, density=2)
        p = VariableBedHOSProblem(d; order, truncation, bathymetry=fill(h,d.sizes),
                                  bottom_order=4, density=2)
        u = sample(p)
        saved = copy(u)
        @test p.depth == f.depth == h
        @test W.components(residual(p,u)) == W.components(residual(f,u))
        @test energy(p,u) == energy(f,u)
        @test momentum(p,u) == momentum(f,u)
        @test all(iszero,bed_potential!(similar(u.psi),p,u))
        for operation in (dirichlet_neumann!,surface_velocity!)
            @test operation(similar(u.psi),p,u) == operation(similar(u.psi),f,u)
        end
        @test W.components(u) == W.components(saved)
    end
end

@testset "Steep beds preserve still water" begin
    for T in types, D in 1:2, truncation in truncations
        d = grid(T,D,D == 1 ? 7 : 3)
        bed(x...) = 1 - cos(2first(x)+last(x))/2
        p = VariableBedHOSProblem(d; bathymetry=bed, order=2, bottom_order=2,
                                  gravity=1, truncation, depth=1)
        u = WaveState(p)
        @test minimum(bathymetry(p)) == T(1)/2
        @test maximum(bathymetry(p)) > 1
        @test all(a -> all(iszero,a),W.components(residual(p,u)))
        @test iszero(energy(p,u))
        @test all(iszero,dirichlet_neumann(p,u))
        @test all(iszero,bed_potential!(similar(u.psi),p,u))
        @test all(iszero,surface_velocity!(similar(u.psi),p,u))
        @test B.capabilities(p).well_balanced && B.capabilities(p).variable_bed
        @test !B.capabilities(p).conserves_momentum
        @test B.capabilities(p).conserves_energy == (truncation isa West)
        T == Float64 || continue
        evolve!(u,p,1//4;step=1//8,method=W.LawsonRK4())
        @test all(a -> all(iszero,a),W.components(u))
    end
end

# In the direction θ = x or x+y, put Z = κ(z+h), κ = |∇θ|.
# The harmonic potential sin(θ) cosh(Z) + a sin(3θ) sinh(3Z) has
# streamlines cos(θ) sinh(Z) + a cos(3θ) cosh(3Z) = constant.
# Divide the zero streamline by cos(θ), extending through its zeros.
# Its small root gives a nearly sinusoidal impermeable bed. This
# construction uses no discrete bottom operator or Taylor coefficients.
function streamline(D,a)
    κ,h,n = sqrt(float(D)),0.65,33
    d = grid(Float64,D,n)
    θ = [2pi*(sum(Tuple(I))-D)/n for I in CartesianIndices(d.sizes)]
    function depth(s)
        c = a*(2cos(2s)-1)
        y = -c
        for _ in 1:8
            y -= (sinh(y)+c*cosh(3y))/(cosh(y)+3c*sinh(3y))
        end
        h-y/κ
    end
    depths = depth.(θ)
    y = @. κ * (h-depths)
    boundary = @. sinh(y) + a*(2cos(2θ)-1)*cosh(3y)
    @test maximum(abs,boundary) < 3eps()
    ψ = @. sin(θ)*cosh(κ*h) + a*sin(3θ)*sinh(3κ*h)
    q = @. κ*(sin(θ)*sinh(κ*h) + 3a*sin(3θ)*cosh(3κ*h))
    # Subtract the incident trace sech(kh) ψ from the exact potential
    # at z = −h. The remaining third harmonic checks sign and units.
    b = @. -a*sin(3θ)*tanh(3κ*h)
    flux_errors, trace_errors = Float64[], Float64[]
    for j in 1:4
        p = VariableBedHOSProblem(d; bathymetry=depths, depth=h,
                                  gravity=1, order=1, bottom_order=j)
        u = WaveState(p,zero(ψ),ψ)
        z = bed_potential!(similar(u.psi),p,u)
        @test iszero(z[1])
        @test surface_velocity!(similar(z),p,u) ≈ dirichlet_neumann!(similar(z),p,u)
        push!(flux_errors,maximum(abs,dirichlet_neumann(p,u)-q))
        push!(trace_errors,maximum(abs,physical!(similar(ψ),p,z)-b))
    end
    flux_errors, trace_errors
end

@testset "Independent harmonic flow over an exact streamline" begin
    for D in 1:2
        coarse = streamline(D,0.04)
        fine = streamline(D,0.02)
        for (errors,small) in zip(coarse,fine)
            @test all(errors[2:end] .< 0.2 .* errors[1:end-1])
            @test all(small[2:end] .< 0.12 .* small[1:end-1])
            @test all(errors ./ small .> 2.0 .^ ((2:5) .- 1))
        end
        @test last(fine[1]) < 4e-7
        @test last(fine[2]) < 3e-6
    end
end

# A second reference imposes the exact normal derivative directly on
# a sinusoidal bed. Collocate the separated harmonic functions on the
# curved boundary and solve a dense linear system without Taylor expansion.
function cosine_reference(x,h,a,N)
    β(s) = a*cos(2s)
    slope(s) = -2a*sin(2s)
    nodes = 2pi .* (0:2N) ./ (2N+1)
    modes = -N:N
    function column(s,k)
        z = β(s)-h
        cis(k*s)*(cosh(k*z)-im*slope(s)*sinh(k*z))/cosh(k*h)
    end
    A = [column(s,k) for s in nodes, k in modes]
    f = [-(cos(s)*sinh(β(s)) + slope(s)*sin(s)*cosh(β(s)))/cosh(h) for s in nodes]
    q = A \ f
    [tanh(h)*cos(s)+real(sum(c*cis(k*s)/cosh(k*h) for (k,c) in zip(modes,q))) for s in x]
end

@testset "Independent Laplace solve on a sinusoidal bed" begin
    n, h, a = 33, 0.7, 0.04
    x = 2pi .* (0:n-1) ./ n
    truth = cosine_reference(x,h,a,24)
    @test maximum(abs,truth-cosine_reference(x,h,a,16)) < 2e-13
    errors = Float64[]
    for j in 1:4
        p = VariableBedHOSProblem(grid(Float64,1,n); bathymetry=s -> h-a*cos(2s),
                                  depth=h, order=1, bottom_order=j)
        u = WaveState(p,zero(x),cos.(x))
        push!(errors,maximum(abs,dirichlet_neumann(p,u)-truth))
    end
    @test all(errors[2:end] .< 0.2 .* errors[1:end-1])
    @test last(errors) < 1e-6
end

# An incident harmonic field also specifies both surface traces
# when evaluated on a displaced free surface. For a constant bed offset,
# tanh(kd) is known at the true depth independently of the expansion plane.
@testset "Coupled surface and bottom Taylor orders" begin
    for D in 1:2
        d = grid(Float64,D,17)
        κ, h, b = sqrt(float(D)), 0.8, 0.035
        θ = [2pi*(sum(Tuple(I))-D)/17 for I in CartesianIndices(d.sizes)]
        η = @. 0.025cos(θ) - 0.01sin(2θ)
        ψ = @. sin(θ)*cosh(κ*(h-b+η))
        w = @. κ*sin(θ)*sinh(κ*(h-b+η))
        q = @. w + κ^2*(0.025sin(θ)+0.02cos(2θ))*cos(θ)*cosh(κ*(h-b+η))
        errors = Float64[]
        for j in 1:4
            p = VariableBedHOSProblem(d; bathymetry=h-b, depth=h, order=j,
                                      bottom_order=j, gravity=1)
            u = WaveState(p,η,ψ)
            v = surface_velocity!(similar(u.psi),p,u)
            push!(errors,max(maximum(abs,physical!(similar(w),p,v)-w),
                             maximum(abs,dirichlet_neumann(p,u)-q)))
            @test volume(p,u) ≈ (h-b)*(2pi)^D
        end
        @test all(errors[2:end] .< 0.2 .* errors[1:end-1])
        @test last(errors) < 2e-5
    end
end

# Liu and Yue (1998), Eqs. (4.4)–(4.8). The incident η amplitude is
# 1/64. Project onto the counterpropagating component after one period.
function bragg(a)
    h = 0.7
    p = VariableBedHOSProblem(grid(Float64,1,17); bathymetry=x -> h-a*sin(2x),
                              depth=h, order=1, bottom_order=2, gravity=1)
    u = WaveState(p)
    ω = sqrt(tanh(h))
    period = 2pi/ω
    u.eta[2] = 1/128
    u.psi[2] = -im/(128ω)
    evolve!(u,p,period; step=period/160, method=W.LawsonRK4())
    reflection = 64*(u.eta[2]-im*ω*u.psi[2])
    prediction = a*period/(4ω*cosh(h)^2)
    @test abs(imag(reflection)) < 0.004prediction
    @test real(reflection) > 0
    abs(abs(reflection)/prediction - 1)
end

# A packet travelling towards a broad submerged shoal. Launch every
# harmonic to the right in the incident depth and compare with the same
# packet in unit depth. Check both height and retardation at the shoal.
function shoal(n,a)
    L = 128pi
    d = PeriodicDomain(n,L)
    x = collect(0:n-1) .* (L/n)
    bed(y) = 1-a*exp(-((y-L/2)/63)^4)
    p = VariableBedHOSProblem(d; bathymetry=bed, depth=1-a/2,
                              order=1, bottom_order=3, gravity=1)
    η = @. 0.01*exp(-((x-L/4)/28)^2)*cos((x-L/4)/4)
    u = WaveState(p,η,zero(η))
    for j in 2:length(u.eta)
        k = (j-1)/64
        u.psi[j] = -im*u.eta[j]/sqrt(k*tanh(k))
    end
    E = energy(p,u)
    evolve!(u,p,112; step=0.25, method=W.LawsonRK4())
    ζ = surface_elevation(p,u)
    @test abs(energy(p,u)/E-1) < 2e-8
    maximum(ζ), x[argmax(ζ)]
end

@testset "Class I Bragg resonance and shoaling" begin
    errors = bragg.((1e-2,1e-3,1e-4))
    @test errors[3] < 3e-9
    @test all(70 .< collect(errors[1:2]) ./ collect(errors[2:3]) .< 130)
    flat = shoal(513,0.0)
    coarse = shoal(257,0.35)
    fine = shoal(513,0.35)
    @test 1.08 < fine[1]/flat[1] < 1.14
    @test 9 < flat[2]-fine[2] < 14
    @test abs(coarse[1]/fine[1]-1) < 0.002
    @test abs(coarse[2]-fine[2]) < 0.6
end

# With M = 3 the Hamiltonian is a polynomial of degree at most four,
# including the capillary terms. The centered five-point derivative is
# exact for this polynomial, even with a displacement of order one.
function variation(p,u,v)
    H(s) = energy(p,WaveState(u.eta .+ s .* v.eta,u.psi .+ s .* v.psi))
    (8*(H(1)-H(-1))-(H(2)-H(-2)))/12
end
function pair(d,x,y)
    prod(d.lengths)*sum(d.weights .* real.(conj.(x) .* y))
end

@testset "Hamiltonian gradients and conservation over a fixed bed" begin
    for T in types, D in 1:2
        d = grid(T,D,D == 1 ? 7 : 3)
        p = VariableBedHOSProblem(d; bathymetry=(x...) -> 1-cos(sum(x))/5,
                                  order=3, bottom_order=2, gravity=1, density=3,
                                  surface_tension=1//16)
        u, v = sample(p), sample(p,2)
        rate = residual(p,u)
        E, V = energy(p,u), volume(p,u)
        @test iszero(rate.eta[1])
        @test E > 0
        expected = p.density*(pair(d,rate.eta,v.psi)-pair(d,rate.psi,v.eta))
        @test abs(variation(p,u,v)-expected) < 250eps(T)*E
        @test abs(variation(p,u,rate)) < 250eps(T)*E
        @test keys(conserved_quantities(p,u)) == (:excess_volume,:energy,:volume)
        # The local truncation error of the fourth order formula scales
        # as Δt⁵. Use a precision-dependent step to reach the roundoff floor.
        h = eps(T)^(one(T)/5)/2
        stepper = W.TimeStepper(p,u;method=W.LawsonRK4())
        for _ in 1:3
            step!(u,p,h,stepper)
            @test volume(p,u) == V
            @test abs(energy(p,u)/E-1) < 500eps(T)
        end
    end
end

@testset "Damped gravity and capillary modes" begin
    for T in types
        ν, h, g, σ, ρ = T(1)/500, T(3)/4, T(2), T(1)/8, T(3)
        for k in (T(1)/1000,T(2),T(12))
            ω = sqrt((g+σ*k^2/ρ)*k*tanh(k*h))
            rate = 2ν*k^2 + k*sqrt(ν*ω/2)/sinh(2k*h)
            r = visco_potential_damping(k,h,ν;gravity=g,surface_tension=σ,density=ρ)
            @test r isa T
            @test abs(r/rate-1) < 100eps(T)
            @test visco_potential_damping(k,h,ν;include_bottom=false) ≈ 2ν*k^2
            @test visco_potential_damping(k,T(Inf),ν) ≈ 2ν*k^2
            @test iszero(visco_potential_damping(k,h,zero(T)))
        end
        @test iszero(visco_potential_damping(zero(T),h,ν))
        @test visco_potential_damping(T(1000),h,ν) ≈ 2ν*T(1000)^2
        for D in 1:2
            d = grid(T,D,5)
            p = VariableBedHOSProblem(d; bathymetry=h, order=1, gravity=g,
                                      viscosity=ν, surface_tension=σ, density=ρ)
            u = WaveState(p)
            k = sqrt(T(D))
            G = k*tanh(k*h)
            ω = sqrt((g+σ*k^2/ρ)*G)
            γ = 2ν*k^2 + k*sqrt(ν*ω/2)/sinh(2k*h)
            i = CartesianIndex(ntuple(_ -> 2,D))
            u.eta[i] = T(1)/32
            u.psi[i] = -im*ω*u.eta[i]/G
            initial = copy(u)
            E = energy(p,u)
            @test E ≈ 2ρ*prod(d.lengths)*(g+σ*k^2/ρ)*abs2(u.eta[i])
            rate = residual(p,u)
            @test rate.eta[i] ≈ (-γ-im*ω)*u.eta[i]
            @test rate.psi[i] ≈ (-γ-im*ω)*u.psi[i]
            @test !B.capabilities(p).time_reversible
            @test !B.capabilities(p).conserves_energy
            @test keys(conserved_quantities(p,u)) == (:excess_volume,:volume)
            for j in 1:3
                step!(u,p,T(1)/4)
                t = T(j)/4
                factor = exp(-γ*t)*cis(-ω*t)
                @test abs(u.eta[i]/initial.eta[i]-factor) < 100eps(T)
                @test abs(u.psi[i]/initial.psi[i]-factor) < 100eps(T)
                @test abs(energy(p,u)/E-exp(-2γ*t)) < 200eps(T)
            end
        end
    end
end

# Evaluate the same trigonometric data on two bands. The coarse Nyquist
# cosines split on the fine grid in both horizontal directions.
function mixed_products(n,D,truncation)
    d = grid(Float64,D,n)
    bed(x...) = 1-cos(3first(x))*(D == 1 ? 1 : cos(2last(x)))/16
    p = VariableBedHOSProblem(d; bathymetry=bed, order=3, bottom_order=3,
                              depth=1, gravity=1, truncation, surface_tension=1//20)
    x = [2pi*(I[1]-1)/n for I in CartesianIndices(d.sizes)]
    y = D == 2 ? [2pi*(I[2]-1)/n for I in CartesianIndices(d.sizes)] : zero(x)
    η = @. (cos(3x)*cos(3y)+sin(x-2y))/100
    ψ = @. (cos(3x)*sin(y)+sin(2x)*cos(3y)+cos(3x))/80
    u = WaveState(p,η,ψ)
    r = residual(p,u)
    (r.eta,r.psi,bed_potential!(similar(u.psi),p,u),
     dirichlet_neumann!(similar(u.eta),p,u),surface_velocity!(similar(u.eta),p,u))
end

@testset "Endpoint modes and dealiased mixed products" begin
    for D in 1:2, truncation in truncations
        coarse = mixed_products(6,D,truncation)
        fine = mixed_products(13,D,truncation)
        for (a,b) in zip(coarse,fine)
            # Sum signed representatives independently of the HOS band map.
            z = zero(a)
            for k in (0,1,2,3,-3), l in (D == 1 ? (0:0) : (-3:3))
                c = k < 0 ? conj(b[1-k,1+mod(-l,13)]) : b[1+k,1+mod(l,13)]
                z[1+abs(k),1+mod(l,6)] += c
            end
            @test maximum(abs,a-z) < 5e-14
        end
    end
end

@testset "Fields, diagnostics and stepping" begin
    box = B.PeriodicBoxDomain{2,Float64}((2pi,2pi),(7,7),0.8,1.0,2.0)
    f(x,y) = 0.8 + 0.12sin(2x-y)
    p = VariableBedHOSProblem(box; bathymetry=f, depth=box.depth)
    @test B.domain(p) == box
    @test B.surface_representation(p) == B.GraphSurface()
    @test occursin("M_b=2",sprint(show,p))
    @test bathymetry(p,0.24,0.76) ≈ f(0.24,0.76)
    u = sample(p)
    x,y,η = surface_nodes(p,u)
    @test bathymetry(p) ≈ f.(x,y)
    @test η == surface_elevation(p,u)
    @test volume(p,u) ≈ 0.8*(2pi)^2+excess_volume(p,u)
    @test surface_potential(p,u) ≈ physical!(similar(η),p,u.psi)
    @test spectrum!(similar(u.eta),p,η) ≈ u.eta
    @test length(momentum(p,u)) == 2
    @test dirichlet_neumann(p,u) ≈ physical!(similar(η),p,residual(p,u).eta)
    @test maximum(abs,normal_velocity(p,u)) <= maximum(abs,dirichlet_neumann(p,u))
    @test diagnostics(p,u).min_depth ≈ minimum(f.(x,y)+η)
    @test diagnostics(p,u).energy == energy(p,u)
    @test diagnostics(p,u).finite
    q = deepcopy(p)
    @test q.core.busy !== p.core.busy
    @test energy(q,u) == energy(p,u)
    @test peak_period(p,u) > 0
    @test W.components(reverse_flow!(reverse_flow!(copy(u),p),p)) == W.components(u)
    reset_counts!(p)
    @test rhs_evaluations(p) == transform_counts(p).forward == 0
    saved = copy(u)
    r = time_reversal_check(u,p,0.1; step=0.01,method=W.LawsonRK4())
    @test r.return_error < 1e-11
    @test abs(r.energy_drift) < 1e-11
    @test iszero(r.volume_drift)
    @test W.components(u) == W.components(saved)
    @test rhs_evaluations(p) > 0 && transform_counts(p).forward > 0
    v = copy(u)
    s = W.TimeStepper(p,u;method=W.LawsonRK4())
    step!(v,p,0.01,s)
    @test W.current_time(s) ≈ 0.01
    @test_throws ArgumentError step!(v,q,0.01,s)
    step!(u,p,0.01)
    @test W.components(u) == W.components(v)
    r = evolve!(u,p,(0.01,0.06);step=0.01,stop_after=2,method=W.LawsonRK4())
    @test_throws ArgumentError evolve!(u,VariableBedHOSProblem(box;bathymetry=0.8),r.restart)
    @test evolve!(u,p,r.restart).time ≈ 0.06
    @test evolve!(v,p,0.05;step=0.01,method=W.LawsonRK4()).time ≈ 0.05
    @test u.eta ≈ v.eta && u.psi ≈ v.psi
    @test evolve!(v,p,0.02;rtol=1e-7).time == 0.02
    @test diagnostics(p,v).finite
    v.psi[2] = Inf
    @test !diagnostics(p,v).finite
end

@testset "Inputs, dimensions and disjoint spectra" begin
    d = grid(Float64,1,9)
    for bad in (-1,0,Inf,NaN,x -> -cos(x))
        @test_throws ArgumentError VariableBedHOSProblem(d;bathymetry=bad)
    end
    for kw in ((;bottom_order=0),(;order=0),(;depth=-1),(;depth=Inf),
               (;gravity=NaN),(;density=0),(;viscosity=-1),(;surface_tension=Inf))
        @test_throws ArgumentError VariableBedHOSProblem(d;bathymetry=1,kw...)
    end
    @test_throws DimensionMismatch VariableBedHOSProblem(d;bathymetry=ones(10))
    for args in ((-1,1,0),(1,-1,0),(1,1,-1),(NaN,1,0),(1,1,Inf))
        @test_throws ArgumentError visco_potential_damping(args...)
    end
    @test_throws ArgumentError visco_potential_damping(1,1,1;gravity=0)
    @test_throws ArgumentError visco_potential_damping(1,1,1;surface_tension=-1)
    a = [1+0.1sin(2pi*j/9) for j in 0:8]
    p = VariableBedHOSProblem(d;bathymetry=a,viscosity=1e-6)
    a[2] = 4
    @test bathymetry(p)[2] != 4
    bathymetry(p)[1] = 0
    @test bathymetry(p)[1] == 1
    u = sample(p)
    for op in (dirichlet_neumann!,surface_velocity!,bed_potential!)
        @test_throws ArgumentError op(u.eta,p,u)
        @test_throws ArgumentError op(u.psi,p,u)
        @test_throws DimensionMismatch op(zeros(ComplexF64,4),p,u)
    end
    @test_throws ArgumentError rhs!(u,p,u)
    @test_throws ArgumentError time_reversal_check(u,p,1)
    @test_throws ArgumentError evolve!(u,p,1;step=0.1,adaptive=true)
    @test_throws ArgumentError evolve!(u,p,1;step=0.1,rtol=1e-4)
    @test_throws ArgumentError W.TimeStepper(p,u;method=W.Relaxation(W.LawsonRK4()))
end

# The ±1 pair in a five-node band is closed under projected first
# scattering by cos(2x). Its even combination has the eigenvalue below.
function ripple_mode(t)
    p = VariableBedHOSProblem(grid(Float64,1,5); order=1, bottom_order=1, depth=1,
                              bathymetry=x -> 1-cos(2x)/8, gravity=1)
    u = WaveState(p)
    u.eta[2] = 1/32
    evolve!(u,p,t;step=1/128,method=W.LawsonRK4())
    [u.eta[2],u.psi[2]]
end
function ripple_exact(t)
    ω = sqrt(tanh(1)+1/(16cosh(1)^2))
    [cos(ω*t),-sin(ω*t)/ω] ./ 32
end

function still(t)
    p = VariableBedHOSProblem(grid(Float64,1,7); bathymetry=x -> 1-cos(2x)/2)
    u = WaveState(p)
    evolve!(u,p,t;step=1/16,method=W.LawsonRK4())
    W.components(u)
end

function capillary(T)
    p = VariableBedHOSProblem(grid(T,1,7); bathymetry=1, gravity=1, order=1,
                              surface_tension=1//4)
    u = WaveState(p)
    u.eta[2] = T(1)/16
    p,u
end
function capillary_exact(T,t)
    ω = sqrt(T(5)/4*tanh(one(T)))
    η,ψ = zeros(Complex{T},4),zeros(Complex{T},4)
    η[2] = cos(ω*T(t))/16
    ψ[2] = -5sin(ω*T(t))/(64ω)
    η,ψ
end

function capillary_step(t)
    p,u = capillary(Float64)
    step!(u,p,t)
    W.components(u)
end

@testset "WaterWaveTestSuite solver contract" begin
    times = (1//8,1//2)
    extra = (variable_bed=S.check_solution(times,ripple_mode,ripple_exact;atol=1e-12),
             well_balanced=S.check_solution(times,still,_ -> (zeros(4),zeros(4));atol=0),
             surface_tension=S.check_solution(times,
                 capillary_step,
                 t -> capillary_exact(Float64,t);atol=1e-14))
    r = S.check_solver(capillary; times, atol=T -> 500eps(T),
                       observe=(p,u) -> W.components(u), exact=capillary_exact,
                       known=(energy=5pi/512,excess_volume=0.0,volume=2pi,momentum=0.0),
                       precision_types=types, extra)
    if !S.passed(r)
        show(stdout,MIME"text/plain"(),r)
    end
    @test S.passed(r)
end

@testset "Audit A: viscous default, wetness, reversal, Bool and extreme damping" begin
    d9 = PeriodicDomain(9, 2pi)
    pv = VariableBedHOSProblem(d9; bathymetry=1, viscosity=1e-6, order=1)
    u = WaveState(pv); u.eta[2] = 0.01
    # Viscous default integrator (LawsonDP54) works for adaptive, fixed, TimeStepper and restart.
    @test evolve!(copy(u), pv, 0.1).time ≈ 0.1
    @test evolve!(copy(u), pv, 0.1; step=0.01).time ≈ 0.1
    s = W.TimeStepper(pv, copy(u))
    step!(copy(u), pv, 0.01, s)
    @test W.current_time(s) ≈ 0.01
    u_r = copy(u)
    pau = evolve!(u_r, pv, 0.1; step=0.01, stop_after=3)
    @test evolve!(u_r, pv, pau.restart).time ≈ 0.1
    # Damped problem forbids problem-aware reverse_flow!.
    @test_throws ArgumentError reverse_flow!(copy(u), pv)
    # Dry water column rejected at entry and after stepping.
    q = VariableBedHOSProblem(d9; bathymetry=1, gravity=1, order=1)
    ydry = WaveState(q, fill(-1.0, 9), zeros(9))
    @test_throws DomainError evolve!(copy(ydry), q, 0.1)
    @test_throws DomainError W.TimeStepper(q, ydry)
    zdry = WaveState(q); zdry.psi[2] = -1.0
    @test_throws DomainError evolve!(zdry, q, 1.0; step=0.01)
    # Bool inputs, underflowing negative Float32 values and NaN coordinates rejected.
    @test_throws ArgumentError VariableBedHOSProblem(d9; bathymetry=true)
    @test_throws ArgumentError VariableBedHOSProblem(PeriodicDomain(8, 2pi); bathymetry=fill(true, 8))
    @test_throws ArgumentError VariableBedHOSProblem(d9; bathymetry=x -> true)
    @test_throws ArgumentError VariableBedHOSProblem(d9; bathymetry=1, viscosity=true)
    @test_throws ArgumentError VariableBedHOSProblem(d9; bathymetry=1, surface_tension=true)
    @test_throws ArgumentError VariableBedHOSProblem(PeriodicDomain(9, 2f0*Float32(pi)); bathymetry=1f0, viscosity=-1e-80)
    @test_throws ArgumentError VariableBedHOSProblem(PeriodicDomain(9, 2f0*Float32(pi)); bathymetry=1f0, surface_tension=-1e-80)
    @test_throws ArgumentError visco_potential_damping(true, 1, 0.001)
    @test_throws ArgumentError step!(copy(u), q, true)
    @test_throws ArgumentError evolve!(copy(u), q, true; step=0.125)
    @test_throws ArgumentError bathymetry(q, NaN)
    @test_throws ArgumentError bathymetry(q, true)
    # Overflow/underflow-safe visco_potential_damping.
    @test isapprox(visco_potential_damping(1e-200, 1e-200, 1e-6; gravity=1), 3.5355339059327378e46; rtol=1e-12)
    @test isapprox(visco_potential_damping(1e-200, 1.0, 1e-6; gravity=1), 3.5355339059327378e-104; rtol=1e-12)
    @test_throws DomainError visco_potential_damping(1e155, Inf, 1.0)
end

end
