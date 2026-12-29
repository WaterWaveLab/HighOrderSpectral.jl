# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Each linear mode and the spatially uniform shear evolve exactly" begin
    for (ns, ls, modes) in (((17,), (3.7,), (3,)), ((12,9), (8.0,5.5), (2,-1))), h in (0.04,1.3,Inf)
        d = PeriodicDomain(ns,ls)
        p = HOSProblem(d; order=1, depth=h, gravity=4.5)
        k = (2pi .* modes) ./ ls
        κ = sqrt(sum(abs2,k))
        ω = sqrt(4.5κ*tanh(κ*h))
        I = CartesianIndex(map((m,n) -> mod(m,n)+1, modes, ns))
        for standing in (true, false)
            u = WaveState(p)
            u.eta[I] = 0.08-0.03im
            u.psi[I] = standing ? 0im : -im*4.5/ω*u.eta[I]
            u.eta[1] = 0.04
            u.psi[1] = -0.12
            a, b = u.eta[I], u.psi[I]
            initial_volume = excess_volume(p,u)
            expected_momentum = map(kj -> -2prod(ls)*kj*imag(conj(a)*b), k)
            @test all(isapprox.(momentum(p,u), expected_momentum; atol=8eps()))
            dt = 5.7
            step!(u,p,dt)
            @test u.eta[I] ≈ cos(ω*dt)*a + (ω/4.5)*sin(ω*dt)*b atol=64eps()
            @test u.psi[I] ≈ cos(ω*dt)*b - (4.5/ω)*sin(ω*dt)*a atol=64eps()
            @test excess_volume(p,u) == initial_volume
            @test u.psi[1] ≈ -0.12-4.5dt*0.04 atol=4eps()
            @test count(!iszero,u.eta) <= 2 && count(!iszero,u.psi) <= 2
        end
    end
end

function mixed_state(p)
    d = p.domain
    if length(d.sizes) == 1
        eta = sampled(x -> 0.025+0.12cos(x+0.2)+0.032sin(2x-0.4), d)
        psi = sampled(x -> 0.19sin(x-0.5)+0.041cos(3x+0.3), d)
    else
        eta = sampled((x,y) -> 0.025+0.12cos(x-y+0.2)+0.032sin(2y-0.4), d)
        psi = sampled((x,y) -> 0.19sin(x+2y-0.5)+0.041cos(2x-y+0.3), d)
    end
    WaveState(p, eltype(d).(eta), eltype(d).(psi))
end

function metric(p, a, b)
    prod(p.domain.lengths)*sum(p.domain.weights .* real.(conj.(a) .* b))
end

@testset "The truncated Hamiltonian generates both West rates in the Nyquist metric" begin
    symmetry_error = variation_error = 0.0
    for ns in ((8,), (6,6)), m in 1:5
        d = PeriodicDomain(ns, ntuple(_ -> 2pi,length(ns)))
        p = HOSProblem(d; order=m, depth=0.83, gravity=2.5)
        u = mixed_state(p)
        # Inject complex Nyquist-line data in 2D with a tangential phase.
        q = WaveState(p)
        v = WaveState(p)
        for (a, phase) in ((u,1.0),(q,2.1),(v,3.2))
            a.psi .+= spectrum!(similar(a.psi),p,
                [0.07sin(i*phase) for i in LinearIndices(ns)])
            a.eta .+= spectrum!(similar(a.eta),p,
                [0.05cos(i*phase) for i in LinearIndices(ns)])
        end
        flux = dirichlet_neumann!(similar(u.psi),p,u)
        testflux = dirichlet_neumann!(similar(q.psi),p,WaveState(u.eta,q.psi))
        symmetry = abs(metric(p,q.psi,flux)-metric(p,u.psi,testflux))
        symmetry_error = max(symmetry_error,symmetry)
        @test symmetry < 200eps()*prod(d.lengths)
        constant = WaveState(copy(u.eta),zero(u.psi))
        constant.psi[1] = 1
        @test all(iszero, dirichlet_neumann!(similar(u.psi),p,constant))
        du = rhs!(WaveState(p),p,u)
        @test iszero(du.eta[1])
        expected = metric(p,du.eta,v.psi)-metric(p,du.psi,v.eta)
        displaced(s) = energy(p,WaveState(u.eta+s*v.eta,u.psi+s*v.psi))
        # The centered six-point formula differentiates degree-six energy
        # polynomials exactly. The bound allows roundoff divided by the step.
        δ = 1/16
        D1(j) = displaced(j*δ)-displaced(-j*δ)
        derivative = (45D1(1)-9D1(2)+D1(3))/(60δ)
        variation_error = max(variation_error,abs(derivative-expected))
        @test abs(derivative-expected) < 40eps()*prod(d.lengths)/δ
    end
    @info "Absolute symmetry and Hamiltonian variation discrepancies" symmetry_error variation_error
end

@testset "Velocity truncation retains its analytic mean flux defect" begin
    d = PeriodicDomain(24,2pi)
    a,b = 0.3,0.4
    for m in 1:7
        p = HOSProblem(d; order=m, truncation=DommermuthYue())
        u = WaveState(p)
        u.eta[2] = a/2
        u.psi[1+m] = b/2
        du = rhs!(WaveState(p),p,u)
        @test abs(du.eta[1] + b*m*(a/2)^m) < 30eps()*b*m
        @test iszero(dirichlet_neumann!(similar(u.psi),p,u)[1])
    end
end

@testset "The full outer products reproduce every retained velocity-truncated rate" begin
    # With ψ=b cos(Mx), shifts by fewer than M copies of η=a cos(x)
    # leave the positive travelling harmonic positive. Its vertical
    # velocity is the finite expansion of M b exp(iMx)/(1-iη_x).
    a,b = 0.18,0.23
    for m in (1,2,3,5)
        d = PeriodicDomain(2m,2pi)
        p = HOSProblem(d; order=m, gravity=1, truncation=DommermuthYue())
        u = WaveState(p,sampled(x -> a*cos(x),d),sampled(x -> b*cos(m*x),d))
        du = rhs!(WaveState(p),p,u)
        samples = 16m+1
        angles = [2pi*j/samples for j in 0:samples-1]
        rates = map(angles) do x
            slope, grad = -a*sin(x), -m*b*sin(m*x)
            w = real(m*b*cis(m*x)*sum((im*slope)^j for j in 0:m-1))
            ((1+slope^2)*w-slope*grad, -a*cos(x)+((1+slope^2)*w^2-grad^2)/2)
        end
        for (component, spectrum) in enumerate((du.eta,du.psi)), k in 0:m
            coefficient = sum(r[component]*cis(-k*x) for (r,x) in zip(rates,angles))/samples
            expected = k == m ? 2real(coefficient) : coefficient
            @test abs(spectrum[k+1]-expected) < 32eps()*samples
        end
    end
end

@testset "The West vector field preserves horizontal momentum on a translation-invariant band" begin
    for ns in ((9,),(7,5)), m in (2,3,5)
        p = HOSProblem(PeriodicDomain(ns,ntuple(_ -> 2pi,length(ns))); order=m, depth=1.1)
        u = mixed_state(p)
        du = rhs!(WaveState(p),p,u)
        # An odd grid retains both independent signs of its last harmonic.
        for a in eachindex(ns)
            k = [p.domain.modes[a][I[a]] for I in CartesianIndices(u.eta)]
            residual = metric(p,du.eta,im.*k.*u.psi)+metric(p,u.eta,im.*k.*du.psi)
            @test abs(residual) < 40eps()*prod(p.domain.lengths)
        end
    end
end

function time_errors()
    d = PeriodicDomain(24,2pi)
    p = HOSProblem(d; order=3, depth=0.9, gravity=2.5)
    solutions = WaveState[]
    drifts = Float64[]
    for n in (64,128,256,1024)
        u = mixed_state(p)
        mass = excess_volume(p,u)
        H = energy(p,u)
        peak_drift = 0.0
        for j in 1:n
            step!(u,p,1.6/n)
            if j % (n÷64) == 0
                peak_drift = max(peak_drift,abs(energy(p,u)-H))
            end
        end
        @test excess_volume(p,u) == mass
        push!(drifts,peak_drift)
        push!(solutions,u)
    end
    ref = pop!(solutions)
    errors = [max(maximum(abs,v.eta-ref.eta),maximum(abs,v.psi-ref.psi)) for v in solutions]
    errors, drifts[1:3]
end

@testset "Lawson RK4 gives fourth-order state and Hamiltonian accuracy at fixed time" begin
    errors, drifts = time_errors()
    @info "Fixed-time state errors and peak energy drift" errors drifts
    # A halved step gives a factor of sixteen in the asymptotic regime.
    # The interval of one half order allows the next truncation term.
    @test all(r -> 3.5 < r < 4.5, log2.(errors[1:2]./errors[2:3]))
    @test all(r -> 3.5 < r < 4.5, log2.(drifts[1:2]./drifts[2:3]))
end

@testset "A nonfinite endpoint raises an error before the state is replaced" begin
    p = HOSProblem(PeriodicDomain(12,2pi))
    u = WaveState(p)
    u.psi[3] = floatmax()
    original = copy(u.psi)
    @test step!(u,p,0).psi == original
    @test_throws DomainError step!(u,p,1)
    @test u.psi == original && all(iszero,u.eta)
end
