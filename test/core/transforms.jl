# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function rhs_counts(m,d,truncation)
    triangle = m*(m-1)÷2
    if truncation isa West
        m == 1 && return (0,0)
        m <= 3 && return (m+d+Int(m==3),triangle+d+1)
        return (m+2,triangle+2d+1)
    end
    m == 1 && return (2,2d+1)
    m == 2 && return (3,2d+4)
    (m+2,triangle+2d+2)
end

@testset "Increasing the working precision resolves errors below binary64 roundoff" begin
    function precise_rate(bits)
        setprecision(BigFloat,bits) do
            p = HOSProblem(PeriodicDomain(9,2BigFloat(pi)); order=5, depth=7//10)
            u, du = WaveState(p), WaveState(p)
            u.eta[2] = BigFloat(1)/16
            u.psi[3] = im*BigFloat(2)/11
            rhs!(du,p,u)
        end
    end
    a, b = precise_rate(128), precise_rate(256)
    err = max(maximum(abs,a.eta-b.eta),maximum(abs,a.psi-b.psi))
    @info "Maximum RHS discrepancy between 128 and 256 bits" absolute=Float64(err)
    @test err < 256*big(2.0)^(-127)
end

@testset "One evaluation uses the predicted numbers of forward and backward transforms" begin
    for ns in ((8,), (6,5)), truncation in (West(),DommermuthYue()), m in 1:8
        d = PeriodicDomain(ns, ntuple(_ -> 2pi,length(ns)))
        p = HOSProblem(d; order=m, depth=0.8, truncation)
        u = mixed_state(p)
        du = rhs!(WaveState(p),p,u)
        @test Tuple(transform_counts(p)) == rhs_counts(m,length(ns),truncation)
        reset_counts!(p)
        dirichlet_neumann!(du.eta,p,u)
        n = m-1
        expected = n==0 ? (0,0) : (n+length(ns)+Int(n>=2),n*(n+1)÷2+length(ns)+1)
        @test Tuple(transform_counts(p)) == expected
    end
end

allocated_rhs!(du,p,u) = @allocated rhs!(du,p,u)
allocated_step!(u,p) = @allocated step!(u,p,1/128)

@testset "Native real transforms reuse all storage in the RHS and time step" begin
    for T in (Float64,Float32), ns in ((16,), (8,6)), truncation in (West(),DommermuthYue()), m in (1,2,3,5)
        d = PeriodicDomain(ns, ntuple(_ -> 2T(pi),length(ns)); T=T)
        p = HOSProblem(d; order=m, truncation)
        u, du = mixed_state(p), WaveState(p)
        rhs!(du,p,u)
        step!(u,p,1/128)
        @test allocated_rhs!(du,p,u) == 0
        @test allocated_step!(u,p) == 0
    end
end

@testset "Native and arbitrary-precision transforms evolve the same spectra" begin
    setprecision(BigFloat,128) do
        worst = zero(BigFloat)
        for ns in ((9,), (6,5)), truncation in (West(),DommermuthYue())
            function evaluate(T)
                domain = PeriodicDomain(ns,ntuple(_ -> 2T(pi),length(ns)); T=T)
                p = HOSProblem(domain; order=4, depth=4//5, truncation)
                # Rational grid data give the same initial samples at both precisions.
                a = [T(mod(3i+1,11)-5)/64 for i in LinearIndices(ns)]
                b = [T(mod(5i+2,13)-6)/64 for i in LinearIndices(ns)]
                u = WaveState(p,a,b)
                du = rhs!(WaveState(p),p,u)
                w = surface_velocity!(similar(u.psi),p,u)
                h = energy(p,u)
                step!(u,p,1//128)
                (du.eta,du.psi,w,u.eta,u.psi,[h])
            end
            native, extended = evaluate(Float64), evaluate(BigFloat)
            for (a,b) in zip(native,extended)
                # Four orders of products and differentiation, at small band
                # width, should agree to a few dozen binary64 roundoffs.
                @test maximum(abs, a-b) < 80eps()*max(1,maximum(abs,b))
                worst = max(worst,maximum(abs,a-b))
            end
        end
        @info "Maximum discrepancy between binary64 and 128-bit arithmetic" absolute=Float64(worst)
    end
end
