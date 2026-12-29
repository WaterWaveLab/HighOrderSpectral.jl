# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function sampled(f, d)
    T = eltype(d)
    [f(ntuple(a -> T(I[a]-1) * d.lengths[a] / d.sizes[a], length(d.sizes))...)
     for I in CartesianIndices(d.sizes)]
end

@testset "Real transforms represent the normalized signed Fourier series" begin
    setprecision(BigFloat, 128) do
        for T in (Float32, Float64, BigFloat), ns in ((8,), (9,), (7,6), (8,5))
            d = PeriodicDomain(ns, ntuple(_ -> 2T(pi),length(ns)); T=T)
            p = HOSProblem(d; order=1)
            f = [T(mod(11i^2+7i, 31)-15)/16 for i in LinearIndices(ns)]
            f = reshape(f, ns)
            z = WaveState(p).eta
            spectrum!(z,p,f)
            # A direct sum in independent storage checks both the sign and
            # scale. Its roundoff allowance grows with the number of terms.
            reference = map(CartesianIndices(z)) do K
                sum(CartesianIndices(f)) do I
                    phase = sum(T((I[a]-1)*(K[a]-1)) / ns[a] for a in eachindex(ns))
                    f[I] * cispi(-2phase) / length(f)
                end
            end
            tol = 8length(f)*eps(T)
            @test maximum(abs, z-reference) < tol
            saved = copy(z)
            @test maximum(abs, physical!(similar(f),p,z)-f) < tol
            @test z == saved
        end
    end
end

@testset "Nyquist cosines have the continuous interpolant norm" begin
    d = PeriodicDomain((8,6), (2pi, 2pi))
    @test d.weights[1,1] == 1
    @test d.weights[2,2] == 2
    @test d.weights[5,2] == 1/2
    @test d.weights[2,4] == 1
    @test d.weights[5,4] == 1/4
    p = HOSProblem(d; order=1, gravity=1)
    u = WaveState(p)
    u.eta[end,4] = 1
    @test energy(p,u) ≈ prod(d.lengths)/8 rtol=2eps()

    # At h=log(3)/2, G₁(cos x)=(3/5)cos(2x) and the projection of
    # G₁(cos(2x)) is (3/5)cos(x). The second mode is Nyquist here.
    d1 = PeriodicDomain(4, 2pi)
    p1 = HOSProblem(d1; order=2, depth=log(3)/2)
    v = WaveState(p1)
    v.eta[2] = v.psi[2] = 1/2
    g = similar(v.eta)
    dirichlet_neumann!(g,p1,v)
    @test g ≈ [0,1/4,3/5] atol=24eps()
    v.psi .= (0,0,1)
    dirichlet_neumann!(g,p1,v)
    @test g ≈ [0,3/10,8/5] atol=24eps()
end

@testset "Invalid geometry and inconsistent states are rejected" begin
    @test_throws ArgumentError PeriodicDomain(1, 1.0)
    @test_throws ArgumentError PeriodicDomain(8, Inf)
    @test_throws ArgumentError PeriodicDomain((4,4,4),(1,1,1))
    d = PeriodicDomain(8, 2pi)
    @test_throws ArgumentError HOSProblem(d; depth=0)
    @test_throws ArgumentError HOSProblem(d; gravity=NaN)
    @test_throws ArgumentError HOSProblem(d; order=0)
    p = HOSProblem(d)
    u = WaveState(p)
    @test_throws ArgumentError rhs!(u,p,u)
    @test_throws DimensionMismatch spectrum!(u.eta,p,zeros(7))
end
