# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The default absolute tolerances of `evolve!` come from the linear energy of
# the oscillating modes: a_η = rtol √(E/2g)/100 and a_ψ = a_η g/ω_p.

oscillating(u) = (e = copy(u.eta); e[1] = 0; e)

@testset "Default tolerances of a linear progressive wave" begin
    # In deep water with g = k = 1 the wave a cos x, a sin x has ω = 1, so
    # √(E/2g) is its root mean square elevation a/√2 and g/ω_p = 1.
    p = HOSProblem(PeriodicDomain(32, 2pi); order=3, depth=Inf, gravity=1.0)
    x = (0:31) .* (2pi/32)
    a = 0.01
    u = WaveState(p, a .* cos.(x), a .* sin.(x))
    P = peak_period(p, u)
    @test P ≈ 2pi
    tol = default_tolerances(p, u, 1e-6, P)
    @test tol[1] ≈ 1e-6 * (a/sqrt(2)) / 100 rtol=1e-12
    @test tol[2] ≈ tol[1] rtol=1e-12
    # At depth 1 the same elevation has ω_p² = tanh 1, and the potential
    # tolerance is larger by g/ω_p = 1/√(tanh 1).
    q = HOSProblem(PeriodicDomain(32, 2pi); order=3, depth=1.0, gravity=1.0)
    w = WaveState(q, a .* cos.(x), a/sqrt(tanh(1.0)) .* sin.(x))
    Q = peak_period(q, w)
    t = default_tolerances(q, w, 1e-6, Q)
    @test t[1] ≈ 1e-6 * (a/sqrt(2)) / 100 rtol=1e-12
    @test t[2] / t[1] ≈ 1/sqrt(tanh(1.0)) rtol=1e-12
end

@testset "A flat surface over moving water starts without stalling" begin
    p = HOSProblem(PeriodicDomain(32, 2pi); order=3, depth=Inf, gravity=1.0)
    x = (0:31) .* (2pi/32)
    u = WaveState(p, zeros(32), 0.1 .* sin.(x))
    ref = copy_state(u)
    r = evolve!(u, p, 1.0; rtol=1e-6, max_steps=5000)
    @test r.time == 1.0 && r.accepted < 100
    @test all(>(0), default_tolerances(p, ref, 1e-6, 2pi))
    evolve!(ref, p, 1.0; rtol=1e-12)
    @test maximum(abs.(u.eta .- ref.eta)) < 1e-7 * maximum(abs.(ref.eta))
end

@testset "The mean level leaves the steps unchanged" begin
    p = HOSProblem(PeriodicDomain(32, 2pi); order=3, depth=Inf, gravity=1.0)
    w = HOS.stokes_wave(p; steepness=0.1).state
    runs = map((0.0, 10.0, 1000.0)) do shift
        u = copy_state(w)
        u.eta[1] += shift
        r = evolve!(u, p, 10pi; rtol=1e-6)
        (u=u, accepted=r.accepted, rejected=r.rejected)
    end
    @test all(r -> (r.accepted, r.rejected) == (runs[1].accepted, runs[1].rejected), runs)
    ref = copy_state(w)
    evolve!(ref, p, 10pi; rtol=1e-12)
    errors = [maximum(abs.(oscillating(r.u) .- oscillating(ref))) for r in runs]
    @test maximum(errors) < 1e-9
    @test all(r -> oscillating(r.u) == oscillating(runs[1].u), runs)
    @test all(r -> r.u.psi[2:end] == runs[1].u.psi[2:end], runs)
end

@testset "The steps are the same in every system of units" begin
    # One Stokes wave of steepness 0.1 over five periods, in dimensionless
    # variables and in metres and seconds at two scales.
    counts = map(((2pi, 1.0), (200.0, 9.81), (2.0e4, 9.81))) do (L, g)
        p = HOSProblem(PeriodicDomain(32, L); order=3, depth=Inf, gravity=g)
        u = HOS.stokes_wave(p; steepness=0.1).state
        P = peak_period(p, u)
        r = evolve!(u, p, 5P; rtol=1e-6)
        (r.accepted, r.rejected)
    end
    @test all(==(counts[1]), counts)
end

@testset "Absolute tolerances given by the user" begin
    p = HOSProblem(PeriodicDomain(16, 200.0); order=2, depth=50.0, gravity=9.81)
    u = HOS.stokes_wave(p; steepness=0.05).state
    P = peak_period(p, u)
    one = evolve!(copy_state(u), p, P; atol=1e-9)
    @test one.restart.steps.floors[1] == 1e-9
    @test one.restart.steps.floors[2] ≈ 1e-9 * 9.81 * P / (2pi) rtol=1e-14
    two = evolve!(copy_state(u), p, P; atol=(1e-9, 3e-8))
    @test (two.restart.steps.floors[1], two.restart.steps.floors[2]) == (1e-9, 3e-8)
    @test_throws ArgumentError evolve!(copy_state(u), p, P; atol=(1e-9,))
    @test_throws ArgumentError evolve!(copy_state(u), p, P; atol=(-1.0, 1e-9))
    # The low-level step applies a number to both fields and accepts a pair.
    s = TimeStepper(p, LawsonCashKarp54())
    v = copy_state(u)
    first = adaptive_step!(v, p, P/32, s; atol=(1e-9, 3e-8), rtol=1e-6)
    @test first.error <= 1
    @test_throws ArgumentError adaptive_step!(copy_state(u), p, P/32, TimeStepper(p, LawsonCashKarp54());
                                              atol=(0.0, 1e-9), rtol=0.0)
end

@testset "Default tolerances check their arguments and keep the precision" begin
    p = HOSProblem(PeriodicDomain(16, 2pi); order=2, depth=Inf, gravity=1.0)
    u = WaveState(p)
    u.eta[2], u.psi[2] = 0.01, -0.01im
    @test_throws DimensionMismatch default_tolerances(p, WaveState(HOSProblem(PeriodicDomain(32, 2pi); order=2)), 1e-6, 2pi)
    @test_throws ArgumentError default_tolerances(p, u, -1e-6, 2pi)
    @test_throws ArgumentError default_tolerances(p, u, 1e-6, 0.0)
    @test_throws ArgumentError default_tolerances(p, u, 1e-6, Inf)
    for T in (Float32, Double64)
        q = HOSProblem(PeriodicDomain(16, 2T(pi); T); order=2, depth=T(Inf), gravity=1)
        v = WaveState(q)
        v.eta[2], v.psi[2] = T(1)/100, -im*T(1)/100
        @test default_tolerances(q, v, T(1)/10^6, 2T(pi)) isa Tuple{T,T}
    end
end

@testset "A raised level at rest keeps the exact mean potential" begin
    # With η ≡ 1 and ψ ≡ 0 every oscillating mode vanishes, the tolerances are
    # zero and the mean potential decreases exactly as −g t.
    p = HOSProblem(PeriodicDomain(16, 2pi); order=3, depth=Inf, gravity=1.0)
    u = WaveState(p, ones(16), zeros(16))
    @test default_tolerances(p, u, 1e-6, 2pi) == (0.0, 0.0)
    r = evolve!(u, p, 1.5; period=2pi)
    @test r.time == 1.5
    @test real(u.psi[1]) ≈ -1.5 atol=8eps()
    @test maximum(abs, u.eta[2:end]) == 0 && maximum(abs, u.psi[2:end]) == 0
end

@testset "A number means an elevation tolerance only in evolve!" begin
    p = HOSProblem(PeriodicDomain(16, 200.0); order=2, depth=Inf, gravity=9.81)
    u = HOS.stokes_wave(p; steepness=0.05).state
    P = peak_period(p, u)
    # In evolve! the potential receives atol g/ω_p; in adaptive_step! a number
    # applies to both fields, exactly as the pair (atol, atol).
    a = 1e-9
    pair = (a, a * 9.81 * P / (2pi))
    one = TimeStepper(p, LawsonCashKarp54()); two = TimeStepper(p, LawsonCashKarp54())
    v, w = copy_state(u), copy_state(u)
    s1 = adaptive_step!(v, p, P/32, one; atol=a, rtol=1e-6)
    s2 = adaptive_step!(w, p, P/32, two; atol=(a, a), rtol=1e-6)
    @test s1.error === s2.error && s1.taken === s2.taken && v.eta == w.eta && v.psi == w.psi
    r = evolve!(copy_state(u), p, P; atol=a, stop_after=1)
    @test (r.restart.steps.floors[1], r.restart.steps.floors[2]) == pair
end

@testset "The steps are the same in every system of units, at any depth and in two dimensions" begin
    function counts(L, g; steepness, depth_ratio=Inf, sizes=(32,), ratio=1)
        lengths = length(sizes) == 1 ? (L,) : (L, ratio*L)
        p = HOSProblem(PeriodicDomain(sizes, lengths); order=3, depth=depth_ratio*L/(2pi), gravity=g)
        u = HOS.stokes_wave(p; steepness).state
        P = peak_period(p, u)
        r = evolve!(u, p, 3P; rtol=1e-6)
        (r.accepted, r.rejected)
    end
    units = ((2pi, 1.0), (200.0, 9.81), (2.0e4, 9.81))
    for options in ((steepness=1e-4,), (steepness=0.1, depth_ratio=1.0), (steepness=0.08, sizes=(16, 8), ratio=1/2))
        c = [counts(L, g; options...) for (L, g) in units]
        @test all(==(c[1]), c)
    end
end
