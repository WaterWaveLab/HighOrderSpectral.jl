# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Measure compiled kernels with concrete arguments. A nested testset on
# Julia 1.10 can box the returned WaveState in the caller.
compiled_rhs_bytes(du,p,u) = @allocated rhs!(du,p,u)
compiled_step_bytes(u,p) = @allocated step!(u,p,0.05)

@testset "Usability, diagnostics, display, and guardrails" begin
    @testset "Compact and plain Base.show methods" begin
        d1 = PeriodicDomain(65, 2pi)
        d2 = PeriodicDomain((16, 12), (4pi, 2pi))
        s_d1 = sprint(show, d1)
        p_d1 = sprint(show, MIME("text/plain"), d1)
        p_d2 = sprint(show, MIME("text/plain"), d2)
        @test occursin("strict_band=true", s_d1)
        @test occursin("strict odd band", p_d1)
        @test occursin("Nyquist mode retained", p_d2)
        @test length(p_d1) < 350

        prob = HOSProblem(d1; order = 4, depth = 2.0, gravity = 1.0)
        s_p = sprint(show, prob)
        p_p = sprint(show, MIME("text/plain"), prob)
        @test occursin("M=4", s_p) && occursin("West()", s_p)
        @test occursin("single-task workspace", p_p)
        @test length(p_p) < 450

        w = stokes_wave(prob; steepness = 0.1)
        s_u = sprint(show, w.state)
        p_u = sprint(show, MIME("text/plain"), w.state)
        @test occursin("mean_eta=", s_u)
        @test occursin("all finite", p_u)
        @test length(p_u) < 300

        bad = deepcopy(w.state)
        bad.eta[2] = NaN
        @test occursin("NONFINITE", sprint(show, bad))
        @test occursin("NONFINITE", sprint(show, MIME("text/plain"), bad))

        @test sprint(show, ModifiedLawson(LawsonCashKarp54(), 0)) == "ModifiedLawson(LawsonCashKarp54(), 0)"
        @test sprint(show, GeneralizedLawson(LawsonCashKarp54(), 1)) == "GeneralizedLawson(LawsonCashKarp54(), 1)"
        @test sprint(show, MeanGauge(LawsonCashKarp54())) == "MeanGauge(LawsonCashKarp54())"
        @test sprint(show, MeanGauge(ModifiedLawson(LawsonCashKarp54(), 2))) == "MeanGauge(ModifiedLawson(LawsonCashKarp54(), 2))"
        @test occursin("Relaxation(LawsonCashKarp54())", sprint(show, Relaxation(LawsonCashKarp54())))

        out = evolve!(deepcopy(w.state), prob, 2pi; method = Relaxation(ModifiedLawson(LawsonCashKarp54(), 0)))
        @test occursin("TimeStepper at t =", sprint(show, out.stepper))
        @test occursin("Relaxation", sprint(show, MIME("text/plain"), out.stepper))
        @test occursin("EvolutionRestart at t =", sprint(show, out.restart))
        @test occursin("towards t =", sprint(show, MIME("text/plain"), out.restart))

        out_ramp = evolve!(deepcopy(w.state), prob, 2pi; Ta = pi, period = 2pi)
        @test out_ramp.restart.model.adjustment.Ta == Float64(pi)
        @test out_ramp.stepper.problem.model.adjustment.Ta == Float64(pi)

    end

    @testset "diagnostics in 1D, 2D, even/odd, generic precision, and nonfinite" begin
        # 1D odd cosine wave: exact analytic extrema, rms, slope, shares
        p1 = HOSProblem(PeriodicDomain(33, 2pi); order = 3, depth = Inf, gravity = 1.0)
        x = (0:32) .* (2pi / 33)
        a = 0.04
        u1 = WaveState(p1, a .* cos.(x), zero(x))
        d1 = diagnostics(p1, u1)
        @test d1.finite
        @test d1.strict_band
        @test isapprox(d1.eta_max, a; atol = 1e-14)
        @test isapprox(d1.eta_min, -a * cos(pi / 33); atol = 1e-13)
        @test isapprox(d1.eta_rms, a / sqrt(2); atol = 1e-14)
        @test isapprox(d1.max_slope, a * sin(8 * 2pi / 33); atol = 1e-13)
        @test abs(d1.excess_volume) < 1e-14
        @test isapprox(d1.energy, energy(p1, u1); atol = 1e-15)
        @test d1.nyquist_share == 0.0
        @test d1.upper_band_share < 1e-28

        # Upper-quarter band mode (mode 14 on N=33, K=16 -> 4*14 >= 3*16)
        u_hi = WaveState(p1)
        u_hi.eta[15] = 0.01
        d_hi = diagnostics(p1, u_hi)
        @test isapprox(d_hi.upper_band_share, 1.0; atol = 1e-14)
        @test d_hi.nyquist_share == 0.0

        # Even grid with Nyquist energy
        pe = HOSProblem(PeriodicDomain(32, 2pi); order = 3, depth = Inf, gravity = 1.0)
        ue = WaveState(pe)
        ue.eta[2] = 0.02
        ue.eta[17] = 0.02
        de = diagnostics(pe, ue)
        @test !de.strict_band
        @test de.nyquist_share > 0.0
        @test de.upper_band_share >= de.nyquist_share

        # 2D oblique wave slope check
        p2 = HOSProblem(PeriodicDomain((17, 17), (2pi, 2pi)); order = 2, depth = 1.0, gravity = 1.0)
        xs = (0:16) .* (2pi / 17)
        eta2 = [0.02 * cos(xi + 2 * yj) for xi in xs, yj in xs]
        u2 = WaveState(p2, eta2, zero(eta2))
        d2 = diagnostics(p2, u2)
        @test d2.finite && d2.strict_band
        @test d2.nyquist_share == 0.0
        @test isapprox(d2.max_slope, 0.02 * hypot(1.0, 2.0); rtol = 5e-2)
        @test length(d2.momentum) == 2

        # Nonfinite state returns finite=false without throwing
        u_bad = deepcopy(u1)
        u_bad.psi[3] = Inf
        d_bad = diagnostics(p1, u_bad)
        @test !d_bad.finite
        @test isnan(d_bad.energy) && isnan(d_bad.max_slope) && isnan(d_bad.momentum[1])

        # Float32 precision preservation
        p32 = HOSProblem(PeriodicDomain(17, Float32(2pi); T = Float32); order = 2, depth = Float32(Inf), gravity = Float32(1))
        u32 = stokes_wave(p32; steepness = Float32(0.05)).state
        d32 = diagnostics(p32, u32)
        @test d32.eta_max isa Float32 && d32.energy isa Float32 && d32.upper_band_share isa Float32
    end

    @testset "time_reversal_check non-mutation, accuracy, and guardrails" begin
        p = HOSProblem(PeriodicDomain(33, 2pi); order = 4, depth = Inf, gravity = 1.0)
        w = stokes_wave(p; steepness = 0.08)
        P = peak_period(p, w.state)
        orig_eta = copy(w.state.eta)
        orig_psi = copy(w.state.psi)

        z = time_reversal_check(w.state, p, 0.0)
        @test z.return_error == 0.0 && z.forward_accepted == 0

        c6 = time_reversal_check(w.state, p, 10P; rtol = 1e-6)
        c9 = time_reversal_check(w.state, p, 10P; rtol = 1e-9)
        @test w.state.eta == orig_eta && w.state.psi == orig_psi
        @test c6.return_error < 1e-6
        @test c9.return_error < 1e-9
        @test c9.return_error < c6.return_error / 100
        @test abs(c6.volume_drift) < 1e-14
        @test abs(c6.energy_drift) < 1e-6
        @test c6.momentum_drift < 1e-6

        cr = time_reversal_check(w.state, p, 5P; method = Relaxation(LawsonCashKarp54()), rtol = 1e-6)
        @test abs(cr.energy_drift) < 1e-13
        @test cr.return_error < 1e-7

        # Guardrails reject Ta, saveat, stop_after
        @test_throws ArgumentError time_reversal_check(w.state, p, P; Ta = P)
        @test_throws ArgumentError time_reversal_check(w.state, p, P; saveat = [P])
        @test_throws ArgumentError time_reversal_check(w.state, p, P; stop_after = 5)
    end

    @testset "Concurrent-use workspace guard and zero allocation" begin
        p = HOSProblem(PeriodicDomain(33, 2pi); order = 4, depth = 2.0, gravity = 1.0)
        u = stokes_wave(p; steepness = 0.08).state
        du = WaveState(p)
        rhs!(du, p, u)
        step!(u, p, 0.05)
        @test compiled_rhs_bytes(du,p,u) == 0
        @test compiled_step_bytes(u,p) == 0

        p.busy[] = true
        try
            err = try
                rhs!(du, p, u)
                nothing
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin("concurrent", lowercase(sprint(showerror, err)))
            @test_throws ArgumentError dirichlet_neumann!(zeros(ComplexF64, p.domain.spectral_size), p, u)
            @test_throws ArgumentError surface_velocity!(zeros(ComplexF64, p.domain.spectral_size), p, u)
        finally
            p.busy[] = false
        end
        # Normal evaluation resumes cleanly once released
        rhs!(du, p, u)
        @test all(isfinite, du.eta)
    end

    @testset "Actionable error messages include offending values" begin
        d = PeriodicDomain(33, 2pi)
        p = HOSProblem(d; order = 3, depth = 1.0, gravity = 1.0)
        for (fn, expected) in (
            (() -> HOSProblem(d; order = 0), "order=0"),
            (() -> stokes_wave(p; steepness = 0.1, mode = 99), "mode=99"),
            (() -> LawsonVerner(5), "got 5"),
            (() -> LawsonAdamsBashforth(2), "got 2"),
            (() -> Relaxation(LawsonCashKarp54(); frame = :bogus), ":bogus"),
            (() -> random_sea(p; peak_period = 1e-4, significant_height = 0.1, seed = 1), "Enlarge"),
        )
            err = try
                fn()
                nothing
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin(expected, sprint(showerror, err))
        end
    end
end
