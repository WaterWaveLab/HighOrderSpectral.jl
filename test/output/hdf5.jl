# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

next_step(r) = hasproperty(r.steps,:next) ? r.steps.next : r.steps.h

same_bits(a, b) = typeof(a) === typeof(b) && size(a) == size(b) &&
                   reinterpret(UInt8, vec(a)) == reinterpret(UInt8, vec(b))
same_state(a, b) = same_bits(a.eta, b.eta) && same_bits(a.psi, b.psi)
copy_state(u) = WaveState(copy(u.eta), copy(u.psi))

# A single oblique wave generates up to its third harmonic in the flat
# potential. The two higher harmonics lie outside the state band.
function harmonic(p, phase)
    d = p.domain
    T = eltype(d)
    k = ntuple(i -> (i == 1 ? 1 : -1) * ((d.sizes[i]-1) ÷ 2), length(d.sizes))
    angle = [T(phase) + 2T(pi)*sum(k[a]*T(I[a]-1)/d.sizes[a] for a in eachindex(k))
             for I in CartesianIndices(d.sizes)]
    amplitude, potential = T(0.09), T(0.11)
    eta = amplitude .* cos.(angle)
    wave = potential .* sin.(angle)
    psi = T(0.03125) .+ wave
    wavenumber = sqrt(sum((2T(pi)*k[a]/d.lengths[a])^2 for a in eachindex(k)))
    symbol(n) = n*wavenumber*tanh(n*wavenumber*p.depth)
    second = @. -eta * symbol(1) * wave
    third = @. -eta * symbol(2) * second - eta^2 * wavenumber^2 * wave / 2
    WaveState(p, eta, psi), psi + second + third
end

@testset "Native spectra and physical HOSM fields survive HDF5" begin
    mktempdir() do dir
        errors = Dict(Float32 => 0.0, Float64 => 0.0)
        for T in (Float32, Float64), ns in ((8,), (9,), (8,6), (7,5), (7,6), (8,5))
            d = PeriodicDomain(ns, ntuple(i -> T(2pi*i), length(ns)); T)
            p = HOSProblem(d; order=3, depth=isodd(first(ns)) ? Inf : T(0.75),
                           truncation=isodd(last(ns)) ? West() : DommermuthYue())
            waves = [harmonic(p, a) for a in (0.17, 0.49)]
            seed = typemax(UInt64) - 12
            native = joinpath(dir, "state.h5")
            save_state(native, p, waves[1][1]; time=T(0.125), seed, generator="Xoshiro")
            c = load_state(native)
            @test same_state(c.state, waves[1][1])
            @test c.time === T(0.125)
            @test c.attributes.seed === seed && c.attributes.generator == "Xoshiro"
            @test c.problem.domain.sizes == ns && c.problem.domain.lengths === d.lengths
            @test c.problem.order == p.order && c.problem.truncation === p.truncation
            @test (c.problem.depth, c.problem.gravity) === (p.depth, p.gravity)
            h5open(native) do f
                @test attrs(f)["package_version"] == string(pkgversion(HighOrderSpectral))
                @test attrs(f["domain"])["strict_band"] == all(isodd, ns)
                @test size(f["state/eta_real"]) == (reverse(d.spectral_size)..., 1)
            end

            times = [0.1, 0.2]
            open_record(native, p; seed) do w
                for (t, (u,_)) in zip(times, waves)
                    record!(w, t, u)
                end
            end
            @test same_state(load_state(native; sample=1).state, waves[1][1])
            @test same_state(load_state(native).state, waves[2][1])
            @test load_state(native).time === times[2]
            @test_throws ArgumentError load_state(native; sample=3)

            hosm = joinpath(dir, "fields.h5")
            w = open_record(hosm, p; layout=:hosm)
            for (t, (u, _)) in zip(times, waves)
                before = copy_state(u)
                record!(w, t, u)
                @test same_state(u, before)
            end
            close(w)
            @test !isopen(w)
            @test_throws ArgumentError record!(w, 1, waves[1][1])
            @test_throws ArgumentError load_state(hosm)
            h5open(hosm) do f
                nx, ny = ns[1], length(ns) == 2 ? ns[2] : 1
                # These are Julia dimensions. A C reader sees (nx,ny) and (nt,nx,ny).
                @test size(f["grid/x"]) == size(f["grid/y"]) == (ny, nx)
                x = (0:nx-1) .* (d.lengths[1]/nx)
                y = length(ns) == 2 ? (0:ny-1) .* (d.lengths[2]/ny) : T[0]
                @test same_bits(read(f, "grid/x"), [xi for yi in y, xi in x])
                @test same_bits(read(f, "grid/y"), [yi for yi in y, xi in x])
                @test same_bits(read(f, "spatial_fields/time"), times)
                for (i, (u, phi)) in enumerate(waves)
                    for (name,z) in (("eta",u.eta), ("psi",u.psi))
                        ds = f["spatial_fields/"*name]
                        @test size(ds) == (ny, nx, length(times))
                        expected = physical!(zeros(T, ns), p, z)
                        @test same_bits(ds[:,:,i], permutedims(reshape(expected, nx, ny)))
                    end
                    values = f["spatial_fields/phi_z0"][:,:,i]
                    @test eltype(values) === T
                    error = maximum(abs, values - permutedims(reshape(phi, nx, ny)))
                    errors[T] = max(errors[T], error)
                    @test error < 16eps(T)
                end
            end
            if T === Float64 && ns == (8,5)
                python = Sys.which("python3")
                if !isnothing(python) && success(pipeline(`$python -B -c "import h5py, numpy"`; stderr=devnull))
                    reader = joinpath(@__DIR__, "interoperability.py")
                    @test success(pipeline(`$python -B $reader $native $hosm`; stdout=stdout, stderr=stderr))
                else
                    @info "Skipping the independent Python reader check because h5py is unavailable"
                end
            end
        end
        @info "Maximum absolute potential error against the cubic flat trace" binary32=errors[Float32] binary64=errors[Float64]
    end
end

@testset "Spectral bit patterns, precision policy and HOSM unit conversion" begin
    mktempdir() do dir
        path = joinpath(dir, "checkpoint.h5")
        for (T, U) in ((Float32,UInt32), (Float64,UInt64))
            p = HOSProblem(PeriodicDomain(7, T(4)); order=1)
            u = WaveState(p)
            tiny = nextfloat(zero(T))
            payload = reinterpret(T, reinterpret(U, T(NaN)) | U(0x5a))
            u.eta[1] = complex(-zero(T), tiny)
            u.psi[2] = complex(payload, -tiny)
            save_state(path, p, u; time=-zero(T))
            c = load_state(path)
            @test same_state(c.state,u)
            @test c.time === -zero(T)
            wrong = WaveState(zeros(Complex{T}, 2), zeros(Complex{T}, 2))
            @test_throws DimensionMismatch save_state(path, p, wrong; time=0)
            @test same_state(load_state(path).state,u)
            @test_throws ArgumentError save_state(path, p, u; time=BigFloat(1)/3)
        end
        original = read(path)
        for T in (Double64, BigFloat)
            p = HOSProblem(PeriodicDomain(8, T(4)); order=1)
            @test_throws ArgumentError save_state(path, p, WaveState(p); time=0)
            for layout in (:native, :hosm)
                @test_throws ArgumentError open_record(path, p; layout)
            end
            @test read(path) == original
        end
        p = HOSProblem(PeriodicDomain(8, 4.0); gravity=1, depth=0.5, order=1)
        u = WaveState(p)
        u.eta[1], u.psi[1] = 0.25, -0.5
        @test_throws ArgumentError open_record(path, p; layout=:hosm)
        @test_throws ArgumentError open_record(path, p; layout=:unknown)
        @test read(path) == original
        l, s = 39.24, 2.0
        open_record(path, p; layout=:hosm, length_scale=l, time_scale=s) do w
            record!(w, 0.75, u)
        end
        h5open(path) do f
            @test attrs(f)["depth"] == p.depth*l && attrs(f)["gravity"] == 9.81
            @test read(f, "grid/x")[1,2] == p.domain.lengths[1]*l/8
            @test read(f, "spatial_fields/time") == [0.75s]
            @test all(==(0.25l), read(f, "spatial_fields/eta"))
            @test all(==(-0.5l^2/s), read(f, "spatial_fields/psi"))
            @test same_bits(read(f,"spatial_fields/psi"), read(f,"spatial_fields/phi_z0"))
        end
    end
end

@testset "Coincident Nyquist and mean modes on the HOSM output grid" begin
    mktempdir() do dir
        for ns in ((8,), (8,6))
            d = PeriodicDomain(ns, ntuple(_ -> 2pi, length(ns)))
            p = HOSProblem(d; order=2, depth=0.7)
            alternating = [isodd(sum(Tuple(I) .- 1)) ? -1.0 : 1.0 for I in CartesianIndices(ns)]
            eta = @. 0.02 + 0.09 * alternating
            psi = 0.25 .* alternating
            u = WaveState(p, eta, psi)
            k = sqrt(sum(n -> (n÷2)^2, ns))
            expected = @. psi - eta * k*tanh(k*p.depth) * psi
            path = joinpath(dir, "nyquist.h5")
            open_record(path, p; layout=:hosm) do w
                record!(w, 0.0, u)
            end
            h5open(path) do f
                phi = permutedims(f["spatial_fields/phi_z0"][:,:,1])
                @test maximum(abs, vec(phi) - vec(expected)) < 4eps()
            end
        end
    end
end

@testset "Interrupted trajectories follow the same accepted steps" begin
    mktempdir() do dir
        for T in (Float32, Float64)
            p = HOSProblem(PeriodicDomain(19, T(2pi)); order=3, gravity=1, depth=1.3)
            x = (0:18) .* (p.domain.lengths[1]/19)
            u0 = WaveState(p, @.(T(0.09)*cos(x)+T(0.03)*sin(3x)), @.(T(0.11)*sin(x)+T(0.02)*cos(2x)))
            fixed = (method=LawsonRK4(), step=T(0.037))
            adams = (method=LawsonAdamsBashforth(4), step=T(0.037))
            fsal = (method=LawsonDP54(), controller=H211b())
            relaxed = (method=Relaxation(LawsonCashKarp54()),)
            # The integrating-factor wrappers keep their own forces and clock.
            modified = (method=ModifiedLawson(LawsonCashKarp54(), 1),)
            hermite = (method=ModifiedLawson(LawsonDP54(), 2), controller=H211b())
            divided = (method=GeneralizedLawson(LawsonCashKarp54(), 2),)
            gauged = (method=MeanGauge(),)
            gauged_relaxed = (method=Relaxation(MeanGauge(ModifiedLawson(LawsonDP54(), 2))),)
            for (duration, options) in ((T(2.37), (;)), (-T(2.37), (;)), (T(1.7), fixed),
                                        (T(1.7), adams), (T(1.7), fsal), (T(1.7), relaxed),
                                        (T(1.7), modified), (T(1.7), hermite), (T(1.7), divided),
                                        (T(1.7), gauged), (-T(1.7), gauged_relaxed))
                whole, split = copy_state(u0), copy_state(u0)
                times = T[0, T(0.83)*duration]
                full = evolve!(whole, p, duration; options..., saveat=times)
                paused = evolve!(split, p, duration; options..., saveat=times, stop_after=4)
                @test paused.accepted == 4 && abs(paused.time) < abs(times[2])
                @test paused.sample_times == T[0]
                path = joinpath(dir, "resume.h5")
                if hasproperty(paused.restart.steps,:next)
                    @test isfinite(paused.restart.last_error) && abs(next_step(paused.restart)) > 0
                end
                save_state(path, p, split; time=paused.time, restart=paused.restart)
                disk = load_state(path)
                r = disk.attributes.restart
                @test isequal(r.last_error, paused.restart.last_error)
                @test (r.time.t,next_step(r),r.time.rest) ===
                      (paused.time,next_step(paused.restart),paused.restart.time.rest)
                resumed = evolve!(disk.state, disk.problem, r; saveat=times[2:end])
                @test same_state(whole, disk.state)
                @test same_state(full.samples[end], only(resumed.samples))
                @test resumed.time === full.time
                @test resumed.accepted + paused.accepted == full.accepted
                @test resumed.rejected + paused.rejected == full.rejected
                @test isequal(resumed.restart.last_error, full.restart.last_error)
                @test next_step(resumed.restart) === next_step(full.restart)
                if isempty(options) && T === Float64 && duration > 0
                    @info "Default adaptive restart" time=r.time.t compensation=r.time.rest next_step=next_step(r) previous_error=r.last_error accepted=full.accepted rejected=full.rejected
                end
            end
        end
    end
end

@testset "Restarting an oblique sea on a rectangular grid" begin
    mktempdir() do dir
        for T in (Float32, Float64)
            d = PeriodicDomain((9,6), (T(2pi),T(3pi)); T)
            p = HOSProblem(d; order=3, depth=0.8)
            u0, _ = harmonic(p, 0.23)
            u0.eta .*= T(0.3)
            u0.psi .*= T(0.3)
            for options in ((;), (method=LawsonRK4(), step=T(1/32)))
                whole, split = copy_state(u0), copy_state(u0)
                target = T(0.75)
                reference = evolve!(whole, p, target; options...)
                pause = evolve!(split, p, target; stop_after=4, options...)
                path = joinpath(dir, "oblique.h5")
                save_state(path, p, split; time=pause.time, restart=pause.restart)
                disk = load_state(path)
                finish = evolve!(disk.state, disk.problem, disk.attributes.restart)
                @test same_state(whole, disk.state)
                @test finish.time === reference.time
                @test (pause.accepted + finish.accepted, pause.rejected + finish.rejected) ==
                      (reference.accepted, reference.rejected)
            end
        end
    end
end


@testset "Restarts of wrapped methods at every history length, with relaxation and the adjustment" begin
    mktempdir() do dir
        # g/ω_p far from one: the two absolute tolerances differ by a factor near 18.
        p = HOSProblem(PeriodicDomain(24, 200.0); order=3, gravity=9.81, depth=40.0)
        x = (0:23) .* (200.0/24)
        k = 2pi/200
        ω = sqrt(9.81*k*tanh(40k))
        u0 = WaveState(p, @.(0.8*cos(k*x)+0.1*sin(2k*x)), @.((9.81/ω)*0.8*sin(k*x)+0.05*cos(3k*x)))
        P = peak_period(p, u0)
        span = 1.3P
        cases = ((method=ModifiedLawson(LawsonCashKarp54(), 2), stop=1),
                 (method=ModifiedLawson(LawsonCashKarp54(), 2), stop=2),
                 (method=GeneralizedLawson(LawsonCashKarp54(), 2), stop=1),
                 (method=GeneralizedLawson(LawsonCashKarp54(), 2), stop=2),
                 (method=ModifiedLawson(LawsonVerner(8), 1), stop=3),
                 (method=Relaxation(LawsonRK4()), stop=3, step=P/40),
                 (method=Relaxation(ModifiedLawson(LawsonCashKarp54(), 1)), stop=2),
                 (method=Relaxation(GeneralizedLawson(LawsonCashKarp54(), 1)), stop=3),
                 (method=LawsonCashKarp54(), stop=4, Ta=0.6P),
                 (method=ModifiedLawson(LawsonDP54(), 1), stop=4, Ta=0.6P))
        for c in cases
            options = (; method=c.method, (haskey(c, :step) ? (step=c.step,) : (;))...,
                       (haskey(c, :Ta) ? (Ta=c.Ta,) : (;))...)
            whole, split = copy_state(u0), copy_state(u0)
            full = evolve!(whole, p, span; options...)
            paused = evolve!(split, p, span; options..., stop_after=c.stop)
            path = joinpath(dir, "wrapped.h5")
            save_state(path, p, split; time=paused.time, restart=paused.restart)
            disk = load_state(path)
            r = disk.attributes.restart
            @test isequal(r.steps,paused.restart.steps) || all(k -> isequal(getproperty(r.steps,k),getproperty(paused.restart.steps,k)),propertynames(r.steps))
            @test (r.model.adjustment,r.time) === (paused.restart.model.adjustment,paused.restart.time)
            if hasproperty(paused.restart.steps,:next)
                @test r.steps.floors[2] / r.steps.floors[1] ≈ 9.81 * P / (2pi) rtol=1e-12
            end
            resumed = evolve!(disk.state, disk.problem, r)
            @test same_state(whole, disk.state)
            @test resumed.time === full.time
            @test (resumed.accepted + paused.accepted, resumed.rejected + paused.rejected) ==
                  (full.accepted, full.rejected)
        end
    end
end

@testset "Schema one retains the wave and explicitly declines incompatible histories" begin
    mktempdir() do dir
        p = HOSProblem(PeriodicDomain(16, 2pi); order=2, gravity=1, depth=1.0)
        u, _ = harmonic(p, 0.3)
        paused = evolve!(u, p, 3.0; stop_after=3)
        path = joinpath(dir, "legacy.h5")
        save_state(path, p, u; time=paused.time, restart=paused.restart)
        h5open(path, "r+") do f
            attrs(f)["format"] = "HighOrderSpectral"
            HDF5.delete_attribute(f,"schema_version")
            attrs(f)["schema_version"] = Int32(1)
            HDF5.move_link(f,"domain",f,"problem")
        end
        disk = load_state(path)
        @test disk.attributes.legacy_restart === :incompatible_state_only
        @test !haskey(disk.attributes,:restart)
        @test same_state(disk.state,u) && disk.time == paused.time
    end
end
