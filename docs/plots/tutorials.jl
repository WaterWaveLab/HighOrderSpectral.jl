# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# The four experiments in the manual, with extra output times for the figures.
# Use the tutorial's own differentiated maps for the two step lengths.
using HighOrderSpectral
using LinearAlgebra: norm
include("../examples/tut_time_integrators.jl")

const frames = 48
const period = 2pi
const positions = (0:329)/330  # Ten samples per cell on the 33-node line.
const credit = "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)"

function table(dir, name, columns, rows)
    open(joinpath(dir, name * ".csv"), "w") do io
        println(io, credit)
        println(io, columns)
        for row in rows
            @assert all(isfinite, row)
            println(io, join(row, ','))
        end
    end
end

# Evaluate the Fourier polynomial on a finer plotting grid. All the line
# problems below have odd sizes, so every positive harmonic has a partner.
function profile(a)
    [real(a[1]) + 2sum(real(a[j+1] * cispi(2j*x)) for j in 1:length(a)-1)
     for x in positions]
end

# The conformal train of Clamond and Dutykh (2018), with the common
# amplitude cutoff of West et al. (1987). Compare at the outward phase.
function trains(dir)
    errors = Vector{Float64}[]
    for m in (3, 5, 7)
        p = HOSProblem(PeriodicDomain(33, period); gravity=1, order=m)
        w = stokes_wave(p; steepness=0.1)
        T = period / w.speed
        run = evolve!(deepcopy(w.state), p, T; rtol=1e-10,
                      saveat=range(0, T; length=frames+1))
        a = w.state.eta
        @assert profile(a)[1:10:end] ≈ surface_elevation(p, w.state)
        rows = Tuple[]
        err = Float64[]
        for (t, u) in zip(run.sample_times, run.samples)
            ref = a .* cispi.(-2(t/T) .* (0:16))
            push!(err, norm(u.eta - ref) / norm(a))
            m == 7 && continue
            y = profile(u.eta)
            z = m == 3 ? profile(u.eta - ref) :
                profile(surface_velocity!(similar(a), p, u))
            append!(rows, ((t/T, x, eta, value) for (x, eta, value) in zip(positions, y, z)))
        end
        @assert last(err) ≈ norm(last(run.samples).eta - a) / norm(a)
        push!(errors, err)
        if m == 3
            table(dir, "order", "t,x,eta,residual", rows)
        elseif m == 5
            table(dir, "train", "t,x,eta,w", rows)
            table(dir, "harmonics", "k,amplitude", ((k, 2abs(a[k+1])) for k in 1:16))
        end
    end
    @assert errors[1][end] > errors[2][end] > errors[3][end]
    table(dir, "errors", "t,m3,m5,m7", zip(0:1/frames:1, errors...))
end

# Both grids see the same fields. Continue the short step of tut_stokes
# and measure the momentum change per unit length, with density one.
function momentum_change(dir)
    rows = Tuple[]
    h = 1e-4
    for n in (8, 9)
        x = period * (0:n-1)/n
        p = HOSProblem(PeriodicDomain(n, period); order=2, gravity=1)
        u = WaveState(p, cos.(4x)/64, cos.(x)+sin.(3x))
        start = momentum(p, u)
        for j in 0:100
            j > 0 && step!(u, p, h)
            change = (momentum(p, u) - start) / period
            if j == 1
                @assert abs(change/h - (n == 8 ? -3/32 : 0)) < (n == 8 ? 1e-3 : 1e-8)
            end
            push!(rows, (n, j*h, change))
        end
    end
    table(dir, "momentum", "n,t,change", rows)
end

function cubic(dir)
    x = period * (0:32)/33
    p = HOSProblem(PeriodicDomain(33, period); order=3, gravity=1)
    u = WaveState(p, cos.(x)/4, cos.(3x)/8)
    reset_counts!(p)
    v = rhs!(WaveState(p), p, u)
    @assert sum(transform_counts(p)) == 10 && abs(v.eta[1]) < 1e-14
    table(dir, "cubic", "x,eta,psi,rate",
          zip(positions, profile(u.eta), profile(u.psi), profile(v.eta)))
end

# The exact two-mode branch in the manual's resonance chapter. Follow a
# centred perturbation in the fast free direction over one candidate step,
# resolving its motion with many small steps. The separate radii use one step.
function collision(dir)
    B = 5e-7
    c = sqrt(1+B)
    e = sqrt(2B*(1+B)*(1+2B))
    p = HOSProblem(PeriodicDomain(5, period); order=2, gravity=1)
    u = WaveState(p)
    u.eta[2:3] .= (e/2, B/2)
    u.psi[2:3] .= (-im*e/(2c), -im*c*B/2)
    k1, k2 = profile([0, e/2]), profile([0, 0, B/2])
    @assert (k1+k2)[1:66:end] ≈ surface_elevation(p, u)
    table(dir, "pair", "x,k1,k2", zip(positions, k1, k2))

    times = range(0, ti_star; length=frames+1)
    function trajectory(delta)
        v = deepcopy(u)
        v.eta[3] += delta
        v.psi[3] += im*delta/sqrt(2)
        evolve!(v, p, ti_star; step=ti_star/(8frames), saveat=times).samples
    end
    d = 1e-7
    centre, plus, minus = trajectory.((0., d, -d))
    rows = Tuple[]
    for (t, a, b, f) in zip(times, centre, plus, minus)
        carrier = a.eta[2] / (e/2)
        fast = (b.eta[3] - f.eta[3]) / (2d)
        @assert abs(carrier - cis(-c*t)) < 1e-9
        @assert abs(fast - cis(sqrt(2)*t)) < 1e-4
        y, z = profile([0, carrier/2]), profile([0, 0, fast/2])
        append!(rows, ((t/ti_star, x, first, second) for (x, first, second) in zip(positions, y, z)))
    end
    table(dir, "encounter", "t,x,carrier,fast", rows)
    table(dir, "radii", "tuned,short", zip(ti_bad .- 1, ti_safe .- 1))
end

# JONSWAP (Hasselmann et al., 1973) with the adjustment of Dommermuth
# (2000). Retain the original clock through the accepted-step restart.
function sea(dir)
    p = HOSProblem(PeriodicDomain((65,17), (16pi,8pi)); depth=4, gravity=1, order=3)
    initial(s) = random_sea(p; peak_period=period, significant_height=0.1,
                            seed=19871212, spreading=s).state
    line, u = initial(nothing), initial(4)
    @assert all(v -> 4 * diagnostics(p,v).eta_rms ≈ 0.1, (line,u))
    opts = (; Ta=2period, period, saveat=range(0,4period; length=4frames+1))
    control = deepcopy(u)
    evolve!(control, p, 4period; Ta=2period, period)
    firstleg = evolve!(u, p, 4period; opts..., stop_after=20)
    lastleg = evolve!(u, p, firstleg.restart)
    @assert isequal(u.eta, control.eta) && isequal(u.psi, control.psi)
    times = vcat(firstleg.sample_times, lastleg.sample_times)
    @assert times ≈ opts.saveat
    fields = [surface_elevation(p, v) for v in vcat(firstleg.samples, lastleg.samples)]
    table(dir, "section", "restart,t,x,eta",
          ((firstleg.time/period, t/period, (i-1)/65, a[i,1])
           for (t,a) in zip(times,fields) for i in 1:65))
    table(dir, "sea", "t,x,y,eta",
          ((times[k]/period, (i-1)/65, (j-1)/17, fields[k][i,j])
           for k in 1:4:length(fields) for j in 1:17 for i in 1:65))
    table(dir, "long", "eta", ((z,) for z in surface_elevation(p,line)))
end

function measure(dir)
    for experiment in (trains, momentum_change, cubic, collision, sea)
        println("Sampling ", experiment)
        experiment(dir)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    # The Makefile supplies the plotting command. Pass the measurements
    # directly to it so repeated builds never pick up old snapshots.
    plot = isempty(ARGS) ? `python3 -B $(joinpath(@__DIR__, "tutorials.py"))` : Cmd(ARGS)
    mktempdir() do dir
        measure(dir)
        run(`$plot $dir`)
    end
end
