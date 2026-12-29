# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using HighOrderSpectral

# Timings exclude plan construction and compilation. All cases use a fixed
# pair of nonzero wave modes, at depth one with gravity one.
function benchmark(ns, m, truncation; repeats=7)
    d = PeriodicDomain(ns, ntuple(_ -> 2pi,length(ns)))
    p = HOSProblem(d; order=m, depth=1, gravity=1, truncation)
    u, du = WaveState(p), WaveState(p)
    if length(ns) == 1
        u.eta[2], u.eta[4] = 0.02+0.01im, 0.003im
        u.psi[3], u.psi[5] = 0.014im, 0.002-0.001im
    else
        u.eta[2,end], u.eta[4,3] = 0.02+0.01im, 0.003im
        u.psi[3,2], u.psi[5,end] = 0.014im, 0.002-0.001im
    end
    rhs!(du,p,u)
    reset_counts!(p)
    bytes = @allocated rhs!(du,p,u)
    counts = transform_counts(p)
    elapsed = [(@elapsed rhs!(du,p,u)) for _ in 1:repeats]
    sort!(elapsed)
    println(join((join(ns,"x"), m, nameof(typeof(truncation)), join(p.padded.sizes,"x"),
                  counts.forward, counts.backward, bytes, round(1e6first(elapsed);digits=1),
                  round(1e6elapsed[cld(repeats,2)];digits=1), repeats), ','))
    flush(stdout)
end

println("nodes,order,truncation,padded,forward,backward,allocated_bytes,min_us,median_us,samples")
for ns in ((4096,),(256,256)), m in (3,5), truncation in (West(),DommermuthYue())
    benchmark(ns,m,truncation)
    GC.gc()
end
