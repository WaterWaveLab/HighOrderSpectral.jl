# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# See Hasselmann et al. (1973), Dommermuth (2000), Steele, Lea and Flood
# (2014), Vigna (2015) and Clamond and Dutykh (2013).
using HighOrderSpectral
using HDF5
rs_P = 2pi
rs_p = HOSProblem(PeriodicDomain((65,17),(16pi,8pi));
                  depth=4, gravity=1, order=3)
rs_make(s) = random_sea(rs_p; peak_period=rs_P, seed=19871212,
                        significant_height=0.1, spreading=s)
rs_line = rs_make(nothing)
@assert 4 * diagnostics(rs_p,rs_line.state).eta_rms ≈ 0.1
@assert all(iszero,rs_line.state.eta[:,2:end])
println("The long-crested field has significant height 0.1.")
##
rs_sea = rs_make(4)
@assert 4 * diagnostics(rs_p,rs_sea.state).eta_rms ≈ 0.1
@assert any(!iszero,rs_sea.state.eta[:,2:end])
println("Spreading changes direction at fixed variance.")
##
function rs_score(Ta)
    P = 2pi
    p = HOSProblem(PeriodicDomain(33,2pi); order=6, gravity=1)
    u = WaveState(p)
    u.eta[2],u.psi[2] = 0.05,-0.05im
    samples = range(18P,24P; length=193)
    r = evolve!(u,p,24P; Ta, period=P, rtol=1e-9,
                atol=1e-12, saveat=samples)
    free = bound = 0.0
    for m in 2:5, (field,weight) in ((:eta,1),(:psi,m))
        vals = [getproperty(v,field)[m+1] *
                (conj(v.eta[2])/abs(v.eta[2]))^m for v in r.samples]
        avg = sum(vals)/length(vals)
        free += weight*sum(abs2,vals .- avg)/length(vals)
        bound += weight*abs2(avg)
    end
    (; free,bound)
end
rs_fast = rs_score(nothing)
@assert rs_fast.free > rs_fast.bound/2
println("Abrupt fluctuation ", round(rs_fast.free; sigdigits=3))
##
rs_two, rs_four = rs_score.((2 * rs_P,4 * rs_P))
@assert rs_four.free < rs_two.free < rs_fast.free/100
@assert rs_four.free < rs_fast.free/1000
@assert rs_four.bound > rs_fast.bound/2
println("Adjusted fluctuation ", round(rs_four.free; sigdigits=3))
##
function rs_transit(L,n)
    p = HOSProblem(PeriodicDomain(n,L); depth=1, gravity=1, order=6)
    wave = solitary_wave(p; amplitude=0.12)
    start = copy(wave.state.eta)
    evolve!(wave.state,p,L/wave.speed; rtol=1e-8)
    @assert maximum(abs,wave.state.eta-start) < 1e-6*maximum(abs,start)
    wave.tail_estimate
end
@assert rs_transit(64.,193) < rs_transit(32.,129)/1000
mktempdir() do dir
    p, P, sea = rs_p, rs_P, rs_sea
    u = deepcopy(sea.state)
    part = evolve!(u,p,4P; Ta=2P, period=P, stop_after=20)
    path = joinpath(dir,"restart.h5")
    save_state(path,p,u; time=part.time, restart=part.restart,
               seed=sea.seed, generator=sea.generator)
    c = load_state(path)
    evolve!(c.state,c.problem,c.attributes.restart)
    evolve!(sea.state,p,4P; Ta=2P, period=P)
    bits(a,k) = reinterpret(UInt64,getproperty(a,k))
    @assert all(bits(sea.state,k)==bits(c.state,k) for k in (:eta,:psi))
    out = joinpath(dir,"fields.h5")
    open_record(out,p; layout=:hosm, length_scale=9.81,
                time_scale=1.) do w
        record!(w,4P,sea.state)
    end
    h5open(out,"r") do file
        fields = file["spatial_fields"]
        @assert all(k -> haskey(fields,k),("eta","psi","phi_z0","time"))
        @assert only(read(fields["time"])) ≈ 4P
        @assert all(isfinite,read(fields["eta"]))
    end
end
println("Both transits passed. Restart reproduced both spectra bitwise.")
