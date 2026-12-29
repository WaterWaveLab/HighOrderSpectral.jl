# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# See West et al. (1987), Dommermuth and Yue (1987), Milder (1990) and
# Clamond, Dutykh and Mitsotakis (2024), Appendix B.
using HighOrderSpectral
using DoubleFloats: Double64
using LinearAlgebra: norm
import WaterWaveBase as WB
function zo_rate(m,tr)
    x = 2pi*(0:32)/33
    p = HOSProblem(PeriodicDomain(33,2pi); order=m,
                   gravity=1, truncation=tr)
    u = WaveState(p,cos.(x)/4,cos.(m*x)/8)
    v = WaveState(p)
    reset_counts!(p)
    rhs!(v,p,u)
    v.eta[1], transform_counts(p)
end
zo_zero, zo_counts = zo_rate(3,West())
@assert abs(zo_zero) < 1e-14
@assert zo_counts.forward + zo_counts.backward == 10
println("The cubic rate needs ten real transforms.")
##
function zo_return(m)
    p = HOSProblem(PeriodicDomain(33,2pi); order=m, gravity=1)
    w = stokes_wave(p; steepness=0.1)
    v = deepcopy(w.state)
    evolve!(v,p,2pi/w.speed; rtol=1e-10)
    norm(v.eta-w.state.eta)/norm(w.state.eta)
end
zo_err = zo_return.((3,5,7))
@assert zo_err[3] < zo_err[2] < zo_err[1]
println("Period errors ", round.(zo_err; sigdigits=3))
##
for m in (1,2,3,4,5,7)
    @assert first(zo_rate(m,DommermuthYue())) ≈ -m/8.0^(m+1)
end
println("The cubic velocity-only mean rate is ", -3/4096)
##
function zo_gain(K)
    ref = HOSProblem(PeriodicDomain(513,2pi); order=2, gravity=1)
    w = stokes_wave(ref; steepness=0.2)
    p = HOSProblem(PeriodicDomain(2K+1,2pi); order=6, gravity=1)
    u = WaveState(w.state.eta[1:K+1],w.state.psi[1:K+1])
    v = deepcopy(u)
    v.eta[113] += 5e-8
    gap() = sqrt(sum(2*(abs2(u.eta[j+1]-v.eta[j+1]) +
                         j*abs2(u.psi[j+1]-v.psi[j+1])) for j in 64:K))
    initial = gap()
    for i in 1:3072, a in (u,v)
        step!(a,p,2pi/(w.speed*1536))
    end
    spectrum = [sqrt(2*(abs2(u.eta[j+1]-v.eta[j+1]) +
                       j*abs2(u.psi[j+1]-v.psi[j+1])))/initial for j in 64:K]
    @assert norm(spectrum) ≈ gap()/initial
    (; gain=gap()/initial, spectrum)
end
zo_runs = zo_gain.((128,192))
zo_g = getproperty.(zo_runs,:gain)
@assert zo_g[1] > 10 * zo_g[2] > 0
println("Fixed ripple gains ", round.(zo_g; sigdigits=3))
##
function zo_residual(T,m)
    box = PeriodicDomain(97,2T(pi); T=T)
    p = HOSProblem(box; order=m, gravity=one(T))
    wave = stokes_wave(p; steepness=T(4)/25)
    u = wave.state
    de = rhs!(WaveState(p),p,u).eta[2:33]
    ref = -im*wave.speed .* (1:32) .* u.eta[2:33]
    norm(de-ref)/norm(ref)
end
zo_policy = WB.PrecisionPolicy(; ladder=(Float64,Double64))
zo_dec = WB.assess_precision(Float64,zo_policy; condition_number=1e12)
@assert zo_dec.action == :escalate && zo_dec.target_type == Double64
zo_r = [zo_residual(T,m) for T in (Float64,Double64), m in (18,28,36)]
@assert zo_r[1,3] > 100 * zo_r[1,1]
@assert zo_r[2,3] < zo_r[2,2] < zo_r[2,1]
@assert zo_r[2,3] < zo_r[1,3]/1e10
println("Rebuilding at higher precision recovers the order trend.")
zo_p = HOSProblem(PeriodicDomain(33,2pi); order=3, gravity=1)
zo_u = stokes_wave(zo_p; steepness=0.1).state
zo_hi, zo_v = WB.escalate_precision(zo_p,zo_u,Double64)
@assert eltype(zo_v.eta) == Complex{Double64}
@assert zo_hi.order == zo_p.order && zo_hi.depth == zo_p.depth
@assert ComplexF64.(zo_v.eta) == zo_u.eta
@assert all(isfinite,rhs!(WaveState(zo_hi),zo_hi,zo_v).eta)
println("The promoted problem has new work arrays.")
