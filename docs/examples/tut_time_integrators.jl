# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# See Lawson (1967), Cash and Karp (1990), Cox and Matthews (2002),
# Verner (1978), Eichwald (2013), Ketcheson (2019) and Ranocha et al. (2020).
# The WaveTimeSteppers manual derives the two adaptive exponential pairs.
using HighOrderSpectral
import WaveTimeSteppers as TS
using LinearAlgebra: I, eigvals
ti_ck = TS.LawsonCashKarp54()
ti_star = 2pi/(2+sqrt(2))
@assert cis((2+sqrt(2))*ti_star) ≈ 1
println("Resonant fraction ", round(ti_star/(2pi); digits=6))
##
function ti_drift(method; report=false)
    p = HOSProblem(PeriodicDomain(33,2pi); gravity=1, order=5)
    w = stokes_wave(p; steepness=0.1)
    u = deepcopy(w.state)
    e0 = energy(p,w.state)
    run = evolve!(u,p,20pi;
                     method, rtol=1e-6, atol=1e-10)
    @assert run.time == 20pi
    phase = angle(u.eta[2]/w.state.eta[2]*cis(w.speed*run.time))
    @assert abs(phase) < 1e-2
    report && println("Phase (rad) ",round(phase;sigdigits=3))
    abs(energy(p,u)/e0-1)
end
ti_choices = (ti_ck,TS.ModifiedLawson(ti_ck,0),TS.ETDRK43(),
              TS.ETDRK54(),TS.LawsonVerner(8))
ti_drifts = ti_drift.(ti_choices; report=true)
@assert all(d -> isfinite(d) && d < 1e-4,ti_drifts)
println("Energy drifts ", round.(ti_drifts; sigdigits=2))
##
function ti_radius(method,h)
    p = HOSProblem(PeriodicDomain(5,2pi); order=2, gravity=1)
    B = 5e-7
    c = sqrt(1+B)
    e = sqrt(2B*(1+B)*(1+2B))
    x = [e/2,0.,B/2,0.,0.,-e/(2c),0.,-c*B/2]
    function F(y)
        u = WaveState(p)
        u.eta[2:3] .= reinterpret(ComplexF64,y[1:4])
        u.psi[2:3] .= reinterpret(ComplexF64,y[5:8])
        TS.step!(u,TS.TimeStepper(p,u; method),h)
        rot = cis.(c*h.*(1:2))
        reinterpret(Float64,[rot.*u.eta[2:3]; rot.*u.psi[2:3]])
    end
    hfd = 1e-7
    basis = eachcol(hfd*Matrix(I,8,8))
    A = hcat([(F(x+v)-F(x-v))/(2hfd) for v in basis]...)
    maximum(abs,eigvals(A))
end
ti_three = (TS.LawsonRK4(),ti_ck,TS.ETDRK4())
ti_bad = ti_radius.(ti_three,ti_star)
@assert minimum(ti_bad) > 1+1e-5
println("Excess radii ", round.(ti_bad .- 1; sigdigits=3))
##
ti_safe = ti_radius.(ti_three,2pi/32)
@assert maximum(ti_safe) < 1+1e-7
println("The smaller step clears this resonance.")
##
ti_small = ti_drift(TS.Relaxation(ti_ck); report=true)
@assert ti_small < 1e-11 && ti_small < ti_drifts[1]/100
println("Relaxed drift is below one part in 100 billion.")
