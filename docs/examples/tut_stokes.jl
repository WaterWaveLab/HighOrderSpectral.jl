# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# See Clamond and Dutykh (2018), section 5, and Benjamin and Olver (1982), p. 158.
using HighOrderSpectral
using LinearAlgebra: norm
st_p = HOSProblem(PeriodicDomain(33,2pi); order=5, gravity=1)
st_w = stokes_wave(st_p; steepness=0.1)
st_P = peak_period(st_p,st_w.state)
@assert st_P ≈ 2pi && st_w.speed > 1
println("Linear period ", round(st_P; digits=5))
##
st_v = deepcopy(st_w.state)
evolve!(st_v,st_p,st_P/st_w.speed; rtol=1e-10)
st_err = sqrt(sum(abs2,st_v.eta-st_w.state.eta) /
              sum(abs2,st_w.state.eta))
@assert 1e-8 < st_err < 1e-4
st_phase = angle(st_v.eta[2]/st_w.state.eta[2])
st_aligned = st_v.eta .* cis.(-st_phase .* (0:16))
st_shape = norm(st_aligned-st_w.state.eta)/norm(st_w.state.eta)
@assert st_shape < st_err
function st_crest(a)
    k = 1:16
    @assert sum((2:16).^2 .* abs.(a[3:end])) < abs(a[2])/sqrt(2)
    x = -angle(a[2])
    for j in 1:4
        z = a[2:end] .* cis.(k .* x)
        x -= sum(k .* imag.(z))/sum(k.^2 .* real.(z))
    end
    z = a[2:end] .* cis.(k .* x)
    @assert abs(sum(k .* imag.(z))) < 1e-15
    @assert sum(k.^2 .* real.(z)) > 0
    x/(2pi)
end
st_shift = st_crest(st_v.eta)-st_crest(st_w.state.eta)
println("Elapsed time ",round(st_P/st_w.speed;digits=6))
println("Relative change ",round(st_err;sigdigits=3))
println("Phase (rad) ",round(st_phase;sigdigits=3))
println("Crest shift (wavelengths) ",round(st_shift;sigdigits=3))
println("Aligned error ",round(st_shape;sigdigits=3))
##
function st_rate(n; integrated=false)
    x = 2pi*(0:n-1)/n
    p = HOSProblem(PeriodicDomain(n,2pi); order=2, gravity=1)
    u = WaveState(p,cos.(4x)/64,cos.(x)+sin.(3x))
    if integrated
        m0 = momentum(p,u)
        step!(u,p,1e-4)
        return (momentum(p,u)-m0)/(2pi*1e-4)
    end
    a = rhs!(WaveState(p),p,u)
    (momentum(p,WaveState(a.eta,u.psi)) +
     momentum(p,WaveState(u.eta,a.psi)))/(2pi)
end
@assert st_rate(8) ≈ -3/32
@assert abs(st_rate(8; integrated=true)+3/32) < 1e-3
println("Even-grid momentum rate ", round(st_rate(8); digits=5))
##
@assert abs(st_rate(9)) < 1e-13
@assert abs(st_rate(9; integrated=true)) < 1e-8
println("Both signs of harmonic four restore momentum.")
##
st_r = time_reversal_check(st_w.state,st_p,2st_P;
                           rtol=1e-8)
@assert st_r.return_error < 1e-7
@assert st_r.return_error < st_err
println("Round trip ", round(st_r.return_error; sigdigits=2))
