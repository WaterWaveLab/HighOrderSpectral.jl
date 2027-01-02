# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Stokes (1847), §9, and Stokes (1880), p. 324, distinguish drift and current.
# Fouques and Pákozdi (2020) give the particle equations (12) and (13).
using HighOrderSpectral
import WaterWaveBase as mel_base
import WaveTimeSteppers as mel_time

function mel_run!(s,p,t,n)
    ts = mel_time.TimeStepper(p,s)
    for _ in 1:n
        step!(s,p,t/n,ts)
    end
    s
end
function mel_drift(d,a=1e-4)
    k = g = 1.0
    ω = sqrt(g*k*tanh(k*d))
    T = 2pi/ω
    factor = isinf(d) ? 1.0 : cosh(2k*d)/(2sinh(k*d)^2)
    prediction = a^2*k*ω*factor
    e = HOSProblem(PeriodicDomain(17,2pi); depth=d, gravity=g, order=4)
    function mel_speed(mode)
        p = MELHOSProblem(e; velocity_mode=mode)
        s = MELWaveState(p,x -> a*cos(k*x),x -> g*a/ω*sin(k*x))
        mel_run!(s,p,T,128)
        sum(s.dx[1])/(length(s.z)*T)
    end
    (; prediction, T, moving=mel_speed(:lagrangian),
       fixed=mel_speed(:eulerian))
end
for mel_d in (Inf,0.9)
    mel_v = mel_drift(mel_d)
    @assert mel_v.fixed == 0
    @assert isapprox(mel_v.moving,mel_v.prediction; rtol=2e-7)
    mel_dx = mel_v.T .* (mel_v.prediction,mel_v.moving,mel_v.fixed)
    println("Depth ",mel_d,", travel (theory, marker, grid) ",
            round.(mel_dx;sigdigits=8))
end
##
# The conformal initial wave follows Clamond and Dutykh (2018), section 5.
mel_grid = PeriodicDomain(65,2pi)
mel_p = MELHOSProblem(mel_grid; gravity=1, order=11)
mel_wave = stokes_wave(mel_p.eulerian; steepness=0.25)
mel_start = MELWaveState(mel_p,mel_wave.state)
mel_half = pi/mel_wave.speed
mel_s = mel_run!(copy(mel_start),mel_p,mel_half,480)
mel_x = mel_particles(mel_p,mel_s).x
mel_gaps = diff([mel_x; mel_x[1]+2pi])/(2pi/65)
@assert argmin(mel_gaps) == argmax(mel_s.z)
@assert abs(minimum(mel_gaps)-0.5775) < 5e-5
@assert abs(maximum(mel_gaps)-1.7314) < 5e-5
mel_ref = mel_run!(copy(mel_wave.state),mel_p.eulerian,mel_half,480)
mel_z = surface_elevation(mel_p,mel_s)
mel_error = maximum(abs,mel_z-surface_elevation(mel_p.eulerian,mel_ref))
function mel_drift_energy(p,before,after)
    h = energy(p,before)
    abs(energy(p,after)-h)/h
end
mel_change = mel_drift_energy(mel_p,mel_start,mel_s)
@assert mel_error < 2e-8 && mel_change < 1e-13
mel_back = reverse_flow!(copy(mel_s))
mel_run!(mel_back,mel_p,mel_half,480)
reverse_flow!(mel_back)
mel_return = max(maximum(abs,mel_back.dx[1]),
                 maximum(abs,mel_back.z-mel_start.z),
                 maximum(abs,mel_back.phi-mel_start.phi))
@assert mel_return < 1e-9
println("Spacing ratios ",round.(extrema(mel_gaps);digits=4))
println("Height error, energy drift and return error ",
        round.((mel_error,mel_change,mel_return);sigdigits=3))
##
# The expansions of West et al. (1987) have the same flat flux.
function mel_power(m,A,B)
    p = MELHOSProblem(PeriodicDomain(17,2pi); gravity=1, order=m)
    s = MELWaveState(p,0,x -> A*cos(x)+B*cos(2x))
    r = mel_rhs!(similar(s),p,s)
    ψt = r.phi-r.dx[1].^2
    rate = (2pi/17)*sum(r.z .* ψt)
    mel_H(h) = energy(p.eulerian,WaveState(p.eulerian,h*r.z,s.phi+h*ψt))
    h = 2.0^-12
    (; flat=rate, difference=(mel_H(h)-mel_H(-h))/(2h))
end
mel_A,mel_B = 1/8,1/32
mel_exact = pi*mel_A^2*mel_B
mel_first = mel_power(1,mel_A,mel_B)
mel_second = mel_power(2,mel_A,mel_B)
@assert mel_first.flat ≈ mel_exact
@assert abs(mel_first.difference-mel_exact) < 1e-12
@assert abs(mel_second.difference) < 1e-10
mel_low = MELHOSProblem(mel_grid; gravity=1, order=5)
mel_coarse = mel_run!(copy(mel_start),mel_low,mel_half,480)
mel_change5 = mel_drift_energy(mel_low,mel_start,mel_coarse)
@assert mel_change5 > 1000*mel_change
println("Energy rates at orders one and two ",
        round.((mel_first.difference,mel_second.difference);sigdigits=4))
println("Relative drift at order five ",round(mel_change5;sigdigits=3))

# Refine only the spatial band and compare at the same 512 locations.
function mel_curve(n)
    p = MELHOSProblem(PeriodicDomain(n,2pi); gravity=1, order=11)
    w = stokes_wave(p.eulerian; steepness=0.25)
    s = MELWaveState(p,w.state)
    mel_run!(s,p,pi/w.speed,480)
    a = WaveState(p,s).eta
    [real(a[1])+2sum(real(a[k+1]*cispi(2k*j/512)) for k in 1:n÷2)
     for j in 0:511]
end
mel_fine = mel_curve(81)
mel_errors = [maximum(abs,mel_curve(n)-mel_fine) for n in 17:8:65]
@assert all(diff(mel_errors) .< 0) && last(mel_errors) < 1e-12
println("Spatial errors ",join(round.(mel_errors;sigdigits=2)," "))
##
function mel_rejected(p,shift)
    try
        MELWaveState(p,0,0; dx=shift)
        false
    catch err
        err isa DomainError || rethrow()
        true
    end
end
mel_line = MELHOSProblem(PeriodicDomain(16,2pi))
mel_labels = (2pi/16)*(0:15)
mel_shift = 0.13cos.(8*mel_labels)
@assert minimum(diff(mel_labels+mel_shift)) > 0
@assert mel_rejected(mel_line,mel_shift)
mel_box = mel_base.PeriodicBoxDomain((2pi,2pi),(11,11); gravity=1)
mel_shear = ((x,y) -> 1.1sin(y),(x,y) -> 1.1sin(x))
@assert mel_rejected(MELHOSProblem(mel_box),mel_shear)
mel_uniform = mel_regrid!(copy(mel_s),mel_p)
mel_residual = maximum(abs,mel_uniform.z-mel_z)
@assert iszero(mel_uniform.dx[1]) && iszero(mel_residual)
@assert mel_uniform.phi == surface_potential(mel_p,mel_s)
println("Both folds rejected. Regridding changed height by ",mel_residual)
##
function mel_directional(mode)
    p = MELHOSProblem(mel_box; velocity_mode=mode, order=4)
    # Both waves obey the deep-water dispersion relation with unit gravity.
    mel_z0(x,y) = 0.01cos(x+y)+0.006cos(2x-y)
    mel_ψ0(x,y) = 0.01sin(x+y)/2^0.25+0.006sin(2x-y)/5^0.25
    s = MELWaveState(p,mel_z0,mel_ψ0)
    mel_run!(s,p,0.2,10)
    (; travel=maximum(hypot.(s.dx...)), height=surface_elevation(p,s))
end
mel_full = mel_directional(:lagrangian)
mel_halfway = mel_directional(:semi_lagrangian)
mel_fixed = mel_directional(:eulerian)
@assert mel_fixed.travel == 0 < mel_halfway.travel
@assert 0.49 < mel_halfway.travel/mel_full.travel < 0.51
mel_diff = maximum(maximum(abs,v.height-mel_fixed.height)
                   for v in (mel_full,mel_halfway))
@assert mel_diff < 1e-6
println("Largest height difference ",round(mel_diff;sigdigits=3))
println("Maximum travel at full, half and zero speed ",
        round.((mel_full.travel,mel_halfway.travel,mel_fixed.travel);
               sigdigits=4))
