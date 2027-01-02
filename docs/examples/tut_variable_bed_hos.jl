# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# See Liu and Yue (1998), Eqs. (4.6) to (4.8), and Gouin et al. (2016).
using HighOrderSpectral
import WaterWaveBase as vb_B
import WaveTimeSteppers as vb_W

function vb_run(p,u,t,n)
    s = vb_W.TimeStepper(p,u; method=vb_W.LawsonRK4())
    for j in 1:n
        step!(u,p,t/n,s)
    end
    u
end
vb_h, vb_a = 0.7, 0.001
vb_ω = sqrt(tanh(vb_h))
vb_T = 2π/vb_ω
vb_R = vb_a*vb_T/(4vb_ω*cosh(vb_h)^2)
function vb_bragg(m)
    p = VariableBedHOSProblem(PeriodicDomain(17,2π); gravity=1,
        bathymetry=x -> vb_h-vb_a*sin(2x), depth=vb_h, order=1, bottom_order=m)
    u = WaveState(p)
    u.eta[2],u.psi[2] = 1/128,-im/(128vb_ω)
    vb_run(p,u,vb_T,80)
    64*abs(u.eta[2]-im*vb_ω*u.psi[2])
end
vb_measured = vb_bragg(2)
@assert abs(vb_measured/vb_R-1) < 3e-7

# Find the streamline of an independent harmonic flow.
function vb_bed(x)
    c = 0.02*(2cos(2x)-1)
    y = -c
    for j in 1:6
        y -= (sinh(y)+c*cosh(3y))/(cosh(y)+3c*sinh(3y))
    end
    0.65-y
end
function vb_error(m)
    x = 2π*(0:32)/33
    p = VariableBedHOSProblem(PeriodicDomain(33,2π); bathymetry=vb_bed,
                              depth=0.65, gravity=1, order=1, bottom_order=m)
    ψ = @. sin(x)*cosh(0.65)+0.02sin(3x)*sinh(1.95)
    u = WaveState(p,zero(ψ),ψ)
    b = bed_potential!(similar(u.psi),p,u)
    exact = @. -0.02sin(3x)*tanh(1.95)
    maximum(abs,physical!(similar(ψ),p,b)-exact)
end
vb_err = vb_error.(1:4)
@assert all(vb_err[2:4] .< 0.11 .* vb_err[1:3])
println("Predicted and measured reflection ",
        round.((vb_R,vb_measured); digits=10))
println("Bed trace errors ", round.(vb_err; sigdigits=3))
##
# The common West cutoff keeps the quadratic surface terms.
function vb_packet(n,m,a,ν)
    L = 128π
    x = (0:n-1) .* (L/n)
    d = @. 1-a*exp(-((x-L/2)/48)^4)
    p = VariableBedHOSProblem(PeriodicDomain(n,L); bathymetry=d,
        depth=1, gravity=1, order=2, bottom_order=m, viscosity=ν)
    η = @. 0.01exp(-((x-L/4)/28)^2)*cos((x-L/4)/4)
    u = WaveState(p,η,zero(η))
    for j in 2:length(u.eta)
        k = (j-1)/64
        u.psi[j] = -im*u.eta[j]/sqrt(k*tanh(k))
    end
    p,u
end
function vb_cross(n,m,a=0.46,ν=0.0)
    p,u = vb_packet(n,m,a,ν)
    E = vb_B.energy(p,u)
    vb_run(p,u,112,280)
    z = surface_elevation(p,u)
    (; z, spectrum=u.eta, crest=maximum(z), ratio=vb_B.energy(p,u)/E)
end
vb_flat = vb_cross(513,3,0.0)
vb_bar = vb_cross(513,3)
vb_gain = vb_bar.crest/vb_flat.crest
@assert 1.18 < vb_gain < 1.25
@assert abs(vb_bar.ratio-1) < 4e-7
println("Crest ratio ", round(vb_gain; digits=3))
println("Relative energy change ", round(vb_bar.ratio-1; sigdigits=3))
##
# Compare the whole profile at fixed resolution, then the same Fourier modes.
vb_orders = [vb_cross(257,j) for j in 1:5]
vb_gap = [maximum(abs,r.z-vb_orders[5].z) for r in vb_orders[1:4]]
@assert all(diff(vb_gap) .< 0)
@assert vb_gap[1] > 150*vb_gap[4]
vb_lo, vb_hi = vb_orders[3].spectrum, vb_bar.spectrum
vb_grid = 2sum(abs,vb_lo-vb_hi[1:129]) + 2sum(abs,vb_hi[130:end])
@assert vb_grid < vb_gap[4]
println("Differences from order five ", round.(vb_gap; sigdigits=3))
println("Grid error bound ", round(vb_grid; sigdigits=3))
##
# See Dutykh and Dias (2007), Eqs. (16) to (18), and Dutykh (2009), Eq. (22).
vb_ν, vb_k = 0.0005, 0.25
vb_γs = visco_potential_damping(vb_k,1,vb_ν; gravity=1,include_bottom=false)
vb_γ = visco_potential_damping(vb_k,1,vb_ν; gravity=1)
vb_γb = vb_k*sqrt(vb_ν*sqrt(vb_k*tanh(vb_k))/2)/sinh(2vb_k)
@assert vb_γs == 2vb_ν*vb_k^2
@assert vb_γ ≈ vb_γs + vb_γb
function vb_decay(h)
    p = VariableBedHOSProblem(PeriodicDomain(9,8π); order=1,
                              bathymetry=h, gravity=1, viscosity=vb_ν)
    u = WaveState(p)
    ω = sqrt(vb_k*tanh(vb_k*h))
    u.eta[2],u.psi[2] = 0.01,-0.01im/ω
    vb_run(p,u,112,8)
    abs(u.eta[2])/0.01
end
vb_deep, vb_shallow = vb_decay(2000), vb_decay(1)
@assert abs(vb_deep-exp(-112vb_γs)) < 1e-13
@assert abs(vb_shallow/vb_deep-exp(-112vb_γb)) < 1e-13
vb_loss = vb_cross(513,3,0.46,vb_ν)
@assert 0.3 < vb_loss.ratio < 0.5 < vb_bar.ratio
println("Surface and bottom factors ",
        round.((vb_deep,vb_shallow/vb_deep); digits=4))
println("Packet energy fraction ", round(vb_loss.ratio; digits=4))
##
function vb_mound(nx,ny,ν)
    L,W = 48.,36.
    box = vb_B.PeriodicBoxDomain((L,W),(nx,ny); depth=1,gravity=1,density=1)
    r(x,L) = L*sinpi((x-16)/L)/π
    d(x,y) = 1-0.45exp(-(r(x,L)/4)^2-(r(y,W)/5)^2)
    p = VariableBedHOSProblem(box; bathymetry=d, depth=1,
                              order=1, bottom_order=2, viscosity=ν)
    u = WaveState(p)
    k = 2π*hypot(6/L,1/W)
    u.eta[7,2],u.psi[7,2] = 0.01,-0.01im/sqrt(k*tanh(k))
    E,V = vb_B.energy(p,u),volume(p,u)
    vb_run(p,u,20,100)
    x,y,z = surface_nodes(p,u)
    lee = @. (22 < x < 34) & (abs(y-16-(x-16)*2/9) < 4)
    side = @. (22 < x < 34) & (y < 6)
    @assert volume(p,u) == V
    (; z, depth=bathymetry(p), focus=maximum(abs,z[lee])/maximum(abs,z[side]),
       ratio=vb_B.energy(p,u)/E)
end
vb_clear = vb_mound(65,49,0.0)
vb_damped = vb_mound(65,49,vb_ν)
@assert vb_clear.focus > 1.2 && vb_damped.focus > 1.2
@assert abs(vb_clear.ratio-1) < 3e-8
@assert 0.7 < vb_damped.ratio < 0.93
println("Lee to flank ratios ",
        round.((vb_clear.focus,vb_damped.focus); digits=3))
println("Energy fractions ",
        round.((vb_clear.ratio,vb_damped.ratio); digits=6))
