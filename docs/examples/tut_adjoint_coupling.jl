# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# West et al. (1987) and Dommermuth and Yue (1987) give the trace expansion.
using HighOrderSpectral
using DoubleFloats: Double64
import WaterWaveBase as ac_base

function ac_pair(p,a,b)
    d = p.domain
    c = @. real(conj(a.eta)*b.eta + conj(a.psi)*b.psi)
    prod(d.lengths)*sum(d.weights .* c)
end
function ac_transpose(T,r)
    p = HOSProblem(PeriodicDomain(8,8;T); order=4, depth=2)
    u,v,w = WaveState(p),WaveState(p),WaveState(p)
    v.eta[end] = 1
    @assert ac_pair(p,v,v) == 4    # Integral of the squared last cosine
    u.eta[2],u.psi[3] = T(r)/32,-im*T(1)/8
    v.psi[2],w.eta[3],w.psi[end] = im*T(1)/4,T(1)/3,T(1)/5
    u.psi[2],v.eta[3] = (2+im)*T(1)/9,(1+2im)*T(1)/3
    w.eta[2],w.psi[3] = (1-im)*T(1)/5,(1+im)*T(1)/7
    jv = jacobian_action(p,u,v)
    a = adjoint_action(p,u,w)
    b = adjoint_action!(similar(w),p,u,w)
    @assert a.eta == b.eta && a.psi == b.psi
    x,y = ac_pair(p,w,jv),ac_pair(p,a,v)
    # Giving the final cosine full weight breaks this identity.
    extra = real(conj(w.psi[end])*jv.psi[end]-conj(a.eta[end])*v.eta[end])
    @assert abs(x-y+4extra) > 1e-6
    abs(x-y)/max(abs(x),abs(y))
end
ac_defect(T) = maximum(ac_transpose(T,r) for r in 1:4)
ac_e64,ac_e106 = ac_defect(Float64),ac_defect(Double64)
@assert ac_e64 < 1e-15 && ac_e106 < 1e-31
println("Pairing defects ",round(ac_e64;sigdigits=3),
        " and ",round(Float64(ac_e106);sigdigits=3))
##
# Target the largest nodal elevation after ten Lawson (1967) steps.
function ac_wave(T)
    p = HOSProblem(PeriodicDomain(16,8;T); depth=2, order=4,
                   gravity=T(981)/100, density=1025)
    u,v,w = WaveState(p),WaveState(p),WaveState(p)
    k = T(pi)/4
    ω = sqrt(p.gravity*k*tanh(2k))
    q = -cis(10ω/32)
    u.eta[2],u.eta[3] = 9q/100,q^2/100
    u.psi[2] = -im*(p.gravity/ω)*u.eta[2]
    v.eta[2],v.psi[3] = (2+im)*T(1)/8,(1-2im)*T(1)/4
    # Evaluation at x = 4 m in the interpolant pairing.
    w.eta .= (-one(T)).^(0:8) ./ 8
    w.eta[end] *= 2
    p,u,v,w
end
ac_shift(u,v,h) = WaveState(u.eta+h*v.eta,u.psi+h*v.psi)
function ac_crest(p,u,v,h)
    a = ac_shift(u,v,h)
    for _ in 1:10
        step!(a,p,1//32)
    end
    η = surface_elevation(p,a)
    @assert η[9] > maximum(η[[1:8;10:16]])
    η[9]
end
ac_fd(p,u,v,h) = (ac_crest(p,u,v,h)-ac_crest(p,u,v,-h))/(2h)
# Independently propagate a direction through the four stages.
function ac_tangent(p,u,v)
    k = p.domain.wavenumbers[1][1:length(u.eta)]
    g,G = p.gravity,k.*tanh.(p.depth*k)
    ω = sqrt.(g*G)
    function ac_E(x,t)
        c = cos.(ω*t)
        s = [iszero(r) ? t : sin(r*t)/r for r in ω]
        WaveState(c.*x.eta+s.*G.*x.psi,c.*x.psi-g*s.*x.eta)
    end
    function ac_stage(x,y,t)
        a,b = ac_E(x,t),ac_E(y,t)
        F,J = residual(p,a),jacobian_action(p,a,b)
        for (r,z) in ((F,a),(J,b))
            r.eta .-= G.*z.psi
            r.psi .+= g*z.eta
        end
        ac_E(F,-t),ac_E(J,-t)
    end
    base = copy(u)
    h = one(g)/32
    for _ in 1:10
        f,j = ac_stage(base,v,zero(h))
        y = v
        for (t,b) in ((h/2,1),(h/2,2),(h,2))
            y = ac_shift(y,j,b*h/6)
            f,j = ac_stage(ac_shift(base,f,t),ac_shift(v,j,t),t)
        end
        v = ac_E(ac_shift(y,j,h/6),h)
        step!(base,p,h)
    end
    surface_elevation(p,v)[9]
end
ac_p,ac_u,ac_v,ac_w = ac_wave(Float64)
ac_run(p,u,w; slots=nothing) =
    trajectory_adjoint(p,u,10//32,w; step=1//32,checkpoints=slots)
ac_full = ac_run(ac_p,ac_u,ac_w)
ac_slope = ac_pair(ac_p,ac_full.gradient,ac_v)
ac_forward = ac_tangent(ac_p,ac_u,ac_v)
@assert abs(ac_forward-ac_slope) < 1e-15
ac_error(h) = abs(ac_fd(ac_p,ac_u,ac_v,h)-ac_slope)
ac_h = 10.0 .^ (-2:-1:-9)
ac_errors = ac_error.(ac_h)
ac_best,ac_ix = findmin(ac_errors)
@assert ac_best < min(first(ac_errors),last(ac_errors))/100
ac_height = ac_crest(ac_p,ac_u,ac_v,0)
ac_drop = ac_crest(ac_p,ac_u,ac_v,0.001)-ac_height
@assert ac_drop < 0 && abs(ac_drop-0.001ac_slope) < 1e-6
println("Crest (m) ",round(ac_height;digits=6))
println("Measured change (mm) ",round(1000ac_drop;digits=4))
println("Slope (m) ",round(ac_slope;digits=12),
        ", tangent error ",abs(ac_forward-ac_slope))
println("Coarse, best and fine (m) ",
        round.(ac_errors[[1,ac_ix,end]];sigdigits=3))
println("Best tested increment ",ac_h[ac_ix])
##
# Griewank and Walther (2000), pp. 23, 25 and 34.
ac_plan = ac_base.CheckpointingPlan(10,3)
ac_small = ac_run(ac_p,ac_u,ac_w; slots=ac_plan)
ac_same(a,b) = isequal(a.eta,b.eta) && isequal(a.psi,b.psi)
@assert ac_same(ac_small.gradient,ac_full.gradient)
@assert ac_same(ac_small.final_state,ac_full.final_state)
@assert ac_full.checkpoints_used == 9 && ac_full.recomputations == 0
@assert ac_small.checkpoints_used == 3 && ac_small.forward_steps == 10
@assert ac_small.recomputations == ac_plan.forward_steps-9 == 6
println("Saved starts ",ac_small.checkpoints_used,
        ", extra advances ",ac_small.recomputations)
##
# Continue the traces of Dommermuth and Yue (1987), Eqs. (2.11) and (2.12).
ac_I = ac_full.final_state
ac_x,ac_top = surface_nodes(ac_p,ac_I)
function ac_sample(x,z;normal=(1,0))
    extract_offshore_boundary(ac_p,ac_I,x,z;t=10//32,normal)
end
ac_bed = ac_sample(ac_x,-ac_p.depth;normal=(0,-1))
@assert ac_bed isa OffshoreHandoff && iszero(ac_bed.dphi_I_dn)
ac_wall = ac_sample(4,range(-2,ac_top[9];length=17))
ac_pressure(b) = -ac_p.density*(b.phi_t_I+(b.u_I.^2+b.w_I.^2)/2)
@assert ac_wall.dphi_I_dn == ac_wall.u_I
@assert ac_pressure(ac_wall) == ac_wall.p_I
# Four input bands reach mode 32. Sample 65 columns without aliasing.
function ac_divergence(z,h)
    n = 65
    x = 8*(0:n-1)/n
    u = ac_sample(x,z).u_I
    dw = ac_sample(x,z+h).w_I-ac_sample(x,z-h).w_I
    maximum(0:32) do j
        k = j*pi/4
        e = cispi.((-2j .* (0:n-1))/n)
        # Differentiate each vertical harmonic exactly at z.
        dz = j == 0 ? 1/(2h) : k/(2sinh(k*h))
        abs(sum(e .* (im*k*u+dz*dw)))/n
    end
end
ac_laplace = ac_divergence(-0.6,0.2)
@assert ac_laplace < 1e-13
println("Largest divergence (1/s) ",round(ac_laplace;sigdigits=3))
println("Crest column pressure range (Pa) ",
        round.(extrema(ac_wall.p_I);digits=1))
##
# Ducrozet et al. (2014), Eqs. (3) to (5), on the common free surface.
ac_split(i,s) = nonlinear_wave_decomposition(ac_p,i,s;trace=:total_surface)
ac_zero = ac_split(ac_I,WaveState(ac_p))
@assert ac_same(ac_zero.rhs_total,ac_zero.rhs_incident)
@assert iszero(ac_zero.rhs_scattered.eta) && iszero(ac_zero.rhs_scattered.psi)
# Prescribe a local perturbation centred on a possible structure at 4.5 m.
ac_bump = max.(0,cospi.((ac_x .- 4.5)/4)).^8
ac_S = WaveState(ac_p,0.055ac_bump,0.24ac_bump)
ac_mix = ac_split(ac_I,ac_S)
ac_add = ac_shift(ac_mix.rhs_incident,ac_mix.rhs_scattered,1)
ac_total = residual(ac_p,ac_mix.total)
@assert ac_add.eta ≈ ac_total.eta && ac_add.psi ≈ ac_total.psi
@assert maximum(abs,ac_mix.interaction.eta) > 1e-5
# Differentiate the incident trace while both surfaces move.
function ac_trace(t)
    i = ac_shift(ac_I,residual(ac_p,ac_I),t)
    s = ac_shift(ac_S,ac_mix.rhs_scattered,t)
    ac_split(i,s).total.psi-s.psi
end
function ac_derivative(f,h)
    (8*(f(h)-f(-h))-f(2h)+f(-2h))/(12h)
end
ac_change = ac_derivative(ac_trace,0.0001)
ac_gap = maximum(abs,ac_change-ac_mix.rhs_incident.psi)
@assert ac_gap < 1e-10
println("Moving trace error (m²/s²) ",round(ac_gap;sigdigits=3))
println("Peak interaction (m/s) ",round(maximum(abs,
        surface_elevation(ac_p,ac_mix.interaction));sigdigits=4))
