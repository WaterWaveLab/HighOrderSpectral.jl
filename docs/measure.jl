# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Regenerate the measurements with the same calculations used in the tutorials.
# See the chapters on verification and time integration for the reference problems.
using HighOrderSpectral
using LinearAlgebra: norm
using Printf: @sprintf
import WaveTimeSteppers as TS
using DoubleFloats: Double64

const root = @__DIR__
const measurements = joinpath(root,"data")
mkpath(measurements)
const credit = "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)"
function csv(name, columns, rows)
    open(joinpath(measurements,name*".csv"),"w") do io
        println(io,credit)
        println(io,columns)
        for row in rows
            @assert length(row) == count(==(','),columns)+1
            @assert all(x -> !(x isa Number) || isfinite(x),row)
            println(io,join(row,','))
        end
    end
end

# Load exactly the public checks, including the phase convention of the tangent map.
include("examples/tut_stokes.jl")
include("examples/tut_time_integrators.jl")
include("examples/tut_zakharov_order.jl")
include("examples/tut_random_sea.jl")
physical(p,u) = physical!(zeros(p.domain.sizes),p,u.eta)
box(n,m; g=1, d=Inf, L=2pi) = HOSProblem(PeriodicDomain(n,L);
                                         order=m,gravity=g,depth=d)
function train_data()
    samples = Tuple[]
    for (i,m) in enumerate((3,5,7))
        p = box(33,m)
        w = stokes_wave(p; steepness=.10)
        v = deepcopy(w.state)
        evolve!(v,p,2pi/w.speed; rtol=1e-10)
        a,b = physical(p,w.state), physical(p,v)
        @assert norm(a-b)/norm(a) ≈ zo_err[i]
        for j in 0:33
            l = mod1(j+1,33)
            push!(samples,(m,j/33,a[l],b[l],b[l]-a[l]))
        end
    end
    csv("one-period","order,x_over_L,initial,returned,residual",samples)
    rows = Tuple[]
    for n in (8,9), j in 0:n-1
        t = 2pi*j/n
        push!(rows,(n,j/n,cos(4t),sin(4t)))
    end
    csv("nyquist-pair","nodes,x_over_L,cosine,sine",rows)
    csv("alias-energy","time,exact,sampled",
        ((t,1.,1/(1-sin(t)/2)^2) for t in range(0,2pi;length=161)))
    empty!(rows)
    for D in 1:2, m in 1:8
        p = box(ntuple(i->9,D),m; L=ntuple(i->2pi,D))
        a = WaveState(p)
        a.eta[2],a.psi[2] = .02,-.02im
        reset_counts!(p)
        rhs!(WaveState(p),p,a)
        f,b = transform_counts(p)
        prediction = m==1 ? 0 : m==2 ? 2D+4 : m==3 ? 2D+8 :
                     div(m*(m-1),2)+m+2D+3
        @assert f+b == prediction
        push!(rows,(D,m,f,b,prediction))
    end
    csv("transform-work","dimensions,order,forward,inverse,total",rows)
end

# Periodic solitary cell of Clamond and Dutykh (2013).
function localized()
    rows = Tuple[]
    for (L,n) in ((32.,129),(64.,193))
        p = box(n,6; d=1., L)
        pulse = solitary_wave(p; amplitude=.12)
        a = physical(p,pulse.state)
        evolve!(pulse.state,p,L/pulse.speed; rtol=1e-8)
        b = physical(p,pulse.state)
        for j in eachindex(a)
            push!(rows,(L,(j-1)*L/n-L/2,a[j],b[j]-a[j],
                        pulse.tail_estimate,pulse.return_current))
        end
    end
    csv("solitary-transit","length,position,initial,residual,tail,current",rows)
end

# Symmetric one per cent sidebands of a Benjamin–Feir train.
function modulation()
    rows = Tuple[]
    for n in (129,193)
        p = box(n,4; L=16pi)
        wave = stokes_wave(p; steepness=.10,mode=8)
        P = 2pi/wave.speed
        u = wave.state
        carrier = abs(u.eta[9])
        for j in (7,9)
            u.eta[j+1] += carrier/100
            u.psi[j+1] -= im*carrier/(100sqrt(j/8))
        end
        times = range(0,80P;length=81)
        r = evolve!(u,p,80P; period=P,rtol=1e-7,saveat=times)
        for (t,v) in zip(times,r.samples)
            push!(rows,(n,t/P,abs(v.eta[8])/carrier,abs(v.eta[10])/carrier))
        end
    end
    csv("sidebands","nodes,periods,lower,upper",rows)
end

# Same frequency law, two choices of angular density (Hasselmann et al., 1973).
function seas()
    wave = rs_make(4).state
    a,b = physical(rs_p,rs_make(nothing).state), physical(rs_p,wave)
    variance = 2sum(abs2,wave.eta)
    @assert variance ≈ (0.1/4)^2
    fraction(i,j) = i>33 ? 0. : 2abs2(wave.eta[i,j])/variance
    signed(j) = j<=9 ? j-1 : j-18
    csv("directional-sea","x,y,long_crested,directional,kx,ky,variance_fraction",
        (((i-1)*16pi/65,(j-1)*8pi/17,a[i,j],b[i,j],
          (i-1)/8,signed(j)/4,fraction(i,j)) for j in 1:17 for i in 1:65))
    csv("adjustment","duration,fluctuating,bound",
        ((n,s.free,s.bound) for (n,s) in zip((0,2,4),(rs_fast,rs_two,rs_four))))
end

function time_data()
    offsets = range(-.00032,.00032;length=81)
    csv("step-resonance","detuning,lawson4,cash_karp,etd4",
        ((x,(ti_radius.(ti_three,ti_star+x) .- 1)...) for x in offsets))
    p = box(33,5)
    w = stokes_wave(p; steepness=.10)
    ref = deepcopy(w.state)
    evolve!(ref,p,4pi; method=TS.LawsonVerner(8),rtol=1e-12,atol=1e-14)
    finer = deepcopy(w.state)
    evolve!(finer,p,4pi; method=TS.LawsonVerner(8),rtol=1e-13,atol=1e-15)
    difference = norm(finer.eta-ref.eta)/norm(finer.eta)
    rows = Tuple[]
    for (i,method) in enumerate((ti_ck,TS.ETDRK43(),TS.ETDRK54())),
            tol in (1e-4,1e-5,1e-6,1e-7,1e-8)
        u = deepcopy(w.state)
        reset_counts!(p)
        run = evolve!(u,p,4pi; method,rtol=tol,atol=tol*1e-3)
        f,b = transform_counts(p)
        push!(rows,(i,tol,f+b,norm(u.eta-ref.eta)/norm(ref.eta),
                    run.accepted,run.rejected,run.evaluations,difference))
    end
    csv("method-work","method,rtol,transforms,relative_error," *
        "accepted,rejected,evaluations,reference_change",rows)
    empty!(rows)
    # The ratio of the two centred differences estimates dc/dℋ.
    lo, hi = (stokes_wave(p; steepness=a) for a in (0.09999,0.10001))
    slope = (hi.speed-lo.speed)/(energy(p,hi.state)-energy(p,lo.state))
    for n in (1,2,4,8,16,32,64)
        t = 2pi*n
        u = deepcopy(w.state)
        evolve!(u,p,t; method=ti_ck,rtol=1e-6,atol=1e-10)
        angle_out = angle(u.eta[2]/w.state.eta[2]*cis(w.speed*t))
        relative = energy(p,u)/energy(p,w.state)-1
        u.psi .*= -1
        evolve!(u,p,t; method=ti_ck,rtol=1e-6,atol=1e-10)
        angle_back = angle(u.eta[2]/w.state.eta[2])
        estimate = slope*t*relative*energy(p,w.state)
        push!(rows,(n,angle_out,angle_back,relative,estimate))
    end
    csv("return-phase","linear_periods,outward,returned,energy_change,neutral_prediction",rows)
end

function floor_data()
    rows = Tuple[]
    for K in (120,128,136,144,160,176,192)
        r = K==128 ? zo_runs[1] : K==192 ? zo_runs[2] : zo_gain(K)
        for (i,amp) in enumerate(r.spectrum)
            push!(rows,(K,112,r.gain,i+63,amp))
        end
    end
    csv("ripple-gain","cutoff,mode,gain,harmonic,amplitude",rows)
    csv("precision-floor","order,float64,double64",
        ((m,zo_residual(Float64,m),Float64(zo_residual(Double64,m)))
         for m in (12,15,18,21,24,27,30,33,36)))
end

function tables()
    sci(x) = string('"',@sprintf("%.2e",x),'"')
    period = join(("[$m,$(sci(v))]" for (m,v) in zip((3,5,7),zo_err)),",")
    score = join(("[$m,$(sci(v.free)),$(sci(v.bound))]" for
                  (m,v) in zip((0,2,4),(rs_fast,rs_two,rs_four))),",")
    open(joinpath(root,"numbers.json"),"w") do io
        println(io,"""{
  "resonant-fraction": {"value": $(ti_star/(2pi)), "digits": 6},
  "train-phase": {"header": ["Observable","Order five"],
                  "digits": [0,0],
                  "rows": [["Carrier angle in radians",$(sci(st_phase))],
                           ["Crest shift in wavelengths",$(sci(st_shift))],
                           ["Aligned relative error",$(sci(st_shape))]]},
  "period-errors": {"header": ["Order","Relative elevation error"],
                    "digits": [0,0], "rows": [$period]},
  "adjustment-scores": {"header": ["Ramp in periods","Fluctuating","Bound"],
                        "digits": [0,0,0], "rows": [$score]}
}""")
    end
end

for experiment in (train_data,localized,modulation,seas,time_data,floor_data,tables)
    println("Measuring ",experiment)
    experiment()
end
