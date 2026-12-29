# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module TimeIntegrationTests
using Test
using HighOrderSpectral
using WaveTimeSteppers
using DoubleFloats: Double64
if isdefined(parentmodule(@__MODULE__), :References)
    using ..References
else
    include("../references/References.jl")
end
const HOS = HighOrderSpectral
const W = WaveTimeSteppers
inner(s::TimeStepper) = s
inner(s::HOS.GaugeStepper) = s.inner
defect(s) = HOS.wave(inner(s).estimate)
last_dt(s) = inner(s).last_step
left(s) = inner(s).previous.t

# WaveTimeSteppers skips unused estimator stages on fixed steps. To examine a
# pair at prescribed step lengths, ask for the estimate with a nonbinding floor.
function measured_step!(u,p,h,s)
    if has_error_estimate(inner(s).method)
        r = adaptive_step!(u,p,h,s;rtol=0,atol=1,max_retries=0)
        r.rejected == 0 || error("unexpected trial rejection")
    else
        step!(u,p,h,s)
    end
end
function tableau(T,m)
    t = W.table(T,m)
    a = zeros(T,length(t.b),length(t.b))
    for (i,r) in enumerate(t.rows)
        a[i,1:length(r)] = r
    end
    (;t.order,t.b,t.defect,t.c,t.fsal,a)
end
function phi_block(j,h,ω)
    b = W.pair_block(1.0,h,0.,ω^2,-1.,0.)[j+1]
    complex(b.a,-b.c)
end

include("methods.jl")
include("stokes_reference.jl")
include("tsitouras.jl")
include("orders.jl")
include("interface.jl")
include("reversal.jl")
include("factors.jl")
include("tolerances.jl")
end
