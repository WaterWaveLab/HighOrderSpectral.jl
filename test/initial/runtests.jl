# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module InitialDataTests

using Test
using HighOrderSpectral
using WaveTimeSteppers
using DoubleFloats: Double64

if isdefined(parentmodule(@__MODULE__), :References)
    import ..References
else
    include("../references/References.jl")
end
include("../time/stokes_reference.jl")

# Continuous series evaluation on the longitudinal line, with the single
# real Nyquist coefficient of an even grid counted once.
function elevation(p,u,x)
    d = p.domain
    value = real(u.eta[1])
    for m in 1:d.sizes[1]÷2
        multiplicity = iseven(d.sizes[1]) && 2m == d.sizes[1] ? 1 : 2
        value += multiplicity*real(u.eta[m+1]*cis(d.wavenumbers[1][m+1]*x))
    end
    value
end

function translation_errors(p,initial,actual,speed,t)
    phase = cis.(-speed*t .* p.domain.wavenumbers[1])
    eta = maximum(abs,actual.eta-initial.eta.*phase)/maximum(abs,initial.eta)
    # The spatially uniform potential can change with the Bernoulli gauge.
    psi = maximum(abs,(actual.psi-initial.psi.*phase)[2:end])/maximum(abs,initial.psi)
    (; eta, psi)
end

include("stokes.jl")
include("solitary.jl")
include("random.jl")
include("adjustment.jl")
end
