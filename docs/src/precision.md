<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Find a useful amplitude order

Repeat the flux calculation in higher precision when the error starts rising with order.

The trace inversion can subtract two large terms to recover a small coefficient. The example in [digits](@manual) gives a condition ratio `(2p+k)/k` for neighbouring modes and the amplification `exp(2|pb|)` for a uniform height shift. See [Nicholls2001a](@cite), [Wilkening2015](@cite) and [Higham2002](@cite) for the numerical context.

[The flux residual on the first thirty-two harmonics eventually rises in ordinary precision. Extra digits restore the decrease over this range.](@drawing:precision-floor)

[Download the values for this figure](@data:precision-floor)

## Rebuild the input or promote the saved values

The plotted test uses 48 input harmonics and measures the flux on the first 32 against a steady travelling derivative. The [worked order test](tutorial-zakharov-order.md) recomputes the input at each precision. For a saved wave, promotion instead retains its existing digits.

```jldoctest
using HighOrderSpectral
using DoubleFloats: Double64
import WaterWaveBase as WB
p = HOSProblem(PeriodicDomain(33,2pi); gravity=1)
u = stokes_wave(p; steepness=0.1).state
ph, vh = WB.escalate_precision(p,u,Double64)
@assert ComplexF64.(vh.eta) == u.eta
@assert all(isfinite,residual(ph,vh).psi)
println(eltype(vh.eta) == Complex{Double64})

# output
true
```

Compare `Float32`, `Float64`, `Double64` and a fixed `BigFloat` precision. Keep creation and use of the latter inside one precision block. Record the band and the modes in the norm. A change in spatial projection or reference precision can also move the minimum.
