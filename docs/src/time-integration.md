<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Step the linear motion and the nonlinear force

Choose a method by the phase accuracy and transform cost at the physical time you need.

The pair of [Cash1990](@cite) with the integrating factor of [Lawson1967](@cite) is the default for inviscid problems, while viscous `VariableBedHOSProblem` runs default to the forward-stage Dormand–Prince Lawson pair (`LawsonDP54`). The linear part rotates every nonzero mode and shears the mean. The stepper estimates an error from two formulas sharing their stages. For an alternative import WaveTimeSteppers directly. See [step](@manual) for the propagator.

```jldoctest
using HighOrderSpectral
import WaveTimeSteppers as TS
p = HOSProblem(PeriodicDomain(33,2pi); order=5, gravity=1)
u = stokes_wave(p; steepness=0.1).state
r = evolve!(u,p,4pi; method=TS.ETDRK43(), rtol=1e-7, atol=1e-10)
@assert r.time == 4pi
println(r.accepted > 0 && transform_counts(p).forward > 0)

# output
true
```

The fourth-order stages are from [Cox2002](@cite). The WaveTimeSteppers manual derives the embedded exponential pairs. The work comparison uses a tighter formula of [Verner1978](@cite) at the same cutoff. It tests time error alone.

[The upper panel counts all real transforms at West order `M = 5` and shows the change under further reference refinement. The lower panel counts rejected trials as the relative tolerance tightens from `10⁻⁴` on the left to `10⁻⁸` on the right.](@drawing:method-work)

[Download the values for this figure](@data:method-work)

## Select a clock and a gauge

The default adaptive cap is one sixteenth of the linear peak period before relaxation adjustments. Supply a fixed `step` without tolerances to prescribe a grid, or choose `max_step` for adaptive control. Set `saveat` for samples. Read [control](@manual) for clipping and the controller of [Soderlind2003](@cite). The two components of `default_tolerances` have the units of elevation and potential respectively.

The optional `MeanGauge()` separates the nonlinear mean of the potential from the error estimate. The public wave already includes the integrated shift. Keep the accepted history for `TS.ModifiedLawson` and `TS.GeneralizedLawson`. Their subtraction follows [Eichwald2013](@cite) and [Krogstad2005](@cite) with the interpolation in [subtraction](@manual). Use energy relaxation following [Ranocha2020](@cite) only for an autonomous West calculation without adjustment. Check the adjusted endpoint and outward phase.
