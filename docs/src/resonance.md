<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Locate a time-step resonance

A free harmonic can coincide with the carrier in the numerical map even when both linear waves propagate exactly.

In deep water with unit gravity and carrier wavenumber one, the fast moving-frame second harmonic has angular frequency `2+√2`. The critical step divided by the linear carrier period is [resonant-fraction](@number). The two-harmonic branch, continuous spectrum and first-order slopes are derived in [step-resonance](@manual).

[The leading Floquet multiplier modulus `ρ` near the step fraction 0.292893 of a linear period at West order `M = 2`. Crosses give the predicted excess radii at amplitude one thousandth.](@drawing:step-resonance)

[Download the values for this figure](@data:step-resonance)

## Measure the complete map

The [time tutorial](tutorial-time-integrators.md) compares classical fourth order in the frame of [Lawson1967](@cite), the advancing formula of [Cash1990](@cite) and the exponential method of [Cox2002](@cite). Differentiate a laboratory step followed by translation into the travelling frame. At the collision all three radii exceed one at the tested amplitude. Reducing the step to one thirty-second of a period escapes this interval.

## Decide whether to refine

Vary the step at fixed band and amplitude, then refine the band separately. The local half-width is proportional to amplitude and depends on the advancing formula. A low advective number offers no general guarantee. An adaptive calculation needs its accepted lengths checked as well as its proposed cap. The [reversal test](reversal.md) alone can miss an incorrect outward phase.
