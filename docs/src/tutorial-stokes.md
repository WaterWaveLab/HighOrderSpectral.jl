<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Follow a Stokes wave for one period

Predict the period, measure the displacement and find the grid choice that breaks momentum conservation.

Run all five parts in order in one Julia session. See [first-wave](@manual) and [momentum](@manual) for the derivations.

## Predict the clock

The conformal wave of [Clamond2018b](@cite) has unit fundamental wavenumber and gravity in these units. Linear theory predicts a period of `2π`. The nonlinear wave travels faster. Keep the original state as a reference.

[tut_stokes-1](@example)

## Measure the unshifted error

Advance a copy through one wavelength at the independent nonlinear speed. Compare the phase of the first harmonic, the true crest of the Fourier interpolant and the remaining error after aligning the first harmonic. A negative crest shift means a lag. The displacement need not equal the carrier shift when the shape changes.

[tut_stokes-2](@example)

## Lose a sine

The impulse argument of [Benjamin1982](@cite) needs translation symmetry. On eight nodes harmonic four has only a cosine. Predict a momentum rate per unit length of `−3/32` and test it both instantaneously and by a short step.

[tut_stokes-3](@example)

## Restore both signs

Add one node without changing the physical interval, fields or amplitude order. The sine is now present and both tests give zero to their stated accuracy.

[tut_stokes-4](@example)

## Expose the limit of reversal

A return through two linear periods can be closer than one outward circuit. Report the unshifted error, the outward carrier angle and the time used for each. On a line momentum is a scalar. Divide by density and period length for the rate in this example.

[tut_stokes-5](@example)

