// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Four experiments with checks <experiments>

Run the five parts of each experiment in order in the same Julia session. Each new experiment starts with its own definitions. The programs print measured answers and check their conclusions with assertions.

== Follow a Stokes wave for one period <train-test>

Predict the period, measure the displacement and find the grid choice that breaks momentum conservation. See @first-wave and @momentum for the derivations.

=== Predict the clock

The conformal wave of @Clamond2018b has unit fundamental wavenumber and gravity in these units. Linear theory predicts a period of `2π`. The nonlinear wave travels faster. Keep the original state as a reference.

#example("tut_stokes-1")

=== Measure the unshifted error

Advance a copy through one wavelength at the independent nonlinear speed. Compare the phase of the first harmonic, the true crest of the Fourier interpolant and the remaining error after aligning the first harmonic. A negative crest shift means a lag. The displacement need not equal the carrier shift when the shape changes.

#example("tut_stokes-2")

=== Lose a sine

The impulse argument of @Benjamin1982 needs translation symmetry. On eight nodes harmonic four has only a cosine. Predict a momentum rate per unit length of `−3/32` and test it both instantaneously and by a short step.

#example("tut_stokes-3")

=== Restore both signs

Add one node without changing the physical interval, fields or amplitude order. The sine is now present and both tests give zero to their stated accuracy.

#example("tut_stokes-4")

=== Expose the limit of reversal

A return through two linear periods can be closer than one outward circuit. Report the unshifted error, the outward carrier angle and the time used for each. On a line momentum is a scalar. Divide by density and period length for the rate in this example.

#example("tut_stokes-5")

== Separate amplitude order from grid error <order-test>

Count the work of cubic rates and decide when a higher order needs more harmonics or more digits. See @cubic and @digits for the derivations.

=== Count a cubic evaluation

The physical-variable equations in Appendix B of @Clamond2024 follow the consistent rule of @West1987. Expect zero mean flux and ten scalar transforms for the two cubic rates on a line.

#example("tut_zakharov_order-1")

=== Raise only the order

Keep 33 nodes, the conformal wave of @Clamond2018b and the stopping time fixed. Compare changes after one circuit at orders three, five and seven. A decreasing sequence here tests this wave and interval.

#example("tut_zakharov_order-2")

=== Retain the outer products

The rule of @Dommermuth1987 predicts a nonzero mean for the chosen pair of cosines. The cubic example gives `−3/4096`. Check the exact mean at six orders before blaming time integration.

#example("tut_zakharov_order-3")

=== Move the band edge

A second failure can occur even with the consistent rule. Perturb the same harmonic 112 by the same coefficient on two bands. Measure the high-mode difference in a linear energy norm after two periods. Moving the boundary reduces the gain in this case.

#example("tut_zakharov_order-4")

=== Change the arithmetic

The cancellation mechanism of @Nicholls2001a suggests an independent check. Compare the first 32 harmonics with the derivative of a travelling wave, rebuilding the data in each precision. Then verify that promotion of a saved state retains its original values. Use consistent lengths, gravity and time when repeating this test.

#example("tut_zakharov_order-5")

== Detect a numerical resonance <time-test>

Predict a step at which exact linear propagation can amplify a disturbance and compare three numerical maps. See @step-resonance and @chord for the derivations.

=== Locate a collision

Use the deep-water order-two train with unit gravity and fundamental wavenumber. The second harmonic in the moving frame has fast angular frequency `2+√2`. One turn gives a candidate dangerous step.

#example("tut_time_integrators-1")

=== Compare ordinary steps

Over ten linear periods monitor outward phase and energy for the pair of @Cash1990, a modification following @Eichwald2013, the two adaptive exponential pairs of WaveTimeSteppers and the method of @Verner1978. Import time methods from their own package.

#example("tut_time_integrators-2")

=== Tune the step

Use a five-node strict band. Differentiate the complete numerical step and frame shift by centred differences in eight real coordinates. Compare the integrating factor of @Lawson1967 with @Cash1990 and the exponential formula of @Cox2002. A radius exceeding one measures amplification of this map.

#example("tut_time_integrators-3")

=== Move away from the collision

Repeat at one thirty-second of the linear period. The same matrices now pass the stated bound. This is a specific detuning test. A different carrier or longer horizon needs another check.

#example("tut_time_integrators-4")

=== Ask what relaxation fixes

The chord of @Ketcheson2019 generalized to nonlinear energies by @Ranocha2020 reduces energy drift. Compare the outward phase independently. In a dimensional run report the adjusted time in seconds, the phase in radians, the step ceiling and both tolerances.

#example("tut_time_integrators-5")

== Prepare and restart a directional sea <sea-test>

Prescribe a significant height, add directional spreading and interrupt a run while bound harmonics are forming. See @spectrum and @checkpoint for the derivations.

=== Set a variance

Use the spectrum of @Hasselmann1973 with the angular-frequency convention of @Holthuijsen2007. The seed follows the stream of @Steele2014 and @Vigna2015. Expect four times the oscillatory elevation deviation to equal the chosen height.

#example("tut_random_sea-1")

=== Spread the same energy in angle

Give the forward half-plane a cosine-power density with exponent four. Confirm that transverse modes acquire amplitude while the prescribed variance stays fixed. The two realizations share a seed, but their occupied mode lists differ.

#example("tut_random_sea-2")

=== Start abruptly

Separate the effect of adjustment from random phases by switching to one known carrier. Begin without bound harmonics and remove the instantaneous carrier phase from each higher harmonic. The late fluctuations measure the cost of the abrupt start.

#example("tut_random_sea-3")

=== Ramp the nonlinear terms

Repeat with the adjustment of @Dommermuth2000 over two and four periods. Verify the fall of the fluctuations and check that the coherent part remains. The scores cover the same late interval in all three runs.

#example("tut_random_sea-4")

=== Resume at an accepted step

First enlarge the periodic cell of the localized wave from @Clamond2013 and check its return. Then interrupt the directional sea during adjustment. Compare the resumed and uninterrupted bits and write a separate physical record. The example maps one length unit to 9.81 metres and one time unit to one second. Preserve the seed, generator, grid, depth and ramp epoch.

#example("tut_random_sea-5")

