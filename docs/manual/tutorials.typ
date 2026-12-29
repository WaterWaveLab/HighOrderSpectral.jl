// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Four experiments with checks <experiments>

Run the five parts of each experiment in order in the same Julia session. Each new experiment starts with its own definitions. The programs print measured answers and check their conclusions with assertions.

== Follow a Stokes wave for one period <train-test>

Predict the period, measure the displacement and find the grid choice that breaks momentum conservation. See @first-wave and @momentum for the derivations.

=== Predict the clock

The conformal wave of @Clamond2018b has unit fundamental wavenumber and gravity in these units. Linear theory predicts a period of `2π`. The nonlinear wave travels faster. Keep the original state as a reference.

#example("tut_stokes-1")

#drawing("train-profile", placement:none, width:98%, caption:[The circles mark 33 samples in one wavelength. The weak higher harmonics sharpen the crest and flatten the trough. The crest rises farther above still water than the trough dips below it.]) <fig-train-profile>

=== Measure the unshifted error

Advance a copy through one wavelength at the independent nonlinear speed. Compare the phase of the first harmonic, the true crest of the Fourier interpolant and the remaining error after aligning the first harmonic. A positive carrier angle means a lag, so the corresponding displacement is negative. The bound on the higher harmonics in `st_crest` ensures a unique crest. Its shift can differ from the carrier shift when the shape changes.

#example("tut_stokes-2")

#animation("train-motion", placement:none, width:98%, caption:[The crest travels to the right over one nonlinear period $T$. The arrows show the vertical velocity of the water at the surface. Water rises ahead of the crest and falls behind it. (Animated on the online tutorial page.)]) <fig-train-motion>

=== Lose a sine

The impulse argument of @Benjamin1982 needs translation symmetry. On eight nodes harmonic four has only a cosine. Predict a momentum rate per unit length of `−3/32` and test it both instantaneously and by a short step.

#example("tut_stokes-3")

=== Restore both signs

Add one node without changing the physical interval, fields or amplitude order. The sine is now present and both tests give zero to their stated accuracy.

#example("tut_stokes-4")

#drawing("train-momentum", placement:none, width:98%, caption:[The fourth sine vanishes at every node of the eight-point grid. The lines on the left join samples. Over 100 steps of length 0.0001, only the eight-point grid shows a visible loss of momentum per unit length.]) <fig-train-momentum>

=== Expose the limit of reversal

Allow two linear periods for each leg of the round trip. The return can be closer to the initial wave than the result of one outward circuit. Report the unshifted error, the outward carrier angle and the time used for each. On a line momentum is a scalar. Divide by density and period length for the rate in this example.

#example("tut_stokes-5")

== Separate amplitude order from grid error <order-test>

Count the work of cubic rates and decide when a higher order needs more harmonics or more digits. See @cubic and @digits for the derivations.

=== Count a cubic evaluation

The physical-variable equations in Appendix B of @Clamond2024 follow the consistent rule of @West1987. Expect zero mean flux and ten scalar transforms for the two cubic rates on a line.

#example("tut_zakharov_order-1")

#drawing("order-input", placement:none, width:98%, caption:[The elevation completes one cycle while the surface potential completes three. The cubic elevation rate has positive and negative lobes that cancel in the mean.]) <fig-order-input>

=== Raise only the order

Keep 33 nodes, the conformal wave of @Clamond2018b and the stopping time fixed. Compare the relative elevation errors after one circuit at orders three, five and seven. A decreasing sequence here tests this wave and interval.

#example("tut_zakharov_order-2")

#animation("order-motion", placement:none, width:98%, caption:[The solid curve follows the order-three wave over its reference period $T$. The dashed curve magnifies the computed elevation minus the translated initial profile by a factor of 1000. (Animated on the online tutorial page.)]) <fig-order-motion>

=== Retain the outer products

The rule of @Dommermuth1987 predicts a nonzero mean for the chosen pair of cosines. The cubic example gives `−3/4096`. Check the exact mean at six orders before blaming time integration.

#example("tut_zakharov_order-3")

A vanishing mean does not tell us how far the crest has travelled. Return to the 33-node train and subtract the initial wave translated at its conformal speed at each time. Divide the norm of this difference by the initial elevation norm.

#drawing("order-error", placement:none, width:98%, caption:[The relative elevation error drops by about two orders of magnitude with each increase of two in amplitude order. The logarithmic plot starts at the first positive sample time.]) <fig-order-error>

=== Move the band edge

A second failure can occur even with the consistent rule. Perturb harmonic 112 by the same amount on both bands. After two periods measure the difference in the linear energy norm over harmonics from 64 to the cutoff. Moving the boundary reduces the gain in this case.

#example("tut_zakharov_order-4")

=== Change the arithmetic

The cancellation mechanism of @Nicholls2001a suggests an independent check. Compare the first 32 harmonics with the derivative of a travelling wave, rebuilding the data in each precision. Then verify that promotion of a saved state retains its original values. Use consistent lengths, gravity and time when repeating this test.

#example("tut_zakharov_order-5")

== Detect a numerical resonance <time-test>

Predict a step at which exact linear propagation can amplify a disturbance and compare three numerical maps. See @step-resonance and @chord for the derivations.

=== Locate a collision

Use the deep-water order-two train with unit gravity and fundamental wavenumber. The bound second harmonic travels with the carrier. A free disturbance at the same wavenumber can travel left. In the carrier frame its small-amplitude angular frequency is `2+√2`. One turn gives the candidate resonant step $h_"res"$.

#example("tut_time_integrators-1")

#drawing("step-train", placement:none, width:98%, caption:[The five nodes resolve both components of the train. The carrier amplitude `e` and the bound harmonic amplitude `B` in the step calculation require different vertical scales.]) <fig-step-train>

=== Compare ordinary steps

Over ten linear periods monitor outward phase and energy for the pair of @Cash1990, a modification following @Eichwald2013, the two adaptive exponential pairs of WaveTimeSteppers and the method of @Verner1978. Import time methods from their own package.

#example("tut_time_integrators-2")

=== Tune the step

Use a five-node strict band. Differentiate the complete numerical step and frame shift by centred differences in eight real coordinates. Compare the integrating factor of @Lawson1967 with @Cash1990 and the exponential formula of @Cox2002. A radius exceeding one measures amplification of this map.

#example("tut_time_integrators-3")

To see what happens inside one resonant step, take 384 small steps. Subtract runs with opposite perturbations to isolate the fast second harmonic.

#animation("step-encounter", placement:none, width:98%, caption:[The carrier moves right and the fast disturbance moves left. Each curve has unit initial amplitude. Their crests nearly coincide again after one resonant step. (Animated on the online tutorial page.)]) <fig-step-encounter>

=== Move away from the collision

Repeat at one thirty-second of the linear period. The same matrices now pass the stated bound. This is a specific detuning test. A different carrier or longer horizon needs another check.

#example("tut_time_integrators-4")

#drawing("step-growth", placement:none, width:98%, caption:[All three maps amplify a disturbance at resonance. With the shorter step the excess of the spectral radius over one is too small to see on this scale.]) <fig-step-growth>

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

#drawing("sea-spreading", placement:none, width:98%, caption:[Both initial surfaces have the same variance. The long crests on the left span the transverse direction. Spreading breaks them into shorter, oblique crests. The two maps use one elevation scale.]) <fig-sea-spreading>

=== Start abruptly

Separate the effect of adjustment from random phases by switching to one known carrier. Begin without bound harmonics and remove the instantaneous carrier phase from each higher harmonic. The score `bound` measures the part that follows the carrier. The score `free` measures fluctuations about that mean.

#example("tut_random_sea-3")

=== Ramp the nonlinear terms

Repeat with the adjustment of @Dommermuth2000 over two and four periods. Verify the fall of the fluctuations and check that the coherent part remains. The scores cover the same late interval in all three runs.

#example("tut_random_sea-4")

Return to the directional sea and follow it through the restart below. The maps evaluate the Fourier series between grid nodes. The pale regions include all the smaller waves.

#animation("sea-passage", placement:none, width:98%, caption:[The directional sea evolves over four peak periods $P$ with a two-period adjustment. Blue marks crests and red marks troughs. The pale central band groups elevations between $-0.04$ and $0.04$. Darker patches have magnitude above $0.06$. (Animated on the online tutorial page.)]) <fig-sea-passage>

=== Resume at an accepted step

First enlarge the periodic cell of the localized wave from @Clamond2013 and check its return. Then interrupt the directional sea during adjustment. Compare the resumed and uninterrupted bits and write a separate physical record. The example maps one length unit to 9.81 metres and one time unit to one second. Preserve the seed, generator, grid, depth and ramp epoch.

#example("tut_random_sea-5")

#drawing("sea-restart", placement:none, width:98%, caption:[The triangle marks the restart after 20 accepted steps. Read upwards in time along the section at $y=0$. The inclined bands trace rightward motion. The equality of both final spectra checks the restart more closely than the eye can.]) <fig-sea-restart>

