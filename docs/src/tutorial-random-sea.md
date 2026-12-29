<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Prepare and restart a directional sea

Prescribe a significant height, add directional spreading and interrupt a run while bound harmonics are forming.

Run all five parts in order in one Julia session. See [spectrum](@manual) and [checkpoint](@manual) for the derivations.

## Set a variance

Use the spectrum of [Hasselmann1973](@cite) with the angular-frequency convention of [Holthuijsen2007](@cite). The seed follows the stream of [Steele2014](@cite) and [Vigna2015](@cite). Expect four times the oscillatory elevation deviation to equal the chosen height.

[tut_random_sea-1](@example)

## Spread the same energy in angle

Give the forward half-plane a cosine-power density with exponent four. Confirm that transverse modes acquire amplitude while the prescribed variance stays fixed. The two realizations share a seed, but their occupied mode lists differ.

[tut_random_sea-2](@example)

[Both initial surfaces have the same variance. The long crests on the left span the transverse direction. Spreading breaks them into shorter, oblique crests. The two maps use one elevation scale.](@drawing:sea-spreading)

## Start abruptly

Separate the effect of adjustment from random phases by switching to one known carrier. Begin without bound harmonics and remove the instantaneous carrier phase from each higher harmonic. The score `bound` measures the part that follows the carrier. The score `free` measures fluctuations about that mean.

[tut_random_sea-3](@example)

## Ramp the nonlinear terms

Repeat with the adjustment of [Dommermuth2000](@cite) over two and four periods. Verify the fall of the fluctuations and check that the coherent part remains. The scores cover the same late interval in all three runs.

[tut_random_sea-4](@example)

Return to the directional sea and follow it through the restart below. The maps evaluate the Fourier series between grid nodes. The pale regions include all the smaller waves.

[The directional sea evolves over four peak periods P with a two-period adjustment. Blue marks crests and red marks troughs. The pale central band groups elevations between −0.04 and 0.04. Darker patches have magnitude above 0.06.](@animation:sea-passage)

## Resume at an accepted step

First enlarge the periodic cell of the localized wave from [Clamond2013](@cite) and check its return. Then interrupt the directional sea during adjustment. Compare the resumed and uninterrupted bits and write a separate physical record. The example maps one length unit to 9.81 metres and one time unit to one second. Preserve the seed, generator, grid, depth and ramp epoch.

[tut_random_sea-5](@example)

[The triangle marks the restart after 20 accepted steps. Read upwards in time along the section at y = 0. The inclined bands trace rightward motion. The equality of both final spectra checks the restart more closely than the eye can.](@drawing:sea-restart)

