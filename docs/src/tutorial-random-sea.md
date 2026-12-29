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

## Start abruptly

Separate the effect of adjustment from random phases by switching to one known carrier. Begin without bound harmonics and remove the instantaneous carrier phase from each higher harmonic. The late fluctuations measure the cost of the abrupt start.

[tut_random_sea-3](@example)

## Ramp the nonlinear terms

Repeat with the adjustment of [Dommermuth2000](@cite) over two and four periods. Verify the fall of the fluctuations and check that the coherent part remains. The scores cover the same late interval in all three runs.

[tut_random_sea-4](@example)

## Resume at an accepted step

First enlarge the periodic cell of the localized wave from [Clamond2013](@cite) and check its return. Then interrupt the directional sea during adjustment. Compare the resumed and uninterrupted bits and write a separate physical record. The example maps one length unit to 9.81 metres and one time unit to one second. Preserve the seed, generator, grid, depth and ramp epoch.

[tut_random_sea-5](@example)

