<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Separate amplitude order from grid error

Count the work of cubic rates and decide when a higher order needs more harmonics or more digits.

Run all five parts in order in one Julia session. See [cubic](@manual) and [digits](@manual) for the derivations.

## Count a cubic evaluation

The physical-variable equations in Appendix B of [Clamond2024](@cite) follow the consistent rule of [West1987](@cite). Expect zero mean flux and ten scalar transforms for the two cubic rates on a line.

[tut_zakharov_order-1](@example)

[The elevation completes one cycle while the surface potential completes three. The cubic elevation rate has positive and negative lobes that cancel in the mean.](@drawing:order-input)

## Raise only the order

Keep 33 nodes, the conformal wave of [Clamond2018b](@cite) and the stopping time fixed. Compare the relative elevation errors after one circuit at orders three, five and seven. A decreasing sequence here tests this wave and interval.

[tut_zakharov_order-2](@example)

[The solid curve follows the order-three wave over its reference period T. The dashed curve magnifies the computed elevation minus the translated initial profile by a factor of 1000.](@animation:order-motion)

## Retain the outer products

The rule of [Dommermuth1987](@cite) predicts a nonzero mean for the chosen pair of cosines. The cubic example gives `−3/4096`. Check the exact mean at six orders before blaming time integration.

[tut_zakharov_order-3](@example)

A vanishing mean does not tell us how far the crest has travelled. Return to the 33-node train and subtract the initial wave translated at its conformal speed at each time. Divide the norm of this difference by the initial elevation norm.

[The relative elevation error drops by about two orders of magnitude with each increase of two in amplitude order. The logarithmic plot starts at the first positive sample time.](@drawing:order-error)

## Move the band edge

A second failure can occur even with the consistent rule. Perturb harmonic 112 by the same amount on both bands. After two periods measure the difference in the linear energy norm over harmonics from 64 to the cutoff. Moving the boundary reduces the gain in this case.

[tut_zakharov_order-4](@example)

## Change the arithmetic

The cancellation mechanism of [Nicholls2001a](@cite) suggests an independent check. Compare the first 32 harmonics with the derivative of a travelling wave, rebuilding the data in each precision. Then verify that promotion of a saved state retains its original values. Use consistent lengths, gravity and time when repeating this test.

[tut_zakharov_order-5](@example)

