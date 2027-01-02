<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Which offshore changes raise a crest?

Predict how a change in the initial wave affects a later crest, then extract the incident flow that a local solver needs near a structure.

Run the five parts in order in one Julia session with HighOrderSpectral, DoubleFloats and WaterWaveBase available. The proofs and the conventions for flux and pressure are in [adjoint-coupling](@manual).

## Weigh the last cosine

Start with eight nodes over eight metres. The last cosine alternates between one and minus one at every sample. Its squared samples sum to eight, yet its square integrates to four. Predict which number belongs in a derivative of the continuous Fourier interpolant.

The test uses the order-four surface equations of [West1987](@cite). The operation `jacobian_action` propagates a change `v` in the state. The reverse operation `adjoint_action` carries a weight `w` on the rates back to the state. Both ways of evaluating `⟨w,Jv⟩ = ⟨J* w,v⟩` must agree. The test deliberately gives the last cosine full weight once to see what breaks.

[tut_adjoint_coupling-1](@example)

## Predict the change at the crest

Switch to sixteen nodes over eight metres in two metres of water. After ten integrating-factor steps of `1/32 s` following [Lawson1967](@cite), the highest sample lies at `x = 4 m`. The code checks that this sample stays strictly highest for every perturbation. A tie would require a different treatment of the maximum.

Give the initial elevation and potential the joint change `h v`, with dimensionless `h`. The terminal weight represents evaluation at the crest. The two components of `ac_full.gradient` give the sensitivity to arbitrary initial changes in elevation and potential. Pairing them with `v` predicts a decrease of about `0.240 mm` for `h = 0.001`. Check that prediction by propagating the same direction through all four stages independently.

[tut_adjoint_coupling-2](@example)

Large increments retain higher derivatives of the response. Very small increments subtract nearly equal heights. Among these eight trials the smallest error occurs near `h = 10⁻⁵`. The adjoint requires no perturbation size.

## Decide how many states to keep

Suppose memory holds only three saved starts. The schedule of [Griewank2000](@cite) then takes fifteen unrecorded advances. The first nine reach the start of the last step. The remaining six replace states that were discarded. Each reversed step also evaluates its own stages once in either run.

[tut_adjoint_coupling-3](@example)

[The circles and squares give absolute errors of centred differences relative to the adjoint. The dotted lines mark one machine epsilon in metres for each precision. Both tangent checks lie below those lines. The filled circle on the right marks six extra advances with three stored states. Every budget gives the same gradient.](@drawing:hos_adjoint_accuracy)

## Supply a vertical section to a local solver

Take the final state as the incident wave. The harmonic continuation of [Dommermuth1987](@cite) gives potential, velocity and acceleration at fixed points. The time argument labels this snapshot. It does not advance the wave. The outward bed normal points down and the column beneath the crest uses a normal pointing right.

The last input cosine has index eight. Four factors can reach index 32, so 65 columns distinguish both signs of every retained harmonic. For a mode of magnitude `k`, the centred vertical difference of `w` across `z ± h` multiplied by `k/(2 sinh(kh))` gives the exact vertical derivative. Add the horizontal derivative of `u` to check Laplace’s equation. The pressure in pascals excludes the hydrostatic contribution `−ρgz`.

[tut_adjoint_coupling-4](@example)

## Separate incoming flow from the local response

Put the trial structure at `x = 4.5 m`. A stationary wall requires a scattered normal velocity equal to minus the incident flux `dphi_I_dn`. Here a prescribed smooth bump in elevation and potential lets us test the interaction before solving any body problem.

The sum of the two elevations moves the surface on which both potentials must be evaluated. Use `trace=:total_surface` for the scattered potential on that common graph, following [Ducrozet2014](@cite), equations (3) to (5). Use the default `:canonical` instead if the scattered input is already the difference of the total and incident surface potentials on their own graphs.

[tut_adjoint_coupling-5](@example)

[The section at 0.3125 s shows dynamic pressure in pascals and velocity arrows from the bed to the free surface. Each arrow spans the local velocity multiplied by two thirds of a second in physical coordinates. The vertical guide at 4.5 m marks the centre of the prescribed disturbance. The incident and scattered elevation rates add to the coupled rate.](@drawing:hos_offshore_handoff)

The undisturbed input gives exactly zero scattered forcing. With the bump present, `interaction` measures the part of the scattered rate lost by evolving the bump alone. The final difference check moves both graphs and tests the time derivative of the transferred incident potential.
