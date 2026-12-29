<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Detect a numerical resonance

Predict a step at which exact linear propagation can amplify a disturbance and compare three numerical maps.

Run all five parts in order in one Julia session. See [step-resonance](@manual) and [chord](@manual) for the derivations.

## Locate a collision

Use the deep-water order-two train with unit gravity and fundamental wavenumber. The bound second harmonic travels with the carrier. A free disturbance at the same wavenumber can travel left. In the carrier frame its small-amplitude angular frequency is `2+√2`. One turn gives the candidate resonant step `h_res`.

[tut_time_integrators-1](@example)

[The five nodes resolve both components of the train. The carrier amplitude `e` and the bound harmonic amplitude `B` in the step calculation require different vertical scales.](@drawing:step-train)

## Compare ordinary steps

Over ten linear periods monitor outward phase and energy for the pair of [Cash1990](@cite), a modification following [Eichwald2013](@cite), the two adaptive exponential pairs of WaveTimeSteppers and the method of [Verner1978](@cite). Import time methods from their own package.

[tut_time_integrators-2](@example)

## Tune the step

Use a five-node strict band. Differentiate the complete numerical step and frame shift by centred differences in eight real coordinates. Compare the integrating factor of [Lawson1967](@cite) with [Cash1990](@cite) and the exponential formula of [Cox2002](@cite). A radius exceeding one measures amplification of this map.

[tut_time_integrators-3](@example)

To see what happens inside one resonant step, take 384 small steps. Subtract runs with opposite perturbations to isolate the fast second harmonic.

[The carrier moves right and the fast disturbance moves left. Each curve has unit initial amplitude. Their crests nearly coincide again after one resonant step.](@animation:step-encounter)

## Move away from the collision

Repeat at one thirty-second of the linear period. The same matrices now pass the stated bound. This is a specific detuning test. A different carrier or longer horizon needs another check.

[tut_time_integrators-4](@example)

[All three maps amplify a disturbance at resonance. With the shorter step the excess of the spectral radius over one is too small to see on this scale.](@drawing:step-growth)

## Ask what relaxation fixes

The chord of [Ketcheson2019](@cite) generalized to nonlinear energies by [Ranocha2020](@cite) reduces energy drift. Compare the outward phase independently. In a dimensional run report the adjusted time in seconds, the phase in radians, the step ceiling and both tolerances.

[tut_time_integrators-5](@example)

