<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Follow a wave group across a submerged bar

After 112 s the highest sampled crest over the bar is 21.5% taller than its flat-bed counterpart. The energy over the bar changes by less than one part in a million. How can you tell shoaling from a numerical error? Predict a reflected wave, change the bottom order and grid separately, then measure the loss due to viscosity.

Run all five parts in order in one Julia session with HighOrderSpectral, WaterWaveBase and WaveTimeSteppers available. The examples use metres and seconds with gravity set to `1 m/s²` and density to `1 kg/m³`. See [variable-bed-hos](@manual) for the derivations.

## Predict the reflected wave

Give `VariableBedHOSProblem` the positive still-water depth `d`. A positive bed displacement `β` reduces the reference depth `h₀` to `d = h₀ − β`. A ripple `β = a sin(2kx)` scatters a wave of wavenumber `k` into a wave of wavenumber `−k` at the same frequency. The two waves travel in opposite directions.

For `k = 1`, `h₀ = 0.7` and `a = 0.001`, equations (4.6) to (4.8) of [Liu1998a](@cite) give a reflected fraction `aT/(4ω cosh²(h₀)) ≈ 0.001649735` after one period `T = 2π/ω`. The projection uses both elevation and potential to separate the two directions.

Check the potential independently on a different bed. The function `vb_bed` follows a streamline of a known harmonic flow. The exact correction at the reference bed is `−0.02 sin(3x) tanh(1.95)`. Compare it with `bed_potential!` as the bottom order rises from one to four. Each extra order cuts the error by about a factor of ten in this experiment.

[tut_variable_bed_hos-1](@example)

## Let the wave feel the bar

Launch the same right-going packet over a flat bed and over a bar that rises 0.46 m into water of depth 1 m. The independent bottom expansion of [Gouin2016a](@cite) keeps the bed correction at every surface order. The common cutoff of [West1987](@cite) retains quadratic surface terms here. Keep the grid, time step and initial spectra fixed. Compare the largest sampled elevations at 112 s, then compare the bar run with its own initial energy.

[tut_variable_bed_hos-2](@example)

## Choose between more modes and more bottom terms

Hold the 257 nodes fixed and use bottom order five as a comparison. The first-order profile differs by about 5.33 mm, more than half the incident amplitude. The fourth-order difference is about 0.025 mm. Treat order five as a numerical reference with its own error.

Keep bottom order three and repeat on 513 nodes. The grids have different sample locations, so compare common Fourier coefficients and add the fine-grid tail. The triangle inequality gives an upper bound of about 0.016 mm on the difference between the two interpolants. Raising the bottom order addresses the larger error here.

[tut_variable_bed_hos-3](@example)

## Separate the two losses

The free-surface terms in [DutykhDias2007](@cite) give the amplitude factor `exp(−2νk²t)`. The harmonic limit of the bottom memory in [Dutykh2008a](@cite) gives the leading additional rate `γᵦ = k√(νω/2)/sinh(2kh₀)`. The solver applies the sum at the reference depth. This approximation omits the transient memory and the shift in frequency.

The carrier has `k = 0.25 rad/m`. At 2,000 m depth the bed contribution is negligible. Dividing the shallow amplitude by the deep amplitude isolates the bottom factor. Energy decays at twice the amplitude rate for a single linear mode. The packet contains several modes that scatter and exchange energy.

[tut_variable_bed_hos-4](@example)

[The bed potential error is divided by one square metre per second. The relative difference from the leading Bragg prediction levels off near 10⁻⁷. The energy curves compare the two packet runs with a single carrier subject to surface loss alone or to both losses. The damped packet retains 40.5% of its energy and the carrier with both losses retains 42.3%.](@drawing:hos_variable_bed_conv)

[The same packet crosses the bar with and without damping. The solid curve shows the inviscid elevation and the dashed curve includes both losses. The lower graph has a separate vertical scale for the bed. The two initial profiles coincide.](@animation:hos_variable_bed_motion)

## Look behind an elliptical mound

Send an oblique train across a 48 m by 36 m periodic box. Use a linear surface and a second-order bed to isolate refraction. The incident wave has six periods along the long axis and one across it. Compare the largest absolute elevation in a strip downstream of the summit with that on the flank over the same range of `x`. The ratio exceeds 1.2 in both runs. This measures focusing in the sampled region at 20 s. The viscous run retains about 81% of its energy, and both runs preserve volume.

[tut_variable_bed_hos-5](@example)

[The near face cuts the submerged mound close to its summit at x = 16 m. The crests bend as the central part of the train slows. The inviscid solution at 20 s uses 129 by 97 nodes. The downstream to flank ratio is 1.281 on this grid and 1.276 on the tutorial grid. The depth is enlarged 5.6 times and the surface elevation 38 times.](@drawing:hos_variable_bed_blender)
