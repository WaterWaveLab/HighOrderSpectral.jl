<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Does the water travel with the crest?

A crest advances by a wavelength in one period. A floating marker makes a much shorter journey. Which motion should you measure, and when can you safely redistribute the markers?

Run all five parts in order in one Julia session with HighOrderSpectral, WaterWaveBase and WaveTimeSteppers. The examples use a periodic surface, unit gravity, unit density and no imposed current. See [mel-hos](@manual) for the derivations and the energy counterexample.

## Predict a particle’s displacement

The wave has amplitude `a`, wavenumber `k`, depth `d` and frequency `ω` given by `ω² = gk tanh(kd)`. The leading horizontal excursion cancels over `T = 2π/ω`. The next term gives the surface Stokes drift speed `Uₛ = a²kω cosh(2kd)/(2 sinh²(kd))`. Deep water gives `Uₛ = a²kω`. These are the surface values in [Stokes1847](@cite), equations (23) and (24). The supplement by [Stokes1880](@cite) discusses the choice of current.

Predict `T Uₛ` before running the calculation. For `a = 10⁻⁴` and `k = 1` the deep-water displacement is `2π × 10⁻⁸`. Average the signed displacements over all starting phases. A fixed grid samples nonzero velocities while its own coordinates stay put.

[tut_mel_hos-1](@example)

## Find the smallest gap

Use the steady wave of [Clamond2018b](@cite) with half the crest-to-trough height times `k` equal to 0.25. The marker equations of [Fouques2020](@cite) follow water moving to the right near the crest and back near the trough. As the crest overtakes the water, neighbouring markers draw together. Include the gap across the periodic seam.

Compare the reconstructed elevation with an independent Eulerian integration after half a nonlinear period. Then reverse the potential and repeat the journey. The outward comparison measures agreement between the two models. The round trip measures how closely the markers retrace their paths.

[tut_mel_hos-2](@example)

[The crest travels a wavelength in one period. Hollow circles mark the starting points of five particles. Each filled circle ends to the right of its start. The vertical scale is enlarged.](@animation:hos_mel_markers)

## Challenge the energy reading

The relative energy change is close to roundoff. Does that guarantee exact conservation? Keep the material rates and take the first order of [West1987](@cite) on a flat surface with potential `A cos x + B cos 2x`. The Eulerian potential rate is the material rate minus horizontal advection. The instantaneous Hamiltonian rate is `π A²B`, positive for the amplitudes below. The order-two Hamiltonian includes a surface derivative that cancels this rate at the flat instant.

The two Hamiltonians agree in value there. Perturb both surface fields along their Eulerian time derivatives to distinguish the slopes. Then compare orders five and eleven on the steep wave. Finally hold order and time step fixed and refine the grid from 17 to 65 markers. The spatial comparison uses an 81-marker reference at 512 common positions.

[tut_mel_hos-3](@example)

[The gaps range from 0.5775 to 1.7314 times the initial spacing. The drift measurements follow the small-amplitude prediction. The order-one energy rate changes sign with the second amplitude while the order-two rate vanishes at the flat instant.](@drawing:hos_mel_clustering)

## Redistribute before the surface folds

Positive gaps alone can miss a fold between samples. The first map has minimum derivative `1 − 8 × 0.13 = −0.04`. Both diagonal derivatives of the second map equal one, yet its determinant is `1 − 1.1² = −0.21` at the origin. The solver rejects both maps.

Return to the valid steep wave. The call to `mel_regrid!` samples elevation and potential at uniform horizontal positions and resets the displacements. The reconstructed grid values stay unchanged. Particle identity is lost, so finish any drift measurement first.

[tut_mel_hos-4](@example)

## Choose a speed for a crossing sea

Combine two waves with wavevectors `(1, 1)` and `(2, −1)` in a square of side `2π`. The horizontal marker speed is a fraction `α` of the fluid velocity. The choices `:lagrangian`, `:semi_lagrangian` and `:eulerian` set `α` to one, one half and zero. The last two choices include tangential transport in both surface equations.

[tut_mel_hos-5](@example)

Use full speed to measure particle paths, half speed to reduce marker distortion and fixed positions for a gauge. Compare heights at common horizontal coordinates. The example uses the common amplitude cutoff of [West1987](@cite). The velocity truncation of [Dommermuth1987](@cite) is also available through `truncation=DommermuthYue()`. Keep depth and horizontal position in the same length unit, elevation positive upwards and potential in length squared per time. A folded surface is outside the graph model.
