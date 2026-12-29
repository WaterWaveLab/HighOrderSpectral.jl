<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Separate short-wave gain from modulation

Move the upper Fourier cutoff while keeping the ripple, the carrier and the physical interval fixed.

The high-frequency questions raised by [Milder1990](@cite), [Lushnikov2005](@cite) and [Ambrose2014](@cite) concern the linearization about a moving surface. The calculation in [patch](@manual) derives the principal matrix for each truncation. A positive local coefficient can support short-wave growth. Its sign depends on the state, depth and order. The third coefficient for a sinusoidal background cancels at `tanh(d)=1/√3` in unit carrier coordinates.

[Perturb harmonic 112 on a deep-water train of steepness `0.2` at West order `M = 6` and measure the gain over two periods across cutoffs 120 to 192 (upper panel). The lower panel resolves the final difference by harmonic for cutoffs 128 and 192, normalized by the starting perturbation.](@drawing:ripple-gain)

[Download the values for this figure](@data:ripple-gain)

## Read the gain as a finite measurement

The [order experiment](tutorial-zakharov-order.md) perturbs harmonic 112, measures the difference in the upper band after two periods and divides by the initial difference. Repeat with smaller time steps and inspect the spectra above and below the perturbed harmonic. Changing the cutoff can move an interaction across the edge.

The limit in [edge](@manual) keeps amplitude times the square root of the cutoff fixed. The absence of a growing square-summable normal mode there permits finite transient gain. The similarity calculation in [shear](@manual) explains why a canonical change wholly within the band preserves the spectrum. Compare the physical [sideband experiment](initial-data.md) separately.
