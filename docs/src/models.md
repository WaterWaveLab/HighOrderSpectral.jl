<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Choose the surface equations

Match the order and the treatment of velocity products to the effect you need to measure.

The canonical variables are those of [Zakharov1968](@cite). The height and potential are both of degree one. The package applies a final Fourier projection to every rate. Use a periodic line or rectangle at positive depth or in deep water, with consistent lengths, time and gravity. The solver intentionally omits built-in spectral filtering, wave-breaking dissipation, wind forcing, variable bathymetry and interior fluid kinematics. See [choose](@manual) for the dispersion relation and [canonical](@manual) for the invariant.

[hos-linear](@model)

[hos-cubic-zakharov](@model)

[hos-west](@model)

[hos-dommermuth-yue](@model)

## Test the choice

With the default `West()`, order one is linear and order three is the physical-variable cubic system. The velocity-only rule keeps nonlinear terms even at order one. For a concrete distinction run [the mean-rate test](tutorial-zakharov-order.md). A change of order requires a new problem because the product grid and derivative work arrays depend on it.
