<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# How surface potential determines motion

Use the trace of the potential to distinguish vertical velocity, normal speed and the rate of elevation.

The variables of [Zakharov1968](@cite) are elevation `η` and surface potential `ψ`. The multiplicative factor between graph flux and normal speed is `√(1+|∇η|²)`. Vertical surface velocity is a third quantity. The proof in [flux](@manual) differentiates the trace on the moving surface.

## Build the trace by degree

The expansion of [West1987](@cite) and [Dommermuth1987](@cite) cancels each spurious higher-degree contribution to the prescribed surface potential. The flat derivative multiplies a Fourier coefficient by `k tanh(kd)` at depth `d`, or by `k` in deep water. Apply derivatives before multiplying by the elevation. See [equivalence](@manual) for the identity with [Craig1993](@cite).

[The cubic trace needs six vertical derivatives across three orders. Keeping whole velocity products adds terms beyond the triangle.](@drawing:degree-triangle)

## Compare two outputs

```jldoctest
using HighOrderSpectral
p = HOSProblem(PeriodicDomain(33,2pi); order=3, gravity=1)
u = stokes_wave(p; steepness=0.1).state
f = dirichlet_neumann(p,u)
v = normal_velocity(p,u)
@assert size(f) == size(v) == (33,)
@assert maximum(abs,f-v) > 0
println(length(v))

# output
33
```

The allocating flux follows the chosen evolution at the nodes. The spectral `dirichlet_neumann!` computes the consistent expansion. The `surface_velocity!` and `surface_velocity_grid!` calls give the vertical derivative at the surface. Use `velocity_grid` and `flat_traces!` to examine the intermediate spectra.

## Test the energy and mean

Use [cubic](@manual) for the equations in Appendix B of [Clamond2024](@cite). The energy in [canonical](@manual) has degree one higher than the rates, as the variational calculation of [Milder1990](@cite) suggests. The outer products identified by [Schaffer2008](@cite) can change the mean. The example in [volume](@manual) predicts that rate exactly.
