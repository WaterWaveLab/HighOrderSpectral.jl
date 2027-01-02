<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Decide which error you measured

Refine time, band, amplitude order and arithmetic separately so a change in the wave has an interpretable cause.

The verification principles of [Roache1997](@cite), [Roy2005a](@cite) and [Oberkampf2010](@cite) separate agreement with a mathematical reference from validation against observations. See [validation](@manual) for the tests and their assumptions.

## Test the equations first

Check a linear harmonic, the mean shear, a signed convolution that leaves and re-enters the band and the even-grid momentum example. The truncations of [West1987](@cite) and [Dommermuth1987](@cite) can differ in their mean rates. Query `conserved_quantities` before testing energy or momentum. Use `excess_volume` for a signed drift in deep water because `volume` there is infinite.

## Test the derivative independently

```jldoctest
using HighOrderSpectral
p = HOSProblem(PeriodicDomain(33,2pi); order=3, gravity=1)
u = stokes_wave(p; steepness=0.1).state
v = WaveState(p)
v.psi[2] = 0.01im
a = jacobian_action(p,u,v)
f(h) = residual(p,WaveState(copy(u.eta),u.psi+h*v.psi))
h = 1e-5
approx = (f(h).eta-f(-h).eta)/(2h)
@assert maximum(abs,approx-a.eta) < 1e-8
println(maximum(abs,approx-a.eta) < 1e-8)

# output
true
```

Vary the increment and check both rates for a general perturbation. A centred difference loses digits when the increment is too small. The exact action differentiates every trace and carries out the same projection.

## Compare converged observables

Measure the outward phase before reversal. At fixed endpoint halve the time step twice. Repeat on a wider band with the same physical inputs, then raise order, then rebuild in a wider floating type. Compare the shared modes separately from the new tail. The flat-bed core solver intentionally excludes built-in spectral filtering and wave-breaking dissipation, while `VariableBedHOSProblem` adds uneven bathymetry, capillarity and visco-potential damping. Save the grid, precision, seed, clocks, rejected steps and diagnostic conventions with the run.
