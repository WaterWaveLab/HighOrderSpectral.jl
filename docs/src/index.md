<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# HighOrderSpectral.jl

Follow periodic gravity waves on a line or rectangle and measure how the surface changes after a known wave travels one wavelength.

[The periodic surface over horizontal coordinate `x` defines the top of each water column. Still-water depth `d` runs from the flat bed to `z = 0`, total depth is `H = d + η`, and wave height `H_w` runs from trough to crest.](@drawing:surface-geometry)

## Install Julia packages

Use Julia 1.10 or later. From a source checkout start Julia with `julia --project=.` and run `import Pkg; Pkg.instantiate()`. For installation by name once the release is available, add any missing registries and create a shared environment.

```text
import Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("hos"; shared=true)
Pkg.add(["HighOrderSpectral", "WaterWaveBase", "WaveTimeSteppers",
         "DoubleFloats", "HDF5"])
```

Start the installed environment with `julia --project=@hos`. The first comparison needs only HighOrderSpectral. The tutorials use the additional packages.

## Compare one circuit

Use the wave of [Stokes1880](@cite) computed by the conformal method of [Clamond2018b](@cite). The evolution uses [West1987](@cite) with the amplitude cutoff applied to both rates. With unit gravity and fundamental wavenumber the linear period is `2π`. The nonlinear period is shorter. The final angle is in radians and the relative elevation change should be close to one part per million. See [first-wave](@manual).

```jldoctest
using HighOrderSpectral
p = HOSProblem(PeriodicDomain(33,2pi); order=5, gravity=1)
w = stokes_wave(p; steepness=0.1)
v = deepcopy(w.state)
t = 2pi/w.speed
evolve!(v,p,t; rtol=1e-10)
change = sqrt(sum(abs2,v.eta-w.state.eta)/sum(abs2,w.state.eta))
phase = angle(v.eta[2]/w.state.eta[2])
@assert 1e-8 < change < 1e-4
println(round(change; sigdigits=3))
println(round(phase; sigdigits=3))

# output
1.03e-6
6.96e-7
```

[period-errors](@table)

## Is the crest late?

A positive residual angle means a lag. A pure translation would shift the crest by `−phase/(2π)` wavelengths. Find the actual crest from the zero of the Fourier derivative and undo the fundamental rotation in each harmonic. The [train experiment](tutorial-stokes.md) carries out both calculations. A remaining relative error after alignment measures a change in shape.

[train-phase](@table)

[The upper panel compares the initial profile with its order-three return. The lower panel compares signed elevation changes at orders three, five and seven after one circuit.](@drawing:one-period)

[Download the values for this figure](@data:one-period)

## Choose the equations

Use consistent units and a single-valued graph over a flat or uneven periodic bed. The core flat-bed solvers are inviscid and unforced, while `VariableBedHOSProblem` adds uneven bathymetry, capillarity and visco-potential damping, `MELHOSProblem` tracks Lagrangian or mixed surface markers, and `adjoint_action`, `trajectory_adjoint` and `extract_offshore_boundary` supply exact discrete gradients and offshore boundary coupling. The [model catalogue](models.md) gives the assumptions behind each choice.

[models](@models)

## Run a controlled experiment

Start with [one train](tutorial-stokes.md) to test the period and the momentum. Vary [order and precision](tutorial-zakharov-order.md) before comparing [time methods](tutorial-time-integrators.md) and [a directional sea with restart](tutorial-random-sea.md). Then explore [variable bathymetry and visco-potential damping](tutorial-variable-bed-hos.md), [mixed Eulerian–Lagrangian markers](tutorial-mel-hos.md) and [discrete adjoints and offshore coupling](tutorial-adjoint-coupling.md). Run the five parts of each tutorial in order. Use the [reference](reference.md) for signatures and the [verification guide](verification.md) to design a refinement study.
