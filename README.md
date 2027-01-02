<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# HighOrderSpectral.jl

Follow periodic gravity waves on a line or a rectangle over a flat bed. Compare the phase of a travelling train, the growth of its neighbours and the surface of a directional sea. The calculations evolve surface elevation and potential in the canonical variables of Zakharov (1968), using the truncations of West and coauthors (1987) or Dommermuth and Yue (1987).

## Install

Use Julia 1.10 or later. From a source checkout start Julia with `julia --project=.` and run `import Pkg; Pkg.instantiate()`. For installation by name once the release is available, add any missing registries and create a shared environment.

```julia
import Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("hos"; shared=true)
Pkg.add(["HighOrderSpectral", "WaterWaveBase", "WaveTimeSteppers",
         "DoubleFloats", "HDF5"])
```

Start the installed environment with `julia --project=@hos`. The first comparison needs only HighOrderSpectral. The tutorials use the additional packages.

## A crest with a known travel time

The conformal calculation of Clamond and Dutykh (2018) supplies the speed of a Stokes wave independently of the time integration. In deep water with unit gravity and carrier wavenumber one, travel through one wavelength takes slightly less than the linear period of `2π`. The relative change after one circuit should be about one part per million. The angle is in radians.

```julia
using HighOrderSpectral
p = HOSProblem(PeriodicDomain(33,2pi); order=5, gravity=1)
w = stokes_wave(p; steepness=0.1)
v = deepcopy(w.state)
t = 2pi/w.speed
evolve!(v,p,t; rtol=1e-10)
change = sqrt(sum(abs2,v.eta-w.state.eta)/sum(abs2,w.state.eta))
phase = angle(v.eta[2]/w.state.eta[2])
@assert 1e-8 < change < 1e-4
println((; change, phase))
```

The state changes in place. Preserve a copy before evolving. Odd grids retain both signs of the highest harmonic. Use a separate problem per concurrent calculation. Choose a consistent length and time scale, positive depth or `Inf` and a single-valued surface. The default density is one for `PeriodicDomain`. A WaterWaveBase periodic box supplies its own density, gravity and depth.

## Experiments and proofs

Follow the seven progressive tutorials ([the travelling train](https://waterwavelab.org/docs/HighOrderSpectral/tutorial-stokes.html), [order and precision](https://waterwavelab.org/docs/HighOrderSpectral/tutorial-zakharov-order.html), [time integration](https://waterwavelab.org/docs/HighOrderSpectral/tutorial-time-integrators.html), [a directional sea with restart](https://waterwavelab.org/docs/HighOrderSpectral/tutorial-random-sea.html), [variable bathymetry and visco-potential damping](https://waterwavelab.org/docs/HighOrderSpectral/tutorial-variable-bed-hos.html), [mixed Eulerian–Lagrangian markers](https://waterwavelab.org/docs/HighOrderSpectral/tutorial-mel-hos.html) and [discrete adjoints and offshore coupling](https://waterwavelab.org/docs/HighOrderSpectral/tutorial-adjoint-coupling.html)), with runnable scripts in `docs/examples/` (`make tutorials`). Each script starts a separate experiment; run its five parts in order in one session.

The [model catalogue](https://waterwavelab.org/docs/HighOrderSpectral/models.html) and [bibliography](docs/refs.bib) give the sources for the equations, methods and examples. The [mathematical manual](https://waterwavelab.org/docs/HighOrderSpectral/manual.pdf) (built from [docs/manual/manual.typ](docs/manual/manual.typ)) includes every proof, and the [online documentation](https://waterwavelab.org/docs/HighOrderSpectral/) leads to the same measured values and programs. The [API reference](https://waterwavelab.org/docs/HighOrderSpectral/reference.html) lists the public calls. Read the [verification guide](https://waterwavelab.org/docs/HighOrderSpectral/verification.html) before interpreting a small energy or return error.

## Citation and licence

Cite Dr. Denys Dutykh, HighOrderSpectral.jl, version 0.2.0, WaterWaveLab, using [the citation file](CITATION.cff). See the [GNU Affero General Public License, version 3 only](LICENSE), [commercial licensing](COMMERCIAL.md), [contributors](CONTRIBUTORS.md) and [support](SUPPORT.md).
