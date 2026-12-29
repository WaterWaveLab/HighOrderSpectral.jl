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

Run [the travelling train](docs/examples/tut_stokes.jl), [order and precision](docs/examples/tut_zakharov_order.jl), [time integration](docs/examples/tut_time_integrators.jl) and [a directional sea with restart](docs/examples/tut_random_sea.jl). Each script starts a separate experiment. Run its five parts in order in one session.

The [model catalogue](docs/src/models.md) and [bibliography](docs/refs.bib) give the sources for the equations, methods and examples. The [manual source](docs/manual/manual.typ) includes the proofs and the [online guide](docs/src/index.md) leads to the same measured values and programs. The [reference](docs/src/reference.md) lists the public calls. Read the [verification guide](docs/src/verification.md) before interpreting a small energy or return error. The release documentation belongs at [WaterWaveLab](https://waterwavelab.org/docs/HighOrderSpectral/).

## Citation and licence

Cite Dr. Denys Dutykh, HighOrderSpectral.jl, version 0.1.0, WaterWaveLab, using [the citation file](CITATION.cff). See the [GNU Affero General Public License, version 3 only](LICENSE), [commercial licensing](COMMERCIAL.md), [contributors](CONTRIBUTORS.md) and [support](SUPPORT.md).
