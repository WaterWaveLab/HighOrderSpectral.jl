// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Follow one crest <first-wave>

A wave travelling without change of shape provides a clock and a ruler. An error in speed moves the crest even if the energy stays constant. A change of shape can also move the crest relative to the first harmonic. Compare the unshifted profiles first.

Use Julia 1.10 or later in a fresh environment. For an installation by name once the release is available, add any missing registries and install the packages used below.

```julia
import Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.add(["HighOrderSpectral", "WaterWaveBase", "WaveTimeSteppers",
         "DoubleFloats", "HDF5"])
```

From a source checkout start Julia with `julia --project=.` and run `import Pkg; Pkg.instantiate()`. Install WaterWaveBase and WaveTimeSteppers as direct dependencies when importing them by name in another environment. The tutorials also use HDF5 and DoubleFloats. The supplied tutorial environment and `make tutorials` keep those dependencies separate from the solver.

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
println((; change,phase))
```

The constructor `HOSProblem` defaults to infinite depth (`depth = Inf`) and the consistent `West()` truncation. In the stored Fourier spectrum `v.eta`, index one holds the spatial mean and `v.eta[2]` holds the fundamental harmonic $k=1$. The steepness is $k H_w/2$ with $H_w$ the height from trough to crest. Lengths are in inverse carrier wavenumbers and time in inverse linear angular frequencies. The positive Fourier coefficient of a right-going wave rotates clockwise. The fundamental returns through one full turn at $t=2π/c$, so the angle in the example measures the residual in radians modulo $2π$. The linear period returned by `peak_period` is $2π$. Replacing the nonlinear speed by one would introduce a phase error before any numerical approximation.

The reference is the travelling wave of @Stokes1880 computed by the conformal method in @stokes. The evolution uses the degree cutoff of @West1987. Both norms in the example use the packed positive band of a zero-mean wave. The common factor of two in Parseval's identity cancels. Compare @fig-one-period. For a nonzero mean use the full weights in @nyquist.

== How far did the crest move?

#numbers-table("train-phase",compact:true)

For a pure shift through a fraction $f$ of the wavelength the first coefficient acquires the factor $exp(-2π i f)$. A positive phase error $θ$ therefore corresponds to a lag, with signed fraction $-θ/(2π)$. Multiply the final coefficient at harmonic $j$ by $exp(-i j θ)$ before measuring the aligned error. The nonzero remainder shows that the profile changed.

Locate the crest independently. In the coordinates of this example the derivative is $-2 sum_(j>0) j op("Im")(a_j exp(i j x))$ and the second derivative is $-2 sum_(j>0) j^2 op("Re")(a_j exp(i j x))$. The Newton iteration in @train-test starts at the maximum of the first harmonic. Its tail check bounds $sum_(j>1) j^2 abs(a_j)$ by $abs(a_1)/sqrt(2)$. Within $π/4$ on either side of the fundamental crest the curvature is then strictly negative, and near the trough strictly positive. Elsewhere the first derivative has the sign of the fundamental derivative. There is exactly one maximum per period. Its measured lag differs from the phase lag because the harmonics do not quite return together.

For longer records let $a_n$ now denote the fundamental at sample $t_n$. Add the increments $op("arg")(a_(n+1) overline(a_n))$ and add the predicted advance $k c(t_n-t_0)$ to the accumulated angle at sample $n$. This unwraps the phase if the fundamental stays nonzero and the actual phase change between samples stays below $π$ in magnitude. Halve the sampling interval to check for missed turns.

Work with a fresh copy of the state for every leg. A problem owns mutable Fourier buffers, so concurrent calculations need separate problems. The core `HOSProblem` treats inviscid gravity waves over a flat bed, while `VariableBedHOSProblem` (@variable-bed-hos) adds uneven bathymetry, capillarity, and visco-potential damping and `MELHOSProblem` (@mel-hos) tracks moving surface markers; the single-valued periodic graph description excludes overturning, breaking, dry beds, and bulk rotational vorticity. Loss of resolution near a crest calls for a new convergence test before a physical interpretation.
