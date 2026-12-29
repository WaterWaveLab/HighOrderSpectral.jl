<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Save the history needed to resume

A native checkpoint can continue an interrupted solver while a physical field record serves comparisons at common times.

Load HDF5 explicitly. Native records retain normalized spectra in simulation units with Float32 or Float64 data. The shared `waterwavelab-hdf5` schema and the version-two restart payload have separate version identifiers. See [checkpoint](@manual) for the stored quantities and Python array order.

[A checkpoint inside the ramp must retain the elapsed adjustment time. The dots represent accepted steps, independent of the output schedule.](@drawing:checkpoint-clock)

## Resume the same calculation

```jldoctest
using HighOrderSpectral, HDF5
p = HOSProblem(PeriodicDomain(33,2pi); order=5, gravity=1)
u = stokes_wave(p; steepness=0.1).state
part = evolve!(u,p,4pi; stop_after=5)
mktempdir() do folder
    path = joinpath(folder,"train.h5")
    save_state(path,p,u; time=part.time, restart=part.restart)
    c = load_state(path)
    run = evolve!(c.state,c.problem,c.attributes.restart)
    @assert run.time == 4pi
end
println("The resumed clock reached the target.")

# output
The resumed clock reached the target.
```

Keep the accepted state, controller, clock, method history, adjustment and potential gauge together. An altered state or method requires a fresh integration. The older native version-one format imports the wave only. The [directional example](tutorial-random-sea.md) checks both spectra bit for bit after interrupting the ramp of [Dommermuth2000](@cite).

## Export physical fields

The HOSM v2.1 exchange layout associated with [Ducrozet2026](@cite) uses `layout=:hosm` and requires `gravity * length_scale / time_scale^2 ≈ 9.81`. The group `spatial_fields` holds time in seconds, elevation in metres and two potentials in square metres per second. The variable `psi` is the surface potential and `phi_z0` is the summed flat trace. Python sees time, longitudinal index and transverse index in that order. A line has transverse size one. Keep a native checkpoint alongside any export that must be continued.
