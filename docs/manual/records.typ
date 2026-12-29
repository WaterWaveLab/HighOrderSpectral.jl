// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Which file can continue a run? <checkpoint>

A sampled surface answers what the wave looked like. Resuming an adaptive calculation also requires the stepper's memory. Include that memory at an accepted endpoint when an interruption must leave the future samples unchanged. Load HDF5 explicitly to enable the file methods. Native files support `Float32` and `Float64`.

#drawing("checkpoint-clock",caption:[A checkpoint inside the ramp must retain the elapsed adjustment time. The dots represent accepted steps, independent of the output schedule.],placement:none) <fig-checkpoint-clock>

== A native state and an accepted step

```julia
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
```

The shared `waterwavelab-hdf5` format identifies the library, schema version, scalar type, periodic box and graph representation. The group `domain` stores lengths, sizes, density, gravity, depth, strict-band flag, order, truncation and number type. The group `state` contains `time` and the real arrays `eta_real`, `eta_imag`, `psi_real` and `psi_imag`. The Fourier coefficients already use series normalization. The groups `diagnostics` and `gauges` reserve the shared locations. Extra metadata such as the initial seed go under `attributes`. Native scales are one. Read an ordinary record with `load_state(path; sample=1)` or use the default last sample.

The restart group has its own version-two codec, separate from the schema version. It records the exact accepted state, method, fixed or adaptive step position, start, compensated current and final times, last step and error, energy and its rounding term, method memory, sampling schedule and model descriptor. The descriptor includes adjustment duration, power and epoch, precision and representation. The controller state, reused endpoint forces and polynomial histories are needed when active. A split mean stores the scalar quadrature with its two spectra. Deterministic restart rejects random forcing. Random initial phases already reside in the state.

The decoder accepts a closed set of constructors and checks times, types, steps and model agreement. Resume with the saved state and descriptor without replacing the method. Reproducing the bits presumes the same arithmetic, solver implementation and transform environment. Altering the accepted state requires a new run at the saved time. The legacy version-one native file permits state import, with density one when absent. An old restart payload is flagged as incompatible. It supplies no continuation guarantee.

== Exporting a physical record

For HOSM v2.1 exchange in the setting of @Ducrozet2026 use `layout=:hosm`. Supply physical length and time per simulation unit $l_0,t_0>0$ satisfying $g l_0/t_0^2≈9.81$ in SI. Multiply coordinates, depth and elevation by $l_0$, time by $t_0$ and potential by $l_0^2/t_0$. The group `grid` holds `x` and `y`. The group `spatial_fields` holds `time`, `eta`, `psi` and `phi_z0`. The last array samples the sum of the flat traces in @triangle. Since harmonics differing by a node count coincide on the grid, add all such coefficients with both signs before transforming. That sampling operation is appropriate for export. A nonlinear rate instead requires @padding.

The writer appends time along the last Julia dimension after reversing spatial axes for disk. A Python reader sees time first and then the native horizontal order. A line in the physical export has a singleton transverse dimension. The following reader checks a physical record with at least one sample.

```python
import h5py
with h5py.File("fields.h5", "r") as record:
    fields = record["spatial_fields"]
    times = fields["time"][:]
    heights = fields["eta"]
    assert heights.shape == (len(times), *record["grid/x"].shape)
    assert fields["phi_z0"].shape == heights.shape
    last = heights[-1, :, :]
```

An exported field record contains no solver history. Use the native checkpoint for continuation and the physical record for comparisons between codes.
