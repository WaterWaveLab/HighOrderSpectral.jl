# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    save_state(path, problem, state; time, restart=nothing, attributes...)

Write an exact native HDF5 checkpoint (Float32 or Float64, atomic file
replacement). Pass `restart=run.restart` at the accepted endpoint of an
`evolve!` run to resume bit for bit via `load_state`. Extra keyword arguments
such as `seed=19871212` and `generator=:SplitMix64` are stored under
`/attributes`. Requires `using HDF5`.

The time must equal the accepted clock. The wave and physical model must match the restart exactly. Reuse the same arithmetic and transform backend for bitwise continuation. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral, HDF5

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> mktempdir() do dir
           path = joinpath(dir,"waves.h5")
           save_state(path,p,u; time=0.5);
           load_state(path).time == 0.5
       end
true
```
"""
function save_state end

"""
    load_state(path; sample=:last)

Read a native HighOrderSpectral HDF5 checkpoint or one sample (1-based integer
or `:last`) of a native time series. Returns `(problem, state, time,
attributes)`; checkpoints saved with `restart=out.restart` expose
`attributes.restart` ready to pass as the third argument to `evolve!`.
Requires `using HDF5`.

The first schema can supply a state. For a legacy checkpoint `attributes.legacy_restart` flags incompatible histories. Begin a fresh run from that wave. The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral, HDF5

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> mktempdir() do dir
           path = joinpath(dir,"waves.h5")
           save_state(path,p,u; time=0.5);
           load_state(path).state.eta == u.eta
       end
true
```
"""
function load_state end

"""
    open_record(path, problem; layout=:native, length_scale=1, time_scale=1, attributes...)
    open_record(f, path, problem; kwargs...)

Create an extensible HDF5 time series and return a `RecordWriter` (prefer the
`do writer ... end` form so the file closes automatically).

`layout=:native` stores exact Fourier-series normalized spectra in simulation
units (`length_scale` and `time_scale` must remain `1`). `layout=:hosm` writes
physical fields `eta`, `psi`, and still-water-plane potential `phi_z0` in SI
metres and seconds, checking that `gravity * length_scale / time_scale^2 ≈ 9.81`.
Requires `using HDF5`.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral, HDF5

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> mktempdir() do dir
           path = joinpath(dir,"waves.h5")
           open_record(w -> record!(w,0.0,u),path,p);
           load_state(path).time == 0
       end
true
```
"""
function open_record end

"""
    record!(writer, time, state)

Append one snapshot at `time` to an open `RecordWriter` created by
`open_record`. Pair with `zip(out.sample_times, out.samples)` from
`evolve!(...; saveat=...)` or resume across short windows to stream directly to
disk. Requires `using HDF5`.

The surface variables follow [West et al. (1987)](@cite:West1987).

```jldoctest
julia> using HighOrderSpectral, HDF5

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> u = WaveState(p); u.eta[2] = 0.01;

julia> mktempdir() do dir
           path = joinpath(dir,"waves.h5")
           open_record(w -> record!(w,0.0,u),path,p);
           load_state(path;sample=1).state.eta == u.eta
       end
true
```
"""
function record! end
