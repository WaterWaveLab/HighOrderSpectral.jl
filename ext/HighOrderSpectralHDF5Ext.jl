# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module HighOrderSpectralHDF5Ext

import HDF5
using HDF5: attrs, create_group, create_dataset, h5open, h5rewrite
using HighOrderSpectral: PeriodicDomain, HOSProblem, WaveState, West, DommermuthYue,
    velocity_grid, flat_traces!, physical!
import WaveTimeSteppers as W
using WaterWaveBase: HDF5_SCHEMA
import HighOrderSpectral as HOS
import HighOrderSpectral: save_state, load_state, open_record, record!

const FORMAT = "HighOrderSpectral"
const SCHEMA = HDF5_SCHEMA.version
const COMPONENTS = ("eta_real", "eta_imag", "psi_real", "psi_imag")

function check_precision(T)
    T in (Float32, Float64) ||
        throw(ArgumentError("HDF5 output supports Float32 and Float64. The number type $T needs an exact extended-precision encoding"))
end

# HDF5.jl reverses the Julia dimensions when passing them to the C library.
# On disk every spatial field has its x axis ahead of its y axis.
disk_axes(a::AbstractVector) = a
disk_axes(a::AbstractMatrix) = permutedims(a)
disk_components(u) = (real.(u.eta), imag.(u.eta), real.(u.psi), imag.(u.psi))

function write_problem(file, p)
    g = create_group(file, "domain")
    g["sizes"] = collect(Int64, p.domain.sizes)
    g["lengths"] = collect(p.domain.lengths)
    a = attrs(g)
    a["density"] = p.density
    a["strict_band"] = all(isodd, p.domain.sizes)
    a["number_type"] = string(eltype(p.domain))
    a["depth"], a["gravity"], a["order"] = p.depth, p.gravity, Int64(p.order)
    a["truncation"] = string(nameof(typeof(p.truncation)))
end

function read_problem(file)
    g = file[haskey(file,"domain") ? "domain" : "problem"]
    a = attrs(g)
    typename = a["number_type"]
    T = typename == "Float32" ? Float32 : typename == "Float64" ? Float64 :
        throw(ArgumentError("unrecognized native number type $typename"))
    sizes = Tuple(Int.(read(g, "sizes")))
    a["strict_band"] == all(isodd, sizes) || throw(ArgumentError("inconsistent strict band and grid sizes"))
    domain = PeriodicDomain(sizes, Tuple(read(g, "lengths")); T)
    name = a["truncation"]
    truncation = name == "West" ? West() : name == "DommermuthYue" ? DommermuthYue() :
        throw(ArgumentError("unrecognized native truncation $name"))
    HOSProblem(domain; order=Int(a["order"]), depth=a["depth"], gravity=a["gravity"], density=get(a,"density",one(T)), truncation)
end

include("hosm.jl")
include("restart.jl")

struct RecordWriter{P,F,D,V,X}
    file::F
    problem::P
    time::D
    fields::V
    work::X
    lock::ReentrantLock
end

function series_dataset(group, name, T, dims)
    chunk = isempty(dims) ? (128,) : (min.(dims, 128)..., 1)
    create_dataset(group, name, T, ((dims..., 0), (dims..., -1)); chunk)
end

function init_record(file, p, work, metadata, clock_type)
    T = eltype(p.domain)
    a = attrs(file)
    a["package_version"] = string(pkgversion(HOS))
    user = attrs(create_group(file, "attributes"))
    for (k,v) in pairs(metadata)
        user[String(k)] = v isa Symbol ? String(v) : v
    end
    if isnothing(work)
        a["schema_format"], a["schema_version"] = HDF5_SCHEMA.format, SCHEMA
        a["library"], a["scalar_type"] = FORMAT, string(T)
        a["domain_type"], a["surface_representation"] = "PeriodicBoxDomain", "GraphSurface"
        create_group(file,"diagnostics")
        create_group(file,"gauges")
        write_problem(file, p)
        g = create_group(file, "state")
        names = COMPONENTS
        dims = reverse(p.domain.spectral_size)
    else
        write_grid(file, p, work)
        g = create_group(file, "spatial_fields")
        names = ("eta", "psi", "phi_z0")
        dims = reverse(hosm_size(p))
    end
    fields = [series_dataset(g, name, T, dims) for name in names]
    times = series_dataset(g, "time", clock_type, ())
    RecordWriter(file, p, times, fields, work, ReentrantLock())
end

function open_record(path::AbstractString, p::HOSProblem; layout=:native,
                     length_scale=1, time_scale=1, attributes...)
    T = eltype(p.domain)
    check_precision(T)
    layout in (:native, :hosm) || throw(ArgumentError("unknown HDF5 layout=:$layout (expected :native or :hosm)"))
    if layout === :native && (length_scale != 1 || time_scale != 1)
        throw(ArgumentError("native output preserves simulation units directly (got length_scale=$length_scale, time_scale=$time_scale; use layout=:hosm for SI unit conversion)"))
    end
    haskey(attributes, :restart) && throw(ArgumentError("restart history belongs in save_state(path, problem, state; time=..., restart=out.restart), not open_record"))
    work = layout === :hosm ? HOSMFields(p, length_scale, time_scale) : nothing
    file = h5open(path, "w")
    try
        init_record(file, p, work, attributes, Float64)
    catch
        close(file)
        rethrow()
    end
end

function open_record(f::Function, path::AbstractString, p::HOSProblem; kwargs...)
    w = open_record(path, p; kwargs...)
    try
        f(w)
    finally
        close(w)
    end
end

Base.isopen(w::RecordWriter) = isopen(w.file)
Base.close(w::RecordWriter) = lock(w.lock) do
    close(w.file)
end

function Base.show(io::IO, w::RecordWriter)
    layout = isnothing(w.work) ? :native : :hosm
    open_flag = isopen(w)
    nsamp = open_flag ? length(w.time) : 0
    print(io, "RecordWriter(layout=:", layout, ", open=", open_flag)
    open_flag && print(io, ", samples=", nsamp)
    print(io, ", grid=", w.problem.domain.sizes, ")")
end

function record!(w::RecordWriter, time::Real, u::WaveState)
    lock(w.lock) do
        isopen(w) || throw(ArgumentError("cannot call record! on a closed RecordWriter (open a new writer or call record! inside the open_record do-block)"))
        p = w.problem
        eltype(u.eta) === Complex{eltype(p.domain)} || throw(ArgumentError("state precision $(eltype(u.eta)) differs from problem precision Complex{$(eltype(p.domain))}"))
        HOS.check_state(p,u)
        time isa AbstractFloat && check_precision(typeof(time))
        t = isnothing(w.work) ? time : time * w.work.seconds
        t = convert(eltype(w.time), t)
        isfinite(t) || throw(ArgumentError("the sample time must be finite"))
        fields = isnothing(w.work) ? disk_components(u) : physical_fields!(w.work, p, u)
        n = length(w.time)
        try
            for (ds, values) in zip(w.fields, fields)
                a = disk_axes(values)
                HDF5.set_extent_dims(ds, (size(a)..., n+1))
                ds[ntuple(i -> Colon(), ndims(a))..., n+1] = a
            end
            HDF5.set_extent_dims(w.time, (n+1,))
            w.time[n+1] = t
        catch
            for ds in w.fields
                HDF5.set_extent_dims(ds, (ntuple(i -> size(ds,i),ndims(ds)-1)..., n))
            end
            HDF5.set_extent_dims(w.time, (n,))
            rethrow()
        end
        nothing
    end
end

function save_state(path::AbstractString, p::HOSProblem, u::WaveState; time,
                    restart=nothing, attributes...)
    check_precision(eltype(p.domain))
    if !isnothing(restart)
        restart isa W.EvolutionRestart{eltype(p.domain)} && isequal(time, restart.time.t) ||
            throw(ArgumentError("use restart history from the saved state at its accepted time"))
        HOS.check_restart(p,u,restart)
    end
    h5rewrite(abspath(path)) do file
        w = init_record(file, p, nothing, attributes, time isa Float32 ? Float32 : Float64)
        record!(w, time, u)
        isnothing(restart) || write_restart(file, restart)
    end
    path
end

function load_state(path::AbstractString; sample=:last)
    h5open(path, "r") do file
        a = attrs(file)
        legacy = get(a,"format","") == FORMAT && get(a,"schema_version",0) == 1
        legacy || (get(a,"schema_format","") == HDF5_SCHEMA.format &&
            get(a,"schema_version","") == SCHEMA && get(a,"library","") == FORMAT &&
            get(a,"domain_type","") == "PeriodicBoxDomain" &&
            get(a,"surface_representation","") == "GraphSurface" &&
            all(k -> haskey(file,k),values(HDF5_SCHEMA.groups))) ||
            throw(ArgumentError("unsupported HighOrderSpectral HDF5 schema"))
        p = read_problem(file)
        legacy || a["scalar_type"] == string(eltype(p.domain)) ||
            throw(ArgumentError("inconsistent precision metadata"))
        times = file["state/time"]
        ndims(times) == 1 && eltype(times) in (Float32,Float64) || throw(ArgumentError("invalid sample clock"))
        n = length(times)
        i = sample === :last ? n : sample
        i isa Integer && 1 <= i <= n || throw(ArgumentError("no native sample $sample in a record of length $n"))
        time = times[i]
        isfinite(time) || throw(ArgumentError("nonfinite sample clock"))
        parts = map(COMPONENTS) do name
            ds = file["state/" * name]
            dims = reverse(p.domain.spectral_size)
            size(ds) == (dims..., n) && eltype(ds) === eltype(p.domain) ||
                throw(ArgumentError("inconsistent dimensions or precision for $name"))
            disk_axes(ds[ntuple(j -> Colon(), length(dims))..., i])
        end
        state = WaveState(complex.(parts[1], parts[2]), complex.(parts[3], parts[4]))
        attributes = (; (Symbol(k) => v for (k,v) in attrs(file["attributes"]))...)
        HOS.check_state(p,state)
        haskey(attributes,:restart) && throw(ArgumentError("restart is a reserved attribute"))
        if haskey(file, "restart") && legacy
            attributes = merge(attributes,(legacy_restart=:incompatible_state_only,))
        elseif haskey(file, "restart")
            n == 1 || throw(ArgumentError("a checkpoint must contain exactly one sample"))
            restart = read_restart(file, p)
            HOS.check_restart(p,state,restart)
            isequal(restart.time.t, time) || throw(ArgumentError("restart time differs from sample time"))
            attributes = merge(attributes, (; restart))
        end
        (; problem=p, state, time, attributes)
    end
end

end
