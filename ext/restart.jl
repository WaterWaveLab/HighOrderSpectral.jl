# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Closed, data-only codec for deterministic WaveTimeSteppers version 0.3.
# Every constructor is selected here. The file cannot name arbitrary Julia code.
const SIMPLE = (W.ClassicalRK4,W.LawsonRK4,W.LawsonRK43,W.LawsonBS32,
    W.LawsonCashKarp54,W.LawsonDP54,W.LawsonTsit54,W.ETDHeun21,W.ETDRK4,
    W.ETDRK43,W.ETDRK54,W.ETDRK54FSAL,W.DingKang43,W.Krogstad4,W.Krogstad43,
    W.HochbruckOstermann4,W.SSPRK22,W.SSPRK33,W.SSPRK43,W.SSPRK104,
    W.IMEXEuler,W.IMEXARS222,W.IMEXARS232,W.IMEXARS233,W.IMEXARS343,
    W.IMEXARS443,W.IMEXCNAB)
const ORDERED = (W.LawsonAdamsBashforth,W.LawsonVerner,W.IMEXSBDF)
const CONTROLLERS = (W.ElementaryController,W.PIController,W.SteadyController,W.H211b,W.H211PI)
const METHODS = (SIMPLE...,ORDERED...,W.ModifiedLawson,W.GeneralizedLawson,
    W.ImplicitMidpoint,W.SymmetricComposition,W.GaussLegendreRK,W.SDC,
    W.LaguerreStep,W.LawsonRungeKutta,W.Relaxation)
const NATIVES = (Float32,Float64,Int,Bool)
const ROOT_FIELDS = (:state,:method,:steps,:start,:time,:final,:last_step,:last_error,
    :energy,:energy_rounding,:memory,:rng,:saveat,:model)
const TUPLES = ((:first,:polynomial),(:previous,:older,:step,:older_step),
    (:warned,:alike,:counted_h,:checked,:first),(:past,:h),(:h,:rates,:states),
    (:sizes,:lengths,:depth,:gravity,:density,:order,:truncation,:adjustment,
     :representation,:precision_bits,:codec_version))
const AUX = (W.Moment,W.EqualSteps,W.AdaptiveSteps,HOS.DommermuthAdjustment)
const TYPES = (METHODS...,CONTROLLERS...,AUX...)

function write_node(parent,name,x)
    g = create_group(parent,String(name))
    a = attrs(g)
    if x === nothing
        a["kind"] = "none"
    elseif x isa Union{Float32,Float64,Int,Bool}
        a["kind"] = "number"
        a["value"] = x
    elseif x isa Rational{Int}
        a["kind"] = "fraction"
        a["num"],a["den"] = numerator(x),denominator(x)
    elseif x isa Symbol
        a["kind"],a["value"] = "symbol",String(x)
    elseif x isa Union{WaveState,HOS.GaugeState}
        a["kind"] = x isa WaveState ? "wave" : "gauge"
        u = x isa WaveState ? x : x.u
        for (k,v) in zip(COMPONENTS,disk_components(u))
            g[k] = disk_axes(v)
        end
        x isa WaveState || (a["shift"] = only(x.z))
    elseif x isa AbstractVector && eltype(x) in NATIVES
        a["kind"] = "vector"
        g["values"] = x
    elseif x isa NamedTuple
        i = findfirst(==(keys(x)),TUPLES)
        isnothing(i) && throw(ArgumentError("unsupported checkpoint fields $(keys(x))"))
        a["kind"],a["layout"] = "record",i
        for (k,v) in pairs(x)
            write_node(g,k,v)
        end
    elseif x isa Tuple || x isa Vector{<:Union{WaveState,HOS.GaugeState}}
        a["kind"] = x isa Tuple ? "tuple" : "history"
        a["count"] = length(x)
        for (i,v) in enumerate(x)
            write_node(g,string(i),v)
        end
    else
        i = findfirst(t -> x isa t,TYPES)
        isnothing(i) && throw(ArgumentError("unsupported checkpoint value $(typeof(x)), save the wave alone"))
        a["kind"] = "object"
        a["type"] = String(nameof(TYPES[i]))
        for k in fieldnames(typeof(x))
            write_node(g,k,getfield(x,k))
        end
    end
    nothing
end

function build_object(t,f)
    (t in SIMPLE || t in CONTROLLERS) && return t()
    t in ORDERED && return t(f.order)
    t === W.Relaxation && return t(f.method;f.frame)
    t in (W.GeneralizedLawson,W.ModifiedLawson) && return t(f.method,f.degree)
    t === W.LawsonRungeKutta && return t(;f.nodes,f.rows,f.weights,f.companion)
    t === W.LaguerreStep && return t(f.order;f.gamma,f.sweeps,f.tol)
    t === W.SDC && return t(;f...)
    t === W.SymmetricComposition && return t(f.base,f.weights;f.order)
    if t in (W.ImplicitMidpoint,W.GaussLegendreRK)
        isnothing(f.jacobian) || throw(ArgumentError("a checkpoint cannot restore a callback"))
        options = (;f.tol,f.maxiter,f.solver)
        return t === W.ImplicitMidpoint ? t(;options...) : t(f.stages;options...)
    end
    t in AUX || throw(ArgumentError("unsupported restart constructor"))
    t(values(f)...)
end

function read_node(g,p,depth=0)
    depth <= 16 || throw(ArgumentError("excessive restart nesting"))
    a = attrs(g)
    kind = a["kind"]
    T = eltype(p.domain)
    child(k) = read_node(g[String(k)],p,depth+1)
    record(ks) = NamedTuple{ks}(map(child,ks))
    if kind == "none"
        return nothing
    elseif kind == "number"
        v = a["value"]
        typeof(v) in NATIVES || throw(ArgumentError("unsupported checkpoint scalar"))
        return v
    elseif kind == "fraction"
        return Int(a["num"])//Int(a["den"])
    elseif kind == "symbol"
        return Symbol(a["value"])
    elseif kind in ("wave","gauge")
        parts = map(COMPONENTS) do k
            d = g[k]
            size(d) == reverse(p.domain.spectral_size) && eltype(d) === T ||
                throw(ArgumentError("inconsistent history layout for $k"))
            disk_axes(read(d))
        end
        x = WaveState(complex.(parts[1],parts[2]),complex.(parts[3],parts[4]))
        HOS.check_state(p,x)
        all(isfinite,x.eta) && all(isfinite,x.psi) || throw(ArgumentError("nonfinite history"))
        kind == "wave" && return x
        z = a["shift"]
        z isa T && isfinite(z) || throw(ArgumentError("invalid gauge shift"))
        return HOS.GaugeState(x,[z])
    elseif kind == "vector"
        eltype(g["values"]) in NATIVES || throw(ArgumentError("unsupported vector precision"))
        return read(g,"values")
    elseif kind == "record"
        i = a["layout"]
        i in eachindex(TUPLES) || throw(ArgumentError("unknown restart layout"))
        return record(TUPLES[i])
    elseif kind == "tuple" || kind == "history"
        n = Int(a["count"])
        0 <= n <= (kind == "history" ? 4 : 256) || throw(ArgumentError("invalid history length"))
        values = [child(string(i)) for i in 1:n]
        return kind == "tuple" ? Tuple(values) : values
    elseif kind == "object"
        typ = a["type"]
        i = findfirst(t -> String(nameof(t)) == typ,TYPES)
        i === nothing && throw(ArgumentError("unrecognized restart method or type $typ"))
        t = TYPES[i]
        return build_object(t,record(fieldnames(t)))
    end
    throw(ArgumentError("unrecognized checkpoint data $kind"))
end

function write_restart(file,r)
    isnothing(r.rng) || throw(ArgumentError("random forcing has no deterministic HOS checkpoint"))
    g = create_group(file,"restart")
    attrs(g)["hos_codec_version"] = Int32(2)
    fieldnames(typeof(r)) == ROOT_FIELDS || throw(ArgumentError("unsupported evolution layout"))
    for k in ROOT_FIELDS
        write_node(g,k,getfield(r,k))
    end
end

function read_restart(file,p)
    g = file["restart"]
    attrs(g)["hos_codec_version"] == 2 || throw(ArgumentError("unknown HOS restart version"))
    f = NamedTuple{ROOT_FIELDS}(map(k -> read_node(g[String(k)],p),ROOT_FIELDS))
    isnothing(f.rng) && f.method isa Union{W.TimeMethod,W.Relaxation} &&
        f.steps isa Union{W.AdaptiveSteps,W.EqualSteps} || throw(ArgumentError("invalid evolution descriptor"))
    f.time isa W.Moment && f.final isa W.Moment &&
        all(isfinite,(f.start,f.time.t,f.time.rest,f.final.t,f.final.rest,f.last_step)) &&
        all(isfinite,f.saveat) || throw(ArgumentError("invalid checkpoint times"))
    if f.steps isa W.EqualSteps
        0 <= f.steps.index <= f.steps.count && f.steps.h > 0 ||
            throw(ArgumentError("invalid fixed grid position"))
    else
        f.steps.max_step > 0 && f.steps.next >= 0 &&
            any(t -> f.steps.controller isa t,CONTROLLERS) || throw(ArgumentError("invalid controller"))
    end
    f.last_step isa eltype(p.domain) || throw(ArgumentError("inconsistent integration precision"))
    W.EvolutionRestart(values(f)...)
end
