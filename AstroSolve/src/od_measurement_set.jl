# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The measurements a fit uses, built from the records it fits. Three kinds of thing meet in an orbit
# determination: participants, the stations and spacecraft, which carry the physics; records, what
# was observed; and the interactions between them, one kind of measurement over one link, which
# carry what the analyst decides: its sigma, its bias and whether that is estimated. A measurement
# model is an interaction. `measurements` makes one for every kind and link the records hold, so a
# script never builds a signal path for real data, and the weights are set on the set afterwards.

using Printf: @sprintf
import Base.CoreLogging as Logging        # the logging Base carries, so no package is added

"""
    MeasurementSet

The measurement models of a fit, one for each kind of measurement and link the records hold, as
[`measurements`](@ref) builds them. It is a vector of models, so it goes wherever a vector of
measurements does, `ODProblem(measurements = tracking)` among them, and it selects and sets:

- `tracking[TwoWayDoppler]` is the set of Doppler models; `tracking[TwoWayDoppler, "DSS-55"]` those with
  DSS-55 at either end; `tracking["Juno"]` every model of a link through Juno. Any participant, a
  station or a spacecraft, selects, by its name or as the object itself (`tracking[TwoWayDoppler,
  dss55]`), and several select those with all of them.
- `filter(is_three_way, tracking)` and other filters give a set.
- Setting a property sets it on every model selected: `tracking[TwoWayDoppler].sigma = 2.0e-5` in the
  model's unit, `.noise` for a noise model that is not one sigma, `.bias`, or a field of one kind
  of model, such as `tracking[TwoWayDoppler].count_time`. Lines run in order, so a narrower one written
  after a broader one overrides it.

The set holds its records, in time order, and `tracking.records` gives them; a fit of a problem
built on the set fits them, `solve!(problem; method)`. A selection or a filter holds only the
records of its own models. Each model keeps the number of records it covers, and the set the
records no model covers, which it prints.
"""
struct MeasurementSet <: AbstractVector{AbstractMeasurement}
    models    :: Vector{AbstractMeasurement}
    counts    :: Vector{Int}                 # the records each model covers
    units     :: Vector{String}              # the unit of each model's records
    uncovered :: Vector{NamedTuple}          # (kind, path, why, count) of the records none covers
    records   :: Vector{AbstractObservation} # in time order, those no model covers among them
    reading   :: Vector{String}              # what the readers left out of the files, by file and reason
end

Base.size(s::MeasurementSet) = size(getfield(s, :models))
Base.getindex(s::MeasurementSet, k::Integer) = getfield(s, :models)[k]
function Base.getindex(s::MeasurementSet, k::AbstractVector{<:Integer})
    models = getfield(s, :models)[k]
    return MeasurementSet(models, getfield(s, :counts)[k], getfield(s, :units)[k], NamedTuple[],
                          _od_records_of(models, getfield(s, :records)), String[])
end

# The records some one of `models` computes.
_od_records_of(models, records) = AbstractObservation[r for r in records
    if any(m -> r isa observation_type(m) && _od_path_fits(_participants(r), m.path), models)]
Base.getindex(s::MeasurementSet, k::AbstractVector{Bool}) = s[findall(k)]
Base.filter(f, s::MeasurementSet) = s[findall(f, getfield(s, :models))]

# The models of kind T, if given, with every one of `who` on their path. A vector in `who` is a
# strand, the whole path in order; given strands, the path must be one of them.
const _Participant = Union{AbstractString,Spacecraft,GroundStation}
const _Who = Union{_Participant,AbstractVector}

function Base.getindex(s::MeasurementSet, T::Type{<:AbstractMeasurement}, who::_Who...)
    _od_check_strands("measurements", who)
    sub = s[findall(m -> m isa T && _fits_who(m, who), getfield(s, :models))]
    isempty(sub) && throw(ArgumentError("measurements: no $(nameof(T)) model" *
        (isempty(who) ? "" : " with " * join(_who.(who), " and ")) * " in the set; it holds " * _set_contents(s)))
    return sub
end
function Base.getindex(s::MeasurementSet, first::_Who, more::_Who...)
    want = (first, more...)
    _od_check_strands("measurements", want)
    sub = s[findall(m -> _fits_who(m, want), getfield(s, :models))]
    isempty(sub) && throw(ArgumentError("measurements: no model with " * join(_who.(want), " and ") * " on its path"))
    return sub
end

# Whether a participant, given by its name or as itself, is on a model's path.
_on_path(m, name::AbstractString) = name in m.path.names
_on_path(m, p) = any(q -> q === p, m.path.participants)

# Whether a model's path is the strand: as many participants, each the path's at its position, by
# name, by a tracking ID or as itself.
_on_strand(m, strand) = length(strand) == length(m.path.participants) &&
    all(_is_participant(m.path, k, p) for (k, p) in enumerate(strand))
_is_participant(path, k, name::AbstractString) = name == path.names[k] || name in _od_tracking_ids(path.participants[k])
_is_participant(path, k, p) = p === path.participants[k]

# Every participant on the path, and the path one of the strands when there are any.
function _fits_who(m, who)
    strands = filter(x -> x isa AbstractVector, collect(who))
    return all(x -> x isa AbstractVector || _on_path(m, x), who) && (isempty(strands) || any(x -> _on_strand(m, x), strands))
end

function _od_check_strands(caller, who)
    for x in who
        x isa AbstractVector || continue
        length(x) >= 2 && all(p -> p isa _Participant, x) || throw(ArgumentError(
            "$caller: a strand is a signal path in order, two or more stations or spacecraft, such as " *
            "[dss25, messenger, dss65]; got $(repr(x))"))
    end
end

_who(name::AbstractString) = name
_who(strand::AbstractVector) = "[" * join(_who.(strand), ", ") * "]"
_who(p) = string(p.name)

_set_contents(s) = join(unique(string(nameof(typeof(m))) for m in getfield(s, :models)), ", ")

# A property of every model selected: `sigma` as each one's noise sigma, else the field itself.
function Base.getproperty(s::MeasurementSet, name::Symbol)
    name in (:models, :counts, :units, :uncovered, :records) && return getfield(s, name)
    name === :sigma && return [_sigma_of(m) for m in getfield(s, :models)]
    return [getproperty(m, name) for m in getfield(s, :models)]
end
function Base.setproperty!(s::MeasurementSet, name::Symbol, value)
    for m in getfield(s, :models)
        name === :sigma ? setfield!(m, :noise, MeasurementNoise(Float64(value))) : setproperty!(m, name, value)
    end
    return value
end
Base.propertynames(::MeasurementSet) = (:models, :counts, :units, :uncovered, :records, :sigma, :noise, :bias)

_sigma_of(m) = m.noise isa MeasurementNoise ? sqrt(variance(m.noise)) : NaN

"""
    is_three_way(m) -> Bool

Whether measurement `m`'s link starts and ends at different stations: a three-way Doppler, or
ΔDOR's two antennas. `filter(is_three_way, tracking)` selects them.
"""
is_three_way(m::AbstractMeasurement) = (n = m.path.names; length(n) >= 3 && n[1] != n[end])

"""
    read_records(files::AbstractVector; keywords...) -> Vector{AbstractObservation}

The records of several tracking data files, of any formats, as one vector in time order:
`read_records([TDMFile("pass1.tdm"), TDMFile("pass2.tdm")])`.
Each file's own options are on its constructor. A keyword goes to the files whose reader takes
it, and one no file's reader takes is an error. Each file's reader says what it left out, as when
the file is read alone.
"""
function TrackingDataIO.read_records(files::AbstractVector; kwargs...)
    isempty(files) && throw(ArgumentError("read_records: no files given"))
    accepts = [Set(_reader_keywords(f)) for f in files]
    for k in keys(kwargs)
        any(a -> k in a, accepts) && continue
        throw(ArgumentError("read_records: no file here takes $k. " *
            join(("$(nameof(typeof(f))) takes " * _od_and(string.(sort(collect(a)))) for (f, a) in zip(files, accepts)), "; ") * "."))
    end
    out = AbstractObservation[]
    for (f, a) in zip(files, accepts)
        append!(out, read_records(f; (k => v for (k, v) in kwargs if k in a)...))
    end
    return sort!(out; by = r -> _od_order(_epoch(r)))
end

# The keywords the reader of file `f` takes.
function _reader_keywords(f)
    m = which(read_records, Tuple{typeof(f)})
    return Symbol[k for k in Base.kwarg_decl(m) if !endswith(string(k), "...")]
end

_od_and(words) = isempty(words) ? "no keywords" : length(words) == 1 ? only(words) :
                 join(words[1:end-1], ", ") * " and " * words[end]

"""
    measurements(files, spacecraft, stations) -> MeasurementSet
    measurements(records, spacecraft, stations) -> MeasurementSet

The measurement models the tracking holds: one for each kind of measurement and link among its
records, the participants looked up among `spacecraft` (one or a vector) and `stations`, each with
no sigma until it is set on the set. `files` is a tracking data file or a vector of them, of any
formats, each with its own reading options, as `TDMFile("tracking.tdm"; two_way = :round_trip)`; they are
read here. `records` are records already in hand, simulated or read. The set keeps the records in
time order, and a problem built on it fits them, `solve!(problem; method)`. A record's kind gives
its model's type through [`measurement_type`](@ref).

Records name their participants as their files do, such as a station by its pad number and a
spacecraft by its DSN number. A station or spacecraft is found by its name or by one of its
`tracking_ids`, and an identifier two of them claim is an error naming both. When one spacecraft
has no tracking IDs and the records name one spacecraft that is no one's name or tracking ID, the
two are the same: the records' identifier is added to its `tracking_ids`, and the set prints the
pairing. Records naming several such spacecraft are an error asking for the tracking IDs.

A record no model can be built for, because a participant it names is not among those given or
its kind has no measurement type, is not an error: it is left out, `measurements` warns at once
with the counts and the reason, the set prints it, and a fit leaves it out with the same warning
in its summary and report.

# Example
```julia
tracking = measurements([TDMFile("pass1.tdm"), TDMFile("pass2.tdm")], sat, stations)
tracking[TwoWayDoppler].sigma = 2.0e-5                # km/s
tracking[TwoWayDoppler, "DSS-55"].sigma = 1.0e-4
tracking[TwoWayRange].sigma = 0.005                    # km
```
"""
function measurements(source, spacecraft, stations)
    _od_kinds(source) !== nothing && return _measurements_to_simulate(_od_kinds(source), spacecraft, stations)
    source isa AbstractVector && all(r -> r isa AbstractObservation, source) &&
        return measurements(AbstractObservation[r for r in source], spacecraft, stations)
    reading, records = _od_reading(() -> read_records(source isa AbstractVector ? source : [source]))
    set = measurements(records, spacecraft, stations)
    return MeasurementSet((getfield(set, f) for f in fieldnames(MeasurementSet)[1:end-1])..., reading)
end

# The records the files hold, and what their readers left out, which the set prints in place of the
# readers' warnings: one line for each file and reason.
function _od_reading(read)
    log = _WarningLog(String[])
    records = Logging.with_logger(read, log)
    lines = String[]
    for message in log.messages
        head, rest... = split(message, "
")
        m = match(r"^[^:]+: ([^:]+): read ", head)
        isempty(rest) || m === nothing ? push!(lines, head) : append!(lines, ("$(m[1]): $(strip(l))" for l in rest))
    end
    return lines, records
end

struct _WarningLog <: Logging.AbstractLogger
    messages::Vector{String}
end
Logging.min_enabled_level(::_WarningLog) = Logging.Warn
Logging.shouldlog(::_WarningLog, args...) = true
Logging.catch_exceptions(::_WarningLog) = false
Logging.handle_message(log::_WarningLog, level, message, args...; kwargs...) = (push!(log.messages, string(message)); nothing)

"""
    measurements(kinds, spacecraft, stations) -> MeasurementSet
    measurements(kind, path)
    measurements(kind, paths)

The measurements to simulate, with no records. Given kinds of measurement (one or a vector) with a
spacecraft and stations, a two-way link of each kind at each station:
`measurements([TwoWayRange, TwoWayDoppler], sat, stations)`. Any other link is given as its path,
the participants in the signal's order, one path or a vector of them:
`measurements(TwoWayDoppler, [dss25, sat, dss65])` for three-way Doppler. Sets join as vectors do,
`[two_way; three_way]`, and each model's sigma, bias and count are set on the set as for a fit.
[`simulate`](@ref) makes the records.

# Example
```julia
simulated = measurements([TwoWayRange, TwoWayDoppler], sat, stations)
simulated[TwoWayRange].sigma = 0.005                  # km
simulated[TwoWayDoppler].sigma = 1e-6                 # km/s
simulated[TwoWayDoppler].count_time = 10.0            # s
records = simulate(simulated, propagator; span = (epoch, epoch + 2), dt = 10.0)
```
"""
function measurements(kind::Type{<:AbstractMeasurement}, paths::AbstractVector)
    links = isempty(paths) || first(paths) isa AbstractVector ? paths : [paths]
    return _od_set_of([kind(SignalPath(path...)) for path in links])
end

# The kinds of measurement `source` names, or nothing when it names records or files.
_od_kinds(source::Type{<:AbstractMeasurement}) = [source]
_od_kinds(source::AbstractVector) = !isempty(source) && all(k -> k isa Type && k <: AbstractMeasurement, source) ? collect(source) : nothing
_od_kinds(source) = nothing

function _measurements_to_simulate(kinds, spacecraft, stations)
    craft = spacecraft isa AbstractVector ? collect(spacecraft) : [spacecraft]
    _od_known([craft; collect(stations)], "measurements")
    return _od_set_of([kind(SignalPath(s, sc, s)) for kind in kinds for sc in craft for s in stations])
end

# A set of models built without records, in the order every table lists them.
function _od_set_of(models)
    models = collect(AbstractMeasurement, models)
    order = sortperm(collect(zip([lowercase(string(nameof(typeof(m)))) for m in models], [_od_path_text(m.path.names) for m in models])))
    return MeasurementSet(models[order], zeros(Int, length(models)), [_od_model_unit(m) for m in models[order]],
                          NamedTuple[], AbstractObservation[], String[])
end

# A model's unit, from the observation it makes; empty for one that makes none, as records alone hold.
function _od_model_unit(m)
    t = AstroEpochs.Time("2000-01-01T12:00:00", AstroEpochs.TT(), AstroEpochs.ISOT())
    return try units(observation(m, t)) catch err; err isa ArgumentError ? "" : rethrow() end
end

# Sets join as vectors do; the joined set holds both sets' records.
Base.vcat(a::MeasurementSet, rest::MeasurementSet...) = begin
    sets = (a, rest...)
    MeasurementSet(reduce(vcat, (getfield(s, :models) for s in sets)), reduce(vcat, (getfield(s, :counts) for s in sets)),
                   reduce(vcat, (getfield(s, :units) for s in sets)), reduce(vcat, (getfield(s, :uncovered) for s in sets)),
                   sort(reduce(vcat, (getfield(s, :records) for s in sets)); by = r -> _od_order(_epoch(r))),
                   reduce(vcat, (getfield(s, :reading) for s in sets)))
end

function measurements(records::AbstractVector{<:AbstractObservation}, spacecraft, stations)
    craft = spacecraft isa AbstractVector ? collect(spacecraft) : [spacecraft]
    _od_pair_spacecraft!(craft, _od_known(stations, "measurements"), records, "measurements")
    known = _od_known([craft; collect(stations)], "measurements")
    keyed = Dict{Tuple{DataType,Vector{String}},Int}()       # (kind, names) → the model's index
    models = AbstractMeasurement[]; counts = Int[]; record_units = String[]
    missed = Dict{Tuple{String,String,String},Int}()          # (kind, path, why) → records
    for r in records
        names = String.(_participants(r))
        # A record that leaves its one spacecraft unnamed, as some files do, is that spacecraft's.
        length(craft) == 1 && (names = [n == "" ? string(craft[1].name) : n for n in names])
        kind = _kind_name(r)
        T = measurement_type(r)
        key = (typeof(r), [haskey(known, n) ? string(known[n].name) : n for n in names])   # one model per participant, however named
        k = get(keyed, key, 0)
        if k == 0
            why = T === nothing ? "no measurement type computes it" :
                  _set_missing(names, known)
            if isempty(why)
                model = try
                    T(SignalPath([known[n] for n in names]...))
                catch err
                    err isa ArgumentError || rethrow()
                    why = sprint(showerror, err)
                    nothing
                end
            end
            if !isempty(why)
                missed[(kind, _od_path_text(names), why)] = get(missed, (kind, _od_path_text(names), why), 0) + 1
                continue
            end
            push!(models, model); push!(counts, 0); push!(record_units, units(r))
            k = keyed[key] = length(models)
        end
        counts[k] += 1
    end
    order = sortperm(collect(zip([lowercase(string(nameof(typeof(m)))) for m in models], [_od_path_text(m.path.names) for m in models])))
    uncovered = NamedTuple[(kind = k, path = p, why = w, count = n) for ((k, p, w), n) in sort(collect(missed))]
    isempty(uncovered) || @warn "measurements: left out " * join(_od_uncovered_lines(uncovered), "; ")
    in_order = sort(collect(AbstractObservation, records); by = r -> _od_order(_epoch(r)))
    return MeasurementSet(models[order], counts[order], record_units[order], uncovered, in_order, String[])
end

# The participants by every name a record may give them, their own and their tracking IDs. A name
# two participants claim would send a record to either, so it is an error naming both.
function _od_known(participants, caller)
    known = Dict{String,Any}()
    for p in participants, n in [string(p.name); _od_tracking_ids(p)]
        other = get(known, n, p)
        other === p || throw(ArgumentError("$caller: $(repr(n)) is both $(other.name)'s and $(p.name)'s; " *
            "give each station and spacecraft names and tracking IDs of its own"))
        known[n] = p
    end
    return known
end

# Why a record's participants are not all among those given, or "" when they are. A name inside
# the path is a spacecraft's, at either end a station's.
function _set_missing(names, known)
    lost = [(k, n) for (k, n) in enumerate(names) if !haskey(known, n)]
    isempty(lost) && return ""
    text(k, n) = 1 < k < length(names) ? "$n is neither the name nor a tracking ID of a spacecraft given" :
                                         "$n is neither the name nor a tracking ID of a station given"
    return join(unique(text(k, n) for (k, n) in lost), "; ")
end

# The one spacecraft without tracking IDs and the one spacecraft the records name that is no one's
# name or tracking ID: the case of every fit of one spacecraft from its files. Pairing them adds the
# tracking ID, so the spacecraft prints it and every later solve finds it. Records naming several
# such spacecraft, with a spacecraft to pair, are an error, since only the user knows which is which.
function _od_pair_spacecraft!(craft, others, records, caller)
    known = Set{String}(keys(others))
    for p in craft
        push!(known, p.name)
        union!(known, p.tracking_ids)
    end
    ids = Dict{String,Int}()
    for r in records
        names = _participants(r)
        for n in names[2:end-1]
            (isempty(n) || n in known) || (ids[n] = get(ids, n, 0) + 1)
        end
    end
    open = filter(p -> isempty(p.tracking_ids), craft)
    (isempty(ids) || isempty(open)) && return nothing
    if length(ids) == 1 && length(open) == 1
        push!(only(open).tracking_ids, only(keys(ids)))
        return nothing
    end
    found = sort(collect(ids); by = last, rev = true)
    first_id, _ = first(found)
    throw(ArgumentError("$caller: the records name $(length(ids)) spacecraft, " *
        join(("$id ($(_od_count(n)) records)" for (id, n) in found), ", ", " and ") * ", and " *
        join((p.name for p in open), ", ", " and ") * (length(open) == 1 ? " has" : " have") *
        " no tracking IDs to say which is which. Give each spacecraft the ones its records use, " *
        "Spacecraft(name = $(repr(first(open).name)), tracking_ids = $(repr(first_id)), ...)."))
end

function Base.show(io::IO, ::MIME"text/plain", s::MeasurementSet)
    models, counts = getfield(s, :models), getfield(s, :counts)
    to_simulate = isempty(getfield(s, :records))                 # built from kinds, with no records
    println(io, "Measurement set: ", length(models), length(models) == 1 ? " model" : " models",
            to_simulate ? ", to simulate" : " over " * _od_count(sum(counts; init = 0)) * " records")
    rows = Vector{String}[]
    for t in _od_type_order(nameof(typeof(m)) for m in models)
        k = findall(m -> nameof(typeof(m)) == t, models)
        push!(rows, [string(t), "$(length(k)) " * (length(k) == 1 ? "link" : "links"),
                     (to_simulate ? String[] : [_od_count(sum(counts[k])) * " records"])...,
                     _set_sigmas(models[k], getfield(s, :units)[first(k)])])
    end
    isempty(rows) || _od_table(io, fill("", length(first(rows))), rows; left = 1)
    for p in unique(p for m in models for p in m.path.participants if p isa Spacecraft)
        ids = filter(!=(p.name), p.tracking_ids)
        isempty(ids) || println(io, "  ", p.name, " is ", join(ids, " and "), " in the records")
    end
    for line in _od_uncovered_lines(getfield(s, :uncovered))
        println(io, "  not covered: ", line)
    end
    for line in getfield(s, :reading)
        println(io, "  left out on reading: ", line)
    end
end
Base.show(io::IO, s::MeasurementSet) = print(io, "MeasurementSet(", length(s), " models)")
# `println(tracking)` in a script prints the set as the REPL shows it; the short form above is for a
# set inside another value, such as a vector.
Base.print(io::IO, s::MeasurementSet) = show(io, MIME"text/plain"(), s)

# The sigmas of one kind's models in readable units: one value, or each value with how many links.
function _set_sigmas(models, unit)
    σ = [_sigma_of(m) for m in models]
    any(m -> m.noise isa SunAngleNoise, models) && return "sigma by Sun angle on $(count(m -> m.noise isa SunAngleNoise, models)) links"
    all(==(0), σ) && return "no sigma set"
    values = sort(unique(σ))
    scale, shown = _od_display_unit(values[cld(length(values), 2)], unit)
    text(v) = v == 0 ? "none" : _od_num(v * scale) * " " * shown
    length(values) == 1 && return "sigma " * text(only(values))
    return "sigma " * join(("$(text(v)) on $(count(==(v), σ))" for v in values), ", ")
end

"""
    Vary(quantity, set::MeasurementSet; kwargs...) -> Vector

A `Vary` for every model in the set, each with the same settings: `Vary(bias, tracking[TwoWayRange];
sigma = 0.01)` estimates one range bias per link. An `ODProblem`'s `solve_for` takes the vector as
it is, beside single declarations.
"""
Vary(quantity::Function, set::MeasurementSet; kwargs...) = [Vary(quantity, m; kwargs...) for m in set]

# A solve-for list with the vectors a set's `Vary` gives laid out flat.
_od_flat(list) = reduce(vcat, (x isa AbstractVector ? collect(Any, x) : Any[x] for x in list); init = Any[])

# The records some measurement of the problem computes, and a warning for each kind and link of
# those none does, which the fit leaves out.
function _od_set_aside(problem, records)
    craft = unique(p for m in problem.measurements for p in m.path.participants if p isa Spacecraft)
    others = unique(p for m in problem.measurements for p in m.path.participants if !(p isa Spacecraft))
    _od_pair_spacecraft!(craft, _od_known(others, "solve!"), records, "solve!")
    computed(o) = any(m -> o isa observation_type(m) && _od_path_fits(_participants(o), m.path), problem.measurements)
    covered = [computed(o) for o in records]
    all(covered) && return records, String[]
    counts = Dict{Tuple{String,String},Int}()
    for o in records[.!covered]
        key = (_kind_name(o), _od_path_text(_participants(o)))
        counts[key] = get(counts, key, 0) + 1
    end
    warnings = String[]
    for kind in sort(unique(first.(keys(counts))))
        links = sort([(path, n) for ((k, path), n) in counts if k == kind]; by = x -> -x[2])
        total = _od_count(sum(last.(links)))
        push!(warnings, length(links) == 1 ? "$total $kind records along $(only(links)[1]) have no measurement in the problem; left out" :
            "$total $kind records on $(length(links)) links have no measurement in the problem; left out: " *
            join(("$p ($(_od_count(n)))" for (p, n) in first(links, 6)), ", ") * (length(links) > 6 ? " and $(length(links) - 6) more" : ""))
    end
    # A set has said so when it was built; a problem built by hand hears it here.
    isempty(problem.records) && @warn "solve!: " * join(warnings, "\n  ")
    return records[covered], warnings
end

# A model with no sigma cannot weight its records; say which, and how to give it one.
_od_no_sigma(m, record) = throw(ArgumentError(
    "solve!: $(_od_name(m)) has no sigma to weight its records; set one in $(units(record)), " *
    "as tracking[$(nameof(typeof(m)))].sigma = ... for a set from `measurements`, or noise = MeasurementNoise(...) on the model"))

# Estimation: a problem built on a set fits the set's records; one built by hand is given them.
"""
    solve!(problem; method = Batch(), span = nothing)
    solve!(problem, records; method = Batch(), span = nothing)

Estimate. The problem carries what is being solved for, so the call says only how. A problem built
on a set from [`measurements`](@ref) carries its records, and `solve!(problem; method)` fits them.
A problem whose measurement models were built by hand is given its records: a vector of
observations ([`AbstractObservation`](@ref)) in hand, or tracking data files, which are read here.

`span = (start, stop)` fits the records between the two epochs and leaves the rest out of the arc.
They are not rejected: the fit's summary and report count them on a line of their own.

# Returns
The fit: a [`BatchFit`](@ref) or a [`FilterFit`](@ref). Either way `fit.estimate` is the
estimate with `fit.labels` naming each element, `fit.sigma` its formal standard deviations,
`fit.residuals` the postfit residual of every record, and `fit.status` how the solve ended. The
estimate is also written to the objects the problem's `Vary` declarations name: the spacecraft
state, a burn's Δv, a drag coefficient.

Throws an `ArgumentError` when the problem's `solve_for` list is empty, since there is then nothing
to estimate, when a problem with no records is given none, and when a problem whose set holds its
records is given others.

# Example
```julia
fit = solve!(problem; method = Batch(iterations = 10), span = (epoch, epoch + 2))
```
"""
function solve!(problem::ODProblem; method = Batch(), span = nothing)
    isempty(problem.records) && throw(ArgumentError(
        "solve!: the problem has no records. Build its measurements from the tracking files, " *
        "measurements(files, spacecraft, stations), or give the records, solve!(problem, records; method)."))
    return _od_solve!(problem, problem.records, method, span)
end

function solve!(problem, data; method = Batch(), span = nothing)
    isempty(problem.records) || throw(ArgumentError(
        "solve!: the problem's measurement set holds its records; solve!(problem; method) fits them"))
    records = data isa AbstractVector && all(r -> r isa AbstractObservation, data) ? data :
              read_records(data isa AbstractVector ? data : [data])
    return _od_solve!(problem, records, method, span)
end

function _od_solve!(problem, records, method, span)
    isempty(problem.solve_for) && throw(ArgumentError(
        "solve!: nothing to estimate — give the problem `solve_for = [Vary(...)]`."))
    outside = String[]
    if span !== nothing
        from, to = _od_order(span[1]), _od_order(span[2])
        inside = [from <= _od_order(_epoch(r)) <= to for r in records]
        n = count(!, inside)
        n > 0 && push!(outside, "$(_od_count(n)) records outside the span $(span[1].isot) to $(span[2].isot), not used")
        records = records[inside]
        isempty(records) && throw(ArgumentError("solve!: no records in the span $(span[1].isot) to $(span[2].isot)"))
    end
    # Records no measurement of the problem computes are left out, said at once and again at the
    # top of the fit's summary and report.
    records, warnings = _od_set_aside(problem, records)
    problem, unused = _od_without_unused(problem, records)
    warnings = [outside; warnings; unused]
    method isa Batch && return _od_batch!(problem, records, method; warnings)
    method isa SRIF && return _od_batch!(problem, records, method; warnings)
    method isa EKF && return _od_sequential!(problem, records, method; warnings)
    throw(ArgumentError("solve!: unknown method $(typeof(method))"))
end


# The problem without the measurement models no record of the fit is made by, and without the
# solve-fors on them, which nothing would determine: a set built from a year's file fitted over a
# month has links the month never used. They are named in the fit's summary and report.
function _od_without_unused(problem, records)
    used(m) = any(r -> r isa observation_type(m) && _od_path_fits(_participants(r), m.path), records)
    keep = [used(m) for m in problem.measurements]
    all(keep) && return problem, String[]
    gone = problem.measurements[.!keep]
    on_gone(v) = v isa SolverVariable && !isempty(v.calc.args) && any(m -> m === first(v.calc.args), gone)
    solve_for = [v for v in problem.solve_for if !on_gone(v)]
    note = "$(length(gone)) measurement $(length(gone) == 1 ? "model has" : "models have") no records in the fit and " *
           "$(length(gone) == 1 ? "is" : "are") left out, with $(count(on_gone, problem.solve_for)) solve-fors on them: " *
           join(_od_name.(gone), ", ")
    return ODProblem(problem.spacecraft, problem.propagators, problem.measurements[keep], solve_for,
                     problem.events, problem.signal, problem.records), [note]
end

# The records no model covers, one line for each kind and reason: the participants not given are
# listed on it, most records first, rather than a line for each link.
function _od_uncovered_lines(uncovered)
    who(why) = (m = match(r"^(.+?) is neither the name nor a tracking ID of a (station|spacecraft) given", why);
                m === nothing ? (why, "") : (m[2], m[1]))
    groups = Dict{Tuple{String,String},Dict{String,Int}}()
    for u in uncovered, reason in split(u.why, "; ")
        r, name = who(String(reason))
        counts = get!(groups, (u.kind, r), Dict{String,Int}())
        counts[name] = get(counts, name, 0) + u.count
    end
    lines = String[]
    for ((kind, reason), counts) in sort(collect(groups); by = g -> -sum(values(g[2])))
        total = _od_count(sum(values(counts)))
        named = sort([(n, c) for (n, c) in counts if !isempty(n)]; by = x -> -x[2])
        if isempty(named)
            push!(lines, "$total $kind records: $reason")
        else
            noun = reason == "station" && length(named) > 1 ? "stations" : reason
            shown = join(("$n ($(_od_count(c)))" for (n, c) in first(named, 8)), ", ")
            more = length(named) > 8 ? " and $(length(named) - 8) more" : ""
            push!(lines, "$total $kind records from $(length(named)) $noun not given: $shown$more")
        end
    end
    return lines
end
