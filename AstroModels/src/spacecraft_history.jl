# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

"""
    HistorySegment

Represents a continuous segment of spacecraft trajectory history.

A history segment stores time-ordered state data for a portion of a spacecraft's 
trajectory. Segments are used to delineate discontinuities (e.g., maneuvers) and 
to organize mission events (e.g., propagation phases).

# Fields
- `times::Vector{Time}`: Ordered vector of time points
- `states::Vector{CartesianState{Float64}}`: Corresponding state vectors (always Float64)
- `coordinate_system::CoordinateSystem`: Reference frame for this segment
- `name::String`: Optional segment identifier (empty string if unnamed)
- `metadata::Dict{String,Any}`: Extensible metadata storage for custom attributes

# Notes
- States are always stored as Float64 regardless of input type (e.g., Dual numbers)
- `times` and `states` are parallel vectors of equal length
- Epochs all increase, or all decrease for a backward propagation, with no repeats, compared as
  instants whatever their time scales
- A usable span in the metadata (`"useable_start"`, `"useable_stop"`) must overlap the data
- The segment holds copies of the times and states it is given
- Read the fields, but do not change them; a history adds samples with `record!`

# Examples
```julia
using AstroModels, AstroUniverse, AstroEpochs, AstroFrames, AstroStates

# Create empty segment
coord_sys = CoordinateSystem(earth, ICRF())
segment = HistorySegment(coord_sys, name="initial_orbit")

# Create segment from existing data
times = [Time("2024-01-01T00:00:00", TAI(), ISOT()), 
         Time("2024-01-01T01:00:00", TAI(), ISOT())]
states = [CartesianState([7000.0, 0.0, 0.0, 0.0, 7.5, 0.0]),
          CartesianState([7100.0, 100.0, 0.0, 0.0, 7.4, 0.1])]
segment = HistorySegment(times, states, coord_sys, name="propagation_1")
```
"""
struct HistorySegment
    times::Vector{Time{Float64}}
    states::Vector{CartesianState{Float64}}
    coordinate_system::CoordinateSystem
    name::String
    metadata::Dict{String,Any}
    # Every constructor ends here, so every segment is checked and holds its own copies.
    function HistorySegment(times::Vector{Time{Float64}}, states::Vector{CartesianState{Float64}},
                            coordinate_system::CoordinateSystem, name::String, metadata::Dict{String,Any})
        length(times) == length(states) || throw(ArgumentError(
            "HistorySegment: times and states must have equal length; got $(length(times)) " *
            "times and $(length(states)) states"))
        _check_order(times)
        own = new(copy(times), [CartesianState{Float64}(s.position, s.velocity) for s in states],
                  coordinate_system, name, metadata)
        _check_usable_span(own)
        return own
    end
end

"""
    HistorySegment(coord_system::CoordinateSystem; 
                   name::String="", 
                   metadata::Dict{String,Any}=Dict{String,Any}())

Create an empty history segment with specified coordinate system.
"""
function HistorySegment(coord_system::CoordinateSystem; 
                       name::String="",
                       metadata::Dict{String,Any}=Dict{String,Any}())
    HistorySegment(Vector{Time{Float64}}(), 
                   Vector{CartesianState{Float64}}(),
                   coord_system,
                   name,
                   metadata)
end

"""
    HistorySegment(times::Vector{<:Time}, 
                   states::Vector{CartesianState{Float64}}, 
                   coord_system::CoordinateSystem;
                   name::String="",
                   metadata::Dict{String,Any}=Dict{String,Any}())

Create a history segment from existing time and state data.
"""
function HistorySegment(times::Vector{T},
                       states::Vector{S},
                       coord_system::CoordinateSystem;
                       name::String="",
                       metadata::Dict{String,Any}=Dict{String,Any}()) where {T<:Time, S<:CartesianState}
    times_f64 = Time{Float64}[to_float64(t) for t in times]
    states_f64 = CartesianState{Float64}[to_float64(s) for s in states]
    HistorySegment(times_f64, states_f64, coord_system, name, metadata)
end

# A segment's epochs run one way: increasing, or decreasing for a backward propagation, with no
# repeats. Steps are elapsed seconds, so epochs in different time scales are compared as instants.
function _check_order(times::Vector{Time{Float64}})
    steps = [_seconds(a, b) for (a, b) in zip(times, @view times[2:end])]
    all(>(0), steps) || all(<(0), steps) || throw(ArgumentError(
        "HistorySegment: epochs must all increase or all decrease, with no repeats"))
    return nothing
end

# A usable span from a file must overlap the segment's data; one that misses it entirely means the
# file is inconsistent.
function _check_usable_span(s::HistorySegment)
    isempty(s.times) && return nothing
    haskey(s.metadata, "useable_start") || haskey(s.metadata, "useable_stop") || return nothing
    lo, hi = _descending(s) ? (last(s.times), first(s.times)) : (first(s.times), last(s.times))
    a = get(s.metadata, "useable_start", lo)
    b = get(s.metadata, "useable_stop", hi)
    _seconds(a, b) < 0 && ((a, b) = (b, a))
    (_seconds(b, lo) > 0 || _seconds(hi, a) > 0) && throw(ArgumentError(
        "HistorySegment \"$(s.name)\": its usable span, $(_label(a)) to $(_label(b)), does not " *
        "overlap its data, $(_label(lo)) to $(_label(hi))"))
    return nothing
end

# Base interface methods
Base.isempty(segment::HistorySegment) = isempty(segment.times)

# =============================================================================
# Utility Functions
# =============================================================================

"""
    _value_to_float64(x::Real)

Helper to safely convert any Real to Float64, handling Dual numbers from AD.
"""
function _value_to_float64(x::Real)
    # For regular numbers
    if x isa AbstractFloat || x isa Integer
        return Float64(x)
    # For ForwardDiff.Dual and other AD types with .value field
    elseif hasfield(typeof(x), :value)
        return Float64(x.value)
    else
        # Fallback: try to convert directly
        return Float64(x)
    end
end

"""
    to_float64(time::Time{Float64})
    to_float64(time::Time)

Convert a Time of any numeric type to Time{Float64}.

This function handles automatic conversion from automatic differentiation types 
(Dual numbers), BigFloat, and other numeric types to Float64 for history storage.

# Arguments
- `time::Time`: Time to convert (any numeric type parameter)

# Returns
- `Time{Float64}`: Time with Float64 components

# Notes
- No-op for Time{Float64} (returns input unchanged)
- Preserves time scale and format during conversion

# Examples
```julia
# From Dual numbers (automatic differentiation)
time_dual = Time{Dual}(...)
time_f64 = to_float64(time_dual)

# From Float64 (no-op)
time = Time("2024-01-01T00:00:00", TAI(), ISOT())
same_time = to_float64(time)  # Returns input unchanged
```
"""
to_float64(t::Time{Float64}) = t  # No-op for Float64
to_float64(t::Time) = Time(Time(_value_to_float64(t.jd1), _value_to_float64(t.jd2), t.scale, JD()), t.format)

"""
    to_float64(state::CartesianState{Float64})
    to_float64(state::CartesianState)

Convert a CartesianState of any numeric type to CartesianState{Float64}.

This function handles automatic conversion from automatic differentiation types 
(Dual numbers), BigFloat, and other numeric types to Float64 for history storage.

# Arguments
- `state::CartesianState`: State to convert (any numeric type parameter)

# Returns
- `CartesianState{Float64}`: State with Float64 components

# Notes
- No-op for CartesianState{Float64} (returns input unchanged)
- Uses `to_vector()` and broadcasts Float64 conversion

# Examples
```julia
# From Dual numbers (automatic differentiation)
state_dual = CartesianState{Dual}([...])
state_f64 = to_float64(state_dual)

# From BigFloat
state_big = CartesianState{BigFloat}([...])
state_f64 = to_float64(state_big)

# From Float64 (no-op)
state = CartesianState([7000.0, 0.0, 0.0, 0.0, 7.5, 0.0])
same_state = to_float64(state)  
```
"""
to_float64(state::CartesianState{Float64}) = state  
to_float64(state::CartesianState) = CartesianState(_value_to_float64.(to_vector(state)))

# =============================================================================
# Display Methods
# =============================================================================

"""
    Base.show(io::IO, segment::HistorySegment)

Pretty-print a HistorySegment in a human-readable, multi-line summary.
"""
function Base.show(io::IO, segment::HistorySegment)
    # Segment name (or empty string if unnamed)
    name_str = isempty(segment.name) ? "" : segment.name
    println(io, "HistorySegment: \"", name_str, "\"")
    
    # Number of points
    n_points = length(segment.times)
    println(io, "  Points: ", n_points)
    
    # Time range (if data exists) - compact format
    if n_points > 0
        # Get compact time strings (first line only from Time's show)
        start_time = segment.times[1]
        end_time = segment.times[end]
        
        start_value = _time_in_its_format(start_time)
        end_value = _time_in_its_format(end_time)

        # The scale by name, such as TDB
        scale_str = string(nameof(typeof(start_time.scale)))
        
        println(io, "  Start Time: ", start_value, " ", scale_str)
        println(io, "  End Time: ", end_value, " ", scale_str)
    else
        println(io, "  Start Time: (no data)")
        println(io, "  End Time: (no data)")
    end
    
    # Coordinate system (just origin name and axes type name)
    origin = segment.coordinate_system.origin
    origin_name = hasfield(typeof(origin), :name) ? origin.name : string(origin)
    axes_name = split(string(typeof(segment.coordinate_system.axes)), ".")[end]  # Just type name
    println(io, "  Coordinate System: ", origin_name, ", ", axes_name)
    
    # Metadata count
    n_metadata = length(segment.metadata)
    print(io, "  Metadata: ", n_metadata, n_metadata == 1 ? " entry" : " entries")
end

# The time's value as its format writes it, for a summary line.
function _time_in_its_format(t::Time)
    t.format === MJD() && return t.mjd
    t.format === ISOT() && isfinite(t.jd) && return t.isot
    return t.jd
end


#==============================================================================
# SpacecraftHistory
==============================================================================#

# What a history covers, derived from its segments and rebuilt when they change. Times are seconds
# from `ref`, as `_seconds` measures them. A piece is a stretch covered by the same segments; a
# point is a one-state segment, such as a maneuver's.
struct _Piece
    lo::Float64
    hi::Float64
    lo_time::Time{Float64}
    hi_time::Time{Float64}
    covering::Vector{Int}          # segment numbers, in recording order
end

struct _Timeline
    ref::Union{Nothing, Time{Float64}}
    pieces::Vector{_Piece}
    points::Vector{Tuple{Float64, Time{Float64}, Int}}
    repeats::Vector{Pair{Int, Int}}     # a segment => the earlier one it repeats
    fingerprint::Tuple{Int, Int}        # segment and sample counts when built
end

"""
    SpacecraftHistory

A spacecraft's recorded trajectory: its segments in the order they were recorded, and what they
cover as a function of time. See the History page of the documentation.

# Fields
- `segments::Vector{HistorySegment}`: The trajectory, in recording order.
- `iterations::Vector{HistorySegment}`: Solver iterations, when a solver records them; never read
  by `state_at` or `coverage`.
- `record_segments::Bool`, `record_iterations::Bool`: Where new segments go; set by propagators
  and solvers.
- `overlap`: Which segment applies where segments overlap: `:error` (default), `:newest`,
  `:oldest`, or a vector of segment numbers and file names in order of preference.

# Notes
- Add segments with `push_segment!`, or sample by sample with `start_segment!`, `record!` and
  `end_segment!`. Read the fields, but do not change them.
- `length`, indexing and iteration are over `segments`.

# Examples
```julia
using AstroModels, AstroEpochs, AstroUniverse, AstroFrames, AstroStates
history = SpacecraftHistory()
cs = CoordinateSystem(earth, ICRF())
t0 = Time("2026-10-21T00:00:00", TAI(), ISOT())
start_segment!(history, cs; name = "coast")
record!(history, t0, [7000.0, 0, 0, 0, 7.5, 0])
record!(history, t0 + 60 / 86400, [7000.0, 450.0, 0, 0, 7.5, 0])
end_segment!(history)
coverage(history)
```
"""
mutable struct SpacecraftHistory
    segments::Vector{HistorySegment}
    iterations::Vector{HistorySegment}
    record_segments::Bool
    record_iterations::Bool
    overlap::Union{Symbol, Vector{Union{Int, String}}}
    open::Symbol                                     # :none, or where the open segment is: :segments, :iterations, :nowhere
    timeline::Union{Nothing, _Timeline}              # nothing when the segments have changed since it was built
end

"""
    SpacecraftHistory()

An empty history that records segments, with `overlap = :error`.
"""
SpacecraftHistory() = SpacecraftHistory(HistorySegment[], HistorySegment[], true, false, :error, :none, nothing)

"""
    SpacecraftHistory(segments::Vector{HistorySegment}; overlap = :error)

A history holding `segments`, in that order, as a reader builds one.
"""
SpacecraftHistory(segments::Vector{HistorySegment}; overlap = :error) =
    SpacecraftHistory(copy(segments), HistorySegment[], true, false, _overlap_setting(overlap), :none, nothing)

function _overlap_setting(v)
    v isa Symbol && v in (:error, :newest, :oldest) && return v
    if v isa AbstractVector && all(x -> x isa Integer || x isa AbstractString, v)
        return Union{Int, String}[x isa Integer ? Int(x) : String(x) for x in v]
    end
    throw(ArgumentError("overlap is :error, :newest, :oldest, or a vector of segment numbers and " *
                        "file names in order of preference; got $(repr(v))"))
end

function Base.setproperty!(h::SpacecraftHistory, f::Symbol, v)
    f === :overlap && return setfield!(h, :overlap, _overlap_setting(v))
    f in (:segments, :iterations) && setfield!(h, :timeline, nothing)
    return setfield!(h, f, convert(fieldtype(SpacecraftHistory, f), v))
end

# Base interface methods
Base.length(h::SpacecraftHistory) = length(h.segments)
Base.isempty(h::SpacecraftHistory) = isempty(h.segments)
Base.getindex(h::SpacecraftHistory, i::Int) = h.segments[i]
Base.getindex(h::SpacecraftHistory, r::UnitRange) = h.segments[r]
Base.iterate(h::SpacecraftHistory, state=1) =
    state > length(h.segments) ? nothing : (h.segments[state], state+1)
Base.firstindex(h::SpacecraftHistory) = 1
Base.lastindex(h::SpacecraftHistory) = length(h.segments)

"""
    Base.copy(history::SpacecraftHistory)

Copy a SpacecraftHistory's segment lists and settings. The segments themselves are shared with
the original; use `deepcopy` for independent segments.
"""
Base.copy(h::SpacecraftHistory) =
    SpacecraftHistory(copy(h.segments), copy(h.iterations), h.record_segments, h.record_iterations,
                      copy_overlap(h.overlap), h.open, nothing)

copy_overlap(v) = v isa Symbol ? v : copy(v)

function Base.deepcopy_internal(h::SpacecraftHistory, dict::IdDict)
    haskey(dict, h) && return dict[h]
    new_h = SpacecraftHistory(Base.deepcopy_internal(h.segments, dict), Base.deepcopy_internal(h.iterations, dict),
                              h.record_segments, h.record_iterations, copy_overlap(h.overlap), h.open, nothing)
    dict[h] = new_h
    return new_h
end

# The list a new segment goes to, as the recording flags say: iterations while a solver records
# them, else the trajectory, else nowhere.
_destination(h::SpacecraftHistory) = h.record_iterations ? :iterations : h.record_segments ? :segments : :nowhere

function _refuse_if_open(h::SpacecraftHistory, what::AbstractString)
    h.open === :none && return nothing
    name = h.open === :nowhere ? "" : " \"" * last(getfield(h, h.open)).name * "\""
    throw(ArgumentError("$what: a segment$name is still open, started with start_segment!; " *
                        "end it with end_segment! first"))
end

"""
    push_segment!(history::SpacecraftHistory, segment::HistorySegment)

Add a complete segment, as a file reader or a maneuver has one. It goes to the trajectory, or to
`history.iterations` while a solver is recording iterations.

# Throws
- `ArgumentError`: if a segment started with `start_segment!` is still open.

# Example
```julia
using AstroModels, AstroUniverse, AstroFrames, AstroEpochs, AstroStates
history = SpacecraftHistory()
cs = CoordinateSystem(earth, ICRF())
t0 = Time("2026-10-21T00:00:00", TAI(), ISOT())
push_segment!(history, HistorySegment([t0], [CartesianState([7000.0, 0, 0, 0, 7.5, 0])], cs; name = "fix"))
```
"""
function push_segment!(h::SpacecraftHistory, segment::HistorySegment)
    _refuse_if_open(h, "push_segment!")
    dest = _destination(h)
    dest === :nowhere && return nothing
    push!(getfield(h, dest), segment)
    setfield!(h, :timeline, nothing)
    return nothing
end

"""
    start_segment!(history, coordinate_system; name = "", metadata = Dict{String,Any}())
    start_segment!(f, history, coordinate_system; name = "", metadata = Dict{String,Any}())

Start a segment to record one sample at a time with `record!`, and end it with `end_segment!`.
The segment can be read while it is open, up to its last sample. With a function first, as a `do`
block, the segment is ended however the block exits, keeping the samples recorded before an error.

# Throws
- `ArgumentError`: if a segment is already open.
"""
function start_segment!(h::SpacecraftHistory, cs::CoordinateSystem; name::AbstractString = "",
                        metadata::Dict{String, Any} = Dict{String, Any}())
    _refuse_if_open(h, "start_segment!")
    dest = _destination(h)
    dest === :nowhere || push!(getfield(h, dest), HistorySegment(cs; name = String(name), metadata = metadata))
    setfield!(h, :open, dest)
    setfield!(h, :timeline, nothing)
    return nothing
end

function start_segment!(f::Function, h::SpacecraftHistory, cs::CoordinateSystem; kwargs...)
    start_segment!(h, cs; kwargs...)
    try
        return f()
    finally
        h.open === :none || end_segment!(h)
    end
end

"""
    record!(history, t, state)

Add a sample to the open segment: the state at `t`, as a `CartesianState` or a six-element
position and velocity vector. It is copied and stored as Float64.

# Throws
- `ArgumentError`: if no segment is open, or `t` does not continue the segment's direction
  (forward, or backward for a backward propagation) with no repeat.
"""
function record!(h::SpacecraftHistory, t::Time, state::Union{CartesianState, AbstractVector{<:Real}})
    h.open === :none && throw(ArgumentError("record!: no segment is open; start one with start_segment!"))
    h.open === :nowhere && return nothing
    seg = last(getfield(h, h.open))
    tf = to_float64(t)
    s = state isa CartesianState ? to_float64(state) : CartesianState(_value_to_float64.(collect(state)))
    if !isempty(seg.times)
        step = _seconds(last(seg.times), tf)
        # The first step sets the direction; every later one must keep it.
        wrong_way = length(seg.times) >= 2 && (step > 0) != (_seconds(seg.times[1], seg.times[2]) > 0)
        (step == 0 || wrong_way) && throw(ArgumentError(
            "record!: $(_label(tf)) does not continue segment \"$(seg.name)\", whose last epoch is " *
            "$(_label(last(seg.times))); a segment's epochs run one way, with no repeats"))
    end
    push!(seg.times, tf)
    push!(seg.states, CartesianState{Float64}(s.position, s.velocity))
    setfield!(h, :timeline, nothing)
    return nothing
end

"""
    end_segment!(history)

End the segment started with `start_segment!`.

# Throws
- `ArgumentError`: if no segment is open.
"""
function end_segment!(h::SpacecraftHistory)
    h.open === :none && throw(ArgumentError("end_segment!: no segment is open"))
    setfield!(h, :open, :none)
    return nothing
end

"""
    Base.show(io::IO, history::SpacecraftHistory)

The segments with their spans and sample counts, then any overlaps, repeated segments, an open
segment and solver iterations.
"""
function Base.show(io::IO, h::SpacecraftHistory)
    n = length(h.segments)
    c = coverage(h)
    print(io, "SpacecraftHistory, ", n, n == 1 ? " segment" : " segments")
    isempty(c) || print(io, ", ", _label(first(c)[1]), " to ", _label(last(c)[2]))
    shown(s) = isempty(s.name) ? "(unnamed)" : s.name
    width = maximum((length(shown(s)) for s in h.segments); init = 0)
    for (k, s) in enumerate(h.segments)
        print(io, "\n  ", lpad(k, ndigits(n)), "  ", rpad(shown(s), width), "  ")
        if isempty(s.times)
            print(io, "no states")
        elseif length(s.times) == 1
            print(io, _isot(s.times[1]), " "^30, "1 state")
        else
            print(io, _isot(first(s.times)), " to ", _isot(last(s.times)), "   ", length(s.times), " states")
        end
    end
    tl = _timeline(h)
    for p in tl.pieces
        length(p.covering) > 1 || continue
        print(io, "\n  Segments ", _and(p.covering), " overlap from ", _isot(p.lo_time), " to ",
              _isot(p.hi_time), "; overlap = ", repr(h.overlap))
    end
    for (k, j) in tl.repeats
        print(io, "\n  Segment ", k, " repeats segment ", j)
    end
    h.open === :segments && print(io, "\n  Segment ", n, " is open")
    if !isempty(h.iterations)
        m = length(h.iterations)
        print(io, "\n  Iterations: ", m, m == 1 ? " segment" : " segments", " (diagnostic data)")
    end
end

_isot(t::Time) = isfinite(t.jd) ? first(t.isot, 23) : string(t.jd)
_and(v) = length(v) == 2 ? "$(v[1]) and $(v[2])" : join(v[1:end-1], ", ") * " and $(v[end])"
