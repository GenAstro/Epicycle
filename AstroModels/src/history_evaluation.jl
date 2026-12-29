# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# A SpacecraftHistory as a function of time: what it covers and its state at any epoch inside that,
# for a history from a propagation or from a file alike. A segment's metadata may give the
# interpolation method ("interpolation") and a usable span narrower than its data ("useable_start",
# "useable_stop"), as the EpicycleIO readers record them.

using AstroFrames: Coordinate
using AstroRoutines: Lagrange, Hermite, required_points, interpolate, interpolate_with_derivative

# A time this close beyond the start or end of covered time, or of a segment evaluated alone, is
# taken as that end. It never decides between segments. Files store epochs
# to finite precision (SPK to about 0.1 µs), so a history read back can end a few nanoseconds
# before the time it was written for; this keeps such a time evaluable without extrapolating.
const _EDGE = 1e-6                                                     # s

# Seconds from a to b, measured in a's time scale; b may be in another. One scale throughout
# matters: elapsed TDB and elapsed UTC differ by about 1 µs an hour, so a table of epochs and the
# time it is interpolated at must be measured the same way. UTC is measured through TAI, which runs
# at the same rate and has no leap seconds, or a table across one would interpolate a second out.
_seconds(a::Time, b::Time) =
    a.scale === UTC() ? (b.tai - a.tai) * 86400.0 : (Time(b, a.scale) - a) * 86400.0

# The epoch `seconds` after `t`, as `_seconds` measures them, in t's scale.
function _seconds_after(t::Time, seconds::Real)
    t.scale === UTC() || return Time(t.jd1, t.jd2 + seconds / 86400, t.scale, JD())
    tai = t.tai
    return Time(Time(tai.jd1, tai.jd2 + seconds / 86400, TAI(), JD()), UTC())
end

"""
    segments(eph) -> Vector{HistorySegment}

The segments a history holds that have data, in the order they were recorded or read.

# Arguments
- `eph`: A `SpacecraftHistory`, or a `Spacecraft`.

# Returns
A vector of `HistorySegment`, each with its own epochs, states and coordinate system.
"""
segments(h::SpacecraftHistory) = filter(!isempty, h.segments)
segments(sat::Spacecraft) = segments(sat.history)

"""
    coverage(eph) -> Vector{Tuple{Time, Time}}

The intervals a history covers, in time order. Segments that meet or overlap are joined, so a
second interval means a gap. A segment's usable span, where its file gives one, limits what it
covers. Solver iterations are not included.

# Arguments
- `eph`: A `SpacecraftHistory`, or a `Spacecraft`.

# Returns
A vector of `(start, stop)` tuples.

# Examples
```jldoctest
using Epicycle
t0 = Time("2026-10-21T00:00:00", UTC(), ISOT())
sat = Spacecraft(state = CartesianState([7000.0, 0, 0, 0, 7.5, 1.0]), time = t0)
prop = OrbitPropagator(ForceModel(PointMassGravity(earth, ())), IntegratorConfig(DP8(); abstol = 1e-12, reltol = 1e-12))
propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), 600.0))
length(coverage(sat))

# output

1
```
"""
function coverage(eph::Union{SpacecraftHistory, Spacecraft})
    tl = _timeline(_history(eph))
    spans = vcat([(p.lo, p.hi, p.lo_time, p.hi_time) for p in tl.pieces],
                 [(x, x, t, t) for (x, t, _) in tl.points])
    sort!(spans; by = first)
    out = Tuple{Time, Time}[]
    hi = -Inf
    for (lo, h, a, b) in spans
        if !isempty(out) && lo <= hi + _SAME
            h > hi && (out[end] = (out[end][1], b); hi = h)
        else
            push!(out, (a, b)); hi = h
        end
    end
    return out
end

_history(h::SpacecraftHistory) = h
_history(sat::Spacecraft) = sat.history

# Two times this close are the same instant. Epochs of one instant converted between time scales
# can differ by rounding; this is that, and much smaller than any sample spacing.
const _SAME = 1e-9                                                     # s

# The span a segment covers, earlier epoch first: its data, narrowed to the usable span its
# metadata gives. A backward propagation stores its epochs in descending order, and a usable span
# wider than the data covers no more than the data.
function _usable(s::HistorySegment)
    lo, hi = _descending(s) ? (last(s.times), first(s.times)) : (first(s.times), last(s.times))
    a = get(s.metadata, "useable_start", lo)
    b = get(s.metadata, "useable_stop", hi)
    _seconds(a, b) < 0 && ((a, b) = (b, a))
    _seconds(lo, a) < 0 && (a = lo)
    _seconds(b, hi) < 0 && (b = hi)
    return (a, b)
end

_descending(s::HistorySegment) = length(s.times) > 1 && _seconds(first(s.times), last(s.times)) < 0

# The timeline as the segments now stand: rebuilt when they have changed through the history's
# functions, and also when their counts differ from when it was built, which catches a sample or
# segment pushed around them.
function _timeline(h::SpacecraftHistory)
    fp = (length(h.segments), sum(s -> length(s.times), h.segments; init = 0))
    tl = getfield(h, :timeline)
    tl !== nothing && tl.fingerprint == fp && return tl
    tl = _build_timeline(h.segments, fp)
    setfield!(h, :timeline, tl)
    return tl
end

function _build_timeline(segs::Vector{HistorySegment}, fp)
    nonempty = [k for k in eachindex(segs) if !isempty(segs[k])]
    isempty(nonempty) && return _Timeline(nothing, _Piece[], Tuple{Float64, Time{Float64}, Int}[], Pair{Int, Int}[], fp)
    # A segment identical to an earlier one adds nothing.
    kept, repeats = Int[], Pair{Int, Int}[]
    for k in nonempty
        j = findfirst(i -> _identical(segs[i], segs[k]), kept)
        j === nothing ? push!(kept, k) : push!(repeats, k => kept[j])
    end
    ref = first(_usable(segs[kept[1]]))
    span = Dict(k => (_usable(segs[k])...,) for k in kept)
    sec = Dict(k => (_seconds(ref, span[k][1]), _seconds(ref, span[k][2])) for k in kept)
    points = [(sec[k][1], span[k][1], k) for k in kept if sec[k][2] - sec[k][1] <= _SAME]
    arcs = [k for k in kept if sec[k][2] - sec[k][1] > _SAME]
    # Cut at every arc's start and stop; between consecutive cuts the same segments cover.
    cuts = Tuple{Float64, Time{Float64}}[]
    for k in arcs, e in 1:2
        push!(cuts, (sec[k][e], span[k][e]))
    end
    sort!(cuts; by = first)
    merged = Tuple{Float64, Time{Float64}}[]
    for c in cuts
        (isempty(merged) || c[1] - merged[end][1] > _SAME) && push!(merged, c)
    end
    pieces = _Piece[]
    for i in 1:length(merged) - 1
        (a, ta), (b, tb) = merged[i], merged[i + 1]
        mid = (a + b) / 2
        covering = [k for k in arcs if sec[k][1] <= mid <= sec[k][2]]
        isempty(covering) && continue
        if !isempty(pieces) && pieces[end].hi == a && pieces[end].covering == covering
            p = pieces[end]
            pieces[end] = _Piece(p.lo, b, p.lo_time, tb, covering)
        else
            push!(pieces, _Piece(a, b, ta, tb, covering))
        end
    end
    sort!(points; by = first)
    return _Timeline(ref, pieces, points, repeats, fp)
end

function _identical(a::HistorySegment, b::HistorySegment)
    length(a.times) == length(b.times) || return false
    a.coordinate_system == b.coordinate_system || return false
    all(_seconds(x, y) == 0 for (x, y) in zip(a.times, b.times)) || return false
    return all(to_vector(x) == to_vector(y) for (x, y) in zip(a.states, b.states))
end


"""
    state_at(eph, t; side = :after) -> Coordinate

The interpolated state at `t`, with its coordinate system and epoch.

# Arguments
- `eph`: A `SpacecraftHistory`, or a `Spacecraft`.
- `t`: The epoch, in any time scale.
- `side`: At an epoch where segments meet, such as a maneuver's: `:after` (default), the state
  after the event, or `:before`, the state before it.

# Notes
- The segment that covers `t` is interpolated with its declared method, and never with points
  from another segment. When none is declared that is Lagrange degree 7, or on a segment of fewer
  than eight points, Hermite of degree 7, or less where there are fewer than four.
- Where segments overlap, the history's `overlap` setting chooses: `:error` (default), `:newest`,
  `:oldest`, or segment numbers and file names in order of preference.
- A segment from a backward propagation, its epochs in descending order, is evaluated like any
  other. A usable span wider than a segment's data covers only the data.
- `t` outside every segment, or in a gap, is an `ArgumentError` naming the nearest covered times.
  A time within 1 µs beyond the start or end of covered time is taken as that end, since files
  store epochs to finite precision.
- Hermite interpolation uses the tabulated velocities. Lagrange interpolates positions and
  velocities independently, as OEM and STK readers do; where a file has positions only, the
  velocity is the derivative of the position polynomial.

# Returns
A `Coordinate` in the segment's coordinate system.

# Examples
```jldoctest
using Epicycle
t0 = Time("2026-10-21T00:00:00", UTC(), ISOT())
sat = Spacecraft(state = CartesianState([7000.0, 0, 0, 0, 7.5, 1.0]), time = t0)
prop = OrbitPropagator(ForceModel(PointMassGravity(earth, ())), IntegratorConfig(DP8(); abstol = 1e-12, reltol = 1e-12))
propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), 600.0))
c = state_at(sat, Time("2026-10-21T00:05:00", UTC(), ISOT()))
round(to_vector(CartesianState(c))[1]; digits = 3)

# output

6637.168
```
"""
function state_at(eph::Union{SpacecraftHistory, Spacecraft}, t::Time; side::Symbol = :after)
    side in (:after, :before) || throw(ArgumentError("state_at: side must be :after or :before"))
    h = _history(eph)
    tl = _timeline(h)
    tl.ref === nothing && throw(ArgumentError("state_at: the history is empty"))
    x = _seconds(tl.ref, t)
    x = _snap(tl, coverage(h), x)
    after = findfirst(p -> p.lo <= x < p.hi, tl.pieces)
    before = findfirst(p -> p.lo < x <= p.hi, tl.pieces)
    point = findlast(p -> abs(p[1] - x) <= _SAME, tl.points)
    # After an event: the piece starting there, else a one-state segment there (a maneuver at the
    # end of the record), else the piece ending there (the end of covered time). Before an event:
    # the piece ending there, else the one starting there (the start of covered time).
    from_piece(i) = _resolve(h, tl.pieces[i].covering, t)
    k = if side === :after
        after !== nothing ? from_piece(after) : point !== nothing ? tl.points[point][3] :
            before !== nothing ? from_piece(before) : nothing
    else
        before !== nothing ? from_piece(before) : after !== nothing ? from_piece(after) :
            point !== nothing ? tl.points[point][3] : nothing
    end
    k === nothing && throw(_uncovered(h, t))
    return _interpolate_segment(h.segments[k], t)
end

# A time within the precision allowance beyond an end of covered time is taken as that end, and a
# time within rounding of a cut between pieces is taken as the cut.
function _snap(tl::_Timeline, c, x::Float64)
    ends = Float64[]
    for (a, b) in c
        push!(ends, _seconds(tl.ref, a), _seconds(tl.ref, b))
    end
    for (i, e) in enumerate(ends)
        lo = isodd(i)
        (lo ? (e - _EDGE <= x < e) : (e < x <= e + _EDGE)) && !_inside(ends, x) && return e
    end
    for p in tl.pieces, e in (p.lo, p.hi)
        abs(x - e) <= _SAME && return e
    end
    return x
end

_inside(ends, x) = any(ends[i] <= x <= ends[i + 1] for i in 1:2:length(ends))

# The one segment that applies among those covering a time, by the history's overlap setting.
function _resolve(h::SpacecraftHistory, covering::Vector{Int}, t::Time)
    length(covering) == 1 && return only(covering)
    o = h.overlap
    o === :newest && return maximum(covering)
    o === :oldest && return minimum(covering)
    if o isa Vector
        for pref in o
            match = filter(k -> _matches(h.segments[k], k, pref), covering)
            length(match) == 1 && return only(match)
            length(match) > 1 && throw(ArgumentError(
                "state_at: $(_label(t)) is covered by segments $(_and(match)), which overlap and are all " *
                "$(repr(pref)); choose among them by segment number"))
        end
    end
    throw(ArgumentError(
        "state_at: $(_label(t)) is covered by segments $(_and(covering)), which overlap. Choose with " *
        "history.overlap = :newest, :oldest, or segments in order of preference"))
end

function _matches(s::HistorySegment, k::Int, pref)
    pref isa Int && return k == pref
    src = get(s.metadata, "source", nothing)
    path = src === nothing ? nothing : hasproperty(src, :path) ? String(src.path) : nothing
    return path !== nothing && (path == pref || basename(path) == pref)
end

function _uncovered(h::SpacecraftHistory, t::Time)
    c = coverage(h)
    before = filter(iv -> _seconds(iv[2], t) > 0, c)
    after = filter(iv -> _seconds(t, iv[1]) > 0, c)
    if !isempty(before) && !isempty(after)
        return ArgumentError("state_at: $(_label(t)) is in a gap. The history before it ends at " *
                             "$(_label(last(before)[2])); the history after it starts at $(_label(first(after)[1]))")
    end
    where = isempty(before) ? "starts at $(_label(first(after)[1]))" : "ends at $(_label(last(before)[2]))"
    return ArgumentError("state_at: $(_label(t)) is not covered; there is no extrapolation. The history $where")
end

_label(t::Time) = first(t.isot, 23) * " " * string(nameof(typeof(t.scale)))

"""
    state_at(segment::HistorySegment, t) -> Coordinate

The interpolated state of one segment at `t`, with points from that segment only and its declared
method, as `state_at` of a history uses. `t` may be anywhere in the segment's data, including
outside a narrower usable span; a time beyond the data is an `ArgumentError`, except within 1 µs of
either end.
"""
function state_at(s::HistorySegment, t::Time)
    isempty(s) && throw(ArgumentError("state_at: the segment is empty"))
    lo, hi = _descending(s) ? (last(s.times), first(s.times)) : (first(s.times), last(s.times))
    _seconds(lo, t) >= -_EDGE && _seconds(t, hi) >= -_EDGE ||
        throw(ArgumentError("state_at: $(_label(t)) is outside the segment's data, " *
                            "$(_label(lo)) to $(_label(hi)); there is no extrapolation"))
    return _interpolate_segment(s, t)
end

function _interpolate_segment(s::HistorySegment, t::Time)
    # One state, as a maneuver records: exact at its epoch, which is all it covers.
    length(s.times) == 1 && return Coordinate(s.states[1], s.coordinate_system, t)
    # A backward propagation's segment, read in time order.
    times, states = _descending(s) ? (view(s.times, lastindex(s.times):-1:1), view(s.states, lastindex(s.states):-1:1)) : (s.times, s.states)
    t0 = first(times)
    N = length(times)
    xt = clamp(_seconds(t0, t), 0.0, _seconds(t0, last(times)))   # within _EDGE of an end: that end
    m = get(s.metadata, "interpolation", nothing)
    # With too few points for Lagrange degree 7, positions alone say little between them: 15 km off
    # in the middle of two points 120 s apart in low orbit. The velocities bring that to meters.
    m === nothing && (m = N < 8 ? Hermite(min(7, 2N - 1)) : Lagrange(7))
    N >= required_points(m) || (m = m isa Hermite ? Hermite(2N - 1) : Lagrange(N - 1))
    # Positions only (an STK EphemerisTimePos file): Lagrange through the positions, the velocity
    # from the polynomial's derivative.
    positions_only = all(isnan, to_vector(s.states[1])[4:6])
    positions_only && m isa Hermite && (m = Lagrange(min(7, N - 1)))
    # The window is found by bisection and only its points are read, so a call grows with the
    # logarithm of the segment length, not the length.
    idx = _window(times, t0, xt, required_points(m))
    x = [_seconds(t0, times[i]) for i in idx]
    vals = [to_vector(states[i]) for i in idx]
    r = [SVector{3}(w[1:3]) for w in vals]
    v = [SVector{3}(w[4:6]) for w in vals]
    if positions_only
        pos, vel = interpolate_with_derivative(m, x, r, xt)
    elseif m isa Hermite
        pos, vel = interpolate_with_derivative(m, x, r, v, xt)
    else
        pos, vel = interpolate(m, x, r, xt), interpolate(m, x, v, xt)
    end
    return Coordinate(CartesianState(vcat(pos, vel)), s.coordinate_system, t)
end

# The n consecutive points AstroRoutines would choose around xt (seconds from t0) in the whole
# table: centered where the table allows, shifted inward at its ends, the extra point of an odd
# count on the nearer side. Found by binary search, so only these points are converted.
function _window(times::AbstractVector{<:Time}, t0::Time, xt::Real, n::Integer)
    N = length(times)
    sec(i) = _seconds(t0, times[i])
    lo, hi = 1, N                                       # largest k with sec(k) <= xt
    while lo < hi
        mid = (lo + hi + 1) ÷ 2
        sec(mid) <= xt ? (lo = mid) : (hi = mid - 1)
    end
    k = clamp(lo, 1, N - 1)
    if iseven(n)
        first = k - n ÷ 2 + 1
    else
        nearer = (xt - sec(k)) <= (sec(k + 1) - xt) ? k : k + 1
        first = nearer - (n - 1) ÷ 2
    end
    first = clamp(first, 1, N - n + 1)
    return first:first + n - 1
end


"""
    read_ephemeris

Reads an ephemeris file into a `SpacecraftHistory`. EpicycleIO gives the method and its documentation.
Another package adds a format with a type for it, a method of [`ephemeris_format`](@ref) for its file
extension, and a method `read_ephemeris(format, paths)`.
"""
function read_ephemeris end

"""
    ephemeris_format(::Val{extension}) -> format

The format a file extension such as `Symbol(".sp3")` means, for `read_ephemeris`; `nothing` when no
package has claimed it.
"""
ephemeris_format(::Val) = nothing
