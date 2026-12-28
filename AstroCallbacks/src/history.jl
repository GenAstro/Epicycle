# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# =============================================================================
# `history` — a quantity over every recorded sample.
#
# `report` used to live here too. It moved to `EpicycleIO`, which is where getting results
# out of Epicycle belongs; this package is about quantities.
#
# The subject does not vary during a walk; the *sample* does. Every recorded
# state is a snapshot of the same spacecraft, and the walk evaluates the same
# quantity against each in turn. That is why a `Calc` carries its subject and
# why it must keep its parts: `reapply` swaps the subject for a sample and
# leaves the dependencies alone.
#
# Several columns come from one walk. Each `Calc` carries its own coordinate
# system, so columns in *different* frames still share the traversal — only the
# per-sample conversion differs, and that is the irreducible cost. Frame
# conversion is ~111 µs into ITRF against ~3.9 µs same-frame, so asking column
# by column would repeat the dominant cost.
#
# Calcs naming different subjects are walked separately, because they are
# different recordings with their own sample times. Reporting altitude for two
# spacecraft is two series, not one.
# =============================================================================

"""
    history(calcs::Calc...) -> values or (values...)

Evaluate each `Calc` over every recorded sample of its subject.

Returns one vector per `Calc`, in the order given. A single `Calc` returns a
bare vector. Columns naming the same subject share one walk of its history.

Time is a quantity like any other: ask for it with `Calc(epoch, sat)`.

# Examples
```julia
t, r, v = history(Calc(epoch,           sat),
                  Calc(position_vector, sat, EarthMJ2000Eq),
                  Calc(velocity_vector, sat, EarthMJ2000Eq))
```

Columns in different frames still cost one traversal:

```julia
t, r_eq, r_ec = history(Calc(epoch,           sat),
                        Calc(position_vector, sat, EarthMJ2000Eq),
                        Calc(position_vector, sat, EarthMJ2000Ec))
```

# Notes
Each sample is expressed in the subject's own coordinate system, so a quantity read
without one, such as `Calc(raan, sat)`, gives the same value it would give called
directly on `sat` at that instant.

A history records each sample's epoch, position and velocity. Any quantity computed
from those can be read, including your own. Mass, drag and SRP coefficients and other
spacecraft properties are not recorded; asking for one throws an `ArgumentError`.

A quantity that reads a second spacecraft, such as the distance between two, reads the
second one from its own history at each sample's epoch, so the two need not have been
propagated together. If the second spacecraft's history does not cover an epoch, this throws
an `ArgumentError` naming it.

A spacecraft records its history by default. If it has no recorded states, because it was
built with `save_history = false` or has not been propagated, this throws an `ArgumentError`
saying which, rather than returning empty columns.
"""
function history(calcs::Calc...)
    isempty(calcs) && throw(ArgumentError("`history` needs at least one Calc."))

    columns = Vector{Any}(undef, length(calcs))

    # One walk per distinct subject. `===` rather than `==`: two spacecraft
    # with identical states are still two recordings.
    subjects = Any[]
    for c in calcs
        s = _subject_of(c)
        any(x -> x === s, subjects) || push!(subjects, s)
    end

    for s in subjects
        which = [i for i in eachindex(calcs) if _subject_of(calcs[i]) === s]
        walked = _walk(s, [calcs[i] for i in which])
        for (k, i) in enumerate(which)
            columns[i] = walked[k]
        end
    end

    return length(columns) == 1 ? columns[1] : Tuple(columns)
end

"""The subject of a `Calc`, stored as its first argument."""
_subject_of(c::Calc) = first(c.args)

"""
Evaluate every `Calc` against each recorded sample of `subject`, in one pass.

A sample is rebuilt as a `Coordinate` and expressed in the subject's own frame. A
propagator records in its own frame, which need not be the spacecraft's, and a
quantity read without a coordinate system reads in the frame of what it is given.
Converting here makes `history(Calc(raan, sat))` agree with `raan(sat)` at the same
instant. A column that names its frame converts from there as before.
"""
function _walk(subject, calcs::Vector{<:Calc})
    h = _history_of(subject)
    all(seg -> isempty(seg.times), h.segments) && _nothing_recorded(subject)

    own = frame_of(subject)
    columns = [Any[] for _ in calcs]
    for seg in h.segments, i in eachindex(seg.times)
        sample = _in_frame(Coordinate(seg.states[i], seg.coordinate_system, seg.times[i]), own)
        side = _side(seg, i)
        for (k, c) in enumerate(calcs)
            others = map(d -> _at(d, subject, sample, side), Base.tail(c.args))
            push!(columns[k], _evaluate_sample(c, sample, others))
        end
    end
    return [identity.(col) for col in columns]     # narrow Any[] to a real type
end

# No samples to walk. The usual cause is a spacecraft built with `save_history = false`, so name
# that setting when it is off; otherwise nothing has been propagated.
function _nothing_recorded(subject)
    name = _name_of(subject)
    if hasproperty(subject, :save_history) && !subject.save_history
        throw(ArgumentError(
            "history: $(name) records no history because it has save_history = false. Set " *
            "$(name).save_history = true, or build it without that option, then propagate again."))
    end
    throw(ArgumentError("history: $(name) has no recorded states. Propagate it first."))
end

_in_frame(c::Coordinate, cs) = frame_of(c) == cs ? c : Coordinate(c, cs)

# A sample holds an epoch, a position and velocity, and a frame. A quantity that needs anything
# else, such as mass, fails on it with a MethodError or a missing field; say why instead.
function _evaluate_sample(c::Calc, sample, others)
    try
        return c.f(sample, others...)
    catch e
        _not_recorded(e, c.f) || rethrow()
        name = EpicycleBase.label(c.f) == "quantity" ? string(nameof(c.f)) : EpicycleBase.label(c.f)
        throw(ArgumentError(
            "history: $(name) cannot be read from history. A history records each sample's " *
            "epoch, position and velocity, not mass or other spacecraft properties."))
    end
end

_not_recorded(e::MethodError, f) = e.f === f && !isempty(e.args) && first(e.args) isa Coordinate
_not_recorded(e, f) = occursin(r"type Coordinate has no field", sprint(showerror, e))

# Another spacecraft in the quantity, such as the second one in a separation, is read from its own
# history at the sample's epoch. Left as it is, it would be read at its current state, and every
# value but the last would be wrong. A dependency that is not a spacecraft, such as a coordinate
# system, is passed unchanged.
_at(dep, subject, sample, side) = dep
function _at(other::Spacecraft, subject, sample, side)
    other === subject && return sample
    try
        return _in_frame(state_at(other, sample.time; side = side), frame_of(other))
    catch e
        e isa ArgumentError || rethrow()
        throw(ArgumentError(
            "the quantity also reads $(_name_of(other)), and its history does not cover " *
            "$(sample.time): $(e.msg)"))
    end
end

# Which side of an event the other spacecraft is read on. A segment's latest sample is the state
# before whatever ends it, such as a maneuver, and every other sample is after its segment's start.
function _side(seg, i)
    length(seg.times) == 1 && return :after
    latest = seg.times[end] > seg.times[1] ? lastindex(seg.times) : firstindex(seg.times)
    return i == latest ? :before : :after
end

_history_of(sc) = sc.history
_name_of(sc) = hasproperty(sc, :name) && !isempty(sc.name) ? sc.name : string(typeof(sc))
