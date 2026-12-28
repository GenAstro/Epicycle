# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Tracking compared with an ephemeris, before or without any fit. The ephemeris stands where an
# estimator's integrated trajectory stands, so each measurement is computed by its own signal model
# exactly as a fit computes it, and two orbits' residuals are comparable.

using AstroModels: SpacecraftHistory, state_at, coverage
import AstroProp: sensitivity
using AstroProp: PointMassGravity, IntegratorConfig, Tsit5
using AstroFrames: CoordinateSystem, ICRF
using AstroStates: to_vector

# An ephemeris read as a trajectory that varies nothing. Its layout says the spacecraft is about the
# ephemeris's center, which is all a signal model asks of a propagator here; nothing is integrated.
struct EphemerisTrajectory <: AbstractTrajectory
    layout  :: TrajectoryLayout
    history :: SpacecraftHistory
    frame   :: CoordinateSystem
end

# About the ephemeris's center in ICRF axes, as an integration holds a state. Where segments
# overlap, the history's overlap setting chooses; at a maneuver, `side` says which state.
function state(e::EphemerisTrajectory, ::Spacecraft, t::AstroEpochs.Time; side::Symbol = :after)
    c = state_at(e.history, t; side)
    return to_vector(CartesianState(Coordinate(c, e.frame)))
end

sensitivity(::EphemerisTrajectory, ::Spacecraft, ::AstroEpochs.Time; side::Symbol = :after) = zeros(6, 0)

"""
    ephemeris_residuals(tracking, eph) -> ResidualTable
    ephemeris_residuals(tracking, eph, T) -> ResidualTable
    ephemeris_residuals(tracking, eph[, T]; span, by) -> ResidualSummary

Each form also takes `signal` and `editing`.

The residual of each record in `tracking` with the spacecraft on the ephemeris `eph`, with no fit:
observed minus computed, each measurement computed by its own signal model, as a fit computes it.
This says how well the tracking and its models agree with a published orbit, and computing a fit's
residuals and a published orbit's with one set of models is an objective test between them. Compare
standard deviations rather than means when the fit estimates a bias. A published orbit's own biases
are not published with it, so its range compares only by `by = :pass`, within a pass.

- `tracking`: the [`measurements`](@ref) set, with its records.
- `eph`: a `SpacecraftHistory`, such as `read_ephemeris` returns, or a `Spacecraft` with a history.
- `T`: the measurement type to take alone, such as `TwoWayDoppler`.
- `span`: `(start, stop)`, the records to take. All of them by default.
- `by`: `:link`, `:type`, `:day`, `:hour` or `:pass`, for a summary in groups in place of the table.
- `signal`: a signal model to compute every measurement with, as an [`ODProblem`](@ref)'s `signal` does.
  `nothing` leaves each measurement's own.
- `editing`: which records may be used, as [`Batch`](@ref)'s `editing` takes it: an [`Editor`](@ref), a
  [`SigmaEdit`](@ref) or a number of sigmas. Give the fit's to compare the two on the same terms. The
  rules apply as in a fit. The orbit does not move, so the sigma edit starts at `initial` and repeats
  at `multiplier` × the weighted RMS until the records used stop changing, keeping the residual of
  each record it leaves out. A bias a fit would estimate is on the measurements, `m.bias`, and without
  it a whole link can fall to the edit.

A record the ephemeris does not cover, over all that its measurement reads, is left out with the
reason `:coverage`, as a record below a station's mask is left out with `:elevation`. A range known
only to within an ambiguity is taken to the nearest whole number of it. `tracking` must be of one
spacecraft. The table's `sigma` and `ratio` are from the noise on the measurements.

# Example
```julia
tracking = measurements(TDMFile.(tdm_paths), lro, stations)
geodyn   = read_ephemeris("lro_es_90_grgm900c_l600.bsp"; naif_id = -85)

println(ephemeris_residuals(tracking, geodyn; span, by = :type))
println(ephemeris_residuals(tracking, geodyn, TwoWayDoppler; span, by = :link))

plot_residuals(ephemeris_residuals(tracking, geodyn; span))
```
"""
function ephemeris_residuals(tracking::MeasurementSet, eph::Union{SpacecraftHistory,Spacecraft}, T::Union{Nothing,Type} = nothing;
                             span = nothing, by = nothing, signal = nothing, editing = nothing)
    records = getfield(tracking, :records)
    isempty(records) && throw(ArgumentError(
        "ephemeris_residuals: the measurement set has no records. Build it from the tracking files, " *
        "measurements(files, spacecraft, stations)."))
    td, problem = _od_along(tracking, eph isa Spacecraft ? eph.history : eph, signal)
    if span !== nothing
        from, to = _od_order(span[1]), _od_order(span[2])
        records = filter(r -> from <= _od_order(_epoch(r)) <= to, records)
        isempty(records) && throw(ArgumentError("ephemeris_residuals: no records in the span $(span[1].isot) to $(span[2].isot)"))
    end
    records, notes = _od_set_aside(problem, records)
    meas = _od_measurements_of(problem, records)
    if T !== nothing
        k = findall(m -> m isa T, meas)
        isempty(k) && throw(ArgumentError(
            "ephemeris_residuals: the tracking has no $(nameof(T)) records; its types are " *
            join(unique(string(nameof(typeof(m))) for m in meas), ", ")))
        records, meas = records[k], meas[k]
    end
    covered = [(_od_order(a), _od_order(b)) for (a, b) in coverage(td.history)]
    rows = NamedTuple[_od_row_along(td, k, m, r, _od_signal(problem, m), covered) for (k, (m, r)) in enumerate(zip(meas, records))]
    rows = _od_edit_along(rows, records, meas, editing)
    table = ResidualTable(rows[sortperm([_od_order(r.epoch) for r in rows])])
    by === nothing && return table
    return _od_group(table, by; of = T === nothing ? "" : string(nameof(T)),
                     heading = _od_along_heading(td.history, T, by, table, span),
                     notes = [notes; _od_reasons_line((; reason = table.reason))])
end

# The ephemeris as a trajectory, and a problem that finds each record's measurement as a fit does.
function _od_along(tracking, history, signal)
    segments = AstroModels.segments(history)
    isempty(segments) && throw(ArgumentError("ephemeris_residuals: the ephemeris is empty"))
    craft = unique(p for m in tracking for p in m.path.participants if p isa Spacecraft)
    length(craft) == 1 || throw(ArgumentError(
        "ephemeris_residuals: an ephemeris is of one spacecraft, and the measurements are of " *
        join(_od_name.(craft), ", ") * ". Take one spacecraft's measurements first, tracking[spacecraft]."))
    center = first(segments).coordinate_system.origin
    placeholder = OrbitPropagator(ForceModel(PointMassGravity(center, ())), IntegratorConfig(Tsit5()))
    problem = ODProblem(spacecraft = only(craft), propagator = placeholder, measurements = tracking, signal = signal)
    td = EphemerisTrajectory(TrajectoryLayout(problem; varied = false), history, CoordinateSystem(center, ICRF()))
    return td, problem
end

function _od_row_along(td, k, m, r, signal, covered)
    t, value = _epoch(r), _value(r)
    before, after = window(signal, m, r)
    pad = _od_time_pad(m, td.layout)
    lo, hi = _od_order(t) - (before + pad) / 86400.0, _od_order(t) + (after + pad) / 86400.0
    reason = any(((a, b),) -> a <= lo && hi <= b, covered) ? excluded(signal, m, r, td) : :coverage
    res = NaN
    if reason === :none
        res = value - _od_observe(td, m, r, signal)[1]
        M = ambiguity(signal, m, r)
        M > 0 && (res -= M * round(res / M))
    end
    σ = reason === :coverage ? NaN : _od_sigma(td, m, t)
    return (record = k, epoch = t, type = string(nameof(typeof(m))), link = _od_path_text(m.path.names),
            observed = value, computed = value - res, residual = res, sigma = σ, ratio = res / σ,
            used = reason === :none, reason = reason, unit = units(r))
end

reason_text(::Val{:coverage}) = "outside the ephemeris"

# The editor's rules, then its sigma edit on the records they select, to the fixed point the orbit
# allows: with nothing to correct, the RMS a fit would predict is the RMS.
function _od_edit_along(rows, records, meas, editing)
    editing === nothing && return rows
    why = [r.reason for r in rows]
    chosen = _od_selection(_od_rules(editing), records, meas)
    for k in eachindex(why)
        why[k] === :none && (why[k] = chosen[k])
    end
    tested = why .=== :none
    edit = _editing(_od_statistical(editing))
    if edit !== nothing
        ratio = [abs(r.ratio) for r in rows]
        kept = tested .& (ratio .<= edit.initial)
        for _ in 1:100
            any(kept) || break
            level = edit.multiplier * sqrt(sum(abs2, ratio[kept]) / count(kept)) + edit.additive
            next = tested .& (ratio .<= level)
            next == kept && break
            kept = next
        end
        why[tested .& .!kept] .= :sigma
    end
    return [merge(r, (used = w === :none, reason = w)) for (r, w) in zip(rows, why)]
end

function _od_along_heading(history, T, by, table, span)
    files = unique(basename(s.metadata["source"].path) for s in AstroModels.segments(history) if haskey(s.metadata, "source"))
    name = length(files) == 1 ? only(files) : isempty(files) ? "the history" : "$(length(files)) files"
    from, to = span === nothing ? (first(table.epoch), last(table.epoch)) : span
    return [string(T === nothing ? "Residuals" : "$(nameof(T)) residuals", " along ", name, " by ", by, ", no fit"),
            string(first(from.utc.isot, 19), " to ", first(to.utc.isot, 19), " UTC")]
end
