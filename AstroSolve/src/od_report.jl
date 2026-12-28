# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The report an estimator writes as it runs, when it is given a file: what was set up, then for
# each iteration or pass every record's observed and computed values and residual, the summaries
# by link and measurement type, and the estimate it moved to, and at the end the covariance and
# correlation. The layout follows GMAT's batch estimator report, which follows GTDS's. Each part is
# written and flushed as it is computed, so a run that stops partway leaves what it finished.

using Printf: @sprintf
import Dates

struct _OdReport
    io   :: IO
    path :: String
end

const _OD_RULE = repeat("─", 100)

_od_heading(io, text) = (println(io); println(io, _OD_RULE); println(io, text); println(io, _OD_RULE))
_od_link(m) = _od_path_text(m.path.names)
_od_type_name(m) = string(nameof(typeof(m)))
_od_full(x) = isfinite(x) ? @sprintf("%.15g", x) : "—"
_od_short(x) = isfinite(x) ? @sprintf("%.6g", x) : "—"
# Each parameter with its unit, as the report names them: `MESSENGER x (km)`.
_od_labelled(labels, units) = [isempty(u) ? l : "$l ($u)" for (l, u) in zip(labels, units)]

"""
The report opened at `path` and its first part written: the date, the method and its settings,
the spacecraft and their forces, the measurement models with their noise, the records by type,
and the estimated parameters with their a priori values and sigmas.
"""
function _od_report_open(path::AbstractString, method, problem, records, meas, σ, labels, x_ap, σ_ap, t0; warnings = String[])
    dir = dirname(path)
    isempty(dir) || isdir(dir) || throw(ArgumentError("solve!: the report's folder $dir does not exist"))
    io = open(path, "w")
    rep = _OdReport(io, String(path))
    println(io, "Epicycle orbit determination report")
    println(io, "written ", Dates.format(Dates.now(), "yyyy-mm-ddTHH:MM:SS"), " local time")
    # What the fit left out before it began, first, where it cannot be missed.
    if !isempty(warnings)
        _od_heading(io, "WARNINGS")
        foreach(w -> println(io, "  ", w), warnings)
    end

    _od_heading(io, "SETUP")
    println(io, "method: ", nameof(typeof(method)))
    for name in fieldnames(typeof(method))
        name in (:print_status, :report) && continue
        println(io, "  ", rpad(string(name), 16), repr(getfield(method, name)))
    end
    println(io)
    for (sc, prop) in zip(problem.spacecraft, problem.propagators)
        println(io, "spacecraft ", _od_name(sc))
        println(io, "  forces      ", join((string(nameof(typeof(f))) for f in prop.forces.forces), ", "))
        integ = prop.integ
        println(io, "  integrator  ", nameof(typeof(integ.integrator)), ", adaptive step",
                ", relative tolerance ", integ.reltol, ", absolute tolerance ", integ.abstol)
    end
    println(io)
    println(io, "measurement models")
    for (k, m) in enumerate(problem.measurements)
        uses = findall(x -> x === m, meas)
        isempty(uses) && continue
        σs = extrema(σ[uses])
        unit = units(records[first(uses)])
        noise = σs[1] == σs[2] ? "$(_od_short(σs[1])) $unit" : "$(_od_short(σs[1])) to $(_od_short(σs[2])) $unit"
        println(io, "  ", rpad(string(m), 60), " sigma ", noise, ", ", length(uses), " records")
    end
    t = [_od_order(_epoch(r)) for r in records]
    first_t, last_t = _epoch(records[argmin(t)]), _epoch(records[argmax(t)])
    println(io)
    println(io, "records: ", length(records), " from ", first_t.utc.isot, " to ", last_t.utc.isot, " UTC")
    _od_report_passes(io, records, meas)
    println(io)
    println(io, "estimated at ", t0.isot, " ", string(nameof(typeof(t0.scale))))
    w = maximum(length, labels)
    println(io, "  ", rpad("parameter", w), "   ", lpad("a priori", 22), "   ", lpad("a priori sigma", 14))
    for (l, a, s) in zip(labels, x_ap, σ_ap)
        println(io, "  ", rpad(l, w), "   ", lpad(_od_full(a), 22), "   ", lpad(_od_short(s), 14))
    end
    flush(io)
    return rep
end
_od_report_open(::Nothing, args...; kwargs...) = nothing

# Every record of an iteration or pass, in time order: its epoch, type, link, why it was left out,
# observed and computed values, residual, residual over its sigma, and with `elevations` the
# elevation of each leg a station ends, in degrees, in path order. `computed` is what the residual
# was taken from: the reference trajectory for Batch, the estimate before the update for a filter.
function _od_report_records(io, heading, records, meas, residual, used, reason, σ; elevations = nothing,
                            order = sortperm([_od_order(_epoch(r)) for r in records]))
    _od_heading(io, heading)
    links = [_od_link(m) for m in meas]
    types = [_od_type_name(m) for m in meas]
    els = elevations === nothing ? fill("", length(records)) :
          [join((@sprintf("%.2f", el) for (_, el) in e), "/") for e in elevations]
    wl, wt, we = maximum(length, links), maximum(length, types), max(maximum(length, els), length("elevation °"))
    println(io, lpad("record", 7), "  ", rpad("epoch (UTC)", 23), "  ", rpad("type", wt), "  ", rpad("link", wl), "  ",
            rpad("left out", 12), lpad("observed", 24), lpad("computed", 24), lpad("O − C", 16), lpad("(O − C)/σ", 12), "  unit  ",
            elevations === nothing ? "" : lpad("elevation °", we))
    for k in order
        r = records[k]
        o = _value(r)
        c = o - residual[k]
        why = used[k] ? "" : string(reason[k])
        println(io, lpad(string(k), 7), "  ", rpad(first(_epoch(r).utc.isot, 23), 23), "  ", rpad(types[k], wt), "  ",
                rpad(links[k], wl), "  ", rpad(why, 12), lpad(_od_full(o), 24), lpad(_od_full(c), 24),
                lpad(_od_short(residual[k]), 16), lpad(_od_short(residual[k] / σ[k]), 12), "  ", rpad(units(r), 4), "  ",
                elevations === nothing ? "" : lpad(els[k], we))
    end
end

# The summaries of an iteration's residuals, the tables `fit_residuals` prints: by measurement
# type, then each type by link and, with `by_day`, by day. `now` holds the iteration's records,
# models, residuals, sigmas, used flags and reasons, as a fit does.
function _od_report_summaries(io, now; by_day = false)
    table = ResidualTable(NamedTuple[_od_residual_row(now, i) for i in eachindex(now.records)])
    println(io)
    show(io, MIME"text/plain"(), _od_group(table, :type))
    for t in _od_type_order(table.type)
        of_type = filter(r -> r.type == t, table)
        for by in (by_day ? (:link, :day) : (:link,))
            println(io)
            show(io, MIME"text/plain"(), _od_group(of_type, by; of = t))
        end
    end
end

# The ten largest correlations between parameters, by name, largest in size first; the full matrix
# follows, but at more than a few parameters it is read by looking pairs up, not by scanning.
function _od_report_correlations(io, fit; most = 10)
    ρ = fit.correlation
    n = size(ρ, 1)
    pairs = [(i, j) for i in 1:n for j in i + 1:n if isfinite(ρ[i, j])]
    isempty(pairs) && return
    sort!(pairs; by = p -> -abs(ρ[p...]))
    println(io)
    println(io, "largest correlations")
    _od_table(io, ["parameter", "parameter", "correlation"],
              [[fit.labels[i], fit.labels[j], @sprintf("%+.6f", ρ[i, j])] for (i, j) in first(pairs, most)]; left = 2)
end

const _OD_PASS_GAP = 1 / 24      # days: a link silent this long ends a pass

# When each link tracked: its passes in time order, a pass ending where the link has no record for
# an hour or more, each with its start, end and records, and the gaps between passes across all
# links, which is where the orbit is carried by the force model alone.
function _od_report_passes(io, records, meas)
    t = [_od_order(_epoch(r)) for r in records]
    links = [_od_link(m) for m in meas]
    rows = Vector{String}[]
    spans = Tuple{Float64,Int}[]          # each pass as (start, its first record) and (end, its last record)
    ends = Tuple{Float64,Int}[]
    for link in sort(unique(links))
        k = sort(findall(==(link), links); by = i -> t[i])
        start = 1
        for j in eachindex(k)
            (j == length(k) || t[k[j + 1]] - t[k[j]] >= _OD_PASS_GAP) || continue
            a, b = k[start], k[j]
            push!(rows, [link, first(_epoch(records[a]).utc.isot, 16), first(_epoch(records[b]).utc.isot, 16), _od_count(j - start + 1)])
            push!(spans, (t[a], a)); push!(ends, (t[b], b))
            start = j + 1
        end
    end
    println(io)
    println(io, "passes (a link silent for an hour or more starts a new one)")
    _od_table(io, ["link", "start (UTC)", "end (UTC)", "records"], rows; left = 3)

    # The stretches no link covers, an hour or longer.
    when(i) = first(_epoch(records[i]).utc.isot, 16)
    order = sortperm(first.(spans))
    reach = ends[order[1]]
    gaps = String[]
    for p in order[2:end]
        start = spans[p]
        start[1] - reach[1] >= _OD_PASS_GAP &&
            push!(gaps, @sprintf("  no tracking from %s to %s, %.1f h", when(reach[2]), when(start[2]), 24 * (start[1] - reach[1])))
        ends[p][1] > reach[1] && (reach = ends[p])
    end
    foreach(g -> println(io, g), gaps)
end

# The records a fit left out, grouped by type, link and reason: how many, the largest residual over
# sigma among them, and when the first and last were. A group far beyond its sigma is not noise,
# and this is where it shows without reading every record.
function _od_report_left_out(io, fit)
    out = findall(!, fit.used)
    isempty(out) && return
    key(i) = (string(nameof(typeof(fit.models[i]))), _od_link(fit.models[i]), fit.reason[i])
    groups = unique(key.(out))
    sort!(groups; by = g -> (lowercase(g[1]), g[2], reason_text(g[3])))
    when(i) = first(_epoch(fit.records[i]).utc.isot, 16)
    rows = map(groups) do g
        k = filter(i -> key(i) == g, out)
        ratio = [abs(fit.residuals[i] / fit.record_sigma[i]) for i in k]
        largest = any(isfinite, ratio) ? _od_short(maximum(filter(isfinite, ratio))) * " σ" : "—"
        t = sort(k; by = i -> _od_order(_epoch(fit.records[i])))
        [g[1], g[2], reason_text(g[3]), _od_count(length(k)), largest, when(first(t)), when(last(t))]
    end
    println(io)
    println(io, "left out")
    _od_table(io, ["type", "link", "reason", "records", "largest |O − C|/σ", "first (UTC)", "last (UTC)"], rows; left = 3)
end

# The estimate an iteration moved to: each parameter's value before, the correction, the value
# after, its sigma, and the correction over that sigma.
function _od_report_update(io, labels, before, δ, P)
    println(io)
    println(io, "estimate")
    w = maximum(length, labels)
    println(io, "  ", rpad("parameter", w), lpad("before", 24), lpad("correction", 16), lpad("after", 24), lpad("sigma", 14), lpad("correction/σ", 14))
    σ = sqrt.(max.(diag(P), 0.0))
    for (l, x, d, s) in zip(labels, before, δ, σ)
        println(io, "  ", rpad(l, w), lpad(_od_full(x), 24), lpad(_od_short(d), 16), lpad(_od_full(x + d), 24),
                lpad(_od_short(s), 14), lpad(_od_short(s > 0 ? d / s : NaN), 14))
    end
end

"""One Batch or SRIF iteration: its records, its summaries, its RMS and the estimate it moved to."""
function _od_report_iteration(rep::_OdReport, it, records, meas, residual, used, reason, σ, els, labels, before, δ, P, rms, predicted, ratio)
    io = rep.io
    _od_report_records(io, "ITERATION $it: MEASUREMENT RESIDUALS", records, meas, residual, used, reason, σ; elevations = els)
    _od_report_summaries(io, (records = records, models = meas, residuals = residual, record_sigma = σ, used = used, reason = reason))
    println(io)
    println(io, "weighted RMS ", _od_short(rms), ", predicted for the next iteration ", _od_short(predicted),
            ", largest correction ", _od_short(ratio), " σ")
    _od_report_update(io, labels, before, δ, P)
    flush(io)
end
_od_report_iteration(::Nothing, args...) = nothing

"""
One filter pass, in time order: each record's observed value, its residual before its update, the
innovation sigma the editing tests that against and their ratio, its residual after the update,
and with a smoother its residual at the smoothed state, then the elevations; and the summaries of
the residuals the pass ends with, the smoothed ones when there are.
"""
function _od_report_pass(rep::_OdReport, pass, records, meas, rows)
    io = rep.io
    smoothed = rows.smoothed !== nothing
    _od_heading(io, "PASS $pass: MEASUREMENT RESIDUALS")
    order = sortperm([_od_order(_epoch(r)) for r in records])
    links = [_od_link(m) for m in meas]
    types = [_od_type_name(m) for m in meas]
    els = rows.elevations === nothing ? fill("", length(records)) :
          [join((@sprintf("%.2f", el) for (_, el) in e), "/") for e in rows.elevations]
    wl, wt, we = maximum(length, links), maximum(length, types), max(maximum(length, els), length("elevation °"))
    println(io, lpad("record", 7), "  ", rpad("epoch (UTC)", 23), "  ", rpad("type", wt), "  ", rpad("link", wl), "  ",
            rpad("left out", 12), lpad("observed", 24), lpad("prefit", 16), lpad("innovation σ", 14), lpad("prefit/σ", 10),
            lpad("postfit", 16), smoothed ? lpad("smoothed", 16) : "", "  unit  ", lpad("elevation °", we))
    for k in order
        r = records[k]
        why = rows.used[k] ? "" : string(rows.reason[k])
        println(io, lpad(string(k), 7), "  ", rpad(first(_epoch(r).utc.isot, 23), 23), "  ", rpad(types[k], wt), "  ",
                rpad(links[k], wl), "  ", rpad(why, 12), lpad(_od_full(_value(r)), 24), lpad(_od_short(rows.prefit[k]), 16),
                lpad(_od_short(rows.innovation_sigma[k]), 14), lpad(_od_short(rows.prefit[k] / rows.innovation_sigma[k]), 10),
                lpad(_od_short(rows.postfit[k]), 16), smoothed ? lpad(_od_short(rows.smoothed[k]), 16) : "",
                "  ", rpad(units(r), 4), "  ", lpad(els[k], we))
    end
    final = smoothed ? rows.smoothed : rows.postfit
    println(io)
    println(io, "summaries of the ", smoothed ? "smoothed" : "postfit", " residuals")
    _od_report_summaries(io, (records = records, models = meas, residuals = final, record_sigma = rows.sigma, used = rows.used,
                              reason = rows.reason))
    flush(io)
end
_od_report_pass(::Nothing, args...) = nothing

"""
The end: how the solve finished, the final estimate, the summaries of its residuals by type, link
and day, and its covariance and correlation; the file is closed.
"""
function _od_report_close(rep::_OdReport, fit, title)
    io = rep.io
    _od_heading(io, "FINAL ESTIMATE")
    println(io, title)
    names = _od_labelled(fit.labels, fit.units)
    w = maximum(length, names)
    # Batch and SRIF also give each parameter's sigma from the used records alone, no a priori.
    data = hasproperty(fit, :observability) ? fit.observability.data_sigma : nothing
    println(io, "  ", rpad("parameter", w), lpad("a priori", 24), lpad("estimate", 24), lpad("sigma", 14),
            data === nothing ? "" : lpad("a priori σ", 14) * lpad("data alone σ", 16))
    for (k, (l, a, x, s)) in enumerate(zip(names, fit.apriori, fit.estimate, fit.sigma))
        println(io, "  ", rpad(l, w), lpad(_od_full(a), 24), lpad(_od_full(x), 24), lpad(_od_short(s), 14),
                data === nothing ? "" : lpad(_od_short(fit.apriori_sigma[k]), 14) * lpad(isinf(data[k]) ? "none" : _od_short(data[k]), 16))
    end
    if data === nothing
        println(io)
        println(io, "  A filter's information is spread over its steps rather than held in one matrix, so no ",
                "solve-fors are listed as unobservable or weakly observable.")
    else
        _od_observability_lines(io, fit.observability, fit.labels)
    end
    _od_heading(io, "FINAL RESIDUALS")
    _od_report_summaries(io, fit; by_day = true)
    _od_report_left_out(io, fit)
    _od_report_correlations(io, fit)
    for (name, M, fmt) in (("covariance", fit.covariance, x -> @sprintf("%19.12e", x)), ("correlation", fit.correlation, x -> @sprintf("%10.6f", x)))
        println(io)
        println(io, name)
        for (l, row) in zip(names, eachrow(M))
            println(io, "  ", rpad(l, w), " ", join(fmt.(row), " "))
        end
    end
    close(io)
    return nothing
end
_od_report_close(::Nothing, args...) = nothing
