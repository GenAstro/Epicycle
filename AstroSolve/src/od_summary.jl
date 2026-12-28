# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# What a fit prints when a solve returns: the span, the records used and left out by measurement
# type with their RMS and mean in readable units, why records were left out, and the estimate
# against its a priori. Every record goes to the report, never to the terminal.

using Printf: @sprintf

"""
    reason_text(reason::Symbol) -> String

The words a fit's summary and report use for a reason a record was left out (a fit's `reason`).
The estimators' own are `:initial`, `:sigma` and `:inner`, and `:elevation` comes from
[`excluded`](@ref); a measurement model that gives a reason of its own adds a method for
`reason_text(::Val{reason})`. Any other reason prints as its name.
"""
reason_text(reason::Symbol) = reason_text(Val(reason))
reason_text(::Val{:initial}) = "first-iteration sigma edit"
reason_text(::Val{:sigma}) = "sigma edit"
reason_text(::Val{:inner}) = "inner-loop sigma edit"
reason_text(::Val{:elevation}) = "below the elevation mask"
reason_text(::Val{R}) where {R} = replace(string(R), '_' => ' ')

# A unit as a multiple of its SI unit, so a value can take a readable prefix: km is 10³ m.
const _OD_SI = Dict("km" => (1e3, "m"), "m" => (1.0, "m"), "km/s" => (1e3, "m/s"), "m/s" => (1.0, "m/s"),
                    "ns" => (1e-9, "s"), "s" => (1.0, "s"), "Hz" => (1.0, "Hz"))
const _OD_PREFIXES = ((1e9, "G"), (1e6, "M"), (1e3, "k"), (1.0, ""), (1e-3, "m"), (1e-6, "μ"), (1e-9, "n"), (1e-12, "p"))

# The scale and unit text to show values of size `size` in `unit`: the largest prefix that leaves
# at least 0.1, so 0.025 Hz reads 25 mHz and 0.05 km reads 50 m. Kilometres and larger stay km. A
# unit with no SI form is shown as it is.
function _od_display_unit(size, unit)
    haskey(_OD_SI, unit) && isfinite(size) && size > 0 || return 1.0, unit
    to_si, si = _OD_SI[unit]
    s = size * to_si
    for (p, name) in _OD_PREFIXES
        si == "m" && p > 1e3 && continue
        s / p >= 0.1 && return to_si / p, name * si
    end
    p, name = last(_OD_PREFIXES)
    return to_si / p, name * si
end

_od_count(n::Integer) = replace(string(n), r"(?<=\d)(?=(\d{3})+$)" => ",")
_od_num(x) = !isfinite(x) ? "—" : abs(x) >= 1e5 || (x != 0 && abs(x) < 1e-3) ? @sprintf("%.4e", x) : @sprintf("%.4g", x)
# An estimate to ten significant figures, as the value written back to the objects; its sigma to three.
_od_value(x) = isfinite(x) ? @sprintf("%.10g", x) : "—"
# Three significant figures, written out in full from a thousand to ten million: 7000, not 7e+03.
_od_sigma(x) = !isfinite(x) ? "—" : 1e3 <= abs(x) < 1e7 ? string(round(Int, round(x; sigdigits = 3))) : @sprintf("%.3g", x)
_od_signed(x) = !isfinite(x) ? "—" : (x >= 0 ? "+" : "") * _od_num(x)
# A mean beside its RMS, to one decimal more than the RMS shows, so a mean near zero reads as
# small against it rather than in an exponent: -0.0001 mHz beside 1.052 mHz.
function _od_mean(mean, rms)
    isfinite(mean) || return "—"
    s = _od_num(rms)
    (isfinite(rms) && !occursin('e', s)) || return _od_signed(mean)
    decimals = occursin('.', s) ? length(s) - findfirst('.', s) : 0
    return @sprintf("%+.*f", decimals + 1, mean)
end

# The order every table lists measurement types in: alphabetical, ignoring case.
_od_type_order(types) = sort(unique(types); by = t -> lowercase(string(t)))

# The records of each measurement type, in the tables' order.
function _od_by_type(fit)
    types = _od_type_order(nameof(typeof(m)) for m in fit.models)
    return [(t, findall(m -> nameof(typeof(m)) == t, fit.models)) for t in types]
end

# One row per measurement type. The prefix of its unit follows the median sigma, so a row reads in
# the unit its noise is stated in, or with `by_rms` the RMS, for an iteration far from the data.
function _od_type_rows(fit; by_rms = false)
    rows = NamedTuple[]
    for (t, k) in _od_by_type(fit)
        unit = units(fit.records[first(k)])
        u = filter(i -> fit.used[i], k)
        r = fit.residuals[u]
        rms = isempty(r) ? NaN : sqrt(sum(abs2, r) / length(r))
        mean = isempty(r) ? NaN : sum(r) / length(r)
        σ = fit.record_sigma[k]
        σlo, σhi = extrema(σ)
        scale, shown = _od_display_unit(by_rms && isfinite(rms) ? rms : sort(σ)[cld(length(σ), 2)], unit)
        sigma = σlo == σhi ? _od_num(σlo * scale) : _od_num(σlo * scale) * "–" * _od_num(σhi * scale)
        push!(rows, (type = string(t), used = length(u), left_out = length(k) - length(u),
                     rms = _od_num(rms * scale), mean = _od_mean(mean * scale, rms * scale), sigma = sigma, unit = shown))
    end
    return rows
end

function _od_reasons_line(fit)
    out = filter(!=(:none), fit.reason)
    isempty(out) && return ""
    counts = [(r, count(==(r), out)) for r in unique(out)]
    sort!(counts; by = last, rev = true)
    return "left out: " * join(["$(_od_count(n)) $(reason_text(r))" for (r, n) in counts], ", ")
end

# A table: the first `left` columns left-aligned, the rest right-aligned.
function _od_table(io, header, rows; indent = "  ", left = 1)
    widths = [maximum(length, [header[j]; [row[j] for row in rows]]) for j in eachindex(header)]
    line(cells) = indent * join([j <= left ? rpad(c, widths[j]) : lpad(c, widths[j]) for (j, c) in enumerate(cells)], "   ")
    println(io, rstrip(line(header)))
    foreach(row -> println(io, rstrip(line(row))), rows)
end

# The summary every fit prints: `title` is its first line, `estimate_time` the epoch of its
# estimate, and `apriori` whether the a priori is shown beside it.
function _od_summary(io, fit, title; estimate_time = fit.epoch, apriori = true)
    println(io, title)
    hasproperty(fit, :message) && !isempty(fit.message) && println(io, "  ", fit.message)
    t = [_epoch(r) for r in fit.records]
    first_t, last_t = t[argmin(_od_order.(t))], t[argmax(_od_order.(t))]
    days = (_od_order(last_t) - _od_order(first_t))
    println(io, "  ", first(first_t.utc.isot, 16), " to ", first(last_t.utc.isot, 16), " UTC, ",
            @sprintf("%.3g", days), days == 1 ? " day" : " days")
    println(io, "  ", _od_count(length(fit.records)), " records, ", _od_count(count(fit.used)), " used")
    foreach(note -> println(io, "  ", note), fit.notes)
    println(io)
    rows = _od_type_rows(fit)
    _od_table(io, ["type", "used", "left out", "RMS", "mean", "sigma"],
              [[r.type, _od_count(r.used), _od_count(r.left_out), "$(r.rms) $(r.unit)", "$(r.mean) $(r.unit)", "$(r.sigma) $(r.unit)"] for r in rows])
    reasons = _od_reasons_line(fit)
    isempty(reasons) || (println(io); println(io, "  ", reasons))
    println(io)
    when = "estimate at " * estimate_time.isot * " " * string(nameof(typeof(estimate_time.scale)))
    if apriori
        _od_table(io, [when, "unit", "a priori", "±", "estimate", "±"],
                  [[l, u, _od_value(a), _od_sigma(sa), _od_value(x), _od_sigma(s)]
                   for (l, u, a, sa, x, s) in zip(fit.labels, fit.units, fit.apriori, fit.apriori_sigma, fit.estimate, fit.sigma)]; left = 2)
    else
        _od_table(io, [when, "unit", "estimate", "±"], [[l, u, _od_value(x), _od_sigma(s)] for (l, u, x, s) in zip(fit.labels, fit.units, fit.estimate, fit.sigma)];
                  left = 2)
    end
    hasproperty(fit, :observability) && _od_observability_lines(io, fit.observability, fit.labels; most = 10)
end

# The block Batch and SRIF print as each iteration finishes: how long it took, its weighted RMS and
# the one its correction predicts, the largest correction in sigmas, then the records of each type
# used with their RMS and mean, and the records left out by reason. `now` holds the iteration's
# records, models, used flags, residuals, sigmas and reasons, as a fit does.
function _od_iteration_status(io, it, seconds, rms, predicted, ratio, lanes, now)
    lane_text = lanes === :floating ? ", lanes floating" : lanes === :locked ? ", lanes locked" : ""
    println(io, @sprintf("iteration %d   %.0f s   weighted RMS %.6g → predicted %.6g   largest correction %.3g σ%s",
                         it, seconds, rms, predicted, ratio, lane_text))
    rows = _od_type_rows(now; by_rms = true)
    cells = [[r.type, _od_count(r.used) * " used", "RMS " * r.rms * " " * r.unit, "mean " * r.mean * " " * r.unit] for r in rows]
    w = [maximum(c -> length(c[j]), cells) for j in 1:4]
    foreach(c -> println(io, "  ", rpad(c[1], w[1]), "   ", lpad(c[2], w[2]), "   ", rpad(c[3], w[3]), "   ", c[4]), cells)
    left = count(!=(:none), now.reason)
    left == 0 || println(io, "  ", replace(_od_reasons_line(now), "left out: " => "left out $(_od_count(left)): "))
    flush(io)
end

# The a priori standard deviations from an information matrix that is zero where no prior was
# given: NaN there.
function _od_apriori_sigma(W0)
    σ = fill(NaN, size(W0, 1))
    keep = findall(k -> W0[k, k] > 0, axes(W0, 1))
    isempty(keep) || (σ[keep] = sqrt.(diag(inv(Symmetric(W0[keep, keep])))))
    return σ
end

# The line a solve opens with when it prints its status, so one solve's iterations read apart from
# the next's: the method, the records by type, the parameters, and the epoch of the estimate.
function _od_opening(io, method_name, models, n_parameters, epoch)
    counts = [(t, count(m -> nameof(typeof(m)) == t, models)) for t in _od_type_order(nameof(typeof(m)) for m in models)]
    println(io, method_name, ": ", _od_count(length(models)), " records (",
            join(("$(_od_count(n)) $t" for (t, n) in counts), ", "), "), ", n_parameters,
            n_parameters == 1 ? " parameter" : " parameters", ", estimated at ", epoch.isot, " ", string(nameof(typeof(epoch.scale))))
    flush(io)
end
