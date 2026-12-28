# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Per-pass biases for Batch and SRIF. `Vary(bias, m; process_noise = PerPass(gap))` estimates one
# bias for each of measurement m's passes. The measurement's own bias column is the first pass;
# the later passes are columns appended after the layout's, each with the first pass's a priori
# value and information. A record in a later pass reads its pass's bias: the measurement computes
# the record with its own bias, the first pass's, and the row and value are moved to the record's
# pass here. EKF carries one bias and resets it at each pass start instead (od_sequential.jl).

# One measurement's per-pass bias: the column of its first pass, the columns of the later passes,
# each record's pass (0 for a record of another measurement), and when each pass starts.
struct _PassBias
    column :: Int
    extra  :: Vector{Int}
    pass   :: Vector{Int}
    starts :: Vector{AstroEpochs.Time}
end

# The passes of every PerPass bias, with the later passes' columns numbered from after the layout's
# `n_layout`. A pass starts at a record of the measurement more than `gap` seconds after the one
# before it, among all its records, used or not.
function _od_pass_biases(svs, records, meas, n_layout)
    out = _PassBias[]
    k = 0
    next = n_layout
    for sv in svs
        cols = k + 1:k + length_of(sv)
        k = last(cols)
        sv.process_noise isa PerPass || continue
        sv.calc.f === bias && length(cols) == 1 || throw(ArgumentError(
            "solve!: PerPass process noise is for a measurement's bias; $(sv.name) is $(_od_variable_label(sv))"))
        m = first(sv.calc.args)
        mine = sort([i for i in eachindex(records) if meas[i] === m]; by = i -> _od_order(_epoch(records[i])))
        pass = zeros(Int, length(records))
        starts = AstroEpochs.Time[]
        last_t = -Inf
        for i in mine
            t = _od_order(_epoch(records[i]))
            (t - last_t) * 86400.0 > sv.process_noise.gap && push!(starts, _epoch(records[i]))
            pass[i] = length(starts)
            last_t = t
        end
        extra = collect(next + 1:next + max(length(starts) - 1, 0))
        next += length(extra)
        push!(out, _PassBias(only(cols), extra, pass, starts))
    end
    return out
end

# The a priori estimate and information matrix grown by the later passes, each taking its first
# pass's value and information.
function _od_pass_prior(x_ap, W0, passes)
    n = length(x_ap) + sum(pb -> length(pb.extra), passes; init = 0)
    x = vcat(x_ap, [x_ap[pb.column] for pb in passes for _ in pb.extra])
    W = zeros(n, n)
    W[axes(W0)...] = W0
    for pb in passes, c in pb.extra
        W[c, c] = W0[pb.column, pb.column]
    end
    return x, W
end

# Record k's row and value moved to its pass: the one in the first pass's column goes to the
# record's pass's column, and the value, computed with the first pass's bias, takes the difference.
function _od_pass_row!(row, value, passes, k, x)
    for pb in passes
        p = pb.pass[k]
        p > 1 || continue
        c = pb.extra[p - 1]
        row[c] = row[pb.column]
        row[pb.column] = 0.0
        value += x[c] - x[pb.column]
    end
    return value
end

# Each pass's label: the bias's own, with the start of the pass.
function _od_pass_labels!(labels, passes)
    for pb in passes
        isempty(pb.starts) && continue
        base = labels[pb.column]
        labels[pb.column] = "$base, pass from $(first(pb.starts[1].isot, 16))"
        append!(labels, ["$base, pass from $(first(t.isot, 16))" for t in pb.starts[2:end]])
    end
    return labels
end

# Each later pass's column has its first pass's unit.
function _od_pass_units!(units, passes)
    for pb in passes
        isempty(pb.starts) && continue
        append!(units, fill(units[pb.column], length(pb.starts) - 1))
    end
    return units
end

# The SRIF's a priori rows for the later passes, one per pass, its sigma's inverse in its column.
function _srif_with_passes(s, W, passes)
    isempty(passes) && return s
    rows = zeros(sum(pb -> length(pb.extra), passes), s.n)
    i = 0
    for pb in passes, c in pb.extra
        i += 1
        rows[i, c] = sqrt(W[c, c])
    end
    return _SrifModel(s.n, s.stochastic, vcat(s.prior_rows, rows), s.state_columns, s.spacecraft, s.is_stochastic, s.kept)
end
