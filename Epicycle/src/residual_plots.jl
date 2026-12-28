# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# A fit's residuals on the EpicycleIO dashboard. AstroSolve names `plot_residuals` and calls it
# from an estimator given `plot_residuals = true`; the drawing is here, where the solver and the
# dashboard are both loaded. One panel per measurement type in the summary's readable units, a
# colour per link, the records left out as open grey markers with their reason on hover, and ±3σ
# dashed; a last panel puts every type's residual over its sigma side by side.
#
# Each panel's vertical range is set by the records the fit used, so their noise fills it: ±a
# tenth more than the 99th percentile of their size, whatever the sigmas say. A record beyond the
# range, an outlier left out or one the fit still uses, is drawn as a triangle on the edge it lies
# past, with its value on hover, so it is seen without flattening the rest. The residual-over-sigma
# panel keeps its ±3σ lines in view whatever the data.

using AstroSolve: ResidualTable, fit_residuals, reason_text, _od_display_unit, _od_num
using EpicycleIO: xyplot!, panel!, clear!

const _RESIDUALS_NORMALIZED = "Residual / σ"

_utc(t) = first(t.utc.isot, 23)
_middle(v) = sort(v)[cld(length(v), 2)]

# The half-height of a panel: a tenth more than the 99th percentile of the used residuals' size,
# or `fallback` when there are none to set it.
function _half_range(used, fallback)
    v = sort(abs.(filter(isfinite, used)))
    p99 = isempty(v) ? 0.0 : v[clamp(ceil(Int, 0.99 * length(v)), 1, length(v))]
    return p99 > 0 ? 1.1 * p99 : fallback
end

# The records whose sigma is within three times the type's median. A filter's first records carry
# the a priori's uncertainty in their innovation sigma, and their residuals with it; scaling the
# panel to them would flatten every record after. For a batch every record passes.
_settled(rows) = isempty(rows) ? rows : filter(r -> r.sigma <= 3 * _middle(rows.sigma), rows)

# Points, some of them beyond ±h: those within, and those beyond pinned to the edge they pass,
# with what each was for its hover text.
function _split_at(t, y, h, what)
    inside = findall(v -> abs(v) <= h, y)
    beyond = findall(v -> isfinite(v) && abs(v) > h, y)
    return (t[inside], y[inside]), (t[beyond], sign.(y[beyond]) .* h, y[beyond], what[beyond])
end

function _beyond!(panel, (t, y, value, what), unit)
    isempty(t) && return
    xyplot!(panel, t, y; name = "beyond the range", mode = "markers", marker_size = 8, marker_color = "#e8a33c",
            marker_symbol = [v > 0 ? "triangle-up" : "triangle-down" for v in value],
            hovertext = ["$(_od_num(v)) $unit, $w" for (v, w) in zip(value, what)])
end

function AstroSolve.plot_residuals(table::ResidualTable; heading = "")
    # A record with no residual, one a filter has not reached or could not compute, has nothing to draw.
    table = filter(r -> isfinite(r.residual), table)
    isempty(table) && return nothing
    suffix = isempty(heading) ? "" : ", " * heading
    for type in sort(unique(table.type))
        rows = filter(r -> r.type == type, table)
        scale, unit = _od_display_unit(_middle(rows.sigma), first(rows).unit)
        panel = "$type residuals"
        clear!(panel)
        used = filter(r -> r.used, rows)
        h = _half_range(_settled(used).residual .* scale, 4 * _middle(rows.sigma) * scale)
        far = (String[], Float64[], Float64[], String[])
        for link in sort(unique(rows.link))
            mine = filter(r -> r.link == link, used)
            isempty(mine) && continue
            (t, y), b = _split_at(_utc.(mine.epoch), mine.residual .* scale, h, fill("used, $link", length(mine)))
            xyplot!(panel, t, y; name = link, mode = "markers", marker_size = 5)
            far = map(vcat, far, b)
        end
        left = filter(r -> !r.used && isfinite(r.residual), rows)
        if !isempty(left)
            (t, y), b = _split_at(_utc.(left.epoch), left.residual .* scale, h,
                                  [reason_text(r.reason) * ", " * r.link for r in left])
            isempty(t) || xyplot!(panel, t, y; name = "left out", mode = "markers", marker_size = 6,
                                  marker_symbol = "circle-open", marker_color = "grey",
                                  hovertext = [reason_text(r.reason) * ", " * r.link for r in left if abs(r.residual * scale) <= h])
            far = map(vcat, far, b)
        end
        _beyond!(panel, far, unit)
        # ±3σ at each record, which follows a sigma that varies, as a Sun-angle weight's does.
        t = _utc.(rows.epoch)
        for (sign, name) in ((1, "±3σ"), (-1, ""))
            xyplot!(panel, t, sign .* 3 .* rows.sigma .* scale; name = name, mode = "lines", line_dash = "dash",
                    line_color = "grey", line_width = 1, showlegend = sign == 1)
        end
        panel!(panel; title_text = "$type residuals$suffix ($unit)", yaxis_title = unit, xaxis_title = "UTC",
               yaxis_range = [-1.05h, 1.05h])
    end
    clear!(_RESIDUALS_NORMALIZED)
    used = filter(r -> r.used, table)
    h = max(_half_range(used.ratio, 4.0), 3.5)          # this panel is read against ±3σ, so they stay in view
    far = (String[], Float64[], Float64[], String[])
    for type in sort(unique(table.type))
        mine = filter(r -> r.type == type, used)
        isempty(mine) && continue
        (t, y), b = _split_at(_utc.(mine.epoch), mine.ratio, h, ["$type, $(r.link)" for r in mine])
        xyplot!(_RESIDUALS_NORMALIZED, t, y; name = type, mode = "markers", marker_size = 4)
        far = map(vcat, far, b)
    end
    _beyond!(_RESIDUALS_NORMALIZED, far, "σ")
    for sign in (1, -1)
        t = _utc.(table.epoch[[1, end]])
        xyplot!(_RESIDUALS_NORMALIZED, t, [3sign, 3sign]; name = sign == 1 ? "±3σ" : "", mode = "lines", line_dash = "dash",
                line_color = "grey", line_width = 1, showlegend = sign == 1)
    end
    panel!(_RESIDUALS_NORMALIZED; title_text = "Residual / σ, every type$suffix", yaxis_title = "residual / σ", xaxis_title = "UTC",
           yaxis_range = [-1.05h, 1.05h])
    # A type first seen in a later solve, such as the range after a first stage without it, would
    # otherwise sit below the residual-over-sigma panel; the panels keep the dashboard's places they
    # already hold, in type order with that one last.
    ours = [EpicycleIO.get_panel(t) for t in [["$type residuals" for type in sort(unique(table.type))]; _RESIDUALS_NORMALIZED]]
    for (p, place) in zip(ours, sort([p.order for p in ours]))
        p.order = place
    end
    EpicycleIO.publish_manifest()
    EpicycleIO.flush_publishes()            # all of it on the page before the fit goes back to computing
    return nothing
end

AstroSolve.plot_residuals(fit::Union{BatchFit,SRIFFit,FilterFit}, T::Union{Nothing,Type} = nothing) =
    AstroSolve.plot_residuals(fit_residuals(fit, T); heading = "final")
