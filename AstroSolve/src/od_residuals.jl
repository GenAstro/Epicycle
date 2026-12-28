# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# A fit's residuals as a table to look at, filter, group, plot and save. A table is a vector of
# rows, each a named tuple, so it goes straight to CSV.write or a DataFrame; a column is read as
# `table.residual`.

using Printf: @sprintf

"""
    ResidualTable

The residual of every record of a fit, one row each, as [`fit_residuals`](@ref) returns it. Each row
is a named tuple:

- `record::Int`: the record's position in the records the fit was given.
- `epoch::AstroEpochs.Time`: the record's epoch.
- `type::String`: its measurement model's type, such as `"TwoWayDoppler"`.
- `link::String`: its path, such as `"DSS-14 → MGS → DSS-14"`.
- `observed`, `computed`, `residual::Float64`: observed, computed and observed minus computed, in
  `unit`. A Batch residual is at the last iteration's trajectory, a filter's after the record's
  update.
- `sigma::Float64`: the noise sigma the record was weighted with, and `ratio` the residual over it.
- `used::Bool`: whether the record was in the solution, and `reason` why not: `:none` when it was.
- `unit::String`: the unit of the record's values.

A table indexes, filters and iterates as a vector of rows, and a column reads as a property:
`table.residual`, `table.epoch`. `CSV.write(path, table)` and `DataFrame(table)` take it as it is.
"""
struct ResidualTable <: AbstractVector{NamedTuple}
    rows :: Vector{NamedTuple}
end

Base.size(t::ResidualTable) = size(getfield(t, :rows))
Base.getindex(t::ResidualTable, k::Integer) = getfield(t, :rows)[k]
Base.getindex(t::ResidualTable, k::AbstractVector) = ResidualTable(getfield(t, :rows)[k])
Base.filter(f, t::ResidualTable) = ResidualTable(filter(f, getfield(t, :rows)))
Base.getproperty(t::ResidualTable, name::Symbol) = [getproperty(r, name) for r in getfield(t, :rows)]
Base.propertynames(::ResidualTable) = (:record, :epoch, :type, :link, :observed, :computed, :residual, :sigma, :ratio,
                                       :used, :reason, :unit)

"""
    fit_residuals(fit) -> ResidualTable
    fit_residuals(fit, T) -> ResidualTable
    fit_residuals(fit, T; by, records = :used) -> ResidualSummary

The residual of every record of `fit`, or of the records of measurement type `T` (`TwoWayDoppler`,
`TwoWayRange`), as a [`ResidualTable`](@ref) in time order. With `by`, the residuals summarised
in groups instead: `:link`, `:type`, `:day`, `:hour` or `:pass`, a pass being one link's records with
no gap over an hour, whose standard deviation does not depend on any bias held over the pass. Each group gives its records, how many
were used, and the RMS, mean and standard deviation of the used residuals in readable units, and
their weighted RMS. `records = :left_out` summarises the residuals of the records the fit left
out instead, those it could compute, which is how tracking an editor withheld is judged against the
solution made without it; `records = :all` summarises every computed residual.

# Example
```julia
fit_residuals(fit, TwoWayDoppler; by = :link)         # one row per link
fit_residuals(fit, TwoWayRange; by = :link, records = :left_out)   # the range an editor withheld
doppler = fit_residuals(fit, TwoWayDoppler)
filter(r -> !r.used, doppler)                     # the Doppler left out, and why
CSV.write("doppler.csv", doppler)
```
"""
function fit_residuals(fit::Union{BatchFit,SRIFFit,FilterFit}, T::Union{Nothing,Type} = nothing; by = nothing, records::Symbol = :used)
    records in (:used, :left_out, :all) || throw(ArgumentError(
        "fit_residuals: `records` is :used, :left_out or :all; got :$records"))
    k = T === nothing ? collect(eachindex(fit.records)) : findall(m -> m isa T, fit.models)
    T === nothing || !isempty(k) || throw(ArgumentError(
        "fit_residuals: the fit has no $(nameof(T)) records; its types are " *
        join(unique(string(nameof(typeof(m))) for m in fit.models), ", ")))
    sort!(k; by = i -> _od_order(_epoch(fit.records[i])))
    table = ResidualTable(NamedTuple[_od_residual_row(fit, i) for i in k])
    by === nothing && return table
    return _od_group(table, by; of = T === nothing ? "" : string(nameof(T)), records)
end

function _od_residual_row(fit, i)
    r = fit.records[i]
    o = _value(r)
    res = fit.residuals[i]
    σ = fit.record_sigma[i]
    return (record = i, epoch = _epoch(r), type = string(nameof(typeof(fit.models[i]))), link = _od_path_text(fit.models[i].path.names),
            observed = o, computed = o - res, residual = res, sigma = σ, ratio = res / σ,
            used = fit.used[i], reason = fit.reason[i], unit = units(r))
end

"""
    ResidualSummary

Residuals summarised in groups, as `fit_residuals(fit, T; by)` returns them: a vector of rows, each a
named tuple with the `group`, its `records`, how many were `used`, and the `rms`, `mean` and
`std` of the used residuals in `unit`, and their weighted RMS `wrms`. A group of several types
has no single unit, so it gives only the weighted RMS.
"""
struct ResidualSummary <: AbstractVector{NamedTuple}
    of   :: String              # the measurement type summarised, or "" for every type
    by   :: Symbol
    records :: Symbol           # :used, :left_out or :all: the records the statistics are of
    rows :: Vector{NamedTuple}
    heading :: Vector{String}   # the lines above an ephemeris's rows, which show no weighted RMS
    notes   :: Vector{String}   # the lines below them
end
Base.size(s::ResidualSummary) = size(s.rows)
Base.getindex(s::ResidualSummary, k::Integer) = s.rows[k]

# Which pass a row is in, by its type, link and epoch: its link's records with no gap over an hour,
# named by the link and the time the pass starts.
function _od_pass_key(rows)
    names = Dict{Tuple{String,String,Float64},String}()
    last = Dict{Tuple{String,String},Tuple{Float64,String}}()
    for r in sort(rows; by = x -> _od_order(x.epoch))
        t, id = _od_order(r.epoch), (r.type, r.link)
        seen = get(last, id, nothing)
        name = seen !== nothing && t - seen[1] <= 1 / 24 ? seen[2] : string(r.type, " ", r.link, ", ", first(r.epoch.utc.isot, 16))
        last[id] = (t, name)
        names[(r.type, r.link, t)] = name
    end
    return r -> names[(r.type, r.link, _od_order(r.epoch))]
end

function _od_group(table::ResidualTable, by::Symbol; of = "", records::Symbol = :used, heading = String[], notes = String[])
    rows = getfield(table, :rows)
    key = by === :link ? (r -> r.link) : by === :type ? (r -> r.type) :
          by === :day  ? (r -> first(r.epoch.utc.isot, 10)) : by === :hour ? (r -> first(r.epoch.utc.isot, 13) * ":00") :
          by === :pass ? _od_pass_key(rows) :
          throw(ArgumentError("residuals: `by` is :link, :type, :day, :hour or :pass; got :$by"))
    groups = unique(key.(rows))
    by === :link && sort!(groups)
    by === :type && (groups = _od_type_order(groups))
    out = NamedTuple[]
    for g in groups
        members = filter(r -> key(r) == g, rows)
        u = records === :used ? filter(r -> r.used, members) :
            filter(r -> isfinite(r.residual) && (records === :all || !r.used), members)
        one_unit = length(unique(r.unit for r in members)) == 1
        res = [r.residual for r in u]
        n = length(res)
        mean = n == 0 ? NaN : sum(res) / n
        push!(out, (group = g, records = length(members), used = n,
                    rms = one_unit && n > 0 ? sqrt(sum(abs2, res) / n) : NaN,
                    mean = one_unit ? mean : NaN,
                    std = one_unit && n > 1 ? sqrt(sum(abs2, res .- mean) / (n - 1)) : NaN,
                    wrms = n == 0 ? NaN : sqrt(sum(r -> abs2(r.ratio), u) / n),
                    unit = one_unit ? first(members).unit : ""))
    end
    return ResidualSummary(of, by, records, out, heading, filter(!isempty, notes))
end

function Base.show(io::IO, ::MIME"text/plain", s::ResidualSummary)
    along = !isempty(s.heading)
    if along
        foreach(line -> println(io, line), s.heading)
        println(io)
    else
        println(io, isempty(s.of) ? "" : s.of * " ", "residuals", s.records === :left_out ? " of the records left out" :
                s.records === :all ? " of every record" : "", " by ", s.by)
    end
    rows = [begin
                scale, unit = _od_display_unit(isfinite(r.rms) ? r.rms : NaN, r.unit)
                show_unit = isempty(r.unit) ? "" : " " * unit
                [r.group, _od_count(r.records), _od_count(r.used),
                 isfinite(r.rms) ? _od_num(r.rms * scale) * show_unit : "", isfinite(r.mean) ? _od_mean(r.mean * scale, r.rms * scale) * show_unit : "",
                 isfinite(r.std) ? _od_num(r.std * scale) * show_unit : "", _od_num(r.wrms)][1:(along ? 6 : 7)]
            end for r in s.rows]
    _od_table(io, [string(s.by), "records", s.records === :used ? "used" : s.records === :left_out ? "left out" : "computed",
                   "RMS", "mean", "std dev", "weighted RMS"][1:(along ? 6 : 7)], rows)
    isempty(s.notes) || println(io)
    foreach(line -> println(io, "  ", line), s.notes)
end
Base.show(io::IO, s::ResidualSummary) = print(io, "ResidualSummary(by = :", s.by, ", ", length(s.rows), " groups)")

# The REPL shows the first and last rows; every row is in the table.
function Base.show(io::IO, ::MIME"text/plain", t::ResidualTable)
    rows = getfield(t, :rows)
    n = length(rows)
    println(io, _od_count(n), " residuals, ", _od_count(count(r -> r.used, rows)), " used",
            n == 0 ? "" : ", " * join(unique(r.type for r in rows), ", "))
    n == 0 && return
    shown = n <= 12 ? collect(1:n) : [1:6; n - 5:n]
    # Each residual in the readable unit of its sigma, as the fit's summary shows it; the table's
    # values stay in the record's own unit.
    shown_residual(r) = ((scale, unit) = _od_display_unit(r.sigma, r.unit); _od_signed(r.residual * scale) * " " * unit)
    cells = [[string(r.record), first(r.epoch.utc.isot, 19), r.type, r.link, shown_residual(r),
              _od_signed(r.ratio), r.used ? "" : reason_text(r.reason)] for r in rows[shown]]
    n > 12 && insert!(cells, 7, ["⋮", "", "", "", "", "", ""])
    _od_table(io, ["record", "epoch (UTC)", "type", "link", "residual", "residual/σ", "left out"], cells)
end
Base.show(io::IO, t::ResidualTable) = print(io, "ResidualTable(", length(t), " rows)")
# `println(fit_residuals(fit))` in a script prints the table or summary as the REPL shows it; the
# short forms are for one inside another value.
Base.print(io::IO, t::ResidualTable) = show(io, MIME"text/plain"(), t)
Base.print(io::IO, s::ResidualSummary) = show(io, MIME"text/plain"(), s)

# The residual table of an iteration in progress: `now` holds its records, models, residuals,
# sigmas, used flags and reasons, as a fit does.
_od_residual_table(now) = ResidualTable(NamedTuple[_od_residual_row(now, i)
                                                   for i in sortperm([_od_order(_epoch(r)) for r in now.records])])

"""
    plot_residuals(fit, T = nothing)
    plot_residuals(table::ResidualTable; heading = "")

Draw a fit's residuals on the EpicycleIO dashboard: a panel for each measurement type, or for type
`T` alone, in the units of the fit's summary against UTC, a colour for each link, the records left
out as open grey markers with their reason on hover, and ±3σ dashed; a last panel puts the
residual over its sigma of every type side by side. An estimator given `plot_residuals = true`
draws them as it runs, redrawing each iteration.

The dashboard is EpicycleIO's, which `using Epicycle` loads; AstroSolve alone names the function.

# Example
```julia
fit = solve!(problem, records; method = Batch(plot_residuals = true))
plot_residuals(fit, TwoWayDoppler)
```
"""
function plot_residuals(args...; kwargs...)
    throw(ArgumentError("plot_residuals draws on the EpicycleIO dashboard, which `using Epicycle` loads; " *
                        "AstroSolve alone cannot draw"))
end

# Whether residuals can be drawn, so a solve asked to plot can say so before it starts.
_od_can_plot() = length(methods(plot_residuals)) > 1      # a method beyond the one above
