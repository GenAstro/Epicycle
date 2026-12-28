# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Measurement editing: which records a solve may use. Three things decide it, in this order. A record
# its model cannot compute on the current trajectory is excluded (below the elevation mask, say),
# and no rule can bring it back. A record the editor's rules reject is left out of the solve but
# still gets its residual, so withheld tracking can be judged against the solution made without
# it. The rest are tested statistically, by the estimator's own test: Batch's sigma edit
# (`SigmaEdit`, GTDS as GMAT implements it) or the EKF's innovation gate.
#
# The rules are GMAT's data filters. A record is selected if it matches any Accept rule, or every
# record when there is none; then a record that matches any Reject rule is rejected, whatever it
# was accepted by. Within a rule the criteria narrow: a rule naming TwoWayDoppler and DSS-55 matches the
# Doppler of links through DSS-55. The editor belongs to the method, so each solve of one problem can
# use its own: MESSENGER's first solve rejects the range, the second takes it.

"""
    AbstractSelection

A rule that selects tracking records for a solve. [`Accept`](@ref) and [`Reject`](@ref) are the
two the editor knows. A package adds a criterion by subtyping this and adding
[`selects`](@ref)`(rule, record, model)`, and a rejecting rule also adds [`rejection`](@ref).
"""
abstract type AbstractSelection end

"""
    selects(rule::AbstractSelection, record, model) -> Bool

Whether `rule` matches `record`, whose measurement model is `model`.
"""
function selects end

"""
    rejection(rule::AbstractSelection) -> Union{Nothing,Symbol}

The reason a record `rule` matches is left out, or `nothing` for a rule that accepts.
"""
rejection(::AbstractSelection) = nothing

# What a rule matches: kinds of measurement (any of them), participants (all of them on the path,
# by name or as the object), strands (the path is one of them), time windows (any of them), and
# records named one by one.
struct _Criteria
    kinds        :: Vector{Type}
    participants :: Vector{Any}
    strands      :: Vector{Vector{Any}}
    windows      :: Vector{Tuple{Float64,Float64}}      # _od_order of each window's start and stop
    records      :: Vector{Tuple{DataType,Float64,Vector{String}}}
end

function _criteria(rule_name, criteria, during, records)
    kinds = Type[]; participants = Any[]; strands = Vector{Any}[]
    for c in criteria
        if c isa Type && c <: AbstractMeasurement
            push!(kinds, c)
        elseif c isa Union{AbstractString,Spacecraft,GroundStation}
            push!(participants, c)
        elseif c isa AbstractVector
            _od_check_strands(rule_name, (c,))
            push!(strands, collect(Any, c))
        else
            throw(ArgumentError("$rule_name: a criterion is a kind of measurement, such as TwoWayDoppler, or a station or " *
                                "spacecraft, by name or as itself, or a strand, the whole signal path as a vector; got $(repr(c))"))
        end
    end
    windows = Tuple{Float64,Float64}[]
    if during !== nothing
        for w in (during isa Tuple ? [during] : during)
            from, to = _od_order(w[1]), _od_order(w[2])
            to >= from || throw(ArgumentError("$rule_name: during = (start, stop) needs stop after start; got $(w[1].isot) to $(w[2].isot)"))
            push!(windows, (from, to))
        end
    end
    named = records === nothing ? Tuple{DataType,Float64,Vector{String}}[] :
            [(typeof(r), _od_order(_epoch(r)), String.(_participants(r))) for r in records]
    isempty(kinds) && isempty(participants) && isempty(strands) && isempty(windows) && isempty(named) && throw(ArgumentError(
        "$rule_name: give what it matches: kinds of measurement, stations or spacecraft, strands, `during` or `records`"))
    return _Criteria(kinds, participants, strands, windows, named)
end

function _matches(c::_Criteria, record, model)
    isempty(c.kinds) || any(T -> model isa T, c.kinds) || return false
    all(p -> _on_path(model, p), c.participants) || return false
    isempty(c.strands) || any(s -> _on_strand(model, s), c.strands) || return false
    t = _od_order(_epoch(record))
    isempty(c.windows) || any(w -> w[1] <= t <= w[2], c.windows) || return false
    isempty(c.records) || any(n -> n[1] === typeof(record) && abs(n[2] - t) * 86400 < 1e-6 &&
                                   n[3] == String.(_participants(record)), c.records) || return false
    return true
end

"""
    Accept(criteria...; during = nothing, records = nothing)

Select the records that match: when a solve's editor has Accept rules, a record matching none of
them is left out, its reason `:not_accepted`. The criteria are kinds of measurement, of which a
record must be one; stations or spacecraft, by name or as the object, all of which must be on
its signal path; and strands, each a whole signal path in order as a vector, of which its path must
be one. `during` is a window `(start, stop)` or a vector of them, and `records` a list of
records chosen one by one.

# Example
```julia
Editor(Accept(TwoWayDoppler))                              # the Doppler only
```
"""
struct Accept <: AbstractSelection
    criteria :: _Criteria
    Accept(c::_Criteria) = new(c)
end
Accept(criteria...; during = nothing, records = nothing) = Accept(_criteria("Accept", criteria, during, records))
selects(rule::Accept, record, model) = _matches(rule.criteria, record, model)

"""
    Reject(criteria...; during = nothing, records = nothing, reason = "rejected")

Leave out the records that match, whatever an [`Accept`](@ref) rule selected, with `reason`, which
the fit's summary, report and residual tables give. The criteria are as `Accept` takes them. A
rejected record still gets a residual on each iteration's trajectory, so withheld tracking can be
judged against the solution made without it.

# Example
```julia
Reject(TwoWayRange; reason = "range held out for comparison")
Reject(TwoWayDoppler, "DSS-55"; during = (epoch + 30, epoch + 35), reason = "DSS-55 frequency reference")
Reject(TwoWayDoppler, [dss25, sat, dss25]; reason = "DSS-25 transmitter fault")
Reject(records = suspect; reason = "manual")
```
"""
struct Reject <: AbstractSelection
    criteria :: _Criteria
    reason   :: Symbol
    Reject(c::_Criteria, reason::Symbol) = new(c, reason)
end
function Reject(criteria...; during = nothing, records = nothing, reason::AbstractString = "rejected")
    isempty(strip(reason)) && throw(ArgumentError("Reject: reason says why the records are left out; got an empty string"))
    return Reject(_criteria("Reject", criteria, during, records), Symbol(reason))
end
selects(rule::Reject, record, model) = _matches(rule.criteria, record, model)
rejection(rule::Reject) = rule.reason

"""
    Editor(rules...; statistical = nothing)

What a solve may use of its records: the [`Accept`](@ref) and [`Reject`](@ref) rules, and the
estimator's statistical test, given to the method as its `editing`:
`Batch(editing = Editor(Reject(TwoWayRange; reason = "range held out for comparison"); statistical = SigmaEdit(initial = 5000.0)))`.

For [`Batch`](@ref) and [`SRIF`](@ref) `statistical` is a [`SigmaEdit`](@ref) or a number of sigmas;
for [`EKF`](@ref) it is a number of innovation sigmas. Without rules, `editing = SigmaEdit(...)` or
`editing = k` is the same as an editor with only the statistical test.

A record is used when its model can compute it, the rules select it, and the statistical test
passes it. The fit's `reason` says which of these left a record out: the model's reason, such as
`:elevation`; the rule's `reason`, or `:not_accepted`; or the statistical test's. The editor holds
no state between solves: each solve starts its statistical test afresh, so solves of one problem
with different editors are independent.
"""
struct Editor
    rules       :: Vector{AbstractSelection}
    statistical :: Any
end
Editor(rules::AbstractSelection...; statistical = nothing) = Editor(collect(AbstractSelection, rules), statistical)

function Base.show(io::IO, e::Editor)
    print(io, "Editor(", length(e.rules), length(e.rules) == 1 ? " rule" : " rules",
          e.statistical === nothing ? "" : "; statistical = $(e.statistical)", ")")
end

# The statistical test of a method's `editing`, and its rules.
_od_statistical(editing::Editor) = editing.statistical
_od_statistical(editing) = editing
_od_rules(editing::Editor) = editing.rules
_od_rules(editing) = AbstractSelection[]

"""
    selection(rules, record, model) -> Symbol

What the rules make of one record: `:none` when it is selected, `:not_accepted` when there are
Accept rules and it matches none, or the reason of the first Reject rule it matches.
"""
function selection(rules, record, model)
    accepts = filter(r -> rejection(r) === nothing, rules)
    isempty(accepts) || any(r -> selects(r, record, model), accepts) || return :not_accepted
    for r in rules
        why = rejection(r)
        why === nothing || !selects(r, record, model) || return why
    end
    return :none
end

# Each record's selection, `:none` for those the rules select.
_od_selection(rules, records, models) =
    isempty(rules) ? fill(:none, length(records)) : [selection(rules, r, m) for (r, m) in zip(records, models)]

# Batch's and SRIF's sigma edit from an editor.
_editing(e::Editor) = _editing(e.statistical)
