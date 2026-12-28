# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Batch least squares on a TrajectoryData: any number of spacecraft, events, and any varied
# quantity with a tag. Gauss-Newton on the normal equations with the GTDS sigma edit and
# convergence tests as GMAT implements them.

using Printf: @sprintf

"""
    SigmaEdit(; initial = 3000.0, multiplier = 3.0, additive = 0.0, predicted = true, freeze_after = 0,
                inner_loop = false, inner_multiplier = 3.0, inner_iters = 15)

Outlier editing for [`Batch`](@ref), as GTDS defines it and GMAT implements it, with GMAT's
defaults. A record is left out of an iteration when its residual over its sigma exceeds a level:
`initial` on the first iteration, and `multiplier` × RMS + `additive` afterwards, where RMS is the
previous iteration's weighted RMS, or with `predicted` the RMS that iteration predicted for this
one. Every record is tested again each iteration, so one left out comes back when it falls under
the level, until the accepted set is frozen: after iteration `freeze_after` the set that iteration
ended with is kept, and `0` never freezes.

With `inner_loop`, after each unfrozen iteration's solution the records it accepted are tested
again with their residuals corrected by that solution, against `inner_multiplier` × the predicted
RMS, whatever `predicted` says for the outer loop; a record over the level is dropped, the normal
equations are solved again, and the test repeats until the same records are dropped twice in a row
or `inner_iters` passes have run. The inner loop's solution replaces the outer loop's; the
covariance stays the outer loop's.

A number `k` as the `editing` keyword of `Batch` means `SigmaEdit(multiplier = k)`, and `Inf` edits
nothing, as `nothing` does. `initial`, `multiplier` and `inner_multiplier` must be greater than 0,
`inner_iters` at least 1, and `freeze_after` 0 or more, as GMAT requires of its equivalents.

# Example
```julia
Batch(editing = SigmaEdit(multiplier = 3.5, freeze_after = 4))
Batch(editing = 3.0)
```
"""
struct SigmaEdit
    initial::Float64
    multiplier::Float64
    additive::Float64
    predicted::Bool
    freeze_after::Int
    inner_loop::Bool
    inner_multiplier::Float64
    inner_iters::Int
    # GMAT's allowed values: the levels and multipliers positive, the additive constant any real
    # number, the iteration counts positive (`freeze_after = 0` is ours for never).
    function SigmaEdit(initial, multiplier, additive, predicted, freeze_after, inner_loop, inner_multiplier, inner_iters)
        for (name, value) in (("initial", initial), ("multiplier", multiplier), ("inner_multiplier", inner_multiplier))
            value > 0 || throw(ArgumentError("SigmaEdit: $name must be greater than 0; got $value"))
        end
        isfinite(additive) || throw(ArgumentError("SigmaEdit: additive must be a finite number; got $additive"))
        freeze_after >= 0 || throw(ArgumentError(
            "SigmaEdit: freeze_after must be 0, for never, or the iteration after which the edits are kept; got $freeze_after"))
        inner_iters >= 1 || throw(ArgumentError("SigmaEdit: inner_iters must be at least 1; got $inner_iters"))
        return new(initial, multiplier, additive, predicted, freeze_after, inner_loop, inner_multiplier, inner_iters)
    end
end
SigmaEdit(; initial = 3000.0, multiplier = 3.0, additive = 0.0, predicted = true, freeze_after = 0,
            inner_loop = false, inner_multiplier = 3.0, inner_iters = 15) =
    SigmaEdit(initial, multiplier, additive, predicted, freeze_after, inner_loop, inner_multiplier, inner_iters)
_editing(::Nothing) = nothing
_editing(e::SigmaEdit) = e
_editing(k::Real) = isinf(k) && k > 0 ? nothing : SigmaEdit(multiplier = k)
_editing(other) = throw(ArgumentError(
    "solve!: Batch's editing must be an Editor, a SigmaEdit, a number of sigmas for SigmaEdit(multiplier = k), or nothing; got $(repr(other))"))

"""
    BatchFit

What a `Batch` solve returns.

# Fields
- `estimate::Vector{Float64}`: the estimate at the epoch, in the order of the problem's
  `solve_for`; `labels` names each element.
- `covariance::Matrix{Float64}`: its covariance, from the last iteration's normal matrix.
- `sigma::Vector{Float64}`: the formal standard deviations, `sqrt.(diag(covariance))`.
- `correlation::Matrix{Float64}`: the correlation matrix.
- `labels::Vector{String}`: a name for each element of the estimate.
- `residuals::Vector{Float64}`: observed minus computed for every record, at the last iteration's
  reference trajectory; `NaN` for a record excluded on that trajectory.
- `used::Vector{Bool}`: whether each record was in the last iteration's solution.
- `reason::Vector{Symbol}`: why a record was left out: `:none`, `:initial`, `:sigma` or `:inner`
  from the sigma edit; the `reason` of the [`Reject`](@ref) rule that left it out, or
  `:not_accepted`; or `:elevation` and any reason the measurement model gives (see
  [`excluded`](@ref)) for a record excluded on the last iteration's trajectory.
- `iterations::Int`: iterations run.
- `converged::Bool`: whether a tolerance was met.
- `status::Symbol`: `:absolute_tolerance`, `:relative_tolerance`, `:both_tolerances`,
  `:max_divergences`, `:max_iterations`, `:lanes_floating` when the iterations ran out before
  an ambiguous measurement's lanes locked (see [`ambiguity`](@ref)), or `:diverged` when a
  correction made the trajectory one the models could not be evaluated on, in which case the fit
  is the last iteration's.
- `wrms::Float64`: the last iteration's weighted residual RMS, in units of each record's sigma.
- `history::Vector{NamedTuple}`: each iteration's `rms`, `predicted` RMS, largest correction
  `ratio` in sigmas, `edited` count, `trend`, inner loop summary, and `lanes`: `:floating` or
  `:locked` for an iteration whose lanes were still taken afresh, `:held` after, `:none` with no
  ambiguous measurement. Only iterations on held lanes are judged for convergence.
- `message::String`: why the fit stopped short when its status is `:diverged`, naming the
  observation that could not be computed and the error; empty otherwise.
- `notes::Vector{String}`: what the fit settled once and held, such as each ambiguous
  measurement's lanes (see [`ambiguity`](@ref)).
- `epoch::AstroEpochs.Time`: the epoch of the estimate.
- `apriori::Vector{Float64}`: the a priori estimate, what the objects held when the solve began.
- `apriori_sigma::Vector{Float64}`: its standard deviations, `NaN` for an element with no prior.
- `records::Vector{AbstractObservation}`: the records the fit was given, in their order.
- `models::Vector{AbstractMeasurement}`: the measurement model of each record.
- `record_sigma::Vector{Float64}`: the noise sigma each record was weighted with, in its units.
- `units::Vector{String}`: the unit of each element of the estimate, as `labels` names them: km and
  km/s for a state, a measurement's own unit for its bias, "" for a quantity that has none.
- `observability::Observability`: what the used records determine apart from the a priori: each
  parameter's sigma from the records alone, the directions they carry no information on, and those
  on which they carry less than the a priori.

`println(fit)` gives the summary: the span, the records used and left out by measurement type with
their RMS and mean, why records were left out, the estimate against its a priori, and the
unobservable and weakly observable solve-fors.
"""
struct BatchFit
    estimate    :: Vector{Float64}
    covariance  :: Matrix{Float64}
    sigma       :: Vector{Float64}
    correlation :: Matrix{Float64}
    labels      :: Vector{String}
    residuals   :: Vector{Float64}
    used        :: Vector{Bool}
    reason      :: Vector{Symbol}
    iterations  :: Int
    converged   :: Bool
    status      :: Symbol
    wrms        :: Float64
    history     :: Vector{NamedTuple}
    message     :: String
    notes       :: Vector{String}
    epoch       :: AstroEpochs.Time
    apriori     :: Vector{Float64}
    apriori_sigma :: Vector{Float64}
    records     :: Vector{AbstractObservation}
    models      :: Vector{AbstractMeasurement}
    record_sigma :: Vector{Float64}
    units       :: Vector{String}
    observability :: Observability
end

# How a Batch or SRIF solve ended, in words, for the summary's first line.
function _od_batch_title(name, fit)
    n = fit.iterations == 1 ? "1 iteration" : "$(fit.iterations) iterations"
    how = fit.converged ? "converged in $n ($(replace(string(fit.status), '_' => ' ')))" :
          fit.status === :diverged ? "stopped after $n: diverged" :
          "not converged after $n ($(replace(string(fit.status), '_' => ' ')))"
    return "$name fit: $how, weighted RMS $(@sprintf("%.4g", fit.wrms))"
end

Base.show(io::IO, fit::BatchFit) = _od_summary(io, fit, _od_batch_title("Batch", fit))

# The varied vector, read from and written to the objects the `Vary` declarations name.
_od_getx(svs) = reduce(vcat, [vec(collect(Float64, current_value(sv))) for sv in svs]; init = Float64[])
function _od_setx!(svs, x)
    k = 0
    for sv in svs
        n = length_of(sv)
        assign!(sv, n == 1 ? x[k + 1] : x[k + 1:k + n])
        k += n
    end
    return nothing
end

# The a priori information matrix: each variable's covariance inverted into its block, zero
# where none was given.
function _od_information(svs, n)
    W0 = zeros(n, n)
    any_prior = false
    k = 0
    for sv in svs
        r = k + 1:k + length_of(sv)
        k = last(r)
        b = _od_block(sv, length(r))
        b === nothing && continue
        any_prior = true
        W0[r, r] = inv(b)
    end
    return W0, any_prior
end

# The estimated parameters an estimate puts furthest from their a priori, in a priori sigmas, for a
# fit that could not go on from it: these are what the last correction moved too far.
function _od_far_from_apriori(labels, x, x_ap, σ_ap; most = 3)
    z = abs.(x .- x_ap) ./ σ_ap
    far = filter(k -> isfinite(z[k]), sortperm(z; rev = true))
    isempty(far) && return ""
    return "The estimate it was integrated from has " *
           join(("$(labels[k]) $(@sprintf("%.3g", z[k])) σ" for k in far[1:min(most, end)]), ", ") * " from the a priori"
end

# The normal equations over the selected records: Λ = W0 + Σ Hᵀ H / σ², N = W0 (x_ap − x) + Σ Hᵀ r / σ²
# (GTDS 8-57).
function _od_normal(W0, x_ap, x, rows, res, σ, sel)
    Λ = copy(W0); N = W0 * (x_ap - x)
    for k in findall(sel)
        H = rows[k:k, :]; w = 1 / σ[k]^2
        Λ .+= w .* (H' * H); N .+= w .* (H' .* res[k])
    end
    return Λ, N
end

# The normal equations solved with their columns scaled to unit diagonal, by Cholesky. The varied
# quantities span km, km/s and coefficients, so the unscaled matrix is far worse conditioned than
# the problem, and its solve loses the small corrections near convergence.
#
# A parameter no used record and no prior informs, such as the bias of a station whose records were
# all edited, leaves a row and column of zeros. As GMAT does, it is taken out before the solve and
# put back with a zero correction and zero covariance, and its index is returned so the caller can
# report it; it may be observable again on a later iteration.
function _od_solve_scaled(Λ, N)
    keep = [any(x -> abs(x) > 1e-50, view(Λ, :, k)) for k in axes(Λ, 2)]
    any(keep) || throw(ArgumentError(
        "solve!: no estimated parameter is informed by a used record or a prior; loosen the editing or give the variables a covariance"))
    removed = findall(!, keep)
    Λk = Λ[keep, keep]
    d = 1 ./ sqrt.(diag(Λk))
    # Not positive definite means the linearization no longer describes the data, which is what a
    # Gauss-Newton step from far off produces; GMAT stops here too.
    C = cholesky(Symmetric(d .* Λk .* d'); check = false)
    issuccess(C) || throw(ArgumentError(
        "solve!: the normal matrix is not positive definite, so no correction can be solved for; the " *
        "estimate is too far from the data for the linearization to hold, or the data do not determine " *
        "the parameters. Start from a better a priori, or give the parameters an a priori covariance"))
    δ = zeros(length(N)); P = zeros(size(Λ))
    δ[keep] = d .* (C \ (d .* N[keep]))
    P[keep, keep] = d .* inv(C) .* d'
    return δ, P, removed
end

# An iteration's correction, its covariance and the columns nothing informs: from the normal
# equations for Batch, from the square root information filter and smoother for SRIF.
_od_correction(::Nothing, W0, x_ap, x, rows, res, σ, used, td, order, times) =
    _od_solve_scaled(_od_normal(W0, x_ap, x, rows, res, σ, used)...)

_od_order(t::AstroEpochs.Time) = (t.tt.jd1 - 2451545.0) + t.tt.jd2

"""
    _od_batch!(problem, records, method::Batch) -> BatchFit

Gauss-Newton on the normal equations. The a priori estimate is what the problem's objects hold
when it is called, and each `Vary`'s covariance its uncertainty. Each iteration writes the estimate
back to the objects, integrates a new TrajectoryData over the data span, and accumulates every
record's row. Convergence as GTDS defines it and GMAT implements it: the weighted RMS pools the
residuals over their sigma and, with a prior, the a priori misfit as one more record (GTDS 8-185);
the predicted RMS is the same with the residuals corrected by H δ. An iteration converges when its
RMS is at or below `abs_tol` or |RMSP − RMSB| / RMSB ≤ `rel_tol` against the best RMS so far;
otherwise an RMS above the previous iteration's counts a divergence, and `max_divergences` in a
row stop the fit. With `reset_best` a diverging iteration's RMS becomes the best for the next test.
Exclusion is evaluated on each iteration's trajectory. Fewer used records than estimated
parameters after editing is an error, with a prior or without one, as in GMAT. A parameter no used
record or prior informs is left out of that iteration's correction, with a warning.
"""
function _od_batch!(problem::ODProblem, records::AbstractVector{<:AbstractObservation}, method; warnings = String[])
    isempty(records) && throw(ArgumentError("solve!: at least one observation is required; got none"))
    method.plot_residuals && !_od_can_plot() && plot_residuals()          # says what to load, before any work
    svs = [sv for sv in _od_solve_for(problem) if !(sv.role isa Fixed)]
    isempty(svs) && throw(ArgumentError("solve!: every variable is Fixed, so there is nothing to estimate"))
    layout = TrajectoryLayout(problem)
    labels = _od_labels(problem, layout)
    meas = _od_measurements_of(problem, records)
    σ = [sqrt(variance(m.noise)) for m in meas]
    k = findfirst(<=(0), σ)
    k === nothing || _od_no_sigma(meas[k], records[k])

    # The layout's columns, then a column for each later pass of a PerPass bias.
    x_ap = _od_getx(svs)
    n_layout = length(x_ap)
    kept = _od_kept_columns(svs, layout)
    pass_biases = _od_pass_biases(svs, records, meas, n_layout)
    W0, any_prior = _od_information(svs, n_layout)
    x_ap, W0 = _od_pass_prior(x_ap, W0, pass_biases)
    _od_pass_labels!(labels, pass_biases)
    units = _od_pass_units!(_od_units(problem, layout, records, meas), pass_biases)
    x = copy(x_ap)
    n, m = length(x), length(records)
    srif = method isa SRIF ? _srif_with_passes(_SrifModel(problem, svs, layout, n), W0, pass_biases) : nothing
    srif === nothing && any(sv -> sv.process_noise isa GaussMarkov, svs) && throw(ArgumentError(
        "solve!: GaussMarkov process noise correlates the intervals of a stochastic quantity, which SRIF estimates; " *
        "Batch would hold them independent. Use method = SRIF(), or drop the process noise"))
    n_ap = (srif === nothing ? any_prior : _srif_has_prior(srif)) ? 1 : 0
    apriori(y) = srif !== nothing ? _srif_misfit(srif, x_ap, y) : any_prior ? dot(y - x_ap, W0 * (y - x_ap)) : 0.0
    # Every parameter needs a record, except the intervals of a stochastic quantity, which its
    # process noise ties to the others.
    n_required = srif === nothing ? n : count(!, srif.is_stochastic)
    times = [_od_order(_epoch(r)) for r in records]
    order = sortperm(times)
    wrms(sel, r, y) = sqrt((sum(abs2, (r ./ σ)[sel]) + apriori(y)) / (count(sel) + n_ap))

    edit = _editing(method.editing)
    frozen(it) = edit !== nothing && edit.freeze_after > 0 && it > edit.freeze_after
    t0 = first(layout.spacecraft).time
    # The data span, as far before the first record and after the last as their rows read, and
    # reaching before the epoch when that does: that part is integrated backward. It is taken
    # each iteration, since a time bias being estimated moves where the rows read.
    function span()
        lo, hi = _od_span(problem, meas, records, layout)
        return (_od_order(lo) < _od_order(t0) ? lo : t0), (_od_order(hi) > _od_order(t0) ? hi : t0)
    end

    method.print_status && _od_opening(stdout, method isa SRIF ? "SRIF" : "Batch", meas, n, t0)
    history = NamedTuple[]
    report = nothing
    local res, rows, δ, P_fit
    used = trues(m)
    out = falses(m)                      # excluded on the current iteration's trajectory
    why = fill(:none, m)                 # the exclusion's reason, or :none
    edited = falses(m)                   # left out by the sigma editing, outer or inner loop
    edit_reason = fill(:none, m)         # :initial, :sigma or :inner, or :none
    # The editor's rules: a record they leave out is in no solution and no sigma edit, and still
    # gets its residual each iteration. Rules read only the records and models, so once per solve.
    chosen = _od_selection(_od_rules(method.editing), records, meas)
    rejected = chosen .!== :none
    rms = predicted = best = NaN
    divergences = 0
    status = :max_iterations
    message = ""                         # why the fit stopped short, when it did
    moduli = [ambiguity(_od_signal(problem, meas[k]), meas[k], r) for (k, r) in enumerate(records)]
    lanes = _Lanes(locked = all(iszero, moduli))   # floating until a correction is small against the moduli
    scored = 0                           # iterations on held lanes, the ones judged for convergence
    iters = 0
    for it in 1:method.iterations
        iters = it
        t_iteration = time()
        _od_setx!(svs, x)
        td = try
            TrajectoryData(layout, span(); initial_time = t0)
        catch err
            it == 1 && throw(ArgumentError("solve!: the a priori trajectory cannot be integrated: " * sprint(showerror, err)))
            # The last correction made an orbit that cannot be flown, one that falls into the
            # atmosphere, say: the fit ends on the iteration before it, saying what went wrong.
            failure = "the trajectory could not be integrated: " * sprint(showerror, err) * ". " *
                      _od_far_from_apriori(labels, x, x_ap, _od_apriori_sigma(W0))
            method.print_status && println("iteration $it: ", failure)
            message = "iteration $it: " * failure * "; the fit is the last iteration's"
            x .-= δ
            status = :diverged
            iters = it - 1
            break
        end
        # Exclusion on this iteration's trajectory: GMAT evaluates feasibility on the current
        # estimate every iteration, so a record the a priori put below the mask can come back.
        for (k, r) in enumerate(records)
            why[k] = excluded(_od_signal(problem, meas[k]), meas[k], r, td)
            out[k] = why[k] !== :none
        end
        # The stations' elevations on this trajectory, for the report's record lines.
        els = method.report === nothing ? nothing :
              [elevations(_od_signal(problem, meas[k]), meas[k], r, td) for (k, r) in enumerate(records)]
        res_new = fill(NaN, m); rows_new = zeros(m, n)
        failure = ""
        for (k, r) in enumerate(records)
            out[k] && continue
            value, H = try
                _od_observe(td, meas[k], r, _od_signal(problem, meas[k]))
            catch err
                # A trajectory the last correction made unintegrable, or a model that cannot be
                # evaluated on it: the iteration cannot proceed, and the fit ends on the last one.
                failure = "the observation at $(_epoch(r).isot) could not be computed: $(sprint(showerror, err))"
                break
            end
            value = _od_lane!(lanes, _od_signal(problem, meas[k]), meas[k], r, value)
            rows_new[k, 1:n_layout] .= view(H, 1, kept)
            value = _od_pass_row!(view(rows_new, k, :), value, pass_biases, k, x)
            res_new[k] = _value(r) - value
            isfinite(res_new[k]) || (failure = "the observation at $(_epoch(r).isot) computed to $value"; break)
        end
        if !isempty(failure)
            method.print_status && println("iteration $it: ", failure)
            it == 1 && throw(ArgumentError(
                "solve!: the a priori trajectory cannot be evaluated on the data: " * failure))
            message = "iteration $it: " * failure * "; the fit is the last iteration's"
            x .-= δ                              # back to the last iteration's estimate, whose residuals stand
            status = :diverged
            iters = it - 1
            break
        end
        res = res_new; rows = rows_new
        # Each record's sigma at its own Sun-Earth-probe angle, for a noise model that depends on
        # it, read once on the a priori trajectory so the weights hold still across iterations.
        if it == 1 && any(m -> m.noise isa SunAngleNoise, meas)
            σ .= [_od_sigma(td, meas[k], _epoch(r)) for (k, r) in enumerate(records)]
        end
        # The report opens once the weights are known, so its setup gives the sigmas the fit uses.
        it == 1 && (report = _od_report_open(method.report, method, problem, records, meas, σ, _od_labelled(labels, units), x_ap,
                                             _od_apriori_sigma(W0), t0; warnings))
        # Outer-loop sigma edit on the residuals at the current estimate. A frozen set keeps the
        # edits it had, the inner loop's included.
        if edit !== nothing && !frozen(it)
            level = it == 1 ? edit.initial : edit.multiplier * (edit.predicted ? predicted : rms) + edit.additive
            for k in 1:m
                edited[k] = !out[k] && !rejected[k] && abs(res[k] / σ[k]) > level
                edit_reason[k] = edited[k] ? (it == 1 ? :initial : :sigma) : :none
            end
        end
        used = .!out .& .!edited .& .!rejected
        # As GMAT does, with a prior or without one.
        count(used) >= n_required || throw(ArgumentError(
            "solve!: $(count(used)) of $m records are left after exclusion and editing, for $n_required estimated parameters; " *
            "add data, loosen the editing (SigmaEdit(predicted = false) edits less from a poor a priori), " *
            "or start from a better a priori"))
        δ, P, removed = _od_correction(srif, W0, x_ap, x, rows, res, σ, used, td, order, times)
        P_fit = P
        isempty(removed) || @warn "solve!: iteration $it: no record used in this iteration informs " *
                                  "$(join(labels[removed], ", ")), so it keeps its current value until one does"
        previous = rms
        rms = wrms(used, res, x)
        predicted = wrms(used, res .- rows * δ, x + δ)          # RMSP: the RMS this correction should give
        inner = nothing
        if edit !== nothing && edit.inner_loop && !frozen(it)
            outer = copy(used)
            dropped = Int[]; dropped_last = Int[]
            δ_il, rms_il, predicted_il = δ, rms, predicted
            il_status = :max_iterations; passes = 0
            for pass in 1:edit.inner_iters
                passes = pass
                # Always the predicted RMS, whatever `predicted` says for the outer loop, as GMAT does.
                level = edit.inner_multiplier * predicted_il
                corrected = res .- rows * δ_il
                dropped = [k for k in findall(outer) if abs(corrected[k] / σ[k]) > level]   # `outer` excludes `out`
                used = copy(outer); used[dropped] .= false
                rms_il = wrms(used, res, x)
                δ_il = _od_correction(srif, W0, x_ap, x, rows, res, σ, used, td, order, times)[1]
                predicted_il = wrms(used, res .- rows * δ_il, x + δ_il)
                dropped == dropped_last && (il_status = :same_edits; break)
                dropped_last = dropped
            end
            edited[dropped] .= true
            edit_reason[dropped] .= :inner
            δ, rms, predicted = δ_il, rms_il, predicted_il
            inner = (passes = passes, edited = length(dropped), status = il_status)
        end
        # Lanes taken afresh this iteration lock once its correction moves no ambiguous record by a
        # tenth of a modulus; until then the iteration is not judged, as its residuals may have moved lanes.
        floating = !lanes.locked
        floating && _od_lanes_settled(rows, δ, moduli, .!out .& .!rejected) && (lanes.locked = true)
        lane_state = all(iszero, moduli) ? :none : !floating ? :held : lanes.locked ? :locked : :floating
        x .+= δ
        ratio = maximum(abs.(δ) ./ sqrt.(diag(P)))
        trend = :none; done = false
        floating || (scored += 1)
        best = floating ? NaN : scored == 1 ? rms : min(best, rms)
        abs_ok = !floating && rms <= method.abs_tol
        rel_ok = !floating && abs((predicted - best) / best) <= method.rel_tol
        if floating
            trend = :lanes_floating
            it == method.iterations && !lanes.locked && (status = :lanes_floating;
                message = "the lanes of the ambiguous measurements were still moving at the last iteration")
            it == method.iterations && lanes.locked && (status = :max_iterations)
        elseif abs_ok || rel_ok
            status = abs_ok && rel_ok ? :both_tolerances : abs_ok ? :absolute_tolerance : :relative_tolerance
            done = true
        elseif it == method.iterations
            status = :max_iterations
        elseif scored > 1 && rms > previous
            divergences += 1
            if divergences >= method.max_divergences
                status = :max_divergences
                done = true
            else
                trend = :diverging
                method.reset_best && (best = rms)
            end
        elseif scored > 1
            divergences = 0
            trend = :converging
        end
        push!(history, (iteration = it, rms = rms, predicted = predicted, ratio = ratio, edited = count(edited .& .!out),
                        rejected = count(rejected .& .!out), excluded = count(out), trend = trend, inner = inner, lanes = lane_state))
        now_reason = [out[k] ? why[k] : rejected[k] ? chosen[k] : edit_reason[k] for k in 1:m]
        now = (records = records, models = meas, used = used, residuals = res, record_sigma = σ, reason = now_reason)
        method.print_status && _od_iteration_status(stdout, it, time() - t_iteration, rms, predicted, ratio, lane_state, now)
        method.plot_residuals && plot_residuals(_od_residual_table(now); heading = "iteration $it")
        _od_report_iteration(report, it, records, meas, res, used, now_reason, σ, els, _od_labelled(labels, units), x .- δ, δ, P, rms, predicted, ratio)
        done && break
    end
    _od_setx!(svs, x)
    converged = status in (:absolute_tolerance, :relative_tolerance, :both_tolerances)
    P = P_fit
    reason = [out[k] ? why[k] : rejected[k] ? chosen[k] : edit_reason[k] for k in 1:m]
    sigma = sqrt.(diag(P))
    Fit = method isa SRIF ? SRIFFit : BatchFit
    notes = [warnings; _od_lane_notes(problem, meas, records, lanes)]
    H = rows[used, :]
    observability = _od_observability(H' * (H ./ σ[used] .^ 2), W0)      # the used records' information, Σ Hᵀ H / σ²
    fit = Fit(x, P, sigma, P ./ (sigma * sigma'), labels, res, collect(used), reason, iters, converged, status, rms, history, message, notes,
              t0, x_ap, _od_apriori_sigma(W0), collect(AbstractObservation, records), collect(AbstractMeasurement, meas), σ, units,
              observability)
    _od_report_close(report, fit, _od_batch_title(method isa SRIF ? "SRIF" : "Batch", fit))
    return fit
end
