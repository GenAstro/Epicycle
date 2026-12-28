# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The sequential estimator on a TrajectoryData: an extended Kalman filter with UDUᵀ factors that
# steps one record at a time, integrating a short trajectory from its current estimate for each
# step, so any number of spacecraft, the events, and every varied quantity come along as they do in
# Batch. The Rauch-Tung-Striebel smoother runs back over the stored steps, and `EKF`
# iterates the pair from the smoothed epoch state.

using AstroProp: transition_matrix

# One step of the filter, kept for the smoother: the estimate and covariance before and after the
# update at `time`, and the transition from the previous step's time.
struct _FilterStep
    time   :: AstroEpochs.Time
    x_pre  :: Vector{Float64}
    x_post :: Vector{Float64}
    P_pre  :: Matrix{Float64}
    P_post :: Matrix{Float64}
    Φ      :: Matrix{Float64}
end

"""
    FilterState(problem; editing = nothing)

The filter `EKF` runs, opened so a script can step it one record at a time. It starts at
the problem's epoch from the estimate the problem's objects hold, with the `covariance` and
`process_noise` on each `Vary`. [`step!`](@ref) moves it to a record's time and updates on the
record, and between steps `kf.time`, `kf.estimate`, `kf.covariance` and `kf.sigma` are the
filter's current answer, with `kf.labels` naming each element.

`editing = k` skips a record whose prefit residual exceeds `k` times its innovation sigma.

# Example
```julia
kf = FilterState(problem)
for r in records
    info = step!(kf, r)
    println(info.time, "  ", info.postfit, "  ", kf.sigma[1])
end
```
"""
mutable struct FilterState
    problem      :: ODProblem
    layout       :: TrajectoryLayout
    variables    :: Vector{SolverVariable}
    ranges       :: Vector{UnitRange{Int}}      # each variable's columns of the estimate
    kept         :: Vector{Int}                 # the layout's column of each of the estimate's
    state_index  :: Vector{Int}                 # the layout spacecraft whose state a variable is; 0 for a parameter
    labels       :: Vector{String}
    editing      :: Union{Nothing,Float64}
    noise        :: Vector{ProcessNoiseModel}
    measurements :: Dict{Tuple{DataType,Vector{String},Symbol,Symbol},AbstractMeasurement}
    time         :: AstroEpochs.Time
    nominal      :: Vector{Float64}             # the estimate the rows are linearized about
    deviation    :: Vector{Float64}             # the updates since, applied when the filter moves on
    U            :: Matrix{Float64}
    D            :: Vector{Float64}
    states       :: Vector{Vector{Float64}}     # every integrated spacecraft at `time`, in layout order
    steps        :: Vector{_FilterStep}         # the prior first, then one per record
    used         :: Vector{Bool}
    reasons      :: Vector{Symbol}              # why a record was not used: :none, :sigma, or an exclusion
    prefit       :: Vector{Float64}
    postfit      :: Vector{Float64}
    sigmas       :: Vector{Float64}
    last_record  :: IdDict{AbstractMeasurement,Float64}   # each measurement's latest record, for PerPass
    lanes        :: _Lanes                                 # each ambiguous record's lane
    rows         :: Vector{Vector{Float64}}                # each record's row, for its smoothed residual
    innovation_sigmas :: Vector{Float64}                   # each record's √(H P Hᵀ + σ²) before its update
    elevations   :: Union{Nothing,Vector{Vector{Pair{GroundStation,Float64}}}}   # each record's, when a report asks
    rules        :: Vector{Any}                            # the editor's Accept and Reject rules
end

function Base.getproperty(kf::FilterState, name::Symbol)
    name === :estimate && return getfield(kf, :nominal) .+ getfield(kf, :deviation)
    name === :covariance && return udu_to_P(getfield(kf, :U), getfield(kf, :D))
    name === :sigma && return sqrt.(diag(kf.covariance))
    return getfield(kf, name)
end
Base.propertynames(::FilterState) = (:time, :estimate, :covariance, :sigma, :labels)

function Base.show(io::IO, kf::FilterState)
    print(io, "FilterState: ", length(kf.estimate), " estimated, ", length(kf.steps) - 1, " record",
          length(kf.steps) == 2 ? "" : "s", " processed, at ", kf.time.isot, " ", string(nameof(typeof(kf.time.scale))))
end

function FilterState(problem::ODProblem; editing = nothing, elevations = false)
    rules = collect(Any, _od_rules(editing))
    editing = _od_statistical(editing)
    svs = [sv for sv in _od_solve_for(problem) if !(sv.role isa Fixed)]
    isempty(svs) && throw(ArgumentError("solve!: every variable is Fixed, so there is nothing to estimate"))
    editing isa SigmaEdit && throw(ArgumentError(
        "solve!: EKF edits a record by its innovation sigma, so give `editing = k` for k sigmas, or Editor(rules...; statistical = k); SigmaEdit is Batch's."))
    editing === nothing || editing isa Real || throw(ArgumentError(
        "solve!: editing must be a number of innovation sigmas or nothing; got $(typeof(editing))"))
    editing === nothing || editing > 0 || throw(ArgumentError(
        "solve!: EKF's editing must be greater than 0 innovation sigmas, Inf, or nothing; got $editing"))
    edit = editing === nothing || isinf(editing) ? nothing : Float64(editing)
    layout = TrajectoryLayout(problem)
    labels = _od_labels(problem, layout)
    n = length(labels)
    ranges = UnitRange{Int}[]
    k = 0
    for sv in svs
        push!(ranges, k + 1:k + length_of(sv))
        k = last(ranges[end])
    end
    index(sc) = findfirst(s -> s === sc, layout.spacecraft)
    state_index = [sv.calc.f === state && first(sv.calc.args) isa Spacecraft ? index(first(sv.calc.args)) : 0
                   for sv in svs]
    P0 = _od_prior(svs, n)
    noise = map(svs) do sv
        pn = sv.process_noise
        pn === nothing && return NoNoise()
        pn isa ProcessNoiseModel || throw(ArgumentError(
            "solve!: process_noise on $(sv.name) must be a process noise model such as DiagonalSNC(psd); got $(typeof(pn))"))
        pn isa PerPass && !(sv.calc.f === bias && length_of(sv) == 1) && throw(ArgumentError(
            "solve!: PerPass process noise is for a measurement's bias; $(sv.name) is $(_od_variable_label(sv))"))
        return pn
    end
    t0 = first(layout.spacecraft).time
    states = AstroProp._states_of_spacecraft(layout, t0)
    x = _od_getx(svs)
    for (rng, i) in zip(ranges, state_index)
        i == 0 || (x[rng] .= states[i])              # the state in the frame the trajectory integrates
    end
    U, D = udu_from_P(P0)
    step0 = _FilterStep(t0, copy(x), copy(x), P0, copy(P0), Matrix(1.0I, n, n))
    return FilterState(problem, layout, svs, ranges, _od_kept_columns(svs, layout), state_index, labels, edit,
                            ProcessNoiseModel[noise...],
                            Dict{Tuple{DataType,Vector{String},Symbol,Symbol},AbstractMeasurement}(), t0, x, zeros(n), U, D, states,
                            [step0], Bool[], Symbol[], Float64[], Float64[], Float64[], IdDict{AbstractMeasurement,Float64}(), _Lanes(),
                            Vector{Float64}[], Float64[], elevations ? Vector{Pair{GroundStation,Float64}}[] : nothing, rules)
end

# A variable's covariance as a block, in the three shapes it may be given; `nothing` when none was.
function _od_block(sv, n)
    a = sv.covariance
    a === nothing && return nothing
    a isa Real && return Matrix(Float64(a) * I, n, n)
    if a isa AbstractVector
        length(a) == n || throw(ArgumentError(
            "solve!: the covariance of $(sv.name) must have one entry per component, so $n; got $(length(a))"))
        return Matrix(Diagonal(Float64.(collect(a))))
    elseif a isa AbstractMatrix
        size(a) == (n, n) || throw(ArgumentError(
            "solve!: the covariance of $(sv.name) must be $n × $n; got $(size(a))"))
        return Matrix{Float64}(a)
    end
    throw(ArgumentError(
        "solve!: the covariance of $(sv.name) must be a variance, a vector of variances or a matrix; got $(typeof(a))"))
end

# The a priori covariance a filter starts from: every variable must have one.
function _od_prior(svs, n)
    P0 = zeros(n, n)
    k = 0
    for sv in svs
        r = k + 1:k + length_of(sv)
        k = last(r)
        b = _od_block(sv, length(r))
        b === nothing && throw(ArgumentError(
            "solve!: $(sv.name) has no covariance, and a filter needs one to start from. Give it as `covariance` on the Vary that declares it."))
        P0[r, r] = b
    end
    return P0
end

# The parameters of the estimate written to the objects they belong to, so the next integration and
# the next prediction use them. The states stay in the filter.
function _od_set_parameters!(kf::FilterState)
    for (sv, rng, i) in zip(kf.variables, kf.ranges, kf.state_index)
        i == 0 || continue
        assign!(sv, length(rng) == 1 ? kf.nominal[rng[1]] : kf.nominal[rng])
    end
    return nothing
end

# The updates since the filter last moved, folded into the nominal: the states and parameters
# the next rows are linearized about. Carpenter and D'Souza (2018, Algorithm 3.1): every record
# at one time is linearized about the same nominal, so their order does not matter.
function _od_rectify!(kf::FilterState)
    any(!=(0.0), kf.deviation) || return nothing
    kf.nominal .+= kf.deviation
    fill!(kf.deviation, 0.0)
    for (rng, i) in zip(kf.ranges, kf.state_index)
        i == 0 || (kf.states[i] = kf.nominal[rng])
    end
    _od_set_parameters!(kf)
    return nothing
end

# The whole estimate written to the objects: parameters as above, each state into its spacecraft at
# `t`, in the frame the trajectory integrates.
function _od_write!(kf::FilterState, x, t::AstroEpochs.Time)
    for (sv, rng, i) in zip(kf.variables, kf.ranges, kf.state_index)
        if i == 0
            assign!(sv, length(rng) == 1 ? x[rng[1]] : x[rng])
        else
            sc, prop = kf.layout.spacecraft[i], kf.layout.propagators[i]
            sc.time = t
            AstroProp._set_posvel_from!(sc, x[rng], AstroProp._integration_frame(prop.forces, sc))
        end
    end
    return nothing
end

# A Gauss-Markov variable over a step of Δt: each element decays by m = e^(-Δt/τ), in its value and
# in its own block of the transition matrix, which the integration left at the identity. The
# trajectory's sensitivity to it over the step is the integration's, made with the value held.
function _od_gauss_markov!(kf::FilterState, Φ, Δt)
    for (model, rng) in zip(kf.noise, kf.ranges)
        model isa GaussMarkov || continue
        m = exp(-Δt / model.time_constant)
        kf.nominal[rng] .*= m
        Φ[rng, rng] .= m .* Matrix(1.0I, length(rng), length(rng))
    end
    return Φ
end

# A Gauss-Markov variable's noise over Δt: (1 - m²) times its steady-state variance, the
# covariance on its `Vary`, which is the prior the filter started from.
function _od_gauss_markov_noise(kf::FilterState, model::GaussMarkov, rng, Δt)
    m = exp(-Δt / model.time_constant)
    return Matrix(1.0I, length(rng), length(rng)), (1 - m^2) .* diag(kf.steps[1].P_pre)[rng]
end

# Each variable's process noise over Δt, assembled into the G and q the Thornton update takes.
function _od_process_noise(kf::FilterState, Δt)
    n = length(kf.estimate)
    Gs = Matrix{Float64}[]
    qs = Vector{Float64}[]
    for (model, rng) in zip(kf.noise, kf.ranges)
        G, q = model isa GaussMarkov ? _od_gauss_markov_noise(kf, model, rng, Δt) : discretize(model, Δt, length(rng))
        isempty(q) && continue
        Gf = zeros(n, length(q))
        Gf[rng, :] = G
        push!(Gs, Gf)
        push!(qs, q)
    end
    return isempty(Gs) ? zeros(n, 0) : hcat(Gs...), isempty(qs) ? Float64[] : vcat(qs...)
end

# The filter as a state source: each spacecraft at the filter's time, about the body its
# propagator integrates it about.
posvel(kf::FilterState, p::Spacecraft, t) = kf.states[something(findfirst(s -> s === p, kf.layout.spacecraft))]
origin(kf::FilterState, p::Spacecraft) = origin(kf.layout, p)

# The PerPass biases on measurement `m` whose next pass starts with its record at `t`: the record
# follows the measurement's last one by more than the gap. The first pass starts from the prior.
function _od_pass_resets!(kf::FilterState, m::AbstractMeasurement, t)
    now = _od_order(t)
    last = get(kf.last_record, m, nothing)
    kf.last_record[m] = now
    resets = UnitRange{Int}[]
    last === nothing && return resets
    for (sv, model, rng) in zip(kf.variables, kf.noise, kf.ranges)
        model isa PerPass && first(sv.calc.args) === m && (now - last) * 86400.0 > model.gap && push!(resets, rng)
    end
    return resets
end

# A measurement at the filter's time: its value, its row with respect to the estimate there, and
# the reason it is excluded, `:none` when it is not (then the value is NaN and the row zero).
# A geometric measurement that reads nothing but the instant is the measurement's own partials in
# each varied spacecraft's columns and one in its bias column, with no integration. Any other reads
# the trajectory around the epoch, so a short one is integrated from the filter's states, both ways
# as far as the row's window, and its sensitivities are relative to the estimate at `t`.
function _od_row_now(kf::FilterState, m::AbstractMeasurement, obs::AbstractObservation)
    t = _epoch(obs)
    signal = _od_signal(kf.problem, m)
    before, after = window(signal, m, obs)
    pad = _od_time_pad(m, kf.layout)
    before += pad; after += pad
    if signal isa Geometric && before == 0 && after == 0
        els = elevations(signal, m, obs, kf)
        kf.elevations === nothing || push!(kf.elevations, els)
        all_seen(els) || return NaN, zeros(length(kf.estimate)), :elevation
        value, partials = observe(signal, m, obs, kf)
        H = zeros(length(kf.estimate))
        for s in partials.states
            s.participant isa Spacecraft || continue
            for (rng, j) in zip(kf.ranges, kf.state_index)
                j != 0 && kf.layout.spacecraft[j] === s.participant && (H[rng] .+= s.row)
            end
        end
        for q in partials.parameters
            any(mv -> mv == q.variable, kf.layout.varied) || continue
            for (c, x) in zip(column(kf.layout, q.variable), q.row)
                k = findfirst(==(c), kf.kept)
                k === nothing || (H[k] += x)
            end
        end
        return value, H, :none
    end
    # A second's margin either side: a row reads the trajectory at the ends of its window, and the
    # Julian-date arithmetic that gets there is not exact.
    before += 1.0; after += 1.0
    td = TrajectoryData(kf.layout, (t + (-before / 86400.0), t + after / 86400.0); initial_time = t, initial_states = kf.states)
    kf.elevations === nothing || push!(kf.elevations, elevations(signal, m, obs, td))
    reason = excluded(signal, m, obs, td)
    reason === :none || return NaN, zeros(length(kf.estimate)), reason
    value, H = _od_observe(td, m, obs, signal)
    return value, H[1, kf.kept], :none
end

"""
    step!(kf::FilterState, observation) -> (; time, prefit, postfit, innovation_sigma, used)

Move the filter to the observation's time and update on it. The observation's measurement is found in the
problem the way `solve!` finds it, and its sigma weights the update. The step from the filter's
time to the observation's integrates every spacecraft from the current estimate, through any event in
between, and carries the covariance with the transition matrix and the process noise. An observation at
the filter's time updates without a step, and every observation at one time is linearized about the
same state, the updates folded in when the filter moves on, so their order does not matter
(Carpenter and D'Souza 2018, Algorithm 3.1). With `editing`, an observation whose prefit residual exceeds
`editing` innovation sigmas moves the filter to its time and leaves the estimate alone, and `used`
says so; so does an observation its measurement excludes (see [`excluded`](@ref)), whose `prefit`
and `postfit` are then `NaN`. The innovation sigma is the square root of H P Hᵀ + σ² before the
update.

An observation before the filter's time is refused: the filter runs forward.
"""
function step!(kf::FilterState, r::AbstractObservation)
    m = get!(kf.measurements, (typeof(r), _participants(r), timetag(r), integration_ref(r))) do
        _od_measurement_of(kf.problem, r)
    end
    t = _epoch(r)
    Δt = (_od_order(t) - _od_order(kf.time)) * 86400.0
    Δt < -1e-6 && throw(ArgumentError(
        "EKF processes observations forward in time, and the observation at $(t.isot) is before the filter's time " *
        "$(kf.time.isot). Sort the observations, or use Batch for data before the epoch."))
    n = length(kf.nominal)
    Φ = Matrix(1.0I, n, n)
    resets = _od_pass_resets!(kf, m, t)
    if Δt > 1e-9 || !isempty(resets)
        _od_rectify!(kf)
        _od_set_parameters!(kf)
        G, Q = zeros(n, 0), Float64[]
        if Δt > 1e-9
            td = TrajectoryData(kf.layout, (kf.time, t); initial_time = kf.time, initial_states = kf.states)
            Φ = transition_matrix(td, t)[kf.kept, kf.kept]
            kf.states = [state(td, sc, t) for sc in kf.layout.spacecraft]
            for (rng, i) in zip(kf.ranges, kf.state_index)
                i == 0 || (kf.nominal[rng] .= kf.states[i])
            end
            _od_gauss_markov!(kf, Φ, Δt)
            G, Q = _od_process_noise(kf, Δt)
        end
        # A PerPass bias at the first record of a new pass: nothing of the last pass carries over,
        # and it starts again from its a priori value and covariance.
        for rng in resets
            Φ[rng, :] .= 0.0
            kf.nominal[rng] .= kf.steps[1].x_pre[rng]
            Gr = zeros(n, length(rng))
            Gr[rng, :] = Matrix(1.0I, length(rng), length(rng))
            G, Q = hcat(G, Gr), vcat(Q, diag(kf.steps[1].P_pre)[rng])
        end
        isempty(resets) || _od_set_parameters!(kf)
        thornton_time_update!(kf.U, kf.D, Φ, G, Q)
        kf.time = t
    end
    # The record's sigma, at its Sun-Earth-probe angle for a noise model that depends on it.
    σ = m.noise isa SunAngleNoise ?
        sigma(m.noise, _od_sun_angle(kf.layout, m, t,
            kf.states[something(findfirst(s -> s === m.path.participants[findfirst(p -> p isa Spacecraft, m.path.participants)], kf.layout.spacecraft))])) :
        sqrt(variance(m.noise))
    σ > 0 || _od_no_sigma(m, r)
    x_pre = kf.estimate
    P_pre = udu_to_P(kf.U, kf.D)
    # The row at the nominal; the residual against the nominal plus the updates already made at
    # this time, which is the linear residual of the current estimate.
    value, H, reason = _od_row_now(kf, m, r)
    # An ambiguous record's lane: the one nearest the observed value on the estimate just before
    # its update.
    if reason === :none
        estimated = value + dot(H, kf.deviation)
        value += _od_lane!(kf.lanes, _od_signal(kf.problem, m), m, r, estimated) - estimated
    end
    prefit = _value(r) - value - dot(H, kf.deviation)
    innovation_sigma = sqrt(dot(H, P_pre * H) + σ^2)
    # The editor's rules leave a record out before the gate tests it; its prefit stays, a diagnostic.
    chosen = reason === :none && !isempty(kf.rules) ? selection(kf.rules, r, m) : :none
    used = reason === :none && chosen === :none && (kf.editing === nothing || abs(prefit) <= kf.editing * innovation_sigma)
    reason === :none && !used && (reason = chosen === :none ? :sigma : chosen)
    postfit = prefit
    if used
        bierman_measurement_update!(kf.U, kf.D, kf.deviation, H, σ^2, prefit)
        postfit = _value(r) - value - dot(H, kf.deviation)
    end
    push!(kf.steps, _FilterStep(t, x_pre, kf.estimate, P_pre, udu_to_P(kf.U, kf.D), Φ))
    push!(kf.used, used)
    push!(kf.reasons, reason)
    push!(kf.prefit, prefit)
    push!(kf.postfit, postfit)
    push!(kf.sigmas, σ)
    push!(kf.rows, collect(H))
    push!(kf.innovation_sigmas, innovation_sigma)
    return (; time = t, prefit, postfit, innovation_sigma, used)
end

# Progress of a pass: a line every `every` seconds and at the last record, so a long run can be
# watched. The innovation RMS is the prefit residuals of the used records since the last line in
# units of their innovation sigma, near one while the filter is consistent; the sigmas are the RSS
# of the first spacecraft's position and velocity sigmas.
mutable struct _FilterProgress
    pass    :: Int
    total   :: Int
    every   :: Float64
    done    :: Int
    started :: Float64
    printed :: Float64
    sum_sq  :: Float64
    used    :: Int
    edited  :: Int
end
_FilterProgress(pass, total; every = 15.0) = _FilterProgress(pass, total, every, 0, time(), time(), 0.0, 0, 0)

function _od_progress!(p::_FilterProgress, kf::FilterState, info)
    p.done == 0 && (println(@sprintf("%4s  %13s  %-16s  %10s  %9s  %11s  %6s  %9s  %11s", "pass", "records", "data time (UTC)",
                                     "elapsed", "ETA", "innov RMS σ", "edited", "pos σ km", "vel σ mm/s")); flush(stdout))
    p.done += 1
    if info.used
        p.sum_sq += (info.prefit / info.innovation_sigma)^2
        p.used += 1
    elseif isfinite(info.prefit)
        p.edited += 1
    end
    now = time()
    (now - p.printed >= p.every || p.done == p.total) || return
    p.printed = now
    elapsed = (now - p.started) / 60
    eta = elapsed * (p.total - p.done) / p.done
    rng = kf.ranges[something(findfirst(!=(0), kf.state_index), 1)]
    P = udu_to_P(kf.U, kf.D)[rng, rng]
    pos, vel = sqrt(sum(diag(P)[1:3])), length(rng) >= 6 ? 1e6 * sqrt(sum(diag(P)[4:6])) : NaN
    innov = p.used == 0 ? NaN : sqrt(p.sum_sq / p.used)
    println(@sprintf("%4d  %6d/%-6d  %-16s  %6.1f min  %5.1f min  %11.3f  %6d  %9.3g  %11.3g",
                     p.pass, p.done, p.total, first(kf.time.utc.isot, 16), elapsed, eta, innov, p.edited, pos, vel))
    flush(stdout)
    p.sum_sq, p.used, p.edited = 0.0, 0, 0
    return
end

# The weighted RMS of the postfit residuals of the records the filter used.
_od_wrms(kf::FilterState) =
    sqrt(sum(abs2, (kf.postfit ./ kf.sigmas)[kf.used]) / max(count(kf.used), 1))

# The Rauch-Tung-Striebel smoother over the filter's steps: the estimate and covariance at each
# step given all the data, the first step being the prior at the epoch.
function _od_smooth(steps::Vector{_FilterStep})
    N = length(steps)
    xs = Vector{Vector{Float64}}(undef, N)
    Ps = Vector{Matrix{Float64}}(undef, N)
    xs[N] = copy(steps[N].x_post)
    Ps[N] = copy(steps[N].P_post)
    for k in N - 1:-1:1
        s, next = steps[k], steps[k + 1]
        C = (Symmetric(next.P_pre) \ (next.Φ * s.P_post))'
        xs[k] = s.x_post + C * (xs[k + 1] - next.x_pre)
        P = s.P_post + C * (Ps[k + 1] - next.P_pre) * C'
        Ps[k] = (P + P') / 2
    end
    return xs, Ps
end

"""
    FilterFit

What an `EKF` solve returns.

# Fields
- `estimate::Vector{Float64}`: the estimate, in the order of the problem's `solve_for`; `labels`
  names each element. The filter's estimate is at the last record; the smoothed one is at the epoch.
- `covariance::Matrix{Float64}`: its covariance.
- `sigma::Vector{Float64}`: the formal standard deviations, `sqrt.(diag(covariance))`.
- `correlation::Matrix{Float64}`: the correlation matrix.
- `labels::Vector{String}`: a name for each element of the estimate.
- `time::AstroEpochs.Time`: the epoch the estimate belongs to.
- `prefit::Vector{Float64}`: observed minus predicted for every record before its update, in the
  order the records were given; `NaN` for a record excluded before the fit.
- `residuals::Vector{Float64}`: the residuals at the fit's estimate: with a smoother, each record's
  residual at the smoothed state there, `prefit − H (x_smoothed − x_before)`; without one, the
  postfit residual after its update. These are what the summary, `fit_residuals` and the plots show.
- `used::Vector{Bool}`: whether each record updated the filter.
- `reason::Vector{Symbol}`: why a record did not: `:none`, `:sigma` from the innovation gate,
  the `reason` of the [`Reject`](@ref) rule that left it out or `:not_accepted`, or `:elevation`
  and any reason the measurement model gives (see [`excluded`](@ref)).
- `steps::Vector{NamedTuple}`: per record, the filter's `time`, `estimate` and `covariance` after
  its update, and with a smoother the `smoothed` estimate and `smoothed_covariance` there,
  otherwise `nothing`.
- `iterations::Int`: passes over the arc.
- `converged::Bool`: whether the passes met `tol`, or only one was asked for.
- `status::Symbol`: `:filtered`, `:smoothed`, `:tolerance` or `:max_iterations`.
- `wrms::Float64`: the last pass's weighted RMS of the postfit residuals, in units of each record's
  sigma.
- `history::Vector{NamedTuple}`: each pass's `wrms`, `edited` count (records the editing skipped),
  `excluded` count (records their measurement excluded) and the largest `change` it made to the
  smoothed epoch estimate, in sigmas.
- `notes::Vector{String}`: what the last pass settled once and held, such as each ambiguous
  measurement's lanes (see [`ambiguity`](@ref)).
- `epoch::AstroEpochs.Time`: the epoch of the a priori, where the first pass began.
- `apriori::Vector{Float64}`: the a priori estimate the first pass began from.
- `apriori_sigma::Vector{Float64}`: its standard deviations.
- `records::Vector{AbstractObservation}`: the records the fit was given, in their order.
- `models::Vector{AbstractMeasurement}`: the measurement model of each record.
- `record_sigma::Vector{Float64}`: the noise sigma each record was weighted with, in its units.
- `postfit::Vector{Float64}`: each record's residual after its update.
- `innovation_sigma::Vector{Float64}`: each record's innovation sigma before its update, √(H P Hᵀ + σ²),
  the scale the filter's editing tests the prefit residual against.
- `units::Vector{String}`: the unit of each element of the estimate, as `labels` names them: km and
  km/s for a state, a measurement's own unit for its bias, "" for a quantity that has none.

`println(fit)` gives the summary: the span, the records used and left out by measurement type with
their RMS and mean, why records were left out, and the estimate, against its a priori when it is
smoothed to the epoch.
"""
struct FilterFit
    estimate    :: Vector{Float64}
    covariance  :: Matrix{Float64}
    sigma       :: Vector{Float64}
    correlation :: Matrix{Float64}
    labels      :: Vector{String}
    time        :: AstroEpochs.Time
    prefit      :: Vector{Float64}
    residuals   :: Vector{Float64}
    used        :: Vector{Bool}
    reason      :: Vector{Symbol}
    steps       :: Vector{NamedTuple}
    iterations  :: Int
    converged   :: Bool
    status      :: Symbol
    wrms        :: Float64
    history     :: Vector{NamedTuple}
    notes       :: Vector{String}
    epoch       :: AstroEpochs.Time
    apriori     :: Vector{Float64}
    apriori_sigma :: Vector{Float64}
    records     :: Vector{AbstractObservation}
    models      :: Vector{AbstractMeasurement}
    record_sigma :: Vector{Float64}
    units       :: Vector{String}
    postfit     :: Vector{Float64}
    innovation_sigma :: Vector{Float64}
end

# The a priori is shown beside a smoothed estimate, which is at the same epoch; a filtered one is
# at the last record.
function Base.show(io::IO, fit::FilterFit)
    what = fit.status === :filtered ? "filtered" : "filtered and smoothed"
    passes = fit.iterations == 1 ? "" : " in $(fit.iterations) passes"
    how = fit.status === :tolerance ? " (settled)" : fit.status === :max_iterations ? " (not settled)" : ""
    shown = fit.status === :filtered ? "postfit" : "smoothed"
    _od_summary(io, fit, "EKF fit: $what$passes$how, weighted RMS $(@sprintf("%.4g", fit.wrms)) of the $shown residuals";
                estimate_time = fit.time, apriori = fit.status !== :filtered)
end

# Each record's residual at the smoothed state where the filter took it, linearized about the
# estimate before its update, in the order the filter took them: prefit − H (x_smoothed − x_before).
# `xs[k + 1]` is the smoothed state at the record's step, the first being the prior's. NaN for a
# record excluded before the fit.
_od_smoothed_residuals(kf, xs) =
    [isfinite(kf.prefit[k]) ? kf.prefit[k] - dot(kf.rows[k], xs[k + 1] - kf.steps[k + 1].x_pre) : NaN for k in eachindex(kf.prefit)]

# A pass's records for its report, in the order they were given.
_od_pass_rows(kf, back, smoothed) =
    (prefit = kf.prefit[back], postfit = kf.postfit[back], innovation_sigma = kf.innovation_sigmas[back],
     smoothed = smoothed === nothing ? nothing : smoothed[back], used = kf.used[back], reason = kf.reasons[back],
     sigma = kf.sigmas[back], elevations = kf.elevations === nothing ? nothing : kf.elevations[back])

"""
    _od_sequential!(problem, records, method::EKF) -> FilterFit

The filter over the records in time order from the problem's epoch, then the smoother when asked
for, repeated from the smoothed epoch estimate for `iterations` passes or until no element of it
moves by more than `tol` sigmas. What the objects hold afterwards is the estimate: at the last record after the
filter alone, at the epoch after the smoother.
"""
function _od_sequential!(problem::ODProblem, records::AbstractVector{<:AbstractObservation}, method::EKF; warnings = String[])
    isempty(records) && throw(ArgumentError("solve!: at least one observation is required; got none"))
    method.plot_residuals && !_od_can_plot() && plot_residuals()          # says what to load, before any work
    method.iterations >= 1 || throw(ArgumentError("solve!: EKF needs at least one iteration; got $(method.iterations)"))
    smoothing = method.smoother !== nothing
    smoothing || method.iterations == 1 || throw(ArgumentError(
        "solve!: EKF(iterations = $(method.iterations)) re-runs the filter from the smoothed epoch estimate, " *
        "so it needs `smoother = RTS()`"))
    !smoothing || method.smoother isa RTS || throw(ArgumentError(
        "solve!: the smoother must be RTS() or nothing; got $(typeof(method.smoother))"))
    order = sortperm(records; by = r -> _od_order(_epoch(r)))
    back = invperm(order)
    meas = _od_measurements_of(problem, records)

    history = NamedTuple[]
    report = nothing
    status = smoothing ? :smoothed : :filtered
    local kf, xs, Ps, prior, smoothed
    iterations = 0
    for it in 1:method.iterations
        iterations = it
        kf = FilterState(problem; editing = method.editing, elevations = method.report !== nothing)
        it == 1 && (prior = kf.steps[1])
        it == 1 && method.print_status && _od_opening(stdout, "EKF", meas, length(kf.labels), prior.time)
        x_before = copy(kf.estimate)
        progress = method.print_status ? _FilterProgress(it, length(order)) : nothing
        # The prefit residuals of the records done so far, in the order the filter took them, against
        # their innovation sigma, which is what the filter's editing tests them by.
        done_so_far(n) = (records = records[order[1:n]], models = meas[order[1:n]], used = kf.used[1:n],
                          residuals = kf.prefit[1:n], record_sigma = kf.innovation_sigmas[1:n], reason = kf.reasons[1:n])
        plotted = time()
        for (n, k) in enumerate(order)
            info = step!(kf, records[k])
            progress === nothing || _od_progress!(progress, kf, info)
            if method.plot_residuals && time() - plotted >= 15.0
                plot_residuals(_od_residual_table(done_so_far(n)); heading = "pass $it, prefit against innovation σ, $n of $(length(order))")
                plotted = time()
            end
        end
        _od_rectify!(kf)
        method.plot_residuals && plot_residuals(_od_residual_table(done_so_far(length(order))); heading = "pass $it, prefit against innovation σ")
        # The report opens after the first pass, when each record's sigma is known.
        it == 1 && (report = _od_report_open(method.report, method, problem, records, meas, kf.sigmas[back],
                                             _od_labelled(kf.labels, _od_units(problem, kf.layout, records, meas)),
                                             prior.x_post, sqrt.(diag(prior.P_post)), prior.time; warnings))
        wrms = _od_wrms(kf)
        edited = count(==(:sigma), kf.reasons)            # sigma edits only; exclusions are counted apart, as in Batch
        by_rule = Set{Symbol}([:not_accepted; [rejection(rule) for rule in kf.rules if rejection(rule) !== nothing]])
        rejected = count(in(by_rule), kf.reasons)
        excluded = count(r -> r !== :none && r !== :sigma && !(r in by_rule), kf.reasons)
        if !smoothing
            _od_report_pass(report, it, records, meas, _od_pass_rows(kf, back, nothing))
            push!(history, (iteration = it, wrms = wrms, edited = edited, rejected = rejected, excluded = excluded, change = NaN))
            break
        end
        t_smooth = time()
        xs, Ps = _od_smooth(kf.steps)
        method.print_status && (println(@sprintf("smoother: %d steps back in %.1f min", length(kf.steps) - 1, (time() - t_smooth) / 60)); flush(stdout))
        smoothed = _od_smoothed_residuals(kf, xs)
        _od_report_pass(report, it, records, meas, _od_pass_rows(kf, back, smoothed))
        change = maximum(abs.(xs[1] - x_before) ./ sqrt.(diag(Ps[1])))
        _od_write!(kf, xs[1], kf.steps[1].time)
        push!(history, (iteration = it, wrms = wrms, edited = edited, rejected = rejected, excluded = excluded, change = change))
        method.print_status && println(@sprintf("pass %d: weighted RMS %.6g, %d edited, epoch estimate moved %.3g σ at most",
                                           it, wrms, edited, change))
        if method.iterations > 1
            if change <= method.tol
                status = :tolerance
                break
            elseif it == method.iterations
                status = :max_iterations
            end
        end
    end
    method.print_status && !smoothing && println(@sprintf("filtered: weighted RMS %.6g, %d edited", history[1].wrms, history[1].edited))

    after = kf.steps[2:end]
    if smoothing
        x, P, t = xs[1], Ps[1], kf.steps[1].time
        steps = [(time = s.time, estimate = s.x_post, covariance = s.P_post, smoothed = xs[k + 1], smoothed_covariance = Ps[k + 1])
                 for (k, s) in enumerate(after)]
    else
        x, P, t = copy(kf.estimate), kf.covariance, kf.time
        _od_write!(kf, x, t)
        steps = [(time = s.time, estimate = s.x_post, covariance = s.P_post, smoothed = nothing, smoothed_covariance = nothing)
                 for s in after]
    end
    sigma = sqrt.(diag(P))
    notes = [warnings; _od_lane_notes(problem, meas, records, kf.lanes)]
    # The residuals at the fit's estimate: smoothed when the smoother ran, else after each update.
    shown = smoothing ? smoothed[back] : kf.postfit[back]
    used = kf.used[back]
    σ = kf.sigmas[back]
    fit = FilterFit(x, P, sigma, P ./ (sigma * sigma'), kf.labels, t, kf.prefit[back], shown, used,
                        kf.reasons[back], NamedTuple[steps[back]...], iterations,
                        status != :max_iterations, status, sqrt(sum(abs2, (shown ./ σ)[used]) / max(count(used), 1)), history, notes,
                        prior.time, copy(prior.x_post), sqrt.(diag(prior.P_post)),
                        collect(AbstractObservation, records), collect(AbstractMeasurement, meas), σ,
                        _od_units(problem, kf.layout, records, meas), kf.postfit[back], kf.innovation_sigmas[back])
    method.plot_residuals && plot_residuals(fit_residuals(fit); heading = smoothing ? "smoothed" : "postfit")
    _od_report_close(report, fit, "EKF fit: " * (smoothing ? "filtered and smoothed" : "filtered") *
                                  @sprintf(", weighted RMS %.4g, estimate at %s %s", fit.wrms, t.isot, string(nameof(typeof(t.scale)))))
    return fit
end
