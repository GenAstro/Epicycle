# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Bierman's epoch-state square root information filter and smoother (Bierman 1977, Factorization
# Methods for Discrete EKF Estimation, chapters V, VI and IX), as the linear step of an
# iterated epoch-state fit. `_od_batch!` runs the iterations, the exclusion, the editing and the
# convergence tests; each iteration hands this file the rows and residuals of every record on its
# reference trajectory, and gets back the correction to the whole estimate and its covariance.
#
# The estimate is partitioned three ways. The epoch states x₀ of the estimated spacecraft; the
# stochastic parameters p, the components of a quantity held constant over intervals whose `Vary`
# carries `GaussMarkov` process noise; and everything else, y, constant over the arc. The filter
# carries one interval of each stochastic quantity at a time. When the records reach the start of
# the next interval, the finished interval's effect on the trajectory is mapped into the epoch
# state, x₀′ = x₀ + Ψ pₖ with Ψ = Φ(tₖ₊₁, t₀)⁻¹ ∂x(tₖ₊₁)/∂pₖ, and pₖ is replaced by
# pₖ₊₁ = m pₖ + w. That is Bierman's colored-noise time update in the epoch-state form; the rows it
# eliminates are kept, and the smoother runs back through them to recover every interval and the
# original epoch state. A measurement's row with respect to an interval already finished is its
# row with respect to the epoch state times Ψ, which is why the absorbed epoch state carries it.
#
# Every update is a Householder triangularization of the information array [R z], so the
# information is never squared into normal equations.

using LinearAlgebra: qr, UpperTriangular

"""
    piecewise_intervals(model, tag) -> (starts, components) or nothing

How a quantity is held constant over intervals of time, for a quantity that is: `starts` are the
`Time`s each interval begins, and `components[k]` the indices, within the quantity, of the
components interval `k` holds. Before the first start the first interval holds, and after the last
start the last. Components in no interval are constant over the arc.

A quantity given `GaussMarkov` process noise must have a method, which its package adds; the
empirical accelerations of EpicycleEnterprise have one. Returns `nothing` for any other quantity.
"""
piecewise_intervals(model, tag) = nothing

# One stochastic quantity: its intervals, in the estimate's columns.
struct _Stochastic
    name       :: String
    starts     :: Vector{AstroEpochs.Time}
    columns    :: Vector{Vector{Int}}        # each interval's columns of the estimate
    covariance :: Vector{Matrix{Float64}}    # each interval's covariance, steady state
    τ          :: Float64                    # s
end

# The transition from interval k to k + 1: the factor m and the square root of the noise's
# information.
function _gm_step(s::_Stochastic, k)
    Δt = (_od_order(s.starts[k + 1]) - _od_order(s.starts[k])) * 86400.0
    m = exp(-Δt / s.τ)
    Q = (1 - m^2) .* s.covariance[k + 1]
    return m, cholesky(Symmetric(inv(Q))).U
end

# What SRIF needs that Batch does not: the stochastic quantities, the square root of the a priori
# information on everything else and on each stochastic quantity's first interval, and the
# columns of each estimated spacecraft's epoch state.
struct _SrifModel
    n              :: Int
    stochastic     :: Vector{_Stochastic}
    prior_rows     :: Matrix{Float64}            # ‖prior_rows (y − x_ap)‖² is the a priori misfit, transitions aside
    state_columns  :: Vector{Vector{Int}}
    spacecraft     :: Vector{Spacecraft}
    is_stochastic  :: BitVector                   # columns of an interval of a stochastic quantity
    kept           :: Vector{Int}                 # the layout's column of each of the estimate's
end

function _SrifModel(problem::ODProblem, svs, layout, n)
    stochastic = _Stochastic[]
    prior = Matrix{Float64}[]
    is_stochastic = falses(n)
    state_columns = Vector{Int}[]
    spacecraft = Spacecraft[]
    k = 0
    for sv in svs
        cols = k + 1:k + length_of(sv)
        k = last(cols)
        block = _od_block(sv, length(cols))
        mv = _od_variable(sv)
        if mv.tag isa PosVel
            push!(state_columns, collect(cols)); push!(spacecraft, mv.model)
        end
        constant = collect(1:length(cols))
        if sv.process_noise isa GaussMarkov
            pieces = piecewise_intervals(mv.model, mv.tag)
            pieces === nothing && throw(ArgumentError(
                "solve!: $(sv.name) has GaussMarkov process noise, which correlates the intervals of a quantity held " *
                "constant over intervals, and $(_od_variable_label(sv)) is not one"))
            starts, components = pieces
            length(starts) >= 2 || (pieces = nothing)
            if pieces !== nothing
                setdiff!(constant, reduce(vcat, components))
                cov = [block[c, c] for c in components]
                push!(stochastic, _Stochastic(_od_variable_label(sv), collect(starts), [cols[c] for c in components], cov,
                                              sv.process_noise.time_constant))
                is_stochastic[reduce(vcat, [cols[c] for c in components])] .= true
                # The first interval's a priori.
                rows = zeros(length(components[1]), n)
                rows[:, cols[components[1]]] = cholesky(Symmetric(inv(cov[1]))).U
                push!(prior, rows)
            end
        elseif sv.process_noise !== nothing && !(sv.process_noise isa PerPass)
            throw(ArgumentError(
                "solve!: SRIF takes GaussMarkov process noise on a quantity held over intervals, or PerPass on a bias; $(sv.name) has a $(typeof(sv.process_noise))"))
        end
        if block !== nothing && !isempty(constant)
            rows = zeros(length(constant), n)
            rows[:, cols[constant]] = cholesky(Symmetric(inv(block[constant, constant]))).U
            push!(prior, rows)
        end
    end
    !isempty(stochastic) && isempty(state_columns) && throw(ArgumentError(
        "solve!: SRIF maps each finished interval of a stochastic quantity into the epoch state, so the state of " *
        "the spacecraft it acts on must be estimated; vary the state too"))
    return _SrifModel(n, stochastic, isempty(prior) ? zeros(0, n) : reduce(vcat, prior), state_columns, spacecraft, is_stochastic,
                      _od_kept_columns(svs, layout))
end

# The a priori misfit of the estimate y: the a priori rows, and every interval's departure from
# the Gauss-Markov model of the one before it, each about the a priori values.
function _srif_misfit(s::_SrifModel, x_ap, y)
    d = y - x_ap
    total = sum(abs2, s.prior_rows * d)
    for q in s.stochastic, k in 1:length(q.columns) - 1
        m, Rw = _gm_step(q, k)
        total += sum(abs2, Rw * (d[q.columns[k + 1]] - m .* d[q.columns[k]]))
    end
    return total
end
_srif_has_prior(s::_SrifModel) = size(s.prior_rows, 1) > 0 || !isempty(s.stochastic)

# The information array [R z] with new rows [A b] folded in by Householder triangularization.
function _srif_update(R, z, A, b)
    na = size(R, 2)
    F = qr([R z; A b])
    T = Matrix(F.R)
    out = zeros(na, na + 1)
    r = min(size(T, 1), na)
    out[1:r, :] = T[1:r, :]
    return out[:, 1:na], out[:, na + 1]
end

# One finished interval of a stochastic quantity, as the smoother reads it back: its rows of the
# triangularized array, the columns those rows also name, the map into the epoch state, and the
# offset of its noise in the smoother's covariance factor.
struct _SrifRetired
    columns :: Vector{Int}
    Rp      :: Matrix{Float64}
    Rrest   :: Matrix{Float64}
    zp      :: Vector{Float64}
    rest    :: Vector{Int}
    Ψ       :: Matrix{Float64}
end

"""
    _srif_correction(s, td, rows, res, σ, used, x, x_ap, order, times) -> (δ, P, removed)

The correction to the whole estimate from the epoch-state SRIF and smoother over the records,
taken in `order`, which is time order by `times` (each record's TT days from J2000), with the rows and residuals on the reference trajectory `td`. `P`
is the smoothed covariance of the corrected estimate, and `removed` the columns no record and no a
priori informs, which keep their value.
"""
function _srif_correction(s::_SrifModel, td, rows, res, σ, used, x, x_ap, order, times)
    n = s.n
    has_prior = [any(!=(0.0), view(s.prior_rows, :, c)) for c in 1:n]
    informed = [s.is_stochastic[c] || has_prior[c] || any(k -> used[k] && rows[k, c] != 0.0, 1:length(used)) for c in 1:n]
    removed = findall(!, informed)
    length(removed) == n && throw(ArgumentError(
        "solve!: no estimated parameter is informed by a used record or a prior; loosen the editing or give the variables a covariance"))
    for c in reduce(vcat, s.state_columns; init = Int[])
        informed[c] || isempty(s.stochastic) || throw(ArgumentError(
            "solve!: an estimated epoch state is informed by no record and no a priori, so the intervals of the stochastic " *
            "quantities cannot be mapped into it; give the state a covariance"))
    end

    # The columns the filter carries: everything constant, and the first interval of each
    # stochastic quantity.
    current = ones(Int, length(s.stochastic))
    active = [c for c in 1:n if informed[c] && !s.is_stochastic[c]]
    for q in s.stochastic
        append!(active, q.columns[1])
    end
    R = zeros(length(active), length(active)); z = zeros(length(active))
    # The a priori rows: a removed column has none, and no interval after the first is in them.
    R, z = _srif_update(R, z, s.prior_rows[:, active], s.prior_rows * (x_ap - x))

    retired = _SrifRetired[]
    states = reduce(vcat, s.state_columns; init = Int[])
    buffer_A = Vector{Vector{Float64}}(); buffer_b = Float64[]
    function flush!()
        isempty(buffer_b) && return
        R, z = _srif_update(R, z, reduce(vcat, (a' for a in buffer_A)), buffer_b)
        empty!(buffer_A); empty!(buffer_b)
    end

    # The colored-noise time update of stochastic quantity i from its interval k to k + 1. After the
    # last record nothing depends on the epoch state any more, so an interval retired there maps
    # into it with Ψ = 0, and the trajectory need not reach its start.
    function retire!(i; after_data = false)
        flush!()
        q = s.stochastic[i]; k = current[i]
        old, new = q.columns[k], q.columns[k + 1]
        tb = q.starts[k + 1]
        Ψ = zeros(length(states), length(old))
        if !after_data
            Φ = zeros(length(states), length(states)); Γ = zeros(length(states), length(old))
            for (j, sc) in enumerate(s.spacecraft)
                S = sensitivity(td, sc, tb; side = :before)
                Φ[6j - 5:6j, :] = S[:, s.kept[states]]
                Γ[6j - 5:6j, :] = S[:, s.kept[old]]
            end
            Ψ = Φ \ Γ
        end
        ia = [findfirst(==(c), active) for c in states]
        ip = [findfirst(==(c), active) for c in old]
        R[:, ip] .-= R[:, ia] * Ψ
        others = [j for j in eachindex(active) if !(j in ip)]
        m, Rw = _gm_step(q, k)
        ap = length(old); no = length(others); an = length(new)
        rhs = -Rw * ((x[new] - x_ap[new]) - m .* (x[old] - x_ap[old]))
        M = [(-m .* Rw)        zeros(ap, no)   Rw              rhs;
             R[:, ip]          R[:, others]    zeros(length(active), an) z]
        T = Matrix(qr(M).R)
        rest = vcat(active[others], new)
        push!(retired, _SrifRetired(old, T[1:ap, 1:ap], T[1:ap, ap + 1:ap + no + an], T[1:ap, end], rest, Ψ))
        R = T[ap + 1:end, ap + 1:end - 1]; z = T[ap + 1:end, end]
        active = rest
        current[i] = k + 1
        return nothing
    end

    # The next interval start of any stochastic quantity, in time order.
    function next_start()
        best, which = Inf, 0
        for (i, q) in enumerate(s.stochastic)
            current[i] < length(q.columns) || continue
            o = _od_order(q.starts[current[i] + 1])
            o < best && ((best, which) = (o, i))
        end
        return best, which
    end


    # The records in time order, each after every interval start at or before it.
    for k in order
        used[k] || continue
        while true
            o, i = next_start()
            (i == 0 || o > times[k]) && break
            retire!(i)
        end
        push!(buffer_A, rows[k, active] ./ σ[k]); push!(buffer_b, res[k] / σ[k])
        length(buffer_b) >= 256 && flush!()
    end
    # Intervals no record reached are still carried forward, so each has its smoothed value.
    while (i = next_start()[2]) != 0
        retire!(i; after_data = true)
    end
    flush!()

    # The smoother. The last array gives the final carried columns; each retired interval is then
    # recovered from its rows, and its effect taken back out of the epoch state. The covariance is
    # carried as a factor S, every column's error a combination of independent unit noises, so
    # P = S Sᵀ (Bierman's square root information smoother).
    any(d -> abs(d) < 1e-300, diag(R)) && throw(ArgumentError(
        "solve!: the information array is singular, so no correction can be solved for; the data do not determine " *
        "the parameters. Give the parameters an a priori covariance"))
    na = length(active)
    noise = na + sum((length(r.columns) for r in retired); init = 0)
    δ = zeros(n); S = zeros(n, noise)
    Rinv = inv(UpperTriangular(R))
    δ[active] = Rinv * z
    S[active, 1:na] = Rinv
    offset = na
    for r in Iterators.reverse(retired)
        Rp_inv = inv(UpperTriangular(r.Rp))
        p = Rp_inv * (r.zp - r.Rrest * δ[r.rest])
        Sp = -(Rp_inv * (r.Rrest * S[r.rest, :]))
        Sp[:, offset + 1:offset + length(r.columns)] .-= Rp_inv
        offset += length(r.columns)
        δ[states] .-= r.Ψ * p
        S[states, :] .-= r.Ψ * Sp
        δ[r.columns] = p
        S[r.columns, :] = Sp
    end
    P = S * S'
    return δ, (P + P') / 2, removed
end

_od_correction(s::_SrifModel, W0, x_ap, x, rows, res, σ, used, td, order, times) =
    _srif_correction(s, td, rows, res, σ, used, x, x_ap, order, times)

"""
    SRIFFit

What an `SRIF` solve returns. Its fields are [`BatchFit`](@ref)'s: the estimate at the epoch, every
interval of a stochastic quantity included and labelled by its interval, with the smoothed
covariance, the residual and use of every record, and the history of each iteration.
"""
struct SRIFFit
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

Base.show(io::IO, fit::SRIFFit) = _od_summary(io, fit, _od_batch_title("SRIF", fit))
