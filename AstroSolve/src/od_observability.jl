# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# What the data say about each estimated parameter, apart from the a priori: how well the used
# records alone determine it, the directions they carry no information on at all, and the
# directions on which they carry less than the a priori. All of it comes from the information the
# used records carry, D = Σ Hᵀ H / σ² on the last iteration, and the a priori information W0; there
# is no threshold of judgement in it, only the precision of the arithmetic.

"""
    Observability

What the used records of a Batch or SRIF fit determine, apart from the a priori (a fit's
`observability`).

# Fields
- `data_sigma::Vector{Float64}`: each parameter's standard deviation from the records alone, every
  other parameter free and no a priori; `Inf` where the records do not determine it.
- `unobservable::Vector{Vector{Float64}}`: the directions the records carry no information on, one
  weight per parameter, in units of each parameter's own scale in the data.
- `weakly_observable::Vector{Vector{Float64}}`: the directions on which the records carry less
  information than the a priori, one weight per parameter in units of its a priori sigma.
- `ratio::Vector{Float64}`: for each weakly observable direction, the records' information over
  the a priori's, below 1.
"""
struct Observability
    data_sigma        :: Vector{Float64}
    unobservable      :: Vector{Vector{Float64}}
    weakly_observable :: Vector{Vector{Float64}}
    ratio             :: Vector{Float64}
end

# A direction with its largest weight positive and unit length.
function _od_direction(v)
    v = v / norm(v)
    return v[argmax(abs.(v))] < 0 ? -v : v
end

# A symmetric matrix's eigenvalues no larger than its size times the precision of its largest are
# zero: what the arithmetic cannot tell from zero.
_od_zero(λ) = λ .<= length(λ) * eps() * maximum(abs, λ; init = 0.0)

"""
    _od_observability(D, W0) -> Observability

From the information the used records carry, `D`, and the a priori information, `W0` (zero where
no prior was given).

Unobservable: a parameter no used record depends on (zero on the diagonal of `D`), and each
direction of `D` scaled to unit diagonal whose eigenvalue the arithmetic cannot tell from zero.
The records' sigma of a parameter is the square root of the diagonal of the inverse on the
directions they do inform, and `Inf` for a parameter in an unobservable direction.

Weakly observable: on the parameters with a prior, the records' information with the others free
(the Schur complement of `D`), against the prior's, as the eigenvalues of L⁻¹ D L⁻ᵀ with W0 = L Lᵀ.
An eigenvalue below 1 is a direction on which the records carry less than the a priori; one the
arithmetic cannot tell from zero is unobservable and listed there instead.
"""
function _od_observability(D, W0)
    n = size(D, 1)
    D = Symmetric((D + D') / 2)
    blind = [D[k, k] <= 0 for k in 1:n]
    seen = findall(!, blind)
    unobservable = [Float64.(1:n .== k) for k in findall(blind)]
    data_sigma = fill(Inf, n)
    if !isempty(seen)
        d = 1 ./ sqrt.(diag(D)[seen])
        λ, V = eigen(Symmetric(d .* D[seen, seen] .* d'))
        zero = _od_zero(λ)
        for j in findall(zero)
            v = zeros(n); v[seen] = V[:, j]                  # in units of each parameter's scale in the data
            push!(unobservable, _od_direction(v))
        end
        free = V[:, .!zero]
        inside = [norm(V[i, zero]) <= sqrt(eps()) for i in eachindex(seen)]
        for (i, k) in enumerate(seen)
            inside[i] || continue
            data_sigma[k] = d[i] * sqrt(sum(abs2.(free[i, :]) ./ λ[.!zero]))
        end
    end

    # A parameter in an unobservable direction is listed there; here it is free, as one without a prior.
    p = findall(k -> W0[k, k] > 0 && isfinite(data_sigma[k]), 1:n)
    q = setdiff(1:n, p)
    weak = Vector{Float64}[]; ratio = Float64[]
    if !isempty(p)
        Dp = isempty(q) ? Matrix(D[p, p]) : D[p, p] - D[p, q] * pinv(Matrix(D[q, q])) * D[q, p]
        L = cholesky(Symmetric(W0[p, p])).L
        μ, U = eigen(Symmetric(L \ (Dp / L')))
        σ_ap = sqrt.(diag(inv(Symmetric(W0[p, p]))))
        for j in sortperm(μ)
            μ[j] >= 1 && continue
            v = zeros(n); v[p] = (L' \ U[:, j]) ./ σ_ap      # in units of each a priori sigma
            push!(weak, _od_direction(v)); push!(ratio, max(μ[j], 0.0))   # rounding can leave a zero just below it
        end
    end
    return Observability(data_sigma, unobservable, weak, ratio)
end

# A direction in words: its parameters by weight, largest first, those under a tenth left out; a
# single parameter by its name alone.
function _od_direction_text(v, labels; most = 4)
    k = sort(findall(w -> abs(w) >= 0.1, v); by = i -> -abs(v[i]))
    length(k) == 1 && return labels[only(k)]
    terms = String[]
    for (j, i) in enumerate(first(k, most))
        w = @sprintf("%.2f", abs(v[i]))
        push!(terms, j == 1 ? (v[i] < 0 ? "−" : "") * w * " " * labels[i] : (v[i] < 0 ? "− " : "+ ") * w * " " * labels[i])
    end
    length(k) > most && push!(terms, "+ $(length(k) - most) more")
    return join(terms, " ")
end

_od_ratio_text(r) = "data " * @sprintf("%.2g", r) * " of the a priori"

# The two lists, each under its heading when it has anything, at most `most` lines each, with the
# count of the rest.
function _od_observability_lines(io, ob::Observability, labels; indent = "  ", most = typemax(Int))
    blind_reason(v) = count(w -> abs(w) >= 0.1, v) == 1 ? "no used record depends on it" : "the data cannot see this combination"
    sections = (("Unobservable solve-fors:", ob.unobservable, blind_reason.(ob.unobservable)),
                ("Weakly observable solve-fors:", ob.weakly_observable, _od_ratio_text.(ob.ratio)))
    for (heading, directions, why) in sections
        isempty(directions) && continue
        println(io)
        println(io, indent, heading)
        shown = 1:min(most, length(directions))
        lines = [(_od_direction_text(directions[j], labels), why[j]) for j in shown]
        w = maximum(l -> length(first(l)), lines)
        foreach(l -> println(io, indent, "  ", rpad(l[1], w), "   ", l[2]), lines)
        length(directions) > most && println(io, indent, "  and ", length(directions) - most, " more")
    end
end
