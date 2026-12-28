# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

"""
    JacobianConfig(; partial_y = false, partial_p = ModelVariable[])

Select the state and parameter derivatives to compute. Allocate their storage separately with
[`JacobianResult`](@ref).

# Fields
- `partial_y::Bool`                     — request df/dy (n×n state Jacobian)
- `partial_p::Vector{ModelVariable}`    — list of parameter variables to differentiate
"""
struct JacobianConfig
    partial_y::Bool
    partial_p::Vector{ModelVariable}

    function JacobianConfig(; partial_y::Bool = false, partial_p = ModelVariable[])
        return new(partial_y, collect(ModelVariable, partial_p))
    end
end

# ---------------------------------------------------------------------------
# DispatchPlan — built once at JacobianResult construction via hasmethod.
# Encodes which force types have registered analytic state_jac! / param_jac!
# methods.  Checked at setup time so the inner ODE loop is branch-free.
# ---------------------------------------------------------------------------

struct DispatchPlan
    analytic_state::Set{DataType}                 # force types with state_jac! defined
    analytic_param::Set{Tuple{DataType,DataType}} # (force_type, tag_type) pairs
    combined::Set{DataType}                       # force types with accel_and_jac! defined
end

function DispatchPlan(forces::ForceModel, cfg::JacobianConfig,
                      sc::Spacecraft, t_example)
    analytic_state = Set{DataType}()
    analytic_param = Set{Tuple{DataType,DataType}}()
    combined       = Set{DataType}()

    TT = typeof(t_example)
    TS = typeof(sc)

    for force in forces.forces
        FT = typeof(force)

        if cfg.partial_y
            if hasmethod(state_jac!,
                    Tuple{Matrix{Float64}, FT, TT, AbstractVector, TS})
                push!(analytic_state, FT)
            end
            if hasmethod(accel_and_jac!,
                    Tuple{AbstractVector, AbstractMatrix, FT, TT, AbstractVector, TS, Any})
                push!(combined, FT)
            end
        end

        for mv in cfg.partial_p
            GT = typeof(mv.tag)
            # A scalar parameter's method takes a 6-vector; a vector parameter's a 6 × width matrix.
            if hasmethod(param_jac!, Tuple{Vector{Float64}, FT, GT, TT, AbstractVector, TS}) ||
               hasmethod(param_jac!, Tuple{Matrix{Float64}, FT, GT, TT, AbstractVector, TS})
                push!(analytic_param, (FT, GT))
            end
        end
    end

    return DispatchPlan(analytic_state, analytic_param, combined)
end

"""
    JacobianResult

Reusable storage for the derivatives requested by a `JacobianConfig`. Allocate it with
`JacobianResult(cfg; n_state, forces, sc, t_example)`, then pass it to `eval_jacobian!` for
each evaluation.

Available derivative methods are identified when the result is constructed. The stored plan
selects registered methods or differentiation fallbacks during evaluation.

# Fields
- `config::JacobianConfig`
- `partial_y::Matrix{Float64}`                       — df/dy (n×n)
- `partial_p::Dict{ModelVariable, Array{Float64}}`   — df/dp_i per variable: a vector of length n
  for a scalar parameter, an n × width matrix for a vector one
- `plan::DispatchPlan`                               — analytic vs. AD routing
- `context::ForceContext`                            — shared epoch, rotations and ephemeris for
  callers that do not pass their own
"""
struct JacobianResult
    config::JacobianConfig
    partial_y::Matrix{Float64}
    partial_p::Dict{ModelVariable, Array{Float64}}
    plan::DispatchPlan
    context::ForceContext
end

# A parameter's width: the length of its value. A scalar parameter's partial is a vector, which
# every force's analytic method was written for; a vector parameter's is a matrix with one column
# per component.
_param_width(mv::ModelVariable) = length(get_field(mv))
_param_buffer(mv::ModelVariable, n_state) = (w = _param_width(mv); w == 1 ? zeros(n_state) : zeros(n_state, w))

"""
    JacobianResult(cfg; n_state, forces, sc, t_example) -> JacobianResult

Allocate a `JacobianResult` and work out which partial each force contributes. Call it once at
problem setup and reuse the result by passing it to `eval_jacobian!`, which then evaluates into
the buffers rather than allocating new ones.
"""
function JacobianResult(cfg::JacobianConfig;
                         n_state::Int,
                         forces::ForceModel,
                         sc::Spacecraft,
                         t_example)
    partial_y = cfg.partial_y ? zeros(n_state, n_state) :
                                Matrix{Float64}(undef, 0, 0)
    partial_p = Dict{ModelVariable, Array{Float64}}(
        mv => _param_buffer(mv, n_state) for mv in cfg.partial_p)
    plan = DispatchPlan(forces, cfg, sc, t_example)
    return JacobianResult(cfg, partial_y, partial_p, plan, ForceContext())
end

# ---------------------------------------------------------------------------
# AD fallbacks — called when no analytic method is registered
# ---------------------------------------------------------------------------

# State fallback: ForwardDiff.jacobian on accel_eval! for this force only. The context depends on
# the epoch alone, so the dual numbers in the state leave it valid.
function _state_jac_ad!(out, force, t, y::AbstractVector, sc::Spacecraft, params = [])
    f_ = y_ -> begin
        acc = zeros(eltype(y_), length(y_))
        accel_eval!(force, t, y_, acc, sc, params)
        acc
    end
    out .+= ForwardDiff.jacobian(f_, y)
    return nothing
end

# Param fallback: central FD on accel_eval! for this force/tag pair only.
# Used when no param_jac! method is registered and no kernel is available to
# inject a Dual.  Correct but approximate — register param_jac! for production.
# A vector parameter is differenced one component at a time, into the matrix's columns.
function _param_jac_fd!(out, force, mv::ModelVariable, t, y::AbstractVector,
                         sc::Spacecraft, params = [])
    accel() = (acc = zeros(length(y)); accel_eval!(force, t, y, acc, sc, params); acc)
    if out isa AbstractVector
        out .+= _central_difference(accel, mv.model, mv.tag)
    else
        for j in 1:size(out, 2)
            out[:, j] .+= _central_difference(accel, mv.model, mv.tag, j)
        end
    end
    return nothing
end

# Central difference of `f()` with respect to the scalar field `tag` on `model`, or to component
# `j` of a vector field. The one implementation behind the parameter-Jacobian fallback and
# `fd_differentiate_wrt`.
#
# h = cbrt(eps) · max(1, |p₀|) balances truncation against round-off for a second-order central
# difference on a well-scaled parameter. The field is restored in `finally`, so a model that
# throws mid-evaluation does not leave the caller's model perturbed by h.
function _central_difference(f, model, tag::AbstractVarTag, j::Union{Nothing,Int} = nothing)
    p0 = get_field(model, tag)
    put!(v) = _write_field!(model, tag, v)
    x0 = j === nothing ? p0 : p0[j]
    h  = cbrt(eps(Float64)) * max(1.0, abs(x0))
    shifted(δ) = j === nothing ? p0 + δ : (p = copy(p0); p[j] += δ; p)
    try
        put!(shifted(h));   f_plus  = f()
        put!(shifted(-h));  f_minus = f()
        return (f_plus .- f_minus) ./ (2h)
    finally
        put!(p0)
    end
end

# Mass has no public setter, because with tanks a total would not say which one changed. A
# difference only needs the total that the forces read, and puts it back.
_write_field!(model, tag, v) = set_field!(model, tag, v)
_write_field!(sc::Spacecraft, ::Mass, v) = setfield!(sc, :mass, oftype(total_mass(sc), v))

# ---------------------------------------------------------------------------
# eval_jacobian! — primary in-place entry point
# ---------------------------------------------------------------------------

"""
    eval_jacobian!(result, forces, y, sc, t[, params]) -> result

In-place Jacobian evaluation.  For each force:
  • Calls `state_jac!`  if registered (analytic), else `ForwardDiff.jacobian`.
  • Calls `param_jac!`  if registered (analytic), else central-FD fallback.

Available methods are identified when `JacobianResult` is constructed. The result arrays are
reused; the automatic-differentiation and finite-difference fallbacks still allocate on each call.

Every force is evaluated with one shared `ForceContext`, so the epoch conversion, body rotations
and ephemeris positions at `t` are computed once for the whole Jacobian. A caller that already
holds a context reset to `t`, as the right-hand side of a propagation does, passes it in
`params` (a named tuple with a `context` field) and the Jacobian reuses what the accelerations
computed; otherwise the result's own context is reset to `t`.
"""
function eval_jacobian!(result::JacobianResult, fm::ForceModel,
                         y::AbstractVector, sc::Spacecraft, t, params = nothing)
    params = _start_jacobian!(result, t, params)
    for force in fm.forces
        _state_partials!(result, force, t, y, sc, params)
        _param_partials!(result, force, t, y, sc, params)
    end
    return _finish_jacobian!(result)
end

"""
    eval_accel_and_jacobian!(acc, result, forces, y, sc, t[, params]) -> result

The state derivative into `acc`, assembled as `propagate!` assembles it (the velocity, then the
forces' accelerations summed), and the Jacobian into `result`, in one pass over the forces. A force
with an [`accel_and_jac!`](@ref) method is evaluated once for both; any other by `accel_eval!` and
then its Jacobian route, exactly as `eval_jacobian!` takes it. For the right-hand side of a
variational propagation, which needs both at every stage. `params` as for `eval_jacobian!`.
"""
function eval_accel_and_jacobian!(acc::AbstractVector, result::JacobianResult, fm::ForceModel,
                                  y::AbstractVector, sc::Spacecraft, t, params = nothing)
    params = _start_jacobian!(result, t, params)
    fill!(acc, 0.0)
    acc[1:3] .= y[4:6]
    one = zeros(eltype(acc), length(acc))
    for force in fm.forces
        fill!(one, 0.0)
        tf = _piece_time(force, t, params)
        if result.config.partial_y && typeof(force) in result.plan.combined
            accel_and_jac!(one, result.partial_y, force, tf, y, sc, params)
        else
            accel_eval!(force, tf, y, one, sc, params)
            _state_partials!(result, force, tf, y, sc, params)
        end
        _param_partials!(result, force, tf, y, sc, params)
        acc[4:6] .+= one[4:6]
    end
    return _finish_jacobian!(result)
end

# The context for one evaluation at t, the caller's or the result's own reset to t; the buffers
# cleared.
function _start_jacobian!(result::JacobianResult, t, params)
    if params === nothing
        _reset!(result.context, t)
        params = (context = result.context,)
    end
    result.config.partial_y && fill!(result.partial_y, 0.0)
    for mv in result.config.partial_p
        fill!(result.partial_p[mv], 0.0)
    end
    return params
end

# A = ∂f/∂y from one force: its state_jac! when it has one, else ForwardDiff through accel_eval!.
function _state_partials!(result::JacobianResult, force, t, y, sc, params)
    result.config.partial_y || return nothing
    if typeof(force) in result.plan.analytic_state
        _state_jac_ctx!(result.partial_y, force, t, y, sc, params)
    else
        _state_jac_ad!(result.partial_y, force, t, y, sc, params)
    end
    return nothing
end

# B_i = ∂f/∂p_i from one force: its param_jac! for the tag when it has one, else central differences.
# A parameter that belongs to a force, such as an empirical acceleration's coefficients, moves that
# force alone; another force of the same type in the model has its own parameter and contributes
# nothing here. A parameter of a spacecraft or a body can move several forces.
function _param_partials!(result::JacobianResult, force, t, y, sc, params)
    FT = typeof(force)
    for mv in result.config.partial_p
        mv.model isa OrbitODE && mv.model !== force && continue
        out = result.partial_p[mv]
        if (FT, typeof(mv.tag)) in result.plan.analytic_param
            _param_jac_of!(out, force, mv.model, mv.tag, t, y, sc, params)
        else
            _param_jac_fd!(out, force, mv, t, y, sc, params)
        end
    end
    return nothing
end

# Each force's contribution, analytic or AD, carries the kinematic rows ṙ = v as well as its
# acceleration, so summing N forces would give ∂ṙ/∂v = N·I and ∂ṙ/∂p = N·0. The kinematics appear
# once in the dynamics, so they are written once here.
function _finish_jacobian!(result::JacobianResult)
    if result.config.partial_y
        result.partial_y[1:3, :] .= 0.0
        for i in 1:3
            result.partial_y[i, i + 3] = 1.0
        end
    end
    for mv in result.config.partial_p
        B = result.partial_p[mv]
        B isa AbstractVector ? (B[1:3] .= 0.0) : (B[1:3, :] .= 0.0)
    end
    return result
end

"""
    eval_jacobian(cfg, forces, y, sc, t; n_state) -> JacobianResult

Allocating convenience wrapper.  For REPL use and tests.
"""
function eval_jacobian(cfg::JacobianConfig, fm::ForceModel,
                        y::AbstractVector, sc::Spacecraft, t;
                        n_state::Int = length(y))
    result = JacobianResult(cfg; n_state = n_state, forces = fm,
                             sc = sc, t_example = t)
    eval_jacobian!(result, fm, y, sc, t)
    return result
end

# ---------------------------------------------------------------------------
# fd_differentiate_wrt — AstroProp-level FD oracle for testing
# ---------------------------------------------------------------------------

function _eval_all!(fm::OrbitODE, t, y, acc, sc, params = [])
    fill!(acc, 0.0)
    accel_eval!(fm, t, y, acc, sc, params)
end

# Accelerations summed and kinematics written once, as `propagate!` assembles them. Each force's
# `accel_eval!` overwrites the rows it writes, so calling them into one buffer keeps only the last.
# `params` may carry a ForceContext already reset to `t`; see force_context.jl.
function _eval_all!(fm::ForceModel, t, y, acc, sc, params = [])
    fill!(acc, 0.0)
    acc[1:3] .= y[4:6]
    one = zeros(eltype(acc), length(acc))
    for force in fm.forces
        fill!(one, 0.0)
        accel_eval!(force, _piece_time(force, t, params), y, one, sc, params)
        acc[4:6] .+= one[4:6]
    end
    return acc
end

"""
    fd_differentiate_wrt(rhs_fn, model, tag::AbstractVarTag) -> Vector{Float64}
    fd_differentiate_wrt(fm, model, tag::AbstractVarTag, y, sc::Spacecraft, t) -> Vector{Float64}

Central finite-difference derivative with respect to the scalar field on `model` identified by
`tag`, used as an oracle for checking an analytic `param_jac!` method.

The first form differentiates a zero-argument closure `rhs_fn`. The second differentiates the
total acceleration of force model `fm` (a `ForceModel` or `OrbitODE`) at state `y` [km, km/s] and
epoch `t` for spacecraft `sc`.

# Arguments
- `rhs_fn`: Zero-argument closure returning the quantity to differentiate, as a vector.
- `fm`: Force model whose acceleration is differentiated.
- `model`: The object owning the field, such as a `CelestialBody` for `Mu()`.
- `tag`: Tag identifying the field.
- `y`: Cartesian state [km, km/s].
- `sc`: Spacecraft the forces act on.
- `t`: Epoch of the evaluation.

# Notes
The field is perturbed by h = cbrt(eps) · max(1, |p₀|) either side and restored afterwards, also
when the evaluation throws. `model` must have `get_field` and `set_field!` methods for `tag`.

# Returns
The derivative as a vector, the length of `rhs_fn()` or of `y`.

# Examples
```julia
using AstroProp, AstroUniverse
phobos = CelestialBody(name = "Phobos", mu = 7.11e-4, equatorial_radius = 11.08, naifid = 401)
fd_differentiate_wrt(() -> [2.0 * phobos.mu], phobos, Mu())    # ≈ [2.0]
```
"""
fd_differentiate_wrt(rhs_fn, model, tag::AbstractVarTag) = _central_difference(rhs_fn, model, tag)

function fd_differentiate_wrt(fm, model, tag::AbstractVarTag,
                               y::AbstractVector, sc::Spacecraft, t)
    return _central_difference(model, tag) do
        acc = zeros(length(y))
        _eval_all!(fm, t, y, acc, sc)
        acc
    end
end
