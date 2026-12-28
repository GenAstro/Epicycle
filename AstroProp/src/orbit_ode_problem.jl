# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

"""
    STMConfig(; Φ = false, S_p = ModelVariable[])

Select the state transition matrix and parameter sensitivities to propagate alongside an orbit.

# Fields
- `Φ::Bool` — propagate the 6×6 state transition matrix Φ = ∂y(t_f)/∂y(t_0)
- `S_p::Vector{ModelVariable}` — propagate ∂y(t_f)/∂p_i for each listed variable

# Augmented ODE
The propagated state is `z = [y(6); vec(Φ)(36); S_p_1(6); ...; S_p_n(6)]`
with augmented dynamics:
    ẏ       = f(y, t)
    Φ̇       = A·Φ           where A = ∂f/∂y
    Ṡ_p_i   = A·S_p_i + B_i  where B_i = ∂f/∂p_i

A and B_i are evaluated at each ODE step using the `JacobianConfig` machinery.
"""
struct STMConfig
    Φ::Bool
    S_p::Vector{ModelVariable}

    function STMConfig(; Φ::Bool = false, S_p = [])
        return new(Φ, collect(ModelVariable, S_p))
    end
end

"""
    OrbitODEProblem(prop, sc; duration_s, stm = nothing, dense = false)

Define a fixed-duration orbit propagation, optionally with a state transition matrix and
parameter sensitivities. `solve(prob)` returns a `PropagationResult` without changing the input
spacecraft's state or epoch. This interface does not take `StopAt` conditions.

# Fields
- `prop::OrbitPropagator`
- `sc::Spacecraft`
- `duration_s::Float64` — propagation duration [s], from the spacecraft's epoch, in the time
  scale the orbit is integrated in: TT about the Earth, TDB about any other body, as
  `propagate!` integrates
- `stm::Union{STMConfig, Nothing}`
- `dense::Bool` — retain the numerical solution in `PropagationResult.sol` for interpolation
  after the solve. Default `false`; set it to `true` to query the trajectory between saved steps.

# Example
```julia
prob   = OrbitODEProblem(prop, sc, duration_s=5400.0, stm=stm_cfg)
result = solve(prob)
```
"""
struct OrbitODEProblem
    prop::OrbitPropagator
    sc::Spacecraft
    duration_s::Float64
    stm::Union{STMConfig, Nothing}
    dense::Bool

    function OrbitODEProblem(prop::OrbitPropagator, sc::Spacecraft;
                              duration_s::Real, stm = nothing,
                              dense::Bool = false)
        return new(prop, sc, Float64(duration_s), stm, dense)
    end
end

"""
    PropagationResult

The final state, requested sensitivities and optional dense solution returned by
`solve(OrbitODEProblem(...))`. State and sensitivity arrays use the result's numeric type `T`.

# Fields
- `y_final::Vector{T}` — state at t_f, in the spacecraft's coordinate system
- `Φ::Union{Matrix{T}, Nothing}` — STM (nothing if not requested)
- `S_p::Dict{ModelVariable, Vector{T}}` — parameter sensitivities
- `sol::Any` - the raw `ODESolution` if `prob.dense == true`, otherwise `nothing`. Its times
  are elapsed seconds and its states are in the integration frame. With sensitivities enabled,
  the raw solution also contains the augmented sensitivity components.
"""
struct PropagationResult{T<:Real}
    y_final::Vector{T}
    Φ::Union{Matrix{T}, Nothing}
    S_p::Dict{ModelVariable, Vector{T}}
    sol::Any
end

# Backward-compatible 3-arg constructor (no dense solution).
PropagationResult(y_final::Vector{T},
                  Φ::Union{Matrix{T}, Nothing},
                  S_p::Dict{ModelVariable, Vector{T}}) where {T<:Real} =
    PropagationResult{T}(y_final, Φ, S_p, nothing)

# ---------------------------------------------------------------------------
# solve  (extends CommonSolve.solve via the import in AstroProp.jl)
# ---------------------------------------------------------------------------

"""
    solve(prob::OrbitODEProblem) -> PropagationResult

Integrate the orbit ODE and, if `prob.stm` is set, the augmented sensitivity
equations alongside it.

The state is integrated in the force model's frame, its central body with ICRF
axes, from the spacecraft's epoch on the dynamical scale (TT for the Earth, TDB
otherwise). `y_final` is returned in the spacecraft's own coordinate system. A
spacecraft held in another frame may differ from the integration frame by its
origin only when an STM or sensitivities are requested, and not at all when
`dense = true`; otherwise this throws an `ArgumentError`.

The plain-propagation path (no STM) is a thin wrapper around the ODE solver.
The augmented path propagates `z = [y; vec(Φ); S_p_1; ...; S_p_n]` with a
single ODE solve; A and B_i blocks are recomputed at each step via
`eval_jacobian!` using the pre-allocated `JacobianResult`.
"""
function solve(prob::OrbitODEProblem)
    sc          = prob.sc
    prop        = prob.prop
    cs          = _integration_frame(prop.forces, sc)
    _check_problem_frame(prob, cs)
    # Cartesian position and velocity in the integration frame, whatever representation and
    # coordinate system the spacecraft stores, since the force models integrate [r; v] there.
    y0          = collect(_posvel_in(sc, cs))
    tspan       = (0.0, prob.duration_s)
    # TT about the Earth, TDB about any other body, as propagate! integrates. The spacecraft's own
    # scale, usually UTC, is not uniform across a leap second and is not the dynamics' time.
    start_epoch = _start_epoch(prop.forces, sc)

    result = prob.stm === nothing ? _plain_solve(prob, y0, tspan, start_epoch) :
                                    _augmented_solve(prob, y0, tspan, start_epoch)
    _same_frame(cs, sc.coord_sys) && return result

    # Back into the spacecraft's coordinate system. `_check_problem_frame` has allowed only an
    # origin change here, which leaves Φ and the sensitivities as they are: the offset between the
    # two origins depends on time alone.
    tf = Coordinate(result.y_final, cs, _epoch_at(start_epoch, prob.duration_s))
    y_final = to_vector(CartesianState(tf, sc.coord_sys))
    return PropagationResult(convert(typeof(result.y_final), y_final), result.Φ, result.S_p, result.sol)
end

# What `solve` can hand back when the spacecraft is held in another frame than the integration
# frame. Its final state converts; the dense solution is the integrator's own and would be read as
# the spacecraft's, and the STM and sensitivities carry over only when the axes agree.
function _check_problem_frame(prob::OrbitODEProblem, cs)
    own = prob.sc.coord_sys
    _same_frame(cs, own) && return nothing
    prob.dense && throw(ArgumentError(
        "OrbitODEProblem: `dense = true` needs the spacecraft in the integration frame, " *
        "$(_frame_name(cs)); it is held in $(_frame_name(own))."))
    prob.stm !== nothing && !_icrf_axes(own.axes) && throw(ArgumentError(
        "OrbitODEProblem: an STM or sensitivities need the spacecraft in ICRF axes; it is held " *
        "in $(_frame_name(own)). Convert the spacecraft to $(_frame_name(cs)) first."))
    return nothing
end

_frame_name(cs) = string(_origin_name(cs.origin), " ", nameof(typeof(cs.axes)))
_origin_name(o) = hasproperty(o, :name) ? o.name : string(o)

# Plain propagation, no STM: a thin wrapper around the ODE solver.
function _plain_solve(prob::OrbitODEProblem, y0, tspan, start_epoch)
    sc    = prob.sc
    prop  = prob.prop
    integ = prop.integ

    params = (context = ForceContext(),)
    function plain_rhs!(dy, y, _p, t_rel)
        t = start_epoch + t_rel / 86400.0
        _reset!(params.context, t)
        _eval_all!(prop.forces, t, y, dy, sc, params)   # accelerations summed across forces
    end

    ode = ODEProblem(plain_rhs!, y0, tspan)
    sol = CommonSolve.solve(ode, integ.integrator;
                                callback = _with_callback(_kink_callback(prop.forces, start_epoch, (1:6,)), _piece_callback(prop.forces, params.context, start_epoch, tspan...)),
                                tstops = _breakpoints_between(prop.forces, start_epoch, tspan...),
                                reltol = integ.reltol,
                                abstol = integ.abstol,
                                save_everystep = prob.dense,
                                dense          = prob.dense)
    _check_integration(sol, start_epoch, sc.name)
    u = sol.u[end]
    return PropagationResult{eltype(u)}(u, nothing,
                                        Dict{ModelVariable, Vector{eltype(u)}}(),
                                        prob.dense ? sol : nothing)
end

function _augmented_solve(prob::OrbitODEProblem, y0, tspan, start_epoch)
    stm    = prob.stm
    prop   = prob.prop
    sc     = prob.sc
    forces = prop.forces
    integ  = prop.integ
    n_y    = length(y0)          # 6
    n_p    = length(stm.S_p)
    all(mv -> _param_width(mv) == 1, stm.S_p) || throw(ArgumentError(
        "propagate! carries the sensitivity to scalar parameters; a vector parameter is integrated by TrajectoryData"))
    n_Φ    = stm.Φ ? n_y^2 : 0
    n_aug  = n_y + n_Φ + n_y * n_p

    # Allocate the Jacobian result once and reuse it at every RHS call
    jac_cfg    = JacobianConfig(partial_y = stm.Φ || n_p > 0,
                                 partial_p = stm.S_p)
    jac_result = JacobianResult(jac_cfg; n_state = n_y,
                                 forces = forces, sc = sc,
                                 t_example = start_epoch)

    # Augmented initial condition: z = [y0; vec(I₆); zeros(6*n_p)]
    z0 = zeros(n_aug)
    z0[1:n_y] .= y0
    if stm.Φ
        for i in 1:n_y
            z0[n_y + (i-1)*n_y + i] = 1.0   # Φ(t0) = I, column-major
        end
    end

    params = (context = ForceContext(),)
    function augmented_rhs!(dz, z, _p, t_rel)
        t = start_epoch + t_rel / 86400.0
        y = @view z[1:n_y]

        # Nominal dynamics
        dy = @view dz[1:n_y]
        _reset!(params.context, t)
        # Accelerations summed across forces, and the Jacobian blocks A = ∂f/∂y and B_i = ∂f/∂p_i,
        # in one pass: a force that shares work between the two is evaluated once.
        eval_accel_and_jacobian!(dy, jac_result, forces, y, sc, t, params)
        A = jac_result.partial_y   # 6×6

        # Φ̇ = A·Φ
        if stm.Φ
            Φ_view  = reshape(@view(z[(n_y+1):(n_y+n_Φ)]),  n_y, n_y)
            dΦ_view = reshape(@view(dz[(n_y+1):(n_y+n_Φ)]), n_y, n_y)
            mul!(dΦ_view, A, Φ_view)
        end

        # Ṡ_p_i = A·S_p_i + B_i
        base = n_y + n_Φ
        for (i, mv) in enumerate(stm.S_p)
            idx  = (base + (i-1)*n_y + 1):(base + i*n_y)
            S_i  = @view  z[idx]
            dS_i = @view dz[idx]
            B_i  = jac_result.partial_p[mv]
            mul!(dS_i, A, S_i)
            dS_i .+= B_i
        end

        return nothing
    end

    ode = ODEProblem(augmented_rhs!, z0, tspan)
    sol = CommonSolve.solve(ode, integ.integrator;
                                callback = _with_callback(_kink_callback(forces, start_epoch, (1:6,)), _piece_callback(forces, params.context, start_epoch, tspan...)),
                                tstops = _breakpoints_between(forces, start_epoch, tspan...),
                                reltol = integ.reltol,
                                abstol = integ.abstol,
                                save_everystep = prob.dense,
                                dense          = prob.dense)
    _check_integration(sol, start_epoch, prob.sc.name)

    z_f     = sol.u[end]
    T       = eltype(z_f)
    y_final = z_f[1:n_y]

    Φ_result = stm.Φ ?
        reshape(z_f[(n_y+1):(n_y+n_Φ)], n_y, n_y) :
        nothing

    S_p_result = Dict{ModelVariable, Vector{T}}()
    base = n_y + n_Φ
    for (i, mv) in enumerate(stm.S_p)
        idx = (base + (i-1)*n_y + 1):(base + i*n_y)
        S_p_result[mv] = z_f[idx]
    end

    return PropagationResult{T}(y_final, Φ_result, S_p_result,
                                prob.dense ? sol : nothing)
end
