# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# TrajectoryLayout and TrajectoryData: the integrated motion of several spacecraft and its
# sensitivity to the varied quantities, across events.
#
# Truth is OrbitODEProblem for the states and state transition matrix of one spacecraft, finite
# differences of full propagations for every sensitivity column across a burn, and the geometry
# of the burn itself for the jump. A backward integration from a later initial time is checked
# against the same propagation run the other way, with the burn undone by hand.

using AstroProp
using AstroModels
using AstroManeuvers
using AstroCallbacks
using AstroStates
using AstroEpochs
using AstroUniverse
using AstroFrames
using EpicycleBase
using LinearAlgebra
using Test

const _TJ_T0 = Time("2020-10-20T12:00:00", UTC(), ISOT())
const _TJ_LEO = [6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]
const _TJ_MEO = [0.0, 26560.0, 0.0, -3.0, 0.0, 2.4]

_tj_leo(x = _TJ_LEO; c_d = 2.2, t = _TJ_T0) =
    Spacecraft(state = CartesianState(x), time = t, mass = 1000.0, name = "LEO",
               drag = SphericalDrag(c_d = c_d, drag_area = 10.0),
               srp = SphericalSRP(c_r = 1.8, srp_area = 10.0))
_tj_meo(x = _TJ_MEO; c_r = 1.3, t = _TJ_T0) =
    Spacecraft(state = CartesianState(x), time = t, mass = 1500.0, name = "MEO",
               srp = SphericalSRP(c_r = c_r, srp_area = 20.0))
_tj_integ() = IntegratorConfig(Vern9(); abstol = 1e-12, reltol = 1e-12, dt = 60.0)
_tj_zonal() = HarmonicGravity(earth; degree = 4, order = 0, model = Zonal())
_tj_third() = PointMassGravity(earth, (moon, sun); include_center = false)
_tj_srp()   = SolarRadiationPressure(earth; shadow = DualCone())
_tj_leo_prop() = OrbitPropagator(ForceModel(_tj_zonal(), _tj_third(),
                                            AtmosphericDrag(earth; model = Exponential()), _tj_srp()), _tj_integ())
_tj_meo_prop() = OrbitPropagator(ForceModel(_tj_zonal(), _tj_third(), _tj_srp()), _tj_integ())
_tj_meo_prop_no_srp() = OrbitPropagator(ForceModel(_tj_zonal(), _tj_third()), _tj_integ())

_tj_at(dt) = _TJ_T0.tt + dt / 86400.0
_tj_solve(prop, sc, dur; stm = nothing) = AstroProp.solve(OrbitODEProblem(prop, sc; duration_s = dur, stm = stm))
_tj_rel(a, b) = norm(a - b) / norm(b)
_tj_e(n, j, h) = (v = zeros(n); v[j] = h; v)
_tj_step(j) = j <= 3 ? 1e-3 : 1e-6

# Newer OrdinaryDiffEq holds a Verner method's `lazy` as Val{true}() where older versions hold a
# Bool. CI resolves the newer form and a local environment may hold the older one, so both are
# tested here: the installed methods as they are, and a stand-in built the newer way.
Base.@kwdef struct _ValLazyMethod{T, L}
    thread::T = :serial
    lazy::L = Val{true}()
end

@testset "the interpolant is made eager whichever form `lazy` takes" begin
    V = AstroProp.OrdinaryDiffEqVerner
    for M in (V.Vern6, V.Vern7, V.Vern8, V.Vern9)
        lazy = M()
        eager = AstroProp._eager(lazy)
        @test typeof(eager).name.wrapper === M
        @test !AstroProp._is_lazy(eager.lazy)
        @test typeof(eager.lazy) == (lazy.lazy isa Val ? Val{false} : Bool)
        @test all(getfield(eager, f) == getfield(lazy, f) for f in fieldnames(typeof(lazy)) if f !== :lazy)
        @test AstroProp._eager(eager) === eager          # already eager: returned as it is
    end
    @test AstroProp._eager(Tsit5()) === Tsit5()            # no lazy option: returned as it is

    newer = _ValLazyMethod(thread = :threaded)
    eager = AstroProp._eager(newer)
    @test eager.lazy === Val(false) && eager.thread === :threaded
    @test AstroProp._eager(eager) === eager
    @test_throws "neither a Bool nor a Val" AstroProp._eager(_ValLazyMethod(lazy = :yes))
end

@testset "one spacecraft agrees with OrbitODEProblem" begin
    sc = _tj_leo()
    td = TrajectoryData(TrajectoryLayout(sc => _tj_leo_prop(); varied = [ModelVariable(sc, PosVel())]), _tj_at(2700.0))
    ref = _tj_solve(_tj_leo_prop(), _tj_leo(), 2700.0; stm = STMConfig(Φ = true))
    @test columns(td) == ["LEO x", "LEO y", "LEO z", "LEO vx", "LEO vy", "LEO vz"]
    @test _tj_rel(state(td, sc, _tj_at(2700.0)), ref.y_final) < 1e-12
    @test _tj_rel(stm(td, sc, _tj_at(2700.0)), ref.Φ) < 1e-12
    @test transition_matrix(td, _tj_at(2700.0)) == stm(td, sc, _tj_at(2700.0))
    @test length(segments(td, sc)) == 1
    # The spacecraft handed in is not moved.
    @test to_posvel(sc) == _TJ_LEO
end

@testset "two spacecraft, separately and together" begin
    a, b = _tj_leo(), _tj_meo()
    varied = [ModelVariable(a, PosVel()), ModelVariable(b, PosVel())]
    tf = _tj_at(5400.0)
    apart = TrajectoryData(TrajectoryLayout(a => _tj_leo_prop(), b => _tj_meo_prop(); varied), tf)
    joint = TrajectoryData(TrajectoryLayout(a => _tj_leo_prop(), b => _tj_meo_prop(); varied, together = [(a, b)]), tf)
    @test length(apart.layout.integration_groups) == 2
    @test length(joint.layout.integration_groups) == 1
    for (sc, prop, mk) in ((a, _tj_leo_prop(), _tj_leo), (b, _tj_meo_prop(), _tj_meo))
        ref = _tj_solve(prop, mk(), 5400.0; stm = STMConfig(Φ = true))
        @test norm(state(apart, sc, tf)[1:3] - ref.y_final[1:3]) < 1e-8
        @test _tj_rel(stm(apart, sc, tf), ref.Φ) < 1e-9
        @test norm(state(joint, sc, tf)[1:3] - state(apart, sc, tf)[1:3]) < 1e-6
    end
    # Each spacecraft's sensitivity to the other's state is identically zero.
    @test iszero(sensitivity(joint, a, tf)[:, 7:12])
    @test iszero(sensitivity(joint, b, tf)[:, 1:6])
    @test dynamics_columns(apart.layout, a) == 1:6
    @test dynamics_columns(apart.layout, b) == 7:12
    Φ = transition_matrix(apart, tf)
    @test Φ[1:6, 1:6] == stm(apart, a, tf) && Φ[7:12, 7:12] == stm(apart, b, tf)
    @test iszero(Φ[1:6, 7:12]) && iszero(Φ[7:12, 1:6])
end

# A VNB burn on the LEO whose delta-v is varied, its drag coefficient varied too, with the MEO
# alongside and untouched.
const _TJ_DV = [0.002, 0.0, 0.001]
function _tj_burn_traj(x = _TJ_LEO; dv = _TJ_DV, c_d = 2.2)
    s, m = _tj_leo(x; c_d), _tj_meo()
    tcm = ImpulseEvent(s, ImpulsiveManeuver(axes = VNB(), element1 = dv[1], element2 = dv[2], element3 = dv[3]);
                       epoch = _tj_at(3000.0), name = "TCM")
    layout = TrajectoryLayout(s => _tj_leo_prop(), m => _tj_meo_prop();
                              varied = [ModelVariable(s, PosVel()), ModelVariable(tcm, DeltaV()),
                                        ModelVariable(s, DragCoefficient()), ModelVariable(m, PosVel())],
                              events = [tcm])
    return TrajectoryData(layout, _tj_at(6000.0)), s, m, tcm
end

@testset "an impulsive burn in VNB axes" begin
    td, s, m, tcm = _tj_burn_traj()
    @test columns(td) == ["LEO x", "LEO y", "LEO z", "LEO vx", "LEO vy", "LEO vz",
                          "TCM ΔvV", "TCM ΔvN", "TCM ΔvB", "DragCoefficient of LEO",
                          "MEO x", "MEO y", "MEO z", "MEO vx", "MEO vy", "MEO vz"]
    @test column(td, ModelVariable(tcm, DeltaV())) == 7:9
    @test column(td, tcm) == 7:9
    @test column(td, s) == vcat(1:6, 10)
    @test dynamics_columns(td.layout, s) == vcat(1:6, 10, 7:9)     # own state, parameters, burns
    @test dynamics_columns(td.layout, m) == 11:16
    @test occursin("TCM", sprint(show, tcm)) && occursin("VNB", sprint(show, tcm))

    # The LEO's integration splits at the burn, the MEO's does not.
    @test length(segments(td, s)) == 2
    @test length(segments(td, m)) == 1
    tb = _tj_at(3000.0)
    y⁻ = state(td, s, tb; side = :before)
    y⁺ = state(td, s, tb; side = :after)
    R = AstroManeuvers.rot_mat_axes_to_inertial(VNB(), y⁻)
    @test norm(y⁺[4:6] - y⁻[4:6] - R * _TJ_DV) < 1e-11
    @test norm(y⁺[1:3] - y⁻[1:3]) < 1e-8
    @test state(td, m, tb; side = :before) == state(td, m, tb; side = :after)
    @test_throws ArgumentError state(td, s, tb; side = :during)
    @test_throws ArgumentError state(td, s, _tj_at(7000.0))

    # Every column of the LEO's sensitivity against finite differences of full re-integrations.
    tf = _tj_at(6000.0)
    function final(; x = _TJ_LEO, dv = _TJ_DV, c_d = 2.2)
        t, s2, _, _ = _tj_burn_traj(x; dv, c_d)
        return state(t, s2, tf)
    end
    S = sensitivity(td, s, tf)
    fd = zeros(6, 10)
    for j in 1:6
        h = _tj_step(j)
        fd[:, j] = (final(x = _TJ_LEO + _tj_e(6, j, h)) - final(x = _TJ_LEO - _tj_e(6, j, h))) / 2h
    end
    for j in 1:3
        fd[:, 6 + j] = (final(dv = _TJ_DV + _tj_e(3, j, 1e-6)) - final(dv = _TJ_DV - _tj_e(3, j, 1e-6))) / 2e-6
    end
    fd[:, 10] = (final(c_d = 2.21) - final(c_d = 2.19)) / 0.02
    @test _tj_rel(S[:, 1:6], fd[:, 1:6]) < 1e-7
    @test _tj_rel(S[:, 7:9], fd[:, 7:9]) < 1e-7
    @test _tj_rel(S[:, 10], fd[:, 10]) < 1e-5       # the drag partial is itself a central difference
    @test iszero(S[:, 11:16])
    # Before the burn the delta-v columns are zero: nothing has depended on it yet.
    @test iszero(sensitivity(td, s, _tj_at(2000.0))[:, 7:9])
    @test !iszero(sensitivity(td, s, _tj_at(4000.0))[:, 7:9])

    # The varied delta-v is read and written through the event or its maneuver alike.
    @test delta_v(tcm) == _TJ_DV
    @test get_field(tcm, DeltaV()) == get_field(tcm.maneuver, DeltaV())
    set_quantity!(tcm, delta_v; to = [0.003, 0.0, 0.001])
    @test tcm.maneuver.element1 == 0.003
    set_field!(tcm, DeltaV(), _TJ_DV)
    @test delta_v(tcm.maneuver) == _TJ_DV
    @test tag(delta_v) === DeltaV()
end

@testset "unapply inverts apply, in VNB and inertial axes" begin
    s = _tj_leo()
    for axes in (VNB(), Inertial())
        e = ImpulseEvent(s, ImpulsiveManeuver(axes = axes, element1 = 0.01, element2 = -0.003, element3 = 0.002);
                         epoch = _tj_at(100.0))
        y = AstroProp.apply(e, _TJ_LEO)
        @test norm(AstroProp.unapply(e, y) - _TJ_LEO) < 1e-14
        J = AstroProp.jump_jacobian(e, _TJ_LEO)
        Jfd = zeros(6, 6)
        for j in 1:6
            h = _tj_step(j)
            Jfd[:, j] = (AstroProp.apply(e, _TJ_LEO + _tj_e(6, j, h)) - AstroProp.apply(e, _TJ_LEO - _tj_e(6, j, h))) / 2h
        end
        @test norm(J - Jfd) < 1e-6
    end
end

@testset "backward from a later initial time across a burn and a propagator change" begin
    # The filter's case: the estimate at T_NOW, integrated back across a burn on the LEO and a
    # propagator change on the MEO, and forward past them.
    T_BURN, T_SWAP, T_NOW = 2500.0, 3500.0, 5400.0
    ΔV = [0.0, 0.002, 0.001]
    a, b = _tj_leo(), _tj_meo()
    burn = ImpulseEvent(a, ImpulsiveManeuver(axes = Inertial(), element2 = ΔV[2], element3 = ΔV[3]);
                        epoch = _tj_at(T_BURN), name = "TCM")
    swap = AstroProp._PropagatorChange(b; epoch = _tj_at(T_SWAP), propagator = _tj_meo_prop_no_srp())
    layout = TrajectoryLayout(a => _tj_leo_prop(), b => _tj_meo_prop();
                              varied = [ModelVariable(a, PosVel()), ModelVariable(b, PosVel()),
                                        ModelVariable(a, DragCoefficient()), ModelVariable(b, SRPCoefficient()),
                                        ModelVariable(burn, DeltaV())],
                              events = [burn, swap])
    td = TrajectoryData(layout, (_tj_at(600.0), _tj_at(6000.0)); initial_time = _tj_at(T_NOW),
                        initial_states = [_TJ_LEO, _TJ_MEO])
    spans(sc) = reduce(vcat, [collect(s.time_span) for s in segments(td, sc)])
    @test spans(a) ≈ [600.0 - T_NOW, T_BURN - T_NOW, T_BURN - T_NOW, 0.0, 0.0, 6000.0 - T_NOW] atol = 1e-6
    @test spans(b) ≈ [600.0 - T_NOW, T_SWAP - T_NOW, T_SWAP - T_NOW, 0.0, 0.0, 6000.0 - T_NOW] atol = 1e-6

    # The truth: from the state at T_NOW to t, backward or forward, through the event in between.
    solve_y(prop, sc, dur) = _tj_solve(prop, sc, dur).y_final
    function leo_at(y_now, c_d, Δv, t)
        t >= T_BURN && return solve_y(_tj_leo_prop(), _tj_leo(y_now; c_d, t = _tj_at(T_NOW)), t - T_NOW)
        y = solve_y(_tj_leo_prop(), _tj_leo(y_now; c_d, t = _tj_at(T_NOW)), T_BURN - T_NOW)
        y = vcat(y[1:3], y[4:6] - Δv)
        return solve_y(_tj_leo_prop(), _tj_leo(y; c_d, t = _tj_at(T_BURN)), t - T_BURN)
    end
    function meo_at(y_now, c_r, t)
        t >= T_SWAP && return solve_y(_tj_meo_prop_no_srp(), _tj_meo(y_now; c_r, t = _tj_at(T_NOW)), t - T_NOW)
        y = solve_y(_tj_meo_prop_no_srp(), _tj_meo(y_now; c_r, t = _tj_at(T_NOW)), T_SWAP - T_NOW)
        return solve_y(_tj_meo_prop(), _tj_meo(y; c_r, t = _tj_at(T_SWAP)), t - T_SWAP)
    end
    for t in (900.0, 3000.0, 5400.0, 5800.0)
        @test norm(state(td, a, _tj_at(t))[1:3] - leo_at(_TJ_LEO, 2.2, ΔV, t)[1:3]) < 1e-7
        @test norm(state(td, b, _tj_at(t))[1:3] - meo_at(_TJ_MEO, 1.3, t)[1:3]) < 1e-7
    end

    # Sensitivities against finite differences of that propagation, before and after the events.
    c_leo = vcat(column(layout, ModelVariable(a, PosVel())), column(layout, ModelVariable(a, DragCoefficient())),
                 column(layout, burn))
    c_meo = vcat(column(layout, ModelVariable(b, PosVel())), column(layout, ModelVariable(b, SRPCoefficient())))
    for t in (900.0, 5800.0)
        fd = zeros(6, 10)
        for j in 1:6
            h = _tj_step(j)
            fd[:, j] = (leo_at(_TJ_LEO + _tj_e(6, j, h), 2.2, ΔV, t) - leo_at(_TJ_LEO - _tj_e(6, j, h), 2.2, ΔV, t)) / 2h
        end
        # A wide step in Cd: 400 s from T_NOW its effect is near 1e-5 km per unit, and a narrow
        # difference of it is mostly the integrator's noise, 1e-5 of it at ±0.01 against 1e-7 here.
        fd[:, 7] = (leo_at(_TJ_LEO, 2.4, ΔV, t) - leo_at(_TJ_LEO, 2.0, ΔV, t)) / 0.4
        for j in 1:3
            fd[:, 7 + j] = (leo_at(_TJ_LEO, 2.2, ΔV + _tj_e(3, j, 1e-6), t) - leo_at(_TJ_LEO, 2.2, ΔV - _tj_e(3, j, 1e-6), t)) / 2e-6
        end
        S = sensitivity(td, a, _tj_at(t))[:, c_leo]
        @test _tj_rel(S[:, 1:6], fd[:, 1:6]) < 1e-7
        @test _tj_rel(S[:, 7], fd[:, 7]) < 1e-6
        if t < T_BURN
            @test _tj_rel(S[:, 8:10], fd[:, 8:10]) < 1e-7      # before the burn, going backward
        else
            @test iszero(S[:, 8:10])                            # after it, relative to the initial time
        end
        fdm = zeros(6, 7)
        for j in 1:6
            h = _tj_step(j)
            fdm[:, j] = (meo_at(_TJ_MEO + _tj_e(6, j, h), 1.3, t) - meo_at(_TJ_MEO - _tj_e(6, j, h), 1.3, t)) / 2h
        end
        fdm[:, 7] = (meo_at(_TJ_MEO, 1.31, t) - meo_at(_TJ_MEO, 1.29, t)) / 0.02
        Sm = sensitivity(td, b, _tj_at(t))[:, c_meo]
        @test _tj_rel(Sm[:, 1:6], fdm[:, 1:6]) < 1e-7
        if t < T_SWAP
            @test _tj_rel(Sm[:, 7], fdm[:, 7]) < 1e-5
        else
            @test iszero(Sm[:, 7])                              # SRP is off after the change
        end
    end

    # An event at the initial time is applied going forward and not backward.
    td0 = TrajectoryData(layout, (_tj_at(T_BURN - 300.0), _tj_at(T_BURN + 300.0)); initial_time = _tj_at(T_BURN),
                         initial_states = [_TJ_LEO, _TJ_MEO])
    @test state(td0, a, _tj_at(T_BURN); side = :before) == _TJ_LEO
    @test norm(state(td0, a, _tj_at(T_BURN); side = :after) - AstroProp.apply(burn, _TJ_LEO)) < 1e-14

    # The data is fixed once built: changing the drag coefficient afterwards changes nothing,
    # between steps as well as at them.
    td_a = TrajectoryData(layout, (_tj_at(600.0), _tj_at(6000.0)); initial_time = _tj_at(T_NOW), initial_states = [_TJ_LEO, _TJ_MEO])
    td_b = TrajectoryData(layout, (_tj_at(600.0), _tj_at(6000.0)); initial_time = _tj_at(T_NOW), initial_states = [_TJ_LEO, _TJ_MEO])
    mids = [_tj_at(T_NOW + (seg.integrator_interpolant.t[k] + seg.integrator_interpolant.t[k + 1]) / 2)
            for seg in segments(td_a, a) for k in 1:length(seg.integrator_interpolant.t) - 1]
    before = [state(td_a, a, t) for t in mids]
    drag_coefficient!(a; to = 3.0)
    after = [state(td_b, a, t) for t in mids]
    drag_coefficient!(a; to = 2.2)
    @test before == after
end

@testset "the layout refuses what it cannot integrate" begin
    a, b, c = _tj_leo(), _tj_meo(), _tj_meo()
    burn = ImpulseEvent(c, ImpulsiveManeuver(axes = Inertial(), element1 = 0.001); epoch = _tj_at(100.0))
    @test_throws ArgumentError TrajectoryLayout()
    @test_throws ArgumentError TrajectoryLayout(a => _tj_leo_prop(), a => _tj_leo_prop())
    @test_throws ArgumentError TrajectoryLayout(a => _tj_leo_prop(); events = [burn])
    @test_throws ArgumentError TrajectoryLayout(a => _tj_leo_prop(); varied = [ModelVariable(burn, DeltaV())])
    @test_throws ArgumentError TrajectoryLayout(a => _tj_leo_prop(), b => _tj_meo_prop(); together = [(a, c)])
    slow = OrbitPropagator(ForceModel(_tj_zonal()), IntegratorConfig(Vern9(); abstol = 1e-9, reltol = 1e-9, dt = 60.0))
    @test_throws ArgumentError TrajectoryLayout(a => _tj_leo_prop(), b => slow; together = [(a, b)])
    lunar = OrbitPropagator(ForceModel(PointMassGravity(moon, ())), _tj_integ())
    @test_throws ArgumentError TrajectoryLayout(a => _tj_leo_prop(), b => lunar; together = [(a, b)])
    layout = TrajectoryLayout(a => _tj_leo_prop(); varied = [ModelVariable(a, PosVel())])
    @test_throws ArgumentError TrajectoryData(layout, (_tj_at(100.0), _tj_at(200.0)))      # initial time outside the span
    @test_throws ArgumentError TrajectoryData(layout, (_TJ_T0, _tj_at(200.0)); initial_states = [_TJ_LEO, _TJ_MEO])
    @test_throws ArgumentError column(layout, ModelVariable(a, DragCoefficient()))
    @test_throws ArgumentError column(layout, b)
    td = TrajectoryData(layout, _tj_at(100.0))
    @test_throws ArgumentError state(td, b, _TJ_T0)
    @test_throws ArgumentError stm(TrajectoryData(TrajectoryLayout(a => _tj_leo_prop()), _tj_at(100.0)), a, _TJ_T0)
    late = _tj_meo(; t = _tj_at(10.0))
    @test_throws ArgumentError TrajectoryData(TrajectoryLayout(a => _tj_leo_prop(), late => _tj_meo_prop()), _tj_at(100.0))
end

# A constant acceleration along a fixed direction that changes value at one epoch, the way an
# empirical acceleration changes from one interval to the next. It declares the epoch as a
# breakpoint; on and after it the second value holds.
struct _TJStep <: AstroProp.OrbitODE
    at::Time{Float64}
    before::Float64
    after::Float64
end
AstroProp.force_breakpoints(f::_TJStep) = [f.at]
function AstroProp.accel_eval!(f::_TJStep, t::Time, y::AbstractVector, dy::AbstractVector, sc::Spacecraft, params; jac::Dict = Dict())
    s = ((t.tt.jd1 - f.at.tt.jd1) + (t.tt.jd2 - f.at.tt.jd2)) * 86400
    a = s >= 0 ? f.after : f.before
    dy[1:3] .= y[4:6]
    dy[4:6] .= a .* [0.0, 0.6, 0.8]
    return dy
end
AstroProp.state_jac!(::AbstractMatrix, ::_TJStep, ::Time, ::AbstractVector, ::Spacecraft) = nothing

@testset "a piecewise force is integrated as its two pieces" begin
    # A step ends on the breakpoint, and its last stages, evaluated there, must take the piece
    # the step is in, not the next one. The truth is the motion propagated in two legs with the
    # two constant values, which never straddles the change.
    b = _tj_at(3600.0)
    t_end = _tj_at(6300.0)
    gravity = PointMassGravity(earth, ())
    piecewise = OrbitPropagator(ForceModel(gravity, _TJStep(b, 0.0, 1e-8)), _tj_integ())
    truth = _tj_meo()
    propagate!(OrbitPropagator(ForceModel(gravity, _TJStep(b, 0.0, 0.0)), _tj_integ()), truth, StopAt(truth, b))
    propagate!(OrbitPropagator(ForceModel(gravity, _TJStep(b, 1e-8, 1e-8)), _tj_integ()), truth, StopAt(truth, t_end))
    y_truth = to_posvel(truth)

    plain = _tj_meo()
    propagate!(piecewise, plain, StopAt(plain, t_end))
    @test norm(to_posvel(plain)[1:3] - y_truth[1:3]) < 1e-7

    sc = _tj_meo()
    td = TrajectoryData(TrajectoryLayout(sc => piecewise; varied = [ModelVariable(sc, PosVel())]), _tj_at(6600.0))
    @test norm(state(td, sc, t_end)[1:3] - y_truth[1:3]) < 1e-7

    # Backward over the same change, from the truth at the end to the start.
    back = _tj_meo(y_truth; t = t_end)
    propagate!(piecewise, back, StopAt(back, _TJ_T0); direction = :backward)
    @test norm(to_posvel(back)[1:3] - _TJ_MEO[1:3]) < 1e-7
end

# A spacecraft at rest 100 km from the Earth's center falls through the singularity at the center in
# under two seconds: the integrator cannot step past it, and each way of integrating says so instead
# of handing back the part of the orbit before it.
@testset "an integration that cannot reach its end is an error" begin
    fall() = Spacecraft(state = CartesianState([100.0, 0.0, 0.0, 0.0, 0.0, 0.0]), time = _TJ_T0, mass = 1000.0, name = "FALL")
    prop = OrbitPropagator(ForceModel(PointMassGravity(earth, ())), _tj_integ())
    stopped(f) = (err = try f(); nothing catch e; e end;
                  err isa ErrorException && occursin("the propagation of FALL stopped at", err.msg))
    @test stopped(() -> AstroProp.solve(OrbitODEProblem(prop, fall(); duration_s = 3600.0)))
    @test stopped(() -> AstroProp.solve(OrbitODEProblem(prop, fall(); duration_s = 3600.0, stm = STMConfig(Φ = true))))
    @test stopped(() -> TrajectoryData(TrajectoryLayout(fall() => prop), _tj_at(3600.0)))
    sc = fall()
    @test stopped(() -> propagate!(prop, sc, StopAt(sc, PropDurationSeconds(), 3600.0)))
end

# Drag as strong as gravity: the spacecraft is falling through the atmosphere, not orbiting. With a
# drag coefficient of 10⁸ the exponential atmosphere at 500 km gives about 20 m/s², above the
# Earth's 8.4 m/s² there, from the first step.
@testset "drag as strong as gravity ends the propagation" begin
    prop = OrbitPropagator(ForceModel(PointMassGravity(earth, ()), AtmosphericDrag(earth; model = Exponential())), _tj_integ())
    err = try AstroProp.solve(OrbitODEProblem(prop, _tj_leo(; c_d = 1e8); duration_s = 600.0)); nothing catch e; e end
    @test err isa ErrorException && occursin("LEO's drag", err.msg) && occursin("has reached Earth's gravity", err.msg)
    @test occursin("falling through the atmosphere", err.msg)
    sc = _tj_leo(; c_d = 1e8)
    err = try TrajectoryData(TrajectoryLayout(sc => prop; varied = [ModelVariable(sc, PosVel())]), _tj_at(600.0)); nothing catch e; e end
    @test err isa ErrorException && occursin("has reached Earth's gravity", err.msg)    # the Jacobian's path too
    # An ordinary drag coefficient is far from it.
    @test AstroProp.solve(OrbitODEProblem(prop, _tj_leo(); duration_s = 600.0)).y_final isa AbstractVector
end

nothing

# The state before a burn at the start of the span is the initial state, and its sensitivity the
# identity; after it, the burn's own jump. A span reached backward is checked against one that
# starts earlier, where the burn has a segment on each side.
@testset "burns at the start of the span" begin
    burn(s, dv, t, name) = ImpulseEvent(s, ImpulsiveManeuver(axes = VNB(), element1 = dv[1], element2 = dv[2],
                                                             element3 = dv[3]); epoch = t, name = name)
    sides = (:before, :after)
    @testset "$n at once" for n in 1:2
        s, m = _tj_leo(), _tj_meo()
        burns = [burn(s, dv, _tj_at(0.0), "B$k") for (k, dv) in enumerate(([0.002, 0.0, 0.001], [0.0, 0.003, -0.001])[1:n])]
        layout = TrajectoryLayout(s => _tj_leo_prop(), m => _tj_meo_prop(); events = burns,
                                  varied = [ModelVariable(s, PosVel()); [ModelVariable(b, DeltaV()) for b in burns]])
        td = TrajectoryData(layout, _tj_at(600.0))
        t0 = _tj_at(0.0)
        @test state(td, s, t0; side = :before) == _TJ_LEO
        @test stm(td, s, t0; side = :before) == I
        @test iszero(sensitivity(td, s, t0; side = :before)[:, 7:end])
        @test transition_matrix(td, t0; side = :before) == I
        @test state(td, s, t0) ≈ foldl((y, b) -> AstroProp.apply(b, y), burns; init = _TJ_LEO) rtol = 1e-14
        @test !iszero(sensitivity(td, s, t0)[:, 7:end])
        @test state(td, m, t0; side = :before) == state(td, m, t0; side = :after) == _TJ_MEO
        # What was handed back is a copy.
        state(td, s, t0; side = :before) .= 0.0
        @test state(td, s, t0; side = :before) == _TJ_LEO

        back(start) = TrajectoryData(layout, (_tj_at(start), _tj_at(600.0)); initial_time = _tj_at(600.0),
                                     initial_states = [_TJ_LEO, _TJ_MEO])
        edge, inside = back(0.0), back(-60.0)
        for side in sides
            @test state(edge, s, t0; side) ≈ state(inside, s, t0; side) rtol = 1e-13
            @test sensitivity(edge, s, t0; side) ≈ sensitivity(inside, s, t0; side) rtol = 1e-12
        end
        @test norm(state(edge, s, t0; side = :after) - state(edge, s, t0; side = :before)) > 1e-3
    end

    # One epoch on two time scales differs by roundoff, which must not leave the burn out.
    @testset "burn and start on different scales" begin
        kept = map(0:99) do k
            t = _tj_at(1066.66 * k)
            s = _tj_leo(; t = t)
            td = TrajectoryData(TrajectoryLayout(s => _tj_meo_prop_no_srp(); events = [burn(s, _TJ_DV, t, "B")]),
                                (t.tdb, t + 60 / 86400))
            norm(state(td, s, t.tdb) - state(td, s, t.tdb; side = :before)) ≈ norm(_TJ_DV)
        end
        @test all(kept)
    end
end

# A span whose start and stop are one epoch holds the initial states.
@testset "a span of no length" begin
    t0 = _tj_at(0.0)
    for both in (false, true), events in (false, true)
        s, m = _tj_leo(), _tj_meo()
        burns = events ? [ImpulseEvent(s, ImpulsiveManeuver(axes = VNB(), element1 = 0.002); epoch = t0)] : AbstractEvent[]
        pairs = both ? (s => _tj_leo_prop(), m => _tj_meo_prop()) : (s => _tj_leo_prop(),)
        layout = TrajectoryLayout(pairs...; varied = [ModelVariable(s, PosVel())], events = burns)
        td = TrajectoryData(layout, (t0, t0))
        for side in (:before, :after)              # an event at the stop is not applied
            @test state(td, s, t0; side) == _TJ_LEO
            @test sensitivity(td, s, t0; side) == I
            @test stm(td, s, t0; side) == I
            @test transition_matrix(td, t0; side) == I
            both && @test state(td, m, t0; side) == _TJ_MEO
        end
        state(td, s, t0) .= 0.0                    # what was handed back is a copy
        @test state(td, s, t0) == _TJ_LEO
        @test sprint(show, td) == "TrajectoryData: $(length(pairs)) spacecraft, 0 segments, 0.0 to 0.0 s from the initial time"
        @test_throws "outside the integrated span" state(td, s, _tj_at(1.0))
        @test_throws "outside the integrated span" state(td, s, _tj_at(-1.0))
    end
end

# Only within a nanosecond of a burn is a query at it, however long the span and whatever scale the
# query and the burn are written in. The burn is 1 km/s, so the state says which side it came from.
@testset "which side of a burn a query is on, about $(body.name)" for (body, r, v) in
        ((earth, 42164.0, 3.0747), (sun, 1.5e8, 29.8))
    prop = OrbitPropagator(ForceModel(PointMassGravity(body, ())), _tj_integ())
    craft(t) = Spacecraft(state = CartesianState([r, 0.0, 0.0, 0.0, v, 0.0]), time = t,
                          coord_sys = CoordinateSystem(body, ICRF()), name = "S")
    scales = (:tt, :tdb, :utc, :tai)
    t0 = _tj_at(0.0)
    for days in (0.1, 300.0), burn_scale in scales
        s = craft(t0)
        tb = getproperty(t0.tai + days, burn_scale)
        burn = ImpulseEvent(s, ImpulsiveManeuver(axes = Inertial(), element1 = 1.0); epoch = tb)
        td = TrajectoryData(TrajectoryLayout(s => prop; events = [burn]), tb.tai + 1.0)
        y⁻, y⁺ = state(td, s, tb; side = :before), state(td, s, tb)
        @test norm(y⁺[1:3] - y⁻[1:3]) < 1e-12 * r    # rounding, at this radius
        @test y⁺[4:6] - y⁻[4:6] ≈ [1.0, 0, 0] atol = 1e-11
        sides(t) = (state(td, s, t; side = :before), state(td, s, t))
        near(a, b) = norm(a[4:6] - b[4:6]) < 1e-2
        for scale in scales
            q(dt) = getproperty(tb.tai + dt / 86400, scale)
            @test sides(q(0.0)) == (y⁻, y⁺)
            for dt in (2e-9, 1e-6, 1e-3, 0.02, 1.0)
                a, b = sides(q(-dt))
                @test a == b && near(a, y⁻)
                a, b = sides(q(dt))
                @test a == b && near(a, y⁺)
            end
        end
        # Interpolated, not held at the burn: 20 ms of motion, on each side.
        for (dt, y) in ((-0.02, y⁻), (0.02, y⁺))
            @test state(td, s, tb.tai + dt / 86400)[1:3] ≈ y[1:3] + dt * y[4:6] atol = 1e-5
        end
        # The ends of the span.
        stop = tb.tai + 1.0
        @test state(td, s, stop + 5e-7 / 86400) == state(td, s, stop)
        @test state(td, s, t0.tai - 5e-7 / 86400) == state(td, s, t0)
        @test_throws "outside the integrated span" state(td, s, stop + 2e-6 / 86400)
        @test_throws "outside the integrated span" state(td, s, t0.tai - 2e-6 / 86400)
    end
end

# One instant on several scales: the start, the stop, the initial time and two burns.
@testset "one instant on several scales is one instant" begin
    prop = _tj_meo_prop_no_srp()
    ok = map(0:199) do k
        t = _tj_at(1066.66 * k)
        s = _tj_leo(; t = t)
        none = TrajectoryData(TrajectoryLayout(s => prop), (t.tdb, t.utc); initial_time = t.tai, initial_states = [_TJ_LEO])
        tb = t + 600 / 86400
        burns = [ImpulseEvent(s, ImpulsiveManeuver(axes = Inertial(), element1 = 0.1); epoch = e) for e in (tb.tdb, tb.utc)]
        two = TrajectoryData(TrajectoryLayout(s => prop; events = burns), (t.utc, t + 1200 / 86400))
        jump = state(two, s, tb) - state(two, s, tb; side = :before)
        state(none, s, t) == _TJ_LEO && length(segments(two, s)) == 2 && jump ≈ [0, 0, 0, 0.2, 0, 0]
    end
    @test all(ok)
end
