# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The partials with respect to a spacecraft's mass. Truth: ForwardDiff through each force's
# acceleration and through whole integrations of the same forces, and differences of two
# propagations with the mass raised and lowered.

using Test
using LinearAlgebra
using ForwardDiff
using AstroEpochs, AstroStates, AstroFrames, AstroUniverse
using AstroModels: Spacecraft, to_posvel
using AstroManeuvers: ImpulsiveManeuver, VNB
using EpicycleBase: ModelVariable
using AstroProp

const _MS_T = Time("2020-10-20T12:00:00", TT(), ISOT())
const _MS_LEO = [6778.137, 0.0, 0.0, 0.0, 7.0, 3.2]
_ms_craft(m; y = _MS_LEO, name = "S") =
    Spacecraft(state = CartesianState(y), time = _MS_T, mass = m, name = name,
               drag = SphericalDrag(c_d = 2.2, drag_area = 10.0), srp = SphericalSRP(c_r = 1.8, srp_area = 20.0))
_ms_partial(fm, sc, y; of = sc) = (v = ModelVariable(of, Mass());
    eval_jacobian(JacobianConfig(partial_p = [v]), fm, y, sc, _MS_T).partial_p[v])
# The truth: ForwardDiff on a spacecraft whose mass is the dual number.
_ms_ad(fm, y, m) = ForwardDiff.derivative(m) do m
    acc = zeros(typeof(m), 6)
    AstroProp._eval_all!(fm, _MS_T, y .+ zero(m), acc, _ms_craft(m), nothing)
    return acc
end

# A force of the user's own, without a partial, that falls with the square of the mass.
struct _MassSquared <: AstroProp.OrbitODE end
function AstroProp.accel_eval!(::_MassSquared, t::Time, y::AbstractVector, dy::AbstractVector, sc::Spacecraft,
                               params; jac::Dict = Dict())
    dy[1:3] .= y[4:6]
    dy[4:6] .= -1e-3 * y[4:6] / total_mass(sc)^2
    return dy
end

@testset "each force's partial with respect to mass, against AD" begin
    sun_dir = normalize(translate(earth, sun, _MS_T))
    side = normalize(cross(sun_dir, [0, 0, 1.0]))
    penumbra = [-7000 * sun_dir + 6378 * side; 0.0; 7.0; 1.0]      # behind the Earth, at the shadow's edge
    shadow(y) = AstroProp._shadow_factor(DualCone(), y[1:3], translate(earth, sun, _MS_T), 695700.0, 6378.137)
    srp, drag = SolarRadiationPressure(earth), AtmosphericDrag(earth; model = Exponential())
    states = (_MS_LEO, [-3000.0, 5000.0, 3100.0, -5.0, -3.0, 4.0], penumbra)
    @test 0.0 < shadow(penumbra) < 1.0
    for m in (3.0, 500.0, 4e5), y in states
        sc = _ms_craft(m)
        for f in (drag, srp)
            J = _ms_partial(ForceModel(f), sc, y)
            @test J ≈ _ms_ad(ForceModel(f), y, m) rtol = 1e-14
            f === drag && @test norm(J) > 0
            # Called on its own, without the context a propagation shares between forces.
            alone = zeros(6); AstroProp.param_jac!(alone, f, Mass(), _MS_T, y, sc)
            @test alone ≈ J rtol = 1e-14
        end
        for f in (PointMassGravity(earth, (moon, sun)), HarmonicGravity(earth; degree = 4, order = 0, model = Zonal()))
            @test iszero(_ms_partial(ForceModel(f), sc, y)) && iszero(_ms_ad(ForceModel(f), y, m))
        end
        all4 = ForceModel(PointMassGravity(earth, (moon, sun)), drag, srp, _MassSquared())
        @test _ms_partial(all4, sc, y) ≈ _ms_ad(all4, y, m) rtol = 1e-8        # one force by differences
        @test total_mass(sc) == m                                             # put back after them
    end
    # Another spacecraft's mass does not move this one.
    @test iszero(_ms_partial(ForceModel(drag, srp, _MassSquared()), _ms_craft(500.0), _MS_LEO; of = _ms_craft(500.0)))
end

# The orbit with its burns, integrated here with the mass a dual number and the time a plain one.
# `propagate!` cannot be used: a dual mass makes the epoch dual, which SPICE does not take. Steps of at
# most 2 s resolve the shadow's edge, which a long step passes over; halving them changes 1e-11.
function _ms_orbit(m, fm, y0, legs; burn = nothing)
    sc = _ms_craft(m)
    y, τ = y0 .+ zero(m), 0.0
    for (k, stop) in enumerate(legs)
        rhs(dy, y, _p, s) = (AstroProp._eval_all!(fm, _MS_T + s / 86400, y, dy, sc, nothing); nothing)
        sol = AstroProp.CommonSolve.solve(AstroProp.ODEProblem(rhs, y, (τ, stop)), Vern9(); reltol = 1e-13, abstol = 1e-13, dtmax = 2.0)
        y, τ = sol.u[end], stop
        k < length(legs) && (y = AstroProp.apply(burn, y))
    end
    return y
end

@testset "the sensitivity to mass over a propagation, against AD" begin
    # The sensitivity is as small as 1e-8 km/s per kg, so the absolute tolerance is far below that for
    # its error to be controlled through the shadow's edge.
    integ = IntegratorConfig(Vern9(); dt = 60.0, reltol = 1e-13, abstol = 1e-17)
    fm = ForceModel(PointMassGravity(earth), AtmosphericDrag(earth; model = Exponential()),
                    SolarRadiationPressure(earth; shadow = SmoothedConical()))
    prop = OrbitPropagator(fm, integ)
    at(s) = _MS_T + s / 86400
    T, tb, m0 = 10800.0, 4000.0, 500.0
    close(a, b) = norm(a[1:3] - b[1:3]) < 5e-8 * norm(b[1:3]) && norm(a[4:6] - b[4:6]) < 5e-8 * norm(b[4:6])

    truth = ForwardDiff.derivative(m -> _ms_orbit(m, fm, _MS_LEO, (T,)), m0)
    @test norm(truth[1:3]) > 1e-4                        # km per kg: a tenth of a metre and more, not roundoff

    @testset "TrajectoryData and OrbitODEProblem" begin
        sc = _ms_craft(m0); mass = ModelVariable(sc, Mass())
        layout = TrajectoryLayout(sc => prop; varied = [ModelVariable(sc, PosVel()), mass])
        @test columns(layout)[end] == "Mass of S" && column(layout, mass) == [7]
        @test close(sensitivity(TrajectoryData(layout, at(T)), sc, at(T))[:, 7], truth)
        sc = _ms_craft(m0); mass = ModelVariable(sc, Mass())
        r = AstroProp.solve(OrbitODEProblem(prop, sc; duration_s = T, stm = STMConfig(S_p = [mass])))
        @test close(r.S_p[mass], truth)
    end

    @testset "backward" begin
        sc = _ms_craft(m0)
        td = TrajectoryData(TrajectoryLayout(sc => prop; varied = [ModelVariable(sc, Mass())]), (at(-T), at(0.0));
                            initial_time = at(0.0), initial_states = [_MS_LEO])
        @test close(sensitivity(td, sc, at(-T)), ForwardDiff.derivative(m -> _ms_orbit(m, fm, _MS_LEO, (-T,)), m0))
    end

    @testset "across a burn" begin
        sc = _ms_craft(m0); mass = ModelVariable(sc, Mass())
        burn = ImpulseEvent(sc, ImpulsiveManeuver(axes = VNB(), element1 = 0.02, element3 = -0.01); epoch = at(tb))
        td = TrajectoryData(TrajectoryLayout(sc => prop; varied = [mass], events = [burn]), at(T))
        @test close(sensitivity(td, sc, at(T)), ForwardDiff.derivative(m -> _ms_orbit(m, fm, _MS_LEO, (tb, T); burn), m0))
    end

    @testset "two spacecraft, together = $together" for together in (false, true)
        y2 = [-3200.0, 5300.0, 3300.0, 6.25, 1.25, 4.05]
        a, b = _ms_craft(m0; name = "A"), _ms_craft(800.0; y = y2, name = "B")
        layout = TrajectoryLayout(a => prop, b => prop; varied = [ModelVariable(a, Mass()), ModelVariable(b, Mass())],
                                  together = together ? [(a, b)] : [])
        td = TrajectoryData(layout, at(T))
        Sa, Sb = sensitivity(td, a, at(T)), sensitivity(td, b, at(T))
        @test close(Sa[:, 1], truth) && iszero(Sa[:, 2])
        @test close(Sb[:, 2], ForwardDiff.derivative(m -> _ms_orbit(m, fm, y2, (T,)), 800.0)) && iszero(Sb[:, 1])
    end

    @testset "against propagate! with the mass raised and lowered" begin
        go(m) = (sc = _ms_craft(m); propagate!(prop, sc, StopAt(sc, PropDurationSeconds(), T)); to_posvel(sc))
        # The forces are linear in 1/m, so equal steps in 1/m can be large enough to rise above the
        # integration error: ±5% differs from the truth by less than 1e-6.
        δ = 0.05 / m0
        difference = -(go(1 / (1 / m0 + δ)) - go(1 / (1 / m0 - δ))) / (2δ * m0^2)
        @test norm(difference[1:3] - truth[1:3]) < 1e-5 * norm(truth[1:3])
        @test norm(difference[4:6] - truth[4:6]) < 1e-5 * norm(truth[4:6])
    end
end
