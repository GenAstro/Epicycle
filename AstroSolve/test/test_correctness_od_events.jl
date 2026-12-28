# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Events through the simulator and the estimator.
#
# The same ODProblem describes the truth and the estimate: `simulate` integrates the spacecraft
# through the events it lists and records what the stations see, and `solve!` with `Batch` fits
# that data on trajectories integrated the same way. The data is noise free and the guess is
# perturbed, so the recovered burns and states have to come back to the truth to solver tolerance
# rather than to a statistical bound, and a wrong jump Jacobian or burn column would show as slow
# convergence or a biased answer.

using AstroSolve
using AstroSolve: solve!, simulate
using AstroModels
using AstroManeuvers
using AstroCallbacks
using AstroProp
using AstroStates
using AstroEpochs
using AstroFrames
using AstroUniverse
using EpicycleBase
using LinearAlgebra
using Test

const _EV_T0   = Time("2020-03-01T00:00:00.000", TT(), ISOT())
const _EV_LEO  = [6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]
const _EV_MEO  = [0.0, 26560.0, 0.0, -3.0, 0.0, 2.4]
const _EV_SIG  = 1e-3                 # range sigma, km
const _EV_SIGD = 1e-6                 # range-rate sigma, km/s

_ev_at(dt) = _EV_T0 + dt / 86400.0
_ev_station(name, lat, lon) = GroundStation(name = name, body = earth, latitude = lat, longitude = lon,
                                            altitude = 1.0, min_elevation = 5.0)
_ev_stations() = [_ev_station("DSS-14", 35.4267, -116.89), _ev_station("DSS-63", 40.431, -4.248),
                  _ev_station("DSS-43", -35.402, 148.981)]
_ev_integ() = IntegratorConfig(Vern9(); dt = 60.0, reltol = 1e-12, abstol = 1e-12)
_ev_leo_prop() = OrbitPropagator(ForceModel(HarmonicGravity(earth; degree = 4, order = 0, model = Zonal()),
                                            AtmosphericDrag(earth; model = Exponential())), _ev_integ())
_ev_meo_prop() = OrbitPropagator(ForceModel(HarmonicGravity(earth; degree = 4, order = 0, model = Zonal())), _ev_integ())
_ev_leo(x; c_d = 2.2) = Spacecraft(state = CartesianState(copy(x)), time = _EV_T0, mass = 1000.0, name = "LEO",
                                   coord_sys = CoordinateSystem(earth, ICRF()),
                                   drag = SphericalDrag(c_d = c_d, drag_area = 10.0))
_ev_meo(x) = Spacecraft(state = CartesianState(copy(x)), time = _EV_T0, mass = 1500.0, name = "MEO",
                        coord_sys = CoordinateSystem(earth, ICRF()))
_ev_burn(sc, dv; axes = VNB(), t = 1800.0, name = "TCM") =
    ImpulseEvent(sc, ImpulsiveManeuver(axes = axes, element1 = dv[1], element2 = dv[2], element3 = dv[3]);
                 epoch = _ev_at(t), name = name)
_ev_tracking(stations, scs) = AbstractMeasurement[
    [TwoWayRange(SignalPath(g, s, g); noise = MeasurementNoise(_EV_SIG)) for g in stations for s in scs]...,
    [TwoWayDoppler(SignalPath(g, s, g); noise = MeasurementNoise(_EV_SIGD)) for g in stations for s in scs]...]
const _EV_TIMES = (span = (_EV_T0 + 60 / 86400, _EV_T0 + 5400 / 86400), dt = 60.0)   # dt in s
const _EV_DV = [0.002, 0.0, 0.001]
const _EV_P_STATE = Diagonal([1e2, 1e2, 1e2, 1e-2, 1e-2, 1e-2])
# The data is exact and nothing has a prior, so the fit is maximum likelihood and runs until the
# residuals are at the integrator's level: a weighted RMS near 1e-6. The question is what it recovers.
_ev_batch() = Batch(iterations = 10, abs_tol = 1e-5)

@testset "simulate — the burn is in the data" begin
    stations = _ev_stations()
    truth = _ev_leo(_EV_LEO)
    with = ODProblem(propagators = [truth => _ev_leo_prop()], measurements = _ev_tracking(stations, [truth]),
                     events = [_ev_burn(truth, _EV_DV)])
    without = ODProblem(propagators = [truth => _ev_leo_prop()], measurements = _ev_tracking(stations, [truth]))
    a = simulate(with; _EV_TIMES..., noise = false)
    b = simulate(without; _EV_TIMES..., noise = false)
    @test !isempty(a)
    @test to_posvel(truth) == _EV_LEO                       # the truth spacecraft is not moved
    # Before the burn the two agree; after it they do not.
    dt(r) = (AstroSolve._od_order(r.epoch) - AstroSolve._od_order(_EV_T0)) * 86400.0
    key(r) = (typeof(r), r.participants[1], round(dt(r)))
    common = [key(r) for r in a if dt(r) < 1800.0]
    bmap = Dict(key(r) => r.value for r in b)
    amap = Dict(key(r) => r.value for r in a)
    @test all(k -> isapprox(amap[k], bmap[k]; atol = 1e-9), common)
    after = [k for k in keys(amap) if k[3] > 1800.0 && haskey(bmap, k)]
    @test !isempty(after) && any(k -> abs(amap[k] - bmap[k]) > 1e-3, after)
    @test all(r -> r.participants[2] == "LEO", a)
end

@testset "recover one inertial burn, state known" begin
    stations = _ev_stations()
    truth = _ev_leo(_EV_LEO)
    data = simulate(ODProblem(propagators = [truth => _ev_leo_prop()], measurements = _ev_tracking(stations, [truth]),
                              events = [_ev_burn(truth, _EV_DV; axes = Inertial())]); _EV_TIMES..., noise = false)

    sc = _ev_leo(_EV_LEO)
    tcm = _ev_burn(sc, _EV_DV .* 1.2 .+ [0.0, 0.0005, 0.0]; axes = Inertial())
    problem = ODProblem(propagators = [sc => _ev_leo_prop()], measurements = _ev_tracking(stations, [sc]),
                        solve_for = [Vary(delta_v, tcm)], events = [tcm])
    fit = solve!(problem, data; method = _ev_batch())
    @test fit.converged
    @test fit.labels == ["TCM Δvx", "TCM Δvy", "TCM Δvz"]
    @test norm(fit.estimate - _EV_DV) < 1e-8                   # 10 µm/s
    @test delta_v(tcm) == fit.estimate                         # written back onto the maneuver
    @test fit.iterations <= 5                                    # correct partials converge fast
    @test maximum(abs, fit.residuals) < 1e-6
end

@testset "recover a VNB burn with the state and drag coefficient" begin
    stations = _ev_stations()
    truth = _ev_leo(_EV_LEO)
    data = simulate(ODProblem(propagators = [truth => _ev_leo_prop()], measurements = _ev_tracking(stations, [truth]),
                              events = [_ev_burn(truth, _EV_DV)]); _EV_TIMES..., noise = false)

    guess = _EV_LEO .+ [0.5, -0.5, 0.3, 5e-4, -5e-4, 3e-4]
    sc = _ev_leo(guess; c_d = 2.0)
    tcm = _ev_burn(sc, _EV_DV .* 1.1)
    problem = ODProblem(propagators = [sc => _ev_leo_prop()], measurements = _ev_tracking(stations, [sc]),
                        solve_for = [Vary(state, sc),
                                     Vary(delta_v, tcm),
                                     Vary(drag_coefficient, sc)],
                        events = [tcm])
    fit = solve!(problem, data; method = _ev_batch())
    @test fit.converged
    @test fit.labels[7:10] == ["TCM ΔvV", "TCM ΔvN", "TCM ΔvB", "LEO drag coefficient"]
    @test norm(fit.estimate[1:3] - _EV_LEO[1:3]) < 1e-5        # a centimetre
    @test norm(fit.estimate[4:6] - _EV_LEO[4:6]) < 1e-8
    @test norm(fit.estimate[7:9] - _EV_DV) < 1e-7
    @test abs(fit.estimate[10] - 2.2) < 1e-3
    @test to_posvel(sc) ≈ fit.estimate[1:6]
    @test drag_coefficient(sc) == fit.estimate[10]
    @test fit.iterations <= 6
    # The covariance is a covariance, and the errors sit inside it.
    @test isposdef(Symmetric(fit.covariance))
    @test fit.sigma ≈ sqrt.(diag(fit.covariance))
end

# Two of a burn's three components estimated, the normal one held at its true zero: the held
# component takes no column, keeps its value exactly, and the other two come back as they do
# when the whole burn is estimated. Batch drops the column from the rows, EKF from the
# rows and the transition.
@testset "estimate some components of a burn, hold the rest" begin
    stations = _ev_stations()
    truth = _ev_leo(_EV_LEO)
    data = simulate(ODProblem(propagators = [truth => _ev_leo_prop()], measurements = _ev_tracking(stations, [truth]),
                              events = [_ev_burn(truth, _EV_DV)]); _EV_TIMES..., noise = false)
    guess = _EV_LEO .+ [0.5, -0.5, 0.3, 5e-4, -5e-4, 3e-4]

    sc = _ev_leo(guess)
    tcm = _ev_burn(sc, [_EV_DV[1] * 1.1, 0.0, _EV_DV[3] * 1.1])
    problem = ODProblem(propagators = [sc => _ev_leo_prop()], measurements = _ev_tracking(stations, [sc]),
                        solve_for = [Vary(state, sc), Vary(delta_v, tcm; components = (1, 3))], events = [tcm])
    fit = solve!(problem, data; method = _ev_batch())
    @test fit.converged
    @test fit.labels[7:8] == ["TCM ΔvV", "TCM ΔvB"]
    @test length(fit.estimate) == 8
    @test norm(fit.estimate[7:8] - _EV_DV[[1, 3]]) < 1e-7
    @test delta_v(tcm)[2] == 0.0                                  # held
    @test delta_v(tcm)[[1, 3]] == fit.estimate[7:8]
    batch = fit.estimate

    sc = _ev_leo(guess)
    tcm = _ev_burn(sc, [_EV_DV[1] * 1.1, 0.0, _EV_DV[3] * 1.1])
    problem = ODProblem(propagators = [sc => _ev_leo_prop()], measurements = _ev_tracking(stations, [sc]),
                        solve_for = [Vary(state, sc), Vary(delta_v, tcm; components = (1, 3))], events = [tcm])
    fit = solve!(problem, data; method = SRIF(iterations = 10, abs_tol = 1e-5))
    @test fit.converged
    @test norm(fit.estimate[7:8] - batch[7:8]) < 1e-9
    @test delta_v(tcm)[2] == 0.0

    sc = _ev_leo(guess)
    tcm = _ev_burn(sc, [_EV_DV[1] * 1.1, 0.0, _EV_DV[3] * 1.1])
    problem = ODProblem(propagators = [sc => _ev_leo_prop()], measurements = _ev_tracking(stations, [sc]),
                        solve_for = [Vary(state, sc; covariance = Matrix(_EV_P_STATE)),
                                     Vary(delta_v, tcm; components = (1, 3), sigma = 1e-3)], events = [tcm])
    fit = solve!(problem, data; method = EKF(iterations = 3, smoother = RTS()))
    @test length(fit.estimate) == 8
    @test norm(fit.estimate[7:8] - _EV_DV[[1, 3]]) < 1e-6
    @test delta_v(tcm)[2] == 0.0
end

@testset "components names what a Vary estimates" begin
    sc = _ev_leo(_EV_LEO)
    tcm = _ev_burn(sc, _EV_DV)
    @test Vary(delta_v, tcm; components = 2).components == [2]
    @test Vary(delta_v, tcm; components = [3, 1]).components == [1, 3]           # the quantity's order
    @test AstroSolve.length_of(Vary(delta_v, tcm; components = (1, 3))) == 2
    v = Vary(delta_v, tcm; components = (1, 3))
    @test AstroSolve.current_value(v) == _EV_DV[[1, 3]]
    AstroSolve.assign!(v, [0.004, 0.005])
    @test delta_v(tcm) == [0.004, 0.0, 0.005]
    @test_throws ArgumentError Vary(delta_v, tcm; components = 4)
    @test_throws ArgumentError Vary(delta_v, tcm; components = ())
    @test_throws ArgumentError Vary(delta_v, tcm; components = (1, 1))
    @test_throws ArgumentError Vary(delta_v, tcm; components = :V)               # a burn names no components
    problem = ODProblem(propagators = [sc => _ev_leo_prop()], measurements = _ev_tracking(_ev_stations(), [sc]),
                        solve_for = [Vary(state, sc; components = (1, 2, 3))])
    @test_throws ArgumentError solve!(problem, simulate(problem; _EV_TIMES..., noise = false); method = _ev_batch())
end

@testset "recover two burns on two spacecraft tracked by the same stations" begin
    stations = _ev_stations()
    t_leo, t_meo = _ev_leo(_EV_LEO), _ev_meo(_EV_MEO)
    dv_meo = [-0.001, 0.0005, 0.0]
    data = simulate(ODProblem(propagators = [t_leo => _ev_leo_prop(), t_meo => _ev_meo_prop()],
                              measurements = _ev_tracking(stations, [t_leo, t_meo]),
                              events = [_ev_burn(t_leo, _EV_DV; t = 1800.0, name = "LEO burn"),
                                        _ev_burn(t_meo, dv_meo; t = 2700.0, name = "MEO burn")]);
                    _EV_TIMES..., noise = false)
    @test any(r -> r.participants[2] == "LEO", data) && any(r -> r.participants[2] == "MEO", data)

    leo, meo = _ev_leo(_EV_LEO .+ [0.2, -0.1, 0.1, 1e-4, -1e-4, 1e-4]), _ev_meo(_EV_MEO .+ [-0.3, 0.2, 0.1, -1e-4, 1e-4, 1e-4])
    b1 = _ev_burn(leo, _EV_DV .* 1.1; t = 1800.0, name = "LEO burn")
    b2 = _ev_burn(meo, dv_meo .* 0.9; t = 2700.0, name = "MEO burn")
    problem = ODProblem(propagators = [leo => _ev_leo_prop(), meo => _ev_meo_prop()],
                        measurements = _ev_tracking(stations, [leo, meo]),
                        solve_for = [Vary(state, leo), Vary(state, meo),
                                     Vary(delta_v, b1), Vary(delta_v, b2)],
                        events = [b1, b2])
    layout = TrajectoryLayout(problem)
    @test length(layout.integration_groups) == 2
    @test dynamics_columns(layout, leo) == vcat(1:6, 13:15)
    @test dynamics_columns(layout, meo) == vcat(7:12, 16:18)
    fit = solve!(problem, data; method = _ev_batch())
    @test fit.converged
    @test norm(fit.estimate[1:3] - _EV_LEO[1:3]) < 1e-5
    @test norm(fit.estimate[7:9] - _EV_MEO[1:3]) < 1e-4
    @test norm(fit.estimate[13:15] - _EV_DV) < 1e-7
    @test norm(fit.estimate[16:18] - dv_meo) < 1e-6
    @test fit.iterations <= 6

    # Without the second participant the records of one station cannot be told apart.
    bare = [typeof(r)(r.epoch, r.value, r.participants[1:1]) for r in data]
    @test_throws ArgumentError solve!(problem, bare; method = _ev_batch())
end

@testset "recover a burn before the epoch from a backward arc" begin
    # The estimate's epoch is after the burn: the data before it is fit on the backward integration.
    stations = _ev_stations()
    t0 = _ev_at(3600.0)
    truth = _ev_leo(_EV_LEO)
    full = simulate(ODProblem(propagators = [truth => _ev_leo_prop()], measurements = _ev_tracking(stations, [truth]),
                              events = [_ev_burn(truth, _EV_DV; t = 1800.0)]); _EV_TIMES..., noise = false)
    # The truth at the later epoch, read off the same trajectory.
    td = TrajectoryData(TrajectoryLayout(truth => _ev_leo_prop(); events = [_ev_burn(truth, _EV_DV; t = 1800.0)]), _ev_at(5400.0))
    y_truth = state(td, truth, t0)

    sc = Spacecraft(state = CartesianState(y_truth .+ [0.3, -0.2, 0.1, 2e-4, -1e-4, 1e-4]), time = t0, mass = 1000.0,
                    name = "LEO", coord_sys = CoordinateSystem(earth, ICRF()), drag = SphericalDrag(c_d = 2.2, drag_area = 10.0))
    tcm = _ev_burn(sc, _EV_DV .* 1.1; t = 1800.0)
    problem = ODProblem(propagators = [sc => _ev_leo_prop()], measurements = _ev_tracking(stations, [sc]),
                        solve_for = [Vary(state, sc), Vary(delta_v, tcm)],
                        events = [tcm])
    fit = solve!(problem, full; method = _ev_batch())
    @test fit.converged
    @test norm(fit.estimate[1:3] - y_truth[1:3]) < 1e-5
    @test norm(fit.estimate[7:9] - _EV_DV) < 1e-7
end

@testset "the estimator refuses what it cannot fit" begin
    stations = _ev_stations()
    sc = _ev_leo(_EV_LEO)
    problem = ODProblem(propagators = [sc => _ev_leo_prop()], measurements = _ev_tracking(stations, [sc]),
                        solve_for = [Vary(state, sc; covariance = _EV_P_STATE)])
    data = simulate(problem; span = (_EV_T0 + 60 / 86400, _EV_T0 + 600 / 86400), dt = 60.0, noise = false)
    @test_throws ArgumentError solve!(problem, AstroSolve.AbstractObservation[]; method = Batch())
    # A quantity with no tag cannot be estimated.
    other = ODProblem(propagators = [sc => _ev_leo_prop()], measurements = _ev_tracking(stations, [sc]),
                      solve_for = [Vary(epoch, sc)])
    @test_throws ArgumentError solve!(other, data; method = Batch())
    # An event on a spacecraft with no propagator, and a problem with two propagators for one spacecraft.
    stray = _ev_meo(_EV_MEO)
    @test_throws ArgumentError ODProblem(propagators = [sc => _ev_leo_prop()], measurements = _ev_tracking(stations, [sc]),
                                         events = [_ev_burn(stray, _EV_DV)])
    @test_throws ArgumentError ODProblem(propagators = [sc => _ev_leo_prop(), sc => _ev_leo_prop()],
                                         measurements = _ev_tracking(stations, [sc]))
    @test_throws ArgumentError ODProblem(spacecraft = sc, propagators = [sc => _ev_leo_prop()],
                                         measurements = _ev_tracking(stations, [sc]))
end

nothing
