# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Simulated tracking data.
#
# `simulate` produces the observations a known trajectory would have produced, which is what a
# study, a test or a documentation page needs and what the estimators read. The checks here are
# against things that hold by construction rather than against recorded numbers: a noiseless
# measurement equals the predictor the estimator itself uses, a seeded run repeats, a station that
# cannot see the spacecraft records nothing, and a batch fit of noiseless data returns the state
# the data was made from.
#
# The visibility check is the one worth stating. `is_visible` was two different functions of the
# same name — AstroModels' station cutoff and a permissive fallback inside Measurements — so a
# station in a signal path was never asked whether the spacecraft was above its horizon. The
# elevation test below fails against that.

using AstroSolve
using AstroSolve: simulate
using AstroModels
using AstroProp
using AstroStates
using AstroEpochs
using AstroFrames
using AstroUniverse
using EpicycleBase
using LinearAlgebra
using OrdinaryDiffEqHighOrderRK: DP8
using Test

const _SIM_EPOCH = AstroEpochs.Time("2020-03-01T00:00:00.000", TT(), ISOT())
const _SIM_TRUTH = [6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]
const _SIM_SIG_R = 15.0e-3      # km
const _SIM_SIG_D = 2.0e-5       # km/s

_sim_station(; min_elevation = -90.0) =
    GroundStation(name = "DSS-14", body = earth, latitude = 35.4267, longitude = -116.89,
                  altitude = 1.0, min_elevation = min_elevation)

_sim_prop() = OrbitPropagator(ForceModel(PointMassGravity(earth, ())),
                              IntegratorConfig(DP8(); dt = 60.0, reltol = 1e-12, abstol = 1e-12))

_sim_sc(y = _SIM_TRUTH; name = "Sat") =
    Spacecraft(state = CartesianState(copy(y)), time = _SIM_EPOCH,
               coord_sys = CoordinateSystem(earth, ICRF()), name = name)

_sim_tracking(gs, sc) = AbstractMeasurement[
    TwoWayRange(SignalPath(gs, sc, gs);   noise = MeasurementNoise(_SIM_SIG_R)),
    TwoWayDoppler(SignalPath(gs, sc, gs); noise = MeasurementNoise(_SIM_SIG_D))]

# The epoch `s` seconds after the spacecraft's.
_sim_at(s) = _SIM_EPOCH + s / 86400

@testset "simulate — a record per measurement per epoch, in time order" begin
    gs, sc = _sim_station(), _sim_sc()
    times  = 60.0:60.0:600.0
    recs   = simulate(_sim_tracking(gs, sc), _sim_prop(); span = (_sim_at(60), _sim_at(600)), dt = 60.0)

    # With no elevation cutoff every epoch yields both measurements.
    @test length(recs) == 2 * length(times)
    @test count(r -> r isa TwoWayRangeObservation, recs) == length(times)
    @test count(r -> r isa TwoWayDopplerObservation, recs) == length(times)
    @test all(r -> r.participants[1] == "DSS-14", recs)
    @test issorted([Float64(r.epoch - _SIM_EPOCH) for r in recs])

    # The epochs are the ones asked for. The tolerance is microseconds because an epoch is a
    # Julian date in days, which resolves to about that in double precision.
    range_times = [Float64(r.epoch - _SIM_EPOCH) * 86400.0
                   for r in recs if r isa TwoWayRangeObservation]
    @test range_times ≈ collect(times) atol = 1e-4

    # The spacecraft handed in is left at its epoch: simulation flies a copy.
    @test Float64(sc.time - _SIM_EPOCH) == 0.0
    @test to_posvel(sc) == _SIM_TRUTH
end

@testset "simulate — the epochs run from start every step, to the last at or before stop" begin
    gs, sc = _sim_station(), _sim_sc()
    range_only = _sim_tracking(gs, sc)[1:1]
    seconds(recs) = [AstroSolve._seconds_between(_SIM_EPOCH, r.epoch) for r in recs]

    # Start is observed, and a stop off the grid is not.
    @test seconds(simulate(range_only, _sim_prop(); span = (_sim_at(0), _sim_at(650)), dt = 60.0, noise = false)) ≈
          0.0:60.0:600.0 atol = 1e-9
    # A stop on the grid is, and a stop equal to start gives that one epoch.
    @test length(simulate(range_only, _sim_prop(); span = (_sim_at(0), _sim_at(600)), dt = 60.0)) == 11
    @test length(simulate(range_only, _sim_prop(); span = (_sim_at(120), _sim_at(120)), dt = 60.0)) == 1
end

@testset "simulate — a noiseless record is the predictor the estimator uses" begin
    # Truth: the observed value with `noise = false` is the same number the estimator computes for
    # the same state and epoch, so a fit of it has identically zero residual.
    gs, sc = _sim_station(), _sim_sc()
    recs = simulate(_sim_tracking(gs, sc), _sim_prop(); at = [_sim_at(300), _sim_at(600)], noise = false)

    truth = _sim_sc()
    propagate!(_sim_prop(), truth, StopAt(truth, PropDurationSeconds(), 300.0))
    y = to_posvel(truth)
    specs = _sim_tracking(gs, truth)
    at(y, t) = p -> p isa Spacecraft ? y : vcat(AstroModels.get_state(p, t)...)
    @test recs[1].value ≈ AstroSolve.predict(specs[1], truth.time, at(y, truth.time)) atol = 1e-9
    @test recs[2].value ≈ AstroSolve.predict(specs[2], truth.time, at(y, truth.time)) atol = 1e-10

    # Noise is added when asked for, and it is the size the measurement declares.
    noisy = simulate(_sim_tracking(gs, sc), _sim_prop(); at = [_sim_at(300), _sim_at(600)], seed = 1)
    @test noisy[1].value != recs[1].value
    @test abs(noisy[1].value - recs[1].value) < 10 * _SIM_SIG_R
end

@testset "simulate — a seed repeats a run, and a different seed does not" begin
    gs, sc = _sim_station(), _sim_sc()
    a = simulate(_sim_tracking(gs, sc), _sim_prop(); span = (_sim_at(60), _sim_at(300)), dt = 60.0, seed = 42)
    b = simulate(_sim_tracking(gs, sc), _sim_prop(); span = (_sim_at(60), _sim_at(300)), dt = 60.0, seed = 42)
    c = simulate(_sim_tracking(gs, sc), _sim_prop(); span = (_sim_at(60), _sim_at(300)), dt = 60.0, seed = 43)
    @test [r.value for r in a] == [r.value for r in b]
    @test [r.value for r in a] != [r.value for r in c]
end

@testset "simulate — a station records only what it can see" begin
    # One revolution from one station: a cutoff of 5° leaves a single pass, and a cutoff no orbit
    # clears leaves nothing. Against the permissive fallback both would record every epoch.
    sc    = _sim_sc()
    times = (span = (_sim_at(60), _sim_at(5400)), dt = 60.0)
    open_sky = simulate(_sim_tracking(_sim_station(), sc), _sim_prop(); times...)
    masked   = simulate(_sim_tracking(_sim_station(min_elevation = 5.0), sc), _sim_prop(); times...)
    closed   = simulate(_sim_tracking(_sim_station(min_elevation = 89.0), sc), _sim_prop(); times...)

    @test length(open_sky) == 2 * 90
    @test 0 < length(masked) < length(open_sky)
    @test isempty(closed)

    # What survives the cutoff is contiguous in time: a pass, not scattered epochs.
    t_pass = sort!(unique([Float64(r.epoch - _SIM_EPOCH) * 86400.0 for r in masked]))
    @test all(isapprox.(diff(t_pass), 60.0; atol = 1e-4))
end

@testset "simulate — noiseless data fits back to the state it was made from" begin
    # End to end, against the estimator: a batch fit of noiseless single-station data returns the
    # truth state, from a guess a kilometre and a metre per second away.
    gs    = _sim_station(min_elevation = 5.0)
    truth = _sim_sc(; name = "Sat")
    recs  = simulate(_sim_tracking(gs, truth), _sim_prop(); span = (_sim_at(30), _sim_at(21600)), dt = 30.0, noise = false)
    @test length(recs) > 50

    guess = _SIM_TRUTH .+ [1.0, -1.0, 0.5, 1e-3, -1e-3, 5e-4]
    sat   = _sim_sc(guess; name = "Sat")
    y0    = Vary(state, sat; guess = guess,
                 sigma = [10.0, 10.0, 10.0, 0.1, 0.1, 0.1])
    problem = ODProblem(spacecraft = sat, propagator = _sim_prop(),
                        measurements = _sim_tracking(gs, sat), solve_for = [y0])

    result = solve!(problem, recs; method = Batch(iterations = 10, abs_tol = 1e-9))
    @test result.converged
    @test maximum(abs, result.estimate[1:3] .- _SIM_TRUTH[1:3]) < 1e-3     # a metre
    @test maximum(abs, result.estimate[4:6] .- _SIM_TRUTH[4:6]) < 1e-6     # a millimetre per second

    # The ODProblem carries the same three arguments, so it can be simulated from directly.
    from_problem = simulate(problem; span = (_sim_at(30), _sim_at(600)), dt = 30.0, noise = false)
    direct = simulate(problem.measurements, only(problem.propagators); span = (_sim_at(30), _sim_at(600)), dt = 30.0, noise = false)
    @test [r.value for r in from_problem] == [r.value for r in direct]
    # Each record names the participants of its path, in order.
    @test all(r -> r.participants == ["DSS-14", "Sat", "DSS-14"], from_problem)
end

@testset "simulate — bad input is refused where it is found" begin
    gs, sc = _sim_station(), _sim_sc()
    specs  = _sim_tracking(gs, sc)

    @test_throws ArgumentError simulate(AbstractMeasurement[], _sim_prop(); at = [_sim_at(60)])
    @test_throws ArgumentError simulate(specs, _sim_prop(); at = typeof(_SIM_EPOCH)[])
    @test_throws ArgumentError simulate(specs, _sim_prop(); at = [_sim_at(120), _sim_at(60)])
    @test_throws ArgumentError simulate(specs, _sim_prop(); at = [_sim_at(-60), _sim_at(60)])
    @test_throws ArgumentError simulate(specs, _sim_prop(); span = (_sim_at(60), _sim_at(600)), dt = 0.0)
    @test_throws ArgumentError simulate(specs, _sim_prop(); span = (_sim_at(600), _sim_at(60)), dt = 60.0)

    msg = try
        simulate(specs, _sim_prop(); at = [_sim_at(120), _sim_at(60)])
    catch e
        sprint(showerror, e)
    end
    @test occursin("ascend", msg)
end

@testset "simulate — a Sun-angle noise weights each record at its own Sun-Earth-probe angle" begin
    # The angle at the Earth between the Sun and the spacecraft, from the trajectory and the
    # ephemeris, and the sigma the estimator gives a record there.
    gs, sc = _sim_station(), _sim_sc()
    noise = SunAngleNoise([150.0 => 1e-3, 30.0 => 1e-1])
    m = TwoWayRange(SignalPath(gs, sc, gs); noise)
    problem = ODProblem(spacecraft = sc, propagator = _sim_prop(), measurements = AbstractMeasurement[m])
    td = AstroProp.TrajectoryData(TrajectoryLayout(problem; varied = false), (_SIM_EPOCH, _sim_at(3600)); initial_time = _SIM_EPOCH)
    for s in (0.0, 1200.0, 3000.0)
        t = _sim_at(s)
        r = state(td, sc, t)[1:3]                                             # geocentric, km
        sun_dir = AstroUniverse.translate(earth, AstroUniverse.sun, t)
        angle = acosd(dot(r, sun_dir) / (norm(r) * norm(sun_dir)))
        @test AstroSolve._od_sun_angle(td.layout, m, t, r) ≈ angle atol = 1e-9
        @test AstroSolve._od_sigma(td, m, t) ≈ AstroSolve.sigma(noise, angle) rtol = 1e-12
    end
    # A noise with no angle keeps its own sigma.
    plain = TwoWayRange(SignalPath(gs, sc, gs); noise = MeasurementNoise(0.02))
    @test AstroSolve._od_sigma(td, plain, _SIM_EPOCH) == 0.02
end
