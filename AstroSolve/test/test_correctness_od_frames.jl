# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Participants about different bodies.
#
# A spacecraft's trajectory is about its propagator's centre and a station's state about the body
# it stands on. Until 2026-10-19 `Geometric` differenced the two as they came, so a lunar orbiter
# tracked from an Earth station was computed as if it orbited the Earth, about 384 000 km out, and
# the station's elevation check was handed the Moon-centred position as if it were Earth-centred.
# The checks here compute the range from the ephemeris directly, and confirm that a path wholly
# about the Earth is computed exactly as before.

using AstroSolve
using AstroSolve: ODProblem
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

# A signal model that applies nothing an observation carries, to see what the default refuses.
struct _NoCorrections <: AstroSolve.AbstractSignalModel end

# The geometric value of an observation and its row in the trajectory's varied columns.
_fr_observe(td, m, obs) = ((value, partials) = AstroSolve.observe(Geometric(), m, obs, td); (value, AstroSolve._od_row(td, partials)))

const _FR_EPOCH = AstroEpochs.Time("2020-03-01T00:00:00.000", TT(), ISOT())

_fr_station(; min_elevation = -90.0) =
    GroundStation(name = "DSS-14", body = earth, latitude = 35.4267, longitude = -116.89,
                  altitude = 1.0, min_elevation = min_elevation)

_fr_prop(body) = OrbitPropagator(ForceModel(PointMassGravity(body, ())),
                                 IntegratorConfig(DP8(); dt = 60.0, reltol = 1e-12, abstol = 1e-12))

# A trajectory over the first hour and the observation of `m` at `s` seconds.
function _fr_setup(sc, prop, m)
    problem = ODProblem(spacecraft = sc, propagator = prop, measurements = [m])
    layout = AstroProp.TrajectoryLayout(problem; varied = false)
    td = AstroProp.TrajectoryData(layout, (_FR_EPOCH, _FR_EPOCH + 1 / 24); initial_time = _FR_EPOCH)
    return td
end

@testset "Geometric — a lunar orbiter tracked from the Earth" begin
    gs = _fr_station()
    lro = Spacecraft(state = CartesianState([1838.0, 0.0, 0.0, 0.0, 1.2, 1.0]), time = _FR_EPOCH,
                     coord_sys = CoordinateSystem(moon, ICRF()), name = "LRO")
    m = TwoWayRange(SignalPath(gs, lro, gs); noise = MeasurementNoise(1e-3))
    td = _fr_setup(lro, _fr_prop(moon), m)
    t = _FR_EPOCH + 600 / 86400
    obs = AstroSolve.observation(m, t)

    value, H = _fr_observe(td, m, obs)

    # The same range from the ephemeris: the station about the Earth, the Moon from the Earth, and
    # the orbiter about the Moon.
    r_gs, _ = get_state(gs, t)
    r_moon = AstroUniverse.translate(earth, moon, t)
    r_lro = state(td, lro, t)[1:3]
    @test value ≈ 2 * norm(r_moon + r_lro - r_gs) rtol = 1e-14
    @test 7.0e5 < value < 8.2e5            # twice the Earth-Moon distance, not twice LEO
    @test size(H) == (1, length(AstroProp.columns(td)))

    # The elevation check sees the orbiter where it is: near the Moon's direction from DSS-14.
    sees_moon = is_visible(_fr_station(min_elevation = 0.0), r_moon, t)
    gs0 = _fr_station(min_elevation = 0.0)
    m0 = TwoWayRange(SignalPath(gs0, lro, gs0); noise = MeasurementNoise(1e-3))
    td0 = _fr_setup(lro, _fr_prop(moon), m0)
    @test (AstroSolve.excluded(Geometric(), m0, AstroSolve.observation(m0, t), td0) === :none) == sees_moon
end

@testset "Geometric — a path about the Earth is computed as before" begin
    gs = _fr_station()
    sat = Spacecraft(state = CartesianState([6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]), time = _FR_EPOCH,
                     coord_sys = CoordinateSystem(earth, ICRF()), name = "Sat")
    for m in (TwoWayRange(SignalPath(gs, sat, gs); noise = MeasurementNoise(1e-3)),
              TwoWayDoppler(SignalPath(gs, sat, gs); noise = MeasurementNoise(1e-6)))
        td = _fr_setup(sat, _fr_prop(earth), m)
        t = _FR_EPOCH + 600 / 86400
        raw = p -> AstroSolve.posvel(td, p, t)
        # Every participant is about the Earth, so the states are passed through untouched.
        common, offset = AstroSolve.path_states(m.path, t, td)
        @test all(common(p) == raw(p) for p in m.path.participants)
        @test offset(earth) == zeros(3)
        @test AstroSolve.observe(Geometric(), m, AstroSolve.observation(m, t), td)[1] === predict(m, t, raw)
    end
end

@testset "Geometric — two-way range includes the path delay and the range modulus" begin
    # A tracking file can say the value carries a fixed delay along its path (TRANSMIT_DELAY_n and
    # RECEIVE_DELAY_n) and that the range is ambiguous by a modulus (RANGE_MODULUS). Geometric
    # two-way range includes both; a model that does not is refused when the problem is built.
    gs = _fr_station()
    sat = Spacecraft(state = CartesianState([6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]), time = _FR_EPOCH,
                     coord_sys = CoordinateSystem(earth, ICRF()), name = "Sat")
    m = TwoWayRange(SignalPath(gs, sat, gs); noise = MeasurementNoise(1e-3))
    td = _fr_setup(sat, _fr_prop(earth), m)
    t = _FR_EPOCH + 600 / 86400
    plain, H = _fr_observe(td, m, AstroSolve.observation(m, t))

    # The delay is light time the value includes.
    delayed = Observation(TwoWayRange, t, plain, "DSS-14", "Sat", "DSS-14"; delay = 2.0e-6)
    value, H2 = _fr_observe(td, m, delayed)
    @test value ≈ plain + 299792.458 * 2.0e-6 rtol = 1e-15
    @test H2 == H

    # A range modulus makes the value ambiguous: observe gives the whole range, and the estimator
    # takes the lane nearest the observed value, here the true range less three moduli plus 1.5 km.
    M = 1000.0
    ambiguous = Observation(TwoWayRange, t, plain - 3M + 1.5, "DSS-14", "Sat", "DSS-14"; modulus = M)
    value, _ = _fr_observe(td, m, ambiguous)
    @test value == plain
    @test AstroSolve.ambiguity(Geometric(), m, ambiguous) == M
    @test AstroSolve._od_lane!(AstroSolve._Lanes(), Geometric(), m, ambiguous, value) ≈ plain - 3M rtol = 1e-15
    @test isempty(AstroSolve.unapplied(Geometric(), m, ambiguous))

    # A correction the data has not applied (CCSDS 503.0-B-2 §3.4.15, as in annex example E-17) is
    # not in the observed value, so the computed value leaves it out too: the observed value plus
    # the correction is the range.
    pending = Observation(TwoWayRange, t, plain + 1.48, "DSS-14", "Sat", "DSS-14"; correction = -1.48)
    value, H3 = _fr_observe(td, m, pending)
    @test value ≈ plain + 1.48 rtol = 1e-15
    @test value - pending.value ≈ 0.0 atol = 1e-9
    @test H3 == H
    @test isempty(AstroSolve.unapplied(Geometric(), m, pending))

    # Doppler under Geometric does not apply a delay, and the problem says so before the fit.
    d = TwoWayDoppler(SignalPath(gs, sat, gs); noise = MeasurementNoise(1e-6))
    problem = ODProblem(spacecraft = sat, propagator = _fr_prop(earth), measurements = [d])
    obs = Observation(TwoWayDoppler, t, 0.0, "DSS-14", "Sat", "DSS-14"; count_time = 0.0, delay = 1.0e-6)
    msg = try; AstroSolve._od_measurements_of(problem, [obs]); ""; catch e; sprint(showerror, e); end
    @test occursin("a signal delay of 1.0e-6 s", msg) && occursin("TwoWayDoppler", msg)
    @test occursin("delay 1.0e-6 s", sprint(show, obs))

    # Geometric Doppler takes a correction not yet applied out of its computed value.
    rate, _ = _fr_observe(td, d, Observation(TwoWayDoppler, t, 0.0, "DSS-14", "Sat", "DSS-14"; count_time = 0.0))
    corrected = Observation(TwoWayDoppler, t, 0.0, "DSS-14", "Sat", "DSS-14"; count_time = 0.0, correction = 2.5e-4)
    rate2, _ = _fr_observe(td, d, corrected)
    @test rate2 ≈ rate - 2.5e-4 rtol = 1e-15
    @test isempty(AstroSolve.unapplied(Geometric(), d, corrected))

    # A model that does not apply a correction is refused before the fit, naming it.
    @test AstroSolve.unapplied(_NoCorrections(), m, pending) == ["a correction not yet applied of -1.48 km"]
end
