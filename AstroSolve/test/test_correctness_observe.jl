# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# `observe` outside any fit: a geometric measurement computed on a recorded history, against the
# closed form `predict` gives for the same states.

using Test
using StaticArrays: SVector
using AstroStates, AstroEpochs, AstroFrames, AstroUniverse, AstroModels, AstroSolve
using EpicycleBase: ModelVariable    # the binding the other test files import, so all of them load in one session

const _OB_T0 = Time("2026-10-21T00:00:00", TAI(), ISOT())
_ob_t(s) = _OB_T0 + s / 86400.0
# A straight line at constant velocity about the Earth, which the history interpolates exactly.
_ob_state(s) = CartesianState([7000.0 + 1.5 * s, 300.0 + 7.5 * s, 400.0, 1.5, 7.5, 0.0])
function _ob_history()
    h = SpacecraftHistory()
    push_segment!(h, HistorySegment([_ob_t(s) for s in 0:60:3600], [_ob_state(s) for s in 0:60:3600],
                                    CoordinateSystem(earth, ICRF())))
    return h
end

@testset "observe on a history" begin
    gs = GroundStation(name = "DSS-14", body = earth, latitude = 35.4, longitude = -116.9, altitude = 1.0)
    sat = Spacecraft(name = "Sat")
    h = _ob_history()
    t = _ob_t(1800.0)
    states(t) = p -> AstroSolve.posvel(h, p, t)

    @testset "the state source" begin
        @test AstroSolve.posvel(h, sat, t) ≈ to_vector(_ob_state(1800.0)) rtol = 1e-12
        @test AstroSolve.origin(h, sat) === earth
        @test AstroSolve.posvel(h, gs, t) == vcat(get_state(gs, t)...)
        @test AstroSolve.origin(h, gs) === earth
        err = try AstroSolve.posvel(h, (name = "Relay",), t); "" catch e; sprint(showerror, e) end
        @test occursin("Relay", err) && occursin("neither a spacecraft", err)
    end

    @testset "two-way range" begin
        m = TwoWayRange(SignalPath(gs, sat, gs); bias = 0.004)
        obs = Observation(TwoWayRange, t, NaN, "DSS-14", "Sat", "DSS-14")
        value, partials = observe(m, obs, h)
        @test value ≈ predict(m, t, states(t)) rtol = 1e-14
        rows = predict_partials(m, t, states(t))
        @test [s.participant for s in partials.states] == [gs, sat, gs]
        @test all(s.row ≈ r for (s, r) in zip(partials.states, rows))
        @test only(partials.parameters).variable == ModelVariable(m, Bias())
        @test only(partials.parameters).row == [1.0]

        # A time bias moves the epoch the value is computed at.
        time_bias!(m; to = 2.0)
        @test observe(m, obs, h)[1] ≈ predict(m, _ob_t(1802.0), states(_ob_t(1802.0))) rtol = 1e-14
    end

    @testset "counted two-way Doppler" begin
        m = TwoWayDoppler(SignalPath(gs, sat, gs); count_time = 60.0)
        obs = Observation(TwoWayDoppler, t, NaN, "DSS-14", "Sat", "DSS-14"; count_time = 10.0)
        @test AstroSolve.count_interval(m, obs) == 10.0           # the record's count, not the measurement's
        range = TwoWayRange(SignalPath(gs, sat, gs))
        ρ(s) = predict(range, _ob_t(s), states(_ob_t(s)))
        value, partials = observe(m, obs, h)
        @test value ≈ (ρ(1805.0) - ρ(1795.0)) / 10.0 rtol = 1e-10
        @test length(partials.states) == 6                          # each participant at each end of the count
        @test AstroSolve.window(Geometric(), m, obs) == (5.0, 5.0)
        @test AstroSolve.window(Geometric(), m, Observation(TwoWayDoppler, t, NaN, "DSS-14", "Sat", "DSS-14")) == (30.0, 30.0)
    end

    @testset "partials add and scale" begin
        m = TwoWayRange(SignalPath(gs, sat, gs))
        _, p = observe(m, Observation(TwoWayRange, t, NaN, "DSS-14", "Sat", "DSS-14"), h)
        q = 2 * p - p / 2
        @test length(q.states) == 2 * length(p.states)
        @test q.states[1].row ≈ 2 * p.states[1].row
        @test q.states[end].row ≈ -p.states[end].row / 2
        @test occursin("DSS-14 at", sprint(show, p)) && occursin("Bias of TwoWayRange", sprint(show, p))
    end
end
