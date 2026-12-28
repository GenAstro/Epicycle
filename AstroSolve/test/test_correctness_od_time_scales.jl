# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Orbit determination with the spacecraft's epoch in any time scale, over an arc that crosses a leap
# second.
#
# The truth is the definition: the same instant written in TT, TDB or UTC is the same problem, so a
# fit must not depend on which one the user wrote. The arc crosses the 2016-12-31 leap second on
# purpose. Counting elapsed time in UTC there would put the later records a full second out, about
# 7 km along track, and the fits would not agree.

using Test
using AstroEpochs
using AstroUniverse
using AstroStates
using AstroFrames
using AstroModels
using AstroProp
using AstroSolve
using LinearAlgebra
using OrdinaryDiffEqHighOrderRK: DP8

const _SCALES_Y = [6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]
const _SCALES_GUESS = _SCALES_Y .+ [0.5, -0.5, 0.25, 5e-4, -5e-4, 2.5e-4]
const _SCALES_EPOCH_TT = Time("2016-12-31T23:30:00.000", UTC(), ISOT()).tt

_scales_station() = GroundStation(name = "DSS-14", body = earth, latitude = 35.4267, longitude = -116.89,
                                  altitude = 1.0, min_elevation = -90.0)
_scales_propagator() = OrbitPropagator(ForceModel(PointMassGravity(earth, ())),
                                       IntegratorConfig(DP8(); dt = 60.0, reltol = 1e-11, abstol = 1e-11))
_scales_tracking(station, sc) = AbstractMeasurement[
    TwoWayRange(SignalPath(station, sc, station);   noise = MeasurementNoise(15.0e-3)),
    TwoWayDoppler(SignalPath(station, sc, station); noise = MeasurementNoise(2.0e-5))]

_scales_truth(epoch) = Spacecraft(state = CartesianState(copy(_SCALES_Y)), time = epoch, name = "truth")

function _scales_records(epoch, station; kwargs...)
    truth = _scales_truth(epoch)
    return simulate(_scales_tracking(station, truth), _scales_propagator(); kwargs...)
end

function _scales_fit(epoch, records, station)
    sat = Spacecraft(state = CartesianState(copy(_SCALES_GUESS)), time = epoch, name = "estimate")
    y0  = Vary(state, sat; guess = _SCALES_GUESS, sigma = [10.0, 10.0, 10.0, 0.1, 0.1, 0.1])
    problem = ODProblem(spacecraft = sat, propagator = _scales_propagator(),
                        measurements = _scales_tracking(station, sat), solve_for = [y0])
    return solve!(problem, records; method = Batch(iterations = 8, abs_tol = 1e-6))
end

@testset "OD — the epoch's time scale does not change the fit" begin
    station = _scales_station()
    start, stop = _SCALES_EPOCH_TT, _SCALES_EPOCH_TT + 1 / 24
    records = _scales_records(_SCALES_EPOCH_TT, station; span = (start, stop), dt = 120.0, seed = 42)
    @test records[1].epoch.tt.isot < "2017-01-01T00:00:00.000" < records[end].epoch.tt.isot

    base = _scales_fit(_SCALES_EPOCH_TT, records, station)
    @test base.converged
    @test norm(base.estimate[1:3] - _SCALES_Y[1:3]) < 1.0

    for epoch in (_SCALES_EPOCH_TT.tdb, _SCALES_EPOCH_TT.utc, _SCALES_EPOCH_TT.tai)
        fit = _scales_fit(epoch, records, station)
        @test fit.converged
        @test norm(fit.estimate[1:3] - base.estimate[1:3]) < 1e-6       # km
        @test norm(fit.estimate[4:6] - base.estimate[4:6]) < 1e-9       # km/s
    end
end

@testset "OD — simulate works from any epoch scale, and takes epochs in any scale" begin
    station = _scales_station()
    t1, t2 = _SCALES_EPOCH_TT + 600.0 / 86400, _SCALES_EPOCH_TT + 3000.0 / 86400
    base = _scales_records(_SCALES_EPOCH_TT, station; at = [t1, t2], noise = false)
    @test length(base) == 4
    for epoch in (_SCALES_EPOCH_TT.tdb, _SCALES_EPOCH_TT.utc, _SCALES_EPOCH_TT.tai)
        # The records are stamped in the spacecraft's scale, and the same instants.
        records = _scales_records(epoch, station; at = [t1.utc, t2.tdb], noise = false)
        @test length(records) == 4
        @test all(r -> r.epoch.scale === epoch.scale, records)
        for (a, b) in zip(base, records)
            @test abs(a.epoch.tt - b.epoch.tt) * 86400 < 1e-5
            @test a.value ≈ b.value rtol = 1e-9
        end
    end
end

@testset "phase time — seconds from a UTC epoch are elapsed seconds, across a leap second" begin
    a = Time("2016-12-31T23:59:00.000", UTC(), ISOT())
    @test AstroSolve._epoch_after(a, 121.0).isot == "2017-01-01T00:01:00.000"
    @test AstroSolve._epoch_after(a, 60.5).isot == "2016-12-31T23:59:60.500"
    @test AstroSolve._epoch_after(a, 0.0).scale === UTC()
    tt = a.tt
    @test AstroSolve._epoch_after(tt, 86400.0) == tt + 1.0
end

nothing
