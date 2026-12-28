# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Measurement and observation input checks, error messages and accessors, each pinned at the case
# the 2026-11-05 production review of AstroModels reproduced, before these moved to AstroSolve.

using Test
using AstroEpochs, AstroSolve

const _MI_T = Time("2020-06-01T00:00:00", UTC(), ISOT())
_mi_msg(f) = try f(); "" catch e; sprint(showerror, e) end

@testset "measurement constructors refuse invalid values" begin
    path = SignalPath("DSS-14", "Sat", "DSS-14")
    @test_throws ArgumentError TwoWayRange(path; bias = NaN)
    @test_throws ArgumentError TwoWayRange(path; time_bias = Inf)
    @test_throws ArgumentError TwoWayDoppler(path; count_time = Inf)
    @test_throws ArgumentError TwoWayDoppler(path; count_time = -1.0)
    @test_throws ArgumentError bias!(TwoWayRange(path); to = NaN)
    @test_throws ArgumentError time_bias!(TwoWayRange(path); to = NaN)
    @test_throws ArgumentError Observation(TwoWayDoppler, _MI_T, 1.0, "A", "B", "A"; count_time = Inf)
    @test_throws ArgumentError AstroSolve.sigma(SunAngleNoise([10.0 => 1.0, 3.0 => 2.0]), NaN)
end

@testset "error messages" begin
    @test occursin("a participant is a spacecraft, a station or a name", _mi_msg(() -> SignalPath(1, 2)))
    msg = _mi_msg(() -> Observation(TwoWayRange, _MI_T, 1.0, "A", "B"; integration_ref = :end))
    @test occursin("takes the keywords", msg) && occursin("delay", msg)
    @test_throws ArgumentError Observation(TwoWayDoppler, _MI_T, 1.0, "A", "B"; modulus = 1.0)
end

@testset "observations" begin
    o = Observation(TwoWayDoppler, _MI_T, 1.2e-3, "DSS-14", "Sat", "DSS-14"; count_time = 60.0)
    @test o isa TwoWayDopplerObservation
    @test AstroSolve.value(o) == 1.2e-3
    @test AstroSolve.participants(o) == ["DSS-14", "Sat", "DSS-14"]
    @test AstroSolve.timetag(o) === :receive
    @test AstroSolve.integration_ref(o) === :middle
    @test AstroSolve.units(o) == "km/s"
    @test AstroSolve.details_text(o) == "count 60.0 s"
    @test occursin("count 60.0 s", sprint(show, o))
    @test observation_type(TwoWayDoppler) === TwoWayDopplerObservation
    @test measurement_type(TwoWayDopplerObservation) === TwoWayDoppler

    r = Observation(TwoWayRange, _MI_T, 4030.0, "DSS-14", "Sat", "DSS-14"; delay = 1.2e-6, modulus = 1000.0)
    @test AstroSolve.signal_delay(r) == 1.2e-6
    @test AstroSolve.range_modulus(r) == 1000.0
    @test AstroSolve.value_correction(r) == 0.0
    @test_throws ArgumentError Observation(TwoWayRange, _MI_T, 1.0, "A", "B"; timetag = :sent)
    @test_throws ArgumentError Observation(TwoWayRange, _MI_T, 1.0, "A", "B"; delay = -1.0)
end
