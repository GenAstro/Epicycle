# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Tracking compared with an ephemeris, with no fit: the simulated noise comes back along the orbit
# the tracking was made from, whatever is outside the ephemeris is left out and said to be, and the
# summary says what it was computed along.

using Test, Statistics, AstroSolve, AstroModels, AstroProp, AstroEpochs, AstroFrames, AstroStates, AstroUniverse

@testset "ephemeris_residuals" begin
    epoch = Time("2026-03-01T00:00:00", UTC(), ISOT())
    gs = GroundStation(name = "GS1", body = earth, latitude = 35.0, longitude = -116.0, altitude = 1.0, min_elevation = 5.0)
    truth = Spacecraft(name = "Sat", time = epoch, state = CartesianState([7000.0, 0, 1000.0, 0, 5.0, 5.5]),
                       coord_sys = CoordinateSystem(earth, ICRF()))
    prop = OrbitPropagator(ForceModel(PointMassGravity(earth, ())), IntegratorConfig(Vern9(); abstol = 1e-12, reltol = 1e-12))

    simulated = measurements([TwoWayRange, TwoWayDoppler], truth, [gs])
    simulated[TwoWayRange].sigma = 0.001
    simulated[TwoWayDoppler].sigma = 1e-6
    simulated[TwoWayDoppler].count_time = 10.0
    records = simulate(simulated, prop; span = (epoch, epoch + 1.0), dt = 60.0, seed = 2)

    # An ephemeris of half the day.
    flown = Spacecraft(truth)
    propagate!(prop, flown, StopAt(flown, PropDurationSeconds(), 43200.0))

    tracking = measurements(records, truth, [gs])
    tracking[TwoWayRange].sigma = 0.001
    tracking[TwoWayDoppler].sigma = 1e-6

    table = ephemeris_residuals(tracking, flown)
    @test table isa ResidualTable
    @test length(table) == length(records)
    used = filter(r -> r.used, table)
    @test length(used) == count(r -> r.epoch - epoch < 0.5 - 1e-3, table)
    @test all(r -> r.reason === :coverage && isnan(r.residual), filter(r -> !r.used, table))
    range = [r.residual for r in used if r.type == "TwoWayRange"]
    doppler = [r.residual for r in used if r.type == "TwoWayDoppler"]
    @test 0.7e-3 < std(range) < 1.4e-3                  # km, the simulated noise
    @test 0.7e-6 < std(doppler) < 1.4e-6                # km/s
    @test all(r -> r.computed ≈ r.observed - r.residual, used)
    @test all(r -> r.ratio ≈ r.residual / r.sigma, used)

    # One type, and a span.
    @test all(r -> r.type == "TwoWayRange", ephemeris_residuals(tracking, flown, TwoWayRange))
    @test_throws ArgumentError ephemeris_residuals(tracking[TwoWayRange], flown, TwoWayDoppler)
    short = ephemeris_residuals(tracking, flown; span = (epoch, epoch + 0.1))
    @test all(r -> r.epoch - epoch <= 0.1, short) && length(short) < length(table)
    @test_throws ArgumentError ephemeris_residuals(tracking, flown; span = (epoch + 5, epoch + 6))

    # The summary says it is no fit, and what was left out.
    summary = ephemeris_residuals(tracking, flown; by = :type)
    @test summary isa ResidualSummary
    text = sprint(print, summary)
    @test occursin("no fit", text) && occursin("left out:", text) && occursin("outside the ephemeris", text)
    @test !occursin("weighted RMS", text)
    @test_throws ArgumentError ephemeris_residuals(tracking, flown; by = :nope)

    # An ephemeris about another body gives the same residuals, the frame being only how it was written.
    other = SpacecraftHistory([HistorySegment(s.times, [CartesianState(to_vector(CartesianState(Coordinate(y, s.coordinate_system, t), CoordinateSystem(sun, ICRF()))))
                                                        for (t, y) in zip(s.times, s.states)], CoordinateSystem(sun, ICRF())) for s in flown.history.segments if !isempty(s)])
    about_sun = filter(r -> r.used, ephemeris_residuals(tracking, other))
    @test length(about_sun) == length(used)

    # The fit's editing: a record 100 sigma off goes at once and keeps its residual, the sigma edit
    # then settles at three times the weighted RMS, and a rule leaves out what it selects.
    wild = copy(records)
    i = findfirst(r -> r isa TwoWayRangeObservation && r.epoch - epoch < 0.4, wild)
    wild[i] = AstroSolve._od_with(wild[i], :value, wild[i].value + 0.5)
    edited_set = measurements(wild, truth, [gs])
    edited_set[TwoWayRange].sigma = 0.001
    edited_set[TwoWayDoppler].sigma = 1e-6
    raw = ephemeris_residuals(edited_set, flown)
    edited = ephemeris_residuals(edited_set, flown; editing = SigmaEdit(initial = 100.0, multiplier = 3.0))
    @test maximum(abs(r.ratio) for r in raw if r.used) > 100
    @test count(r -> r.reason === :sigma && abs(r.ratio) > 100, edited) == 1
    @test all(r -> isfinite(r.residual), filter(r -> r.reason === :sigma, edited))
    level = 3 * sqrt(mean(abs2, [r.ratio for r in edited if r.used]))
    @test all(r -> abs(r.ratio) <= level, filter(r -> r.used, edited))
    @test all(r -> abs(r.ratio) > level, filter(r -> r.reason === :sigma, edited))
    @test occursin("sigma edit", sprint(print, ephemeris_residuals(edited_set, flown; editing = 3.0, by = :type)))
    no_range = ephemeris_residuals(edited_set, flown; editing = Editor(Reject(TwoWayRange; reason = "no range")))
    @test all(r -> r.type != "TwoWayRange" || r.reason === Symbol("no range") || r.reason === :coverage, no_range)
    @test all(r -> r.reason !== Symbol("no range") || isfinite(r.residual), no_range)

    # By pass: one link's records with no gap over an hour, and a bias over a pass leaves its
    # standard deviation as it was.
    passes = ephemeris_residuals(tracking, flown, TwoWayRange; by = :pass)
    @test length(passes) > 1 && all(p -> occursin("GS1 → Sat → GS1, 2026-03-01T", p.group), passes)
    @test sum(p -> p.records, passes) == count(r -> r.type == "TwoWayRange", table)
    tracking[TwoWayRange].bias = 0.25
    shifted = ephemeris_residuals(tracking, flown, TwoWayRange; by = :pass)
    tracking[TwoWayRange].bias = 0.0
    @test all(((a, b),) -> a.used < 2 || isapprox(a.std, b.std; atol = 1e-9), zip(passes, shifted))
    @test all(((a, b),) -> a.used == 0 || abs(a.mean - b.mean - 0.25) < 1e-9, zip(passes, shifted))

    # An ephemeris is of one spacecraft.
    second = Spacecraft(truth; name = "Sat2")
    two = vcat(tracking, measurements([TwoWayRange], second, [gs]))
    @test_throws ArgumentError ephemeris_residuals(two, flown)

    # Nothing to compare.
    @test_throws ArgumentError ephemeris_residuals(simulated, flown)
    @test_throws ArgumentError ephemeris_residuals(tracking, SpacecraftHistory())
end
