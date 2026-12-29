# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# state_at and coverage on hand-built histories. The motion is a straight line at constant
# velocity, which Lagrange interpolation reproduces exactly, so every expected state is exact.

using Test
using StaticArrays: SVector
using AstroStates, AstroEpochs, AstroFrames, AstroUniverse, AstroModels
using AstroRoutines: Lagrange

const _HE_T0 = Time("2026-10-21T00:00:00", TAI(), ISOT())
const _HE_CS = CoordinateSystem(earth, ICRF())
_he_t(s) = _HE_T0 + s / 86400.0
_he_state(s; vy = 7.5) = CartesianState([7000.0, vy * s, 0.0, 0.0, vy, 0.0])
_he_segment(secs; vy = 7.5, kw...) =
    HistorySegment([_he_t(s) for s in secs], [_he_state(s; vy) for s in secs], _HE_CS; kw...)
function _he_history(segs...)
    h = SpacecraftHistory()
    foreach(s -> push_segment!(h, s), segs)
    return h
end
_he_y(c) = to_vector(CartesianState(c))[2]
_he_vy(c) = to_vector(CartesianState(c))[5]

@testset "state_at and coverage" begin
    @testset "interpolates inside a segment" begin
        h = _he_history(_he_segment(0:60:1200))
        @test _he_y(state_at(h, _he_t(330.0))) ≈ 7.5 * 330.0 rtol = 1e-12
        c = coverage(h)
        @test length(c) == 1
        @test abs((c[1][2] - _he_t(1200.0)) * 86400) < 1e-6
    end

    @testset "a maneuver's epoch gives the state after it" begin
        # A maneuver records a one-point segment between the propagations either side of it.
        before = _he_segment(0:60:600)
        burn   = HistorySegment([_he_t(600.0)], [_he_state(600.0; vy = 7.6)], _HE_CS)
        after  = HistorySegment([_he_t(s) for s in 600:60:1200],
                                [CartesianState([7000.0, 7.5 * 600 + 7.6 * (s - 600), 0.0, 0.0, 7.6, 0.0]) for s in 600:60:1200],
                                _HE_CS)
        h = _he_history(before, burn, after)
        @test _he_vy(state_at(h, _he_t(600.0))) == 7.6
        @test _he_vy(state_at(h, _he_t(600.0 + 5e-7))) ≈ 7.6 rtol = 1e-12
        @test _he_vy(state_at(h, _he_t(300.0))) == 7.5
    end

    @testset "a backward propagation's segment" begin
        h = _he_history(_he_segment(1200:-60:0))
        c = coverage(h)
        @test abs((c[1][1] - _he_t(0.0)) * 86400) < 1e-6
        @test abs((c[1][2] - _he_t(1200.0)) * 86400) < 1e-6
        @test _he_y(state_at(h, _he_t(330.0))) ≈ 7.5 * 330.0 rtol = 1e-12
        @test _he_y(state_at(h, _he_t(1200.0))) ≈ 7.5 * 1200.0 rtol = 1e-12
    end

    @testset "a usable span wider than the data covers only the data" begin
        md = Dict{String,Any}("useable_start" => _he_t(-100.0), "useable_stop" => _he_t(4000.0))
        h = _he_history(_he_segment(0:60:3600; metadata = md))
        c = coverage(h)
        @test abs((c[1][1] - _he_t(0.0)) * 86400) < 1e-6
        @test abs((c[1][2] - _he_t(3600.0)) * 86400) < 1e-6
        @test_throws ArgumentError state_at(h, _he_t(3900.0))
        # A narrower one limits what is covered.
        md2 = Dict{String,Any}("useable_start" => _he_t(600.0), "useable_stop" => _he_t(1200.0))
        h2 = _he_history(_he_segment(0:60:3600; metadata = md2))
        @test_throws ArgumentError state_at(h2, _he_t(300.0))
        @test _he_y(state_at(h2, _he_t(900.0))) ≈ 7.5 * 900.0 rtol = 1e-12
    end

    @testset "errors" begin
        h = _he_history(_he_segment(0:60:600), _he_segment(1200:60:1800))
        gap = try state_at(h, _he_t(900.0)); "" catch e; sprint(showerror, e) end
        @test occursin("in a gap. The history before it ends", gap)
        @test_throws ArgumentError state_at(h, _he_t(2000.0))           # no extrapolation
        @test_throws ArgumentError state_at(h, _he_t(0.0); side = :first)
        @test_throws ArgumentError state_at(SpacecraftHistory(), _he_t(0.0))

        overlapping = _he_history(_he_segment(0:60:600), _he_segment(300:60:900; vy = 7.6))
        @test_throws ArgumentError state_at(overlapping, _he_t(450.0))
        overlapping.overlap = :oldest
        @test _he_vy(state_at(overlapping, _he_t(450.0))) ≈ 7.5 rtol = 1e-12
        overlapping.overlap = :newest
        @test _he_vy(state_at(overlapping, _he_t(450.0))) ≈ 7.6 rtol = 1e-12
        @test length(coverage(overlapping)) == 1
    end
end

@testset "HistorySegment invariants" begin
    s = _he_state(0.0)
    @test_throws ArgumentError HistorySegment(Time{Float64}[], [s], _HE_CS, "raw", Dict{String,Any}())
    @test_throws ArgumentError HistorySegment([_he_t(0.0), _he_t(60.0), _he_t(30.0)], [s, s, s], _HE_CS)
    @test_throws ArgumentError HistorySegment([_he_t(0.0), _he_t(0.0)], [s, s], _HE_CS)
    @test length(HistorySegment([_he_t(60.0), _he_t(0.0)], [s, s], _HE_CS).times) == 2

    # The segment keeps a copy, so a later change to the input state does not reach it.
    seg = HistorySegment([_he_t(0.0)], [s], _HE_CS)
    s.position = SVector(1.0, 2.0, 3.0)
    @test to_vector(seg.states[1])[1] == 7000.0
end

@testset "a history's segments, and one segment evaluated alone" begin
    first_arc, second_arc = _he_segment(0:60:600), _he_segment(1200:60:1800; vy = 7.6)
    h = _he_history(first_arc, second_arc)
    push_segment!(h, HistorySegment(Time{Float64}[], CartesianState{Float64}[], _HE_CS))   # no data: left out
    @test AstroModels.segments(h) == [first_arc, second_arc]
    @test AstroModels.segments(Spacecraft(history = h)) == [first_arc, second_arc]

    # One segment's own points, even where the history would refuse the time as in no usable span.
    @test _he_vy(state_at(second_arc, _he_t(1500.0))) ≈ 7.6 rtol = 1e-12
    @test _he_y(state_at(first_arc, _he_t(600.0) + 0.5e-6 / 86400)) ≈ 7.5 * 600.0 rtol = 1e-12
    err = try state_at(first_arc, _he_t(900.0)); "" catch e; sprint(showerror, e) end
    @test occursin("outside the segment's data", err) && occursin("no extrapolation", err)
end

# The history's rules for segments that meet, overlap or repeat, and for recording one sample at a
# time. Requirements AM-10.1 to AM-10.4, AM-20.2, AM-20.4 to AM-20.7 and AM-21.1.

_he_err(f) = try f(); "" catch e; e isa ArgumentError ? sprint(showerror, e) : rethrow() end
_he_from(file) = Dict{String,Any}("source" => (path = "C:/data/" * file,))

@testset "segments that meet at a maneuver" begin
    coast1 = _he_segment(0:60:600)
    burn   = HistorySegment([_he_t(600.0)], [_he_state(600.0; vy = 7.6)], _HE_CS; name = "maneuver")
    coast2 = HistorySegment([_he_t(s) for s in 600:60:1200],
                            [CartesianState([7000.0, 4500.0 + 7.6 * (s - 600), 0.0, 0.0, 7.6, 0.0]) for s in 600:60:1200], _HE_CS)
    h = _he_history(coast1, burn, coast2)
    @test _he_vy(state_at(h, _he_t(600.0))) == 7.6                      # after the burn
    @test _he_vy(state_at(h, _he_t(600.0); side = :before)) == 7.5      # before it
    # Half a microsecond before the burn is the first coast's: the file-precision allowance does
    # not decide between segments.
    @test _he_vy(state_at(h, _he_t(600.0 - 0.5e-6))) == 7.5
    @test length(coverage(h)) == 1

    # A burn at the end of the record: after it is the burn's own state.
    h2 = _he_history(coast1, burn)
    @test _he_vy(state_at(h2, _he_t(600.0))) == 7.6
    @test _he_vy(state_at(h2, _he_t(600.0); side = :before)) == 7.5

    # Covered time's own ends: within 1 µs is taken as the end; beyond it is not covered.
    @test _he_y(state_at(h, _he_t(1200.0 + 0.5e-6))) ≈ 4500.0 + 7.6 * 600 rtol = 1e-12
    @test _he_y(state_at(h, _he_t(-0.5e-6))) ≈ 0.0 atol = 1e-9
    @test occursin("no extrapolation", _he_err(() -> state_at(h, _he_t(1200.0 + 2e-6))))
end

@testset "overlapping segments" begin
    # Identical spans: ambiguous at their shared start and stop as well as inside.
    h = _he_history(_he_segment(0:60:600), _he_segment(0:60:600; vy = 7.6))
    for s in (0.0, 300.0, 600.0)
        msg = _he_err(() -> state_at(h, _he_t(s)))
        @test occursin("covered by segments 1 and 2, which overlap", msg)
    end
    h.overlap = :oldest
    @test [_he_vy(state_at(h, _he_t(s))) for s in (0.0, 300.0, 600.0)] == [7.5, 7.5, 7.5]
    h.overlap = :newest
    @test [_he_vy(state_at(h, _he_t(s))) for s in (0.0, 300.0, 600.0)] == [7.6, 7.6, 7.6]
    h.overlap = [1]
    @test _he_vy(state_at(h, _he_t(600.0))) == 7.5
    @test_throws ArgumentError (h.overlap = :later)

    # A shared stop only: ambiguous at the stop, and one segment alone before the overlap.
    h = _he_history(_he_segment(0:60:1200), _he_segment(600:60:1200; vy = 7.6))
    @test occursin("which overlap", _he_err(() -> state_at(h, _he_t(1200.0))))
    @test _he_vy(state_at(h, _he_t(300.0))) == 7.5
    @test _he_vy(state_at(h, _he_t(600.0); side = :before)) == 7.5      # the overlap starts at 600

    # By file: every segment from the preferred file wins where it overlaps; the other fills in.
    predicted  = _he_segment(0:60:1200; metadata = _he_from("predict.oem"))
    definitive = _he_segment(0:60:600; vy = 7.6, metadata = _he_from("definitive.oem"))
    h = _he_history(predicted, definitive)
    h.overlap = ["definitive.oem"]
    @test _he_vy(state_at(h, _he_t(300.0))) == 7.6
    @test _he_vy(state_at(h, _he_t(900.0))) == 7.5
    # Two segments of the preferred file that overlap each other still need a number.
    h = _he_history(predicted, definitive, _he_segment(300:60:600; vy = 7.7, metadata = _he_from("definitive.oem")))
    h.overlap = ["definitive.oem"]
    @test occursin("all \"definitive.oem\"", _he_err(() -> state_at(h, _he_t(450.0))))
    h.overlap = [3, "definitive.oem"]
    @test _he_vy(state_at(h, _he_t(450.0))) ≈ 7.7 rtol = 1e-12

    # A segment recorded twice is not an overlap.
    h = _he_history(_he_segment(0:60:600), _he_segment(0:60:600))
    @test _he_vy(state_at(h, _he_t(300.0))) == 7.5

    # coverage and state_at agree: one interval, with states throughout once a choice is made.
    h = _he_history(_he_segment(0:60:600), _he_segment(300:60:900; vy = 7.6))
    h.overlap = :newest
    (a, b) = only(coverage(h))
    @test all(s -> state_at(h, _he_t(s)) isa Any, 0:30:900)
    @test abs((b - a) * 86400 - 900.0) < 1e-6
end

@testset "recording one sample at a time" begin
    h = SpacecraftHistory()
    @test occursin("no segment is open", _he_err(() -> record!(h, _he_t(0.0), _he_state(0.0))))
    @test occursin("no segment is open", _he_err(() -> end_segment!(h)))

    start_segment!(h, _HE_CS; name = "coast 1")
    x = [7000.0, 0.0, 0.0, 0.0, 7.5, 0.0]
    record!(h, _he_t(0.0), x)
    x[2] = 99.0                                                           # changing the input afterward
    for s in 60:60:600
        record!(h, _he_t(s), _he_state(s))
    end
    @test to_vector(h[1].states[1])[2] == 0.0                             # does not reach the record
    @test _he_y(state_at(h, _he_t(330.0))) ≈ 7.5 * 330.0 rtol = 1e-12     # readable while open
    @test occursin("does not continue segment \"coast 1\"", _he_err(() -> record!(h, _he_t(300.0), _he_state(300.0))))
    @test occursin("does not continue", _he_err(() -> record!(h, _he_t(600.0), _he_state(600.0))))
    @test occursin("\"coast 1\" is still open", _he_err(() -> start_segment!(h, _HE_CS)))
    @test occursin("\"coast 1\" is still open", _he_err(() -> push_segment!(h, _he_segment(600:60:900))))
    record!(h, _he_t(660.0), _he_state(660.0))
    @test _he_y(state_at(h, _he_t(630.0))) ≈ 7.5 * 630.0 rtol = 1e-12     # a new sample is seen at once
    end_segment!(h)
    @test contains(sprint(show, h), "  12 states")

    # The block form ends the segment however it exits, keeping what was recorded.
    @test_throws ErrorException start_segment!(h, _HE_CS; name = "coast 2") do
        record!(h, _he_t(660.0), _he_state(660.0))
        record!(h, _he_t(720.0), _he_state(720.0))
        error("integrator failed")
    end
    @test h.open === :none
    @test length(h[2].times) == 2

    # Backward: the first step sets the direction.
    hb = SpacecraftHistory()
    start_segment!(hb, _HE_CS) do
        record!(hb, _he_t(600.0), _he_state(600.0))
        record!(hb, _he_t(540.0), _he_state(540.0))
        @test occursin("does not continue", _he_err(() -> record!(hb, _he_t(570.0), _he_state(570.0))))
        record!(hb, _he_t(480.0), _he_state(480.0))
    end
    @test _he_y(state_at(hb, _he_t(500.0))) ≈ 7.5 * 500.0 rtol = 1e-12

    # The recording flags route a new segment; with both off it goes nowhere and record! is quiet.
    hi = SpacecraftHistory()
    hi.record_iterations = true
    start_segment!(hi, _HE_CS; name = "iterate") do
        record!(hi, _he_t(0.0), _he_state(0.0))
    end
    @test isempty(hi.segments) && length(hi.iterations) == 1
    hi.record_iterations = false; hi.record_segments = false
    start_segment!(hi, _HE_CS) do
        record!(hi, _he_t(0.0), _he_state(0.0))
    end
    @test isempty(hi.segments) && length(hi.iterations) == 1
end

@testset "segment invariants on every constructor" begin
    s = _he_state(0.0)
    # Epoch order is by instant, whatever the time scales.
    u = Time("2020-01-01T00:00:00", UTC(), ISOT())
    @test_throws ArgumentError HistorySegment([u, u.tai], [s, s], _HE_CS)
    @test length(HistorySegment([u.tai, u + 10 / 86400, (u + 20 / 86400).tai], [s, s, s], _HE_CS).times) == 3
    # The five-argument constructor checks and copies too.
    raw = [_he_state(0.0), _he_state(60.0), _he_state(120.0)]
    @test_throws ArgumentError HistorySegment(_he_t.([0.0, 120.0, 60.0]), raw, _HE_CS, "raw", Dict{String,Any}())
    seg = HistorySegment(_he_t.([0.0, 60.0, 120.0]), raw, _HE_CS, "raw", Dict{String,Any}())
    raw[1].position = SVector(1.0, 2.0, 3.0)
    @test to_vector(seg.states[1])[1] == 7000.0
    # A usable span that misses the data is refused when the segment is built.
    md = Dict{String,Any}("useable_start" => _he_t(2000.0), "useable_stop" => _he_t(3000.0))
    @test occursin("does not overlap its data", _he_err(() -> _he_segment(0:60:600; metadata = md)))
    md = Dict{String,Any}("useable_start" => _he_t(-3000.0), "useable_stop" => _he_t(-2000.0))
    @test occursin("does not overlap its data", _he_err(() -> _he_segment(0:60:600; metadata = md)))
end

@testset "a sample added around the history is still seen" begin
    h = _he_history(_he_segment(0:60:600))
    @test length(coverage(h)) == 1
    push!(h[1].times, _he_t(660.0)); push!(h[1].states, _he_state(660.0))
    @test abs((only(coverage(h))[2] - _he_t(660.0)) * 86400) < 1e-6
end

@testset "a segment of few points is read with its velocities" begin
    # A circular orbit, so that the state between the points is exact
    r, mu = 6800.0, 398600.4418
    n = sqrt(mu / r^3)
    orbit(s) = [r * cos(n * s), r * sin(n * s), 0.0, -r * n * sin(n * s), r * n * cos(n * s), 0.0]
    segment(secs; kw...) = HistorySegment([_he_t(s) for s in secs], [CartesianState(orbit(s)) for s in secs], _HE_CS; kw...)
    off(h, s) = (d = to_vector(CartesianState(state_at(h, _he_t(s)))) - orbit(s); (sqrt(sum(abs2, d[1:3])), sqrt(sum(abs2, d[4:6]))))

    # Two points 120 s apart: 15.6 km off in the middle when read by positions alone
    dr, dv = off(_he_history(segment((0.0, 120.0))), 60.0)
    @test dr < 0.01                          # km
    @test dv < 2e-4                          # km/s

    # More points only help, up to the eight that Lagrange degree 7 needs, and either way of flight
    for N in 3:9, back in (false, true)
        secs = collect(range(0.0, 120.0; length = N))
        h = _he_history(segment(back ? reverse(secs) : secs))
        worst = maximum(first(off(h, s)) for s in range(0.0, 120.0; length = 41))
        @test worst < 1e-4
    end

    # A method the segment declares is kept
    declared = _he_history(segment((0.0, 120.0); metadata = Dict{String,Any}("interpolation" => Lagrange(1))))
    @test first(off(declared, 60.0)) > 10
end
