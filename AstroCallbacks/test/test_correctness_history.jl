# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# =============================================================================
# `history`.
#
# The property that matters is that a walk re-applies each `Calc` to every
# recorded sample rather than evaluating it once — which is why a `Calc` must
# keep its parts, and why a closure cannot be a column.
#
# `report` used to be tested here too. It moved to `EpicycleIO` with the
# function, along with the row-integrity tests that go with it.
# =============================================================================

using Test
using AstroCallbacks
using AstroModels
using AstroStates
using AstroEpochs
using AstroFrames
using AstroUniverse

const _H_EPOCH = Time(2458849.5, 0.0, TDB(), JD())

"""A spacecraft with a short recorded history, built without propagating."""
function _recorded(samples = 5)
    sat = Spacecraft(CartesianState([7000.0, 0.0, 1300.0, 0.0, 7.35, 1.0]), _H_EPOCH;
                     coord_sys = CoordinateSystem(earth, ICRF()), name = "rec")
    start_segment!(sat.history, CoordinateSystem(earth, ICRF()); name = "seg") do
        for k in 0:samples - 1
            record!(sat.history, Time(2458849.5 + k * 0.01, 0.0, TDB(), JD()),
                    CartesianState([7000.0 + 10k, 100.0k, 1300.0, 0.0, 7.35, 1.0]))
        end
    end
    return sat
end

@testset "a walk re-applies the Calc to every sample" begin
    sat = _recorded()
    eq  = CoordinateSystem(earth, MJ2000Eq())

    x = history(Calc(position_x, sat, eq))
    @test length(x) == 5

    # Each entry is that sample's value, not the spacecraft's current one
    # repeated — which is exactly what a closure would have produced.
    @test length(unique(x)) == 5
    @test !all(==(position_x(sat, eq)), x)
end

@testset "one walk serves several columns, in several frames" begin
    sat = _recorded()
    eq  = CoordinateSystem(earth, MJ2000Eq())
    ec  = CoordinateSystem(earth, MJ2000Ec())

    t, r_eq, r_ec = history(Calc(epoch, sat),
                            Calc(position_vector, sat, eq),
                            Calc(position_vector, sat, ec))

    @test length(t) == length(r_eq) == length(r_ec) == 5
    @test t[1] isa Time

    # The ecliptic column is genuinely a different frame, not a copy. The
    # obliquity rotation moves Y and Z by hundreds of km at this altitude.
    @test maximum(abs.(r_eq[1] .- r_ec[1])) > 100.0

    # X is the rotation axis, so it is untouched.
    @test r_eq[1][1] ≈ r_ec[1][1] rtol = 1e-12
end

@testset "a single Calc returns a bare vector" begin
    sat = _recorded()
    @test history(Calc(position_x, sat, CoordinateSystem(earth, MJ2000Eq()))) isa Vector
end

@testset "different subjects are different series" begin
    # Two recordings with their own sample times, so two walks and two columns
    # that need not be the same length.
    a, b = _recorded(), _recorded(6)

    eq = CoordinateSystem(earth, MJ2000Eq())
    xa, xb = history(Calc(position_x, a, eq), Calc(position_x, b, eq))
    @test length(xa) == 5
    @test length(xb) == 6
end

@testset "nothing recorded says so" begin
    bare = Spacecraft(CartesianState([7000.0, 0.0, 0.0, 0.0, 7.5, 0.0]), _H_EPOCH;
                      coord_sys = CoordinateSystem(earth, ICRF()), name = "bare")
    e = try; history(Calc(position_x, bare)); nothing; catch e; e; end
    @test e isa ArgumentError
    @test occursin("bare has no recorded states. Propagate it first.", e.msg)

    # Segments with no samples in them are nothing recorded too, not empty columns.
    start_segment!(bare.history, CoordinateSystem(earth, ICRF()); name = "empty") do
    end
    e = try; history(Calc(position_x, bare)); nothing; catch e; e; end
    @test e isa ArgumentError
    @test occursin("no recorded states", e.msg)

    # A spacecraft built not to record names the setting that stopped it.
    off = Spacecraft(CartesianState([7000.0, 0.0, 0.0, 0.0, 7.5, 0.0]), _H_EPOCH;
                     coord_sys = CoordinateSystem(earth, ICRF()), name = "off",
                     save_history = false)
    e = try; history(Calc(position_x, off)); nothing; catch e; e; end
    @test e isa ArgumentError
    @test occursin("off records no history because it has save_history = false", e.msg)
end

# A quantity that reads a second spacecraft. Both move in straight lines, which every interpolator
# reproduces exactly, so the expected values come from the motion itself rather than from the code.

const _DAY = 86400.0

"""
Record straight-line motion as one segment: velocity `v`, and position `r0` at day `t0` (days from
the epoch), at each of `days`.
"""
function _record_line!(sat, days, r0, v; t0 = 0.0, name = "line")
    start_segment!(sat.history, CoordinateSystem(earth, ICRF()); name = name) do
        for d in days
            record!(sat.history, Time(2458849.5, d, TDB(), JD()),
                    CartesianState(vcat(r0 .+ v .* ((d - t0) * _DAY), v)))
        end
    end
    return sat
end

_line_sat(name) = Spacecraft(CartesianState([7000.0, 0.0, 0.0, 0.0, 7.5, 0.0]), _H_EPOCH;
                             coord_sys = CoordinateSystem(earth, ICRF()), name = name)

_separation(p, q) = norm(position_vector(p) - position_vector(q))
_relative_speed(p, q) = norm(velocity_vector(p) - velocity_vector(q))

@testset "a second spacecraft is read at each sample's epoch, not at its current state" begin
    ra, va = [7000.0, 0.0, 0.0], [0.0, 7.5, 0.0]
    rb, vb = [7000.0, 0.0, 0.0], [0.0, 7.5, 0.2]
    a = _record_line!(_line_sat("a"), 0.0:0.01:0.04, ra, va)
    b = _record_line!(_line_sat("b"), 0.0:0.007:0.042, rb, vb)     # its own sample times

    d = history(Calc(_separation, a, b))
    truth = [norm((ra .+ va .* (t * _DAY)) .- (rb .+ vb .* (t * _DAY))) for t in 0.0:0.01:0.04]
    @test d[1] == 0.0
    @test all(isapprox.(d[2:end], truth[2:end]; rtol = 1e-9))

    # Naming the walked spacecraft twice reads the sample both times.
    @test all(history(Calc(_separation, a, a)) .== 0.0)
end

@testset "across a maneuver, a second spacecraft is read on the sample's side" begin
    # b changes velocity at day 0.02, where a's history also has a segment boundary. a's last
    # sample before the boundary sees b's old velocity, and its first sample after sees the new one.
    r0, v1, v2 = [7000.0, 0.0, 0.0], [0.0, 7.5, 0.0], [0.0, 7.6, 0.1]
    r1 = r0 .+ v1 .* (0.02 * _DAY)
    a = _line_sat("a")
    _record_line!(a, 0.0:0.01:0.02, r0, v1; name = "before")
    _record_line!(a, 0.02:0.01:0.04, r1, v1; t0 = 0.02, name = "after")
    b = _line_sat("b")
    _record_line!(b, 0.0:0.005:0.02, r0, v1; name = "before")
    _record_line!(b, 0.02:0.005:0.04, r1, v2; t0 = 0.02, name = "after")

    s = history(Calc(_relative_speed, a, b))
    @test length(s) == 6
    @test s[3] == 0.0                                # day 0.02, before b's burn
    @test s[4] ≈ norm(v2 .- v1) rtol = 1e-12         # day 0.02, after it
end

@testset "a second spacecraft without data at a sample's epoch says so" begin
    a = _record_line!(_line_sat("a"), 0.0:0.01:0.04, [7000.0, 0.0, 0.0], [0.0, 7.5, 0.0])
    b = _record_line!(_line_sat("short"), 0.0:0.01:0.02, [7000.0, 0.0, 0.0], [0.0, 7.5, 0.1])
    e = try; history(Calc(_separation, a, b)); nothing; catch e; e; end
    @test e isa ArgumentError
    @test occursin("short", e.msg)
    @test occursin("does not cover", e.msg)
end

# A propagator records in its own frame, which need not be the spacecraft's. A quantity read
# without a coordinate system must read in the spacecraft's frame, as it does called directly.

@testset "samples are read in the spacecraft's own frame" begin
    # Recorded in MJ2000Eq axes; the spacecraft is carried in MJ2000Ec. The ecliptic is the
    # equator turned about x by the J2000 obliquity, so the expected values are a plain rotation.
    eq = CoordinateSystem(earth, MJ2000Eq())
    ec = CoordinateSystem(earth, MJ2000Ec())
    sat = Spacecraft(CartesianState([7000.0, 0.0, 0.0, 0.0, 7.5, 0.0]), _H_EPOCH;
                     coord_sys = ec, name = "ecliptic")
    recorded = [[7000.0, 300.0, 1200.0, -0.4, 7.4, 0.9], [6900.0, 900.0, 1300.0, -1.2, 7.3, 0.8]]
    start_segment!(sat.history, eq; name = "eq") do
        for (k, x) in enumerate(recorded)
            record!(sat.history, Time(2458849.5, 0.01k, TDB(), JD()), CartesianState(x))
        end
    end

    ε = deg2rad(84381.448 / 3600)                     # J2000 mean obliquity, IAU 1976
    R = [1 0 0; 0 cos(ε) sin(ε); 0 -sin(ε) cos(ε)]
    expected = [vcat(R * x[1:3], R * x[4:6]) for x in recorded]

    r = history(Calc(position_vector, sat))
    @test all(isapprox(r[k], expected[k][1:3]; rtol = 1e-9) for k in 1:2)
    s = history(Calc(state, sat))
    @test all(isapprox(s[k], expected[k]; rtol = 1e-9) for k in 1:2)
    # A column that names its frame is unchanged.
    @test all(isapprox(p, x[1:3]; rtol = 1e-12)
              for (p, x) in zip(history(Calc(position_vector, sat, eq)), recorded))
end

@testset "a quantity history cannot read says why" begin
    sat = _recorded()
    _mass(sc) = sc.mass                                   # not recorded
    for q in (_mass, sc -> sc.drag)
        e = try; history(Calc(q, sat)); nothing; catch e; e; end
        @test e isa ArgumentError
        @test occursin("cannot be read from history", e.msg)
    end
end
