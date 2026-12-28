# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# A solver varying when something happens: how long a coast lasts, and the epoch itself.
#
# Truth:
#   coast   **cross-transcription**. The coast a targeter finds by varying a duration must be the
#           one a quantity stop finds directly, by stopping where the radius reaches the target.
#   epoch   **analytic** for the write-back: days counted in TAI, so two seconds across the
#           2016-12-31 leap second land on 2017-01-01T00:00:00 UTC. The solve is checked by its
#           constraint, read through readers that are tested against GMAT.

using Test
using Epicycle
import EpicycleBase

const _VT_T0 = Time("2024-01-01T12:00:00", UTC(), ISOT())
_vt_sat() = Spacecraft(state = CartesianState([7000.0, 0.0, 0.0, 0.0, 7.5, 1.0]), time = _VT_T0)
# A quantity whose value is a string, settable, to check that Vary refuses what is not a number.
mutable struct _VtTagged; tag::String; end
tag_of(x::_VtTagged) = x.tag
EpicycleBase.set_quantity!(x::_VtTagged, ::typeof(tag_of); to) = (x.tag = to; x)

# Seconds between two epochs on one scale.
_vt_seconds(a, b) = abs(a - b) * 86400

_vt_prop() = OrbitPropagator(ForceModel(PointMassGravity(earth, ())),
                             IntegratorConfig(Tsit5(); dt = 10.0, reltol = 1e-12, abstol = 1e-12))

@testset "duration reads and writes a time stop" begin
    sat  = _vt_sat()
    stop = StopAt(sat, PropDurationSeconds(), 1500)       # an integer duration is held as a float
    @test duration(stop) === 1500.0
    @test duration!(stop; to = 1234.5) === stop && duration(stop) == 1234.5
    @test is_settable(stop, duration)
    @test_throws ArgumentError duration!(stop; to = NaN)
    @test duration(stop) == 1234.5                           # unchanged after the refusal
    @test duration(StopAt(sat, PropDurationDays(), 2.5)) == 2.5

    # A stop that is not a duration says what it is.
    e = try; duration(StopAt(position_x, sat; equals = 0.0)); nothing; catch e; e; end
    @test e isa ArgumentError && occursin("monitors a quantity", e.msg)
    @test !is_settable(StopAt(position_x, sat; equals = 0.0), duration)
end

@testset "a targeter varies a coast's duration, in one event" begin
    target = 7050.0
    sat, prop = _vt_sat(), _vt_prop()
    coast = StopAt(sat, PropDurationSeconds(), 1500.0)
    ev = Event(name = "Coast", event = () -> propagate!(prop, sat, coast),
               vars  = [Vary(duration, coast; lower_bound = 100.0, upper_bound = 4000.0)],
               funcs = [Constraint(position_magnitude, sat; equals = target)])
    seq = Sequence()
    add_sequence!(seq, ev)
    result = solve_trajectory!(seq)
    @test result.info === :Solve_Succeeded

    # The same crossing, found by a stop on the radius itself.
    direct = _vt_sat()
    sol = propagate!(_vt_prop(), direct, StopAt(position_magnitude, direct; equals = target, direction = 1))
    @test duration(coast) ≈ sol.t[end] atol = 1e-3           # seconds
end

@testset "an epoch is varied as days from the guess, and written back in its own scale" begin
    sat = _vt_sat()
    v = Vary(epoch, sat; guess = _VT_T0 + 0.5, lower_bound = _VT_T0, upper_bound = _VT_T0 + 1.0)
    @test _vt_seconds(epoch(sat), _VT_T0 + 0.5) < 1e-6        # the guess is written
    @test AstroSolve.get_sol_var(v) == [0.0]
    @test v.lower_bound ≈ [-0.5] && v.upper_bound ≈ [0.5]

    AstroSolve.set_sol_var(v, [0.25])
    @test epoch(sat).scale == UTC() && epoch(sat).format == ISOT()
    @test _vt_seconds(epoch(sat), Time("2024-01-02T06:00:00", UTC(), ISOT())) < 1e-6

    # Days are counted in TAI, so two seconds across a leap second are two elapsed seconds.
    leap = Spacecraft(state = CartesianState([7000.0, 0.0, 0.0, 0.0, 7.5, 1.0]),
                      time = Time("2016-12-31T23:59:59", UTC(), ISOT()))
    w = Vary(epoch, leap)
    AstroSolve.set_sol_var(w, [2.0 / 86400])
    @test _vt_seconds(epoch(leap), Time("2017-01-01T00:00:00", UTC(), ISOT())) < 1e-6

    # Bounds on a date are dates.
    @test_throws ArgumentError Vary(epoch, _vt_sat(); lower_bound = 0.0)
end

@testset "a targeter varies an epoch" begin
    # The inertial state is fixed; the Earth turns under it. Find the epoch, within a few hours of
    # the guess, when the spacecraft crosses the Earth-fixed X-Z plane.
    sat = _vt_sat()
    fixed = CoordinateSystem(earth, ITRF())
    set = Event(name = "Pick the epoch", event = () -> nothing,
                vars  = [Vary(epoch, sat; lower_bound = _VT_T0, upper_bound = _VT_T0 + 0.25)],
                funcs = [Constraint(position_y, sat, fixed; equals = 0.0)])
    seq = Sequence()
    add_sequence!(seq, set)
    result = solve_trajectory!(seq)
    @test result.info === :Solve_Succeeded
    @test abs(position_y(sat, fixed)) < 1e-4                 # km: the solver's default constraint tolerance
    @test 0 <= epoch(sat) - _VT_T0 <= 0.25
end

@testset "a quantity whose value is not a number is refused" begin
    e = try; Vary(tag_of, _VtTagged("a")); nothing; catch e; e; end
    @test e isa ArgumentError && occursin("solver varies numbers", e.msg)
end
