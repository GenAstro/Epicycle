# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The custom quantity from the AstroCallbacks guide ("Writing your own quantity"), run as written,
# and used everywhere a shipped quantity is used. It lives here rather than in AstroCallbacks
# because a stop needs AstroProp and a Vary needs AstroSolve.
#
# Truth:
#   stop     **analytic**. A point-mass orbit keeps its argument of periapsis, so argument of
#            latitude u = 0.1 is true anomaly 0.1 - ω, and Kepler's equation gives the time to
#            reach it. The start is placed so the stop must cross the 2π wrap.
#   vary     **analytic**. Varying u alone with position_z = 0 as the goal must land on a node,
#            u = π inside the bounds given.
#   readers  **identity**. u is ω + ν wrapped, read the same way in another frame.

using Test
using Epicycle
import AstroCallbacks

# ── The guide's code ─────────────────────────────────────────────────────────────────────────────

argument_of_latitude(sc, cs) = mod2pi(argument_of_periapsis(sc, cs) + true_anomaly(sc, cs))
argument_of_latitude(sc)     = argument_of_latitude(sc, frame_of(sc))

AstroCallbacks.label(::typeof(argument_of_latitude))        = "Argument of latitude"
AstroCallbacks.unit(::typeof(argument_of_latitude))         = "rad"
AstroCallbacks.cycle(::typeof(argument_of_latitude))        = 2π
AstroCallbacks.subject_type(::typeof(argument_of_latitude)) = Spacecraft

argument_of_latitude!(sc, cs; to) =
    true_anomaly!(sc, cs; to = to - argument_of_periapsis(sc, cs))
argument_of_latitude!(sc; to) = argument_of_latitude!(sc, frame_of(sc); to = to)
AstroCallbacks.set_quantity!(sc::Spacecraft, ::typeof(argument_of_latitude), cs...; to) =
    argument_of_latitude!(sc, cs...; to = to)

# ── Fixtures ─────────────────────────────────────────────────────────────────────────────────────

const _CQ_T0 = Time("2024-01-01T12:00:00", UTC(), ISOT())
_cq_sat() = Spacecraft(state = CartesianState([-4170.0, -5614.6, 1399.2, 4.2668, -5.2225, -4.0582]),
                       time = _CQ_T0)
_cq_prop() = OrbitPropagator(ForceModel(PointMassGravity(earth, ())),
                             IntegratorConfig(Tsit5(); dt = 10.0, reltol = 1e-12, abstol = 1e-12))

# Seconds from true anomaly ν0 forward to ν1, by Kepler's equation.
function _cq_kepler_seconds(sat, ν0, ν1)
    a, e = semi_major_axis(sat), eccentricity(sat)
    M(ν) = (E = 2atan(sqrt((1 - e) / (1 + e)) * tan(ν / 2)); E - e * sin(E))
    return mod2pi(M(ν1) - M(ν0)) / sqrt(earth.mu / a^3)
end

# ── Tests ────────────────────────────────────────────────────────────────────────────────────────

@testset "the guide's quantity reads, describes itself and sets" begin
    sat = _cq_sat()
    @test argument_of_latitude(sat) ≈ mod2pi(argument_of_periapsis(sat) + true_anomaly(sat)) atol = 1e-14
    @test argument_of_latitude(sat, EarthMJ2000Ec) ≈
          mod2pi(argument_of_periapsis(sat, EarthMJ2000Ec) + true_anomaly(sat, EarthMJ2000Ec)) atol = 1e-14

    @test label(argument_of_latitude) == "Argument of latitude"
    @test AstroCallbacks.unit(argument_of_latitude) == "rad"
    @test cycle(argument_of_latitude) == 2π
    @test argument_of_latitude in quantities(Spacecraft, @__MODULE__)

    @test is_settable(sat, argument_of_latitude)
    ω = argument_of_periapsis(sat)
    argument_of_latitude!(sat; to = 1.0)
    @test argument_of_latitude(sat) ≈ 1.0 atol = 1e-10
    @test argument_of_periapsis(sat) ≈ ω atol = 1e-10            # the other elements are held
    argument_of_latitude!(sat, EarthMJ2000Ec; to = 2.0)
    @test argument_of_latitude(sat, EarthMJ2000Ec) ≈ 2.0 atol = 1e-10
end

@testset "a stop on it crosses the wrap at 2π" begin
    sat = _cq_sat()
    argument_of_latitude!(sat; to = 6.0)                         # 0.1 is past the wrap
    ν0, ω = true_anomaly(sat), argument_of_periapsis(sat)
    expected = _cq_kepler_seconds(sat, ν0, mod2pi(0.1 - ω))

    propagate!(_cq_prop(), sat, StopAt(argument_of_latitude, sat; equals = 0.1))
    @test argument_of_latitude(sat) ≈ 0.1 atol = 1e-8
    @test (epoch(sat).tai - _CQ_T0.tai) * 86400 ≈ expected atol = 1e-3   # seconds

    # history reads it from every recorded sample, wrapped to [0, 2π)
    t, u = history(Calc(epoch, sat), Calc(argument_of_latitude, sat))
    @test all(0 .<= u .< 2π)
    @test u[1] ≈ 6.0 atol = 1e-10
    @test u[end] ≈ 0.1 atol = 1e-8
end

@testset "a solver varies it" begin
    sat = _cq_sat()
    find_node = Event(name = "Node", event = () -> nothing,
                      vars  = [Vary(argument_of_latitude, sat; guess = 2.5,
                                    lower_bound = 1.0, upper_bound = 4.0)],
                      funcs = [Constraint(position_z, sat; equals = 0.0)])
    seq = Sequence()
    add_sequence!(seq, find_node)
    @test solve_trajectory!(seq).info === :Solve_Succeeded
    @test argument_of_latitude(sat) ≈ π atol = 1e-6               # the descending node
end
