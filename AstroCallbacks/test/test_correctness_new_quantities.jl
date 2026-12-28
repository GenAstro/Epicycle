# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# =============================================================================
# The four quantities that had a calc variable and no function.
#
# The property under test is that each function returns what its calc returns.
# A constraint written either way has to mean the same thing, because these
# exist so the calc form can be retired.
# =============================================================================

using Test
using AstroCallbacks
using AstroManeuvers
using AstroModels
using AstroStates
using AstroEpochs
using AstroFrames
using AstroUniverse
using EpicycleBase: label, is_settable, cycle, set_quantity!
using LinearAlgebra: norm


_q_epoch() = Time("2020-09-21T12:23:12", TAI(), ISOT())
_q_sat()   = Spacecraft(state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 1.0]),
                        time  = _q_epoch())
# A hyperbolic state, so the outgoing asymptote is defined.
_q_hyp()   = Spacecraft(state = CartesianState([7000.0, 300.0, 0.0, 0.0, 12.5, 1.0]),
                        time  = _q_epoch())

# Brouwer-Lyddane mean elements are measured from Earth's true equator of date, whatever frame the
# spacecraft is in. Measured in another frame, the value was kilometres off and swung by kilometres
# over an orbit, which is the variation a mean element exists to remove.
@testset "mean_long_sma does not depend on the spacecraft's frame" begin
    x  = [7000.0, 300.0, 1200.0, -0.4, 6.4, 3.9]
    eq = Spacecraft(CartesianState(x), _q_epoch(); coord_sys = EarthMJ2000Eq)
    m  = mean_long_sma(eq)
    for cs in (EarthMJ2000Ec, EarthFixed, CoordinateSystem(earth, ICRF()))
        other = Spacecraft(CartesianState(collect(to_vector(CartesianState(Coordinate(eq, cs))))),
                           _q_epoch(); coord_sys = cs)
        @test mean_long_sma(other) ≈ m rtol = 1e-11
    end
    @test label(mean_long_sma) == "Long-period mean semi-major axis"
end

@testset "mean_long_sma holds steady over an orbit under J2" begin
    # One orbit under J2 about the true equator of date (CIRS), integrated here with RK4. The osculating
    # semi-major axis swings by about 4 km; the mean value by about 15 m. Measured from the
    # ecliptic instead, it swung by 6 km.
    t   = _q_epoch()
    tod = CoordinateSystem(earth, CIRS())
    μ, J2, Re = earth.mu, 1.082626925638815e-3, 6378.1363
    acc(r) = (R = norm(r); z = r[3]; k = -1.5J2 * μ * Re^2 / R^5;
              -μ * r / R^3 + k * [r[1] * (1 - 5z^2 / R^2), r[2] * (1 - 5z^2 / R^2), r[3] * (3 - 5z^2 / R^2)])
    f(x) = vcat(x[4:6], acc(x[1:3]))
    step(x, h) = (a = f(x); b = f(x + h / 2 * a); c = f(x + h / 2 * b); d = f(x + h * c);
                  x + h / 6 * (a + 2b + 2c + d))
    x = [7000.0, 300.0, 1200.0, -0.4, 6.4, 3.9]
    period = 2π * sqrt(7141.0^3 / μ)
    means, osculating = Float64[], Float64[]
    for k in 1:4000
        x = step(x, period / 4000)
        k % 200 == 0 || continue
        c = Coordinate(x, tod, t)
        push!(means, mean_long_sma(c))
        push!(osculating, semi_major_axis(c))
    end
    @test maximum(osculating) - minimum(osculating) > 3.0
    @test maximum(means) - minimum(means) < 0.05
end

# Each frame theory has its own true equator of date. Measuring from the other theory's frame gave
# the right number but printed a warning about mixing theories on the first call.
@testset "mean_long_sma prints no warning and agrees under either frame theory" begin
    x = [7000.0, 300.0, 1200.0, -0.4, 6.4, 3.9]
    sat = Spacecraft(CartesianState(x), _q_epoch(); coord_sys = CoordinateSystem(earth, ICRF()))
    theory = frame_theory()
    try
        set_frame_theory!(IAU2006())
        m2006 = @test_logs mean_long_sma(sat)
        set_frame_theory!(FK5())
        fk5 = Spacecraft(CartesianState(x), _q_epoch(); coord_sys = CoordinateSystem(earth, MJ2000Eq()))
        @test_logs mean_long_sma(fk5)
        @test mean_long_sma(sat) ≈ m2006 rtol = 1e-11
    finally
        set_frame_theory!(theory)
    end
end

@testset "mean_long_sma takes no coordinate system" begin
    sat = _q_sat()
    for call in (() -> mean_long_sma(sat, EarthMJ2000Ec), () -> mean_long_sma!(sat, EarthMJ2000Ec; to = 7100.0))
        e = try; call(); nothing; catch e; e; end
        @test e isa ArgumentError
        @test occursin("true equator of date", e.msg)
    end
end

# The theory carries Earth's zonal harmonics. A lunar orbit converted to Earth-centered reads as an
# escape orbit, and the theory returned NaN with a warning about eccentricity.
@testset "mean_long_sma applies only to Earth orbits" begin
    sat = Spacecraft(state = KeplerianState(1838.0, 0.01, 0.5, 0.1, 0.2, 0.3), time = _q_epoch(),
                     coord_sys = CoordinateSystem(moon, ICRF()), name = "LunarOrbiter")
    before = collect(to_vector(CartesianState(Coordinate(sat, sat.coord_sys))))
    for call in (() -> mean_long_sma(sat), () -> mean_long_sma!(sat; to = 1900.0))
        e = try; call(); nothing; catch e; e; end
        @test e isa ArgumentError
        @test occursin("only to Earth orbits", e.msg) && occursin("LunarOrbiter is in a Moon-centered", e.msg)
    end
    @test collect(to_vector(CartesianState(Coordinate(sat, sat.coord_sys)))) == before
end

@testset "outgoing_rla is the asymptote state's right ascension" begin
    sat = _q_hyp()
    out = OutGoingAsymptoteState(CartesianState(to_vector(sat.state)), earth.mu)
    @test outgoing_rla(sat) ≈ out.rla rtol = 1e-12
    # A right ascension wraps, and a stopping condition has to know that.
    @test cycle(outgoing_rla) ≈ 2π && cycle(Calc(outgoing_rla, sat)) ≈ 2π
end

@testset "delta_v_magnitude is the length of the delta-V" begin
    man = ImpulsiveManeuver(axes = VNB(), element1 = 0.1, element2 = 0.2, element3 = -0.3)
    @test delta_v_magnitude(man) ≈ sqrt(0.1^2 + 0.2^2 + 0.3^2) rtol = 1e-15
    @test delta_v_magnitude(man) ≈ norm(delta_v(man))
    # Settable, by scaling the delta-V along its direction.
    @test is_settable(man, delta_v_magnitude)
end

@testset "gravitational_parameter reads and writes the body's value" begin
    @test gravitational_parameter(earth) == earth.mu
    @test is_settable(earth, gravitational_parameter)

    mu0 = gravitational_parameter(earth)
    try
        set_quantity!(earth, gravitational_parameter; to = 3.9e5)
        @test gravitational_parameter(earth) ≈ 3.9e5
        gravitational_parameter!(earth; to = 3.95e5)
        @test gravitational_parameter(earth) ≈ 3.95e5
    finally
        gravitational_parameter!(earth; to = mu0)            # shared global body
    end
    @test gravitational_parameter(earth) ≈ mu0
end

# A module standing in for a script: a quantity defined there, with a subject type, is found there.
module _ScriptQuantities
    using AstroCallbacks, AstroModels
    import EpicycleBase
    drag_area(sc) = sc.drag.drag_area
    EpicycleBase.label(::typeof(drag_area)) = "Drag area"
    AstroCallbacks.subject_type(::typeof(drag_area)) = Spacecraft
end

@testset "quantities lists the quantities that read a subject type" begin
    # Truth: the quantities table in docs/src/index.md, by subject.
    @test quantities(ImpulsiveManeuver) == [delta_v, delta_v_magnitude]
    @test quantities(CelestialBody)     == [gravitational_parameter]

    on_sc = quantities(Spacecraft)
    @test state in on_sc && semi_major_axis in on_sc && position_dot_velocity in on_sc
    @test !(delta_v in on_sc) && !(gravitational_parameter in on_sc)
    @test length(on_sc) == 18

    # A bare state reads the orbital quantities, but it is not a spacecraft, so not `state`.
    on_coord = quantities(Coordinate)
    @test inclination in on_coord && !(state in on_coord)

    @test length(quantities()) == 21
    @test issorted(String.(nameof.(quantities())))

    # A script's own quantity, found in the script's module.
    @test quantities(Spacecraft, _ScriptQuantities) == [_ScriptQuantities.drag_area]
end
