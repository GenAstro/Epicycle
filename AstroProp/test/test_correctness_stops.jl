# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Where a stop on a quantity lands: in the first step, from a start on the event, and backward.
# Truth: the two-body orbit. The times of periapsis, apoapsis and the node crossings come from
# Kepler's equation and the orbital elements of the starting state, worked out here, not from
# AstroProp. Both detection modes must reach the same events.

using Test
using LinearAlgebra
using AstroEpochs, AstroStates, AstroFrames, AstroUniverse
using AstroModels: Spacecraft, to_posvel
using AstroCallbacks: position_dot_velocity, position_x, position_z, position_magnitude
using AstroCallbacks: true_anomaly, raan, argument_of_periapsis, TA
using EpicycleBase
using AstroProp

# Some cases depend on where the integration steps fall, which moves with μ. Other files change the
# μ of `earth`, so this one sets its own and puts theirs back at the end.
const _ST_MU = earth.mu
earth.mu = 398600.4418          # km³/s²

const _ST_T0 = Time("2020-10-20T12:00:00", TT(), ISOT())
const _ST_E  = 0.1
const _ST_A  = 8000.0
_st_period() = 2π * sqrt(_ST_A^3 / earth.mu)

# An orbit with its line of nodes along x and its periapsis 90 degrees past the ascending node,
# inclined 45 degrees, at true anomaly ν.
function _st_state(ν)
    p = _ST_A * (1 - _ST_E^2); r = p / (1 + _ST_E * cos(ν)); k = sqrt(earth.mu / p)
    P = [0.0, cosd(45), sind(45)]; Q = [-1.0, 0.0, 0.0]
    return vcat(r * (cos(ν) * P + sin(ν) * Q), k * (-sin(ν) * P + (_ST_E + cos(ν)) * Q))
end

# Seconds past periapsis at true anomaly ν in (-π, π], by Kepler's equation.
function _st_time(ν)
    E = 2 * atan(sqrt((1 - _ST_E) / (1 + _ST_E)) * tan(ν / 2))
    return (E - _ST_E * sin(E)) * _st_period() / 2π
end

_st_craft(ν; time = _ST_T0, name = "sc") =
    Spacecraft(state = CartesianState(_st_state(ν)), time = time, name = name)
_st_prop(; dt = 10.0) = OrbitPropagator(ForceModel(PointMassGravity(earth)),
    IntegratorConfig(Vern9(); dt = dt, reltol = 1e-12, abstol = 1e-12))

@testset "stops land on the event ($detection)" for detection in (:discrete, :continuous)
    T = _st_period()
    apsis(sc, d) = StopAt(position_dot_velocity, sc; equals = 0.0, direction = d, detection)
    node(sc, d)  = StopAt(position_z, sc; equals = 0.0, direction = d, detection)

    @testset "an event inside the first step" begin
        ahead = -_st_time(-π / 2 - 0.02) + _st_time(-π / 2)       # to the ascending node
        for dt in (5.0, 60.0, 300.0)
            sc = _st_craft(-π / 2 - 0.02)
            @test propagate!(_st_prop(; dt), sc, node(sc, 1)).t[end] ≈ ahead atol = 1e-5
            sc = _st_craft(-π / 2 - 0.02)
            @test propagate!(_st_prop(; dt), sc, node(sc, 0)).t[end] ≈ ahead atol = 1e-5
        end
        # The wrong way through zero is not the event: the descending node is.
        sc = _st_craft(-π / 2 - 0.02)
        @test propagate!(_st_prop(; dt = 60.0), sc, node(sc, -1)).t[end] ≈
              _st_time(π / 2) - _st_time(-π / 2 - 0.02) atol = 1e-5
    end

    @testset "a start on the event goes on to the next one" begin
        for d in (1, -1), way in (:forward, :backward)
            s  = way === :forward ? 1 : -1
            sc = _st_craft(d == 1 ? 0.0 : π)
            for _ in 1:3
                @test propagate!(_st_prop(), sc, apsis(sc, d); direction = way).t[end] ≈ s * T atol = 1e-4
            end
        end
        # Either direction: periapsis, then apoapsis, half an orbit at a time.
        sc = _st_craft(0.0)
        for _ in 1:4
            @test propagate!(_st_prop(), sc, apsis(sc, 0)).t[end] ≈ T / 2 atol = 1e-4
        end
        # A loose tolerance leaves the spacecraft farther from the event, and it still counts as on it.
        loose(sc) = StopAt(position_dot_velocity, sc; equals = 0.0, direction = 1, detection, rootfind_tol = 1.0)
        sc = _st_craft(-1.0)
        propagate!(_st_prop(), sc, loose(sc))
        @test propagate!(_st_prop(), sc, loose(sc)).t[end] ≈ T atol = 1.0
    end

    @testset "backward, direction follows the calendar" begin
        ν = 2.0
        for (d, t, r) in ((1, _st_time(ν), _ST_A * (1 - _ST_E)),               # back to periapsis
                          (-1, _st_time(ν) + T / 2, _ST_A * (1 + _ST_E)))      # back to apoapsis
            sc = _st_craft(ν)
            @test propagate!(_st_prop(), sc, apsis(sc, d); direction = :backward).t[end] ≈ -t atol = 1e-4
            @test norm(to_posvel(sc)[1:3]) ≈ r atol = 1e-6
        end
        # The ascending node is ascending both ways.
        sc = _st_craft(ν)
        @test propagate!(_st_prop(), sc, node(sc, 1); direction = :backward).t[end] ≈
              -(_st_time(ν) - _st_time(-π / 2)) atol = 1e-5
        @test abs(to_posvel(sc)[3]) < 1e-5
        @test to_posvel(sc)[6] > 0
    end
end

# Two spacecraft in one quantity. Truth: on coplanar circular orbits in phase at the start, the
# angle between them grows at the difference of their mean motions, and the law of cosines gives the
# time of a separation. The same motion gives each one's position at every saved point.
_st_separation(a, b) = norm(to_posvel(a)[1:3] - to_posvel(b)[1:3])
_st_gap(v) = _st_separation(v[1], v[2])
_st_circle(r, t) = (n = sqrt(earth.mu / r^3); r * [cos(n * t), sin(n * t), 0.0])
_st_round(r, name) = Spacecraft(time = _ST_T0, name = name,
    state = CartesianState([r, 0.0, 0.0, 0.0, sqrt(earth.mu / r), 0.0]))

@testset "a stop on two spacecraft reads both where they are ($detection)" for detection in (:discrete, :continuous)
    ra, rb, gap = 7000.0, 7200.0, 1000.0
    n(r) = sqrt(earth.mu / r^3)
    truth = acos((ra^2 + rb^2 - gap^2) / (2 * ra * rb)) / (n(ra) - n(rb))
    for way in (:forward, :backward), order in (1, -1), list in (false, true)
        s = way === :forward ? 1 : -1
        a, b = _st_round(ra, "a"), _st_round(rb, "b")
        stop = list ? StopAt(_st_gap, [a, b]; equals = gap, detection) :
                      StopAt(_st_separation, a, b; equals = gap, detection)
        sol = propagate!(_st_prop(), order == 1 ? [a, b] : [b, a], stop; direction = way)
        @test sol.t[end] ≈ s * truth atol = 1e-4
        @test _st_separation(a, b) ≈ gap atol = 1e-6
        # Every saved point and the final state of each, whichever one the stop names first.
        for (sc, r) in ((a, ra), (b, rb))
            seconds(t) = (t - _ST_T0) * 86400
            seg = only(sc.history)
            @test all(norm(x.posvel[1:3] - _st_circle(r, seconds(t))) < 1e-5 for (t, x) in zip(seg.times, seg.states))
            @test norm(to_posvel(sc)[1:3] - _st_circle(r, seconds(sc.time))) < 1e-5
        end
    end
end

@testset "a stop on a spacecraft that is not propagated is refused" begin
    a, b = _st_round(7000.0, "chaser"), _st_round(7200.0, "target")
    before = copy(to_posvel(a))
    for stop in (StopAt(_st_separation, a, b; equals = 1000.0), StopAt(_st_gap, [a, b]; equals = 1000.0),
                 StopAt(position_z, b; equals = 0.0))
        err = try propagate!(_st_prop(), a, stop); nothing catch e; e end
        @test err isa ArgumentError && occursin("target", err.msg)
    end
    @test to_posvel(a) == before && isempty(a.history)
end

# What `propagate!` returns. Truth: a circular orbit, where the position at any time is exact.
@testset "the solution after a stop ($detection, $way)" for detection in (:discrete, :continuous), way in (:forward, :backward)
    r, s = 7000.0, way === :forward ? 1 : -1
    quarter = s * 2π * sqrt(r^3 / earth.mu) / 4
    off(u, t) = norm(u[1:3] - _st_circle(r, t))
    stop(sc) = StopAt(position_x, sc; equals = 0.0, detection)
    run(sc, stops...; prop = _st_prop(), kw...) = propagate!(prop, sc, stops...; direction = way, kw...)
    tsit = OrbitPropagator(ForceModel(PointMassGravity(earth)),
                           IntegratorConfig(Tsit5(); dt = 10.0, reltol = 1e-12, abstol = 1e-12))

    @testset "sol(t) holds to the end" begin
        for prop in (_st_prop(), tsit)
            sc = _st_round(r, "sc")
            sol = run(sc, stop(sc); prop)
            @test sol.t[end] ≈ quarter atol = 1e-5
            @test all(off(sol(t), t) < 1e-5 for t in range(0.0, sol.t[end]; length = 200))
            @test all(off(sol(t), t) < 1e-5 for t in range(sol.t[end-1], sol.t[end]; length = 50))
            @test sol(sol.t[end]) ≈ sol.u[end] atol = 1e-6
        end
        # Two events in one step: the earlier one ends the run, whichever is given first.
        for order in (identity, reverse)
            sc = _st_round(r, "sc")
            both = (stop(sc), StopAt(position_x, sc; equals = 5.0, detection))
            sol = run(sc, order(both)...)
            @test sol.t[end] ≈ s * acos(5.0 / r) / sqrt(earth.mu / r^3) atol = 1e-5
            @test all(off(sol(t), t) < 1e-5 for t in range(sol.t[end-1], sol.t[end]; length = 50))
        end
    end

    @testset "saveat keeps the times asked for and the end" begin
        every = collect(0.0:60.0:abs(quarter)) .* s
        duration(sc) = StopAt(sc, PropDurationSeconds(), s * 20000.0)
        for (saveat, stops, times) in (
                (60.0, sc -> (stop(sc),), every),                             # no end time given
                (60.0, sc -> (stop(sc), duration(sc)), every),
                (s .* (60.0:60.0:20000.0), sc -> (stop(sc),), every[2:end]),  # times past the event
                (s .* [100.0, 200.0], sc -> (stop(sc),), s .* [100.0, 200.0]),
                (s .* [5000.0], sc -> (stop(sc),), Float64[]))
            sc = _st_round(r, "sc")
            sol = run(sc, stops(sc)...; saveat)
            @test length(sol.t) == length(times) + 1
            @test sol.t[1:end-1] ≈ times
            @test sol.t[end] ≈ quarter atol = 1e-5
            @test all(off(u, t) < 1e-5 for (u, t) in zip(sol.u, sol.t))
            @test length(only(sc.history).times) == length(sol.t)
            @test abs((sc.time - _ST_T0) * 86400 - quarter) < 1e-5
            @test off(to_posvel(sc), quarter) < 1e-4
        end
        # A duration stop too: the spacecraft goes to the end, not to the last time kept.
        sc = _st_round(r, "sc")
        sol = run(sc, StopAt(sc, PropDurationSeconds(), s * 3610.0); saveat = s .* [100.0, 200.0])
        @test sol.t ≈ s .* [100.0, 200.0, 3610.0]
        @test off(to_posvel(sc), s * 3610.0) < 1e-5
        # Only the ends.
        sc = _st_round(r, "sc")
        sol = run(sc, stop(sc); save_everystep = false)
        @test length(sol.t) == 2 && sol.t[1] == 0.0 && abs(sol.t[2] - quarter) < 1e-5
    end
end

@testset "spacecraft propagated together start at one epoch" begin
    a = _st_craft(0.0; name = "lead")
    b = _st_craft(1.0; name = "trail", time = _ST_T0 + 600 / 86400)
    before = (copy(to_posvel(a)), copy(to_posvel(b)), b.time)
    err = try
        propagate!(_st_prop(), [a, b], StopAt(a, PropDurationSeconds(), 3600.0)); nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("lead", err.msg) && occursin("trail", err.msg) && occursin("later", err.msg)
    @test (to_posvel(a), to_posvel(b), b.time) == before && isempty(a.history) && isempty(b.history)

    # The remedy the message gives, and the same instant written on another time scale.
    propagate!(_st_prop(), a, StopAt(a, b.time))
    propagate!(_st_prop(), [a, b], StopAt(a, PropDurationSeconds(), 60.0))
    @test abs((a.time - b.time) * 86400) < 1e-6
    c = _st_craft(0.5; time = _ST_T0.utc)
    d = _st_craft(0.0)
    @test propagate!(_st_prop(), [d, c], StopAt(d, PropDurationSeconds(), 60.0)).t[end] == 60.0
end

# A force that changes at one epoch, so that the package has a step time of its own.
struct _StSwitch <: AstroProp.OrbitODE
    at::Time
end
AstroProp.force_breakpoints(f::_StSwitch) = [f.at]
function AstroProp.accel_eval!(f::_StSwitch, t::Time, y::AbstractVector, dy::AbstractVector, ::Spacecraft, params)
    dy[4] += (t - f.at) * 86400 > 0 ? 1e-6 : 0.0
    return dy
end

@testset "a caller's callback and step times join the stops ($detection, $direction)" for
        detection in (:discrete, :continuous), direction in (:forward, :backward)
    σ = direction === :forward ? 1 : -1
    run(prop = _st_prop(); kw...) = (sc = _st_craft(1.0);
        sol = propagate!(prop, sc, StopAt(position_x, sc; equals = 0.0, detection),
                         StopAt(sc, PropDurationSeconds(), σ * 20000.0); direction, kw...);
        (sol, to_posvel(sc), sc))
    plain, y_plain = run()
    @test abs(y_plain[1]) < 1e-5 && abs(plain.t[end]) < 19000

    # A callback at every step, which sees the end of the propagation last.
    seen = Float64[]
    log = AstroProp.SciMLBase.DiscreteCallback((u, t, i) -> (push!(seen, t); false), i -> nothing)
    logged, y_logged = run(; callback = log)
    @test y_logged == y_plain && logged.t == plain.t
    @test seen[end] == plain.t[end] && length(seen) == length(plain.t) - 1

    # A continuous callback that does not stop: 2000 km before the plane and 1 km before it, the
    # second in the same step as the stop. The solver saves each crossing twice; history holds it once.
    for x in (2000.0, 1.0)
        hits = Float64[]
        watch = AstroProp.SciMLBase.ContinuousCallback((u, t, i) -> u[1] + x, i -> push!(hits, i.t))
        sol, y_watched, sc = run(; callback = watch)
        @test norm(y_watched - y_plain) < 2e-5
        @test length(hits) == 1 && abs(hits[1]) < abs(sol.t[end])
        @test length(sc.history) == 1 && length(sc.history[1].times) == length(unique(sol.t))
    end
    @test run(; callback = nothing)[2] == y_plain

    # A callback of the caller's that ends the propagation before the stop does.
    early = AstroProp.SciMLBase.DiscreteCallback((u, t, i) -> abs(t) > 100, AstroProp.SciMLBase.terminate!)
    @test 100 < abs(run(; callback = early)[1].t[end]) < abs(plain.t[end])

    # Step times: the caller's and the force's own.
    prop = OrbitPropagator(ForceModel(PointMassGravity(earth), _StSwitch(_ST_T0 + σ * 150 / 86400)), _st_prop().integ)
    mine = σ .* [77.0, 333.0]
    sol, y = run(prop; tstops = mine)
    @test issubset(mine, sol.t) && minimum(abs.(sol.t .- σ * 150)) < 1e-6
    @test abs(y[1]) < 1e-5
end

# Angles repeat, so a stop on one must be reached where the angle is and not where its value jumps.
_st_latitude(sc) = argument_of_periapsis(sc) + true_anomaly(sc)                  # 0 to 4π
EpicycleBase.cycle(::typeof(_st_latitude)) = 2π
_st_degrees(sc) = rad2deg(rem2pi(true_anomaly(sc), RoundNearest))               # -180 to 180
EpicycleBase.cycle(::typeof(_st_degrees)) = 360.0
_st_apart(a, b) = abs(rem2pi(a - b, RoundNearest))

@testset "a stop on an angle ($detection, $direction)" for
        detection in (:discrete, :continuous), direction in (:forward, :backward)
    σ = direction === :forward ? 1 : -1
    T = _st_period()
    # Seconds to true anomaly ν from ν0, the way the propagation runs, more than zero.
    wait(ν0, ν) = (t = mod(σ * (_st_time(rem2pi(ν, RoundNearest)) - _st_time(ν0)), T); t < 1e-3 ? T : t)
    limit(sc) = StopAt(sc, PropDurationSeconds(), σ * 3T)

    # Targets on each side of the jump at 2π and at it, from starts on each side of them.
    for ν0 in (-2.0, 0.5, 3.0), ν in (0.0, 1.0, Float64(π), 2π - 0.01, 0.01, -0.3, 2π + 1.0)
        sc = _st_craft(ν0)
        sol = propagate!(_st_prop(), sc, StopAt(true_anomaly, sc; equals = ν, detection), limit(sc); direction)
        @test abs(abs(sol.t[end]) - wait(ν0, ν)) < 1e-4
        @test _st_apart(true_anomaly(sc), ν) < 1e-7
    end

    # Starting on the target goes on to the next one, and on the opposite side does not stop there.
    for ν in (0.0, 1.0)
        sc = _st_craft(1.0)
        propagate!(_st_prop(), sc, StopAt(true_anomaly, sc; equals = ν, detection), limit(sc); direction)
        again = propagate!(_st_prop(), sc, StopAt(true_anomaly, sc; equals = ν, detection), limit(sc); direction)
        @test abs(abs(again.t[end]) - T) < 1e-3
        half = propagate!(_st_prop(), sc, StopAt(true_anomaly, sc; equals = ν + π, detection), limit(sc); direction)
        @test abs(abs(half.t[end]) - wait(ν, ν + π)) < 1e-3
    end

    # True anomaly only increases with time, so the increasing stop is reached and the other is not.
    up, down = _st_craft(0.5), _st_craft(0.5)
    sol = propagate!(_st_prop(), up, StopAt(true_anomaly, up; equals = 1.0, direction = 1, detection), limit(up); direction)
    @test abs(abs(sol.t[end]) - wait(0.5, 1.0)) < 1e-4
    sol = propagate!(_st_prop(), down, StopAt(true_anomaly, down; equals = 1.0, direction = -1, detection), limit(down); direction)
    @test sol.t[end] == σ * 3T

    # The older tag, and quantities of a user's own: one past a full turn, one in degrees.
    for (stop, ν) in ((sc -> StopAt(true_anomaly, sc; equals = 0.2, detection), 0.2),
                      (sc -> StopAt(_st_latitude, sc; equals = 0.2, detection), 0.2 - π / 2),
                      (sc -> StopAt(_st_degrees, sc; equals = 190.0, detection), deg2rad(190.0)))
        sc = _st_craft(-2.0)
        sol = propagate!(_st_prop(), sc, stop(sc), limit(sc); direction)
        @test abs(abs(sol.t[end]) - wait(-2.0, ν)) < 1e-4
    end
end

# An eccentric orbit with loose tolerances, whose steps near periapsis turn true anomaly by about 50
# degrees, and a quantity ten times as fast, which a step takes through more than a whole cycle.
_st_fast(sc) = 10 * true_anomaly(sc)
EpicycleBase.cycle(::typeof(_st_fast)) = 2π

@testset "a stop on an angle inside a long step ($detection)" for detection in (:discrete, :continuous)
    e, a = 0.9, 70000.0
    p = a * (1 - e^2); k = sqrt(earth.mu / p)
    at(ν) = (r = p / (1 + e * cos(ν)); [r * cos(ν), r * sin(ν), 0.0, -k * sin(ν), k * (e + cos(ν)), 0.0])
    T = 2π * sqrt(a^3 / earth.mu)
    since(ν) = (E = 2 * atan(sqrt((1 - e) / (1 + e)) * tan(ν / 2)); (E - e * sin(E)) * T / 2π)
    prop = OrbitPropagator(ForceModel(PointMassGravity(earth)), IntegratorConfig(Vern9(); dt = 600.0, reltol = 1e-5, abstol = 1e-5))
    tilt(y) = (c = cosd(30); s = sind(30); R = [1 0 0; 0 c -s; 0 s c]; [R * y[1:3]; R * y[4:6]])
    for ν in (-2.0, -1.0, 0.0, 1.0, 2.0)
        sc = Spacecraft(state = CartesianState(tilt(at(Float64(π)))), time = _ST_T0)
        sol = propagate!(prop, sc, StopAt(true_anomaly, sc; equals = ν, detection), StopAt(sc, PropDurationSeconds(), 2T))
        @test abs(sol.t[end] - (T / 2 + since(ν))) < 1.0         # the tolerances are loose
        @test _st_apart(true_anomaly(sc), ν) < 1e-7
    end
    for ahead in 0.5:0.5:6.0                                         # rad of the fast quantity
        ν0 = -1.0
        sc = Spacecraft(state = CartesianState(tilt(at(ν0))), time = _ST_T0)
        sol = propagate!(prop, sc, StopAt(_st_fast, sc; equals = 10ν0 + ahead, detection), StopAt(sc, PropDurationSeconds(), 2T))
        @test abs(sol.t[end] - (since(ν0 + ahead / 10) - since(ν0))) < 0.1
    end
end

# J2 turns the node back by nCosi(3/2)J2(R/p)², so it crosses 0 from above and its value jumps to 2π.
@testset "a stop on the node as it crosses zero ($detection)" for detection in (:discrete, :continuous)
    a, e, i = 7000.0, 0.01, 60.0
    start = KeplerianState(a, e, deg2rad(i), 0.01, 1.0, 0.0)
    sc = Spacecraft(state = CartesianState(start, earth.mu), time = _ST_T0)
    prop = OrbitPropagator(ForceModel(HarmonicGravity(earth; degree = 2, order = 0, model = Zonal())),
                           IntegratorConfig(Vern9(); dt = 10.0, reltol = 1e-11, abstol = 1e-11))
    rate = 1.5 * sqrt(earth.mu / a^3) * 1.08263e-3 * (6378.137 / (a * (1 - e^2)))^2 * cosd(i)
    sol = propagate!(prop, sc, StopAt(raan, sc; equals = 0.0, detection), StopAt(sc, PropDurationSeconds(), 86400.0))
    @test _st_apart(raan(sc), 0.0) < 1e-7
    @test sol.t[end] ≈ 0.01 / rate rtol = 0.1                    # first order, without the short-period part
end

@testset "a propagation that fails leaves the spacecraft as they were" begin
    never(sc) = StopAt(position_magnitude, sc; equals = 2 * _ST_A, detection = :discrete)
    function unchanged(run, scs...)
        was = [(sc.time, sc.state, length(sc.history)) for sc in scs]
        err = try run(); nothing catch e; e end
        @test err !== nothing
        @test [(sc.time, sc.state, length(sc.history)) for sc in scs] == was
        return err
    end
    a, b = _st_craft(0.5; name = "a"), _st_craft(1.0; name = "b")
    kep = Spacecraft(state = KeplerianState(_ST_A, _ST_E, 0.8, 0.2, 0.3, 0.4), time = _ST_T0.utc, name = "kep")
    propagate!(_st_prop(), a, StopAt(a, PropDurationSeconds(), 60.0))          # history to keep
    propagate!(_st_prop(), b, StopAt(b, PropDurationSeconds(), 60.0))
    for direction in (:forward, :backward)
        err = unchanged(() -> propagate!(_st_prop(), a, never(a); maxiters = 200, direction), a)
        @test occursin("step limit", err.msg)
        unchanged(() -> propagate!(_st_prop(), [a, b], never(b); maxiters = 200, direction), a, b)
        unchanged(() -> propagate!(_st_prop(), kep, never(kep); maxiters = 200, direction), kep)
    end
    # An error, or Ctrl-C, from inside a quantity.
    calls = Ref(0)
    broken(e) = sc -> (calls[] += 1) > 20 ? throw(e) : 1.0
    for e in (ErrorException("broken"), InterruptException())
        calls[] = 0
        @test unchanged(() -> propagate!(_st_prop(), a, StopAt(broken(e), a; equals = 0.0)), a) == e
    end
    # It can be used again, and finishes.
    sol = propagate!(_st_prop(), a, StopAt(a, PropDurationSeconds(), 60.0))
    @test sol.t[end] == 60.0 && length(a.history) == 2
end
nothing

# A quantity that passes its target and comes back within one step, so the two ends of the step show
# nothing. Both modes must reach it, however brief. The times of the crossings come from Kepler's
# equation.
@testset "a crossing and its return inside one step ($detection, $way)" for
        detection in (:discrete, :continuous), way in (:forward, :backward)
    e, rp, μ = 0.1, 7000.0, earth.mu
    a = rp / (1 - e); ra = a * (1 + e); n = sqrt(μ / a^3); T = 2π / n
    prop = OrbitPropagator(ForceModel(PointMassGravity(earth, ())),
                           IntegratorConfig(Vern9(); dt = 10.0, reltol = 1e-12, abstol = 1e-12))
    sgn  = way === :forward ? 1 : -1
    # From apoapsis, half an orbit from periapsis either way.
    craft() = Spacecraft(state = CartesianState([-ra, 0.0, 0.0, 0.0, -sqrt(μ * (2 / ra - 1 / a)), 0.0]),
                         time = Time("2020-01-01T00:00:00", TT(), ISOT()))
    orbit(sat) = StopAt(sat, PropDurationSeconds(), sgn * T)
    after_periapsis(E) = (E - e * sin(E)) / n                    # s, from periapsis to eccentric anomaly E

    free = craft()
    steps = abs.(propagate!(prop, free, orbit(free); direction = :infer).t)
    inside(t1, t2) = any(steps[k] < t1 && t2 < steps[k + 1] for k in 1:length(steps) - 1)
    function check(quantity, target, first_one, second_one, falls_first, tol)
        @test inside(first_one, second_one)                      # or the case would prove nothing
        # Direction follows the calendar: going backward, a fall is reached as a rise.
        fall = falls_first ? -sgn : sgn
        for (direction, t) in ((0, first_one), (fall, first_one), (-fall, second_one))
            sat = craft()
            sol = propagate!(prop, sat, StopAt(quantity, sat; equals = target, direction, detection),
                             orbit(sat); direction = way)
            @test abs(quantity(sat) - target) < 1e-8 * max(1, abs(target) / 7000)
            @test abs(abs(sol.t[end]) - t) < tol
        end
    end

    # A radius above periapsis by 200 m, 100 m, 1 m and 1 cm. The last is crossed for a third of a second.
    for above in (0.2, 0.1, 1e-3, 1e-5)                          # km
        half = after_periapsis(acos((1 - (rp + above) / a) / e))
        check(position_magnitude, rp + above, T / 2 - half, T / 2 + half, true, above < 1e-3 ? 1e-3 : 1e-4)
    end
    # r·v just under its largest value, e√(μa) at E = 90°, which needs the acceleration to follow.
    most = e * sqrt(μ * a)
    E1 = asin(1 - 1e-6)
    times = (after_periapsis(E1), after_periapsis(π - E1))
    way === :forward ? check(position_dot_velocity, most * (1 - 1e-6), T / 2 .+ times..., false, 1e-3) :
                       check(position_dot_velocity, -most * (1 - 1e-6), T / 2 .+ times..., true, 1e-3)

    # A radius the orbit never reaches is not an event, by 100 m or by 1 cm.
    for below in (0.1, 1e-5)
        sat = craft()
        sol = propagate!(prop, sat, StopAt(position_magnitude, sat; equals = rp - below, detection),
                         orbit(sat); direction = way)
        @test abs(sol.t[end]) ≈ T
    end
end

earth.mu = _ST_MU
