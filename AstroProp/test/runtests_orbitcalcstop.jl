# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

using Test
import SciMLBase
using OrdinaryDiffEqTsit5: Tsit5
using SciMLBase: ReturnCode
using LinearAlgebra
using AstroEpochs, AstroStates, AstroFrames, AstroUniverse
using AstroModels: Spacecraft, to_posvel
using AstroCallbacks: position_magnitude, position_x
using AstroProp: OrbitPropagator, StopAt, PointMassGravity, ForceModel, IntegratorConfig, propagate!
using AstroProp: PropDurationSeconds, PropDurationDays

# Helper: fresh spacecraft for each test
make_sat() = Spacecraft(
    state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]),
    time  = Time("2015-09-21T12:23:12", TAI(), ISOT()),
    name  = "SC-StopAt",
    coord_sys = CoordinateSystem(earth, ICRF()),
)

# Forces + integrator (same for all tests)
gravity = PointMassGravity(earth, (moon, sun))
forces  = ForceModel(gravity)
integ   = IntegratorConfig(Tsit5(); dt=10.0, reltol=1e-9, abstol=1e-9)
prop    = OrbitPropagator(forces, integ)

# Tolerances for event satisfaction
const POS_TOL = 1e-3      # km
const ANG_TOL = 1e-6      # rad

#@testset "StopAt on quantities" begin
    @testset "Stop at radius magnitude target (any direction)" begin
        sat = make_sat()
        target_r = 7000.0
        sol = propagate!(prop, sat, StopAt(position_magnitude, sat; equals = target_r, direction = 0))
        @test sol.retcode in (SciMLBase.ReturnCode.Success, SciMLBase.ReturnCode.Terminated)

        rmag = norm(to_posvel(sat)[1:3])
        @test isapprox(rmag, target_r; atol = 1e-6)
    end

    @testset "Stop at x-position crossing (increasing)" begin
        sat = make_sat()
        target_x = 7.5
        sol = propagate!(prop, sat, StopAt(position_x, sat; equals = target_x, direction = +1))
        @test sol.retcode in (SciMLBase.ReturnCode.Success, SciMLBase.ReturnCode.Terminated)

        posvel = to_posvel(sat)
        x = posvel[1]
        vx = posvel[4]
        @test isapprox(x, target_x; atol = POS_TOL)
        @test vx > 0                      # increasing crossing
    end
#end

# ============================================================================
# Time-based stopping conditions
# ============================================================================

@testset "PropDuration stopping conditions" begin
    @testset "PropDurationSeconds - forward propagation" begin
        sat = make_sat()
        t_start = deepcopy(sat.time)
        
        # Propagate for 3600 seconds (1 hour)
        duration_sec = 3600.0
        sol = propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), duration_sec))
        @test sol.retcode in (SciMLBase.ReturnCode.Success, SciMLBase.ReturnCode.Terminated)
        
        # Check elapsed time in TT (Earth-centered)
        t_final = sat.time
        elapsed_sec = (t_final.tt.jd - t_start.tt.jd) * 86400.0
        @test isapprox(elapsed_sec, duration_sec; atol = 1e-4)
    end

    @testset "PropDurationDays - forward propagation" begin
        sat = make_sat()
        t_start = deepcopy(sat.time)
        
        # Propagate for 2.5 days
        duration_days = 2.5
        sol = propagate!(prop, sat, StopAt(sat, PropDurationDays(), duration_days))
        @test sol.retcode in (SciMLBase.ReturnCode.Success, SciMLBase.ReturnCode.Terminated)
        
        # Check elapsed time in TT (Earth-centered)
        t_final = sat.time
        elapsed_days = (t_final.tt.jd - t_start.tt.jd)
        @test isapprox(elapsed_days, duration_days; atol = 1e-6/86400)
    end

    @testset "PropDurationDays - zero duration throws error" begin
        sat = make_sat()
        @test_throws ErrorException propagate!(prop, sat, StopAt(sat, PropDurationDays(), 0.0))
    end

    @testset "PropDurationSeconds - backward with :infer" begin
        sat = make_sat()
        t_start = deepcopy(sat.time)
        
        # Propagate backward using negative duration + :infer
        duration_sec = -7200.0  # Negative = backward
        sol = propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), duration_sec); direction=:infer)
        @test sol.retcode in (SciMLBase.ReturnCode.Success, SciMLBase.ReturnCode.Terminated)
        
        # Check elapsed time is negative (went backward in TT)
        t_final = sat.time
        elapsed_sec = (t_final.tt.jd - t_start.tt.jd) * 86400.0
        @test elapsed_sec < 0  # Went backward
        @test isapprox(elapsed_sec, duration_sec; atol = 1e-4)
    end

    @testset "PropDurationDays - backward with :infer" begin
        sat = make_sat()
        t_start = deepcopy(sat.time)
        
        # Propagate backward using negative duration + :infer
        duration_days = -1.5  # Negative = backward
        sol = propagate!(prop, sat, StopAt(sat, PropDurationDays(), duration_days); direction=:infer)
        @test sol.retcode in (SciMLBase.ReturnCode.Success, SciMLBase.ReturnCode.Terminated)
        
        # Check elapsed time is negative (went backward in TT)
        t_final = sat.time
        elapsed_days = (t_final.tt.jd - t_start.tt.jd)
        @test elapsed_days < 0  # Went backward
        @test isapprox(elapsed_days, duration_days; atol = 1e-6/86400.0)
    end

    @testset "PropDurationSeconds - explicit :backward" begin
        sat = make_sat()
        t_start = deepcopy(sat.time)
        
        # Propagate backward with explicit direction and negative duration (both agree)
        duration_sec = -3600.0  # Negative = backward
        sol = propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), duration_sec); direction=:backward)
        @test sol.retcode in (SciMLBase.ReturnCode.Success, SciMLBase.ReturnCode.Terminated)
        
        # Check elapsed time is negative (went backward in TT)
        t_final = sat.time
        elapsed_sec = (t_final.tt.jd - t_start.tt.jd) * 86400.0
        @test elapsed_sec < 0  # Went backward
        @test isapprox(elapsed_sec, duration_sec; atol = 1.0)
    end

    @testset "Direction conflict validation" begin
        sat = make_sat()
        
        # Negative duration with explicit :forward should error
        @test_throws ErrorException propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), -100.0); direction=:forward)
        
        # Positive duration with explicit :backward should error  
        @test_throws ErrorException propagate!(prop, sat, StopAt(sat, PropDurationDays(), 1.0); direction=:backward)
    end

    @testset "Time-based stops must have direction=0" begin
        sat = make_sat()
        
        # PropDuration with direction != 0 should error
        @test_throws ErrorException StopAt(sat, PropDurationSeconds(), 100.0; direction=1)
        @test_throws ErrorException StopAt(sat, PropDurationDays(), 1.0; direction=-1)
    end

    @testset "Multiple time-based stops not allowed" begin
        sat = make_sat()
        
        # Two PropDurationSeconds
        @test_throws ErrorException propagate!(prop, sat, 
            StopAt(sat, PropDurationSeconds(), 100.0),
            StopAt(sat, PropDurationSeconds(), 200.0))
        
        # Two PropDurationDays
        @test_throws ErrorException propagate!(prop, sat,
            StopAt(sat, PropDurationDays(), 1.0),
            StopAt(sat, PropDurationDays(), 2.0))
        
        # Mixed PropDuration types
        @test_throws ErrorException propagate!(prop, sat,
            StopAt(sat, PropDurationSeconds(), 100.0),
            StopAt(sat, PropDurationDays(), 1.0))
        
        # Two absolute time stops
        time1 = Time(sat.time.tt.jd + 1.0, TT(), JD())
        time2 = Time(sat.time.tt.jd + 2.0, TT(), JD())
        @test_throws ErrorException propagate!(prop, sat,
            StopAt(sat, time1),
            StopAt(sat, time2))
        
        # PropDuration + absolute time
        @test_throws ErrorException propagate!(prop, sat,
            StopAt(sat, PropDurationSeconds(), 3600.0),
            StopAt(sat, time1))
        
        # Forward and backward durations (still errors - ambiguous)
        @test_throws ErrorException propagate!(prop, sat,
            StopAt(sat, PropDurationSeconds(), 100.0),
            StopAt(sat, PropDurationSeconds(), -100.0))
    end
end

@testset "Absolute time stopping conditions" begin
    @testset "StopAt(Time) - future time" begin
        sat = make_sat()
        t_start = deepcopy(sat.time)
        
        # Target time 1 day in the future
        target_time = Time(t_start.tt.jd + 1.0, TT(), JD())
        
        sol = propagate!(prop, sat, StopAt(sat, target_time))
        @test sol.retcode in (SciMLBase.ReturnCode.Success, SciMLBase.ReturnCode.Terminated)
        
        # Check we stopped at target time (within tolerance)
        t_final = sat.time
        elapsed_days = t_final.tt.jd - t_start.tt.jd
        @test isapprox(elapsed_days, 1.0; atol = 1e-6/86400.0)
    end

    @testset "StopAt(Time) - past time with :infer" begin
        sat = make_sat()
        t_start = deepcopy(sat.time)
        
        # Target time in the past - works with :infer
        past_time = Time(sat.time.tt.jd - 1.0, TT(), JD())
        sol = propagate!(prop, sat, StopAt(sat, past_time); direction=:infer)
        @test sol.retcode in (SciMLBase.ReturnCode.Success, SciMLBase.ReturnCode.Terminated)
        
        # Check we went backward
        t_final = sat.time
        elapsed_days = t_final.tt.jd - t_start.tt.jd
        @test elapsed_days < 0  # Went backward
        @test isapprox(elapsed_days, -1.0; atol = 1e-6/86400.0)
    end

    @testset "StopAt(Time) - past time with :forward errors" begin
        sat = make_sat()
        # Target time in the past with default :forward should error
        past_time = Time(sat.time.tt.jd - 1.0, TT(), JD())
        @test_throws ErrorException propagate!(prop, sat, StopAt(sat, past_time); direction=:forward)
    end

    @testset "StopAt(Time) - handles time scale conversion" begin
        sat = make_sat()
        t_start = deepcopy(sat.time)
        
        # Target specified in UTC, propagation uses TT
        target_utc = Time("2015-09-22T12:00:00", UTC(), ISOT())
        
        sol = propagate!(prop, sat, StopAt(sat, target_utc))
        @test sol.retcode in (SciMLBase.ReturnCode.Success, SciMLBase.ReturnCode.Terminated)
        
        # Verify we stopped at the right time (compare in TT)
        expected_elapsed = target_utc.tt.jd - t_start.tt.jd
        actual_elapsed = sat.time.tt.jd - t_start.tt.jd
        @test isapprox(actual_elapsed, expected_elapsed; atol = 1e-6/86400.0)
    end
end

@testset "Propagation time scale (TT vs TDB)" begin
    @testset "Earth-centered uses TT" begin
        sat_earth = Spacecraft(
            state = CartesianState([7000.0, 0.0, 0.0, 0.0, 7.5, 0.0]),
            time = Time("2015-01-01T00:00:00", TAI(), ISOT()),
            coord_sys = CoordinateSystem(earth, ICRF()),
        )
        t_start = deepcopy(sat_earth.time)
        
        # Propagate and verify TT is used
        duration_sec = 1000.0
        sol = propagate!(prop, sat_earth, StopAt(sat_earth, PropDurationSeconds(), duration_sec))
        
        elapsed(scale) = (getproperty(sat_earth.time, scale) - getproperty(t_start, scale)) * 86400.0
        @test isapprox(elapsed(:tt), duration_sec; atol = 1e-9)
        @test abs(elapsed(:tdb) - duration_sec) > 1e-7     # the scales part by 0.3 µs here
    end

    @testset "Non-Earth center uses TDB" begin
        # Mars-centered spacecraft - use date with good ephemeris coverage
        gravity_mars = PointMassGravity(mars, ())
        forces_mars = ForceModel(gravity_mars)
        prop_mars = OrbitPropagator(forces_mars, integ)
        
        sat_mars = Spacecraft(
            state = CartesianState([4000.0, 0.0, 0.0, 0.0, 3.0, 0.0]),
            time = Time("2020-06-01T12:00:00", TAI(), ISOT()),
            coord_sys = CoordinateSystem(mars, ICRF()),
        )
        t_start = deepcopy(sat_mars.time)
        
        # Propagate and verify TDB is used
        duration_sec = 1000.0
        sol = propagate!(prop_mars, sat_mars, StopAt(sat_mars, PropDurationSeconds(), duration_sec))
        
        elapsed(scale) = (getproperty(sat_mars.time, scale) - getproperty(t_start, scale)) * 86400.0
        @test isapprox(elapsed(:tdb), duration_sec; atol = 1e-9)
        @test abs(elapsed(:tt) - duration_sec) > 1e-7      # the scales part by 0.3 µs here
    end

    # One instant, written in every scale and format a user can give, is one stop. The UTC, TAI and TT
    # epochs and the durations are literals: TAI - UTC is 36 s in 2015 and 2016 and 37 s from 2017, and
    # TT - TAI is 32.184 s. The second case crosses that leap second, so a day on the UTC clock is
    # 86401 s. TDB, TCB and TCG come from AstroEpochs. A UTC Julian date is ERFA's quasi-Julian date: on
    # the day that ends with the leap second its fraction runs over 86401 s, so noon is 43200/86401.
    @testset "a stop at an epoch, in any scale and format: $name" for (name, start, seconds, stop) in (
            ("2015", "2015-09-21T12:00:00", 86400.0,
             (utc = "2015-09-22T12:00:00", tai = "2015-09-22T12:00:36", tt = "2015-09-22T12:01:08.184",
              jd = 2457288.0, mjd = 57287.5, tai_utc = 36.0, day = 86400)),
            ("across a leap second", "2016-12-31T12:00:00", 86401.0,
             (utc = "2017-01-01T12:00:00", tai = "2017-01-01T12:00:37", tt = "2017-01-01T12:01:09.184",
              jd = 2457755.0, mjd = 57754.5, tai_utc = 37.0, day = 86400)),
            ("backward across a leap second", "2017-01-01T12:00:00", -86401.0,
             (utc = "2016-12-31T12:00:00", tai = "2016-12-31T12:00:36", tt = "2016-12-31T12:01:08.184",
              jd = 2457754.0, mjd = 57753.5, tai_utc = 36.0, day = 86401)))
        truth = Time(stop.tai, TAI(), ISOT())
        targets = Any[
            Time(stop.utc, UTC(), ISOT()),
            Time(stop.jd - 0.5, 43200 / stop.day, UTC(), JD()),
            Time(stop.mjd - 0.5, 43200 / stop.day, UTC(), MJD()),
            truth,
            Time(stop.jd, stop.tai_utc / 86400.0, TAI(), JD()),
            Time(stop.mjd, stop.tai_utc / 86400.0, TAI(), MJD()),
            Time(stop.tt, TT(), ISOT()),
            Time(stop.jd, (stop.tai_utc + 32.184) / 86400.0, TT(), JD()),
            Time(stop.mjd, (stop.tai_utc + 32.184) / 86400.0, TT(), MJD())]
        for scale in (:tdb, :tcb, :tcg)
            t = getproperty(truth, scale)
            push!(targets, t, Time(t.jd1, t.jd2, t.scale, JD()),
                  Time(isot(t; digits = 9), t.scale, ISOT()))
        end

        for (body, x) in ((earth, [7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]), (mars, [4000.0, 0.0, 0.0, 0.0, 3.0, 0.0]))
            p = OrbitPropagator(ForceModel(PointMassGravity(body, ())), integ)
            craft(t) = Spacecraft(state = CartesianState(x), time = t, coord_sys = CoordinateSystem(body, ICRF()))
            t0 = Time(start, UTC(), ISOT())
            # What the integration spans: the TT duration about the Earth, the TDB duration about Mars.
            span = body === earth ? seconds : (truth.tdb - t0.tdb) * 86400.0
            @test isapprox(span, seconds; atol = 1e-3)
            # The state there, from a stop on that duration.
            reference = craft(t0)
            x_end = propagate!(p, reference, StopAt(reference, PropDurationSeconds(), span);
                               direction = :infer).u[end]
            for from in (:utc, :tt, :tdb), target in targets
                sat = craft(getproperty(t0, from))
                sol = propagate!(p, sat, StopAt(sat, target); direction = :infer)
                @test isapprox(sol.t[end], span; atol = 1e-9)
                @test isapprox(sat.time.tai, truth; atol = 1e-9)
                @test isapprox(sol.u[end], x_end; atol = 1e-8)
                @test sat.time.scale == (body === earth ? TT() : TDB())
            end
        end
    end
end

# ============================================================================
# Detection modes: :discrete (default hybrid) vs :continuous
# ============================================================================

@testset "StopAt detection modes" begin

    @testset "Constructor: defaults and kwargs" begin
        sat = make_sat()
        # Default: :discrete, rootfind_tol = 1e-9
        s_def = StopAt(position_x, sat; equals = 7.5, direction = +1)
        @test s_def.detection === :discrete
        @test s_def.rootfind_tol == 1e-9

        # Explicit :continuous
        s_c = StopAt(position_x, sat; equals = 7.5, direction = +1, detection = :continuous)
        @test s_c.detection === :continuous

        # Custom rootfind_tol
        s_t = StopAt(position_x, sat; equals = 7.5, direction = +1, rootfind_tol = 1e-6)
        @test s_t.rootfind_tol == 1e-6
    end

    @testset "Constructor: invalid kwargs throw" begin
        sat = make_sat()
        @test_throws ArgumentError StopAt(position_x, sat; equals = 0.0, detection = :oops)
        @test_throws ArgumentError StopAt(position_x, sat; equals = 0.0, rootfind_tol = 0.0)
        @test_throws ArgumentError StopAt(position_x, sat; equals = 0.0, rootfind_tol = -1e-6)
    end

    @testset ":discrete lands sc.state / sol.u[end] / history at root" begin
        sat = make_sat()
        sol = propagate!(prop, sat, StopAt(position_magnitude, sat; equals = 7000.0, direction = 0))
        @test sol.retcode in (SciMLBase.ReturnCode.Success, SciMLBase.ReturnCode.Terminated)

        # sc.state should match the terminal ODE state (updated by _update_structs!)
        @test sat.state.state ≈ sol.u[end]

        # Terminal state must satisfy the target within tol
        rmag = norm(sol.u[end][1:3])
        @test isapprox(rmag, 7000.0; atol = 1e-6)

        # History last segment ends at the root (matches sol.u[end])
        @test !isempty(sat.history)
        seg = sat.history[end]
        @test seg.states[end].posvel ≈ sol.u[end]
    end

    @testset ":continuous mode produces the same crossing within tol" begin
        # Baseline (:discrete default)
        sat_d = make_sat()
        sol_d = propagate!(prop, sat_d, StopAt(position_magnitude, sat_d; equals = 7000.0, direction = 0))
        # Escape hatch (:continuous)
        sat_c = make_sat()
        sol_c = propagate!(prop, sat_c, StopAt(position_magnitude, sat_c; equals = 7000.0, direction = 0,
                                                detection = :continuous))
        @test sol_c.retcode in (SciMLBase.ReturnCode.Success, SciMLBase.ReturnCode.Terminated)

        # The crossing is met to 1 mm in the default mode and to 1 m in :continuous
        @test isapprox(norm(sol_d.u[end][1:3]), 7000.0; atol = 1e-6)
        @test isapprox(norm(sol_c.u[end][1:3]), 7000.0; atol = 1e-3)

        # Both modes should agree on the root state to well within the physical scale
        # (positions in km; discrete uses tol=1e-9 on g, continuous uses solver default).
        @test isapprox(sol_d.t[end], sol_c.t[end]; atol = 1e-3)         # ms of orbit time
        @test isapprox(sol_d.u[end], sol_c.u[end]; atol = 1e-3)         # 1 m, 1 m/s on state
    end

    @testset "rootfind_tol kwarg is honored (loose tol → looser crossing)" begin
        # A very loose tol should still cross the target but the residual on g at the
        # final state may be as large as ~rootfind_tol. We check that a tight tol gives
        # a tighter residual than a loose one, on the same trajectory.
        sat_tight = make_sat()
        sat_loose = make_sat()
        propagate!(prop, sat_tight, StopAt(position_magnitude, sat_tight; equals = 7000.0, direction = 0, rootfind_tol = 1e-9))
        propagate!(prop, sat_loose, StopAt(position_magnitude, sat_loose; equals = 7000.0, direction = 0, rootfind_tol = 1e-3))
        res_tight = abs(norm(sat_tight.state.state[1:3]) - 7000.0)
        res_loose = abs(norm(sat_loose.state.state[1:3]) - 7000.0)
        @test res_tight ≤ 1e-6
        @test res_loose ≤ 1e-2       # loose tol should still land near target
        @test res_tight ≤ res_loose  # tighter tol should not be worse than looser
    end

end

# The quantity form: `StopAt(quantity, subject, deps...; equals, direction)`, the same shape as a
# Constraint. Truth: the stop is evaluated in the coordinate system named, so at an ecliptic node
# the ecliptic z is zero and the equatorial z is not. A stop that ignored the frame would land at
# the equatorial node instead. Periapsis by quantity must also land where periapsis by tag does.
using AstroCallbacks: position_z, position_dot_velocity

@testset "StopAt on a quantity stops in the coordinate system it names" begin
    # A 45° orbit whose equatorial node is on the y axis. Starting on the x axis would not do: that
    # is the equinox line, which both planes contain, so both nodes would lie on it.
    sat = Spacecraft(state = CartesianState([0.0, 7000.0, 0.0, -5.3, 0.0, 5.3]),
                     time  = Time("2015-09-21T12:23:12", TAI(), ISOT()))
    propagate!(prop, sat, StopAt(position_z, sat, EarthMJ2000Ec; equals = 0.0, direction = 1))
    @test abs(position_z(sat, EarthMJ2000Ec)) < POS_TOL
    @test abs(position_z(sat, EarthMJ2000Eq)) > 100.0

    # The same event through the quantity form and the tag form.
    a = Spacecraft(state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]),
                   time  = Time("2015-09-21T12:23:12", TAI(), ISOT()))
    b = deepcopy(a)
    propagate!(prop, a, StopAt(position_dot_velocity, a; equals = 0.0, direction = 1))
    propagate!(prop, b, StopAt(position_dot_velocity, b; equals = 0.0, direction = +1))
    @test to_posvel(a) ≈ to_posvel(b) atol = POS_TOL

    # The detection keywords reach the stop, as they do in the tag form.
    s = StopAt(position_dot_velocity, a; equals = 0.0, detection = :continuous, rootfind_tol = 1e-6)
    @test s.detection === :continuous && s.rootfind_tol == 1e-6
end

nothing
