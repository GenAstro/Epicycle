# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0


using ForwardDiff
using Test
using OrdinaryDiffEqHighOrderRK: DP8
using OrdinaryDiffEqTsit5: Tsit5
using SciMLBase: CallbackSet, ODESolution
using LinearAlgebra

using EpicycleBase
using AstroStates
using AstroEpochs
using AstroUniverse
using AstroFrames
using AstroModels
using AstroManeuvers
using AstroCallbacks
using AstroProp
using AstroProp: compute_point_mass_gravity!   # the kernel under PointMassGravity, tested directly

earth.mu = 398600.4415
sun.mu =132712440017.99
moon.mu = 4902.8005821478
mars.mu = 42828.375214

function percent_error(x, y)
    if x isa Number && y isa Number
        denom = abs(y) < 1 ? 1.0 : abs(y)
        return abs(x - y) / denom;
    elseif x isa AbstractVector && y isa AbstractVector && eltype(x) <: Number && eltype(y) <: Number
        return maximum(percent_error.(x, y))
    else
        error("Unsupported type combination in percent_error")
    end
end

function isapproxvec_percent(x, y; tol=1e-12)
    all(percent_error(xi, yi) ≤ tol for (xi, yi) in zip(x, y));
end

gravity_wrapped(posvel::Vector{T}) where T = begin
    acc = zeros(T, 6)
    t = Time("2015-09-21T12:23:12", TDB(), ISOT())
    compute_point_mass_gravity!(t, posvel, acc, earth, (moon,sun))
    return acc
end

t = Time("2015-09-21T12:23:12", TDB(), ISOT())
posvel = [200000.0, 20000.000, -400000, 5.0, -6.0, -7.0]
acc = zeros(6)

@testset "Point Mass Grav - Total accel (earth)" begin
    acc = zeros(6)
    compute_point_mass_gravity!(t,posvel,acc,earth,(moon,sun))

    # Truth data is from GMAT, km/s²
    acc_expected = [-8.793174990480165e-07 , -7.275450071077514e-08 , 1.812613891537005e-06 ]

    # The acceleration alone: beside km/s of velocity its error would not show.
    @test isapprox(acc[4:6], acc_expected; rtol=1e-12)
    @test acc[1:3] == posvel[4:6]

end

@testset "Point Mass Grav - Total accel (mars)" begin
    t_mars = Time("2015-09-21T12:23:12", TDB(), ISOT())
    posvel_mars = [7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]
    acc_mars = zeros(6)
    compute_point_mass_gravity!(t_mars, posvel_mars, acc_mars, mars, ())

    # Verify velocity part is copied correctly
    @test acc_mars[1:3] == posvel_mars[4:6]
    
    # Verify acceleration is computed (non-zero for mars gravity)
    @test norm(acc_mars[4:6]) > 0.0
    
    # Manual calculation: a = -mu * r / r^3
    r_vec = posvel_mars[1:3]
    r_mag = norm(r_vec)
    expected_acc = -mars.mu * r_vec / r_mag^3
    
    @test isapprox(acc_mars[4:6], expected_acc; rtol=1e-12)
end


@testset "Point Mass Grav - Pert accel" begin
    acc = zeros(6)
    compute_point_mass_gravity!(t,posvel,acc,earth,(moon,sun);include_center = false)

    # Truth data is from GMAT, km/s²
    acc_expected = [9.312960128176688e-09, 1.610854520684418e-08, 3.535297318461839e-08]

    # The acceleration alone: beside km/s of velocity its error would not show.
    @test isapprox(acc[4:6], acc_expected; rtol=1e-12)
    @test acc[1:3] == posvel[4:6]

end

@testset "Point Mass Grav - PosVel Jac" begin
    # Compute PosVel Jacobian via state_jac! accumulator
    pm_grav = PointMassGravity(earth, (moon, sun))
    sat = Spacecraft(
        state = CartesianState(posvel),
        time  = t,
    )
    A = zeros(6, 6)
    AstroProp.state_jac!(A, pm_grav, t, posvel, sat)
    J = ForwardDiff.jacobian(gravity_wrapped, posvel)

    @test isapprox(A, J; rtol=1e-14)
end

@testset "Point Mass Grav - error r = 0 " begin
    t = Time(2451545.0, 0.0, TT(), JD())
    posvel = zeros(6)
    acc = zeros(6)
    central = CelestialBody("Earth", 398600.4418, 6378.137, 1/298.257223563, 399)
    pert_bodies = ()

    err = try
        compute_point_mass_gravity!(t, posvel, acc, central, pert_bodies)
        nothing
    catch e
        e
    end

    @test isa(err, ErrorException)
    @test occursin("approaching singularity", err.msg)
end

@testset "Point Mass Grav - error r = moon" begin

    #  Put spacecraft at center of the moon and test error is thrown
    t_tdb = t.tdb
    pos = AstroUniverse.translate(earth,moon,t_tdb)
    posvel = zeros(6)
    posvel[1:3] = pos;
    err = try
        compute_point_mass_gravity!(t, posvel, acc, earth, (moon,))
        nothing
    catch e
        e
    end

    @test isa(err, ErrorException)
    @test occursin("Perturbing body vector is less than tol", err.msg)

end

@testset "Point Mass Grav - duplicate check" begin

    err = try
        PointMassGravity(earth, (moon, earth)) 
        nothing
    catch e
        e
    end

    @test isa(err, ErrorException)
    @test occursin("The CelestialBody Earth is included in force model multiple times.", err.msg)
end

@testset "Point Mass Gravity Propagation -Earth" begin
    
    # Create spacecraft
    sat = Spacecraft(
        state=CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]), 
        time=Time("2015-09-21T12:23:12", TAI(), ISOT())
        )

    # Create force models, integrator, and dynamics system
    pm_grav = PointMassGravity(earth,(moon,sun))
    forces = ForceModel(pm_grav)
    integ = IntegratorConfig(DP8(); abstol = 1e-11, reltol = 1e-11, dt = 200)

    prop = OrbitPropagator(forces, integ)

    # Propagate for 10 days
    propagate!(prop, sat, StopAt(sat, PropDurationDays(), 10.0))
    expect_vec = [ -6767.7365586489, -733.99885811324, -1.6788146940718, 1.1437377582848, -7.6333483270125, -0.0307369480771];
    result_vec = to_posvel(sat);
    dx = abs.(expect_vec - result_vec)
    if any(dx[1:3] .> 1e-4)
        println("❌ Point Mass Propagtion (Earth-centered) Failed")
        @test false
    else
        @test true
    end

    if any(dx[4:6] .> 1e-7)
        println("❌ Point Mass Propagtion (Earth-centered) Failed")
        @test false
    else
        @test true
    end

end

t = Time("2023-09-21T12:23:12", TDB(), ISOT())
posvel = [11.540658048439733, 2331.8764015262946, 385.6799889600088, -1.8701042509951207, 0.6293064348540126, 0.21705285968096613];
acc = zeros(6)

@testset "Point Mass Grav - Total accel (moon)" begin
    acc = zeros(6)
    compute_point_mass_gravity!(t,posvel,acc,moon,(earth,sun))

    # Truth data is from GMAT, km/s²
    acc_expected = [-4.270867892330212e-06 , -0.0008658160451536338, -0.0001431876516428954];

    # The acceleration alone: beside km/s of velocity its error would not show.
    @test isapprox(acc[4:6], acc_expected; rtol=1e-12)
    @test acc[1:3] == posvel[4:6]

end

@testset "Point Mass Gravity Propagation -Moon" begin
    
    # Create spacecraft. The state is Moon-centred, so it is held in Moon-centred coordinates; the
    # default Earth-centred label passed here only while propagation ignored the coordinate system.
    sat = Spacecraft(
        state = CartesianState([11.540658048439733, 2331.8764015262946, 385.6799889600088, -1.8701042509951207, 0.6293064348540126, 0.21705285968096613]),
        time = Time("2023-09-21T12:23:12", TDB(), ISOT()),
        coord_sys = CoordinateSystem(moon, ICRF()),
        )

    # Create force models, integrator, and dynamics system
    pm_grav = PointMassGravity(moon,(earth,sun))
    forces = ForceModel(pm_grav)
    integ = IntegratorConfig(DP8(); abstol = 1e-11, reltol = 1e-11, dt = 200)

    prop = OrbitPropagator(forces, integ)

    # Propagate for 10 day
    propagate!(prop, sat, StopAt(sat, PropDurationDays(), 5.0))
    expect_vec = [-15192.169060110,  9323.5690156746,  6396.2477992693,  -0.5245710649352, -0.2561104305432,  0.0426186946048 ];
    result_vec = to_posvel(sat);
    dx = abs.(expect_vec - result_vec)
    if any(dx[1:3] .> 1e-4)
        println("❌ Point Mass Propagtion (Earth-centered) Failed")
        @test false
    else
        @test true
    end

    if any(dx[4:6] .> 1e-8)
        println("❌ Point Mass Propagtion (Earth-centered) Failed")
        @test false
    else
        @test true
    end

end

@testset "Point Mass Grav - PosVel Jac Accel Interface" begin

    # Compute PosVel Jacobian via state_jac! accumulator
    time = Time("2015-09-21T12:23:12", TAI(), ISOT())
    posvel = [7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]
    sat = Spacecraft(
        state = CartesianState(posvel),
        time  = Time("2015-09-21T12:23:12", TAI(), ISOT()),
    )

    pm_grav = PointMassGravity(earth, ())
    A = zeros(6, 6)
    AstroProp.state_jac!(A, pm_grav, time, posvel, sat)

    # ForwardDiff reference uses earth + (moon, sun); rebuild matching reference
    pm_full = PointMassGravity(earth, (moon, sun))
    A_full = zeros(6, 6)
    AstroProp.state_jac!(A_full, pm_full, time, posvel, sat)
    grav_full(x::Vector{T}) where {T} = begin
        a = zeros(T, 6)
        compute_point_mass_gravity!(time, x, a, earth, (moon, sun))
        return a
    end
    J = ForwardDiff.jacobian(grav_full, posvel)

    @test isapprox(A_full, J; rtol=1e-12)
end

@testset "Step 1 — PosVel tag get/set round-trip" begin
    posvel0 = [7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]
    sat = Spacecraft(
        state = CartesianState(posvel0),
        time  = Time("2015-09-21T12:23:12", TAI(), ISOT()),
    )

    # PosVel tag identity
    @test PosVel <: EpicycleBase.AbstractStateTag
    @test PosVel <: EpicycleBase.AbstractVarTag
    @test fieldcount(PosVel) == 0

    # get_field returns [r..., v...]
    x = get_field(sat, PosVel())
    @test x == posvel0

    # set_field! writes back through set_posvel!
    new_pv = [7100.0, 1.0, 2.0, 0.1, 7.6, 0.2]
    set_field!(sat, PosVel(), new_pv)
    @test get_field(sat, PosVel()) == new_pv
end

@testset "Step 1 — Mu param_jac! vs central FD" begin
    # Use a fresh CelestialBody so we don't perturb the shared `earth` global
    earth_local = CelestialBody("Earth", 398600.4415, 6378.137, 1/298.257223563, 399)
    t_pj   = Time("2015-09-21T12:23:12", TDB(), ISOT())
    y_pj   = [7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]
    sat_pj = Spacecraft(state=CartesianState(y_pj), time=t_pj)
    pm     = PointMassGravity(earth_local, ())

    # Analytic param_jac! (accumulator, 6-vector)
    B = zeros(6)
    AstroProp.param_jac!(B, pm, Mu(), t_pj, y_pj, sat_pj)

    # Central-FD oracle: ∂(rhs)/∂μ via fd_differentiate_wrt
    rhs_fn = () -> begin
        a = zeros(6)
        compute_point_mass_gravity!(t_pj, y_pj, a, earth_local, ())
        return a
    end
    B_fd = fd_differentiate_wrt(rhs_fn, earth_local, Mu())

    @test isapprox(B, B_fd; rtol=1e-8)
end

@testset "History Storage and Type Safety" begin
    # Create spacecraft with Float64 state
    sat = Spacecraft(
        state=CartesianState([7000.0, 300.0, 0.0, 0.0, 8.5, 0.03]), 
        time=Time("2015-09-21T12:23:12", TAI(), ISOT())
    )

    # Initial history should be empty
    @test isempty(sat.history)

    # Create force models and propagate for a short time
    gravity = PointMassGravity(earth,(moon,sun))
    forces  = ForceModel(gravity)
    integ   = IntegratorConfig(Tsit5(); dt=10.0, reltol=1e-9, abstol=1e-9)
    prop    = OrbitPropagator(forces, integ)

    # Propagate to apoapsis
    propagate!(prop, sat, StopAt(position_dot_velocity, sat; equals = 0.0, direction=-1))

    # Verify history was populated
    @test !isempty(sat.history)
    @test length(sat.history) == 1  # Should have one segment

    # Check the first segment
    segment = sat.history[1]
    @test !isempty(segment)

    # Verify all entries have correct types
    for i in 1:length(segment.times)
        @test segment.times[i] isa AstroEpochs.Time{Float64}
        @test segment.states[i] isa CartesianState{Float64}
    end

    # Verify chronological ordering
    times_jd = [t.jd for t in segment.times]
    @test issorted(times_jd)

    # Test that we can access the history without type issues
    first_time = segment.times[1]
    last_time = segment.times[end]
    @test last_time.jd > first_time.jd

    # Verify the state values are reasonable (not NaN or Inf)
    for state in segment.states
        @test all(isfinite.(state.position))
        @test all(isfinite.(state.velocity))
    end
end

@testset "save_history = false skips ephemeris storage" begin
    # Baseline: default (save_history = true) — records a segment.
    sat_default = Spacecraft(
        state = CartesianState([7000.0, 300.0, 0.0, 0.0, 8.5, 0.03]),
        time  = Time("2015-09-21T12:23:12", TAI(), ISOT()),
    )
    @test sat_default.save_history == true
    @test isempty(sat_default.history)

    # save_history = false — must not record a segment.
    sat_nohist = Spacecraft(
        state        = CartesianState([7000.0, 300.0, 0.0, 0.0, 8.5, 0.03]),
        time         = Time("2015-09-21T12:23:12", TAI(), ISOT()),
        save_history = false,
    )
    @test sat_nohist.save_history == false
    @test isempty(sat_nohist.history)

    gravity = PointMassGravity(earth, (moon, sun))
    forces  = ForceModel(gravity)
    integ   = IntegratorConfig(Tsit5(); dt = 10.0, reltol = 1e-9, abstol = 1e-9)
    prop    = OrbitPropagator(forces, integ)

    sol_default = propagate!(prop, sat_default, StopAt(position_dot_velocity, sat_default; equals = 0.0, direction=-1))
    sol_nohist  = propagate!(prop, sat_nohist,  StopAt(position_dot_velocity, sat_nohist; equals = 0.0, direction=-1))

    # Contract with save_history = true: one segment appended per propagate! call.
    @test !isempty(sat_default.history)
    @test length(sat_default.history) == 1

    # Contract with save_history = false: history stays empty regardless of propagation.
    @test isempty(sat_nohist.history)
    @test length(sat_nohist.history) == 0

    # sc.state and sc.time are updated in both cases — only history storage is skipped.
    @test sat_nohist.state.state ≈ sol_nohist.u[end]
    @test sat_nohist.time.tt.jd  > Time("2015-09-21T12:23:12", TAI(), ISOT()).tt.jd

    # A second propagation on the same spacecraft still doesn't accumulate history.
    propagate!(prop, sat_nohist, StopAt(position_dot_velocity, sat_nohist; equals = 0.0, direction=+1))
    @test isempty(sat_nohist.history)

    # The returned ODESolution still carries the full trajectory — the fast path only
    # skips writing into sc.history, not the integrator's own record.
    @test length(sol_nohist.t) > 1
    @test length(sol_nohist.u) == length(sol_nohist.t)
end

@testset "Multi-Spacecraft Propagation" begin
    # Create two spacecraft with different initial conditions
    sat1 = Spacecraft(
        state=CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]),
        time=Time("2015-09-21T12:23:12", TAI(), ISOT())
    )

    sat2 = Spacecraft(
        state=CartesianState([6800.0, 0.0, 100.0, 0.2, 7.8, 0.05]),
        time=Time("2015-09-21T12:23:12", TAI(), ISOT())
    )

    sat3 = deepcopy(sat2)

    # Create force models and propagator
    gravity = PointMassGravity(earth, (moon, sun))
    forces = ForceModel(gravity)
    integ = IntegratorConfig(Tsit5(); dt=10.0, reltol=1e-11, abstol=1e-11)
    prop = OrbitPropagator(forces, integ)

    # Store initial states
    initial_state1 = to_posvel(sat1)
    initial_state2 = to_posvel(sat2)

    # Propagate both spacecraft until sat2 reaches periapsis
    sol = propagate!(prop, [sat1, sat2], StopAt(position_dot_velocity, sat2; equals = 0.0, direction=+1))

    propagate!(prop, sat3, StopAt(position_dot_velocity, sat3; equals = 0.0, direction=+1))

    # Verify sat2 and sat3 reach the same final state
    final_state2 = to_posvel(sat2)
    final_state3 = to_posvel(sat3)  
    @test isapprox(final_state2, final_state3; rtol=1e-8)

    # Verify both spacecraft states have changed
    final_state1 = to_posvel(sat1)
    final_state2 = to_posvel(sat2)

    @test !isapprox(initial_state1, final_state1; rtol=1e-6)
    @test !isapprox(initial_state2, final_state2; rtol=1e-6)

    # Verify sat2 is at periapsis (position_dot_velocity ≈ 0)
    pos2 = final_state2[1:3]
    vel2 = final_state2[4:6]
    pos_dot_vel = dot(pos2, vel2)
    @test abs(pos_dot_vel) < 1e-6  # Should be very close to zero

    # Verify solution contains data for both spacecraft
    @test isa(sol, ODESolution)
    @test length(sol.u[end]) == 12  # 6 states per spacecraft × 2 spacecraft

    # Verify both spacecraft history was populated
    @test !isempty(sat1.history)
    @test !isempty(sat2.history)
    @test length(sat1.history) == 1
    @test length(sat2.history) == 1

end

@testset "Multiple Stopping Conditions - CallbackSet" begin
    # Create spacecraft
    sat = Spacecraft(
        state=CartesianState([7000.0, 300.0, -200.0, 0.0, 7.5, 0.03]),
        time=Time("2015-09-21T12:23:12", TAI(), ISOT())
    )

    # Create force models and propagator
    gravity = PointMassGravity(earth, (moon, sun))
    forces = ForceModel(gravity)
    integ = IntegratorConfig(Tsit5(); dt=10.0, reltol=1e-9, abstol=1e-9)
    prop = OrbitPropagator(forces, integ)

    # Store initial state
    initial_state = to_posvel(sat)
    initial_x = initial_state[1]
    initial_z = initial_state[3]

    # Define multiple stopping conditions
    x_calc = Calc(position_x, sat)
    z_calc = Calc(position_z, sat)
    stop_x = StopAt(position_x, sat; equals = 0.0)  # Cross X=0 plane
    stop_z = StopAt(position_z, sat; equals = 0.0)  # Cross Z=0 plane (equatorial)

    # Propagate with multiple stops - should stop at whichever occurs first
    sol = propagate!(prop, sat, stop_x, stop_z)

    # Verify spacecraft state has changed
    final_state = to_posvel(sat)
    @test !isapprox(initial_state, final_state; rtol=1e-6)

    # Check which condition was triggered
    final_x = x_calc()
    final_z = z_calc()

    # One of the stopping conditions should be satisfied (within tolerance)
    x_satisfied = abs(final_x) < 1e-6
    z_satisfied = abs(final_z) < 1e-6
    
    @test x_satisfied || z_satisfied  # At least one condition met

end

include("runtests_dummyforce.jl")
include("runtests_orbitcalcstop.jl")
include("runtests_testgaps.jl")
include("force_drag_exponential.jl")
include("force_gravity_zonal.jl")
include("test_correctness_harmonic_orientation.jl")
include("test_correctness_drag_orientation.jl")
include("force_srp_spherical.jl")
include("test_correctness_srp_sun.jl")
include("test_correctness_smoothed_shadow.jl")
include("test_correctness_force_context.jl")
include("test_correctness_shadow_events.jl")
include("test_correctness_variational.jl")
include("test_correctness_force_partials.jl")
include("test_correctness_ode_problem_time.jl")
include("test_correctness_quantity_ad.jl")
include("test_correctness_frame_propagation.jl")
include("test_correctness_trajectory.jl")
include("test_correctness_stops.jl")
include("test_correctness_body_mu.jl")
include("test_correctness_mass.jl")
