# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

using Test
using ForwardDiff
using Logging

using EpicycleBase
using AstroStates
using AstroEpochs
using AstroFrames
using AstroUniverse
using AstroModels

@testset "AstroModels.Spacecraft Constructor Tests" begin
    state0 = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03])
    t0     = Time("2015-09-21T12:23:12", TAI(), ISOT())
    name0  = "SC-001"
    mass0  = 1000.0

    sc = Spacecraft(state=state0, time=t0, mass=mass0, name=name0)

    @test sc.state isa OrbitState
    @test to_vector(sc.state) == to_vector(state0)
    @test sc.time == t0
    @test total_mass(sc) == mass0
    @test sc.name == name0

        # Coordinate system on constructor (Moon, ICRF)
    cs_moon_icrf = CoordinateSystem(moon, ICRF())
    sc_cs = Spacecraft(state=state0, time=t0, mass=mass0, name=name0, coord_sys=cs_moon_icrf)

    @test sc_cs.coord_sys isa CoordinateSystem{<:CelestialBody, ICRF}
    @test sc_cs.coord_sys.origin === moon
    @test sc_cs.coord_sys.axes isa ICRF
end

@testset "set_posvel! and to_posvel tests" begin
    state0 = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03])
    t0     = Time("2015-09-21T12:23:12", TAI(), ISOT())
    name0  = "SC-001"
    mass0  = 1000.0

    sc = Spacecraft(state=state0, time=t0, mass=mass0, name=name0)

    new_pv = [7050.0, 0.0, 0.0, 0.0, 7.6, 0.0]
   set_posvel!(sc, new_pv)          # mutates in place; no return value
   # Verify pos/vel updated
   @test to_posvel(sc) == new_pv
   # Verify conversion to Keplerian matches (allowing FP tolerance)
   kepstate = KeplerianState(CartesianState(new_pv), earth.mu)
   @test isapprox(
       to_vector(get_state(sc, Keplerian())),
       to_vector(kepstate);
       rtol=1e-12, atol=1e-12,
   )

   # Test get_state asking for same type uses shortcut
   sc = Spacecraft(state=CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]))
   st = get_state(sc, Cartesian() )
   @test sc.state.state == st.posvel
end

@testset "AstroModels.Spacecraft show" begin
    # Construct the spacecraft matching the expected pretty-print
    state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03])
    t     = Time("2015-09-21T12:23:12", TAI(), ISOT())
    cs    = CoordinateSystem(earth, ICRF())
    sc    = Spacecraft(state=state, time=t, mass=1000.0, name="SC-001", coord_sys=cs)

    expected = """
Spacecraft: SC-001
  AstroEpochs.Time
    value  = 2015-09-21T12:23:12.000
    scale  = TAI()
    format = ISOT()
  OrbitState:
    statetype: Cartesian
  CartesianState:
    x (km)    =    7000.0000000000
    y (km)    =     300.0000000000
    z (km)    =       0.0000000000
    vx (km/s) =       0.0000000000
    vy (km/s) =       7.5000000000
    vz (km/s) =       0.0300000000
  CoordinateSystem:
    origin = Earth
    axes   = ICRF
  Total Mass = 1000.0 kg
  Drag = none
  SRP  = none
  Transponders = none
  Save History = true
  CADModel: (no model)
"""

    # Capture pretty text/plain representation and compare (ignore trailing newline)
    shown = repr(MIME"text/plain"(), sc)
    @test chomp(shown) == chomp(expected)
end

@testset "AstroModels.Spacecraft posvel accessors" begin
    # Construct a Cartesian OrbitState spacecraft (fast path for posvel getters/setters)
    pv0 = [7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]
    state0 = CartesianState(pv0)
    t0     = Time("2015-09-21T12:23:12", TAI(), ISOT())
    cs     = CoordinateSystem(earth, ICRF())
    sc     = Spacecraft(state=state0, time=t0, mass=1000.0, name="SC-001", coord_sys=cs)

    # Getter returns the current pos/vel vector
    @test to_posvel(sc) == pv0

    # Setter updates the underlying OrbitState to new values
    pv1 = [7050.0, 0.0, 1.0, 0.0, 7.6, 0.0]
    set_posvel!(sc, pv1)
    @test to_posvel(sc) == pv1

    # Setter enforces length==6
    @test_throws ArgumentError set_posvel!(sc, [1.0, 2.0, 3.0])
end

# The check is made on the form the spacecraft stores. A finite Cartesian state with no Keplerian
# elements was stored as six NaN, and a parabolic one as an infinite semi-major axis, losing the
# earlier state with only a warning.
@testset "set_posvel! refuses a state the spacecraft cannot store, and leaves it unchanged" begin
    kep = Spacecraft(state = KeplerianState(7000.0, 0.01, 0.5, 0.1, 0.2, 0.3), name = "KepSat")
    before = copy(kep.state.state)
    v_escape = sqrt(2 * earth.mu / 7000.0)
    for x in ([7000.0, 0.0, 0.0, 0.0, 0.0, 0.0],        # zero speed
              [7000.0, 0.0, 0.0, 7.5, 0.0, 0.0],        # purely radial velocity
              [0.0, 0.0, 0.0, 0.0, 7.5, 0.0],           # zero position
              [7000.0, 0.0, 0.0, 0.0, v_escape, 0.0])   # parabolic
        e = with_logger(NullLogger()) do
            try; set_posvel!(kep, x); nothing; catch e; e; end
        end
        @test e isa ArgumentError
        @test occursin("KepSat stores Keplerian elements", e.msg) && occursin("unchanged", e.msg)
        @test kep.state.state == before
    end

    cart = Spacecraft(state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]))
    for x in ([NaN, 0.0, 0.0, 0.0, 7.5, 0.0], [7000.0, 0.0, 0.0, 0.0, Inf, 0.0])
        e = try; set_posvel!(cart, x); nothing; catch e; e; end
        @test e isa ArgumentError && occursin("not finite", e.msg)
        @test to_posvel(cart) == [7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]
    end
end

@testset "AstroModels — tracking_ids on a spacecraft and a station, one or several" begin
    @test Spacecraft().tracking_ids == String[]
    sc = Spacecraft(name = "MESSENGER", tracking_ids = 236)           # a DSN number, kept as text
    @test sc.tracking_ids == ["236"]
    @test occursin("Tracking IDs = 236", sprint(show, sc))
    @test !occursin("Tracking IDs", sprint(show, Spacecraft()))
    copied = deepcopy(sc)
    @test copied.tracking_ids == ["236"] && copied.tracking_ids !== sc.tracking_ids
    sc.tracking_ids = [1234, "2026-012A"]
    @test sc.tracking_ids == ["1234", "2026-012A"]
    @test_throws ArgumentError Spacecraft(tracking_ids = 1.5)
    # Integers or text only, the same for one value and a vector, with a message that says so.
    for bad in (236.0, [236.0], [nothing], nothing, true, [1234, :lageos])
        msg = try Spacecraft(tracking_ids = bad); "" catch e; sprint(showerror, e) end
        @test occursin("integers or text", msg)
    end
    @test Spacecraft(tracking_ids = "00236").tracking_ids == ["00236"]    # leading zeros, as text
    @test Spacecraft(tracking_ids = [Int32(7), "", "x"]).tracking_ids == ["7", "x"]
    @test_throws ArgumentError (sc.tracking_ids = 3.0)
    @test_throws ArgumentError GroundStation(name = "X", tracking_ids = 1.0, body = earth, latitude = 0, longitude = 0, altitude = 0)
    gs = GroundStation(name = "WS1", tracking_ids = 50, body = earth, latitude = 32.5, longitude = -106.6, altitude = 1.45)
    @test gs.tracking_ids == ["50"]
    @test GroundStation(name = "SG1", body = earth, latitude = 78.2, longitude = 15.4, altitude = 0.5).tracking_ids == String[]
end

@testset "AstroModels.Spacecraft deepcopy" begin
    pv0    = [7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]
    state0 = CartesianState(pv0)
    t0     = Time("2015-09-21T12:23:12", TAI(), ISOT())
    cs0    = CoordinateSystem(earth, ICRF())
    sc0    = Spacecraft(state=state0, time=t0, mass=1000.0, name="SC-001", coord_sys=cs0)

    sc1 = deepcopy(sc0)

    # Different objects; equal field values
    @test sc1 !== sc0
    @test sc1.name == sc0.name == "SC-001"
    @test total_mass(sc1) == total_mass(sc0) == 1000.0
    @test sc1.time == sc0.time
    @test sc1.coord_sys.origin === earth
    @test sc1.coord_sys.axes isa ICRF
    @test to_posvel(sc1) == to_posvel(sc0) == pv0

    # Test time mutation independence
    sc0.time = Time("2024-10-03T12:00:00", UTC(), ISOT())
    @test sc1.time == t0

    # Test state mutation independence
    set_posvel!(sc0, [7050.0, 0.0, 1.0, 0.0, 7.6, 0.0])
    @test to_posvel(sc0) == [7050.0, 0.0, 1.0, 0.0, 7.6, 0.0]
    @test to_posvel(sc1) == pv0
    @test to_posvel(sc1) != to_posvel(sc0)

    # Test name mutation independence
    sc0.name = "SC-CHANGED"
    @test sc1.name == "SC-001"

    # Test coord_sys mutation independence
    sc0.coord_sys = CoordinateSystem(moon, ICRF())
    @test sc1.coord_sys.origin == earth
    @test sc1.coord_sys.axes == ICRF()

    # History independence
    @test length(sc1.history) == 0
    seg = HistorySegment([t0], [CartesianState([1.0,2.0,3.0,4.0,5.0,6.0])], sc0.coord_sys)
    push_segment!(sc0.history, seg)
    @test length(sc0.history) == 1
    @test length(sc1.history) == 0
end

@testset "AstroModels.Spacecraft to_posvel copy semantics" begin
    pv0 = [7000.0, 300.0, 0.0, 0.0, 7.5, 1.0]
    sc  = Spacecraft(state=CartesianState(pv0), time=Time("2015-09-21T12:23:12", TAI(), ISOT()))

    # 1) to_posvel returns a copy; mutating it does not affect sc
    v = to_posvel(sc)
    v[6] += 0.26566252414
    @test sc.state.statetype == Cartesian()
    @test sc.state.state[6] == pv0[6]
    @test to_posvel(sc)[6] == pv0[6]

    # Snapshot stays stable even if later calls are mutated
    snapshot = to_posvel(sc)
    tmp = to_posvel(sc); tmp[1] += 1.0
    @test snapshot[1] == pv0[1]

    # 2) set_posvel! applies updates only when called
    newpv = copy(v)
    set_posvel!(sc, newpv)
    @test to_posvel(sc) == newpv
end

@testset "Spacecraft numeric promotion with Dual mass" begin
    # Build inputs: Float64 state, concrete Time, Dual mass
    state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03])
    t     = Time("2015-09-21T12:23:12", TAI(), ISOT())
    m     = ForwardDiff.Dual(1000.0, 1.0)  # 1 active partial

    sc = Spacecraft(state=state, time=t, mass=m, coord_sys=CoordinateSystem(earth, ICRF()))

    # Mass promoted to Dual
    @test total_mass(sc) isa ForwardDiff.Dual

    # State elements promoted to Dual and statetype preserved
    @test eltype(sc.state.state) <: ForwardDiff.Dual
    @test sc.state.statetype == Cartesian()

    # Time value preserved (do not assert on internal numeric type)
    @test sc.time == t

    # History always stores Float64 regardless of spacecraft promotion
    seg = HistorySegment([sc.time], [CartesianState(zeros(6))], sc.coord_sys)
    push_segment!(sc.history, seg)
    @test length(sc.history) == 1
    @test length(sc.history.segments[1].times) == 1
    @test sc.history.segments[1].times[1] isa Time{Float64}
    @test sc.history.segments[1].states[1] isa CartesianState{Float64}
end

@testset "Spacecraft with Dual mass" begin
    state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03])
    t  = Time("2015-09-21T12:23:12", TAI(), ISOT())
    m  = ForwardDiff.Dual(1000.0, 1.0)  # 1 active partial
    sc = Spacecraft(state=state, time=t, mass=m)

    @test sc.state.state isa Vector{<:ForwardDiff.Dual}
    @test total_mass(sc) isa ForwardDiff.Dual
    @test sc.time.jd1 isa ForwardDiff.Dual
    @test sc.time.jd2 isa ForwardDiff.Dual
    @test sc.history isa SpacecraftHistory
end

@testset "Spacecraft with Dual time" begin
    state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03])
    m = 1500.0
    jd1 = ForwardDiff.Dual(215450.0, 1.0)
    jd2 = ForwardDiff.Dual(0.5, 1.0)
    t = Time(jd1, jd2, TDB(), JD())
    sc = Spacecraft(state=state, time=t, mass=m)

    @test sc.state.state isa Vector{<:ForwardDiff.Dual}
    @test total_mass(sc) isa ForwardDiff.Dual
    @test sc.time.jd1 isa ForwardDiff.Dual
    @test sc.time.jd2 isa ForwardDiff.Dual
    @test sc.history isa SpacecraftHistory
end

@testset "Spacecraft with Dual state" begin
    state = CartesianState(ForwardDiff.Dual.([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03], 6.0))
    t  = Time("2015-09-21T12:23:12", TAI(), ISOT())
    m = 1500.0
    sc = Spacecraft(state=state, time=t, mass=m)

    @test sc.state.state isa Vector{<:ForwardDiff.Dual}
    @test total_mass(sc) isa ForwardDiff.Dual
    @test sc.time.jd1 isa ForwardDiff.Dual
    @test sc.time.jd2 isa ForwardDiff.Dual
    @test sc.history isa SpacecraftHistory
end

@testset "gaps" begin
  # Prepare a baseline spacecraft in Cartesian
  state_cart = CartesianState([7000.0, 0.0, 0.0, 0.0, 7.546, 0.0])
  t_tt       = Time("2015-09-21T12:23:12", TT(), ISOT())
  cs_icrf    = CoordinateSystem(earth, ICRF())
  sc_cart    = Spacecraft(state=state_cart, time=t_tt, mass=500.0, coord_sys=cs_icrf)

  # Test get pos_vel function (fast path for Cartesian)
  @test AstroModels.to_posvel(sc_cart) == to_vector(state_cart)

  # Test that to_posvel now works with non-Cartesian states (previously threw error)
  sc_kep_for_to = Spacecraft(state=KeplerianState(7000.0, 0.01, 0.1, 0.2, 0.3, 0.4),
                            time=t_tt, mass=1.0, coord_sys=cs_icrf)
  posvel = AstroModels.to_posvel(sc_kep_for_to)
  @test length(posvel) == 6
  @test posvel isa Vector

  # Test that set_posvel! now works with non-Cartesian states (previously threw error)
  sc_kep_for_set = Spacecraft(state=KeplerianState(7000.0, 0.01, 0.1, 0.2, 0.3, 0.4),
                              time=t_tt, mass=1.0, coord_sys=cs_icrf)
  AstroModels.set_posvel!(sc_kep_for_set, [7100.0, 100.0, 200.0, 0.5, 7.5, 0.1])
  @test sc_kep_for_set.state.statetype == Keplerian()  # State type preserved
  @test length(AstroModels.to_posvel(sc_kep_for_set)) == 6

end

# Construct a CoordinateSystem with an origin that has no μ field
struct FakeBody <: EpicycleBase.AbstractPoint
    name::String
end

@testset "get_state error when μ is missing in coord system origin" begin
    fake_coords = CoordinateSystem(FakeBody("FakePoint"), ICRF())
    sc = Spacecraft(coord_sys=fake_coords)  # defaults to Cartesian state

    # Capture the exact error and assert on message substrings
    err = try
        get_state(sc, Keplerian())
        nothing
    catch e
        e
    end

    @test err isa ArgumentError
    msg = sprint(showerror, err)

    @test occursin("get_state: μ is required to convert from Cartesian() to Keplerian()", msg)
    @test occursin("origin has no gravitational parameter", msg)
    @test occursin("Use a celestial body such as `earth`", msg)
    @test !occursin('\n', msg)          # one line, not the layout of the source file
end

@testset "assigning a state accepts any representation" begin
    sc = Spacecraft()
    sc.state = CartesianState([7100.0, 10.0, 20.0, 0.1, 7.4, 0.2])
    @test sc.state isa OrbitState
    @test to_posvel(sc) == [7100.0, 10.0, 20.0, 0.1, 7.4, 0.2]

    # Another representation is converted to the one the spacecraft holds, with μ from its origin.
    kep = KeplerianState(7000.0, 0.01, 0.1, 0.2, 0.3, 0.4)
    sc.state = kep
    @test sc.state.statetype == Cartesian()
    @test to_posvel(sc) ≈ to_vector(CartesianState(kep, earth.mu)) rtol = 1e-14

    # An origin with no μ cannot convert, and says so.
    no_mu = Spacecraft(coord_sys = CoordinateSystem(FakeBody("FakePoint"), ICRF()))
    @test_throws ArgumentError (no_mu.state = kep)

    # The spacecraft's numeric type is kept, as the constructor keeps it.
    sc32 = Spacecraft(mass = 1000.0f0, time = Time(2458849.5f0, 0.0f0, TDB(), JD()),
                      state = CartesianState(Float32[7000, 0, 0, 0, 7.5, 0]))
    sc32.state = CartesianState([7100.0, 0.0, 0.0, 0.0, 7.4, 0.0])
    @test eltype(sc32.state.state) === Float32

    # A vector is not a state; the message points at set_posvel!.
    err = try; sc.state = [7000.0, 0.0, 0.0, 0.0, 7.5, 0.0]; nothing; catch e; e; end
    @test err isa ArgumentError
    @test occursin("set_posvel!", sprint(showerror, err))
end

@testset "a conversion that needs no μ does not consult the origin" begin
    # Cartesian to spherical is geometry alone, so an origin without μ is fine.
    sc = Spacecraft(coord_sys = CoordinateSystem(FakeBody("FakePoint"), ICRF()))
    @test get_state(sc, SphericalRADEC()) isa SphericalRADECState

    # And the reverse direction through set_posvel!.
    sph = Spacecraft(state = SphericalRADECState(CartesianState(to_posvel(sc))),
                     coord_sys = CoordinateSystem(FakeBody("FakePoint"), ICRF()))
    set_posvel!(sph, [7100.0, 50.0, 100.0, 0.3, 7.6, 0.2])
    @test sph.state.statetype == SphericalRADEC()
    @test to_posvel(sph) ≈ [7100.0, 50.0, 100.0, 0.3, 7.6, 0.2] rtol = 1e-12
end

@testset "Spacecraft promotion for AD" begin
    using ForwardDiff
    
    # Create a Float64 spacecraft with some history
    sc = Spacecraft(
        state=CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]),
        time=Time("2015-09-21T12:23:12", TAI(), ISOT()),
        mass=1000.0,
        name="test_sat"
    )
    
    # Add some history to verify it's preserved
    times = [Time("2015-09-21T12:23:12", TAI(), ISOT()), Time("2015-09-21T12:24:12", TAI(), ISOT())]
    states = [CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]), CartesianState([7001.0, 301.0, 1.0, 0.1, 7.4, 0.04])]
    seg = HistorySegment(times, states, sc.coord_sys)
    push_segment!(sc.history, seg)
    
    # Promote to ForwardDiff.Dual type
    DualType = ForwardDiff.Dual{Nothing,Float64,3}
    sc_dual = promote(sc, DualType)
    
    # Verify state was promoted
    @test eltype(sc_dual.state.state) === DualType
    @test sc_dual.state.statetype == sc.state.statetype
    
    # Verify time was promoted
    @test typeof(sc_dual.time.jd1) === DualType
    @test typeof(sc_dual.time.jd2) === DualType
    @test sc_dual.time.scale == sc.time.scale
    @test sc_dual.time.format == sc.time.format
    
    # Verify mass was promoted  
    @test typeof(total_mass(sc_dual)) === DualType
    @test ForwardDiff.value(total_mass(sc_dual)) ≈ total_mass(sc)
    
    # Verify history remains Float64 (efficient storage)
    @test sc_dual.history isa SpacecraftHistory
    @test length(sc_dual.history) == length(sc.history)
    @test sc_dual.history.segments[1].times[1] isa Time{Float64}
    @test sc_dual.history.segments[1].states[1] isa CartesianState{Float64}
    
    # Verify non-numeric fields preserved
    @test sc_dual.name == sc.name
    @test sc_dual.coord_sys == sc.coord_sys
    
    # Test that original spacecraft is unchanged
    @test eltype(sc.state.state) === Float64
    @test typeof(total_mass(sc)) === Float64
end

include("runtests_cadmodel.jl")
include("runtests_spacecraft_historysegment.jl")
include("runtests_spacecraft_history.jl")
include("runtests_morestatetests.jl")
include("runtests_mass.jl")
include("test_correctness_ground_station.jl")
include("test_correctness_model_slots.jl")
include("test_correctness_history_evaluation.jl")
include("test_correctness_audit_fixes.jl")

nothing
