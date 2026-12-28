# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Model slots on the spacecraft and the station, and the estimable force-model coefficients.
#
# Truth, by section:
#   transponders        structural: the list is empty by default, the accessor returns the
#                       single element and rejects zero or several, and a copy has its own list.
#   station slots       analytic: a displacement model offsets the body-fixed position by
#                       exactly its return value; the identity delay models return zero; the
#                       elevation of a point on the local vertical is 90° and of a point on the
#                       local horizontal is 0°.
#   coefficients        by construction: the quantity, the setter, the generic writer and the
#                       tag all read and write the geometry's field, and the other field is
#                       unchanged.

using Test
using LinearAlgebra
using ForwardDiff
using StaticArrays: SVector

using EpicycleBase
using AstroEpochs
using AstroStates
using AstroFrames
using AstroUniverse
using AstroModels
using AstroModels: geodetic_to_body_fixed

struct _Transponder <: AbstractTransponder
    id::Int
end
mutable struct _MutableTransponder <: AbstractTransponder
    delay::Float64
end

@testset "Spacecraft — transponders" begin
    sc = Spacecraft()
    @test sc.transponders isa Vector{AbstractTransponder}
    @test isempty(sc.transponders)
    @test_throws ArgumentError transponder(sc)
    msg = try; transponder(sc); catch e; sprint(showerror, e); end
    @test occursin("no transponder", msg)

    one = Spacecraft(name = "One", transponders = [_Transponder(1)])
    @test transponder(one) === one.transponders[1]
    @test transponder(one).id == 1

    two = Spacecraft(name = "Two", transponders = [_Transponder(1), _Transponder(2)])
    @test_throws ArgumentError transponder(two)
    msg = try; transponder(two); catch e; sprint(showerror, e); end
    @test occursin("2 transponders", msg)

    # A deep copy has its own list and its own transponders, so a mutable transponder changed
    # on the copy leaves the original alone.
    c = deepcopy(one)
    @test c.transponders !== one.transponders
    push!(c.transponders, _Transponder(3))
    @test length(one.transponders) == 1

    m = Spacecraft(name = "Mutable", transponders = [_MutableTransponder(0.5)])
    mc = deepcopy(m)
    @test mc.transponders[1] !== m.transponders[1]
    mc.transponders[1].delay = 0.9
    @test m.transponders[1].delay == 0.5

    # Promotion for automatic differentiation carries the list.
    d = promote(one, ForwardDiff.Dual{Nothing,Float64,1})
    @test d.transponders === one.transponders

    # The summary lists the transponders.
    @test occursin("Transponders = none", repr(MIME"text/plain"(), sc))
    shown = repr(MIME"text/plain"(), two)
    @test occursin("Transponders:", shown)
    @test occursin("_Transponder(1)", shown)
    @test occursin("_Transponder(2)", shown)
end

const _T = Time("2020-06-01T00:00:00", UTC(), ISOT())

struct _Lift <: AbstractDisplacement
    up::Float64            # km, along the geodetic vertical at the equator / prime meridian
end
AstroModels.displacement(m::_Lift, ::GroundStation, t) = SVector(m.up, 0.0, 0.0)

struct _Shift <: AbstractDisplacement end
AstroModels.displacement(::_Shift, ::GroundStation, t) = SVector(0.0, 1.0e-3, 0.0)

struct _FixedTropo <: AbstractTroposphere end
AstroModels.delay(::_FixedTropo, ::GroundStation, t, direction) = 2.3e-3

@testset "GroundStation — slot defaults" begin
    gs = GroundStation(name = "Equator", body = earth, latitude = 0.0, longitude = 0.0,
                       altitude = 0.0)
    @test gs.displacements isa Vector{AbstractDisplacement}
    @test isempty(gs.displacements)
    @test gs.troposphere === NoTroposphere()
    @test gs.ionosphere === NoIonosphere()

    @test displacement(gs, _T) === zero(SVector{3,Float64})
    @test delay(gs.troposphere, gs, _T, [1.0, 0.0, 0.0]) === 0.0
    @test delay(gs.ionosphere, gs, _T, [1.0, 0.0, 0.0], 8.4e9) === 0.0
end

@testset "GroundStation — displacement models offset the body-fixed position" begin
    plain  = GroundStation(name = "Equator", body = earth, latitude = 0.0, longitude = 0.0,
                           altitude = 0.0)
    moved  = GroundStation(name = "Equator", body = earth, latitude = 0.0, longitude = 0.0,
                           altitude = 0.0, displacements = [_Lift(2.0e-3), _Shift()])

    # The models sum.
    @test displacement(moved, _T) ≈ SVector(2.0e-3, 1.0e-3, 0.0)

    # Body-fixed, the offset is exactly the sum. Inertial, the offset is rotated, and rotation
    # preserves its magnitude.
    r0, _ = get_state(plain, _T; axes = ITRF())
    r1, _ = get_state(moved, _T; axes = ITRF())
    @test r1 - r0 ≈ SVector(2.0e-3, 1.0e-3, 0.0) atol = 1e-12

    g0, _ = get_state(plain, _T)
    g1, _ = get_state(moved, _T)
    @test norm(g1 - g0) ≈ norm(SVector(2.0e-3, 1.0e-3, 0.0)) rtol = 1e-9

    # A custom delay model is evaluated through the same interface.
    tropo = GroundStation(name = "Equator", body = earth, latitude = 0.0, longitude = 0.0,
                          altitude = 0.0, troposphere = _FixedTropo())
    @test delay(tropo.troposphere, tropo, _T, [1.0, 0.0, 0.0]) == 2.3e-3
end

@testset "GroundStation — elevation" begin
    gs = GroundStation(name = "Equator", body = earth, latitude = 0.0, longitude = 0.0,
                       altitude = 0.0, min_elevation = 10.0)
    # Build positions body-fixed, where the station's vertical is the x axis and the local
    # horizontal contains y and z, then rotate to GCRF for the call.
    r_bf = geodetic_to_body_fixed(earth, 0.0, 0.0, 0.0, Ellipsoid())
    to_gcrf(r) = SVector{3,Float64}(to_vector(CartesianState(Coordinate(
        Coordinate(vcat(r, zeros(SVector{3,Float64})), CoordinateSystem(earth, ITRF()), _T),
        CoordinateSystem(earth, GCRF()))))[1:3])

    @test elevation(gs, to_gcrf(r_bf + SVector(1000.0, 0.0, 0.0)), _T) ≈ 90.0 atol = 1e-9
    @test elevation(gs, to_gcrf(r_bf + SVector(0.0, 1000.0, 0.0)), _T) ≈ 0.0 atol = 1e-9
    @test elevation(gs, to_gcrf(r_bf + SVector(0.0, 0.0, 1000.0)), _T) ≈ 0.0 atol = 1e-9
    @test elevation(gs, to_gcrf(r_bf - SVector(1000.0, 0.0, 0.0)), _T) ≈ -90.0 atol = 1e-9
    # 30° above the horizon toward +y.
    @test elevation(gs, to_gcrf(r_bf + 1000.0 * SVector(sind(30.0), cosd(30.0), 0.0)), _T) ≈
          30.0 atol = 1e-9
    @test isnan(elevation(gs, to_gcrf(r_bf), _T))

    # is_visible applies the cutoff to the same angle.
    @test is_visible(gs, to_gcrf(r_bf + 1000.0 * SVector(sind(30.0), cosd(30.0), 0.0)), _T)
    @test !is_visible(gs, to_gcrf(r_bf + 1000.0 * SVector(sind(5.0), cosd(5.0), 0.0)), _T)
    @test !is_visible(gs, to_gcrf(r_bf), _T)
end

@testset "Spacecraft — drag and SRP coefficients as quantities" begin
    sc = Spacecraft(drag = SphericalDrag(c_d = 2.2, drag_area = 4.0),
                    srp  = SphericalSRP(c_r = 1.3, srp_area = 5.0))

    @test drag_coefficient(sc) == 2.2
    @test srp_coefficient(sc) == 1.3

    # The setter changes the coefficient and keeps the area.
    @test drag_coefficient!(sc; to = 2.5) === sc
    @test sc.drag.c_d == 2.5
    @test sc.drag.drag_area == 4.0
    @test srp_coefficient!(sc; to = 1.5) === sc
    @test sc.srp.c_r == 1.5
    @test sc.srp.srp_area == 5.0

    # The generic writer, the label and the tag.
    @test is_settable(sc, drag_coefficient)
    @test is_settable(sc, srp_coefficient)
    set_quantity!(sc, drag_coefficient; to = 2.0)
    set_quantity!(sc, srp_coefficient; to = 1.0)
    @test drag_coefficient(sc) == 2.0
    @test srp_coefficient(sc) == 1.0
    @test label(drag_coefficient) == "Drag coefficient"
    @test label(srp_coefficient) == "Reflectivity coefficient"
    @test tag(drag_coefficient) === DragCoefficient()
    @test tag(srp_coefficient) === SRPCoefficient()
    @test get_field(sc, DragCoefficient()) == 2.0
    @test get_field(sc, SRPCoefficient()) == 1.0
    set_field!(sc, DragCoefficient(), 2.1)
    set_field!(sc, SRPCoefficient(), 1.1)
    @test drag_coefficient(sc) == 2.1
    @test srp_coefficient(sc) == 1.1

    # A dual-number coefficient is accepted, for differentiation through the parameter.
    d = ForwardDiff.Dual(2.3, 1.0)
    drag_coefficient!(sc; to = d)
    @test drag_coefficient(sc) === d
    @test sc.drag.drag_area isa ForwardDiff.Dual

    # Without the geometry the quantity is undefined, and the message says what to construct.
    bare = Spacecraft(name = "Bare")
    @test_throws ArgumentError drag_coefficient(bare)
    @test_throws ArgumentError srp_coefficient(bare)
    @test_throws ArgumentError drag_coefficient!(bare; to = 2.0)
    msg = try; drag_coefficient(bare); catch e; sprint(showerror, e); end
    @test occursin("SphericalDrag", msg)
end
