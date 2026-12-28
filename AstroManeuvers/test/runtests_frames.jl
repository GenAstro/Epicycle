# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# A burn acts on inertial velocity whatever axes the spacecraft is held in. The same physical
# state held in ICRF and in ITRF must leave the same physical state after the same burn.

using Test, LinearAlgebra, ForwardDiff
using AstroStates, AstroEpochs, AstroUniverse, AstroFrames, AstroModels, AstroManeuvers

@testset "Burns on a spacecraft held in rotating axes" begin
    t    = Time("2024-03-01T00:00:00", TAI(), ISOT())
    icrf = CoordinateSystem(earth, ICRF())
    itrf = CoordinateSystem(earth, ITRF())
    pv_icrf = [7000.0, 300.0, 0.0, 0.1, 7.5, 1.0]
    pv_itrf = to_vector(CartesianState(Coordinate(Coordinate(pv_icrf, icrf, t), itrf)))
    in_icrf(pv) = to_vector(CartesianState(Coordinate(Coordinate(pv, itrf, t), icrf)))

    for axes in (Inertial(), VNB())
        m = ImpulsiveManeuver(axes = axes, Isp = 300.0, element1 = 0.1, element2 = -0.02, element3 = 0.03)
        a = Spacecraft(state = CartesianState(pv_icrf), time = t, coord_sys = icrf, mass = 1000.0)
        b = Spacecraft(state = CartesianState(pv_itrf), time = t, coord_sys = itrf, mass = 1000.0)
        maneuver!(a, m)
        maneuver!(b, m)
        after_b = to_posvel(b)
        @test after_b[1:3] == pv_itrf[1:3]                              # an impulse does not move it
        @test isapprox(in_icrf(after_b), to_posvel(a); atol = 1e-9)     # same physical state
        @test total_mass(b) == total_mass(a)
    end

    # Inertial() components on an inertial spacecraft are its own axes, added with no rotation
    mj = CoordinateSystem(earth, MJ2000Eq())
    c = Spacecraft(state = CartesianState(pv_icrf), time = t, coord_sys = mj)
    maneuver!(c, ImpulsiveManeuver(axes = Inertial(), element1 = 0.1))
    @test to_posvel(c) == pv_icrf + [0, 0, 0, 0.1, 0, 0]

    # The burn differentiates through the rotation: d v_ITRF / d Δv_ICRF is the ICRF→ITRF rotation
    R = axes_rotation(ICRF(), ITRF(), t)[1:3, 1:3]
    J = ForwardDiff.jacobian([0.0, 0.0, 0.0]) do dv
        T = eltype(dv)
        sc = Spacecraft(state = CartesianState(T.(pv_itrf)), time = t, coord_sys = itrf, mass = T(1000))
        maneuver!(sc, ImpulsiveManeuver(axes = Inertial(), element1 = dv[1], element2 = dv[2], element3 = dv[3]))
        to_posvel(sc)[4:6]
    end
    @test isapprox(J, R; atol = 1e-12)
end
