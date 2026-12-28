# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

using Test


using AstroSolve
using AstroSolve: get_sol_var, set_sol_var
using AstroCallbacks
using AstroStates
using AstroEpochs
using AstroManeuvers

@testset "SolverVariable set/get (delta_v)" begin
    sc = Spacecraft(
        state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 1.0]),
        time  = Time("2020-09-21T12:23:12", TAI(), ISOT()),
    )

    man = ImpulsiveManeuver(axes = VNB(), element1 = 0.1, element2 = 0.2, element3 = 0.3)
    calc = Calc(delta_v, man)
    sv   = SolverVariable(calc = calc, name = "dv-full",
                          lower_bound = [-10.0, 0.0, 0.0], upper_bound = [10.0, 0.0, 0.0])

    # Initial get via AstroSolve API
    @test get_sol_var(sv) == [0.1, 0.2, 0.3]

    # Set via AstroSolve API (writes through set_quantity!)
    set_sol_var(sv, [0.2, 0.3, 0.4])
    @test get_sol_var(sv) == [0.2, 0.3, 0.4]
    @test man.element1 == 0.2 && man.element2 == 0.3 && man.element3 == 0.4

    # Length mismatch should error
    @test_throws ArgumentError set_sol_var(sv, [1.0, 2.0])
end

@testset "SolverVariable set/get (eccentricity)" begin
    sc = Spacecraft(
        state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 1.0]),
        time  = Time("2020-09-21T12:23:12", TAI(), ISOT()),
    )

    calc = Calc(eccentricity, sc)
    sv   = SolverVariable(calc = calc, name = "ecc", lower_bound = -Inf, upper_bound = Inf)

    # Initial get matches current eccentricity
    sc_kep = get_state(sc, Keplerian())
    @test isapprox(get_sol_var(sv)[1], sc_kep.ecc; atol=1e-8)

    # Set via AstroSolve API; verify spacecraft and get() reflect change
    set_sol_var(sv, [0.02])
    sc_kep = get_state(sc, Keplerian())
    @test isapprox(sc_kep.ecc, 0.02; atol=1e-8)
    @test isapprox(get_sol_var(sv)[1], 0.02; atol=1e-8)
end

@testset "SolverVariable set/get (gravitational_parameter)" begin
    # Local mutable body with ASCII mu field to avoid global side effects
    b = CelestialBody(
        name = "TestBody",
        mu   = 3.986004418e14,
        equatorial_radius = 6378.137e3,
        flattening = 1/298.257223563,
        naifid = 399,
    )

    calc = Calc(gravitational_parameter, b)
    sv   = SolverVariable(calc = calc, name = "mu", lower_bound = -Inf, upper_bound = Inf)

    # Initial get
    @test isapprox(get_sol_var(sv)[1], 3.986004418e14; atol=1e-8)

    # Set via AstroSolve API; verify body and get() reflect change
    set_sol_var(sv, [4.0e14])
    @test b.mu == 4.0e14
    @test get_sol_var(sv)[1] == 4.0e14
end

nothing
