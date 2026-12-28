# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

using Test


using AstroSolve
using AstroCallbacks
using AstroStates
using AstroEpochs
using AstroManeuvers

@testset "SolverVariable calc-constructor" begin
    # Spacecraft context
    sat1 = Spacecraft(
        state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 1.0]),
        time  = Time("2020-09-21T12:23:12", TAI(), ISOT()),
    )

    # Maneuver models
    toi = ImpulsiveManeuver(axes = VNB(), element1 = 0.1, element2 = 0.2, element3 = 0.3)
    moi = ImpulsiveManeuver(axes = VNB(), element1 = 0.4, element2 = 0.5, element3 = 0.6)

    # Build calcs
    toi_calc = Calc(delta_v, toi)
    moi_calc = Calc(delta_v, moi)

    # Construct SolverVariables with new interface
    var_toi = SolverVariable(
        calc = toi_calc,
        name = "toi",
        lower_bound = [-10.0, 0.0, 0.0],
        upper_bound = [ 10.0, 0.0, 0.0],
    )

    var_moi = SolverVariable(
        calc = moi_calc,
        name = "moi",
        lower_bound = [-10.0, 0.0, 0.0],
        upper_bound = [ 10.0, 0.0, 0.0],
    )

    # Basic assertions (construction only)
    @test var_toi.numvars == 3
    @test var_toi.name == "toi"
    @test var_toi.calc isa Calc
    @test var_toi.lower_bound == [-10.0, 0.0, 0.0]
    @test var_toi.upper_bound == [ 10.0, 0.0, 0.0]

    @test var_moi.numvars == 3
    @test var_moi.name == "moi"
    @test var_moi.calc isa Calc
    @test var_moi.lower_bound == [-10.0, 0.0, 0.0]
    @test var_moi.upper_bound == [ 10.0, 0.0, 0.0]
end

@testset "SolverVariable on delta_v" begin
    # A spacecraft nearby, which writing the delta-V does not touch
    sc = Spacecraft(state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 1.0]),
                    time  = Time("2020-09-21T12:23:12", TAI(), ISOT()))

    man = ImpulsiveManeuver(axes = VNB(), element1 = 0.1, element2 = 0.2, element3 = 0.3)
    calc = Calc(delta_v, man)
    sv   = SolverVariable(calc = calc, name = "dv-full",
                          lower_bound = [-10.0, 0.0, 0.0], upper_bound = [10.0, 0.0, 0.0])

    @test sv.numvars == 3
    @test sv.calc() ≈ [0.1, 0.2, 0.3]

    set_quantity!(sv.calc; to = [0.2, 0.3, 0.4])
    @test sv.calc() ≈ [0.2, 0.3, 0.4]
    @test man.element1 ≈ 0.2 && man.element2 ≈ 0.3 && man.element3 ≈ 0.4
end

@testset "SolverVariable on gravitational_parameter" begin
    # Local mutable body with ASCII mu field

    b = CelestialBody(name = "Moon", mu = 4000.0, equatorial_radius = 1737.4, naifid = 301)

    calc = Calc(gravitational_parameter, b)
    sv   = SolverVariable(calc = calc, name = "mu", lower_bound = -Inf, upper_bound = Inf)

    @test sv.numvars == 1
    @test sv.calc() ≈ b.mu
    set_quantity!(sv.calc; to = 4.0e14)
    @test b.mu == 4.0e14
    @test sv.calc() == 4.0e14
end

nothing
