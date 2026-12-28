# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# A fit whose trajectory cannot be integrated stops at once and says why, rather than integrating
# an orbit that has fallen into the Earth for as long as the integrator will go. Uses the setup of
# test_correctness_od_priors.jl, included before it.

using AstroSolve: solve!

@testset "divergence — an a priori that cannot be integrated is an error naming the propagation" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    # A drag coefficient of 10⁸ makes the drag stronger than gravity from the first step.
    sc = Spacecraft(state = CartesianState(copy(_PR_LEO)), time = _PR_T0, mass = 1000.0, name = "LEO",
                    coord_sys = CoordinateSystem(earth, ICRF()), drag = SphericalDrag(c_d = 1e8, drag_area = 10.0))
    prop = OrbitPropagator(ForceModel(HarmonicGravity(earth; degree = 4, order = 0, model = Zonal()), AtmosphericDrag(earth)),
                           IntegratorConfig(Vern9(); dt = 60.0, reltol = 1e-12, abstol = 1e-12))
    tracking = _pr_tracking(stations, sc)
    problem = ODProblem(propagators = [sc => prop], measurements = tracking, solve_for = [Vary(state, sc; sigma = _PR_SIGMA)])
    for method in (Batch(print_status = false), SRIF(print_status = false))
        err = try solve!(problem, records; method); nothing catch e; e end
        @test err isa ArgumentError
        @test occursin("the a priori trajectory cannot be integrated", sprint(showerror, err))
        @test occursin("LEO's drag", sprint(showerror, err)) && occursin("has reached Earth's gravity", sprint(showerror, err))
    end
end

@testset "divergence — the parameters a correction moved furthest, in a priori sigmas" begin
    labels = ["LEO x", "LEO drag coefficient", "bias"]
    text = AstroSolve._od_far_from_apriori(labels, [1.0, 62309.0, 0.0], [0.0, 2.0, 0.0], [10.0, 0.5, NaN]; most = 2)
    @test text == "The estimate it was integrated from has LEO drag coefficient 1.25e+05 σ, LEO x 0.1 σ from the a priori"
    @test AstroSolve._od_far_from_apriori(labels, zeros(3), zeros(3), fill(NaN, 3)) == ""
end
