# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The epoch-state SRIF without stochastic quantities: least squares solved by Householder
# triangularization of the data rather than from the normal equations, iterated, edited and
# converged as Batch is. Truth: Batch's own fit of the same data, which the SRIF must reproduce,
# edits and all. The stochastic case needs a quantity held over intervals, which EpicycleEnterprise's
# empirical accelerations provide, and is tested there (test_correctness_srif.jl).

using AstroSolve
using AstroSolve: solve!
using LinearAlgebra
using Test

isdefined(@__MODULE__, :_ED_TRUTH) || include("test_correctness_od_editing.jl")

@testset "SRIF — with no stochastic quantity it gives Batch's fit" begin
    for (records, kw) in ((_ED_CLEAN, (;)), (_ED_RECORDS, (editing = SigmaEdit(),)))
        batch = solve!(_ed_problem(), records; method = Batch(; kw...))
        srif = solve!(_ed_problem(), records; method = SRIF(; kw...))
        @test srif isa SRIFFit
        @test srif.status == batch.status && srif.iterations == batch.iterations
        @test srif.used == batch.used && srif.reason == batch.reason
        @test maximum(abs.(srif.estimate - batch.estimate) ./ batch.sigma) < 1e-4
        @test srif.sigma ≈ batch.sigma rtol = 1e-6
        @test srif.wrms ≈ batch.wrms rtol = 1e-6
    end
    # Without an a priori too.
    batch = solve!(_ed_problem(prior = false), _ED_CLEAN; method = Batch())
    srif = solve!(_ed_problem(prior = false), _ED_CLEAN; method = SRIF())
    @test maximum(abs.(srif.estimate - batch.estimate) ./ batch.sigma) < 1e-4
    @test startswith(sprint(show, srif), "SRIF fit: ")
end

@testset "SRIF — Gauss-Markov process noise needs a quantity held over intervals" begin
    sc = _ed_sc(_ED_TRUTH .+ _ED_ERR)
    problem = ODProblem(spacecraft = sc, propagator = _ed_prop(), measurements = _ed_tracking(_ed_station(-90.0), sc),
                        solve_for = [Vary(state, sc; covariance = _ED_P0, process_noise = GaussMarkov(time_constant = 3600.0))])
    msg(method) = try solve!(problem, _ED_CLEAN; method); "" catch e; sprint(showerror, e) end
    @test occursin("SRIF", msg(Batch()))                      # Batch would hold the intervals independent
    @test occursin("held constant over intervals", msg(SRIF()))
    @test_throws ArgumentError GaussMarkov(time_constant = -1.0)
    @test_throws ArgumentError AstroSolve.discretize(GaussMarkov(time_constant = 60.0), 60.0, 3)   # not EKF's
    @test piecewise_intervals(sc, nothing) === nothing
end
