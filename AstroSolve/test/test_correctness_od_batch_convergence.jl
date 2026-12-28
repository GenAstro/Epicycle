# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Batch convergence: every way a fit can stop, each checked against the rule that stops it, and
# whether the covariance it reports is the right one.
#
# The fixture is the editing tests' (test_correctness_od_editing.jl): one station tracking a
# two-body low Earth orbit for one revolution, range and Doppler every minute. Starting errors from
# 100 m to 300 km walk the fit through each outcome: the absolute tolerance from the truth on exact
# data, the relative tolerance from a kilometre, a rising RMS from 100 km, and a normal matrix that
# cannot be factored from 300 km. The covariance is checked statistically, over 40 independent
# noise draws, against the errors the fits actually make.

using AstroSolve
using AstroSolve: solve!, simulate
using AstroModels
using AstroProp
using AstroStates
using AstroEpochs
using AstroFrames
using AstroUniverse
using LinearAlgebra
using Random
using Statistics
using Test

isdefined(@__MODULE__, :_ED_TRUTH) || include("test_correctness_od_editing.jl")

_cv_truth() = _ed_sc(_ED_TRUTH)
_cv_records(; noise = true, seed = 7) = let truth = _cv_truth()
    simulate(ODProblem(propagators = [truth => _ed_prop()], measurements = _ed_tracking(_ed_station(-90.0), truth));
             span = (_ED_T0 + 60 / 86400, _ED_T0 + 5400 / 86400), dt = 60.0, noise = noise, seed = seed)
end
const _CV_EXACT = _cv_records(noise = false)

@testset "convergence — exact data from the truth stop on the absolute tolerance at once" begin
    fit = solve!(_ed_problem(err = zeros(6)), _CV_EXACT; method = Batch())
    @test fit.converged && fit.iterations == 1
    @test fit.status in (:absolute_tolerance, :both_tolerances)
    @test fit.history[1].rms <= 1e-3
end

@testset "convergence — the relative tolerance stops the first iteration that meets it" begin
    for rel_tol in (1e-4, 1e-8)
        fit = solve!(_ed_problem(err = _ED_POOR), _ED_CLEAN; method = Batch(rel_tol = rel_tol, iterations = 30))
        @test fit.converged && fit.status === :relative_tolerance
        # The rule, iteration by iteration: RMSB is the best RMS so far, RMSP this iteration's
        # prediction; the fit stops at the first iteration where |RMSP − RMSB| / RMSB ≤ rel_tol
        # (the RMS stays above abs_tol on noisy data).
        met(k) = (best = minimum(h.rms for h in fit.history[1:k]); abs(fit.history[k].predicted - best) / best <= rel_tol)
        @test met(fit.iterations)
        @test !any(met(k) for k in 1:fit.iterations - 1)
        @test all(h.rms > 1e-3 for h in fit.history)
    end
end

@testset "convergence — the fit stops at its iteration limit and says it did not converge" begin
    fit = solve!(_ed_problem(err = _ED_POOR), _ED_CLEAN; method = Batch(iterations = 2))
    @test fit.iterations == 2 && fit.status === :max_iterations && !fit.converged
    # What the fit returns is the estimate after the second correction, and the spacecraft holds it.
    problem = _ed_problem(err = _ED_POOR)
    capped = solve!(problem, _ED_CLEAN; method = Batch(iterations = 2))
    @test to_posvel(only(problem.spacecraft)) ≈ capped.estimate
    full = solve!(_ed_problem(err = _ED_POOR), _ED_CLEAN; method = Batch())
    @test norm(capped.estimate - full.estimate) > 1e-6
end

@testset "convergence — a rising RMS stops the fit after max_divergences in a row" begin
    for max_divergences in (1, 3)
        fit = solve!(_ed_problem(err = 100 .* _ED_POOR, prior = false), _ED_CLEAN;
                     method = Batch(max_divergences = max_divergences))
        @test fit.status === :max_divergences && !fit.converged
        @test fit.iterations == 1 + max_divergences
        @test all(fit.history[k].rms > fit.history[k - 1].rms for k in 2:fit.iterations)
    end
end

@testset "convergence — a normal matrix that cannot be factored is an ArgumentError" begin
    err = try
        solve!(_ed_problem(err = 300 .* _ED_POOR, prior = false), _ED_CLEAN; method = Batch())
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("not positive definite", err.msg) && occursin("better a priori", err.msg)
end

@testset "convergence — the reported covariance matches the errors the fits make" begin
    # Forty independent noise draws, each fit from 100 m off with no prior, so the estimate is the
    # maximum-likelihood one and its covariance the inverse of the normal matrix. If that covariance
    # is right, each fit's error ε = x̂ − x has εᵀ P⁻¹ ε distributed χ² with 6 degrees of freedom:
    # mean 6, and the mean of 40 such has a standard deviation of √(12/40) = 0.55. Each component
    # of the error over its sigma has unit variance.
    N = 40
    χ² = Float64[]; z = Vector{Float64}[]
    for seed in 1:N
        fit = solve!(_ed_problem(prior = false), _cv_records(seed = 100 + seed); method = Batch())
        @test fit.converged
        ε = fit.estimate - _ED_TRUTH
        push!(χ², dot(ε, fit.covariance \ ε))
        push!(z, ε ./ fit.sigma)
    end
    @test 4.0 < mean(χ²) < 8.0
    for i in 1:6
        @test 0.6 < std(getindex.(z, i)) < 1.4
    end
end

@testset "convergence — the order of the records does not change the answer" begin
    order = randperm(Xoshiro(3), length(_ED_RECORDS))
    sorted = solve!(_ed_problem(), _ED_RECORDS; method = Batch(editing = SigmaEdit()))
    shuffled = solve!(_ed_problem(), _ED_RECORDS[order]; method = Batch(editing = SigmaEdit()))
    @test shuffled.estimate ≈ sorted.estimate rtol = 1e-12
    @test shuffled.covariance ≈ sorted.covariance rtol = 1e-9
    @test shuffled.used == sorted.used[order] && shuffled.reason == sorted.reason[order]
    @test shuffled.residuals ≈ sorted.residuals[order] rtol = 1e-9
    @test shuffled.iterations == sorted.iterations
end
