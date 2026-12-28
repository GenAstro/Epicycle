# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Measurement models: the signal path, the noise model, the measurement types with their bias,
# and the geometric observation models with their partial derivatives.
#
# Truth, by section:
#   SignalPath, noise, types   structural: participants are recorded in order, a participant
#                              cannot relay to itself, noise draws are reproducible from a
#                              seeded generator and have the declared variance, and the type
#                              parameters are concrete.
#   bias                       by construction: the field, the quantity, the setter and the tag
#                              all read and write the same value.
#   predict                    analytic: a 3-4-5 triangle gives a range of 5 per leg, and a
#                              radial velocity gives a range rate equal to its component along
#                              the line of sight.
#   predict_partials           against ForwardDiff through predict.

using Test
using Random
using Statistics
using LinearAlgebra
using ForwardDiff
using StaticArrays: SVector

using EpicycleBase
using AstroEpochs
using AstroStates
using AstroFrames
using AstroUniverse
using AstroModels
using AstroSolve

# A participant is anything carrying a `name`; the file path accepts bare strings too.
struct _Station
    name::String
end

@testset "Measurements — signal path records participants in order" begin
    gs  = _Station("DSS-14")
    sat = _Station("Explorer")

    # The two-way pattern: the same participant appears twice without being adjacent to itself.
    p = SignalPath(gs, sat, gs)
    @test length(p) == 3
    @test participant_names(p) == ("DSS-14", "Explorer", "DSS-14")
    @test p[1] === gs
    @test p[2] === sat
    @test collect(p) == [gs, sat, gs]

    # One-way is a legal path, and so is a single participant.
    @test length(SignalPath(gs, sat)) == 2
    @test length(SignalPath(gs)) == 1

    # Bare strings are what a tracking-data file yields when only the name survived.
    ps = SignalPath("DSS-14", "Explorer")
    @test participant_names(ps) == ("DSS-14", "Explorer")

    # A three-leg relay keeps its participant order.
    relay = SignalPath(gs, sat, _Station("Relay"), gs)
    @test participant_names(relay) == ("DSS-14", "Explorer", "Relay", "DSS-14")

    # The length is a type parameter.
    @test p isa SignalPath{3}
end

@testset "Measurements — noise draws and variance" begin
    # A zero sigma draws exactly zero: the branch returns the literal.
    quiet = MeasurementNoise(0.0)
    rng = MersenneTwister(1)
    @test AstroSolve.draw(quiet, rng) === 0.0
    @test AstroSolve.variance(quiet) == 0.0

    σ = 0.03
    noisy = MeasurementNoise(σ)
    @test AstroSolve.variance(noisy) ≈ σ^2 atol = 1e-18

    # Draws are reproducible from a seeded generator.
    a = [AstroSolve.draw(noisy, MersenneTwister(42)) for _ in 1:3]
    @test all(a .== a[1])

    # Sample statistics match the declaration. Loose bounds: this asserts the draw is scaled
    # by sigma, not that randn is correct.
    rng = MersenneTwister(2024)
    samples = [AstroSolve.draw(noisy, rng) for _ in 1:20_000]
    @test abs(mean(samples)) < 5σ / sqrt(length(samples)) * 3
    @test isapprox(std(samples), σ; rtol = 0.05)

    @test MeasurementNoise(1).sigma === 1.0
end

@testset "Measurements — Sun-angle noise grows toward the Sun" begin
    n = SunAngleNoise([10.0 => 0.028, 3.0 => 0.67])
    # Beyond the given angles the end values hold; between them a constant factor per degree.
    @test AstroSolve.sigma(n, 40.0) == 0.028 && AstroSolve.sigma(n, 10.0) == 0.028
    @test AstroSolve.sigma(n, 1.0) == 0.67 && AstroSolve.sigma(n, 3.0) == 0.67
    @test AstroSolve.sigma(n, 6.5) ≈ sqrt(0.028 * 0.67) rtol = 1e-12
    @test AstroSolve.sigma(n, 5.0) / AstroSolve.sigma(n, 6.0) ≈ AstroSolve.sigma(n, 8.0) / AstroSolve.sigma(n, 9.0) rtol = 1e-12
    # The nominal variance is the far one; a model without an angle ignores it.
    @test AstroSolve.variance(n) == 0.028^2
    @test AstroSolve.variance(n, 3.0) == 0.67^2
    @test AstroSolve.variance(MeasurementNoise(0.1), 3.0) == 0.1^2
    # Draws scale with the sigma at the angle.
    rng = MersenneTwister(7)
    @test std([AstroSolve.draw(n, rng, 2.0) for _ in 1:20_000]) ≈ 0.67 rtol = 0.05
    @test_throws ArgumentError SunAngleNoise(Pair{Float64,Float64}[])
    @test_throws ArgumentError SunAngleNoise([3.0 => 0.1, 3.0 => 0.2])
    @test_throws ArgumentError SunAngleNoise([3.0 => 0.0])
    @test_throws ArgumentError SunAngleNoise([200.0 => 0.1])
end

@testset "Measurements — observables carry their own noise and bias" begin
    gs  = _Station("DSS-14")
    sat = _Station("Explorer")
    path = SignalPath(gs, sat, gs)

    # Defaults: noise-free, unbiased.
    r = TwoWayRange(path)
    @test AstroSolve.variance(r.noise) == 0.0
    @test r.bias == 0.0
    @test r.path === path

    d = TwoWayDoppler(path; noise = MeasurementNoise(1e-4), bias = 2.0e-6)
    @test AstroSolve.variance(d.noise) ≈ 1e-8 atol = 1e-20
    @test d.bias == 2.0e-6

    @test r isa AbstractMeasurement
    @test d isa AbstractMeasurement

    # Type parameters stay concrete, so a list of one observable type is concretely typed.
    @test isconcretetype(typeof(r))
    @test isconcretetype(typeof(d))
    @test typeof(r).parameters[1] === typeof(path)

    # Two observables on the same path are independent objects.
    r2 = TwoWayRange(path; noise = MeasurementNoise(0.01))
    @test AstroSolve.variance(r.noise) == 0.0
    @test AstroSolve.variance(r2.noise) ≈ 1e-4 atol = 1e-18
end

@testset "Measurements — bias is a settable quantity with a tag" begin
    m = TwoWayRange(SignalPath(_Station("DSS-14"), _Station("Explorer"), _Station("DSS-14")))

    @test bias(m) == 0.0
    @test bias!(m; to = 0.005) === m
    @test bias(m) == 0.005

    # The generic writer a solver uses reaches the same field.
    @test is_settable(m, bias)
    set_quantity!(m, bias; to = -0.001)
    @test m.bias == -0.001
    @test label(bias) == "Measurement bias"

    # The tag joins the quantity to the field interface.
    @test tag(bias) === Bias()
    @test get_field(m, Bias()) == -0.001
    set_field!(m, Bias(), 0.002)
    @test bias(m) == 0.002
end

# Two participants at fixed states: a 3-4-5 triangle in the xy plane, the second moving.
const _A = _Station("A")
const _B = _Station("B")
const _STATES = Dict{Any,Vector{Float64}}(
    _A => [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    _B => [3.0, 4.0, 0.0, 0.3, 0.4, 1.0])
_posvel(p) = _STATES[p]

@testset "Measurements — predict: range and range rate from geometry" begin
    one_way = SignalPath(_A, _B)
    two_way = SignalPath(_A, _B, _A)

    @test predict(TwoWayRange(one_way), nothing, _posvel) ≈ 5.0
    @test predict(TwoWayRange(two_way), nothing, _posvel) ≈ 10.0
    @test predict(TwoWayRange(two_way; bias = 0.25), nothing, _posvel) ≈ 10.25

    # Range rate is the velocity component along the line of sight: (3·0.3 + 4·0.4)/5 = 0.5.
    @test predict(TwoWayDoppler(one_way), nothing, _posvel) ≈ 0.5
    @test predict(TwoWayDoppler(two_way), nothing, _posvel) ≈ 1.0
    @test predict(TwoWayDoppler(two_way; bias = -0.1), nothing, _posvel) ≈ 0.9

    # A single-participant path has no leg.
    @test_throws ArgumentError predict(TwoWayRange(SignalPath(_A)), nothing, _posvel)
    @test_throws ArgumentError predict(TwoWayDoppler(SignalPath(_A)), nothing, _posvel)

    # The numeric type follows the states.
    dual = p -> ForwardDiff.Dual.(_STATES[p], 1.0)
    @test predict(TwoWayRange(one_way), nothing, dual) isa ForwardDiff.Dual
end

@testset "Measurements — predict_partials against ForwardDiff" begin
    # Perturb the state of one participant at a time; participants that appear twice in the
    # path move together, so the finite partial is the sum of the two per-position partials.
    function _ad_partials(m, states)
        grads = Dict{Any,Vector{Float64}}()
        for q in unique(collect(m.path))
            f = x -> predict(m, nothing, p -> p === q ? x : states[p])
            grads[q] = ForwardDiff.gradient(f, states[q])
        end
        return grads
    end
    function _summed(rows, path)
        out = Dict{Any,SVector{6,Float64}}()
        for (i, p) in enumerate(path)
            out[p] = get(out, p, zero(SVector{6,Float64})) + rows[i]
        end
        return out
    end

    for path in (SignalPath(_A, _B), SignalPath(_A, _B, _A)),
        make in (TwoWayRange, TwoWayDoppler)
        m    = make(path)
        rows = predict_partials(m, nothing, _posvel)
        @test length(rows) == length(path)
        @test eltype(rows) === SVector{6,Float64}
        by_ad  = _ad_partials(m, _STATES)
        by_sum = _summed(rows, path)
        for p in unique(collect(path))
            @test by_sum[p] ≈ by_ad[p] atol = 1e-12
        end
    end

    # Range partials: the unit line of sight on the receiving end, no velocity dependence.
    H = predict_partials(TwoWayRange(SignalPath(_A, _B)), nothing, _posvel)
    @test H[2] ≈ SVector(0.6, 0.8, 0.0, 0.0, 0.0, 0.0)
    @test H[1] ≈ -H[2]

    # Doppler velocity partials are the unit line of sight.
    H = predict_partials(TwoWayDoppler(SignalPath(_A, _B)), nothing, _posvel)
    @test H[2][4:6] ≈ [0.6, 0.8, 0.0]
    @test H[1] ≈ -H[2]

    # The bias does not enter the state partials.
    @test predict_partials(TwoWayRange(SignalPath(_A, _B); bias = 3.0), nothing, _posvel) ==
          predict_partials(TwoWayRange(SignalPath(_A, _B)), nothing, _posvel)

    # Integer states are accepted: the partials are floating point whatever the states are.
    ints = Dict{Any,Vector{Int}}(_A => [0, 0, 0, 0, 0, 0], _B => [3, 4, 0, 3, 4, 0])
    for make in (TwoWayRange, TwoWayDoppler)
        Hi = predict_partials(make(SignalPath(_A, _B)), nothing, p -> ints[p])
        @test eltype(Hi) === SVector{6,Float64}
        @test Hi[2] ≈ predict_partials(make(SignalPath(_A, _B)), nothing, p -> Float64.(ints[p]))[2]
    end

    # Dual-number states flow through both models and their partials.
    dual = p -> ForwardDiff.Dual.(_STATES[p], 1.0)
    for make in (TwoWayRange, TwoWayDoppler)
        @test predict(make(SignalPath(_A, _B, _A)), nothing, dual) isa ForwardDiff.Dual
        Hd = predict_partials(make(SignalPath(_A, _B, _A)), nothing, dual)
        @test eltype(eltype(Hd)) <: ForwardDiff.Dual
        @test ForwardDiff.value.(Hd[2]) ≈ predict_partials(make(SignalPath(_A, _B, _A)), nothing, _posvel)[2]
    end
end

@testset "Measurements — visibility defaults to unconditional" begin
    # A participant without a visibility constraint observes every position; a station
    # applies its own method.
    @test is_visible(_Station("DSS-14"), [7000.0, 0.0, 0.0], 0.0) === true
    @test is_visible("bare name", [0.0, 0.0, 0.0], 0.0) === true
    @test is_visible(nothing, nothing, nothing) === true
end

@testset "Measurements — input validation" begin
    @test_throws ArgumentError SignalPath()
    empty_msg = try; SignalPath(); catch e; sprint(showerror, e); end
    @test occursin("at least one participant", empty_msg)

    gs = _Station("DSS-14")
    @test_throws ArgumentError SignalPath(gs, gs)
    @test_throws ArgumentError SignalPath(gs, _Station("Explorer"), gs, gs)
    adj_msg = try; SignalPath(gs, gs); catch e; sprint(showerror, e); end
    @test occursin("DSS-14", adj_msg)
    @test occursin("relay to itself", adj_msg)

    @test SignalPath(gs, _Station("Explorer"), gs) isa SignalPath

    @test_throws DomainError MeasurementNoise(-1.0)
    @test_throws DomainError MeasurementNoise(-1e-12)
    σ_msg = try; MeasurementNoise(-0.5); catch e; sprint(showerror, e); end
    @test occursin("non-negative", σ_msg)
    @test occursin("-0.5", σ_msg)

    @test MeasurementNoise(0.0).sigma == 0.0
end

@testset "Measurements — a range's time bias is a settable quantity with a tag" begin
    path = SignalPath(_Station("WS1S"), _Station("LRO"), _Station("WS1S"))
    m = TwoWayRange(path; time_bias = 3.0e-3)
    @test time_bias(m) == 3.0e-3
    @test occursin("time_bias = 0.003", sprint(show, m))
    @test !occursin("time_bias", sprint(show, TwoWayRange(path)))

    @test time_bias!(m; to = -2.0e-3) === m
    @test time_bias(m) == -2.0e-3
    @test is_settable(m, time_bias)
    set_quantity!(m, time_bias; to = 1.0e-3)
    @test m.time_bias == 1.0e-3
    @test label(time_bias) == "Time bias"

    @test tag(time_bias) === TimeBias()
    @test get_field(m, TimeBias()) == 1.0e-3
    set_field!(m, TimeBias(), 6.0e-3)
    @test time_bias(m) == 6.0e-3

    # A Doppler has none.
    @test !hasproperty(TwoWayDoppler(path), :time_bias)
end
