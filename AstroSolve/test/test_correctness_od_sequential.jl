# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The sequential estimator through `solve!`, and the filter stepped by hand.
#
# The data is exact, simulated from the same ODProblem shape the estimate uses, so what the filter
# recovers is checked against the truth rather than against a statistical bound. Three properties
# anchor the file: the filter alone ends on the truth at the last record; the filter with the
# smoother, iterated, is the MAP estimate of the epoch state under the prior, so it agrees with
# Batch on the same data and prior; and one record stepped by hand is the same arithmetic as
# `solve!`, so the two give the same answer to round-off.

using AstroSolve
using AstroSolve: solve!, simulate
using AstroModels
using AstroManeuvers
using AstroCallbacks
using AstroProp
using AstroStates
using AstroEpochs
using AstroFrames
using AstroUniverse
using EpicycleBase
using LinearAlgebra
using Test

const _SQ_T0  = Time("2020-03-01T00:00:00.000", TT(), ISOT())
const _SQ_LEO = [6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]
const _SQ_MEO = [0.0, 26560.0, 0.0, -3.0, 0.0, 2.4]
const _SQ_DV  = [0.002, 0.0, 0.001]
const _SQ_TIMES = (span = (_SQ_T0 + 60 / 86400, _SQ_T0 + 5400 / 86400), dt = 60.0)   # dt in s
const _SQ_P0  = Diagonal([1e0, 1e0, 1e0, 1e-6, 1e-6, 1e-6])      # a kilometre and a metre per second
const _SQ_ERR = [0.5, -0.5, 0.3, 5e-4, -5e-4, 3e-4]

_sq_at(dt) = _SQ_T0 + dt / 86400.0
_sq_order(t) = AstroSolve._od_order(t)
_sq_station(name, lat, lon) = GroundStation(name = name, body = earth, latitude = lat, longitude = lon,
                                            altitude = 1.0, min_elevation = 5.0)
_sq_stations() = [_sq_station("DSS-14", 35.4267, -116.89), _sq_station("DSS-63", 40.431, -4.248),
                  _sq_station("DSS-43", -35.402, 148.981)]
_sq_prop() = OrbitPropagator(ForceModel(HarmonicGravity(earth; degree = 4, order = 0, model = Zonal())),
                             IntegratorConfig(Vern9(); dt = 60.0, reltol = 1e-12, abstol = 1e-12))
_sq_sc(x; name = "LEO") = Spacecraft(state = CartesianState(copy(x)), time = _SQ_T0, mass = 1000.0, name = name,
                                     coord_sys = CoordinateSystem(earth, ICRF()))
_sq_burn(sc, dv; t = 1800.0) =
    ImpulseEvent(sc, ImpulsiveManeuver(axes = VNB(), element1 = dv[1], element2 = dv[2], element3 = dv[3]);
                 epoch = _sq_at(t), name = "TCM")
_sq_tracking(stations, scs) = AbstractMeasurement[
    [TwoWayRange(SignalPath(g, s, g); noise = MeasurementNoise(1e-3)) for g in stations for s in scs]...,
    [TwoWayDoppler(SignalPath(g, s, g); noise = MeasurementNoise(1e-6)) for g in stations for s in scs]...]

"""Exact records of the truth, with or without the burn, and the truth state at the last record."""
function _sq_truth(; burn = false)
    stations = _sq_stations()
    truth = _sq_sc(_SQ_LEO)
    events = burn ? [_sq_burn(truth, _SQ_DV)] : AbstractEvent[]
    problem = ODProblem(propagators = [truth => _sq_prop()], measurements = _sq_tracking(stations, [truth]), events = events)
    records = simulate(problem; _SQ_TIMES..., noise = false)
    t_end = records[argmax(_sq_order.(r.epoch for r in records))].epoch
    td = TrajectoryData(TrajectoryLayout(truth => _sq_prop(); events = events), t_end)
    return stations, records, state(td, truth, t_end), t_end
end

"""A problem from the perturbed guess; `burn` adds the event with its Δv 10 % large."""
function _sq_problem(stations; burn = false, process_noise = nothing)
    sc = _sq_sc(_SQ_LEO .+ _SQ_ERR)
    solve_for = Any[Vary(state, sc; covariance = _SQ_P0, process_noise = process_noise)]
    events = AbstractEvent[]
    if burn
        tcm = _sq_burn(sc, 1.1 .* _SQ_DV)
        push!(solve_for, Vary(delta_v, tcm; sigma = 1e-3))
        push!(events, tcm)
    end
    return ODProblem(propagators = [sc => _sq_prop()], measurements = _sq_tracking(stations, [sc]),
                     solve_for = solve_for, events = events), sc
end

@testset "sequential — the filter alone ends on the truth at the last record" begin
    stations, records, x_end, t_end = _sq_truth()
    problem, sc = _sq_problem(stations)
    fit = solve!(problem, records; method = EKF())

    @test fit isa FilterFit
    @test fit.status === :filtered && fit.converged && fit.iterations == 1
    @test fit.labels == ["LEO x", "LEO y", "LEO z", "LEO vx", "LEO vy", "LEO vz"]
    @test _sq_order(fit.time) == _sq_order(t_end)

    # Exact data from a half-kilometre guess: the filter is within the metre and the millimetre per
    # second by the end of the arc, and inside the uncertainty it reports.
    @test norm(fit.estimate[1:3] - x_end[1:3]) < 1e-3
    @test norm(fit.estimate[4:6] - x_end[4:6]) < 1e-6
    @test all(abs.(fit.estimate - x_end) .<= 3 .* fit.sigma)
    @test fit.sigma ≈ sqrt.(diag(fit.covariance))
    @test isposdef(Symmetric(fit.covariance))

    # The spacecraft is at the last record, holding the estimate.
    @test to_posvel(sc) ≈ fit.estimate atol = 1e-12
    @test _sq_order(sc.time) == _sq_order(t_end)

    # One residual pair per record, in the records' order; every record used; nothing smoothed.
    @test length(fit.residuals) == length(fit.prefit) == length(fit.steps) == length(records)
    @test all(fit.used) && all(==(:none), fit.reason)
    @test all(s.smoothed === nothing for s in fit.steps)
    @test all(_sq_order(fit.steps[k].time) == _sq_order(records[k].epoch) for k in eachindex(records))
    # The postfit residual is smaller than the prefit where the update did something, and the
    # late ones are at the integrator's level.
    @test sum(abs2, fit.residuals) < sum(abs2, fit.prefit)
    # One pass from a half-kilometre guess carries its start-up transient and its linearization in
    # the residuals; the pass from the smoothed epoch state, below, is what reaches the floor.
    @test fit.wrms < 0.1
end

@testset "sequential — filter and smoother give the epoch state, and agree with Batch" begin
    stations, records, _, _ = _sq_truth()
    problem, sc = _sq_problem(stations)
    fit = solve!(problem, records; method = EKF(iterations = 6, smoother = RTS(), tol = 1e-6))

    @test fit.status in (:tolerance, :max_iterations)
    @test _sq_order(fit.time) == _sq_order(_SQ_T0)
    @test norm(fit.estimate[1:3] - _SQ_LEO[1:3]) < 1e-3
    @test norm(fit.estimate[4:6] - _SQ_LEO[4:6]) < 1e-6
    @test to_posvel(sc) ≈ fit.estimate atol = 1e-12
    @test sc.time == _SQ_T0
    @test length(fit.history) == fit.iterations
    @test fit.history[end].change < fit.history[1].change        # the passes settle
    @test fit.wrms < 1e-3                                         # the last pass starts on the truth
    @test all(s.smoothed !== nothing for s in fit.steps)

    # Smoothing cannot lose information anywhere, and gains some early in the arc.
    @test all(tr(s.smoothed_covariance) <= tr(s.covariance) + 1e-12 for s in fit.steps)
    @test tr(fit.steps[1].smoothed_covariance) < tr(fit.steps[1].covariance)
    # At the last record there is no later data, so the smoother returns the filter's answer.
    # Range and Doppler share each epoch, so the last processed record is the last of the sort.
    last = fit.steps[sortperm(records; by = r -> _sq_order(r.epoch))[end]]
    @test last.smoothed ≈ last.estimate atol = 1e-9

    # Cross-method: Batch on the same data and the same prior is the same MAP estimate, by
    # different arithmetic that shares no code with the smoother.
    batch_problem, _ = _sq_problem(stations)
    batch = solve!(batch_problem, records; method = Batch(abs_tol = 1e-9, rel_tol = 1e-9))
    @test all(abs.(fit.estimate - batch.estimate) .<= 0.1 .* batch.sigma)
    @test fit.sigma ≈ batch.sigma rtol = 0.05
end

@testset "sequential — a burn is recovered with the state" begin
    stations, records, x_end, t_end = _sq_truth(burn = true)
    problem, sc = _sq_problem(stations; burn = true)
    tcm = only(problem.events)
    fit = solve!(problem, records; method = EKF(iterations = 4, smoother = RTS()))

    @test fit.labels[7:9] == ["TCM ΔvV", "TCM ΔvN", "TCM ΔvB"]
    @test norm(fit.estimate[1:3] - _SQ_LEO[1:3]) < 1e-3
    @test norm(fit.estimate[7:9] - _SQ_DV) < 1e-6
    @test delta_v(tcm) ≈ fit.estimate[7:9] atol = 1e-12       # written back onto the maneuver

    # The burn is unobservable until data after it arrives: its sigma does not move before the
    # burn and does afterwards.
    before = [s for s in fit.steps if _sq_order(s.time) < _sq_order(_sq_at(1800.0))]
    after  = [s for s in fit.steps if _sq_order(s.time) > _sq_order(_sq_at(1800.0))]
    @test all(sqrt(s.covariance[7, 7]) ≈ 1e-3 for s in before)
    @test sqrt(after[end].covariance[7, 7]) < 1e-5

    # The filter alone ends on the truth past the burn.
    problem, sc = _sq_problem(stations; burn = true)
    fit = solve!(problem, records; method = EKF())
    @test norm(fit.estimate[1:3] - x_end[1:3]) < 2e-3
    @test norm(fit.estimate[7:9] - _SQ_DV) < 1e-5
end

@testset "sequential — two spacecraft tracked by the same stations" begin
    stations = _sq_stations()
    leo, meo = _sq_sc(_SQ_LEO), _sq_sc(_SQ_MEO; name = "MEO")
    truth = ODProblem(propagators = [leo => _sq_prop(), meo => _sq_prop()], measurements = _sq_tracking(stations, [leo, meo]))
    records = simulate(truth; _SQ_TIMES..., noise = false)
    @test any(r -> r.participants[2] == "MEO", records)

    leo_e, meo_e = _sq_sc(_SQ_LEO .+ _SQ_ERR), _sq_sc(_SQ_MEO .+ 2 .* _SQ_ERR; name = "MEO")
    problem = ODProblem(propagators = [leo_e => _sq_prop(), meo_e => _sq_prop()],
                        measurements = _sq_tracking(stations, [leo_e, meo_e]),
                        solve_for = [Vary(state, leo_e; covariance = _SQ_P0), Vary(state, meo_e; covariance = 4 * _SQ_P0)])
    fit = solve!(problem, records; method = EKF(iterations = 4, smoother = RTS()))
    @test length(fit.estimate) == 12
    @test norm(fit.estimate[1:3] - _SQ_LEO[1:3]) < 1e-3
    @test norm(fit.estimate[7:9] - _SQ_MEO[1:3]) < 1e-2
    @test to_posvel(leo_e) ≈ fit.estimate[1:6] atol = 1e-12
    @test to_posvel(meo_e) ≈ fit.estimate[7:12] atol = 1e-12
end

@testset "sequential — editing skips an outlier, process noise widens the covariance" begin
    stations, records, x_end, _ = _sq_truth()
    bad = copy(records)
    k = findfirst(r -> r isa TwoWayRangeObservation && _sq_order(r.epoch) > _sq_order(_sq_at(2400.0)), bad)
    r = bad[k]
    bad[k] = AstroSolve._od_with(r, :value, r.value + 1.0)      # a kilometre off

    problem, _ = _sq_problem(stations)
    edited = solve!(problem, bad; method = EKF(editing = 3.0))
    @test !edited.used[k] && edited.reason[k] === :sigma
    @test count(!, edited.used) == 1
    @test abs(edited.prefit[k]) > 0.9
    @test edited.residuals[k] == edited.prefit[k]                 # untouched by an update it did not make
    @test norm(edited.estimate[1:3] - x_end[1:3]) < 1e-3

    problem, _ = _sq_problem(stations)
    unedited = solve!(problem, bad; method = EKF())
    @test all(unedited.used)
    @test norm(unedited.estimate[1:3] - x_end[1:3]) > norm(edited.estimate[1:3] - x_end[1:3])

    # Process noise on the velocity grows the covariance between records, so the filter ends less
    # certain, and the two answers differ.
    problem, _ = _sq_problem(stations)
    quiet = solve!(problem, records; method = EKF())
    problem, _ = _sq_problem(stations; process_noise = DiagonalSNC([0.0, 0.0, 0.0, 1e-12, 1e-12, 1e-12]))
    noisy = solve!(problem, records; method = EKF())
    @test tr(noisy.covariance) > tr(quiet.covariance)
    @test noisy.estimate != quiet.estimate
end

@testset "sequential — Gauss-Markov process noise decays a parameter toward its steady state" begin
    stations, records, _, _ = _sq_truth()
    ordered = sort(records; by = r -> _sq_order(r.epoch))
    C, τ = 1e-6, 1800.0                                           # a metre of range bias, half an hour
    function biased(pn)
        sc = _sq_sc(_SQ_LEO .+ _SQ_ERR)
        tracking = _sq_tracking(stations, [sc])
        ODProblem(propagators = [sc => _sq_prop()], measurements = tracking,
                  solve_for = Any[Vary(state, sc; covariance = _SQ_P0), Vary(bias, tracking[1]; sigma = sqrt(C), process_noise = pn)])
    end

    # Over each step the bias and its block of the transition decay by m = e^(-Δt/τ), and its
    # variance moves toward C: m² P + (1 - m²) C.
    kf = FilterState(biased(GaussMarkov(time_constant = τ)))
    foreach(r -> step!(kf, r), ordered)
    b = 7
    moved = 0
    for k in 2:length(kf.steps)
        s, prev = kf.steps[k], kf.steps[k - 1]
        Δt = (_sq_order(s.time) - _sq_order(prev.time)) * 86400.0
        Δt > 1e-9 || continue
        m = exp(-Δt / τ)
        @test s.Φ[b, b] ≈ m
        @test s.x_pre[b] ≈ m * prev.x_post[b] atol = 1e-15
        @test s.P_pre[b, b] ≈ m^2 * prev.P_post[b, b] + (1 - m^2) * C
        moved += 1
    end
    @test moved > 10

    # With a time constant far longer than the arc the bias is a constant, as with no noise.
    long = solve!(biased(GaussMarkov(time_constant = 1e15)), records; method = EKF())
    none = solve!(biased(nothing), records; method = EKF())
    @test long.estimate ≈ none.estimate atol = 1e-9
    @test long.covariance ≈ none.covariance atol = 1e-14
end

@testset "sequential — stepped by hand is the same filter" begin
    stations, records, _, _ = _sq_truth()
    problem, _ = _sq_problem(stations)
    whole = solve!(problem, records; method = EKF())

    problem, sc = _sq_problem(stations)
    kf = FilterState(problem)
    @test kf.time == _SQ_T0
    @test kf.estimate ≈ _SQ_LEO .+ _SQ_ERR
    @test kf.covariance == Matrix(_SQ_P0)
    @test kf.labels == whole.labels
    @test propertynames(kf) == (:time, :estimate, :covariance, :sigma, :labels)
    sigma_before = kf.sigma[1]

    ordered = sort(records; by = r -> _sq_order(r.epoch))
    infos = [step!(kf, r) for r in ordered]
    @test kf.estimate ≈ whole.estimate atol = 1e-12
    @test kf.covariance ≈ whole.covariance atol = 1e-12
    @test kf.sigma[1] < sigma_before
    @test all(i.used for i in infos)
    @test [i.postfit for i in infos] ≈ whole.residuals[sortperm(records; by = r -> _sq_order(r.epoch))]
    @test occursin("records processed", sprint(show, kf))

    # Stepping does not move the spacecraft; `solve!` does, at the end.
    @test to_posvel(sc) ≈ _SQ_LEO .+ _SQ_ERR
    @test sc.time == _SQ_T0

    # A record before the filter's time is refused, and names the direction.
    @test_throws ArgumentError step!(kf, ordered[1])
end

@testset "sequential — what it refuses" begin
    stations, records, _, _ = _sq_truth()

    # A filter needs a prior on every variable.
    sc = _sq_sc(_SQ_LEO .+ _SQ_ERR)
    no_prior = ODProblem(propagators = [sc => _sq_prop()], measurements = _sq_tracking(stations, [sc]),
                         solve_for = [Vary(state, sc)])
    err = try; solve!(no_prior, records; method = EKF()); nothing; catch e; e; end
    @test err isa ArgumentError
    @test occursin("covariance", sprint(showerror, err))

    problem, _ = _sq_problem(stations)
    @test_throws ArgumentError solve!(problem, records; method = EKF(editing = SigmaEdit()))
    @test_throws ArgumentError solve!(problem, records; method = EKF(editing = "loose"))
    @test_throws ArgumentError solve!(problem, records; method = EKF(iterations = 2))
    @test_throws ArgumentError solve!(problem, records; method = EKF(iterations = 0, smoother = RTS()))
    @test_throws ArgumentError solve!(problem, records; method = EKF(smoother = :rts))
    @test_throws ArgumentError solve!(problem, AstroSolve.AbstractObservation[]; method = EKF())

    # Process noise that is not a model.
    problem, _ = _sq_problem(stations; process_noise = 0.5)
    err = try; solve!(problem, records; method = EKF()); nothing; catch e; e; end
    @test err isa ArgumentError
    @test occursin("process_noise", sprint(showerror, err))

    # Data before the epoch is the batch estimator's: an estimate whose epoch is half an hour in.
    late = Spacecraft(state = CartesianState(copy(_SQ_LEO)), time = _sq_at(1800.0), mass = 1000.0, name = "LEO",
                      coord_sys = CoordinateSystem(earth, ICRF()))
    problem = ODProblem(propagators = [late => _sq_prop()], measurements = _sq_tracking(stations, [late]),
                        solve_for = [Vary(state, late; covariance = _SQ_P0)])
    err = try; solve!(problem, records; method = EKF()); nothing; catch e; e; end
    @test err isa ArgumentError
    @test occursin("Batch", sprint(showerror, err))
end

# Every time tag carries a range and a Doppler from each station that sees the spacecraft. Their
# order within the tag must not change the answer: each is linearized about the same state, and
# the updates are folded in when the filter moves on (Carpenter and D'Souza 2018, Algorithm 3.1).
@testset "sequential — records at one time tag give the same answer in any order" begin
    stations, records, x_end, _ = _sq_truth()
    by_time = sort(records; by = r -> _sq_order(r.epoch))
    reversed = AstroSolve.AbstractObservation[]
    i = 1
    while i <= length(by_time)
        j = i
        while j < length(by_time) && _sq_order(by_time[j + 1].epoch) == _sq_order(by_time[i].epoch)
            j += 1
        end
        append!(reversed, reverse(by_time[i:j]))
        i = j + 1
    end
    @test reversed != by_time                                   # the tags do share records
    @test count(k -> _sq_order(by_time[k].epoch) == _sq_order(by_time[k + 1].epoch), 1:length(by_time) - 1) > 0

    problem, _ = _sq_problem(stations)
    one = solve!(problem, by_time; method = EKF())
    problem, _ = _sq_problem(stations)
    other = solve!(problem, reversed; method = EKF())
    @test one.estimate ≈ other.estimate rtol = 1e-10
    @test one.covariance ≈ other.covariance rtol = 1e-8
    @test norm(one.estimate[1:3] - x_end[1:3]) < 1e-3

    # Stepped by hand, the estimate between two records at one tag already carries the first
    # update, and the nominal the second row is taken at is the one before both.
    problem, _ = _sq_problem(stations)
    kf = FilterState(problem)
    x0 = copy(kf.estimate)
    step!(kf, by_time[1])
    @test kf.estimate != x0
    @test getfield(kf, :nominal) == x0 || _sq_order(by_time[1].epoch) != _sq_order(_SQ_T0)
    k = findfirst(r -> _sq_order(r.epoch) == _sq_order(by_time[1].epoch), by_time[2:end])
    if k !== nothing
        nominal = copy(getfield(kf, :nominal))
        step!(kf, by_time[1 + k])
        @test getfield(kf, :nominal) == nominal                 # not rectified until the filter moves
        @test any(!=(0.0), getfield(kf, :deviation))
    end
end

# DSS-14's and DSS-63's range each in two passes, with a two-minute hole in the middle of each
# station's pass and a different bias either side: 10 m before the hole and −8 m after. DSS-43
# keeps one pass at 10 m. The Doppler runs through the holes and carries the orbit.
const _SQ_HOLES = ((800.0, 950.0), (2100.0, 2200.0))
_sq_seconds(t) = (_sq_order(t) - _sq_order(_SQ_T0)) * 86400.0
_sq_pass_bias(t) = (s = _sq_seconds(t); s < 850 ? 0.010 : s < 1500 ? -0.008 : s < 2150 ? 0.010 : s < 3000 ? -0.008 : 0.010)
function _sq_pass_records(records)
    out = AbstractObservation[]
    for r in records
        r isa TwoWayRangeObservation || (push!(out, r); continue)
        any(h -> h[1] <= _sq_seconds(r.epoch) <= h[2], _SQ_HOLES) && continue
        push!(out, TwoWayRangeObservation(r.epoch, r.value + _sq_pass_bias(r.epoch), r.participants))
    end
    return out
end
function _sq_pass_problem(stations; per_pass = true)
    sc = _sq_sc(_SQ_LEO .+ _SQ_ERR)
    tracking = _sq_tracking(stations, [sc])
    noise = per_pass ? PerPass(gap = 150.0) : nothing
    ranges = [m for m in tracking if m isa TwoWayRange]
    solve_for = Any[Vary(state, sc; covariance = _SQ_P0), [Vary(bias, m; sigma = 0.1, process_noise = noise) for m in ranges]...]
    return ODProblem(propagators = [sc => _sq_prop()], measurements = tracking, solve_for = solve_for), ranges
end

@testset "PerPass — Batch and SRIF estimate a range bias for each pass" begin
    stations, records, _, _ = _sq_truth()
    passes = _sq_pass_records(records)
    for method in (Batch(iterations = 10), SRIF(iterations = 10))
        problem, ranges = _sq_pass_problem(stations)
        fit = solve!(problem, passes; method)
        @test norm(fit.estimate[1:3] - _SQ_LEO[1:3]) < 1e-3
        labelled = findall(l -> occursin("pass from", l), fit.labels)
        @test length(labelled) == length(ranges) + 2         # DSS-14 and DSS-63 in two passes each
        for k in labelled
            start = Time(split(fit.labels[k], "pass from ")[2] * ":00.000", TT(), ISOT())
            @test fit.estimate[k] ≈ _sq_pass_bias(start) atol = 1e-5
        end
        # Afterwards each measurement holds its first pass's bias.
        @test all(m -> abs(m.bias - 0.010) < 1e-5, ranges)
    end
    # One bias for the whole arc cannot fit both passes.
    problem, _ = _sq_pass_problem(stations; per_pass = false)
    one = solve!(problem, passes; method = Batch(iterations = 10))
    problem, _ = _sq_pass_problem(stations)
    each = solve!(problem, passes; method = Batch(iterations = 10))
    @test each.wrms < one.wrms / 10
end

@testset "PerPass — the filter resets a bias at each pass, and the smoother recovers each pass's" begin
    stations, records, _, _ = _sq_truth()
    passes = _sq_pass_records(records)
    problem, ranges = _sq_pass_problem(stations)
    fit = solve!(problem, passes; method = EKF(iterations = 4, smoother = RTS(), tol = 1e-6))
    @test norm(fit.estimate[1:3] - _SQ_LEO[1:3]) < 1e-3
    for (j, m) in enumerate(ranges), (k, r) in enumerate(passes)
        r isa TwoWayRangeObservation && r.participants[1] == m.path.names[1] || continue
        @test fit.steps[k].smoothed[6 + j] ≈ _sq_pass_bias(r.epoch) atol = 1e-5
    end
    @test_throws ArgumentError solve!(ODProblem(propagators = [problem.spacecraft[1] => _sq_prop()], measurements = problem.measurements,
                                                solve_for = [Vary(state, problem.spacecraft[1]; covariance = _SQ_P0, process_noise = PerPass())]),
                                      passes; method = EKF())
end

# The range modulo 100 km: each estimator takes a record's lane on its first evaluation and holds it.
_sq_modulo(records) = AbstractObservation[r isa TwoWayRangeObservation ?
    TwoWayRangeObservation(r.epoch, mod(r.value, 100.0), r.participants; modulus = 100.0) : r for r in records]

@testset "ambiguity — the lane nearest the observed value, floating until the batch's corrections are small" begin
    stations, records, x_end, _ = _sq_truth()
    wrapped = _sq_modulo(records)
    ranges = count(r -> r isa TwoWayRangeObservation, wrapped)
    # From a half-kilometre a priori the first corrections move the ranges a few kilometres, a tenth
    # of the modulus or less, so the lanes lock within two iterations; only the iterations after are judged.
    problem, _ = _sq_problem(stations)
    batch = solve!(problem, wrapped; method = Batch(iterations = 10))
    @test norm(batch.estimate[1:3] - _SQ_LEO[1:3]) < 1e-3
    @test count(batch.used) == length(wrapped)
    lock = findfirst(h -> h.lanes === :locked, batch.history)
    @test lock !== nothing && lock <= 2 && all(h -> h.lanes === :held, batch.history[lock + 1:end])
    @test batch.converged && batch.iterations > lock
    @test sum(n -> parse(Int, match(r": (\d+) ambiguities of 100 km", n)[1]), batch.notes) == ranges
    # From 30 km and 30 m/s off, the orbit moves several kilometres a correction: the lanes float,
    # then lock, and the fit converges on the truth.
    sc = _sq_sc(_SQ_LEO .+ [30.0, -20.0, 10.0, 0.03, -0.02, 0.01])
    far = ODProblem(propagators = [sc => _sq_prop()], measurements = _sq_tracking(stations, [sc]),
                    solve_for = [Vary(state, sc; sigma = [100.0, 100.0, 100.0, 0.1, 0.1, 0.1])])
    fit = solve!(far, wrapped; method = Batch(iterations = 20))
    states = [h.lanes for h in fit.history]
    @test states[1] === :floating && :locked in states && states[end] === :held
    @test fit.converged && norm(fit.estimate[1:3] - _SQ_LEO[1:3]) < 1e-3
    # Iterations run out while the lanes still float: the fit says so.
    sc = _sq_sc(_SQ_LEO .+ [30.0, -20.0, 10.0, 0.03, -0.02, 0.01])
    short = ODProblem(propagators = [sc => _sq_prop()], measurements = _sq_tracking(stations, [sc]),
                      solve_for = [Vary(state, sc; sigma = [100.0, 100.0, 100.0, 0.1, 0.1, 0.1])])
    cut = solve!(short, wrapped; method = Batch(iterations = 1))
    @test cut.status === :lanes_floating && !cut.converged && occursin("still moving", cut.message)
    # The filter takes each record's nearest lane on its estimate just before the update, from a
    # good prior or a loose one.
    problem, _ = _sq_problem(stations)
    seq = solve!(problem, wrapped; method = EKF())
    @test norm(seq.estimate[1:3] - x_end[1:3]) < 1e-3
    @test count(seq.used) == length(wrapped)
    sc = _sq_sc(_SQ_LEO .+ _SQ_ERR)
    loose = ODProblem(propagators = [sc => _sq_prop()], measurements = _sq_tracking(stations, [sc]),
                      solve_for = [Vary(state, sc; sigma = [100.0, 100.0, 100.0, 0.1, 0.1, 0.1])])
    lfit = solve!(loose, wrapped; method = EKF())
    @test count(lfit.used) == length(wrapped)
    @test norm(lfit.estimate[1:3] - x_end[1:3]) < 1e-3
end
