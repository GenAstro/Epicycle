# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Batch measurement editing: GTDS sigma editing as GMAT implements it.
#
# The truth is of three kinds. The editing rule is checked exactly, against the residuals and the
# iteration history the fit reports: a record is used precisely when its residual is under the
# level the rule gives. A fit with editing is checked against a fit without editing on the records
# it kept. And five outliers of known size are injected into simulated range, two gross (5000 and
# 4000 σ) and three of 15 σ, as the prototype regression did.
#
# The fixture is one station tracking a two-body low Earth orbit for one revolution, range and
# Doppler every minute with simulated noise, 180 records. The station's mask is off so every epoch
# is tracked, except in the exclusion test, which turns it on.

using AstroSolve
using AstroSolve: solve!, simulate
using AstroModels
using AstroProp
using AstroStates
using AstroEpochs
using AstroFrames
using AstroUniverse
using LinearAlgebra
using Test

const _ED_T0    = Time("2020-03-01T00:00:00.000", TT(), ISOT())
const _ED_TRUTH = [6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]
const _ED_SIG_R = 1e-3                                         # range, km
const _ED_SIG_D = 1e-6                                         # range rate, km/s
const _ED_ERR   = [0.1, -0.1, 0.05, 1e-4, -1e-4, 5e-5]         # the a priori's error: 100 m and 0.1 m/s, so only blunders pass 3000 σ
const _ED_POOR  = [1.0, -1.0, 0.5, 1e-3, -1e-3, 5e-4]          # a kilometre and a metre per second: good records pass 3000 σ too
const _ED_P0    = Diagonal([1e2, 1e2, 1e2, 1e-2, 1e-2, 1e-2])  # its covariance

_ed_station(mask) = GroundStation(name = "DSS-14", body = earth, latitude = 35.4267, longitude = -116.89,
                                  altitude = 1.0, min_elevation = mask)
_ed_prop() = OrbitPropagator(ForceModel(PointMassGravity(earth, ())),
                             IntegratorConfig(Vern9(); dt = 60.0, reltol = 1e-12, abstol = 1e-12))
_ed_sc(x) = Spacecraft(state = CartesianState(copy(x)), time = _ED_T0, coord_sys = CoordinateSystem(earth, ICRF()), name = "Sat")
_ed_tracking(g, s) = AbstractMeasurement[TwoWayRange(SignalPath(g, s, g); noise = MeasurementNoise(_ED_SIG_R)),
                                         TwoWayDoppler(SignalPath(g, s, g); noise = MeasurementNoise(_ED_SIG_D))]

# Range comes before Doppler at each epoch, so range records sit at odd positions.
const _ED_BAD   = [2k - 1 for k in (5, 20, 45, 70, 85)]
const _ED_BUMPS = (5000, 4000, 15, 15, 15) .* _ED_SIG_R

const _ED_CLEAN = let truth = _ed_sc(_ED_TRUTH)
    simulate(ODProblem(propagators = [truth => _ed_prop()], measurements = _ed_tracking(_ed_station(-90.0), truth));
             span = (_ED_T0 + 60 / 86400, _ED_T0 + 5400 / 86400), dt = 60.0, seed = 7)
end
const _ED_RECORDS = let records = copy(_ED_CLEAN)
    for (k, bump) in zip(_ED_BAD, _ED_BUMPS)
        r = records[k]
        records[k] = AstroSolve._od_with(r, :value, r.value + bump)
    end
    records
end

_ed_sigma(records) = [r isa TwoWayRangeObservation ? _ED_SIG_R : _ED_SIG_D for r in records]

# A fresh problem from the a priori; `solve!` writes its estimate into the spacecraft, so every
# fit gets its own.
function _ed_problem(; err = _ED_ERR, mask = -90.0, prior = true)
    sc = _ed_sc(_ED_TRUTH .+ err)
    v = prior ? Vary(state, sc; covariance = _ED_P0) : Vary(state, sc)
    return ODProblem(spacecraft = sc, propagator = _ed_prop(), measurements = _ed_tracking(_ed_station(mask), sc), solve_for = [v])
end

_ed_fit(records = _ED_RECORDS; problem = _ed_problem(), kw...) = solve!(problem, records; method = Batch(; kw...))

# |r / σ| for every record, NaN where it was excluded.
_ed_z(fit, records) = abs.(fit.residuals ./ _ed_sigma(records))

@testset "editing — iteration 1 edits on the initial level" begin
    fit = _ed_fit(; editing = SigmaEdit(), iterations = 1)
    z = _ed_z(fit, _ED_RECORDS)
    @test fit.used == (z .<= 3000.0)
    @test all(fit.reason[.!fit.used] .=== :initial)
    @test !fit.used[_ED_BAD[1]] && !fit.used[_ED_BAD[2]]               # 5000 and 4000 σ
    @test fit.history[1].edited == count(!, fit.used)

    lower = _ed_fit(; editing = SigmaEdit(initial = 500.0), iterations = 1)
    @test lower.used == (_ed_z(lower, _ED_RECORDS) .<= 500.0)
    @test count(!, lower.used) > count(!, fit.used)
end

@testset "editing — later iterations edit on multiplier × the previous predicted RMS" begin
    fit = _ed_fit(; editing = SigmaEdit())
    @test fit.converged && length(fit.history) >= 2
    level = 3.0 * fit.history[end - 1].predicted
    @test fit.used == (_ed_z(fit, _ED_RECORDS) .<= level)
    @test all(fit.reason[.!fit.used] .=== :sigma)
    @test fit.history[end].edited == count(!, fit.used)

    # On the RMS rather than the predicted RMS, with an additive constant.
    rms = _ed_fit(; editing = SigmaEdit(predicted = false, multiplier = 3.5, additive = 0.5))
    @test length(rms.history) >= 2
    @test rms.used == (_ed_z(rms, _ED_RECORDS) .<= 3.5 * rms.history[end - 1].rms + 0.5)
end

@testset "editing — the injected outliers are left out" begin
    fit = _ed_fit(; editing = SigmaEdit())
    @test all(!fit.used[k] for k in _ED_BAD)
    # Anything else left out is noise past the level, which the rule test above checks exactly; at
    # three sigmas that is a few records in 180.
    @test count(!, fit.used) - length(_ED_BAD) <= 6
    # The estimate is the truth's to within its sigmas; without editing the 5000 σ point drags it off.
    @test all(abs.(fit.estimate - _ED_TRUTH) .<= 3 .* fit.sigma)
    unedited = _ed_fit()
    @test all(unedited.used)
    @test norm(unedited.estimate[1:3] - _ED_TRUTH[1:3]) > 10 * norm(fit.estimate[1:3] - _ED_TRUTH[1:3])
end

@testset "editing — an edited fit is the fit without the records it left out" begin
    edited = _ed_fit(; editing = SigmaEdit(), iterations = 20, rel_tol = 1e-10)
    kept = _ED_RECORDS[edited.used]
    plain = _ed_fit(kept; iterations = 20, rel_tol = 1e-10)
    @test all(plain.used)
    @test all(abs.(edited.estimate - plain.estimate) .<= 1e-3 .* edited.sigma)
    @test edited.covariance ≈ plain.covariance rtol = 1e-6
end

# From a kilometre off on clean data, the a priori puts most good records past the initial level;
# they come back as the orbit improves.
_ed_poor(; kw...) = _ed_fit(_ED_CLEAN; problem = _ed_problem(err = _ED_POOR), kw...)

@testset "editing — a record left out comes back when it falls under the level" begin
    first_iteration = _ed_poor(; editing = SigmaEdit(), iterations = 1)
    fit = _ed_poor(; editing = SigmaEdit())
    @test fit.converged
    returned = findall(.!first_iteration.used .& fit.used)
    @test count(!, first_iteration.used) > 100
    @test length(returned) > 100
    @test fit.history[end].edited < 10
end

@testset "editing — a frozen set stays what it was" begin
    at_two = _ed_poor(; editing = SigmaEdit(), iterations = 2)
    frozen = _ed_poor(; editing = SigmaEdit(freeze_after = 2))
    @test length(frozen.history) > 2
    @test frozen.used == at_two.used
    @test all(h.edited == frozen.history[2].edited for h in frozen.history[3:end])
    # Records the unfrozen rule would take back stay out, with the reason they were left out for.
    level = 3.0 * frozen.history[end - 1].predicted
    @test any(.!frozen.used .& (_ed_z(frozen, _ED_CLEAN) .<= level))
    @test all(frozen.reason[.!frozen.used] .=== :sigma)
end

@testset "editing — the weighted RMS pools the used residuals and the prior misfit" begin
    fit = _ed_fit(; editing = SigmaEdit(), iterations = 20, rel_tol = 1e-10)
    r = (fit.residuals ./ _ed_sigma(_ED_RECORDS))[fit.used]
    d = fit.estimate - (_ED_TRUTH .+ _ED_ERR)
    @test fit.wrms ≈ sqrt((sum(abs2, r) + dot(d, inv(_ED_P0) * d)) / (length(r) + 1)) rtol = 1e-6
end

@testset "editing — an excluded record is never edited and not counted as edited" begin
    fit = _ed_fit(; problem = _ed_problem(mask = 10.0), editing = SigmaEdit())
    out = fit.reason .=== :elevation
    @test any(out) && any(.!out)
    @test all(isnan, fit.residuals[out])
    @test !any(fit.used[out])
    @test fit.history[end].excluded == count(out)
    @test fit.history[end].edited == count(!, fit.used) - count(out)
    @test all(fit.reason[.!fit.used .& .!out] .=== :sigma)
end

@testset "editing — a number is SigmaEdit(multiplier = k); nothing and Inf edit nothing" begin
    by_number = _ed_fit(; editing = 3.5)
    by_struct = _ed_fit(; editing = SigmaEdit(multiplier = 3.5))
    @test by_number.used == by_struct.used
    @test by_number.estimate == by_struct.estimate
    for editing in (nothing, Inf)
        fit = _ed_fit(; editing = editing)
        @test all(fit.used) && all(fit.reason .=== :none)
        @test all(h.edited == 0 for h in fit.history)
    end
end

@testset "editing — without a prior, editing that leaves too few records is an error" begin
    # Eight records, three of them gross: the initial level leaves five for six parameters.
    records = copy(_ED_CLEAN[1:8])
    for k in (1, 3, 5)
        r = records[k]
        records[k] = AstroSolve._od_with(r, :value, r.value + 5000 * _ED_SIG_R)
    end
    err = try
        _ed_fit(records; problem = _ed_problem(prior = false), editing = SigmaEdit())
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("5 of 8 records are left after exclusion and editing, for 6 estimated parameters", err.msg)
end

@testset "editing — editing that leaves too few records is an error with a prior too" begin
    # Ten kilometres off with a 10 km prior: iteration 1 edits all 180 records. GMAT stops here
    # whether or not there is a prior; before, the prior misfit alone, zero at the a priori, was the
    # weighted RMS and the fit reported convergence having used no data.
    err = try
        _ed_fit(_ED_CLEAN; problem = _ed_problem(err = 10 .* _ED_POOR), editing = SigmaEdit())
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin(r"[0-9]+ of 180 records are left after exclusion and editing, for 6 estimated parameters", err.msg)
    @test occursin("SigmaEdit(predicted = false)", err.msg)
end

@testset "editing — the inner loop drops records and its fit is the plain fit on what it kept" begin
    fit = _ed_fit(; editing = SigmaEdit(inner_loop = true), iterations = 20, rel_tol = 1e-10)
    inner = [h.inner for h in fit.history if h.inner !== nothing]
    @test !isempty(inner)
    @test all(i -> i.passes >= 1 && i.status in (:same_edits, :max_iterations), inner)
    @test all(!fit.used[k] for k in _ED_BAD)
    plain = _ed_fit(_ED_RECORDS[fit.used]; iterations = 20, rel_tol = 1e-10)
    @test all(abs.(fit.estimate - plain.estimate) .<= 1e-3 .* fit.sigma)
end

@testset "editing — a parameter no used record informs is left out of the correction, with a warning" begin
    # A range bias with no prior, every range record a 50 km blunder: the initial level edits them all,
    # the bias's column is empty, and GMAT's normal matrix reduction takes it out of the solve.
    records = map(_ED_CLEAN) do r
        r isa TwoWayRangeObservation || return r
        AstroSolve._od_with(r, :value, r.value + 50_000 * _ED_SIG_R)
    end
    sc = _ed_sc(_ED_TRUTH .+ _ED_ERR)
    tracking = _ed_tracking(_ed_station(-90.0), sc)
    problem = ODProblem(spacecraft = sc, propagator = _ed_prop(), measurements = tracking,
                        solve_for = [Vary(state, sc; covariance = _ED_P0), Vary(bias, tracking[1])])
    fit = @test_logs (:warn, r"no record used in this iteration informs TwoWayRange .* measurement bias") match_mode = :any solve!(
        problem, records; method = Batch(editing = SigmaEdit(), iterations = 3))
    @test !any(fit.used[[r isa TwoWayRangeObservation for r in records]])
    @test fit.estimate[7] == 0.0                       # the bias's a priori, uncorrected
    @test fit.covariance[7, :] == zeros(7) && fit.sigma[7] == 0.0
    @test all(abs.(fit.estimate[1:6] - _ED_TRUTH) .<= 3 .* fit.sigma[1:6])
end

@testset "editing — exclusion is decided on each iteration's trajectory" begin
    # The mask is set halfway between one record's elevation on the a priori trajectory and on the
    # truth, so the a priori and the estimate must disagree about that record; the fit's exclusions
    # are the estimate's. The record is the one whose elevation the a priori error moves most among
    # those low enough to leave the fit enough data.
    err = 3 .* _ED_ERR
    elevations(x) = begin
        sc = _ed_sc(x); g = _ed_station(-90.0)
        p = ODProblem(spacecraft = sc, propagator = _ed_prop(), measurements = _ed_tracking(g, sc), solve_for = [Vary(state, sc)])
        td = TrajectoryData(TrajectoryLayout(p; varied = false), _ED_CLEAN[end].epoch)
        [elevation(g, state(td, sc, r.epoch)[1:3], r.epoch) for r in _ED_CLEAN]
    end
    e_apriori, e_truth = elevations(_ED_TRUTH .+ err), elevations(_ED_TRUTH)
    low = [k for k in eachindex(_ED_CLEAN) if 3 < e_truth[k] < 10]
    k = low[argmax(abs.(e_truth[low] - e_apriori[low]))]
    mask = (e_truth[k] + e_apriori[k]) / 2

    problem = _ed_problem(err = err, mask = mask)
    fit = solve!(problem, _ED_CLEAN; method = Batch(editing = SigmaEdit()))
    sc = only(problem.spacecraft)
    td = TrajectoryData(TrajectoryLayout(problem; varied = false), _ED_CLEAN[end].epoch)
    visible = [is_visible(_ed_station(mask), state(td, sc, r.epoch)[1:3], r.epoch) for r in _ED_CLEAN]
    @test (fit.reason .=== :elevation) == .!visible
    @test (fit.reason[k] === :elevation) == (e_truth[k] < mask)
    @test (e_apriori[k] < mask) != (e_truth[k] < mask)
end

@testset "editing — EKF counts edits and exclusions apart" begin
    fit = solve!(_ed_problem(mask = 10.0), _ED_RECORDS; method = EKF(editing = 3.0))
    @test fit.history[1].edited == count(==(:sigma), fit.reason)
    @test fit.history[1].excluded == count(==(:elevation), fit.reason)
    @test fit.history[1].excluded > 0
end

@testset "editing — EKF refuses an editing level that is not a positive number" begin
    for bad in (-1.0, 0.0, NaN)
        err = try; solve!(_ed_problem(), _ED_CLEAN; method = EKF(editing = bad)); nothing; catch e; e; end
        @test err isa ArgumentError && occursin("must be greater than 0 innovation sigmas", err.msg)
    end
end

@testset "editing — freezing after iteration 1 keeps the initial level's edits" begin
    first_iteration = _ed_poor(; editing = SigmaEdit(), iterations = 1)
    frozen = _ed_poor(; editing = SigmaEdit(freeze_after = 1))
    @test frozen.used == first_iteration.used
    @test all(frozen.reason[.!frozen.used] .=== :initial)
    @test all(h.edited == frozen.history[1].edited for h in frozen.history)
end

@testset "editing — a frozen set keeps the inner loop's edits too" begin
    at_two = _ed_fit(; editing = SigmaEdit(inner_loop = true), iterations = 2)
    frozen = _ed_fit(; editing = SigmaEdit(inner_loop = true, freeze_after = 2))
    @test frozen.used == at_two.used
    @test any(frozen.reason .=== :inner) == any(at_two.reason .=== :inner)
    @test all(h.edited == frozen.history[2].edited for h in frozen.history[3:end])
    @test all(h.inner === nothing for h in frozen.history[3:end])           # no inner loop once frozen
end

@testset "editing — the inner loop edits on the predicted RMS whatever predicted says" begin
    # Iteration 1 edits on the initial level, the same either way, so the inner loop that follows
    # starts from the same records; it must drop the same ones.
    a = _ed_fit(; editing = SigmaEdit(inner_loop = true, predicted = true), iterations = 1)
    b = _ed_fit(; editing = SigmaEdit(inner_loop = true, predicted = false), iterations = 1)
    @test a.history[1].inner.edited > 0
    @test a.used == b.used && a.reason == b.reason
end

@testset "editing — a negative additive constant tightens the level" begin
    fit = _ed_fit(; editing = SigmaEdit(multiplier = 3.5, additive = -0.5))
    @test fit.used == (_ed_z(fit, _ED_RECORDS) .<= 3.5 * fit.history[end - 1].predicted - 0.5)
    loose = _ed_fit(; editing = SigmaEdit(multiplier = 3.5))
    @test count(!, fit.used) >= count(!, loose.used)
end
