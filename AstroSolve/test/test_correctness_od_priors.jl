# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# How a prior is stated and what it does, through `solve!`: the forms of `Vary` that state the same
# prior, a prior too wide to matter, a variable held fixed, a variable no record can see, and what
# more data does to the covariance. Batch and the sequential filter read the prior from the same
# declarations, so each property is checked on both where it applies.
#
# The claims are identities rather than tolerances where they can be. A standard deviation, a
# vector of them and the diagonal covariance they make state the same prior, so the fits agree to
# round-off. A variable no record depends on has no information but its prior, so it comes back
# with its a priori value and sigma.

using AstroSolve
using AstroSolve: solve!, simulate
using AstroModels
using AstroProp
using AstroStates
using AstroEpochs
using AstroFrames
using AstroUniverse
using EpicycleBase
using LinearAlgebra
using Test

const _PR_T0  = Time("2020-03-01T00:00:00.000", TT(), ISOT())
const _PR_LEO = [6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]
const _PR_ERR = [0.5, -0.5, 0.3, 5e-4, -5e-4, 3e-4]
const _PR_SIGMA = [1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3]          # a kilometre and a metre per second

_pr_station(name, lat, lon) = GroundStation(name = name, body = earth, latitude = lat, longitude = lon,
                                            altitude = 1.0, min_elevation = 5.0)
_pr_stations() = [_pr_station("DSS-14", 35.4267, -116.89), _pr_station("DSS-63", 40.431, -4.248),
                  _pr_station("DSS-43", -35.402, 148.981)]
_pr_prop() = OrbitPropagator(ForceModel(HarmonicGravity(earth; degree = 4, order = 0, model = Zonal())),
                             IntegratorConfig(Vern9(); dt = 60.0, reltol = 1e-12, abstol = 1e-12))
_pr_sc(x) = Spacecraft(state = CartesianState(copy(x)), time = _PR_T0, mass = 1000.0, name = "LEO",
                       coord_sys = CoordinateSystem(earth, ICRF()))
_pr_tracking(stations, sc) = AbstractMeasurement[
    [TwoWayRange(SignalPath(g, sc, g); noise = MeasurementNoise(1e-3)) for g in stations]...,
    [TwoWayDoppler(SignalPath(g, sc, g); noise = MeasurementNoise(1e-6)) for g in stations]...]

"""Exact range and Doppler of the truth over an hour and a half, a record a minute."""
function _pr_records(stations)
    truth = _pr_sc(_PR_LEO)
    problem = ODProblem(propagators = [truth => _pr_prop()], measurements = _pr_tracking(stations, truth))
    return simulate(problem; span = (_PR_T0 + 60 / 86400, _PR_T0 + 5400 / 86400), dt = 60.0, noise = false)
end

"""A problem from the perturbed guess, with the state's prior as given and any further variables."""
function _pr_problem(stations; prior = (sigma = _PR_SIGMA,), more = (sc, tracking) -> [])
    sc = _pr_sc(_PR_LEO .+ _PR_ERR)
    tracking = _pr_tracking(stations, sc)
    solve_for = Any[Vary(state, sc; prior...), more(sc, tracking)...]
    return ODProblem(propagators = [sc => _pr_prop()], measurements = tracking, solve_for = solve_for), sc, tracking
end

_pr_batch() = Batch(abs_tol = 1e-9, rel_tol = 1e-9, print_status = false)

@testset "priors — a standard deviation, a vector of them and their covariance are the same prior" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    σ = 0.7
    forms = [(sigma = σ,), (sigma = fill(σ, 6),), (covariance = Diagonal(fill(σ^2, 6)),), (covariance = σ^2 * Matrix(I, 6, 6),)]
    for method in (_pr_batch(), EKF())
        fits = [solve!(first(_pr_problem(stations; prior = p)), records; method = method) for p in forms]
        for f in fits[2:end]
            @test f.estimate ≈ fits[1].estimate atol = 1e-12
            @test f.covariance ≈ fits[1].covariance atol = 1e-15
        end
    end
end

@testset "priors — a prior too wide to carry information is Batch's fit with none" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    none = solve!(first(_pr_problem(stations; prior = (;))), records; method = _pr_batch())
    wide = solve!(first(_pr_problem(stations; prior = (sigma = 1e8,))), records; method = _pr_batch())
    @test wide.estimate ≈ none.estimate rtol = 1e-12
    @test wide.sigma ≈ none.sigma rtol = 1e-6
end

@testset "priors — a Fixed variable is held and takes no column" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    held(sc, tracking) = [Vary(bias, tracking[1]; sigma = 1e-3, role = Fixed())]
    for method in (_pr_batch(), EKF())
        problem, sc, tracking = _pr_problem(stations; more = held)
        fit = solve!(problem, records; method = method)
        @test length(fit.estimate) == 6
        @test !any(occursin("bias", l) for l in fit.labels)
        @test tracking[1].bias == 0.0

        plain = solve!(first(_pr_problem(stations)), records; method = method)
        @test fit.estimate ≈ plain.estimate atol = 1e-12
    end
end

# A range bias on a station whose records are all left out: no record is made by its measurement,
# so the measurement and the bias on it are left out of the fit, named in its notes, and the bias
# keeps its value. A set built from a year's file and fitted over a month has such links.
@testset "priors — a measurement no record is made by is left out, with its solve-fors" begin
    stations = _pr_stations()
    records = filter(r -> !(r isa TwoWayRangeObservation && r.participants[1] == "DSS-63"), _pr_records(stations))
    @test any(r -> r.participants[1] == "DSS-63", records)          # its Doppler is still fitted
    unseen(sc, tracking) = [Vary(bias, tracking[2]; sigma = 2e-3)]   # DSS-63's range
    for method in (_pr_batch(), EKF())
        problem, _, tracking = _pr_problem(stations; more = unseen)
        @test tracking[2].path.names[1] == "DSS-63"
        fit = solve!(problem, records; method = method)
        @test length(fit.labels) == 6 && !any(l -> occursin("bias", l), fit.labels)
        @test tracking[2].bias == 0.0
        @test any(n -> occursin("no records in the fit", n) && occursin("DSS-63", n) && occursin("1 solve-fors", n), fit.notes)
    end
end

@testset "priors — more data tightens the covariance" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    t_half = _PR_T0 + 2700 / 86400
    early = filter(r -> AstroSolve._od_order(r.epoch) < AstroSolve._od_order(t_half), records)
    part  = solve!(first(_pr_problem(stations)), early; method = _pr_batch())
    whole = solve!(first(_pr_problem(stations)), records; method = _pr_batch())
    # The covariance difference is positive semidefinite to the round-off of its smallest terms,
    # which are 13 orders of magnitude below its largest.
    @test all(whole.sigma .< part.sigma)
    gain = eigvals(Symmetric(part.covariance - whole.covariance))
    @test minimum(gain) > -1e-9 * maximum(gain)
end

@testset "priors — printing progress does not change the answer" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    for (quiet, loud) in ((_pr_batch(), Batch(abs_tol = 1e-9, rel_tol = 1e-9, print_status = true)),
                          (EKF(print_status = false), EKF(print_status = true)))
        a = solve!(first(_pr_problem(stations)), records; method = quiet)
        printed = mktemp() do path, io
            b = redirect_stdout(io) do
                solve!(first(_pr_problem(stations)), records; method = loud)
            end
            close(io)
            (b, read(path, String))
        end
        b, text = printed
        @test !isempty(text)
        @test b.estimate == a.estimate
        @test b.covariance == a.covariance
    end
end
