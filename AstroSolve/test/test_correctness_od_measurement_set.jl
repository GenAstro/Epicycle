# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The measurements a fit uses, built from its records: `measurements` makes one model for each kind
# and link the records hold, the weights are set on the set afterwards, and records no model covers
# are left out loudly. The truth is a fit of the same data with models built by hand: the set's fit
# must equal it. Uses the setup of test_correctness_od_priors.jl, included before it.

using AstroSolve: MeasurementSet

# Noisy range and Doppler from three stations over an hour and a half.
function _ms_records(stations)
    truth = _pr_sc(_PR_LEO)
    return simulate(ODProblem(propagators = [truth => _pr_prop()], measurements = _pr_tracking(stations, truth));
                    span = (_PR_T0 + 60 / 86400, _PR_T0 + 5400 / 86400), dt = 60.0, seed = 1)
end

@testset "measurements — one model per kind and link the records hold" begin
    stations = _pr_stations()
    records = _ms_records(stations)
    sc = _pr_sc(_PR_LEO .+ _PR_ERR)
    tracking = measurements(records, sc, stations)
    @test tracking isa MeasurementSet && length(tracking) == 6
    @test sum(tracking.counts) == length(records)
    @test Set(typeof.(tracking.models)) == Set([TwoWayRange{typeof(tracking[1].path)}, TwoWayDoppler{typeof(tracking[4].path)}]) ||
          Set(nameof.(typeof.(tracking.models))) == Set([:TwoWayRange, :TwoWayDoppler])
    @test all(m -> m.path.participants[2] === sc && m.path.participants[1] === m.path.participants[3], tracking)
    @test all(==(0.0), tracking.sigma)
    @test occursin("no sigma set", sprint(show, MIME"text/plain"(), tracking))
    @test !any(is_three_way, tracking)

    # Selecting: by kind, by any participant, by both; a selection that finds nothing says so.
    @test length(tracking[TwoWayRange]) == 3
    @test length(tracking["DSS-14"]) == 2 && length(tracking[TwoWayDoppler, "DSS-14"]) == 1
    @test length(tracking["LEO"]) == 6
    @test_throws ArgumentError tracking[TwoWayRange, "DSS-99"]

    # Setting: across a selection, the narrower line after the broader one winning.
    tracking[TwoWayRange].sigma = 1e-3
    tracking[TwoWayDoppler].sigma = 1e-6
    tracking[TwoWayRange, "DSS-63"].sigma = 2e-3
    @test sort(tracking[TwoWayRange].sigma) ≈ [1e-3, 1e-3, 2e-3]
    @test only(tracking[TwoWayRange, "DSS-63"].sigma) ≈ 2e-3
    text = sprint(show, MIME"text/plain"(), tracking)
    @test sprint(println, tracking) == text * "\n"                     # println in a script prints it in full
    @test sprint(show, [tracking]) == "MeasurementSet[MeasurementSet(6 models)]"   # short inside another value
    @test occursin("TwoWayRange", text) && occursin("1 m on 2", text) && occursin("2 m on 1", text)
end

@testset "measurements — a fit with the set is the fit with the same models built by hand" begin
    stations = _pr_stations()
    records = _ms_records(stations)
    problem, sc, tracking = _pr_problem(stations)
    by_hand = solve!(problem, records; method = Batch(print_status = false))

    sc2 = _pr_sc(_PR_LEO .+ _PR_ERR)
    set = measurements(records, sc2, stations)
    set[TwoWayRange].sigma = 1e-3
    set[TwoWayDoppler].sigma = 1e-6
    problem2 = ODProblem(propagators = [sc2 => _pr_prop()], measurements = set,
                         solve_for = [Vary(state, sc2; sigma = _PR_SIGMA)])
    from_set = solve!(problem2; method = Batch(print_status = false))
    @test from_set.estimate ≈ by_hand.estimate rtol = 1e-12
    @test from_set.covariance ≈ by_hand.covariance rtol = 1e-10
end

@testset "measurements — one bias per link from Vary over a set, laid flat in solve_for" begin
    stations = _pr_stations()
    records = _ms_records(stations)
    sc = _pr_sc(_PR_LEO .+ _PR_ERR)
    set = measurements(records, sc, stations)
    set[TwoWayRange].sigma = 1e-3
    set[TwoWayDoppler].sigma = 1e-6
    biases = Vary(bias, set[TwoWayRange]; sigma = 0.01)
    @test biases isa Vector && length(biases) == 3
    problem = ODProblem(propagators = [sc => _pr_prop()], measurements = set,
                        solve_for = [Vary(state, sc; sigma = _PR_SIGMA), biases])
    @test length(problem.solve_for) == 4
    fit = solve!(problem; method = Batch(print_status = false))
    @test count(l -> occursin("measurement bias", l), fit.labels) == 3
    @test all(u -> u == "km", fit.units[7:9])
end

@testset "measurements — records no model covers are left out, loudly" begin
    stations = _pr_stations()
    records = _ms_records(stations)
    sc = _pr_sc(_PR_LEO .+ _PR_ERR)
    dss63 = count(r -> "DSS-63" in AstroSolve.participants(r), records)
    set = @test_logs (:warn, r"left out .*from 1 station not given: DSS-63") measurements(
        records, sc, stations[[1, 3]])
    @test length(set) == 4 && sum(set.counts) == length(records) - dss63
    @test sum(u.count for u in set.uncovered) == dss63
    @test occursin("not covered: ", sprint(show, MIME"text/plain"(), set))

    # The fit leaves them out and says so first in its summary and its report; the set has warned already.
    set[TwoWayRange].sigma = 1e-3
    set[TwoWayDoppler].sigma = 1e-6
    problem = ODProblem(propagators = [sc => _pr_prop()], measurements = set, solve_for = [Vary(state, sc; sigma = _PR_SIGMA)])
    path = tempname() * ".report"
    fit = @test_logs min_level = Base.CoreLogging.Warn solve!(problem; method = Batch(print_status = false, report = path))   # the set said so already
    @test length(fit.records) == length(records) - dss63
    @test any(n -> occursin("DSS-63", n) && occursin("left out", n), fit.notes)
    @test occursin("left out", split(sprint(show, fit), "\n\n")[1])                  # in the summary's opening lines
    report = read(path, String)
    @test findfirst("WARNINGS", report)[1] < findfirst("SETUP", report)[1]
end

@testset "measurements — a model with no sigma stops the solve, naming its link" begin
    stations = _pr_stations()
    records = _ms_records(stations)
    sc = _pr_sc(_PR_LEO .+ _PR_ERR)
    set = measurements(records, sc, stations)
    set[TwoWayRange].sigma = 1e-3                        # Doppler left without
    problem = ODProblem(propagators = [sc => _pr_prop()], measurements = set, solve_for = [Vary(state, sc; sigma = _PR_SIGMA)])
    err = try solve!(problem; method = Batch(print_status = false)); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin(r"TwoWayDoppler DSS-\d+ ↔ LEO has no sigma", sprint(showerror, err))
    @test occursin("tracking[TwoWayDoppler].sigma", sprint(showerror, err))
end

# The records as a file names them: the spacecraft by its number, not by the fit's name for it.
_ms_as_filed(records, id) = [AstroSolve._od_with(r, :participants, [n == "LEO" ? id : n for n in AstroSolve.participants(r)]) for r in records]

@testset "measurements — the one spacecraft paired with the one its records name" begin
    stations = _pr_stations()
    named = _ms_records(stations)
    records = _ms_as_filed(named, "39452")
    sc = _pr_sc(_PR_LEO .+ _PR_ERR)
    @test isempty(sc.tracking_ids)
    set = measurements(records, sc, stations)
    @test sc.tracking_ids == ["39452"] && length(set) == 6 && isempty(set.uncovered)
    @test occursin("LEO is 39452 in the records", sprint(println, set))
    @test all(m -> m.path.participants[2] === sc, set)

    # The fit is the fit of the same records named as the fit names the spacecraft, and its tables
    # name the spacecraft as the fit does.
    set[TwoWayRange].sigma = 1e-3
    set[TwoWayDoppler].sigma = 1e-6
    fit = solve!(ODProblem(propagators = [sc => _pr_prop()], measurements = set, solve_for = [Vary(state, sc; sigma = _PR_SIGMA)]),
                 method = Batch(print_status = false))
    by_name, _, _ = _pr_problem(stations)
    @test fit.estimate ≈ solve!(by_name, named; method = Batch(print_status = false)).estimate rtol = 1e-12
    @test occursin("LEO", AstroSolve._od_residual_row(fit, 1).link) && !occursin("39452", AstroSolve._od_residual_row(fit, 1).link)

    # A problem built by hand pairs them when it is solved.
    problem, sc2, _ = _pr_problem(stations)
    fit2 = solve!(problem, records; method = Batch(print_status = false))
    @test sc2.tracking_ids == ["39452"] && length(fit2.records) == length(records)
end

@testset "measurements — records of several spacecraft need the tracking IDs" begin
    stations = _pr_stations()
    records = _ms_records(stations)
    half = length(records) ÷ 2
    mixed = [_ms_as_filed(records[1:half], "1001"); _ms_as_filed(records[half+1:end], "1002")]
    sc = _pr_sc(_PR_LEO .+ _PR_ERR)
    err = try measurements(mixed, sc, stations); nothing catch e; e end
    @test err isa ArgumentError
    text = sprint(showerror, err)
    @test occursin("the records name 2 spacecraft", text) && occursin("LEO has no tracking IDs", text) &&
          occursin("tracking_ids = ", text)
    @test isempty(sc.tracking_ids)

    sc.tracking_ids = 1001                                     # a number as the file gives it
    @test sc.tracking_ids == ["1001"]
    set = @test_logs (:warn, r"from 1 spacecraft not given: 1002") measurements(mixed, sc, stations)
    @test sum(set.counts) == half
end

# The records as files with their own numbering name them: stations by number, the spacecraft by
# whichever identifier each file gives it.
_ms_numbered(records, ids) = [AstroSolve._od_with(r, :participants, [get(ids, n, n) for n in AstroSolve.participants(r)]) for r in records]

@testset "measurements — stations and a spacecraft found by any of their tracking IDs" begin
    named = _ms_records(_pr_stations())
    half = length(named) ÷ 2
    # Two files: one numbers the stations and the spacecraft, the other names the spacecraft another way.
    records = [_ms_numbered(named[1:half], Dict("DSS-14" => "14", "DSS-63" => "63", "DSS-43" => "43", "LEO" => "1234"));
               _ms_numbered(named[half+1:end], Dict("LEO" => "2026-012A"))]
    stations = [GroundStation(name = s.name, tracking_ids = parse(Int, s.name[5:end]), body = earth,
                              latitude = s.latitude, longitude = s.longitude, altitude = s.altitude, min_elevation = 5.0)
                for s in _pr_stations()]
    sc = _pr_sc(_PR_LEO .+ _PR_ERR)
    sc.tracking_ids = [1234, "2026-012A"]
    set = measurements(records, sc, stations)
    @test length(set) == 6 && sum(set.counts) == length(records) && isempty(set.uncovered)
    @test occursin("LEO is 1234 and 2026-012A in the records", sprint(println, set))
    @test length(set[TwoWayRange, "DSS-14"]) == 1                     # selected by name, as the set prints it
    @test length(set[TwoWayRange, ["14", "1234", "14"]]) == 1           # a strand, by the tracking IDs

    # An identifier two participants claim would send a record to either: an error naming both.
    clash = [stations[1]; GroundStation(name = "SG1", tracking_ids = 14, body = earth, latitude = 78.2, longitude = 15.4, altitude = 0.5)]
    err = try measurements(records, sc, clash); nothing catch e; e end
    @test err isa ArgumentError && occursin("\"14\" is both DSS-14's and SG1's", sprint(showerror, err))

    # A station number no station has is left out, saying so.
    set2 = @test_logs (:warn, r"from 2 stations not given: DSS-63 \(4\), 63 \(3\)") match_mode = :any measurements(records, sc, stations[[1, 3]])
    @test !isempty(set2.uncovered)
end

@testset "measurements — the set holds its records; solve!(problem) fits them, over a span if given" begin
    stations = _pr_stations()
    records = _ms_records(stations)
    sc = _pr_sc(_PR_LEO .+ _PR_ERR)
    set = measurements(reverse(records), sc, stations)              # in any order, kept in time order
    @test length(set.records) == length(records)
    @test issorted([AstroSolve._od_order(AstroSolve._epoch(r)) for r in set.records])

    # A selection or a filter holds only its own models' records.
    @test all(r -> r isa TwoWayRangeObservation, set[TwoWayRange].records)
    @test length(set[TwoWayRange].records) + length(set[TwoWayDoppler].records) == length(records)
    @test all(r -> "DSS-14" in AstroSolve.participants(r), set["DSS-14"].records)

    set[TwoWayRange].sigma = 1e-3
    set[TwoWayDoppler].sigma = 1e-6
    problem = ODProblem(propagators = [sc => _pr_prop()], measurements = set, solve_for = [Vary(state, sc; sigma = _PR_SIGMA)])
    fit = solve!(problem; method = Batch(print_status = false))
    @test length(fit.records) == length(records)

    # A span fits the records inside it and counts the rest on a line of their own, not as edits.
    sc3 = _pr_sc(_PR_LEO .+ _PR_ERR)
    set3 = measurements(records, sc3, stations)
    set3[TwoWayRange].sigma = 1e-3
    set3[TwoWayDoppler].sigma = 1e-6
    problem3 = ODProblem(propagators = [sc3 => _pr_prop()], measurements = set3, solve_for = [Vary(state, sc3; sigma = _PR_SIGMA)])
    span = (_PR_T0, _PR_T0 + 3600 / 86400)
    inside = count(r -> AstroSolve._od_order(AstroSolve._epoch(r)) <= AstroSolve._od_order(span[2]), records)
    fit3 = solve!(problem3; method = Batch(print_status = false), span)
    @test length(fit3.records) == inside < length(records)
    @test any(n -> occursin("outside the span", n), fit3.notes)

    # Records given to a problem whose set holds its own, and none to a problem built by hand, are errors.
    err = try solve!(problem, records; method = Batch(print_status = false)); nothing catch e; e end
    @test err isa ArgumentError && occursin("holds its records", sprint(showerror, err))
    by_hand, _, _ = _pr_problem(stations)
    err = try solve!(by_hand; method = Batch(print_status = false)); nothing catch e; e end
    @test err isa ArgumentError && occursin("has no records", sprint(showerror, err))
end

@testset "measurements — a participant selects by its name or as itself; types list alphabetically" begin
    stations = _pr_stations()
    records = _ms_records(stations)
    sc = _pr_sc(_PR_LEO .+ _PR_ERR)
    set = measurements(records, sc, stations)
    @test set[TwoWayDoppler, stations[1]].models == set[TwoWayDoppler, "DSS-14"].models
    @test set[sc].models == set["LEO"].models && length(set[stations[2], sc]) == 2
    # A strand is the whole path in order; several strands select any of them.
    @test set[TwoWayDoppler, [stations[1], sc, stations[1]]].models == set[TwoWayDoppler, "DSS-14"].models
    @test length(set[["DSS-14", "LEO", "DSS-14"], ["DSS-43", "LEO", "DSS-43"]]) == 4
    @test length(set[TwoWayRange, "DSS-14", ["DSS-14", "LEO", "DSS-14"], ["DSS-43", "LEO", "DSS-43"]]) == 1
    @test_throws ArgumentError set[TwoWayRange, ["DSS-14", "LEO", "DSS-63"]]   # no such path
    @test_throws ArgumentError set[TwoWayRange, ["DSS-14", "LEO"]]             # part of a path
    @test_throws ArgumentError set[TwoWayRange, ["DSS-14"]]                    # not a path
    other = GroundStation(name = "DSS-14", body = earth, latitude = 0.0, longitude = 0.0, altitude = 0.0)
    err = try set[TwoWayRange, other]; nothing catch e; e end                # the same name, another station
    @test err isa ArgumentError && occursin("no TwoWayRange model with DSS-14", sprint(showerror, err))
    @test AstroSolve._od_type_order([:DSNDoppler, :DeltaDOR, :DSNSequentialRange, :DSNDoppler]) ==
          [:DeltaDOR, :DSNDoppler, :DSNSequentialRange]
end

@testset "measurements to simulate — kinds at each station, paths, joined; simulated, written, read back and fitted" begin
    stations = _pr_stations()
    truth = _pr_sc(_PR_LEO)
    simulated = measurements([TwoWayRange, TwoWayDoppler], truth, stations)
    @test length(simulated) == 6 && isempty(simulated.records)
    @test all(m -> m.path.participants[2] === truth && m.path.participants[1] === m.path.participants[3], simulated)
    @test occursin("6 models, to simulate", sprint(println, simulated)) && !occursin("records", sprint(println, simulated))
    three_way = measurements(TwoWayDoppler, [stations[1], truth, stations[2]])
    @test length(three_way) == 1 && is_three_way(three_way[1])
    @test length([simulated; three_way]) == 7 && [simulated; three_way] isa MeasurementSet
    @test length(measurements(TwoWayRange, [[stations[1], truth, stations[1]], [stations[2], truth, stations[2]]])) == 2

    simulated[TwoWayRange].sigma = 1e-3
    simulated[TwoWayDoppler].sigma = 1e-6
    simulated[TwoWayDoppler].count_time = 10.0
    span = (_PR_T0 + 60 / 86400, _PR_T0 + 5400 / 86400)
    records = simulate(simulated, _pr_prop(); span, dt = 60.0, seed = 1)
    @test !isempty(records) && all(r -> r.count_time == 10.0, filter(r -> r isa TwoWayDopplerObservation, records))
    @test_throws ArgumentError simulate(simulated, _pr_prop(); span)                    # no dt
    @test_throws ArgumentError simulate(simulated, _pr_prop(); span, dt = 60.0, at = [span[1]])

    # Written as a TDM with its header and segments made from the records, and read back.
    tdm = write_records(TDMFile(tempname() * ".tdm"), records)
    back = read_records(tdm)
    @test length(back) == length(records) && Set(r.participants for r in back) == Set(r.participants for r in records)
    @test sort([r.value for r in back]) ≈ sort([r.value for r in records]) rtol = 1e-14

    # The a priori is a copy of the truth with its state changed; the truth is left as it was.
    sat = Spacecraft(truth; state = CartesianState(_PR_LEO .+ _PR_ERR))
    @test sat !== truth && to_posvel(truth) == _PR_LEO && to_posvel(sat) ≈ _PR_LEO .+ _PR_ERR && sat.name == truth.name
    tracking = measurements(tdm, sat, stations)
    tracking[TwoWayRange].sigma = 1e-3
    tracking[TwoWayDoppler].sigma = 1e-6
    fit = solve!(ODProblem(spacecraft = sat, propagator = _pr_prop(), measurements = tracking, solve_for = [Vary(state, sat; sigma = _PR_SIGMA)]);
                 method = Batch(print_status = false))
    @test fit.converged
    @test maximum(abs.((to_posvel(sat) - _PR_LEO) ./ fit.sigma[1:6])) < 4               # within the formal sigma
end
