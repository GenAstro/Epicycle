# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# What a fit prints when a solve returns, and what it keeps to print it. The summary's numbers are
# the fit's own, so each check reads them back from the fit: the records of each type used and left
# out, why they were left out, the a priori the solve began from, and the units each type's
# residuals are shown in. Uses the setup of test_correctness_od_priors.jl, included before it.

using AstroSolve: _od_display_unit, _participants, TrajectoryData, TrajectoryLayout
using Printf: @sprintf

@testset "summary — readable units" begin
    @test _od_display_unit(0.025, "Hz") == (1e3, "mHz")
    @test _od_display_unit(0.05, "km") == (1e3, "m")
    @test _od_display_unit(1e-6, "km/s") == (1e6, "mm/s")
    @test _od_display_unit(2.0, "km") == (1.0, "km")              # kilometres stay kilometres
    @test _od_display_unit(0.5, "ns") == (1.0, "ns")
    @test _od_display_unit(0.04, "ns")[1] ≈ 1e3 && _od_display_unit(0.04, "ns")[2] == "ps"
    @test _od_display_unit(3.0, "furlong") == (1.0, "furlong")    # no SI form: shown as it is
    @test _od_display_unit(0.0, "Hz") == (1.0, "Hz")
end

@testset "summary — a mean to one decimal more than its RMS" begin
    @test AstroSolve._od_mean(-1.0404e-4, 1.052) == "-0.0001"
    @test AstroSolve._od_mean(0.06678, 0.8771) == "+0.06678"
    @test AstroSolve._od_mean(-0.1281, 2.8) == "-0.13"
    @test AstroSolve._od_mean(NaN, 1.0) == "—"
    @test AstroSolve._od_mean(3.0e-5, 2.0e-4) == AstroSolve._od_signed(3.0e-5)       # an RMS in exponent form
end

@testset "summary — reasons in words" begin
    @test reason_text(:sigma) == "sigma edit"
    @test reason_text(:elevation) == "below the elevation mask"
    @test reason_text(:out_of_view) == "out of view"               # a model's own reason, with no method
end

@testset "summary — Batch keeps what it prints" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    problem, sc, tracking = _pr_problem(stations)
    fit = solve!(problem, records; method = _pr_batch())
    @test fit.apriori == _PR_LEO .+ _PR_ERR
    @test fit.apriori_sigma ≈ _PR_SIGMA
    @test fit.epoch == _PR_T0
    @test fit.records == records
    @test length(fit.models) == length(records)
    @test all(observation_type(m) == typeof(r) for (m, r) in zip(fit.models, records))
    @test fit.record_sigma == [r isa TwoWayRangeObservation ? 1e-3 : 1e-6 for r in records]

    text = sprint(show, fit)
    @test startswith(text, "Batch fit: converged in $(fit.iterations) iterations")
    @test occursin("$(length(records)) records, $(count(fit.used)) used", text)
    n_range = count(r -> r isa TwoWayRangeObservation, records)
    @test occursin(Regex("TwoWayRange\\s+$n_range\\s+0\\s.*\\s1 m\\n"), text)
    @test occursin(r"TwoWayDoppler\s.*\s1 mm/s\n", text)
    @test occursin("estimate at 2020-03-01T00:00:00.000 TT", text)
    @test occursin(r"LEO x\s+km\s+6878\.637\s+1\s+6878\.137", text)
    @test occursin(r"LEO vx\s+km/s\s", text)
    @test fit.units == ["km", "km", "km", "km/s", "km/s", "km/s"]
    @test !occursin("left out:", text)                             # nothing was
end

@testset "summary — the records left out, by reason" begin
    stations = _pr_stations()
    truth = _pr_sc(_PR_LEO)
    # Noisy data and an edit at 1.5 times the RMS, so a few records go each iteration.
    records = simulate(ODProblem(propagators = [truth => _pr_prop()], measurements = _pr_tracking(stations, truth));
                       span = (_PR_T0 + 60 / 86400, _PR_T0 + 5400 / 86400), dt = 60.0, seed = 1)
    problem, sc, tracking = _pr_problem(stations)
    fit = solve!(problem, records; method = Batch(iterations = 5, editing = SigmaEdit(multiplier = 1.5)))
    left = count(!, fit.used)
    @test left > 0
    text = sprint(show, fit)
    @test occursin("left out: $left sigma edit", text)
    by_type = [count(k -> !fit.used[k] && records[k] isa T, eachindex(records)) for T in (TwoWayRangeObservation, TwoWayDopplerObservation)]
    @test occursin(Regex("TwoWayRange\\s+\\d+\\s+$(by_type[1])\\s"), text)
    @test occursin(Regex("TwoWayDoppler\\s+\\d+\\s+$(by_type[2])\\s"), text)
end

@testset "summary — a filtered estimate is shown without the a priori, a smoothed one with it" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    problem, sc, tracking = _pr_problem(stations)
    filtered = solve!(problem, records; method = EKF())
    text = sprint(show, filtered)
    @test startswith(text, "EKF fit: filtered,")
    @test !occursin("a priori", text)
    @test filtered.apriori == _PR_LEO .+ _PR_ERR && filtered.apriori_sigma ≈ _PR_SIGMA

    problem, sc, tracking = _pr_problem(stations)
    smoothed = solve!(problem, records; method = EKF(smoother = RTS()))
    text = sprint(show, smoothed)
    @test startswith(text, "EKF fit: filtered and smoothed,")
    @test occursin("a priori", text)
    @test occursin("estimate at 2020-03-01T00:00:00.000 TT", text)
end

@testset "status — a block as each Batch iteration finishes" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    problem, sc, tracking = _pr_problem(stations)
    path, io = mktemp()
    fit = redirect_stdout(io) do
        solve!(problem, records; method = Batch(abs_tol = 1e-9, rel_tol = 1e-9))     # print_status is on by default
    end
    close(io)
    text = read(path, String)
    @test count("weighted RMS", text) >= fit.iterations                              # the summary is not printed by solve!
    @test occursin(Regex("^iteration $(fit.iterations)   \\d+ s   weighted RMS", "m"), text)
    n_range = count(r -> r isa TwoWayRangeObservation, records)
    @test occursin(Regex("^  TwoWayRange\\s+$n_range used   RMS ", "m"), text)
    @test !occursin("left out", text)
end

@testset "report — written as the fit runs, every record each iteration" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    path = tempname() * ".report"
    problem, sc, tracking = _pr_problem(stations)
    fit = solve!(problem, records; method = Batch(abs_tol = 1e-9, rel_tol = 1e-9, print_status = false, report = path))
    text = read(path, String)
    @test startswith(text, "Epicycle orbit determination report")
    @test count("ITERATION ", text) == fit.iterations
    # One line per record per iteration, each naming its link.
    @test count(" DSS-14 → LEO → DSS-14 ", text) >= fit.iterations * count(r -> _participants(r)[1] == "DSS-14", records)
    # Each iteration's summaries, and the final residuals with them by day as well.
    @test count("\nresiduals by type\n", text) == fit.iterations + 1
    for t in ("TwoWayRange", "TwoWayDoppler")
        @test count("\n$t residuals by link\n", text) == fit.iterations + 1
        @test count("\n$t residuals by day\n", text) == 1
    end
    @test occursin("FINAL ESTIMATE", text) && occursin("FINAL RESIDUALS", text) &&
          occursin("\ncovariance\n", text) && occursin("\ncorrelation\n", text)
    final = text[findfirst("FINAL RESIDUALS", text)[1]:end]
    @test occursin(sprint(show, MIME"text/plain"(), fit_residuals(fit; by = :type)), final)    # the fit_residuals table itself
    @test occursin(@sprintf("%.15g", fit.estimate[1]), text)

    problem, sc, tracking = _pr_problem(stations)
    filtered = solve!(problem, records; method = EKF(smoother = RTS(), print_status = false, report = path))
    text = read(path, String)
    @test count("PASS 1: MEASUREMENT RESIDUALS", text) == 1
    header = text[findfirst("PASS 1: MEASUREMENT RESIDUALS", text)[1]:end]
    header = header[findfirst(" record ", header)[1]:end]
    @test all(occursin(c, first(split(header, '\n'))) for c in ("prefit", "innovation σ", "postfit", "smoothed", "elevation °"))
    @test occursin("summaries of the smoothed residuals", text)
    @test occursin("EKF fit: filtered and smoothed", text)

    @test_throws ArgumentError solve!(_pr_problem(stations)[1], records;
                                      method = Batch(print_status = false, report = joinpath(tempname(), "no", "x.report")))
end

@testset "report — each link's passes, and the gaps no link covers" begin
    stations = _pr_stations()
    # The first fifteen minutes and the last fifteen of the hour and a half: a gap of an hour.
    t(r) = (AstroSolve._od_order(AstroSolve._epoch(r)) - AstroSolve._od_order(_PR_T0)) * 1440
    records = filter(r -> t(r) <= 15 || t(r) >= 76, _pr_records(stations))
    path = tempname() * ".report"
    solve!(first(_pr_problem(stations)), records; method = Batch(abs_tol = 1e-9, rel_tol = 1e-9, print_status = false, report = path))
    text = read(path, String)
    setup = text[findfirst("\npasses (", text)[1]:findfirst("estimated at", text)[1]]
    links = unique(AstroSolve._od_path_text.(AstroSolve._participants.(records)))
    rows = filter(l -> any(k -> startswith(strip(l), k), links), split(setup, '\n'))
    @test sum(parse(Int, split(l)[end]) for l in rows) == length(records)       # every record in one pass
    @test all(k -> count(l -> startswith(strip(l), k), rows) <= 2, links)        # at most a pass each side of the gap
    @test occursin("no tracking from 2020-03-01T00:12 to 2020-03-01T01:17, 1.1 h", setup)   # from the last record before to the first after
end

@testset "report — the records left out, grouped by type, link and reason" begin
    stations = _pr_stations()
    records = copy(_pr_records(stations))
    # Two DSS-14 ranges a kilometre off, a thousand sigma: the editing leaves them out.
    bad = filter(k -> records[k] isa TwoWayRangeObservation && _participants(records[k])[1] == "DSS-14", eachindex(records))[[2, 4]]
    for k in bad
        records[k] = AstroSolve._od_with(records[k], :value, records[k].value + 1.0)
    end
    path = tempname() * ".report"
    fit = solve!(first(_pr_problem(stations)), records; method = Batch(abs_tol = 1e-9, rel_tol = 1e-9, editing = SigmaEdit(), print_status = false, report = path))
    @test !any(fit.used[bad])
    text = read(path, String)
    final = text[findfirst("FINAL RESIDUALS", text)[1]:end]
    block = final[findfirst("\nleft out\n", final)[1]:end]
    line = only(filter(l -> occursin("DSS-14 → LEO → DSS-14", l), split(block, '\n')[3:end]))
    @test occursin("TwoWayRange", line) && occursin(reason_text(fit.reason[bad[1]]), line)
    @test split(line)[end - 4] == "2"                                       # the records in the group
    @test occursin(r"\b9\d\d(\.\d+)? σ|1\d{3}(\.\d+)? σ", line)              # about a thousand sigma
    @test occursin(first(AstroSolve._epoch(records[bad[1]]).utc.isot, 16), line) && occursin(first(AstroSolve._epoch(records[bad[2]]).utc.isot, 16), line)

    # The ten largest correlations by name, largest first, before the full matrix.
    block = final[findfirst("\nlargest correlations\n", final)[1]:findfirst("\ncovariance\n", final)[1]]
    values = [parse(Float64, split(l)[end]) for l in split(block, '\n')[4:end] if !isempty(strip(l))]
    @test length(values) == 10 && issorted(abs.(values); rev = true)
    @test abs(values[1]) ≈ maximum(abs(fit.correlation[i, j]) for i in 1:6 for j in i + 1:6) rtol = 1e-5

    # A filter's report says why it lists no unobservable solve-fors.
    solve!(first(_pr_problem(stations)), records; method = EKF(print_status = false, report = path))
    @test occursin("no solve-fors are listed as unobservable", replace(read(path, String), r"\s+" => " "))
end

@testset "elevations — each leg a station ends, the angles the exclusion tests" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    problem, sc, tracking = _pr_problem(stations)
    td = TrajectoryData(TrajectoryLayout(problem), (_PR_T0, _PR_T0 + 5400 / 86400); initial_time = _PR_T0)
    meas = AstroSolve._od_measurements_of(problem, records)
    for (m, r) in zip(meas, records)
        els = AstroSolve.elevations(m.signal, m, r, td)
        @test length(els) == 2 && all(first(e).name == _participants(r)[1] for e in els)    # up and down, one station
        visible = all(last(e) >= m.path.participants[1].min_elevation_deg for e in els)
        @test visible == (AstroSolve.excluded(m.signal, m, r, td) === :none)
    end
    path = tempname() * ".report"
    solve!(problem, records; method = Batch(print_status = false, report = path))
    @test occursin("elevation °", read(path, String))
end

@testset "fit_residuals — the table is the fit's residuals, one row a record" begin
    stations = _pr_stations()
    truth = _pr_sc(_PR_LEO)
    records = simulate(ODProblem(propagators = [truth => _pr_prop()], measurements = _pr_tracking(stations, truth));
                       span = (_PR_T0 + 60 / 86400, _PR_T0 + 5400 / 86400), dt = 60.0, seed = 1)
    problem, sc, tracking = _pr_problem(stations)
    fit = solve!(problem, records; method = Batch(iterations = 5, editing = SigmaEdit(multiplier = 1.5), print_status = false))

    table = fit_residuals(fit)
    @test sprint(println, table) == sprint(show, MIME"text/plain"(), table) * "\n"     # println in a script prints it in full
    @test sprint(println, fit_residuals(fit; by = :link)) == sprint(show, MIME"text/plain"(), fit_residuals(fit; by = :link)) * "\n"
    @test length(table) == length(records)
    @test issorted(AstroSolve._od_order.(table.epoch))
    @test sort(table.record) == collect(eachindex(records))
    for r in table
        @test r.residual == fit.residuals[r.record] && r.used == fit.used[r.record] && r.reason == fit.reason[r.record]
        @test r.observed - r.computed ≈ r.residual
        @test r.ratio == r.residual / r.sigma
    end
    doppler = fit_residuals(fit, TwoWayDoppler)
    @test all(==("TwoWayDoppler"), doppler.type) && length(doppler) == count(r -> r isa TwoWayDopplerObservation, records)
    @test doppler isa ResidualTable && filter(r -> !r.used, doppler) isa ResidualTable
    @test doppler[1:3] isa ResidualTable && length(doppler[1:3]) == 3
    @test_throws ArgumentError fit_residuals(fit, AbstractVector)        # a type the fit has no records of

    # Grouped: each link's counts and statistics are its rows' own.
    by_link = fit_residuals(fit, TwoWayRange; by = :link)
    ranges = fit_residuals(fit, TwoWayRange)
    @test sum(g.records for g in by_link) == length(ranges)
    for g in by_link
        rows = filter(r -> r.link == g.group, ranges)
        used = [r.residual for r in rows if r.used]
        @test g.records == length(rows) && g.used == length(used)
        @test g.unit == "km" && (isempty(used) ? isnan(g.rms) : g.rms ≈ sqrt(sum(abs2, used) / length(used)))
    end
    by_type = fit_residuals(fit; by = :type)
    @test [g.group for g in by_type] == ["TwoWayDoppler", "TwoWayRange"]
    by_hour = fit_residuals(fit; by = :hour)
    @test sum(g.records for g in by_hour) == length(records)
    hour_types(g) = unique(r.type for r in table if first(r.epoch.utc.isot, 13) * ":00" == g.group)
    @test all(isnan(g.rms) == (length(hour_types(g)) > 1) for g in by_hour)    # an hour of two types has no one unit
    @test_throws ArgumentError fit_residuals(fit; by = :week)

    text = sprint(show, MIME"text/plain"(), by_link)
    @test startswith(text, "TwoWayRange residuals by link") && all(occursin(g.group, text) for g in by_link)
    text = sprint(show, MIME"text/plain"(), table)
    @test startswith(text, "$(length(records)) residuals, $(count(fit.used)) used")
    @test occursin("⋮", text)                                       # the middle rows are elided
end

@testset "plot_residuals — says what to load when nothing can draw" begin
    # Epicycle draws the residuals; AstroSolve alone names the function and says so before the fit runs.
    if !AstroSolve._od_can_plot()
        stations = _pr_stations()
        records = _pr_records(stations)
        problem, sc, tracking = _pr_problem(stations)
        err = try solve!(problem, records; method = Batch(print_status = false, plot_residuals = true)); nothing catch e; e end
        @test err isa ArgumentError && occursin("using Epicycle", sprint(showerror, err))
        @test to_posvel(sc) ≈ _PR_LEO .+ _PR_ERR rtol = 1e-14                          # nothing was fitted
    end
end

@testset "smoothed residuals — with no process noise, Batch's residuals at the converged estimate" begin
    # A filter and smoother over a problem with no process noise, iterated until the epoch estimate
    # stops moving, smooths every record's state to the batch estimate carried to it, so each
    # record's smoothed residual is Batch's residual there.
    stations = _pr_stations()
    truth = _pr_sc(_PR_LEO)
    records = simulate(ODProblem(propagators = [truth => _pr_prop()], measurements = _pr_tracking(stations, truth));
                       span = (_PR_T0 + 60 / 86400, _PR_T0 + 5400 / 86400), dt = 60.0, seed = 1)
    problem, sc, tracking = _pr_problem(stations)
    batch = solve!(problem, records; method = Batch(abs_tol = 1e-9, rel_tol = 1e-9, print_status = false))
    problem, sc, tracking = _pr_problem(stations)
    filter = solve!(problem, records; method = EKF(smoother = RTS(), iterations = 4, print_status = false))
    # Linearized about the estimate the filter had at each record, not the batch trajectory, so they
    # agree to a few hundredths of a sigma, the most where the filter was still far off early on.
    d = (filter.residuals .- batch.residuals) ./ filter.record_sigma
    @test sqrt(sum(abs2, d) / length(d)) < 0.03
    @test maximum(abs.(d)) < 0.15
    @test filter.postfit != filter.residuals                                  # the update's, kept apart
    @test all(filter.innovation_sigma .>= filter.record_sigma)                # √(H P Hᵀ + σ²) ≥ σ
    @test startswith(sprint(show, filter), "EKF fit: filtered and smoothed") &&
          occursin("of the smoothed residuals", sprint(show, filter))
    @test fit_residuals(filter).residual == filter.residuals[sortperm(AstroSolve._od_order.(AstroSolve.epoch.(records)))]
end
