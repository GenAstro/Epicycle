# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The editor: Accept and Reject rules select the records a solve may use, before each estimator's
# statistical test. The truths are independent of the implementation: a truth table of which
# records each rule set selects, enumerated by hand; and a fit with rules equal to the same fit
# given only the records the rules select, since a rejected record contributes nothing. Uses the
# setup of test_correctness_od_priors.jl, included before it.

using AstroSolve: Editor, Accept, Reject, AbstractSelection, selects, rejection, selection

# One record of each kind on each station, at known epochs: the table the truth is written over.
function _ed_table(stations, sc)
    t(s) = _PR_T0 + s / 86400
    tracking = _pr_tracking(stations, sc)          # range then Doppler, per station
    names(gs) = [gs.name, sc.name, gs.name]
    records = AbstractObservation[]
    models = AbstractMeasurement[]
    for (k, gs) in enumerate(stations), (j, T) in enumerate((TwoWayRangeObservation, TwoWayDopplerObservation))
        r = T === TwoWayRangeObservation ? Observation(TwoWayRange, t(60k + j), 1.0, names(gs)...) :
                                           Observation(TwoWayDoppler, t(60k + j), 1.0, names(gs)...; count_time = 10.0)
        push!(records, r)
        push!(models, only(m for m in tracking if m.path.names[1] == gs.name && r isa AstroSolve.observation_type(m)))
    end
    return records, models
end

@testset "editor — which records a rule set selects, against a truth table" begin
    stations = _pr_stations()                      # DSS-14, DSS-63, DSS-43
    sc = _pr_sc(_PR_LEO)
    records, models = _ed_table(stations, sc)      # 14 R, 14 D, 63 R, 63 D, 43 R, 43 D
    sel(rules...) = [selection(collect(AbstractSelection, rules), r, m) for (r, m) in zip(records, models)]
    used(rules...) = sel(rules...) .=== :none

    @test all(used())                                                                    # no rules: all
    @test used(Reject(TwoWayRange)) == Bool[0, 1, 0, 1, 0, 1]                            # a kind
    @test used(Reject(TwoWayRange, "DSS-63")) == Bool[1, 1, 0, 1, 1, 1]                 # a kind on a link: both
    @test used(Reject(stations[3])) == Bool[1, 1, 1, 1, 0, 0]                            # a station as itself
    @test used(Reject(TwoWayRange, TwoWayDoppler, "DSS-14")) == Bool[0, 0, 1, 1, 1, 1]   # kinds: either
    @test used(Accept(TwoWayDoppler)) == Bool[0, 1, 0, 1, 0, 1]
    @test sel(Accept(TwoWayDoppler))[1] === :not_accepted
    @test used(Accept(TwoWayDoppler), Accept("DSS-14")) == Bool[1, 1, 0, 1, 0, 1]       # accepts: any
    @test used(Accept(TwoWayDoppler), Reject("DSS-63")) == Bool[0, 1, 0, 0, 0, 1]       # reject wins
    # A window, its ends included; the records sit at 61 s and 62 s past each minute.
    @test used(Reject(during = (_PR_T0 + 62 / 86400, _PR_T0 + 121 / 86400))) == Bool[1, 0, 0, 1, 1, 1]
    @test used(Reject(during = [(_PR_T0, _PR_T0 + 61.5 / 86400), (_PR_T0 + 182 / 86400, _PR_T0 + 1)])) == Bool[0, 1, 1, 1, 1, 0]
    # Records named one by one, as a manual edit list gives them.
    @test used(Reject(records = records[[2, 5]]; reason = "manual")) == Bool[1, 0, 1, 1, 0, 1]
    @test sel(Reject(records = records[[2]]; reason = "manual"))[2] === :manual
    # The first matching Reject rule gives the reason.
    @test sel(Reject("DSS-14"; reason = "first"), Reject(TwoWayRange; reason = "second"))[[1, 3]] == [:first, :second]
    # Strands: the whole path in order, by name or as the objects; several match any of them.
    @test used(Reject(["DSS-63", sc.name, "DSS-63"])) == Bool[1, 1, 0, 0, 1, 1]
    @test used(Reject([stations[1], sc, stations[1]])) == Bool[0, 0, 1, 1, 1, 1]
    @test used(Reject(TwoWayRange, ["DSS-14", sc.name, "DSS-14"], ["DSS-43", sc.name, "DSS-43"])) == Bool[0, 1, 1, 1, 0, 1]
    @test all(used(Reject(["DSS-14", sc.name, "DSS-63"])))                              # another path
    @test all(used(Reject(["DSS-14", sc.name])))                                        # part of one
    @test used(Reject("DSS-14", ["DSS-63", sc.name, "DSS-63"])) == trues(6)             # both must hold

    @test_throws ArgumentError Reject()                                     # matches nothing named
    @test_throws ArgumentError Reject(42)                                   # not a kind or participant
    @test_throws ArgumentError Reject(["DSS-14"])                           # a strand is a path
    @test_throws ArgumentError Reject(["DSS-14", 42])
    @test_throws ArgumentError Reject(TwoWayRange; reason = "  ")
    @test_throws ArgumentError Accept(during = (_PR_T0 + 1, _PR_T0))
end

@testset "editor — a fit with rules is the fit of the records they select" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    keep = [!(r isa TwoWayRangeObservation) for r in records]
    for method in (Batch(abs_tol = 1e-9, rel_tol = 1e-9, print_status = false,
                         editing = Editor(Reject(TwoWayRange; reason = "held back"))),
                   SRIF(abs_tol = 1e-9, rel_tol = 1e-9, print_status = false,
                        editing = Editor(Reject(TwoWayRange; reason = "held back"))),
                   EKF(print_status = false, editing = Editor(Reject(TwoWayRange; reason = "held back"))))
        problem, _, _ = _pr_problem(stations)
        fit = solve!(problem, records; method)
        plain = method isa EKF ? EKF(print_status = false) :
                (method isa SRIF ? SRIF : Batch)(abs_tol = 1e-9, rel_tol = 1e-9, print_status = false)
        alone = solve!(first(_pr_problem(stations)), records[keep]; method = plain)
        @test fit.estimate ≈ alone.estimate rtol = 1e-9
        @test fit.used == keep
        @test all(fit.reason[.!keep] .=== Symbol("held back"))
        # A rejected record still has its residual on the fit's trajectory (ED-6).
        withheld = method isa EKF ? fit.prefit[.!keep] : fit.residuals[.!keep]
        @test all(isfinite, withheld)
        @test occursin("held back", sprint(show, fit))                       # the summary says why
        withheld_summary = only(fit_residuals(fit, TwoWayRange; by = :type, records = :left_out))
        @test withheld_summary.used == count(!, keep) && isfinite(withheld_summary.rms)
        @test occursin("of the records left out", sprint(println, fit_residuals(fit, TwoWayRange; by = :type, records = :left_out)))
    end
end

@testset "editor — the statistical test runs on the selected records only" begin
    stations = _pr_stations()
    # One Doppler record a kilometre per second off, which the sigma edit leaves out. The setup's records
    # are noiseless, so the level after the first iteration needs the additive floor.
    records = _pr_records(stations)
    bad = findfirst(r -> r isa TwoWayDopplerObservation && r.participants[1] == "DSS-14", records)
    records[bad] = AstroSolve._od_with(records[bad], :value, records[bad].value + 1.0)
    edit = SigmaEdit(initial = 1e4, multiplier = 3.0, additive = 3.0)      # noiseless records: a floor of 3 σ
    problem, _, _ = _pr_problem(stations)
    fit = solve!(problem, records; method = Batch(print_status = false, editing = Editor(Reject(TwoWayDoppler, "DSS-63"); statistical = edit)))
    dss63 = [r isa TwoWayDopplerObservation && r.participants[1] == "DSS-63" for r in records]
    @test fit.reason[bad] in (:initial, :sigma)                              # edited, not rejected
    @test all(fit.reason[dss63] .=== :rejected)
    @test count(fit.used) == count(!, dss63) - 1
    @test last(fit.history).rejected == count(dss63)
    @test last(fit.history).edited == 1
end

@testset "editor — one problem solved in stages, each with its own editor (ED-5), and replayed (ED-9)" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    problem, sc, _ = _pr_problem(stations)
    first_stage = solve!(problem, records; method = Batch(print_status = false, editing = Editor(Reject(TwoWayRange; reason = "later"))))
    @test !any(first_stage.used[[r isa TwoWayRangeObservation for r in records]])
    second = solve!(problem, records; method = Batch(print_status = false))
    @test all(second.used)                                                   # nothing carried over
    # The same records, models and editor give the same decisions.
    again = solve!(first(_pr_problem(stations)), records; method = Batch(print_status = false, editing = Editor(Reject(TwoWayRange; reason = "later"))))
    @test again.used == first_stage.used && again.reason == first_stage.reason
end

# A rule from outside the editor (ED-8): it subtypes AbstractSelection and adds the two methods.
struct _OddMinutes <: AbstractSelection end
AstroSolve.selects(::_OddMinutes, record, model) = isodd(round(Int, (AstroSolve._od_order(record.epoch) - AstroSolve._od_order(_PR_T0)) * 1440))
AstroSolve.rejection(::_OddMinutes) = :odd_minute

@testset "editor — a rule a package adds works as the editor's own do" begin
    stations = _pr_stations()
    records = _pr_records(stations)
    problem, _, _ = _pr_problem(stations)
    fit = solve!(problem, records; method = Batch(print_status = false, editing = Editor(_OddMinutes())))
    odd = [selects(_OddMinutes(), r, nothing) for r in records]
    @test any(odd) && !all(odd)
    @test fit.used == .!odd
    @test all(fit.reason[odd] .=== :odd_minute)
    @test occursin("odd minute", sprint(show, fit))
end
