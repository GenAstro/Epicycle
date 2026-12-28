# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# What the used records determine apart from the a priori: each parameter's sigma from the records
# alone, the directions they carry no information on, and those on which they carry less than the
# a priori. The arithmetic is checked on information matrices whose answers are known, then a fit
# is checked to carry it, print it and report it. Uses the setup of test_correctness_od_priors.jl,
# included before it.

using AstroSolve: _od_observability

# Twenty rows of three parameters, all seen.
_ob_rows() = [sin(0.3k + j) + 0.1j * cos(0.7k) for k in 1:20, j in 1:3]

@testset "observability — the records' sigma is the inverse of their information" begin
    H = _ob_rows()
    D = H' * H
    ob = _od_observability(D, Matrix(1.0I, 3, 3))
    @test ob.data_sigma ≈ sqrt.(diag(inv(D))) rtol = 1e-10
    @test isempty(ob.unobservable)
end

@testset "observability — a parameter no record depends on is unobservable" begin
    H = [_ob_rows() zeros(20)]
    ob = _od_observability(H' * H, Matrix(1e-6I, 4, 4))           # priors loose, so the data carry more on every seen direction
    @test length(ob.unobservable) == 1
    @test only(ob.unobservable) ≈ [0, 0, 0, 1]
    @test isinf(ob.data_sigma[4])
    @test ob.data_sigma[1:3] ≈ sqrt.(diag(inv(H[:, 1:3]' * H[:, 1:3]))) rtol = 1e-10   # the others, as if it were not there
    @test isempty(ob.weakly_observable)               # unobservable is listed once, not again as weak
end

@testset "observability — two parameters the records see only together" begin
    H = [_ob_rows() _ob_rows()[:, 1]]                 # the fourth moves every record as the first does
    ob = _od_observability(H' * H, Matrix(1.0I, 4, 4))
    @test length(ob.unobservable) == 1
    v = only(ob.unobservable)
    @test abs.(v) ≈ [1, 0, 0, 1] / sqrt(2) atol = 1e-8
    @test v[1] ≈ -v[4]
    @test isinf(ob.data_sigma[1]) && isinf(ob.data_sigma[4])
    @test all(isfinite, ob.data_sigma[2:3])
end

@testset "observability — weakly observable: less information than the a priori, whatever the reason" begin
    # The records see the first parameter well and the second poorly against unit priors.
    ob = _od_observability([100.0 0; 0 0.01], [1.0 0; 0 1.0])
    @test length(ob.weakly_observable) == 1
    @test only(ob.weakly_observable) ≈ [0, 1]
    @test only(ob.ratio) ≈ 0.01
    @test ob.data_sigma ≈ [0.1, 10.0]

    # The same records against a prior a thousand times tighter on the first: now the prior carries it.
    ob = _od_observability([100.0 0; 0 0.01], [1e6 0; 0 1.0])
    @test length(ob.weakly_observable) == 2
    @test ob.ratio ≈ [1e-4, 0.01]                     # smallest first
    @test ob.data_sigma ≈ [0.1, 10.0]                 # the records' own sigma does not move

    # A correlated prior: the ratios are the generalized eigenvalues of the records' information
    # against the prior's, and each direction is in units of the a priori sigmas.
    D = [4.0 1.0; 1.0 0.5]
    W0 = inv([2.0 1.5; 1.5 3.0])
    ob = _od_observability(D, W0)
    μ = sort(eigvals(Symmetric(D), Symmetric(W0)))
    @test ob.ratio ≈ filter(<(1), μ)
end

@testset "observability — a parameter with no prior is free in the comparison with the a priori" begin
    # The third has no prior: the records' information on the first two is taken with it free.
    H = _ob_rows()
    D = H' * H
    W0 = Diagonal([1e8, 1e-8, 0.0]) |> Matrix
    ob = _od_observability(D, W0)
    Dp = D[1:2, 1:2] - D[1:2, 3:3] * D[3:3, 1:2] / D[3, 3]
    @test sort(ob.ratio) ≈ filter(<(1), sort(eigvals(Symmetric(Dp), Symmetric(W0[1:2, 1:2]))))
    @test all(v -> v[3] == 0, ob.weakly_observable)
end

@testset "observability — a fit carries it, prints it and reports it" begin
    stations = _pr_stations()
    # DSS-63's range 10,000 km off, so the editor leaves every record of it out: its range bias is in
    # the fit and no used record depends on it. DSS-14's bias is held to a prior far tighter than its
    # range can tell.
    off(r) = r isa TwoWayRangeObservation && r.participants[1] == "DSS-63" ? AstroSolve._od_with(r, :value, r.value + 1e4) : r
    records = off.(_pr_records(stations))
    more(sc, tracking) = [Vary(bias, tracking[2]; sigma = 2e-3), Vary(bias, tracking[1]; sigma = 1e-12)]
    for Method in (Batch, SRIF)
        problem, _, tracking = _pr_problem(stations; more)
        path = tempname() * ".report"
        fit = solve!(problem, records; method = Method(abs_tol = 1e-9, rel_tol = 1e-9, print_status = false, report = path,
                                                       editing = SigmaEdit(initial = 1e5, multiplier = 3.0)))
        ob = fit.observability
        @test ob isa Observability
        @test all(isfinite, ob.data_sigma[1:6]) && all(<(1e-3), ob.data_sigma[1:3])
        @test isinf(ob.data_sigma[7])
        @test length(ob.unobservable) == 1 && argmax(abs.(only(ob.unobservable))) == 7
        @test isfinite(ob.data_sigma[8])
        @test any(v -> argmax(abs.(v)) == 8, ob.weakly_observable)

        text = sprint(show, fit)
        @test occursin("Unobservable solve-fors:", text) && occursin("Weakly observable solve-fors:", text)
        @test occursin(fit.labels[7] * " ", text) && occursin("no used record depends on it", text)
        @test occursin(r"data \S+ of the a priori", text)

        report = read(path, String)
        final = report[findfirst("FINAL ESTIMATE", report)[1]:findfirst("FINAL RESIDUALS", report)[1]]
        @test occursin("data alone σ", final) && occursin("a priori σ", final)
        @test occursin("none", final)
        @test occursin("Unobservable solve-fors:", final) && occursin("Weakly observable solve-fors:", final)
    end
end
