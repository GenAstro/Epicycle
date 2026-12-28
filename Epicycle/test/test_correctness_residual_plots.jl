# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# A fit's residuals on the dashboard, `plot_residuals`, which AstroSolve names and this package
# draws through EpicycleIO. The panels are read back from EpicycleIO rather than looked at: each
# measurement type's panel holds a trace per link and the ±3σ lines, the residual-over-sigma panel
# comes last, and the points drawn are the fit's own residuals in the summary's units. The browser
# is kept closed.

using Epicycle
using Test

const _RP = EpicycleIO

function _rp_fit(method)
    station = GroundStation(name = "DSS-14", body = earth, latitude = 35.4267, longitude = -116.89, altitude = 1.0,
                            min_elevation = 5.0)
    prop = OrbitPropagator(ForceModel(PointMassGravity(earth, ())), IntegratorConfig(Vern9(); dt = 60.0, reltol = 1e-12, abstol = 1e-12))
    epoch = Time("2020-03-01T00:00:00.000", TT(), ISOT())
    x = [6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]
    tracking(sc) = [TwoWayRange(SignalPath(station, sc, station); noise = MeasurementNoise(0.001)),
                    TwoWayDoppler(SignalPath(station, sc, station); noise = MeasurementNoise(1.0e-6))]
    truth = Spacecraft(name = "Sat", state = CartesianState(x), time = epoch, coord_sys = CoordinateSystem(earth, ICRF()))
    records = simulate(ODProblem(propagators = [truth => prop], measurements = tracking(truth));
                       span = (epoch, Time("2020-03-01T06:00:00.000", TT(), ISOT())), dt = 60.0, seed = 1)
    sat = Spacecraft(name = "Sat", state = CartesianState(x + [0.1, -0.1, 0.05, 1e-4, -1e-4, 5e-5]), time = epoch,
                     coord_sys = CoordinateSystem(earth, ICRF()))
    problem = ODProblem(spacecraft = sat, propagator = prop, measurements = tracking(sat),
                        solve_for = [Vary(state, sat; sigma = [1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3])])
    return solve!(problem, records; method)
end

_rp_panel(title) = only(p for p in _RP.panels() if p.title == title)
_rp_field(trace, key) = getfield(trace, :fields)[key]

@testset "plot_residuals — a panel per type, drawn each iteration" begin
    _RP.auto_open!(false)
    clear_all!()
    fit = _rp_fit(Batch(editing = 3.0, print_status = false, plot_residuals = true))
    titles = [p.title for p in _RP.panels()]
    @test titles == ["TwoWayDoppler residuals", "TwoWayRange residuals", "Residual / σ"]      # by type name, σ last

    # The range panel: the link's used residuals in metres, the left-out ones grey and open, ±3σ.
    p = _rp_panel("TwoWayRange residuals")
    names = [get(getfield(t, :fields), :name, "") for t in p.traces]
    @test "DSS-14 → Sat → DSS-14" in names && "±3σ" in names
    link = p.traces[findfirst(==("DSS-14 → Sat → DSS-14"), names)]
    ranges = fit_residuals(fit, TwoWayRange)
    used = filter(r -> r.used, ranges)
    @test _rp_field(link, :y) ≈ 1e3 .* used.residual                 # km to the summary's m
    @test occursin("iteration $(fit.iterations)", string(p.layout))   # the last iteration drawn

    # The range is the used residuals' own: a tenth past their 99th percentile, with a little margin.
    sizes = sort(abs.(1e3 .* used.residual))
    @test p.layout[:yaxis][:range] ≈ 1.05 * 1.1 * sizes[ceil(Int, 0.99 * length(sizes))] .* [-1, 1]
    # Anything past it is a triangle on the edge, never a point off the panel.
    h = p.layout[:yaxis][:range][2] / 1.05
    for t in p.traces
        y = get(getfield(t, :fields), :y, Float64[])
        get(getfield(t, :fields), :mode, "") == "markers" && @test all(v -> abs(v) <= h * (1 + 1e-12), y)
    end
    @test _rp_panel("Residual / σ").layout[:yaxis][:range][2] >= 3.5 * 1.05      # ±3σ stays in view

    doppler = _rp_panel("TwoWayDoppler residuals")
    # A record left out is an open grey circle within the range, or a triangle on its edge beyond it.
    left = filter(r -> !r.used && isfinite(r.residual), fit_residuals(fit, TwoWayDoppler))
    trace(name) = [t for t in doppler.traces if get(getfield(t, :fields), :name, "") == name]
    if !isempty(left)
        h = doppler.layout[:yaxis][:range][2] / 1.05
        inside = count(r -> abs(1e6 * r.residual) <= h, left)
        @test isempty(trace("left out")) == (inside == 0)
        inside > 0 && @test _rp_field(only(trace("left out")), :marker)[:symbol] == "circle-open"
        inside < length(left) && @test !isempty(trace("beyond the range"))
    end

    # After the fit, one type, its panel retitled as the final residuals.
    plot_residuals(fit, TwoWayRange)
    @test occursin("final", string(_rp_panel("TwoWayRange residuals").layout))

    # Records with no residual, such as those a filter has not reached, draw nothing, and a type
    # with none at all gets no panel rather than an empty one on a millisecond of time.
    clear_all!()
    table = fit_residuals(fit)
    ghosts = [merge(r, (type = "Ghost", residual = NaN, ratio = NaN)) for r in table[1:2]]
    plot_residuals(AstroSolve.ResidualTable(NamedTuple[collect(table); ghosts]))
    @test !any(p -> p.title == "Ghost residuals", _RP.panels())
    clear_all!()
end

@testset "plot_residuals — a filter's first records do not set the scale" begin
    _RP.auto_open!(false)
    clear_all!()
    fit = _rp_fit(EKF(print_status = false))
    # The prefit residuals against innovation sigma, as the filter draws them while it runs. The
    # first records carry the a priori's uncertainty; the panel is scaled to the records whose
    # innovation sigma has settled, and the first ones sit on its edge.
    prefit = AstroSolve.ResidualTable(NamedTuple[merge(r, (residual = fit.prefit[r.record], sigma = fit.innovation_sigma[r.record],
                                                          ratio = fit.prefit[r.record] / fit.innovation_sigma[r.record]))
                                                for r in fit_residuals(fit, TwoWayRange)])
    plot_residuals(prefit)
    h = _rp_panel("TwoWayRange residuals").layout[:yaxis][:range][2] / 1.05
    σ = sort(prefit.sigma)[cld(length(prefit), 2)]
    settled = sort(abs.(1e3 .* [r.residual for r in prefit if r.used && r.sigma <= 3σ]))
    @test h ≈ 1.1 * settled[ceil(Int, 0.99 * length(settled))]
    @test 1e3 * abs(first(prefit).residual) > 10h                     # the first record, far outside
    clear_all!()
end
