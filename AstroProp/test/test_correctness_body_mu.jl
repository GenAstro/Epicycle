# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The partial with respect to a body's μ is that body's, whichever role it has in the force.
# Truth: the point-mass formulas written out here, and differences of two propagations.

using Test
using LinearAlgebra
using AstroEpochs, AstroStates, AstroFrames, AstroUniverse
using AstroModels: Spacecraft
using EpicycleBase: ModelVariable, set_field!
using AstroProp

# Bodies of this file's own, so that changing a μ leaves the shared ones alone.
_mu_copy(b) = CelestialBody(b.name, b.mu, b.equatorial_radius, b.flattening, b.naifid)

const _MU_T = Time("2020-10-20T12:00:00", TT(), ISOT())

@testset "the partial with respect to a body's μ is that body's" begin
    e, m, s, other = _mu_copy.((earth, moon, sun, moon))
    sc = Spacecraft(state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]), time = _MU_T)
    central(r) = -r / norm(r)^3
    third(r, d) = (d - r) / norm(d - r)^3 - d / norm(d)^3
    partial(fm, b, y) = (v = ModelVariable(b, Mu());
        eval_jacobian(JacobianConfig(partial_p = [v]), fm, y, sc, _MU_T).partial_p[v])

    for y in ([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03], [0.0, 300000.0, 10000.0, -1.0, 0.1, 0.0])
        r = y[1:3]
        d = translate(e, m, _MU_T); ds = translate(e, s, _MU_T)
        full  = ForceModel(PointMassGravity(e, (m, s)))
        perts = ForceModel(PointMassGravity(e, (m, s); include_center = false))
        split = ForceModel(PointMassGravity(e), PointMassGravity(e, (m, s); include_center = false))
        for fm in (full, perts, split)
            @test partial(fm, m, y) ≈ [zeros(3); third(r, d)] rtol = 1e-12
            # The Sun's two terms cancel to about 1e-5 of themselves near the Earth.
            @test partial(fm, s, y) ≈ [zeros(3); third(r, ds)] rtol = 1e-9
            @test iszero(partial(fm, other, y))         # the Moon by name, but not in the force
        end
        @test partial(full, e, y)  ≈ [zeros(3); central(r)] rtol = 1e-14
        @test partial(split, e, y) ≈ [zeros(3); central(r)] rtol = 1e-14
        @test iszero(partial(perts, e, y))

        # The same body in the other role: the Moon at the center, the Earth a perturber.
        lunar = ForceModel(PointMassGravity(m, (e,)))
        @test partial(lunar, m, y) ≈ [zeros(3); central(r)] rtol = 1e-14
        @test partial(lunar, e, y) ≈ [zeros(3); third(r, -d)] rtol = 1e-12

        # Several at once, each under its own variable.
        vars = [ModelVariable(b, Mu()) for b in (e, m, s)]
        all3 = eval_jacobian(JacobianConfig(partial_y = true, partial_p = vars), full, y, sc, _MU_T).partial_p
        @test [all3[v] for v in vars] == [partial(full, b, y) for b in (e, m, s)]
    end
end

@testset "∂y/∂μ of the Moon and Sun over a propagation" begin
    e, m, s = _mu_copy.((earth, moon, sun))
    prop = OrbitPropagator(ForceModel(PointMassGravity(e, (m, s))),
        IntegratorConfig(Vern9(); dt = 60.0, reltol = 1e-13, abstol = 1e-13))
    y0 = [0.0, 100000.0, 10000.0, -1.9, 0.1, 0.0]
    run(; kw...) = AstroProp.solve(OrbitODEProblem(prop,
        Spacecraft(state = CartesianState(y0), time = _MU_T); duration_s = 86400.0, kw...))
    vars = [ModelVariable(b, Mu()) for b in (m, s)]
    S = run(stm = STMConfig(S_p = vars)).S_p
    for (v, b) in zip(vars, (m, s))
        μ0 = b.mu; h = 1e-2 * μ0
        set_field!(b, Mu(), μ0 + h); up   = run().y_final
        set_field!(b, Mu(), μ0 - h); down = run().y_final
        set_field!(b, Mu(), μ0)
        difference = (up - down) / 2h
        @test S[v][1:3] ≈ difference[1:3] rtol = 1e-6
        @test S[v][4:6] ≈ difference[4:6] rtol = 1e-6
    end
end
