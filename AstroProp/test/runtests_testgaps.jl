# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

using Test
using OrdinaryDiffEqTsit5: Tsit5
using SciMLBase: ReturnCode
using LinearAlgebra
using SciMLBase

using AstroEpochs
using AstroStates
using AstroUniverse
using AstroModels: Spacecraft, to_posvel, set_posvel!
using AstroCallbacks: position_dot_velocity
using AstroProp

# Helpers
make_sat() = Spacecraft(
    state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]),
    time  = Time("2015-09-21T12:23:12", TAI(), ISOT()),
)

forces_earth_only() = ForceModel(PointMassGravity(earth, ()))
integ_fast() = IntegratorConfig(Tsit5(); dt=10.0, reltol=1e-9, abstol=1e-9)

# 1) find_center branches: return nothing and conflict error
@testset "find_center branches" begin
    # A tiny dummy OrbitODE for exercising the 'no centers' branch
    struct _DummyForce <: AstroProp.OrbitODE end
    fm_none = ForceModel((_DummyForce(),))
    @test fm_none.center === nothing  # covers: return nothing

    # Conflicting centers error
    pm1 = PointMassGravity(earth, ())
    pm2 = PointMassGravity(moon,  ())
    @test_throws ErrorException ForceModel((pm1, pm2))  # covers: error("Multiple conflicting...")
end

# FR-FORCE-16: at most one force may add the central (monopole) term for a given body.
@testset "double-count central-term guard (FR-FORCE-16)" begin
    # Two point-mass forces both adding Earth's central term → double-count → error.
    @test_throws ErrorException ForceModel((PointMassGravity(earth, ()),
                                            PointMassGravity(earth, ())))

    # The real case: point-mass Earth + spherical-harmonic Earth → central term twice → error.
    sh = HarmonicGravity(earth; degree = 2, order = 0, model = Zonal())
    @test_throws ErrorException ForceModel((PointMassGravity(earth, ()), sh))

    # Valid: Sun & Moon as perturbers only (include_center = false) alongside the harmonic
    # Earth field — the central term is provided once, so this composes without error.
    third = PointMassGravity(earth, (moon, sun); include_center = false)
    fm = ForceModel((sh, third))
    @test fm.center === earth
end

# 2) propagate! direction handling: :infer default (no time condition) and the StopAt-direction /
#    propagation-direction mismatch guards in _compute_tf.
@testset "direction inference and mismatch guards" begin
    prop = OrbitPropagator(forces_earth_only(), integ_fast())

    # _infer_direction: state-only stop under :infer → defaults to :forward (covers that branch).
    sat = make_sat()
    sol = propagate!(prop, sat, StopAt(position_dot_velocity, sat; equals = 0.0, direction=+1); direction=:infer)
    @test sol.retcode in (ReturnCode.Success, ReturnCode.Terminated)

    # _compute_tf: StopAt direction contradicts the inferred propagation direction → error.
    #   negative duration infers :backward, but stop_dir = +1 (increasing) contradicts it
    sat = make_sat()
    @test_throws ErrorException propagate!(prop, sat,
        StopAt(sat, PropDurationSeconds(), -3600.0; direction=+1); direction=:infer)
    #   positive duration infers :forward, but stop_dir = -1 (decreasing) contradicts it
    sat = make_sat()
    @test_throws ErrorException propagate!(prop, sat,
        StopAt(sat, PropDurationSeconds(),  3600.0; direction=-1); direction=:infer)
end

nothing

@testset "dt is the first step, in seconds" begin
    @test IntegratorConfig(Tsit5()).dt == 5000.0
    @test IntegratorConfig(Tsit5(); dt = 60).dt === 60.0
    err = try IntegratorConfig(Tsit5(); dt = nothing); nothing catch e; e end
    @test err isa TypeError && occursin("dt", sprint(showerror, err))

    sat() = Spacecraft(state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]),
                       time = Time("2015-09-21T12:23:12", TAI(), ISOT()))
    prop = OrbitPropagator(ForceModel(PointMassGravity(earth, ())),
                           IntegratorConfig(Tsit5(); dt = 10.0, reltol = 1e-9, abstol = 1e-9))
    steps(; kw...) = (sc = sat(); diff(propagate!(prop, sc, StopAt(sc, PropDurationSeconds(), 600.0); kw...).t))
    adaptive = steps()
    @test adaptive[1] ≈ 10.0 && maximum(adaptive) > 20.0
    @test all(≈(10.0), steps(; adaptive = false))
end
