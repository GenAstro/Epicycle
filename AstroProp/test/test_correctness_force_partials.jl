# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Force partials: the state Jacobian of each force with a state_jac! of its own, against
# ForwardDiff through the force's whole accel_eval!, the fallback it replaces.
#
# HarmonicGravity builds ∂a/∂r = Rᵀ G R from the field's gravity gradient G in its own axes. The
# zonal field has no analytic gradient, so G comes from geopotential_gradient's default, ForwardDiff
# in the three body-fixed position components; that default is checked separately against central
# differences, so the reference is not AD alone. The Jacobian is evaluated at states at low and high
# latitude and at GEO.
#
# Measured on 2026-10-06: zonal J2–J4 Jacobian vs full AD 2.2e-16; the default gradient vs central
# differences about 1e-8, the differences' own truncation and round-off.

using Test
using LinearAlgebra
using AstroProp
using AstroModels, AstroStates, AstroEpochs
using AstroUniverse: AstroUniverse, earth, sun
using EpicycleBase: ModelVariable
using StaticArrays: SVector

@testset "Force partials: HarmonicGravity state Jacobian" begin
    t = Time("2020-10-20T12:00:00", UTC(), ISOT())
    sc = Spacecraft(; state = CartesianState([6878.137, 0, 0, 0, 7.6, 0.0]), time = t, mass = 1000.0)
    states = ([6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820], [-3000.0, 5000.0, 4200.0, -5.0, -3.0, 4.0],
              [0.0, 0.0, 7000.0, 7.5, 0.0, 0.0], [42164.0, 100.0, -50.0, 0.0, 3.07, 0.0])
    f = HarmonicGravity(earth; degree = 4, order = 0, model = Zonal())

    @testset "against ForwardDiff through accel_eval!" begin
        for y in states
            A = zeros(6, 6); AstroProp.state_jac!(A, f, t, y, sc)
            A_ad = zeros(6, 6); AstroProp._state_jac_ad!(A_ad, f, t, y, sc)
            @test norm(A[4:6, 1:3] - A_ad[4:6, 1:3]) / norm(A_ad[4:6, 1:3]) < 1e-13
            @test A[4:6, 4:6] == zeros(3, 3)                 # gravity does not depend on velocity
        end
    end

    @testset "geopotential_gradient's default against central differences" begin
        for r in (SVector(6878137.0, 0.0, 0.0), SVector(-3.0e6, 5.0e6, 4.2e6), SVector(1.0, -2.0, 7.0e6))
            G = geopotential_gradient(f.model, f.data, r, 0.0, f.degree, f.order)
            G_fd = zeros(3, 3)
            for j in 1:3
                h = 1.0                                       # m
                e = SVector(ntuple(k -> k == j ? h : 0.0, 3))
                G_fd[:, j] = (geopotential_accel(f.model, f.data, r + e, 0.0, f.degree, f.order) -
                              geopotential_accel(f.model, f.data, r - e, 0.0, f.degree, f.order)) / 2h
            end
            @test norm(G - G_fd) / norm(G) < 1e-6
        end
    end
end

# AtmosphericDrag: ∂a/∂v and the rotation's part of ∂a/∂r are closed form; the density's gradient
# comes from density_gradient, by default one ForwardDiff evaluation of the density alone, checked
# here against central differences. Measured on 2026-10-06 for the exponential atmosphere: Jacobian
# vs full AD 2.9e-16 (∂a/∂r) and 2.5e-16 (∂a/∂v); gradient vs central differences about 1e-9.
@testset "Force partials: AtmosphericDrag state Jacobian" begin
    t = Time("2020-10-20T12:00:00", UTC(), ISOT())
    sc = Spacecraft(; state = CartesianState([6578.137, 0, 0, 0, 7.7, 0.0]), time = t, mass = 1000.0,
                    drag = SphericalDrag(c_d = 2.2, drag_area = 10.0))
    f = AtmosphericDrag(earth; model = Exponential())
    states = ([6578.137, 120.0, 300.0, 0.0, 7.7, 0.3], [-3000.0, 4500.0, 3600.0, -5.0, -3.5, 4.0],
              [100.0, -200.0, 6700.0, 7.6, 0.2, 0.0])
    for y in states
        A = zeros(6, 6); AstroProp.state_jac!(A, f, t, y, sc)
        B = zeros(6, 6); AstroProp._state_jac_ad!(B, f, t, y, sc)
        @test norm(A[4:6, 1:3] - B[4:6, 1:3]) / norm(B[4:6, 1:3]) < 1e-13
        @test norm(A[4:6, 4:6] - B[4:6, 4:6]) / norm(B[4:6, 4:6]) < 1e-13
    end
    jd = AstroProp.force_epoch(nothing, t).utc
    R, _ = AstroProp._rotation_blocks(AstroProp.force_rotation(nothing, f.orientation, 399, t))
    r = SVector(6578.137, 120.0, 300.0)
    ρ, ∇ρ = density_gradient(f.model, jd, r, R)
    @test ρ == density(f.model, jd, r, R)
    h = 1.0e-3
    ∇fd = [(density(f.model, jd, r + h * SVector(ntuple(k -> k == j, 3)), R) -
            density(f.model, jd, r - h * SVector(ntuple(k -> k == j, 3)), R)) / 2h for j in 1:3]
    @test norm(∇ρ - ∇fd) / norm(∇ρ) < 1e-6
end

# SolarRadiationPressure: closed form but for the shadow factor's gradient, by ForwardDiff on the
# shadow function alone. Points in sunlight, in the penumbra and in the umbra, with both shadows,
# and about the Sun, where there is no shadow. Measured on 2026-10-06: ≤ 6.3e-16 against full AD.
@testset "Force partials: SolarRadiationPressure state Jacobian" begin
    t = Time("2020-10-20T12:00:00", UTC(), ISOT())
    sc = Spacecraft(; state = CartesianState([6878.137, 0, 0, 0, 7.6, 0.0]), time = t, mass = 1000.0,
                    srp = SphericalSRP(c_r = 1.8, srp_area = 10.0))
    rs = AstroProp.force_position(nothing, earth, sun, t); ŝ = rs / norm(rs)
    n̂ = normalize(cross(ŝ, SVector(0.0, 0.0, 1.0)))
    at(θ) = [6878.137 * (-cos(θ) * ŝ + sin(θ) * n̂); 0.0; 7.6; 0.0]          # θ from the anti-Sun line
    for shadow in (DualCone(), SmoothedConical()), θ in (1.6, 1.188, 0.3)  # sunlight, penumbra, umbra
        f = SolarRadiationPressure(earth; shadow = shadow)
        y = at(θ)
        A = zeros(6, 6); AstroProp.state_jac!(A, f, t, y, sc)
        B = zeros(6, 6); AstroProp._state_jac_ad!(B, f, t, y, sc)
        @test norm(A[4:6, 1:3] - B[4:6, 1:3]) <= 1e-13 * max(norm(B[4:6, 1:3]), eps())
        @test A[4:6, 4:6] == zeros(3, 3)
    end
    fs = SolarRadiationPressure(sun)
    y = [1.5e8, 1.0e6, 0.0, 0.0, 30.0, 0.0]
    A = zeros(6, 6); AstroProp.state_jac!(A, fs, t, y, sc)
    B = zeros(6, 6); AstroProp._state_jac_ad!(B, fs, t, y, sc)
    @test norm(A[4:6, 1:3] - B[4:6, 1:3]) / norm(B[4:6, 1:3]) < 1e-13
end

# eval_accel_and_jacobian!: one pass, a force with accel_and_jac! evaluated once for both. It must
# give accel_eval!'s acceleration and eval_jacobian!'s Jacobian to round-off: a density evaluated on
# dual numbers can differ from the plain evaluation in its last bit (one unit, 4e-20 km/s², here).
@testset "eval_accel_and_jacobian! against separate calls" begin
    t = Time("2020-10-20T12:00:00", UTC(), ISOT())
    sc = Spacecraft(; state = CartesianState([6578.137, 0, 0, 0, 7.7, 0.0]), time = t, mass = 1000.0,
                    drag = SphericalDrag(c_d = 2.2, drag_area = 10.0), srp = SphericalSRP(c_r = 1.8, srp_area = 10.0))
    fm = ForceModel(HarmonicGravity(earth; degree = 4, order = 0, model = Zonal()),
                    PointMassGravity(earth, (sun,); include_center = false),
                    AtmosphericDrag(earth; model = Exponential()), SolarRadiationPressure(earth))
    y = [6578.137, 120.0, 300.0, 0.0, 7.7, 0.3]
    cfg = JacobianConfig(partial_y = true)
    r1 = JacobianResult(cfg; n_state = 6, forces = fm, sc = sc, t_example = t)
    r2 = JacobianResult(cfg; n_state = 6, forces = fm, sc = sc, t_example = t)
    @test r1.plan.combined == Set([typeof(fm.forces[1]), typeof(fm.forces[3])])
    acc = zeros(6); eval_accel_and_jacobian!(acc, r1, fm, y, sc, t)
    ctx = AstroProp.ForceContext(); AstroProp._reset!(ctx, t)
    acc0 = zeros(6); AstroProp._eval_all!(fm, t, y, acc0, sc, (context = ctx,))
    eval_jacobian!(r2, fm, y, sc, t)
    @test acc ≈ acc0 rtol = 1e-14
    @test r1.partial_y ≈ r2.partial_y rtol = 1e-14
end

# A field that changes by the second, so that the epoch it is given shows in the result. The
# truth is its own formula at TT seconds past J2000.
struct _FastField <: AstroProp.AbstractGeopotential end
AstroProp.max_degree(::_FastField) = 0
AstroProp.max_order(::_FastField) = 0
AstroProp.geopotential_data(::_FastField, body, degree, order) = nothing
_fast_mu(tsec) = 3.986004415e14 * (1 + 1e-3 * sin(tsec / 100))
AstroProp.geopotential_accel(::_FastField, data, r, tsec, degree, order) = -_fast_mu(tsec) * r / norm(r)^3

@testset "a field is evaluated at TT with and without its Jacobian" begin
    t = Time("2020-10-20T12:00:00", UTC(), ISOT())
    y = [6878.137, 120.0, 300.0, 0.0, 7.7, 0.3]
    sc = Spacecraft(; state = CartesianState(y), time = t)
    f = HarmonicGravity(earth; degree = 0, order = 0, model = _FastField())
    tsec = (t.tt - Time("2000-01-01T12:00:00", TT(), ISOT())) * 86400
    r = y[1:3]; μ = _fast_mu(tsec) / 1e9
    truth  = -μ * r / norm(r)^3
    ∂truth = μ * (3 * r * r' / norm(r)^5 - I / norm(r)^3)

    plain = zeros(6); accel_eval!(f, t, y, plain, sc, nothing)
    both = zeros(6); A = zeros(6, 6); AstroProp.accel_and_jac!(both, A, f, t, y, sc, nothing)
    alone = zeros(6, 6); AstroProp.state_jac!(alone, f, t, y, sc)
    @test plain[4:6] ≈ truth rtol = 1e-9
    @test both[4:6] ≈ plain[4:6] rtol = 1e-14
    @test A[4:6, 1:3] ≈ ∂truth rtol = 1e-9
    @test alone[4:6, 1:3] ≈ A[4:6, 1:3] rtol = 1e-14
end

# An atmosphere that does not turn, so that a spacecraft at rest has exactly no airspeed.
struct _StillAxes <: AstroUniverse.AbstractOrientationModel end
AstroProp.body_fixed_rotation(::_StillAxes, ::Integer, ::Time) = Matrix(1.0I, 6, 6)

@testset "drag partials with no airspeed are zero" begin
    t = Time("2020-10-20T12:00:00", UTC(), ISOT())
    drag = AtmosphericDrag(earth; model = Exponential())
    still = AtmosphericDrag(drag.central_body, drag.model, _StillAxes(), drag.dependencies, drag.num_funs)
    partials(v) = (y = [6578.137, 120.0, 300.0, v, 0.0, 0.0];
        sc = Spacecraft(; state = CartesianState([6578.137, 0, 0, 0, 7.7, 0.0]), time = t, mass = 1000.0,
                        drag = SphericalDrag(c_d = 2.2, drag_area = 10.0));
        acc = zeros(6); A = zeros(6, 6); AstroProp.accel_and_jac!(acc, A, still, t, y, sc, nothing);
        (acc[4:6], A[4:6, :]))
    acc, A = partials(0.0)
    @test iszero(acc) && iszero(A)
    # And it is the limit: the partials fall with the airspeed.
    @test norm(partials(1e-9)[2]) ≈ 1e-3 * norm(partials(1e-6)[2]) rtol = 1e-6
end

# Density models that take plain numbers only, as a wrapped table does, so ForwardDiff cannot pass
# through them and the gradient is by differences. Truth: the exponential's own derivative, -ρ r̂ / H.
struct _PlainDensity <: AbstractDensityModel end
AstroProp.density(::_PlainDensity, jd, r::AbstractVector{Float64}, body_axes) = 1e-11 * exp(-(norm(r) - 6578.137) / 50.0)
struct _FailingDensity <: AbstractDensityModel end
AstroProp.density(::_FailingDensity, jd, r, body_axes) = error("no table for this date")

@testset "the gradient of a density model that ForwardDiff cannot pass through" begin
    t = Time("2020-10-20T12:00:00", UTC(), ISOT())
    R = Matrix(1.0I, 3, 3)
    for r in (SVector(6578.137, 120.0, 300.0), SVector(-3000.0, 4500.0, 3600.0), SVector(0.0, 0.0, 6700.0))
        ρ, ∇ρ = density_gradient(_PlainDensity(), t.utc.jd, r, R)
        @test ρ == AstroProp.density(_PlainDensity(), t.utc.jd, r, R)
        @test norm(∇ρ + ρ * r / norm(r) / 50.0) < 1e-8 * norm(∇ρ)
    end
    # An error of the model's own is not taken for that, and reaches the user.
    @test_throws "no table for this date" density_gradient(_FailingDensity(), t.utc.jd, SVector(6578.137, 0.0, 0.0), R)
end

# A force of the user's own with a vector parameter and no partial, so the partial is by differences.
# The acceleration is cubic in the parameter: aᵢ = cᵢ³ + c₁c₂, with a derivative known exactly.
mutable struct _VectorForce <: AstroProp.OrbitODE
    c::Vector{Float64}
end
struct _Coefficients <: AstroProp.AbstractVarTag end
AstroProp.get_field(f::_VectorForce, ::_Coefficients) = f.c
AstroProp.set_field!(f::_VectorForce, ::_Coefficients, v) = (f.c = v; nothing)
function AstroProp.accel_eval!(f::_VectorForce, t::Time, y::AbstractVector, dy::AbstractVector, ::Spacecraft,
                               params; jac::Dict = Dict())
    dy[1:3] .= y[4:6]
    dy[4:6] .+= f.c .^ 3 .+ f.c[1] * f.c[2]
    return dy
end

@testset "a vector parameter's partial has a column for each component" begin
    t = Time("2020-10-20T12:00:00", UTC(), ISOT())
    y = [6878.137, 0.0, 0.0, 0.0, 7.6, 0.0]
    sc = Spacecraft(; state = CartesianState(y), time = t)
    c = [0.5, -2.0, 3.0]
    f, other = _VectorForce(copy(c)), _VectorForce([1.0, 1.0, 1.0])
    v = ModelVariable(f, _Coefficients())
    B = eval_jacobian(JacobianConfig(partial_p = [v]), ForceModel(PointMassGravity(earth), f, other), y, sc, t).partial_p[v]
    truth = zeros(6, 3)
    truth[4:6, :] = Diagonal(3 .* c .^ 2)
    truth[4:6, 1] .+= c[2]
    truth[4:6, 2] .+= c[1]
    @test size(B) == (6, 3)
    @test all(isapprox(B[:, j], truth[:, j]; rtol = 1e-8, atol = 1e-8) for j in 1:3)
    @test f.c == c && other.c == [1.0, 1.0, 1.0]              # put back
end

# Beyond the tip of the Earth's shadow the Earth fits inside the Sun's disk. The light lost is the
# ratio of the two disks' areas, from their apparent radii, wherever the Earth sits on the Sun.
@testset "sunlight when the Earth is inside the Sun's disk" begin
    t = Time("2020-10-20T12:00:00", UTC(), ISOT())
    rs = AstroProp.force_position(nothing, earth, sun, t); ŝ = rs / norm(rs)
    n̂ = normalize(cross(ŝ, SVector(0.0, 0.0, 1.0)))
    craft(y) = Spacecraft(; state = CartesianState(y), time = t, mass = 1000.0, srp = SphericalSRP(c_r = 1.8, srp_area = 10.0))
    f, sunlit = SolarRadiationPressure(earth), SolarRadiationPressure(sun)
    for d in (1.6e6, 3.0e6), off in (0.0, 1e-4)                # km behind the Earth; rad off the line
        r = d * (-cos(off) * ŝ + sin(off) * n̂)
        a = asin(sun.equatorial_radius / norm(r - rs)); b = asin(earth.equatorial_radius / d)
        @test off + b < a                                      # the Earth is inside the disk
        y = [r; 0.0; 1.0; 0.0]
        dy = zeros(6); accel_eval!(f, t, y, dy, craft(y), nothing)
        # The same push in full sunlight, from the force about the Sun, which has no shadow.
        ys = [r - rs; 0.0; 1.0; 0.0]
        full = zeros(6); accel_eval!(sunlit, t, ys, full, craft(ys), nothing)
        @test dy[4:6] ≈ full[4:6] * (1 - (b / a)^2) rtol = 1e-12
        A = zeros(6, 6); AstroProp.state_jac!(A, f, t, y, craft(y))
        B = zeros(6, 6); AstroProp._state_jac_ad!(B, f, t, y, craft(y))
        @test A[4:6, 1:3] ≈ B[4:6, 1:3] rtol = 1e-12
    end
end
