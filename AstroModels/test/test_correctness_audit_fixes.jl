# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Input checks, copy semantics, differentiation and error messages, each pinned at the case the
# 2026-11-05 production reviews reproduced.

using Test
using ForwardDiff
using LinearAlgebra: norm
using AstroStates, AstroEpochs, AstroFrames, AstroUniverse, AstroModels

const _AF_T = Time("2020-06-01T00:00:00", UTC(), ISOT())
_af_msg(f) = try f(); "" catch e; sprint(showerror, e) end

@testset "constructors refuse invalid values" begin
    station(; kw...) = GroundStation(; name = "S", body = earth, latitude = 10.0, longitude = 20.0,
                                     altitude = 0.1, kw...)
    @test_throws ArgumentError station(longitude = NaN)
    @test_throws ArgumentError station(altitude = Inf)
    @test_throws ArgumentError GroundStation(name = "S", body = moon, latitude = 0.0, longitude = 0.0, altitude = 0.0)
    @test_throws ArgumentError Spacecraft(mass = -5.0)
    @test_throws ArgumentError Spacecraft(mass = NaN)
    @test total_mass(Spacecraft(mass = 0.0)) == 0.0
    @test_throws ArgumentError SphericalDrag(c_d = 2.2, drag_area = -4.0)
    @test_throws ArgumentError SphericalDrag(c_d = NaN, drag_area = 4.0)
    @test_throws ArgumentError SphericalSRP(c_r = 1.8, srp_area = 0.0)
    @test SphericalDrag(c_d = -0.1, drag_area = 4.0).c_d == -0.1   # an estimator's iterate
    @test_throws ArgumentError CADModel(scale = NaN)
    @test_throws ArgumentError CADModel("", -1.0, false)

end

@testset "copies own their state" begin
    truth = Spacecraft(state = CartesianState([7000.0, 0.0, 0.0, 0.0, 7.5, 0.0]), tracking_ids = ["236"])
    guess = Spacecraft(truth)
    set_posvel!(guess, [7001.0, 0.0, 0.0, 0.0, 7.5, 0.0])
    @test to_posvel(truth)[1] == 7000.0

    os = OrbitState(CartesianState([7000.0, 0.0, 0.0, 0.0, 7.5, 0.0]))
    a = Spacecraft(state = os); b = Spacecraft(state = os)
    set_posvel!(a, [7000.0, 99.0, 0.0, 0.0, 7.5, 0.0])
    @test to_posvel(b)[2] == 0.0

    dual = promote(truth, ForwardDiff.Dual{Nothing,Float64,1})
    push!(dual.tracking_ids, "other")
    @test truth.tracking_ids == ["236"]

    pair = deepcopy((truth, truth))
    @test pair[1] === pair[2]
    @test pair[1] !== truth
end

@testset "elevation differentiates through the position" begin
    gs = GroundStation(name = "S", body = earth, latitude = 30.0, longitude = 40.0, altitude = 0.2)
    r_gs, _ = get_state(gs, _AF_T)
    r = r_gs + [300.0, -200.0, 500.0]
    g = ForwardDiff.gradient(x -> elevation(gs, x, _AF_T), collect(r))
    h = 1e-3
    fd = [(elevation(gs, r + h * e, _AF_T) - elevation(gs, r - h * e, _AF_T)) / 2h
          for e in ([1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0])]
    @test g ≈ fd rtol = 1e-6
end

@testset "a station's position and elevations differentiate through its coordinates" begin
    station(c) = GroundStation(name = "S", body = earth, latitude = c[1], longitude = c[2], altitude = c[3])
    c0 = [30.0, 40.0, 0.2]
    @test station(c0) isa GroundStation{<:Any, <:Any, Float64}
    @test station([30, 40, 0]).latitude isa Float64             # integers are taken as Float64

    position(c) = collect(get_state(station(c), _AF_T)[1])
    J = ForwardDiff.jacobian(position, c0)
    h = [1e-6, 1e-6, 1e-6]                                        # degrees, degrees, km
    fd = reduce(hcat, [(position(c0 + h[i] * e) - position(c0 - h[i] * e)) / 2h[i]
                       for (i, e) in enumerate(([1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]))])
    @test J ≈ fd rtol = 1e-6

    r = get_state(station(c0), _AF_T)[1] + [300.0, -200.0, 500.0]
    g = ForwardDiff.gradient(c -> elevation(station(c), r, _AF_T), c0)
    fde = [(elevation(station(c0 + h[i] * e), r, _AF_T) - elevation(station(c0 - h[i] * e), r, _AF_T)) / 2h[i]
           for (i, e) in enumerate(([1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]))]
    @test g ≈ fde rtol = 1e-5
end
