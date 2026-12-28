# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# =============================================================================
# Setting one Keplerian element changes that element and nothing else.
#
# An earlier setter rebuilt a `KeplerianState` positionally with RAAN and AOP
# in the wrong slots, so setting the semi-major axis also swapped them. The
# orbit it produced was valid, only rotated, so nothing else caught it.
#
# The test is written as the invariant rather than against known cases, so any
# future permutation error fails here, including in a setter not written yet.
# =============================================================================

using Test
using AstroCallbacks
using AstroModels
using AstroStates
using AstroEpochs
using AstroFrames
using AstroUniverse

const _ELEMENTS = (:sma, :ecc, :inc, :raan, :aop, :ta)

"""The subject's Keplerian elements, read straight from its state."""
function _elements(sat)
    cart = CartesianState(to_vector(AstroFrames.state_of(sat)))
    return KeplerianState(cart, get_gravparam(AstroFrames.frame_of(sat).origin))
end

"""A spacecraft whose six elements are all distinct, so a swap cannot hide."""
function _subject()
    return Spacecraft(CartesianState([7000.0, 1000.0, 2000.0, 1.5, 6.5, 1.0]),
                      Time(2458849.5, 0.0, TDB(), JD());
                      coord_sys = CoordinateSystem(earth, ICRF()))
end

@testset "setting one element leaves the others alone" begin
    settable = ((semi_major_axis!,       :sma,  8000.0),
                (eccentricity!,          :ecc,  0.20),
                (inclination!,           :inc,  deg2rad(35.0)),
                (raan!,                  :raan, deg2rad(200.0)),
                (argument_of_periapsis!, :aop,  deg2rad(40.0)),
                (true_anomaly!,          :ta,   deg2rad(120.0)))

    for (setter!, name, target) in settable
        @testset "$(name)" begin
            sat = _subject()
            before = _elements(sat)

            setter!(sat; to = target)
            after = _elements(sat)

            # The one asked for moved to the value asked for.
            @test getfield(after, name) ≈ target atol = 1e-9

            # Every other element is untouched.
            for other in _ELEMENTS
                other === name && continue
                @test getfield(after, other) ≈ getfield(before, other) atol = 1e-9
            end
        end
    end
end

@testset "the elements used are genuinely distinct" begin
    # The invariant above is only meaningful if no two elements start equal —
    # otherwise a swap between them would pass. Guards the fixture.
    k = _elements(_subject())
    values = [getfield(k, e) for e in _ELEMENTS]
    for i in eachindex(values), j in eachindex(values)
        i < j || continue
        @test !isapprox(values[i], values[j]; atol = 1e-6)
    end
end

@testset "reading an element round-trips through set" begin
    # Setting an element to the value it already has must be a no-op. A
    # permutation error shows up here too, and it needs no target value.
    for (setter!, name) in ((semi_major_axis!, :sma), (eccentricity!, :ecc), (inclination!, :inc),
                            (raan!, :raan), (argument_of_periapsis!, :aop), (true_anomaly!, :ta))
        sat = _subject()
        before = _elements(sat)

        setter!(sat; to = getfield(before, name))
        after = _elements(sat)

        for e in _ELEMENTS
            @test getfield(after, e) ≈ getfield(before, e) atol = 1e-9
        end
    end
end
