# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: MIT

using Test
using AstroEpochs

@testset "Time Arithmetic Tests" begin
    # Construct a base time
    t0 = Time("2025-07-31T12:00:00", TT(), ISOT())
    
    # Scalar addition
    t1 = t0 + 0.25  # add 6 hours
    @test isapprox(t1.jd - t0.jd, 0.25; atol=1e-12)

    # Scalar subtraction
    t2 = t1 - 0.5  # subtract 12 hours
    @test isapprox(t2.jd - t0.jd, -0.25; atol=1e-12)

    # Commutative addition
    t3 = 1.0 + t0
    @test isapprox(t3.jd - t0.jd, 1.0; atol=1e-12)

    # Difference between times
    dt = t1 - t0
    @test isapprox(dt, 0.25; atol=1e-12)

    # Rebalancing test near day boundaries
    t4 = Time(t0.jd1, 0.499999999, TT(), JD())
    t5 = t4 + 1e-6
    @test abs(t5.jd2) < 0.5  # Should rebalance so jd2 is still within [-0.5, 0.5]

    # Time scale mismatch should error on subtraction, and say how to convert
    t6 = Time(t0.jd1, t0.jd2, TDB(), JD())
    @test_throws ArgumentError t6 - t0
    @test occursin("t1.tdb", sprint(showerror, try t6 - t0 catch e e end))

    # The format only sets how a time displays, so times in different formats subtract
    t7 = AstroEpochs._time_jd(t0.jd1, t0.jd2 + 0.25, :tt, :mjd)
    @test t7 - t0 ≈ 0.25 atol = 1e-12
    @test Time("2024-01-02T12:00:00", TT(), ISOT()) - Time(2460311.0, 0.0, TT(), JD()) ≈ 1.0 atol = 1e-12
end

# Unit test for _rebalance function.  while jd2 <= half
@test begin
    jd1, jd2 = AstroEpochs._rebalance(0.0, -1.2)
    jd1 == -1.0 && -0.5 <= jd2 < 0.5
end

# Unit test for _rebalance function.  while jd2 >= half
@test begin
    jd1, jd2 = AstroEpochs._rebalance(0.0, 1.2)
    jd1 == 1.0 && 0.5 >= jd2 < 0.5
end

@test begin
    # Heterogeneous _rebalance fallback (promote then rebalance)
    jd1b, jd2b = AstroEpochs._rebalance(1.0, big(0.75))
    (jd1b == big(2.0)) && (jd2b == big(-0.25))
end

@testset "Time == and isequal tests" begin
    # Equality across numeric types and split variants
    a = Time(2451545.0, 0.25, TT(), JD())
    b = Time(big(2451545.0), big(0.25), TT(), JD())  # different T, same value
    @test a == b

    # Same value but different split (still equal by jd sum)
    c = Time(a.jd1 + 0.75, a.jd2 - 0.75, TT(), JD())
    @test a == c

    # A different scale is a different time; the format only sets how a time displays
    d = Time(a.jd1, a.jd2, TAI(), JD())
    e = Time(a.mjd, TT(), MJD())
    @test a != d
    @test a == e
    @test Time(a, ISOT()) == a

    # Written separately, the same nominal instant differs by how each float rounded
    @test Time(2460000.123, TT(), JD()) != Time(59999.623, TT(), MJD())
    @test abs(Time(2460000.123, TT(), JD()) - Time(59999.623, TT(), MJD())) * 86400 < 1e-4

    # Equal times hash alike, so they are one key: across formats, numeric types and signs of zero
    for other in (e, b, Time(a, ISOT()), Time(2451545.0f0, 0.25f0, TT(), JD()))
        @test a == other && isequal(a, other) && hash(a) == hash(other)
    end
    @test length(Set([a, e, b])) == 1
    @test a != d && hash(a) != hash(d)
    z = Time(2451545.0, 0.0, TT(), JD())
    @test hash(z) == hash(Time(2451545.0, -0.0, TT(), JD()))
end

@testset "times — every so many days, the last at the stop" begin
    t0 = Time("2011-02-07T00:00:00", UTC(), ISOT())
    weekly = times(t0, t0 + 35; every = 7)
    @test length(weekly) == 6 && weekly[1] == t0 && weekly[end] == t0 + 35
    @test all(k -> weekly[k] == t0 + 7 * (k - 1), 1:6)           # whole multiples of every, no drift
    short = times(t0, t0 + 4.34; every = 1)
    @test length(short) == 6 && short[end] == t0 + 4.34 && short[5] == t0 + 4   # the last step shorter
    @test length(times(t0, t0 + 0.5; every = 1)) == 2                          # a span shorter than every
    @test length(times(t0, t0 + 35 + 1e-7 / 86400; every = 7)) == 6             # no sliver under a microsecond
    @test_throws ArgumentError times(t0, t0; every = 1)
    @test_throws ArgumentError times(t0, t0 + 1; every = 0)
end
