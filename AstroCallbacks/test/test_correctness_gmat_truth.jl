# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# =============================================================================
# Every reader in four Earth coordinate systems, against GMAT R2026A.
#
# Truth: **external reference**. The numbers come from truth/readers_truth.script, run in GMAT
# R2026A, and are written here so the test does not depend on GMAT being installed. Regenerating
# them is a deliberate act.
#
# The readers are plumbing over AstroStates and AstroFrames, which have their own truth tests.
# What this file checks is the plumbing: that each reader returns the element it names, read in
# the coordinate system it was given, in the units it declares. A reader that returned the RAAN
# for the argument of periapsis, ignored its frame, or dropped the rotating-frame velocity term
# passes a self-consistency test and fails here.
#
# The table runs under the FK5 theory, which is GMAT's. Each tolerance is set just above the
# measured agreement, and each residual is explained:
#
#   MJ2000Eq   identical to rounding. GMAT's input frame.
#   MJ2000Ec   0.1 mm, 1e-4 mm/s, 2e-9 deg: the obliquity each program uses.
#   TOD        3.8 m, 4.2 mm/s, 3.2e-5 deg. GMAT's TODEq applies IAU-1976 precession and IAU-1980
#              nutation to the MJ2000Eq vector directly. AstroFrames starts the FK5 chain at the
#              ICRF and applies the IERS celestial pole offsets. Reproducing GMAT's convention
#              with SatelliteToolboxTransformations (no bias, no offsets) reaches its vector to
#              1 µm, so the difference is that convention and not the reader.
#   EarthFixed 0.72 m, 1.04 mm/s, 6.8e-6 deg: the same convention difference carried through,
#              with Earth orientation data from different files.
#
# Mean semi-major axis: GMAT's BrouwerLongSMA depends on the coordinate system it is read in.
# AstroCallbacks measures it from Earth's true equator of date, so GMAT's TOD value is the truth.
# They agree to 0.14 mm. The MJ2000Eq value is 4.4 m away, so a reader on the wrong equator fails.
# =============================================================================

using Test
using LinearAlgebra
using AstroCallbacks
using AstroModels
using AstroStates
using AstroEpochs
using AstroFrames
using AstroUniverse
using EpicycleBase: unit

const _G_EPOCH = Time("2020-06-15T12:00:00", UTC(), ISOT())
_g_ell() = Spacecraft(CartesianState([-4170.0, -5614.6, 1399.2, 4.2668, -5.2225, -4.0582]),
                      _G_EPOCH; coord_sys = EarthMJ2000Eq)
_g_hyp() = Spacecraft(CartesianState([7000.0, 300.0, 1200.0, -0.4, 11.4, 2.9]),
                      _G_EPOCH; coord_sys = EarthMJ2000Eq)

# GMAT, per coordinate system: Cartesian state (km, km/s), VMAG (km/s), INC, RAAN, AOP and the
# hyperbola's OutgoingRHA (deg). Tolerances: position km, velocity km/s, angle deg.
const _G_TRUTH = (
    (name = "MJ2000Eq", cs = () -> EarthMJ2000Eq,
     x = [-4170.0, -5614.6, 1399.2, 4.2668, -5.2225, -4.0582],
     vmag = 7.87077351535413, inc = 35.00022373328921, raan = 70.00030905235012,
     aop = 110.0048285261916, rla = 132.496354891985,
     tol_r = 1e-9, tol_v = 1e-12, tol_a = 1e-9),
    (name = "MJ2000Ec", cs = () -> EarthMJ2000Ec,
     x = [-4170.0, -4594.7249891819, 3517.100520853419, 4.2668, -6.405809323327276, -1.645934507558959],
     vmag = 7.870773515354129, inc = 33.94352595158342, raan = 105.1419478301272,
     aop = 67.98233649055125, rla = 133.5889194925206,
     tol_r = 2e-7, tol_v = 2e-10, tol_a = 5e-9),
    (name = "TOD", cs = () -> CoordinateSystem(earth, TODEq()),
     x = [-4147.437570992046, -5633.297833388911, 1391.082641347888, 4.298160653423001, -5.203249452909136, -4.049825410825405],
     vmag = 7.870773515354131, inc = 34.89493415386823, raan = 70.20353182545084,
     aop = 110.0712073607074, rla = 132.7607991377772,
     tol_r = 4e-3, tol_v = 5e-6, tol_a = 4e-5),
    (name = "EarthFixed", cs = () -> CoordinateSystem(earth, ITRF()),
     x = [-6021.930714312492, 3559.71923930612, 1391.094248903981, -4.484909348373327, -4.360640720722805, -4.049831728552233],
     vmag = 7.45189481863108, inc = 36.93608559954205, raan = 344.7493128073871,
     aop = 61.45270625524746, rla = 57.03470884399766,
     tol_r = 1e-3, tol_v = 1.5e-6, tol_a = 1e-5),
)

# GMAT's Earth-centered values, which do not depend on the axes: RMAG, SMA, ECC, TA.
const _G_RMAG = 7132.348407081639
const _G_SMA  = 8000.25126783415
const _G_ECC  = 0.1500199136178171
const _G_TA   = 49.99508318201966
const _G_MEAN_SMA_TOD = 7996.299602052949

_angle_diff(a, b) = rad2deg(rem2pi(deg2rad(a - b), RoundNearest))

@testset "every reader agrees with GMAT in four Earth coordinate systems" begin
    @test gravitational_parameter(earth) == 398600.4418    # the value the GMAT script sets
    theory = frame_theory()
    try
        set_frame_theory!(FK5())
        ell, hyp = _g_ell(), _g_hyp()
        for row in _G_TRUTH
            @testset "$(row.name)" begin
                cs = row.cs()
                r, v = row.x[1:3], row.x[4:6]
                @test position_vector(ell, cs) ≈ r atol = row.tol_r
                @test velocity_vector(ell, cs) ≈ v atol = row.tol_v
                @test position_x(ell, cs) ≈ r[1] atol = row.tol_r
                @test position_y(ell, cs) ≈ r[2] atol = row.tol_r
                @test position_z(ell, cs) ≈ r[3] atol = row.tol_r
                @test position_magnitude(ell, cs) ≈ _G_RMAG atol = row.tol_r
                @test velocity_magnitude(ell, cs) ≈ row.vmag atol = row.tol_v
                @test position_dot_velocity(ell, cs) ≈ dot(r, v) atol = 10 * row.tol_r * norm(v)
                @test abs(_angle_diff(rad2deg(inclination(ell, cs)), row.inc)) < row.tol_a
                @test abs(_angle_diff(rad2deg(raan(ell, cs)), row.raan)) < row.tol_a
                @test abs(_angle_diff(rad2deg(argument_of_periapsis(ell, cs)), row.aop)) < row.tol_a
                @test abs(_angle_diff(rad2deg(outgoing_rla(hyp, cs)), row.rla)) < row.tol_a
            end
        end

        # GMAT reads these about the Earth with no axes; in an inertial frame the axes do not
        # change them, so each inertial row must give the same numbers.
        for row in _G_TRUTH[1:3]
            cs = row.cs()
            @test semi_major_axis(ell, cs) ≈ _G_SMA rtol = 1e-13
            @test eccentricity(ell, cs)    ≈ _G_ECC rtol = 1e-11
            @test abs(_angle_diff(rad2deg(true_anomaly(ell, cs)), _G_TA)) < 1e-9
        end

        @test mean_long_sma(ell) ≈ _G_MEAN_SMA_TOD atol = 1e-6
    finally
        set_frame_theory!(theory)
    end
end

# The units each quantity declares are the ones the documentation's quantity table states, and
# every discoverable quantity is in the table. A reader that returned degrees, or metres, would
# fail the truth table above; this catches a declared unit that disagrees with the page.
@testset "declared units match the documentation's quantity table" begin
    page  = read(joinpath(@__DIR__, "..", "docs", "src", "index.md"), String)
    rows  = filter(l -> startswith(l, "| `"), split(page, '\n'))
    seen  = Set{Symbol}()
    for row in rows
        cells = strip.(split(strip(row, '|'), '|'))
        names = Symbol.(getindex.(eachmatch(r"`([a-z_]+)`", cells[1]), 1))
        units = strip.(split(cells[3], ','))
        union!(seen, names)
        for (i, q) in enumerate(names)
            q in (:state, :epoch) && continue          # a mixed vector and a Time: no single unit
            expected = length(units) == length(names) ? units[i] : only(units)
            expected == "none" && (expected = "")
            @test unit(getfield(AstroCallbacks, q)) == expected
        end
    end
    for f in quantities()
        @test nameof(f) in seen
    end
end
