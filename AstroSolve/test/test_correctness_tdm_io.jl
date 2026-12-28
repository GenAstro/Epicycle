# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# CCSDS 503.0-B-2 tracking data message reading and writing.
#
# Three kinds of truth:
#
#   · The specification's own examples, annex E, read from `data/ccsds_tdm`. Each reads, its values
#     checked where it holds data Epicycle reads, and its one warning names what it did not use.
#   · One file for each departure from the specification: a departure that leaves the meaning clear
#     is read and noted in the warning; one that does not is an error naming the line, the
#     keyword and the section broken.
#   · A round trip: observations written and read back are the observations that went in. Epochs
#     are written to the microsecond and values to 16 significant digits (§4.3.5), so they come
#     back to that precision, and that is asserted rather than tolerated.
#
# No provider TDM is in the repository; the annex E examples stand in for one.

using AstroSolve
using AstroEpochs
using Logging
using Test

const _TDM = AstroSolve.TrackingDataIO

using AstroSolve.TrackingDataIO: TDMFile, TDMHeader,
                                 TDMSegmentMeta, CCSDS_KVN, read_records, write_records,
                                 ALLOWED_MODES, ALLOWED_TIME_SYSTEMS
using AstroSolve: AbstractObservation

# A kind of observation no TDM keyword carries, for the writer to refuse.
struct _TdmAngleTestObservation <: AbstractObservation
    epoch::Time
    value::Float64
    participants::Vector{String}
end

const _TDM_DIR = mktempdir()
_tdm_path(name) = joinpath(_TDM_DIR, name)
const _TDM_EXAMPLES = joinpath(@__DIR__, "data", "ccsds_tdm")

const _TDM_HDR = TDMHeader("2020-03-01T12:00:00", "GEN ASTRO")

_tdm_meta(p1; scale = "TT", p2 = "SAT-1") =
    TDMSegmentMeta(time_system = scale, participants = [p1, p2])

# Epochs survive to the microsecond, which is what the writer formats to. One microsecond in days.
const _TDM_US = 1 / 86_400_000_000

_tdm_epoch(iso; scale = TT()) = Time(iso, scale, ISOT())

# Compare epochs by their two-part Julian dates, which keeps microseconds.
_tdm_close(a::Time, b::Time; tol = _TDM_US) = abs((a.jd1 - b.jd1) + (a.jd2 - b.jd2)) <= tol

"""Write `text` to a scratch file and return the `TDMFile` for it, with the file's options."""
function _tdm_file(name, text; kwargs...)
    path = _tdm_path(name)
    open(io -> print(io, text), path, "w")
    return TDMFile(path; kwargs...)
end

_tdm_msg(f) = try; f(); ""; catch e; e isa ArgumentError || rethrow(); sprint(showerror, e); end

# A well-formed TDM with a comment in each place §4.5.2 allows, range and integrated Doppler. Every
# malformed file below changes one thing in it.
const _TDM_BASE = """
CCSDS_TDM_VERS = 2.0
COMMENT a well-formed message
CREATION_DATE = 2020-03-01T12:00:00
ORIGINATOR = GEN ASTRO

META_START
COMMENT the metadata
TIME_SYSTEM = UTC
START_TIME = 2020-03-01T00:00:00
STOP_TIME = 2020-03-01T00:01:00
PARTICIPANT_1 = DSS-14
PARTICIPANT_2 = SAT-1
MODE = SEQUENTIAL
PATH = 1,2,1
INTEGRATION_INTERVAL = 10.0
INTEGRATION_REF = MIDDLE
RANGE_UNITS = km
META_STOP

DATA_START
COMMENT the data
RANGE = 2020-03-01T00:00:00 42164.0
DOPPLER_INTEGRATED = 2020-03-01T00:00:00 -1.5
RANGE = 2020-03-01T00:01:00 42165.0
DATA_STOP
"""

_tdm_base(pairs...) = replace(_TDM_BASE, pairs...)

# Read a file, collecting the warnings: the observations, header and metadata, the text of the
# warnings, and how many there were (a read gives at most one).
function _tdm_read(file)
    logs, (obs, header, metas) = Test.collect_test_logs(min_level = Logging.Warn) do
        _TDM._read_tdm(file)
    end
    return obs, header, metas, join((string(l.message) for l in logs), "\n"), length(logs)
end
_tdm_read(name::AbstractString, text::AbstractString; kwargs...) = _tdm_read(_tdm_file(name, text; kwargs...))

# =============================================================================
# The specification's examples
# =============================================================================

@testset "TDM — the specification's annex E examples read, and say what they did not use" begin
    # Every annex E example reads. What a reader of Epicycle cannot use (frequency, phase, angles,
    # media, weather, clocks, differenced data, range units, n-way paths) is named in one warning per
    # file, with the count and the reason.
    expected = Dict(
        "e01.tdm" => (0, ["RECEIVE_FREQ_1 (30 records): received frequency", "DATA_QUALITY = DEGRADED (1 segment)"]),
        "e02.tdm" => (0, ["RECEIVE_FREQ_1 (41 records)", "FREQ_OFFSET (1 segment)"]),
        "e03.tdm" => (0, ["TRANSMIT_FREQ_1 (17 records): transmitted frequency", "TRANSMIT_FREQ_RATE_1 (16 records)"]),
        "e04.tdm" => (0, ["RANGE (11 records): range in range units", "PR_N0 (11 records): signal strength"]),
        "e05.tdm" => (0, ["RECEIVE_FREQ_3 (14 records)"]),
        "e06.tdm" => (0, ["RANGE (8 records): 4-leg RANGE (PATH = 1,2,3,2,1)", "ANGLE_1 (8 records): angles"]),
        "e07.tdm" => (0, ["TRANSMIT_BAND (3 segments)", "RECEIVE_FREQ_1 (3 records)"]),
        "e08.tdm" => (13, ["ANGLE_1 (9 records): angles", "ANGLE_TYPE (2 segments)"]),
        "e09.tdm" => (41, ["RANGE_MODE (1 segment)", "TRANSMIT_BAND (1 segment)"]),
        "e10.tdm" => (0, ["RECEIVE_FREQ (19 records): differenced data (MODE = SINGLE_DIFF)", "PATH_1 (1 segment)"]),
        "e11.tdm" => (0, ["DOR (2 records): differenced data", "VLBI_DELAY (1 record)", "CLOCK_BIAS (1 record): clock bias"]),
        "e12.tdm" => (0, ["ANGLE_1 (7 records)", "CORRECTION_ANGLE_1 (1 segment)"]),
        "e13.tdm" => (0, ["STEC (10 records): line-of-sight ionosphere", "TROPO_DRY (7 records)"]),
        "e14.tdm" => (0, ["PRESSURE (13 records): weather"]),
        "e15.tdm" => (0, ["CLOCK_DRIFT (9 records): clock drift"]),
        "e16.tdm" => (0, ["MAG (6 records): optical magnitude", "REFERENCE_FRAME (2 segments)"]),
        "e17.tdm" => (3, ["RCS records repeating an epoch with another value", "EPHEMERIS_NAME (1 segment)", "CARRIER_POWER (3 records)"]),
        "e18.tdm" => (0, ["TRANSMIT_PHASE_CT_1 (10 records): transmitted phase counts", "MESSAGE_ID (1 line)"]),
        "e19.tdm" => (0, ["RANGE (8 records): range in range units", "TURNAROUND_NUMERATOR (1 segment)"]),
        "e20.tdm" => (0, ["RECEIVE_FREQ_1 (16 records)"]),
        "e22.tdm" => (0, ["MAG (3 records)", "TRACK_ID (1 segment)"]),
    )
    files = sort(filter(endswith(".tdm"), readdir(_TDM_EXAMPLES)))
    @test files == sort(collect(keys(expected)))
    for f in files
        obs, _, _, warning, nwarn = _tdm_read(TDMFile(joinpath(_TDM_EXAMPLES, f)))
        n, says = expected[f]
        ok = length(obs) == n && nwarn == 1 && occursin("$f: read $n observation", warning) && all(s -> occursin(s, warning), says)
        ok || @info "TDM annex example $f" length(obs) warning
        @test ok
    end

    # E-17, radar range with a range correction not yet applied (CORRECTIONS_APPLIED = NO): the
    # values are the file's, and the correction is carried on each observation for the model to
    # take out of its computed value. Its last RCS record repeats an epoch, which the reader notes
    # and leaves.
    obs17, _, metas17, _, _ = _tdm_read(TDMFile(joinpath(_TDM_EXAMPLES, "e17.tdm")))
    @test [o.value for o in obs17] == [2808.2696, 2803.1731, 2799.8754]
    @test all(o -> AstroSolve.value_correction(o) == -1.48, obs17)
    @test metas17[1].corrections_applied == "NO" && metas17[1].correction_range == -1.48
    @test occursin("correction -1.48 km not applied", sprint(show, obs17[1]))

    # E-19, DSN range in range units: the delays its metadata gives are read, one per participant.
    _, _, metas, _, _ = _tdm_read(TDMFile(joinpath(_TDM_EXAMPLES, "e19.tdm")))
    @test metas[1].transmit_delays == [2.1e-7, 0.0] && metas[1].receive_delays == [2.1e-7, 0.0]
    @test metas[1].range_units == "RU" && metas[1].range_modulus == 262144.0
end

@testset "TDM — example E-9, range in km tagged at transmission and ambiguous by 1e7 km" begin
    obs, header, metas, _, _ = _tdm_read(TDMFile(joinpath(_TDM_EXAMPLES, "e09.tdm")))
    @test length(obs) == 41
    @test header.creation_date == "2005-09-17T23:59:59" && header.originator == "JAXA"
    @test metas[1].participants == ["yyyy-nnnA", "USC1"] && metas[1].path == "2,1,2"
    @test metas[1].data_quality == "VALIDATED"
    @test all(o -> o isa TwoWayRangeObservation && AstroSolve.timetag(o) === :transmit, obs)
    @test all(o -> AstroSolve.range_modulus(o) == 1.0e7 && AstroSolve.signal_delay(o) == 0.0, obs)
    @test obs[1].participants == ["USC1", "yyyy-nnnA", "USC1"]
    @test obs[1].value == 3198.03679519614 && obs[end].value == 3270.46440460551   # CORRECTION_RANGE = 0.0, applied
    @test _tdm_close(obs[1].epoch, Time("2005-09-17T00:41:38.000000", UTC(), ISOT()))
    @test _tdm_close(obs[end].epoch, Time("2005-09-17T00:42:58.000000", UTC(), ISOT()))
end

@testset "TDM — example E-8, integrated Doppler and range beside angles" begin
    obs, _, metas, _, _ = _tdm_read(TDMFile(joinpath(_TDM_EXAMPLES, "e08.tdm")))
    doppler = filter(o -> o isa TwoWayDopplerObservation, obs)
    range = filter(o -> o isa TwoWayRangeObservation, obs)
    @test length(doppler) == 9 && length(range) == 4
    @test all(o -> o.count_time == 1.0 && AstroSolve.integration_ref(o) === :end, doppler)
    @test [o.value for o in doppler[1:5]] == [-1.498776048, -2.201305217, 2.248620597, 1.547592295, 0.929545817]
    @test [o.value for o in range] == [4.00165248953670E+04, 3.57238793591890E+04, 2.90270197047210E+04, 2.81439006334980E+04]
    @test all(o -> AstroSolve.range_modulus(o) == 1.0e7 && o.participants == ["WHM1", "SAT", "WHM1"], range)
    @test [m.participants[1] for m in metas] == ["HBSTK", "WHM1"]
end

# =============================================================================
# What the reader reads and carries
# =============================================================================

@testset "TDM — the reader reads the forms the specification allows, with no warning" begin
    obs, header, metas, warning, nwarn = _tdm_read("base.tdm", _TDM_BASE)
    @test nwarn == 0
    @test length(obs) == 3
    @test obs[1] isa TwoWayRangeObservation && obs[2] isa TwoWayDopplerObservation
    @test obs[2].count_time == 10.0 && AstroSolve.integration_ref(obs[2]) === :middle
    @test all(o -> AstroSolve.timetag(o) === :receive, obs)          # §3.4.9: received data at reception
    @test metas[1].data_quality == "RAW"                               # the specification's default
    @test header.originator == "GEN ASTRO"

    # Day-of-year epochs, the Z of UTC and epochs without seconds (§4.3.9) are the same instants.
    doy = _tdm_base("RANGE = 2020-03-01T00:00:00 " => "RANGE = 2020-061T00:00:00Z ",
                    "RANGE = 2020-03-01T00:01:00 " => "RANGE = 2020-061T00:01 ")
    again, _, _, _, n = _tdm_read("doy.tdm", doy)
    @test n == 0 && _tdm_close(again[1].epoch, obs[1].epoch) && _tdm_close(again[3].epoch, obs[3].epoch)

    # Text values are not case sensitive (§4.3.7).
    lower = _tdm_base("MODE = SEQUENTIAL" => "MODE = sequential", "RANGE_UNITS = km" => "RANGE_UNITS = KM",
                      "INTEGRATION_REF = MIDDLE" => "INTEGRATION_REF = middle")
    o, _, _, _, n = _tdm_read("lower.tdm", lower)
    @test length(o) == 3 && n == 0

    # RANGE_UNITS defaults to km (§3.5.2.7), and START_TIME, STOP_TIME and the comments are optional.
    bare = _tdm_base("RANGE_UNITS = km\n" => "", "START_TIME = 2020-03-01T00:00:00\n" => "",
                     "STOP_TIME = 2020-03-01T00:01:00\n" => "", "COMMENT the metadata\n" => "")
    o, _, _, _, n = _tdm_read("bare.tdm", bare)
    @test [x.value for x in o] == [42164.0, -1.5, 42165.0] && n == 0

    # Seconds of light time are c times that many km.
    secs = _tdm_base("RANGE_UNITS = km" => "RANGE_UNITS = s", "42164.0" => "0.25")
    @test first(_tdm_read("range_s.tdm", secs))[1].value == 299792.458 * 0.25

    # Instantaneous Doppler has a count of zero.
    inst = _tdm_base("DOPPLER_INTEGRATED" => "DOPPLER_INSTANTANEOUS")
    @test first(_tdm_read("inst.tdm", inst))[2].count_time == 0.0

    # Two-way values defined as half the round trip, which the ICD may say (§3.5.2.3, §3.5.2.7), are
    # held as the round trip.
    half, _, _, _, _ = _tdm_read("half.tdm", _TDM_BASE; two_way = :half)
    @test [o.value for o in half] == [2 * 42164.0, 2 * -1.5, 2 * 42165.0]
    @test occursin("two_way", _tdm_msg(() -> _tdm_file("half.tdm", _TDM_BASE; two_way = :third)))

    # Transmission time tags are kept as the file gives them, and the epoch is not moved.
    tx = _tdm_base("PATH = 1,2,1\n" => "PATH = 1,2,1\nTIMETAG_REF = TRANSMIT\n", "INTEGRATION_REF = MIDDLE" => "INTEGRATION_REF = START")
    tagged, _, _, _, _ = _tdm_read("tx.tdm", tx)
    @test all(o -> AstroSolve.timetag(o) === :transmit, tagged)
    @test AstroSolve.integration_ref(tagged[2]) === :start
    @test tagged[1].epoch.jd == obs[1].epoch.jd
    @test occursin("tagged at transmission", sprint(show, tagged[1]))

    # A three-way segment names its receiver.
    three = _tdm_base("PARTICIPANT_2 = SAT-1\n" => "PARTICIPANT_2 = SAT-1\nPARTICIPANT_3 = DSS-34\n", "PATH = 1,2,1" => "PATH = 1,2,3")
    @test first(_tdm_read("three.tdm", three))[1].participants == ["DSS-14", "SAT-1", "DSS-34"]

    # Participants may be numbered with gaps (§3.3.1.9); the path names them by number.
    gap = _tdm_base("PARTICIPANT_2 = SAT-1" => "PARTICIPANT_3 = SAT-1", "PATH = 1,2,1" => "PATH = 1,3,1")
    o, _, m, _, n = _tdm_read("gap.tdm", gap)
    @test n == 0 && m[1].participants == ["DSS-14", "", "SAT-1"] && o[1].participants == ["DSS-14", "SAT-1", "DSS-14"]

    # Each segment's epochs are in its own time scale; START_TIME and STOP_TIME stay UTC (§4.3.10).
    tt = _tdm_base("TIME_SYSTEM = UTC" => "TIME_SYSTEM = TT", "START_TIME = 2020-03-01T00:00:00" => "START_TIME = 2020-02-29T23:58:50.816",
                   "STOP_TIME = 2020-03-01T00:01:00" => "STOP_TIME = 2020-02-29T23:59:50.816")
    obs_tt, _, metas_tt, _, n = _tdm_read("tt.tdm", tt)
    @test n == 0 && metas_tt[1].time_system == "TT" && obs_tt[1].epoch.scale == TT()
end

@testset "TDM — what changes a value is carried onto the observation" begin
    # The delay along the path: the transmit delay where each leg starts and the receive delay where
    # it ends, PATH = 1,2,1 giving TRANSMIT_DELAY_1 + RECEIVE_DELAY_2 + TRANSMIT_DELAY_2 + RECEIVE_DELAY_1.
    delays = _tdm_base("RANGE_UNITS = km" => "RANGE_UNITS = km\nTRANSMIT_DELAY_1 = 1.0E-6\nTRANSMIT_DELAY_2 = 4.0E-6\n" *
                       "RECEIVE_DELAY_1 = 2.0E-6\nRECEIVE_DELAY_2 = 8.0E-6")
    o, _, m, _, n = _tdm_read("delays.tdm", delays)
    @test n == 0
    @test all(x -> AstroSolve.signal_delay(x) ≈ 15.0e-6, o)
    @test m[1].transmit_delays == [1.0e-6, 4.0e-6] && m[1].receive_delays == [2.0e-6, 8.0e-6]

    # The range modulus, converted with the range from seconds to km.
    modulus = _tdm_base("RANGE_UNITS = km" => "RANGE_MODULUS = 0.5\nRANGE_UNITS = s", "42164.0" => "0.25", "42165.0" => "0.26")
    o, _, _, _, _ = _tdm_read("modulus.tdm", modulus)
    @test AstroSolve.range_modulus(o[1]) == 299792.458 * 0.5
    @test AstroSolve.range_modulus(o[2]) == 0.0                        # Doppler is not ambiguous

    # A correction not yet applied is carried on each observation, in the value's units, and the
    # value is the file's (§3.4.15); one already applied is kept in the metadata only.
    due = _tdm_base("RANGE_UNITS = km" => "RANGE_UNITS = km\nCORRECTION_DOPPLER = 0.25\nCORRECTION_RANGE = -1.5\nCORRECTIONS_APPLIED = NO")
    o, _, metas, _, n = _tdm_read("due.tdm", due)
    @test n == 0 && [x.value for x in o] == [42164.0, -1.5, 42165.0]
    @test [AstroSolve.value_correction(x) for x in o] == [-1.5, 0.25, -1.5]
    @test metas[1].corrections_applied == "NO" && metas[1].correction_range == -1.5 && metas[1].correction_doppler == 0.25
    done = replace(due, "CORRECTIONS_APPLIED = NO" => "CORRECTIONS_APPLIED = YES")
    o, _, metas, _, _ = _tdm_read("done.tdm", done)
    @test [x.value for x in o] == [42164.0, -1.5, 42165.0] && all(x -> AstroSolve.value_correction(x) == 0, o)
    @test metas[1].corrections_applied == "YES" && metas[1].correction_range == -1.5

    # A range correction in light seconds is converted to km with the value.
    secs = _tdm_base("RANGE_UNITS = km" => "RANGE_UNITS = s\nCORRECTION_RANGE = 1.0e-6\nCORRECTIONS_APPLIED = NO",
                     "42164.0" => "0.25", "42165.0" => "0.26")
    o, _, _, _, _ = _tdm_read("secs.tdm", secs)
    @test AstroSolve.value_correction(o[1]) == 299792.458 * 1.0e-6
end

# =============================================================================
# What the reader notes and reads on
# =============================================================================

@testset "TDM — departures that leave the meaning clear are noted in one warning" begin
    # (name, file, what the one warning must say, how many observations are still read)
    long_comment = "COMMENT " * repeat("x", 250)
    second = "\nMETA_START\nTIME_SYSTEM = UTC\nPARTICIPANT_1 = DSS-43\nPARTICIPANT_2 = SAT-1\nMODE = SEQUENTIAL\nPATH = 1,2\n" *
             "META_STOP\nDATA_START\nRANGE = 2020-03-01T00:00:00 1.0\nDATA_STOP\n"
    cases = [
        ("long", _tdm_base("COMMENT a well-formed message" => long_comment), ["lines longer than 254 characters (1 line)"], 3),
        ("tab", _tdm_base("PATH = 1,2,1" => "PATH =\t1,2,1"), ["TAB or other characters"], 3),
        ("before_version", "COMMENT first\n" * _TDM_BASE, ["lines before CCSDS_TDM_VERS (1 line)"], 3),
        ("lowercase_key", _tdm_base("PATH = 1,2,1" => "path = 1,2,1"), ["lowercase keywords (1 line)"], 3),
        ("not_kvn", _tdm_base("PATH = 1,2,1" => "PATH = 1,2,1\nANTENNA"), ["lines that are not KEYWORD = VALUE"], 3),
        ("no_originator", _tdm_base("ORIGINATOR = GEN ASTRO\n" => ""), ["no ORIGINATOR (1 file)"], 3),
        ("header_order", _tdm_base("CREATION_DATE = 2020-03-01T12:00:00\nORIGINATOR = GEN ASTRO" =>
                                   "ORIGINATOR = GEN ASTRO\nCREATION_DATE = 2020-03-01T12:00:00"), ["header keywords out of order"], 3),
        ("header_key", _tdm_base("ORIGINATOR = GEN ASTRO" => "ORIGINATOR = GEN ASTRO\nORIGIN = here"), ["header keyword ORIGIN"], 3),
        ("header_comment", _tdm_base("ORIGINATOR = GEN ASTRO" => "ORIGINATOR = GEN ASTRO\nCOMMENT late"), ["comments after the start of the header"], 3),
        ("creation_date", _tdm_base("CREATION_DATE = 2020-03-01T12:00:00" => "CREATION_DATE = March 1"), ["CREATION_DATE not in the form"], 3),
        ("message_id", _tdm_base("ORIGINATOR = GEN ASTRO" => "ORIGINATOR = GEN ASTRO\nMESSAGE_ID = 42"), ["MESSAGE_ID (1 line)"], 3),
        ("meta_key", _tdm_base("PATH = 1,2,1" => "PATH = 1,2,1\nANTENNA = big"), ["metadata keyword ANTENNA"], 3),
        ("meta_twice", _tdm_base("PATH = 1,2,1" => "PATH = 1,2,1\nPATH = 1,2,1"), ["metadata keyword PATH given twice"], 3),
        ("meta_order", _tdm_base("MODE = SEQUENTIAL\nPATH = 1,2,1" => "PATH = 1,2,1\nMODE = SEQUENTIAL"), ["metadata keywords out of order"], 3),
        ("meta_comment", _tdm_base("PATH = 1,2,1" => "PATH = 1,2,1\nCOMMENT late"), ["comments inside a metadata section"], 3),
        ("unused_meta", _tdm_base("PATH = 1,2,1" => "PATH = 1,2,1\nTRANSMIT_BAND = X\nTURNAROUND_NUMERATOR = 880"),
            ["TRANSMIT_BAND (1 segment): frequency information", "TURNAROUND_NUMERATOR (1 segment)"], 3),
        ("no_participant_1", _tdm_base("PARTICIPANT_1 = DSS-14" => "PARTICIPANT_3 = DSS-14", "PATH = 1,2,1" => "PATH = 3,2,3"),
            ["segments without PARTICIPANT_1"], 3),
        ("quality", _tdm_base("RANGE_UNITS = km" => "RANGE_UNITS = km\nDATA_QUALITY = GOOD"), ["DATA_QUALITY = GOOD", "read as RAW"], 3),
        ("degraded", _tdm_base("RANGE_UNITS = km" => "RANGE_UNITS = km\nDATA_QUALITY = DEGRADED"), ["DATA_QUALITY = DEGRADED"], 3),
        ("data_types", _tdm_base("TIME_SYSTEM = UTC" => "DATA_TYPES = RANGE\nTIME_SYSTEM = UTC"), ["DATA_TYPES that differs from the data"], 3),
        ("data_types_key", _tdm_base("TIME_SYSTEM = UTC" => "DATA_TYPES = RANGE,SPEED,DOPPLER_INTEGRATED\nTIME_SYSTEM = UTC"),
            ["DATA_TYPES entry SPEED"], 3),
        ("start_time", _tdm_base("START_TIME = 2020-03-01T00:00:00" => "START_TIME = 2020-03-01T00:00:30"), ["START_TIME that does not bracket"], 3),
        ("stop_time", _tdm_base("STOP_TIME = 2020-03-01T00:01:00" => "STOP_TIME = 2020-03-01T00:00:30"), ["STOP_TIME that does not bracket"], 3),
        ("start_form", _tdm_base("START_TIME = 2020-03-01T00:00:00" => "START_TIME = soon"), ["START_TIME not in the form"], 3),
        ("data_key", _tdm_base("RANGE = 2020-03-01T00:01:00" => "SPEED = 2020-03-01T00:01:00"), ["data keyword SPEED"], 2),
        ("data_kind", _tdm_base("RANGE = 2020-03-01T00:01:00" => "ANGLE_1 = 2020-03-01T00:01:00"), ["ANGLE_1 (1 record): angles"], 2),
        ("ignored", _tdm_base("DATA_STOP" => "PC_N0 = 2020-03-01T00:00:30 45.2\nDATA_STOP"), ["PC_N0 (1 record): signal strength"], 3),
        ("order", _tdm_base("RANGE = 2020-03-01T00:01:00" => "RANGE = 2019-03-01T00:01:00"), ["RANGE records out of time order"], 3),
        ("repeat", _tdm_base("RANGE = 2020-03-01T00:01:00 42165.0" => "RANGE = 2020-03-01T00:00:00 42164.0"), ["repeated RANGE records"], 2),
        ("repeat_unread", _tdm_base("DATA_STOP" => "ANGLE_1 = 2020-03-01T00:00:30 1.0\nANGLE_1 = 2020-03-01T00:00:30 2.0\nDATA_STOP"),
            ["ANGLE_1 records repeating an epoch with another value"], 3),
        ("data_comment", _tdm_base("RANGE = 2020-03-01T00:01:00" => "COMMENT late\nRANGE = 2020-03-01T00:01:00"), ["comments among the records"], 3),
        ("no_record", _tdm_base(r"(RANGE|DOPPLER_INTEGRATED) = .*\n" => "", "STOP_TIME = 2020-03-01T00:01:00\n" => "",
                                "START_TIME = 2020-03-01T00:00:00\n" => ""), ["data sections with no record"], 0),
        ("between_comment", _tdm_base("DATA_STOP\n" => "DATA_STOP\nCOMMENT after\n"), ["comments between segments"], 3),
        ("one_way", _TDM_BASE * second, ["RANGE (1 record): one-way RANGE (PATH = 1,2)"], 3),
        ("single_diff", _TDM_BASE * replace(second, "MODE = SEQUENTIAL\nPATH = 1,2" => "MODE = SINGLE_DIFF\nPATH_1 = 1,2\nPATH_2 = 1,2"),
            ["RANGE (1 record): differenced data", "PATH_1 (1 segment)"], 3),
        ("gps", _TDM_BASE * replace(second, "TIME_SYSTEM = UTC" => "TIME_SYSTEM = GPS", "PATH = 1,2" => "PATH = 1,2,1"),
            ["RANGE (1 record): in a segment with TIME_SYSTEM = GPS"], 3),
        ("range_units", _tdm_base("RANGE_UNITS = km" => "RANGE_UNITS = RU"), ["RANGE (2 records): range in range units"], 1),
        ("header_only", split(_TDM_BASE, "META_START")[1], ["a message with no segment"], 0),
    ]
    for (name, text, says, n) in cases
        obs, _, _, warning, nwarn = _tdm_read("$name.tdm", text)
        ok = length(obs) == n && nwarn == 1 && all(s -> occursin(s, warning), says)
        ok || @info "TDM noted case $name" length(obs) warning
        @test ok
    end
end

# =============================================================================
# What the reader refuses: meaning it cannot determine, data it cannot use
# =============================================================================

@testset "TDM — the reader refuses a file whose meaning it cannot determine" begin
    # (name, file, what the error must say). The line is part of what it must say.
    cases = [
        ("version", _tdm_base("CCSDS_TDM_VERS = 2.0" => "CCSDS_TDM_VERS = 1.0"), ["line 1", "1.0", "version 2.0"]),
        ("no_version", _tdm_base("CCSDS_TDM_VERS = 2.0\n" => ""), ["no CCSDS_TDM_VERS", "§3.2.1"]),
        ("header_twice", _tdm_base("ORIGINATOR = GEN ASTRO" => "ORIGINATOR = GEN ASTRO\nORIGINATOR = ESA"), ["line 5", "ORIGINATOR = ESA"]),
        ("no_time_system", _tdm_base("TIME_SYSTEM = UTC\n" => ""), ["line 17", "no TIME_SYSTEM", "table 3-3"]),
        ("meta_twice", _tdm_base("PATH = 1,2,1" => "PATH = 1,2,1\nPATH = 1,2,3"), ["line 15", "PATH = 1,2,3", "already gives"]),
        ("mode", _tdm_base("MODE = SEQUENTIAL" => "MODE = CONTINUOUS"), ["line 13", "CONTINUOUS", "table 3-3"]),
        ("path_form", _tdm_base("PATH = 1,2,1" => "PATH = 1, 2, 1"), ["line 14", "no blanks", "table 3-3"]),
        ("path_index", _tdm_base("PATH = 1,2,1" => "PATH = 1,3,1"), ["line 14", "does not define", "table 3-3"]),
        ("timetag_ref", _tdm_base("PATH = 1,2,1" => "PATH = 1,2,1\nTIMETAG_REF = BOUNCE"), ["line 15", "BOUNCE", "table 3-3"]),
        ("interval", _tdm_base("INTEGRATION_INTERVAL = 10.0" => "INTEGRATION_INTERVAL = 0.0"), ["line 15", "not positive", "table 3-3"]),
        ("integration_ref", _tdm_base("INTEGRATION_REF = MIDDLE" => "INTEGRATION_REF = LATER"), ["line 16", "LATER", "table 3-3"]),
        ("range_units", _tdm_base("RANGE_UNITS = km" => "RANGE_UNITS = furlongs"), ["line 17", "furlongs", "§3.5.2.7"]),
        ("modulus", _tdm_base("RANGE_UNITS = km" => "RANGE_MODULUS = -1.0\nRANGE_UNITS = km"), ["line 17", "negative"]),
        ("delay", _tdm_base("RANGE_UNITS = km" => "RANGE_UNITS = km\nTRANSMIT_DELAY_1 = -1.0E-6"), ["line 18", "TRANSMIT_DELAY_1", "negative"]),
        ("delay_of_nobody", _tdm_base("RANGE_UNITS = km" => "RANGE_UNITS = km\nRECEIVE_DELAY_4 = 1.0E-6"), ["line 18", "does not define"]),
        ("correction_alone", _tdm_base("RANGE_UNITS = km" => "RANGE_UNITS = km\nCORRECTION_RANGE = 0.5"), ["line 18", "CORRECTIONS_APPLIED", "§3.4.15.3"]),
        ("applied", _tdm_base("RANGE_UNITS = km" => "RANGE_UNITS = km\nCORRECTION_RANGE = 0.5\nCORRECTIONS_APPLIED = MAYBE"), ["line 19", "MAYBE"]),
        ("data_line", _tdm_base("RANGE = 2020-03-01T00:01:00 42165.0" => "RANGE = 2020-03-01T00:01:00"), ["line 24", "<timetag> <value>", "§3.4.1"]),
        ("data_not_kvn", _tdm_base("RANGE = 2020-03-01T00:01:00 42165.0" => "RANGE 2020-03-01T00:01:00 42165.0"), ["line 24", "KEYWORD = VALUE"]),
        ("timetag", _tdm_base("RANGE = 2020-03-01T00:01:00" => "RANGE = 2020/03/01-00:01:00"), ["line 24", "timetag", "§4.3.9"]),
        ("day_of_year", _tdm_base("RANGE = 2020-03-01T00:01:00" => "RANGE = 2019-366T00:01:00"), ["line 24", "§4.3.9"]),
        ("zulu", _tdm_base("TIME_SYSTEM = UTC" => "TIME_SYSTEM = TT", "RANGE = 2020-03-01T00:01:00" => "RANGE = 2020-03-01T00:01:00Z"),
            ["line 24", "ends in Z", "TT"]),
        ("nan", _tdm_base("42165.0" => "NaN"), ["line 24", "NaN", "§4.3"]),
        ("value", _tdm_base("42165.0" => "4.2e"), ["line 24", "not a number"]),
        ("repeat", _tdm_base("RANGE = 2020-03-01T00:01:00 42165.0" => "RANGE = 2020-03-01T00:00:00 42165.0"), ["line 24", "different value", "§3.4.11"]),
        ("no_mode", _tdm_base("MODE = SEQUENTIAL\n" => ""), ["line 21", "MODE = SEQUENTIAL", "§3.3.2"]),
        ("no_path", _tdm_base("PATH = 1,2,1\n" => ""), ["line 21", "PATH", "§3.3.2"]),
        ("no_interval", _tdm_base("INTEGRATION_INTERVAL = 10.0\n" => ""), ["line 22", "INTEGRATION_INTERVAL", "§3.5.2.3"]),
        ("no_integration_ref", _tdm_base("INTEGRATION_REF = MIDDLE\n" => ""), ["line 22", "INTEGRATION_REF", "no default"]),
        ("between", _tdm_base("DATA_STOP\n" => "DATA_STOP\nRANGE = 2020-03-01T00:02:00 1.0\n"), ["line 26", "META_START or the end"]),
        ("nested_meta", _tdm_base("META_STOP" => "META_START"), ["line 18", "still open"]),
        ("data_first", _tdm_base("META_START" => "DATA_START"), ["line 6", "DATA_START must follow META_STOP"]),
        ("open_meta", replace(_TDM_BASE, r"META_STOP[\s\S]*" => ""), ["ends inside a metadata section", "§3.3.1.5"]),
        ("open_data", replace(_TDM_BASE, "DATA_STOP\n" => ""), ["ends inside a data section", "§3.4.7"]),
        ("empty", "", ["empty"]),
    ]
    for (name, text, says) in cases
        m = _tdm_msg(() -> read_records(_tdm_file("$name.tdm", text)))
        ok = !isempty(m) && all(s -> occursin(s, m), says)
        ok || @info "TDM refused case $name" m
        @test ok
    end

    # A file that is not there.
    m = _tdm_msg(() -> read_records(TDMFile(_tdm_path("absent.tdm"))))
    @test occursin("readable file", m) && occursin("absent.tdm", m)
end

# =============================================================================
# The writer
# =============================================================================

@testset "TDM — a single segment round-trips" begin
    epochs = [_tdm_epoch("2020-03-01T00:0$(i):00.123456") for i in 0:4]
    recs = [Observation(TwoWayRange, epochs[i], 42164.0 + i / 3, "DSS-14") for i in 1:5]
    file = TDMFile(_tdm_path("single.tdm"))

    # The writer hands back the file it was given, so a write composes with a read.
    @test write_records(file, recs, _TDM_HDR, _tdm_meta("DSS-14")) === file

    back, header, metas = _TDM._read_tdm(file)
    @test length(back) == 5 && length(metas) == 1
    @test header.creation_date == _TDM_HDR.creation_date && header.originator == _TDM_HDR.originator
    @test metas[1].time_system == "TT" && metas[1].participants == ["DSS-14", "SAT-1"]
    @test metas[1].mode == "SEQUENTIAL" && metas[1].path == "1,2,1" && metas[1].range_units == "km"

    for (r, orig) in zip(back, recs)
        @test r isa TwoWayRangeObservation
        @test isapprox(r.value, orig.value; rtol = 1e-15)      # 16 significant digits (§4.3.5)
        @test r.participants == ["DSS-14", "SAT-1", "DSS-14"]
        @test _tdm_close(r.epoch, orig.epoch)                    # to the microsecond
    end
end

@testset "TDM — the writer writes the specification's keywords, order and forms" begin
    t(i) = _tdm_epoch("2020-03-01T00:0$(i):00")
    recs = AbstractObservation[Observation(TwoWayRange, t(0), 42164.0, "DSS-14"),
                               Observation(TwoWayDoppler, t(1), -1.5, "DSS-14"; count_time = 60.0),
                               Observation(TwoWayDoppler, t(2), -1.6, "DSS-14"; count_time = 0.0)]
    file = TDMFile(_tdm_path("keywords.tdm"))
    write_records(file, recs, _TDM_HDR, _tdm_meta("DSS-14"))
    lines = readlines(file.path)

    @test "DOPPLER_INTEGRATED = 2020-03-01T00:01:00.000000 -1.500000000000000E+00" in lines
    @test any(startswith("DOPPLER_INSTANTANEOUS = 2020-03-01T00:02:00.000000"), lines)
    @test "INTEGRATION_INTERVAL = 6.000000000000000E+01" in lines && "INTEGRATION_REF = MIDDLE" in lines
    @test "RANGE_UNITS = km" in lines
    @test all(l -> length(l) <= 254, lines)

    # START_TIME and STOP_TIME are UTC (§4.3.10) though the segment is TT: 69.184 s earlier.
    @test "START_TIME = 2020-03-01T00:00:00.000000" ∉ lines
    @test "START_TIME = 2020-02-29T23:58:50.816000" in lines

    # The strict reader reads it back, which checks order and form.
    back = read_records(file)
    @test [typeof(o) for o in back] == [TwoWayRangeObservation, TwoWayDopplerObservation, TwoWayDopplerObservation]
    @test [o.count_time for o in back[2:3]] == [60.0, 0.0]

    # Records are sorted within a segment, carrying their values with them.
    shuffled = [Observation(TwoWayRange, t(i), Float64(i), "DSS-14") for i in (3, 0, 4, 1, 2)]
    write_records(file, shuffled, _TDM_HDR, _tdm_meta("DSS-14"))
    @test [o.value for o in read_records(file)] == [0.0, 1.0, 2.0, 3.0, 4.0]

    # A tag at transmission is written as TIMETAG_REF and read back.
    tx = [Observation(TwoWayRange, t(0), 1.0, "DSS-14"; timetag = :transmit)]
    write_records(file, tx, _TDM_HDR, _tdm_meta("DSS-14"))
    @test "TIMETAG_REF = TRANSMIT" in readlines(file.path)
    @test AstroSolve.timetag(only(read_records(file))) === :transmit

    # An epoch a hair under a minute carries into it, which AstroEpochs' own formatting does not.
    @test _TDM._format_isot(Time("2020-03-01T00:00:59.9999999", TT(), ISOT())) == "2020-03-01T00:01:00.000000"
    @test _TDM._format_isot(Time("2020-03-01T23:59:59.9999999", TT(), ISOT())) == "2020-03-02T00:00:00.000000"
    @test _TDM._format_isot(Time("2020-03-01T12:34:56.789", TT(), ISOT()); digits = 3) == "2020-03-01T12:34:56.789"
end

@testset "TDM — the delay and the range modulus round-trip" begin
    t(i) = _tdm_epoch("2020-03-01T00:0$(i):00")
    recs = [Observation(TwoWayRange, t(i), 3000.0 + i, "DSS-14"; delay = 1.5e-6, modulus = 1.0e4) for i in 0:2]
    file = TDMFile(_tdm_path("corrections.tdm"))
    write_records(file, recs, _TDM_HDR, _tdm_meta("DSS-14"))
    lines = readlines(file.path)
    @test "RANGE_MODULUS = 1.000000000000000E+04" in lines && "TRANSMIT_DELAY_1 = 1.500000000000000E-06" in lines
    back, _, _, _, n = _tdm_read(file)
    @test n == 0
    @test all(o -> AstroSolve.signal_delay(o) == 1.5e-6 && AstroSolve.range_modulus(o) == 1.0e4, back)

    # A segment states one delay and one modulus.
    mixed = [recs[1], Observation(TwoWayRange, t(3), 1.0, "DSS-14"; delay = 2.0e-6)]
    @test occursin("different delays", _tdm_msg(() -> write_records(file, mixed, _TDM_HDR, _tdm_meta("DSS-14"))))
end

@testset "TDM — corrections not yet applied round-trip" begin
    t(i) = _tdm_epoch("2020-03-01T00:0$(i):00")
    recs = AbstractObservation[Observation(TwoWayRange, t(0), 3000.0, "DSS-14"; correction = -1.48),
                               Observation(TwoWayDoppler, t(1), 0.5, "DSS-14"; count_time = 0.0, correction = 2.5e-4),
                               Observation(TwoWayRange, t(2), 3001.0, "DSS-14"; correction = -1.48)]
    file = TDMFile(_tdm_path("pending.tdm"))
    write_records(file, recs, _TDM_HDR, _tdm_meta("DSS-14"))
    lines = readlines(file.path)
    @test "CORRECTION_RANGE = -1.480000000000000E+00" in lines && "CORRECTION_DOPPLER = 2.500000000000000E-04" in lines
    @test "CORRECTIONS_APPLIED = NO" in lines
    @test findfirst(==("CORRECTION_DOPPLER = 2.500000000000000E-04"), lines) < findfirst(==("CORRECTION_RANGE = -1.480000000000000E+00"), lines)
    back, _, metas, _, n = _tdm_read(file)
    @test n == 0
    @test [o.value for o in back] == [3000.0, 0.5, 3001.0]
    @test [AstroSolve.value_correction(o) for o in back] == [-1.48, 2.5e-4, -1.48]

    # A segment states one correction per data type.
    mixed = AbstractObservation[recs[1], Observation(TwoWayRange, t(3), 1.0, "DSS-14"; correction = 0.5)]
    @test occursin("different corrections not yet applied", _tdm_msg(() -> write_records(file, mixed, _TDM_HDR, _tdm_meta("DSS-14"))))

    # Corrections a segment says are already in the data are written back as such.
    applied = TDMSegmentMeta(time_system = "UTC", participants = ["DSS-14", "Sat"], corrections_applied = "YES",
                             correction_range = 0.75)
    write_records(file, AbstractObservation[Observation(TwoWayRange, t(0), 3000.0, "DSS-14")], _TDM_HDR, applied)
    @test "CORRECTION_RANGE = 7.500000000000000E-01" in readlines(file.path) && "CORRECTIONS_APPLIED = YES" in readlines(file.path)
    _, _, metas, _, _ = _tdm_read(file)
    @test metas[1].corrections_applied == "YES" && metas[1].correction_range == 0.75

    # The meta refuses a correction that does not say whether it is applied.
    @test_throws ArgumentError TDMSegmentMeta(time_system = "UTC", participants = ["DSS-14", "Sat"], correction_range = 1.0)
end

@testset "TDM — several stations and scales round-trip into their own segments" begin
    e(i) = _tdm_epoch("2020-03-01T00:0$(i):00.000")
    recs = AbstractObservation[]
    for i in 0:3
        push!(recs, Observation(TwoWayRange, e(i), 1000.0 + i, "DSS-14"))
        push!(recs, Observation(TwoWayDoppler, e(i), -2.0 - i, "DSS-43"; count_time = 10.0))
    end
    file = TDMFile(_tdm_path("two_station.tdm"))
    write_records(file, recs, _TDM_HDR, [_tdm_meta("DSS-14"), _tdm_meta("DSS-43")])
    back, _, metas = _TDM._read_tdm(file)
    @test [m.participants[1] for m in metas] == ["DSS-14", "DSS-43"]
    @test [r.participants[1] for r in back] == repeat(["DSS-14", "DSS-43"]; inner = 4)
    @test [r.value for r in back] == [1000.0, 1001.0, 1002.0, 1003.0, -2.0, -3.0, -4.0, -5.0]

    # Every supported scale; an epoch given in another scale is written in the segment's.
    for sys in ALLOWED_TIME_SYSTEMS
        t = Time("2020-03-01T00:00:00.000", TAI(), ISOT())
        write_records(file, [Observation(TwoWayRange, t, 1234.5, "DSS-14")], _TDM_HDR, _tdm_meta("DSS-14"; scale = sys))
        r, _, m = _TDM._read_tdm(file)
        @test m[1].time_system == sys
        @test _tdm_close(_TDM._in_scale(r[1].epoch, "TAI"), t; tol = 2_TDM_US)
    end

    # A three-way segment names its receiver.
    three_way = TDMSegmentMeta(time_system = "TT", participants = ["DSS-25", "Juno", "DSS-34"], path = "1,2,3")
    recs3 = [Observation(TwoWayDoppler, e(0), -1.0, "DSS-25", "Juno", "DSS-25"; count_time = 60.0),
             Observation(TwoWayDoppler, e(0), -2.0, "DSS-25", "Juno", "DSS-34"; count_time = 60.0)]
    write_records(file, recs3, _TDM_HDR, [TDMSegmentMeta(time_system = "TT", participants = ["DSS-25", "Juno"]), three_way])
    back3 = read_records(file)
    @test [r.participants for r in back3] == [["DSS-25", "Juno", "DSS-25"], ["DSS-25", "Juno", "DSS-34"]]
    @test occursin("DSS-25 → Juno → DSS-34", sprint(show, back3[2]))
end

@testset "TDM — the writer refuses what a TDM cannot hold" begin
    t = _tdm_epoch("2020-03-01T00:00:00.000")
    recs = [Observation(TwoWayRange, t, 1.0, "DSS-14")]
    meta = _tdm_meta("DSS-14")
    file = TDMFile(_tdm_path("reject.tdm"))
    msg(f) = _tdm_msg(f)

    @test occursin("at least one observation", msg(() -> write_records(file, AbstractObservation[], _TDM_HDR, [meta])))
    @test occursin("at least one segment", msg(() -> write_records(file, recs, _TDM_HDR, TDMSegmentMeta[])))
    m = msg(() -> write_records(file, recs, _TDM_HDR, [TDMSegmentMeta(time_system = "GPS", participants = ["DSS-14", "SAT-1"])]))
    @test occursin("TIME_SYSTEM", m) && occursin("GPS", m) && occursin("UTC", m)
    m = msg(() -> write_records(file, recs, _TDM_HDR, [TDMSegmentMeta(time_system = "TT", participants = ["DSS-14", "SAT-1"], mode = "CONTINUOUS")]))
    @test occursin("MODE", m) && occursin("CONTINUOUS", m)
    @test occursin("distinct participants", msg(() -> write_records(file, recs, _TDM_HDR, [meta, _tdm_meta("DSS-14")])))
    m = msg(() -> write_records(file, [_TdmAngleTestObservation(t, 1.0, ["DSS-14"])], _TDM_HDR, [meta]))
    @test occursin("AngleTest", m) && occursin("two-way range", m)
    m = msg(() -> write_records(file, [Observation(TwoWayRange, t, 1.0, "DSS-99")], _TDM_HDR, [meta]))
    @test occursin("DSS-99", m) && occursin("DSS-14", m)
    @test occursin("DSS-43", msg(() -> write_records(file, recs, _TDM_HDR, [_tdm_meta("DSS-43")])))
    m = msg(() -> write_records(file, [Observation(TwoWayRange, t, 7000.0, String[])], _TDM_HDR, [meta, _tdm_meta("DSS-43")]))
    @test occursin("participants", m) && occursin("2 metas", m)
    m = msg(() -> write_records(file, [Observation(TwoWayRange, t, 3.0, "DSS-25")], _TDM_HDR,
                                [TDMSegmentMeta(time_system = "TT", participants = ["DSS-25", "Juno"]),
                                 TDMSegmentMeta(time_system = "TT", participants = ["DSS-25", "Juno", "DSS-34"], path = "1,2,3")]))
    @test occursin("fits 2", m)

    # Values and counts a TDM cannot hold.
    @test occursin("§4.3.5", msg(() -> write_records(file, [Observation(TwoWayRange, t, NaN, "DSS-14")], _TDM_HDR, meta)))
    @test occursin("no count interval", msg(() -> write_records(file, [Observation(TwoWayDoppler, t, 1.0, "DSS-14"; count_time = NaN)], _TDM_HDR, meta)))
    m = msg(() -> write_records(file, [Observation(TwoWayDoppler, t, 1.0, "DSS-14"; count_time = 10.0),
                                       Observation(TwoWayDoppler, t + 1 / 86400, 1.0, "DSS-14"; count_time = 60.0)], _TDM_HDR, meta))
    @test occursin("one INTEGRATION_INTERVAL", m)
    m = msg(() -> write_records(file, [Observation(TwoWayRange, t, 1.0, "DSS-14"), Observation(TwoWayRange, t, 2.0, "DSS-14")], _TDM_HDR, meta))
    @test occursin("§3.4.11", m)
    m = msg(() -> write_records(file, [recs[1], Observation(TwoWayRange, t + 1 / 86400, 1.0, "DSS-14"; timetag = :transmit)], _TDM_HDR, meta))
    @test occursin("tagged differently", m)
    m = msg(() -> write_records(file, recs, _TDM_HDR, TDMSegmentMeta(time_system = "TT", participants = ["DSS-14", "SAT-1"], range_units = "RU")))
    @test occursin("km", m) && occursin("RANGE_UNITS = RU", m)
    @test occursin("CREATION_DATE", msg(() -> write_records(file, recs, TDMHeader("yesterday", "GEN ASTRO"), meta)))
    @test occursin("ORIGINATOR", msg(() -> write_records(file, recs, TDMHeader("2020-03-01T00:00:00", " "), meta)))
end

@testset "TDM — the constructors normalize and check what they are given" begin
    t = _tdm_epoch("2020-03-01T00:00:00.000")
    range = Observation(TwoWayRange, t, 42164, "DSS-14")
    @test range isa TwoWayRangeObservation && range.value === 42164.0 && range.participants == ["DSS-14"]
    @test AstroSolve.timetag(range) === :receive
    doppler = Observation(TwoWayDoppler, t, -2, SubString("DSS-14", 1); count_time = 60)
    @test doppler.value === -2.0 && doppler.count_time === 60.0 && doppler.participants isa Vector{String}
    @test_throws ArgumentError Observation(TwoWayRange, t, 1.0, "DSS-14"; timetag = :bounce)
    @test_throws ArgumentError Observation(TwoWayDoppler, t, 1.0, "DSS-14"; integration_ref = :later)
    @test_throws ArgumentError Observation(TwoWayDoppler, t, 1.0, "DSS-14"; count_time = -1.0)

    implied = TDMFile(_tdm_path("x.tdm"))
    @test implied.format isa CCSDS_KVN && implied.path isa String
    @test TDMFile(SubString(_tdm_path("x.tdm"), 1), CCSDS_KVN()).path == implied.path

    @test_throws ArgumentError TDMSegmentMeta(time_system = "TT", participants = ["DSS-25", "Juno"], path = "1,2,3")
    @test_throws ArgumentError TDMSegmentMeta(time_system = "TT", participants = String[])
    @test_throws ArgumentError TDMSegmentMeta(time_system = "TT", participants = ["A", "B"], data_quality = "GOOD")
    @test_throws ArgumentError TDMSegmentMeta(time_system = "TT", participants = ["A", "B"], range_modulus = -1.0)
    @test_throws ArgumentError TDMSegmentMeta(time_system = "TT", participants = ["A", "B"], integration_interval = 0.0)
    @test _TDM._scale_tag("  tt  ") == TT()
    @test occursin("TDB", _tdm_msg(() -> _TDM._scale_tag("GPS")))
end

@testset "read_records — several files as one, in time order" begin
    files = [TDMFile(joinpath(_TDM_EXAMPLES, f)) for f in ("e09.tdm", "e08.tdm")]
    alone = [first(_tdm_read(f)) for f in files]
    _, both = Test.collect_test_logs(min_level = Logging.Warn) do
        read_records(files)
    end
    @test length(both) == sum(length, alone) == 54
    @test issorted([AstroSolve._od_order(AstroSolve._epoch(r)) for r in both])

    # A file's options are its own; a keyword no file's reader takes is refused, naming what each takes.
    _, half = Test.collect_test_logs(min_level = Logging.Warn) do
        read_records([TDMFile(f.path; two_way = :half) for f in files])
    end
    @test length(half) == 54 && [r.value for r in half] == 2 .* [r.value for r in both]
    err = try read_records(files; compress_doppler = 60.0); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("no file here takes compress_doppler", sprint(showerror, err)) &&
          occursin("TDMFile takes no keywords", sprint(showerror, err))
    @test_throws ArgumentError read_records(TDMFile[])
end
