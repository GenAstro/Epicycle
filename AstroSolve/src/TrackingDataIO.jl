# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0
# Read and write CCSDS Tracking Data Messages.
#
# Implements CCSDS 503.0-B-2 (Tracking Data Message, Blue Book, June 2020, with Technical
# Corrigendum 1), KVN form (§4). Section numbers in the comments below are that document's.
#
# Every header, metadata and data keyword the specification defines is read, refused as not
# supported, or ignored with a reason; the table in the `read_records` docstring lists which.
# Read here: two-way and three-way RANGE in km or s, DOPPLER_INTEGRATED and DOPPLER_INSTANTANEOUS,
# with MODE = SEQUENTIAL. Range in range units and the other data types are refused, naming the
# kind; a package that defines them extends `tdm_observation` or `tdm_range_units`.

module TrackingDataIO

using Printf
using AstroEpochs
using AstroEpochs: Time, UTC, TAI, TT, TDB, TCG, TCB, ISOT

# =============================================================================
# 1. Format tag
# =============================================================================

abstract type AbstractTrackingDataFormat end

"""
    CCSDS_KVN()

Format tag for a CCSDS 503.0-B-2 Tracking Data Message written in Keyword-Value
Notation (KVN).

# Example
```julia
using AstroSolve

TDMFile("tracking.tdm", CCSDS_KVN())
```
"""
struct CCSDS_KVN <: AbstractTrackingDataFormat end

# =============================================================================
# 2. Observations
# =============================================================================

# The observation types are AstroModels': a TDM holds two-way range and two-way Doppler, each by
# its keyword (§7 and §8 below). The accessors are renamed because `value` is a local name here.
using ..AstroSolve: AbstractObservation, TwoWayRangeObservation, TwoWayDopplerObservation, timetag, integration_ref,
                    signal_delay, range_modulus, value_correction, _kind_name
using ..AstroSolve: epoch as _epoch, value as _value, participants as _participants

"""
    _names_match(participants, names) -> Bool

Whether an observation's `participants` fit a path's `names`: the observation names no more
participants than the path has, and each name it gives is the path's at that position; an empty
name fits any.
"""
_names_match(participants::AbstractVector{<:AbstractString}, names) =
    length(participants) <= length(names) &&
    all(isempty(p) || p == names[k] for (k, p) in enumerate(participants))

# =============================================================================
# 3. TDMFile
# =============================================================================

"""
    TDMFile(path, format = CCSDS_KVN(); two_way = :round_trip)

A CCSDS Tracking Data Message: its path and format. It carries no open I/O state; `format` is
what [`read_records`](@ref) and [`write_records`](@ref) use to choose a reader and a writer.
`two_way` is how the file defines two-way and three-way `RANGE` and `DOPPLER_INTEGRATED`, which
CCSDS 503.0-B-2 leaves to the interface control document (§3.5.2.3, §3.5.2.7): `:round_trip` for
the whole signal path, or `:half` for half of it. The observations hold the round trip either way.

# Fields
- `path::String`: the file's path on disk.
- `format::AbstractTrackingDataFormat`: the file format, which selects the reader and writer.
  [`CCSDS_KVN`](@ref) unless another is given.
- `two_way::Symbol`: `:round_trip` or `:half`.

# Example
```julia
using AstroSolve

TDMFile("tracking.tdm", CCSDS_KVN())
```
"""
struct TDMFile{F<:AbstractTrackingDataFormat}
    path::String
    format::F
    two_way::Symbol
end

function TDMFile(path::AbstractString, fmt::AbstractTrackingDataFormat = CCSDS_KVN(); two_way::Symbol = :round_trip)
    two_way in (:round_trip, :half) || throw(ArgumentError(
        "TDMFile: two_way is :round_trip or :half; got $(repr(two_way))"))
    return TDMFile{typeof(fmt)}(String(path), fmt, two_way)
end

# =============================================================================
# 4. Header / segment-metadata structs
# =============================================================================

"""
    TDMHeader(creation_date::String, originator::String)

CCSDS TDM header keywords (`CREATION_DATE`, `ORIGINATOR`).
`creation_date` is a UTC epoch in the form §4.3.9 gives, such as `"2020-03-01T00:00:00"`; the
writer copies it verbatim.

# Fields
- `creation_date::String`: the `CREATION_DATE` keyword, written out verbatim.
- `originator::String`: the `ORIGINATOR` keyword, naming who produced the file.

# Example
```julia
TDMHeader("2020-03-01T00:00:00", "GenAstro")
```
"""
struct TDMHeader
    creation_date::String
    originator::String
end

"""
    TDMSegmentMeta(; time_system, participants, mode = "SEQUENTIAL", path = "1,2,1",
                     range_units = "km", integration_interval = NaN, timetag_ref = "RECEIVE",
                     integration_ref = "MIDDLE", data_quality = "RAW", range_modulus = 0.0,
                     transmit_delays = zeros(length(participants)),
                     receive_delays = zeros(length(participants)), corrections_applied = "",
                     correction_range = 0.0, correction_doppler = 0.0)

Metadata for one CCSDS TDM segment.

# Fields
- `time_system::String`: Time system used by the segment epochs.
- `participants::Vector{String}`: the segment's participants, `PARTICIPANT_1` onward: typically
  the station and the spacecraft, with a second station for three-way data. One to five; a
  number the file leaves out is `""`.
- `mode::String`: `MODE`, `"SEQUENTIAL"` or `"SINGLE_DIFF"`; `""` when a file states none.
- `path::String`: the signal's path through the participants by number, `"1,2,1"` for a two-way
  measurement, `"1,2,3"` for a three-way one. An observation of the segment names the
  participants in this order. `""` when a file states none.
- `range_units::String`: Units used for range observations: `"km"`, `"s"` for the light time, or
  `"RU"` for DSN range units.
- `integration_interval::Float64`: the Doppler count interval in seconds, `INTEGRATION_INTERVAL`
  in the file, or `NaN` when the segment states none. The reader gives it to every integrated
  Doppler observation of the segment; the writer takes it from the observations when the meta
  states none.
- `timetag_ref::String`: `TIMETAG_REF`, whether the epochs are the signal's reception
  (`"RECEIVE"`) or its transmission (`"TRANSMIT"`).
- `integration_ref::String`: `INTEGRATION_REF`, where a Doppler epoch falls in its count:
  `"START"`, `"MIDDLE"` or `"END"`; `""` when a file states none.
- `data_quality::String`: `DATA_QUALITY`, `"RAW"`, `"VALIDATED"` or `"DEGRADED"`. The
  specification's default is `"RAW"`.
- `range_modulus::Float64`: `RANGE_MODULUS`, the modulus of ambiguous range in `range_units`, or
  zero for unambiguous range, the specification's default.
- `transmit_delays::Vector{Float64}`, `receive_delays::Vector{Float64}`: `TRANSMIT_DELAY_n` and
  `RECEIVE_DELAY_n`, s, one per participant, zero where the file gives none (the specification's
  default). The delay along a path is the transmit delay where each leg starts plus the receive
  delay where it ends, summed over the legs.
- `corrections_applied::String`: `CORRECTIONS_APPLIED`, `"YES"` when the data already holds the
  corrections, `"NO"` when they are still to be added, or `""` when the segment gives none.
- `correction_range::Float64`, `correction_doppler::Float64`: `CORRECTION_RANGE` (in
  `range_units`) and `CORRECTION_DOPPLER` (km/s), as the file gives them, zero where it gives none
  (§3.4.15). A correction still to be added is carried on each observation of the segment; see
  [`value_correction`](@ref AstroSolve.value_correction).

# Notes
The writer derives `START_TIME` and `STOP_TIME` from the observations, and writes `TIMETAG_REF`
when the observations are tagged at transmission, `INTEGRATION_INTERVAL` and `INTEGRATION_REF`
for integrated Doppler, `RANGE_MODULUS` and the delay when the observations carry them, and
`CORRECTION_RANGE` and `CORRECTION_DOPPLER` with `CORRECTIONS_APPLIED = NO` when the observations
carry a correction not yet applied. Corrections the meta says are already applied
(`corrections_applied = "YES"`) are written as given when the observations carry none.
Defaults of `mode = "SEQUENTIAL"`, `path = "1,2,1"`, and `range_units = "km"` match the
orbit-determination simulator.

# Example
```julia
using AstroSolve: TDMSegmentMeta

TDMSegmentMeta(time_system = "TT", participants = ["DSS-14", "Sat"])
TDMSegmentMeta(time_system = "UTC", participants = ["DSS-25", "Juno", "DSS-34"], path = "1,2,3")
```
"""
struct TDMSegmentMeta
    time_system::String
    participants::Vector{String}
    mode::String
    path::String
    range_units::String
    integration_interval::Float64
    timetag_ref::String
    integration_ref::String
    data_quality::String
    range_modulus::Float64
    transmit_delays::Vector{Float64}
    receive_delays::Vector{Float64}
    corrections_applied::String
    correction_range::Float64
    correction_doppler::Float64
end

function TDMSegmentMeta(; time_system::AbstractString,
                          participants::AbstractVector{<:AbstractString},
                          mode::AbstractString = "SEQUENTIAL",
                          path::AbstractString = "1,2,1",
                          range_units::AbstractString = "km",
                          integration_interval::Real = NaN,
                          timetag_ref::AbstractString = "RECEIVE",
                          integration_ref::AbstractString = "MIDDLE",
                          data_quality::AbstractString = "RAW",
                          range_modulus::Real = 0.0,
                          transmit_delays::AbstractVector{<:Real} = zeros(length(participants)),
                          receive_delays::AbstractVector{<:Real} = zeros(length(participants)),
                          corrections_applied::AbstractString = "",
                          correction_range::Real = 0.0,
                          correction_doppler::Real = 0.0)
    1 <= length(participants) <= 5 || throw(ArgumentError(
        "TDMSegmentMeta: a segment names one to five participants (§3.3.1.11); got $(length(participants))"))
    timetag_ref in keys(_TIMETAG_REFS) || throw(ArgumentError(
        "TDMSegmentMeta: TIMETAG_REF is RECEIVE or TRANSMIT; got $(repr(timetag_ref))"))
    (isempty(integration_ref) || integration_ref in keys(_INTEGRATION_REFS)) || throw(ArgumentError(
        "TDMSegmentMeta: INTEGRATION_REF is START, MIDDLE or END; got $(repr(integration_ref))"))
    data_quality in _DATA_QUALITIES || throw(ArgumentError(
        "TDMSegmentMeta: DATA_QUALITY is RAW, VALIDATED or DEGRADED; got $(repr(data_quality))"))
    range_modulus >= 0 || throw(ArgumentError(
        "TDMSegmentMeta: RANGE_MODULUS is zero or positive (table 3-3); got $range_modulus"))
    (isnan(integration_interval) || integration_interval > 0) || throw(ArgumentError(
        "TDMSegmentMeta: INTEGRATION_INTERVAL is a positive number of seconds (§3.3, table 3-3); got $integration_interval"))
    (length(transmit_delays) == length(receive_delays) == length(participants)) || throw(ArgumentError(
        "TDMSegmentMeta: transmit_delays and receive_delays have one entry per participant"))
    all(d -> d >= 0, transmit_delays) && all(d -> d >= 0, receive_delays) || throw(ArgumentError(
        "TDMSegmentMeta: TRANSMIT_DELAY_n and RECEIVE_DELAY_n are zero or positive (table 3-3)"))
    corrections_applied in ("", "YES", "NO") || throw(ArgumentError(
        "TDMSegmentMeta: CORRECTIONS_APPLIED is YES or NO, or empty when the segment gives no correction (table 3-3); " *
        "got $(repr(corrections_applied))"))
    (isfinite(correction_range) && isfinite(correction_doppler)) || throw(ArgumentError(
        "TDMSegmentMeta: CORRECTION_RANGE and CORRECTION_DOPPLER are finite numbers (§4.3.5)"))
    (isempty(corrections_applied) && (correction_range != 0 || correction_doppler != 0)) && throw(ArgumentError(
        "TDMSegmentMeta: a segment with a correction says whether it is applied, corrections_applied = \"YES\" or \"NO\" (§3.4.15.3)"))
    meta = TDMSegmentMeta(String(time_system), String.(participants), String(mode), String(path), String(range_units),
                          Float64(integration_interval), String(timetag_ref), String(integration_ref), String(data_quality),
                          Float64(range_modulus), Float64.(transmit_delays), Float64.(receive_delays),
                          String(corrections_applied), Float64(correction_range), Float64(correction_doppler))
    isempty(meta.path) || _path_names(meta)            # a path index beyond the participants is refused here
    return meta
end

# The TDM's time-tag keywords and the observation's.
const _TIMETAG_REFS = Dict("RECEIVE" => :receive, "TRANSMIT" => :transmit)
const _INTEGRATION_REFS = Dict("START" => :start, "MIDDLE" => :middle, "END" => :end)
const _DATA_QUALITIES = ("RAW", "VALIDATED", "DEGRADED")

# The participant numbers of a segment's path.
function _path_steps(meta::TDMSegmentMeta)
    occursin(r"^[1-5](,[1-5])+$", meta.path) || throw(ArgumentError(
        "TDMSegmentMeta: PATH is participant numbers separated by commas with no blanks, such as \"1,2,1\" (table 3-3); got $(repr(meta.path))"))
    steps = parse.(Int, split(meta.path, ','))
    all(i -> i <= length(meta.participants) && !isempty(meta.participants[i]), steps) || throw(ArgumentError(
        "TDMSegmentMeta: PATH $(repr(meta.path)) names a participant the segment does not define"))
    return steps
end

"""The participants of a segment's records, in the order of its `path`."""
_path_names(meta::TDMSegmentMeta) = meta.participants[_path_steps(meta)]

# The fixed delay along a segment's path, s: each leg's transmit delay where it starts and receive
# delay where it ends (table 3-3, TRANSMIT_DELAY_n and RECEIVE_DELAY_n).
function _path_delay(meta::TDMSegmentMeta)
    steps = _path_steps(meta)
    return sum(meta.transmit_delays[a] + meta.receive_delays[b] for (a, b) in zip(steps[1:end-1], steps[2:end]))
end

# =============================================================================
# 5. Constants: what this implementation of CCSDS 503.0-B-2 supports
# =============================================================================

const TDM_VERSION = "2.0"

# The TIME_SYSTEM values of the SANA registry (§3.3, annex B) that AstroEpochs models. GPS, SCLK,
# UT1 and the others are refused as not supported.
const ALLOWED_TIME_SYSTEMS = ("UTC", "TAI", "TT", "TDB", "TCG", "TCB")

const ALLOWED_MODES        = ("SEQUENTIAL",)            # SINGLE_DIFF is refused
const ALLOWED_RANGE_UNITS  = ("km", "s", "RU")          # §3.5.2.7; RU is refused when read

# The metadata keys every segment must define (table 3-3, `Mandatory`), besides META_START and
# META_STOP. MODE and PATH are required too wherever range or Doppler is read (§3.3.2).
const REQUIRED_META_KEYS = ("TIME_SYSTEM", "PARTICIPANT_1")

# Table 3-2: the header keywords, in the order the specification fixes (§3.2.3).
const _HEADER_ORDER = ("CCSDS_TDM_VERS", "COMMENT", "CREATION_DATE", "ORIGINATOR", "MESSAGE_ID")

# Table 3-3: the metadata keywords, in the order the specification fixes (§3.3.1.8). An indexed
# keyword, `_n`, stands for all five of its indices, which may come in any order among themselves.
# EPHEMERIS_NAME is also accepted without an index, as the specification's example E-17 writes it.
const _META_ORDER = ("COMMENT", "TRACK_ID", "DATA_TYPES", "TIME_SYSTEM", "START_TIME", "STOP_TIME",
    "PARTICIPANT_n", "MODE", "PATH", "PATH_1", "PATH_2", "EPHEMERIS_NAME_n", "EPHEMERIS_NAME", "TRANSMIT_BAND",
    "RECEIVE_BAND", "TURNAROUND_NUMERATOR", "TURNAROUND_DENOMINATOR", "TIMETAG_REF",
    "INTEGRATION_INTERVAL", "INTEGRATION_REF", "FREQ_OFFSET", "RANGE_MODE", "RANGE_MODULUS",
    "RANGE_UNITS", "ANGLE_TYPE", "REFERENCE_FRAME", "INTERPOLATION", "INTERPOLATION_DEGREE",
    "DOPPLER_COUNT_BIAS", "DOPPLER_COUNT_SCALE", "DOPPLER_COUNT_ROLLOVER", "TRANSMIT_DELAY_n",
    "RECEIVE_DELAY_n", "DATA_QUALITY", "CORRECTION_ANGLE_1", "CORRECTION_ANGLE_2",
    "CORRECTION_DOPPLER", "CORRECTION_MAG", "CORRECTION_RANGE", "CORRECTION_RCS",
    "CORRECTION_RECEIVE", "CORRECTION_TRANSMIT", "CORRECTION_ABERRATION_YEARLY",
    "CORRECTION_ABERRATION_DIURNAL", "CORRECTIONS_APPLIED")

# Table 3-5: the data keywords. An indexed keyword stands for its five indices; RECEIVE_FREQ also
# comes without one (§3.5.2.8).
const _DATA_KEYWORDS = ("ANGLE_1", "ANGLE_2", "CARRIER_POWER", "CLOCK_BIAS", "CLOCK_DRIFT",
    "DOPPLER_COUNT", "DOPPLER_INSTANTANEOUS", "DOPPLER_INTEGRATED", "DOR", "MAG", "PC_N0", "PR_N0",
    "PRESSURE", "RANGE", "RCS", "RECEIVE_FREQ_n", "RECEIVE_FREQ", "RECEIVE_PHASE_CT_n", "RHUMIDITY",
    "STEC", "TEMPERATURE", "TRANSMIT_FREQ_n", "TRANSMIT_FREQ_RATE_n", "TRANSMIT_PHASE_CT_n",
    "TROPO_DRY", "TROPO_WET", "VLBI_DELAY")

# Data keywords read and ignored: signal strength, which no measurement model uses.
const _IGNORED_DATA = ("CARRIER_POWER", "PC_N0", "PR_N0")

# The kind of tracking data each refused data keyword is, for the error that refuses it.
const _DATA_KINDS = Dict(
    "ANGLE_1" => "angles", "ANGLE_2" => "angles", "CLOCK_BIAS" => "clock bias",
    "CLOCK_DRIFT" => "clock drift", "DOPPLER_COUNT" => "Doppler counts", "DOR" => "delta-DOR",
    "MAG" => "optical magnitude", "PRESSURE" => "weather", "RCS" => "radar cross section",
    "RECEIVE_FREQ_n" => "received frequency", "RECEIVE_FREQ" => "received frequency",
    "RECEIVE_PHASE_CT_n" => "received phase counts", "RHUMIDITY" => "weather",
    "STEC" => "line-of-sight ionosphere", "TEMPERATURE" => "weather",
    "TRANSMIT_FREQ_n" => "transmitted frequency", "TRANSMIT_FREQ_RATE_n" => "transmitted frequency rate",
    "TRANSMIT_PHASE_CT_n" => "transmitted phase counts", "TROPO_DRY" => "troposphere delay",
    "TROPO_WET" => "troposphere delay", "VLBI_DELAY" => "VLBI delay")

# A keyword with an index 1 to 5 as its `_n` form; any other keyword as itself.
function _generic_key(key::AbstractString)
    m = match(r"^(.*)_([1-5])$", key)
    m === nothing && return String(key)
    base = m.captures[1] * "_n"
    return base in _META_ORDER || base in _DATA_KEYWORDS ? base : String(key)
end

# =============================================================================
# 6. Values: the syntax of §4
# =============================================================================

# A located reader error: the file, the line, what is wrong, and the section it breaks.
_where(path, lineno) = "$path line $lineno"

# §4.3.2 to §4.3.5: an integer, a fixed-point or a floating-point number. NaN and infinities are not
# TDM values (§4.3.5, note).
const _NUMBER = r"^[+-]?\d+(\.\d+)?([eE][+-]?\d+)?$"

function _tdm_number(s::AbstractString, where, what)
    occursin(_NUMBER, s) || throw(ArgumentError(
        "read_records: $where: $what = $(repr(s)) is not a number as §4.3 defines one; NaN and infinities are not allowed"))
    return parse(Float64, s)
end

function _tdm_integer(s::AbstractString, where, what)
    v = tryparse(Int32, s)
    v === nothing && throw(ArgumentError(
        "read_records: $where: $what = $(repr(s)) is not an integer (§4.3.2)"))
    return Int(v)
end

# §4.3.9: YYYY-MM-DDThh:mm:ss[.d…][Z] or YYYY-DDDThh:mm:ss[.d…][Z]. `Z` marks UTC only. The seconds
# may be left out, hh:mm meaning hh:mm:00: the specification's own examples E-7 and E-16 write
# CREATION_DATE that way.
const _CALENDAR_TIME = r"^(\d{4})-(\d{2})-(\d{2})T(\d{2}):(\d{2})(?::(\d{2}(?:\.\d+)?))?(Z?)$"
const _DAY_OF_YEAR_TIME = r"^(\d{4})-(\d{3})T(\d{2}):(\d{2})(?::(\d{2}(?:\.\d+)?))?(Z?)$"

_leap_year(y) = (y % 4 == 0 && y % 100 != 0) || y % 400 == 0

function _month_day(y, doy)
    lengths = (31, _leap_year(y) ? 29 : 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
    for (m, n) in enumerate(lengths)
        doy <= n && return m, doy
        doy -= n
    end
    return 0, 0
end

function _tdm_time(s::AbstractString, scale, scale_name::AbstractString, where, what)
    bad() = ArgumentError("read_records: $where: $what = $(repr(s)) is not an epoch in the form " *
                          "YYYY-MM-DDThh:mm:ss[.d] or YYYY-DDDThh:mm:ss[.d] (§4.3.9)")
    c = match(_CALENDAR_TIME, s)
    if c !== nothing
        y, mo, d, h, mi, sec, z = parse(Int, c[1]), parse(Int, c[2]), parse(Int, c[3]), c[4], c[5], something(c[6], "00"), c[7]
    else
        c = match(_DAY_OF_YEAR_TIME, s)
        c === nothing && throw(bad())
        y = parse(Int, c[1])
        doy = parse(Int, c[2])
        1 <= doy <= (_leap_year(y) ? 366 : 365) || throw(bad())
        mo, d = _month_day(y, doy)
        h, mi, sec, z = c[3], c[4], something(c[5], "00"), c[6]
    end
    (z == "Z" && scale_name != "UTC") && throw(ArgumentError(
        "read_records: $where: $what = $(repr(s)) ends in Z, which marks UTC (§4.3.9), but the time system is $scale_name"))
    iso = @sprintf("%04d-%02d-%02dT%s:%s:%s", y, mo, d, h, mi, sec)
    try
        return Time(iso, scale, ISOT())
    catch e
        e isa ArgumentError || rethrow()
        throw(bad())
    end
end

# The time between two epochs of one scale, s, from their two-part Julian dates so that
# microseconds survive.
_seconds_between(a::Time, b::Time) = ((a.jd1 - b.jd1) + (a.jd2 - b.jd2)) * 86400.0

# A text value compared without regard to case (§4.3.7).
_text(v::AbstractString) = uppercase(v)

function _scale_tag(time_system::AbstractString)
    s = uppercase(strip(time_system))
    if !(s in ALLOWED_TIME_SYSTEMS)
        allowed = join(ALLOWED_TIME_SYSTEMS, ", ")
        throw(ArgumentError(
            "TIME_SYSTEM must be one of $allowed; got $(repr(time_system))"))
    end
    s == "UTC" ? UTC() :
    s == "TAI" ? TAI() :
    s == "TT"  ? TT()  :
    s == "TDB" ? TDB() :
    s == "TCG" ? TCG() :
    s == "TCB" ? TCB() :
    # Unreachable: the membership test above admits only tags this chain maps. It is here so
    # that adding a tag to ALLOWED_TIME_SYSTEMS without adding it here fails loudly (§9.7)
    # rather than falling off the end of the chain.
    throw(ArgumentError(                                              # COV_EXCL_LINE
        "TIME_SYSTEM $(repr(s)) is listed in ALLOWED_TIME_SYSTEMS " *  # COV_EXCL_LINE
        "but has no AstroEpochs scale tag; add one to _scale_tag"))    # COV_EXCL_LINE
end

# An epoch in another scale, by AstroEpochs' property conversion.
_in_scale(t::Time, time_system::AbstractString) = getproperty(t, Symbol(lowercase(time_system)))

# An ISOT string with `digits` decimals of the second. Rounding carries, and a time inside a leap
# second reads :60.
_format_isot(t::Time; digits::Int = 6) = isot(t; digits)

# A value as §4.3.5 writes a floating-point number: 16 significant digits, the decimal point in
# the mantissa's second position.
function _format_value(v::Real, describe)
    isfinite(v) || throw(ArgumentError(
        "write_records: an observation along $describe has the value $v, which a TDM cannot hold (§4.3.5)"))
    return @sprintf("%.15E", v)
end

# =============================================================================
# 7. The observation each data line is
# =============================================================================

"""
    tdm_observation(::Val{K}, meta::TDMSegmentMeta, epoch, value, names; where, two_way)
        -> AbstractObservation or String

The observation a TDM data line with keyword `K` is, from its epoch and value, its segment's
metadata, and the participants' names in the order of the segment's `PATH`; or, for data this
reader does not read, a `String` saying what the data is and why, which [`read_records`](@ref)
collects into its warning. `where` locates the line for an error, and `two_way` is the convention
of two-way values the caller gave `read_records`. `value` is the line's value as the file holds it;
a correction the segment says is still to be applied (`CORRECTION_RANGE` or `CORRECTION_DOPPLER`
with `CORRECTIONS_APPLIED = NO`, in `meta`) goes on the observation beside it.

AstroSolve reads `RANGE`, `DOPPLER_INTEGRATED` and `DOPPLER_INSTANTANEOUS`. Every other data
keyword of CCSDS 503.0-B-2 table 3-5 returns the kind of tracking data it is; a package that
defines a kind adds a method for its keyword.

# Example
```julia
using AstroSolve: TDMSegmentMeta
using AstroSolve.TrackingDataIO: tdm_observation
using AstroEpochs: Time, UTC, ISOT

meta = TDMSegmentMeta(time_system = "UTC", participants = ["DSS-14", "Sat"])
t = Time("2020-03-01T00:00:00", UTC(), ISOT())
tdm_observation(Val(:RANGE), meta, t, 4030.6548, ["DSS-14", "Sat", "DSS-14"];
                where = "pass.tdm line 12", two_way = :round_trip)
```
"""
function tdm_observation(::Val{K}, meta::TDMSegmentMeta, epoch, value, names; where, two_way) where {K}
    key = _generic_key(String(K))
    return "$(get(_DATA_KINDS, key, "data")), a kind of tracking data Epicycle does not read from a TDM"
end

"""
    tdm_range_units(meta::TDMSegmentMeta, epoch, value, names; where, two_way)
        -> AbstractObservation or String

The observation a TDM `RANGE` line in range units (`RANGE_UNITS = RU`) is. AstroSolve does not
define range in range units, which needs the uplink frequency history and the range unit the ICD
defines (CCSDS 503.0-B-2 §3.5.2.7), so this returns why; a package that defines DSN sequential
range adds a method.

# Example
```julia
using AstroSolve.TrackingDataIO: tdm_range_units
# The method a package adds:
# tdm_range_units(meta, epoch, value, names; where, two_way) = MyRangeObservation(...)
```
"""
tdm_range_units(meta::TDMSegmentMeta, epoch, value, names; where, two_way) =
    "range in range units (RANGE_UNITS = RU), which is DSN sequential range and needs the uplink " *
    "frequency history; Epicycle reads range in km or seconds"

# The names of a two-way or three-way segment's path (§3.3.2.2, §3.3.2.3), which is what range and
# Doppler are read as here; or, for a one-way or n-way path, why the data is not read. A segment
# with no MODE or PATH does not say who transmitted and who received, which is an error.
function _two_way_names(meta::TDMSegmentMeta, keyword, where)
    meta.mode == "SEQUENTIAL" || throw(ArgumentError(
        "read_records: $where: $keyword needs MODE = SEQUENTIAL in its metadata (§3.3.2); got " *
        (isempty(meta.mode) ? "no MODE" : "MODE = $(meta.mode)")))
    isempty(meta.path) && throw(ArgumentError(
        "read_records: $where: $keyword needs a PATH in its metadata, which says who transmitted and who received (§3.3.2)"))
    names = _path_names(meta)
    length(names) == 3 && return names
    length(names) == 2 && return "one-way $keyword (PATH = $(meta.path)); Epicycle reads two-way and three-way data"
    return "$(length(names) - 1)-leg $keyword (PATH = $(meta.path)); Epicycle reads two-way and three-way data"
end

# A two-way value as the file gives it, to the round-trip value the observations hold. CCSDS
# 503.0-B-2 leaves it to the ICD whether two-way range and integrated Doppler are the round trip or
# half of it (§3.5.2.3, §3.5.2.7).
_round_trip(value, two_way) = two_way === :half ? 2value : value

# The corrections a segment says are still to be added to its range and Doppler values (§3.4.15),
# in the file's units; zero when there are none or they are already applied.
_pending_range(meta::TDMSegmentMeta) = meta.corrections_applied == "NO" ? meta.correction_range : 0.0
_pending_doppler(meta::TDMSegmentMeta) = meta.corrections_applied == "NO" ? meta.correction_doppler : 0.0

function tdm_observation(::Val{:RANGE}, meta::TDMSegmentMeta, epoch, value, names; where, two_way)
    meta.range_units == "RU" && return tdm_range_units(meta, epoch, value, names; where, two_way)
    path = _two_way_names(meta, "RANGE", where)
    path isa String && return path
    km = meta.range_units == "s" ? 299792.458 : 1.0                   # light seconds to km
    return TwoWayRangeObservation(epoch, _round_trip(km * value, two_way), path; timetag = _TIMETAG_REFS[meta.timetag_ref],
                                  delay = _path_delay(meta), modulus = _round_trip(km * meta.range_modulus, two_way),
                                  correction = _round_trip(km * _pending_range(meta), two_way))
end

function tdm_observation(::Val{:DOPPLER_INTEGRATED}, meta::TDMSegmentMeta, epoch, value, names; where, two_way)
    path = _two_way_names(meta, "DOPPLER_INTEGRATED", where)
    path isa String && return path
    isnan(meta.integration_interval) && throw(ArgumentError(
        "read_records: $where: DOPPLER_INTEGRATED is the mean range rate over INTEGRATION_INTERVAL, " *
        "which the segment's metadata does not give (§3.5.2.3)"))
    isempty(meta.integration_ref) && throw(ArgumentError(
        "read_records: $where: DOPPLER_INTEGRATED needs INTEGRATION_REF, which says whether the epoch is the " *
        "start, middle or end of the count; the segment's metadata does not give it, and the specification " *
        "has no default (§3.3, table 3-3)"))
    return TwoWayDopplerObservation(epoch, _round_trip(value, two_way), path; count_time = meta.integration_interval,
                                    timetag = _TIMETAG_REFS[meta.timetag_ref],
                                    integration_ref = _INTEGRATION_REFS[meta.integration_ref],
                                    delay = _path_delay(meta), correction = _round_trip(_pending_doppler(meta), two_way))
end

function tdm_observation(::Val{:DOPPLER_INSTANTANEOUS}, meta::TDMSegmentMeta, epoch, value, names; where, two_way)
    path = _two_way_names(meta, "DOPPLER_INSTANTANEOUS", where)
    path isa String && return path
    return TwoWayDopplerObservation(epoch, _round_trip(value, two_way), path; count_time = 0.0,
                                    timetag = _TIMETAG_REFS[meta.timetag_ref], delay = _path_delay(meta),
                                    correction = _round_trip(_pending_doppler(meta), two_way))
end

# =============================================================================
# 8. Writer: CCSDS_KVN
# =============================================================================

# The data keyword each kind of observation is written under. A kind a TDM cannot hold has none.
_tdm_keyword(::TwoWayRangeObservation) = "RANGE"
_tdm_keyword(o::TwoWayDopplerObservation) = o.count_time > 0 ? "DOPPLER_INTEGRATED" : "DOPPLER_INSTANTANEOUS"
_tdm_keyword(o::AbstractObservation) = throw(ArgumentError(
    "write_records: a TDM holds two-way range and two-way Doppler; got a $(_kind_name(o)) observation"))

"""
    write_records(file::TDMFile{CCSDS_KVN}, observations, header,
                  metas::AbstractVector{TDMSegmentMeta})
    write_records(file, observations, header, meta::TDMSegmentMeta)

Write `observations` to `file.path` as a CCSDS 503.0-B-2 KVN tracking data message.

# Arguments
- `file`         — the destination, whose `format` selects the KVN writer.
- `observations` — the two-way range and Doppler observations to write. Each contributes one
  data line: `RANGE`, `DOPPLER_INTEGRATED` for a Doppler with a count interval, or
  `DOPPLER_INSTANTANEOUS` for one with a count of zero.
- `header`       — the `CREATION_DATE` and `ORIGINATOR` keywords.
- `metas`        — one segment per entry. A single `meta` writes one segment.

# Notes
One segment is emitted per meta, with its keywords in the order the specification fixes (table
3-3). An observation is routed to the segment whose participants, in the order of its path, the
observation's own participants fit, and observations are sorted by epoch within each segment. An
observation that names no participant belongs to the only meta when there is one; with two or
more metas it has no segment and is refused, as is one that fits two.

A meta that no observation matches is dropped rather than written, because a TDM segment with no
data lines is malformed (§3.4.1).

Epochs are written in the segment's `TIME_SYSTEM` to the microsecond. `START_TIME` and `STOP_TIME`
are derived from the observations in each segment, in UTC as §4.3.10 requires. Values are written
with 16 significant digits (§4.3.5). Range is written in km and two-way values as the round trip,
the convention [`read_records`](@ref) assumes by default.

The observations of a segment must agree on their time tag, which is written as `TIMETAG_REF`
when it is transmission, and on their count interval, which is written with `INTEGRATION_INTERVAL`
and `INTEGRATION_REF` for integrated Doppler.

# Returns
`file`, unchanged, so a write can be piped straight into `read_records`.

Throws `ArgumentError` when `observations` or `metas` is empty, when a meta names a `TIME_SYSTEM`
or `MODE` outside the supported subset, when two metas describe the same participants, when an
observation is of a kind a TDM does not hold, when a segment with range has `range_units` other
than `"km"`, when an observation fits no meta or several, when a segment's observations disagree
on their time tag or count interval, when a Doppler observation's count is unknown (`NaN`), when a
value is not finite, when two observations of one keyword fall on the same microsecond, when the
header's `CREATION_DATE` is not a UTC epoch or its `ORIGINATOR` is empty, or when no observation
matches any meta.

# Example
```julia
using AstroEpochs: Time, TT, ISOT
using AstroSolve

t    = Time("2020-03-01T00:00:00.000", TT(), ISOT())
obs  = [Observation(TwoWayRange, t, 42164.0, "DSS-14")]
meta = TDMSegmentMeta(time_system = "TT", participants = ["DSS-14", "SAT-1"])
file = TDMFile(tempname())
write_records(file, obs, TDMHeader("2020-03-01T00:00:00", "GEN ASTRO"), meta)
back = read_records(file)
```
"""
function write_records end

# The count interval a segment's integrated Doppler shares, or NaN when it has none.
function _segment_interval(meta::TDMSegmentMeta, observations, describe)
    dopplers = [o for o in observations if o isa TwoWayDopplerObservation]
    any(o -> isnan(o.count_time), dopplers) && throw(ArgumentError(
        "write_records: a Doppler observation along $describe has no count interval (count_time = NaN); " *
        "a TDM writes it as DOPPLER_INTEGRATED with its interval or as DOPPLER_INSTANTANEOUS with a count of zero"))
    counts = unique(o.count_time for o in dopplers if o.count_time > 0)
    isempty(counts) && return NaN
    length(counts) == 1 || throw(ArgumentError(
        "write_records: the Doppler observations along $describe have count intervals $(join(counts, ", ")) s, " *
        "and a TDM segment has one INTEGRATION_INTERVAL; write them to separate segments"))
    (isnan(meta.integration_interval) || meta.integration_interval == only(counts)) || throw(ArgumentError(
        "write_records: the segment along $describe says INTEGRATION_INTERVAL = $(meta.integration_interval) s, " *
        "and its Doppler observations are counted over $(only(counts)) s"))
    return only(counts)
end

# The delay and range modulus a segment's observations share, which a TDM segment states once.
function _segment_corrections(observations, describe)
    delays = unique(signal_delay(o) for o in observations)
    moduli = unique(range_modulus(o) for o in observations if o isa TwoWayRangeObservation)
    (length(delays) == 1 && length(moduli) <= 1) || throw(ArgumentError(
        "write_records: the observations along $describe carry different delays or range moduli, and a TDM segment " *
        "states one of each; write them to separate segments"))
    return only(delays), isempty(moduli) ? 0.0 : only(moduli)
end

# The range and Doppler corrections not yet applied that a segment's observations share, which a
# TDM segment states once (§3.4.15).
function _segment_pending(observations, describe)
    one_of(T, what) = begin
        cs = unique(value_correction(o) for o in observations if o isa T)
        length(cs) <= 1 || throw(ArgumentError(
            "write_records: the $what observations along $describe carry different corrections not yet applied " *
            "($(join(cs, ", "))), and a TDM segment states one CORRECTION_$(uppercase(what)) (§3.4.15); " *
            "write them to separate segments"))
        isempty(cs) ? 0.0 : only(cs)
    end
    return one_of(TwoWayRangeObservation, "range"), one_of(TwoWayDopplerObservation, "Doppler")
end

# The CORRECTION_* lines of a segment: those its observations carry, not yet applied; or, when they
# carry none, those the meta says the data already holds.
function _correction_lines(meta::TDMSegmentMeta, range_corr, doppler_corr, along)
    lines = String[]
    if range_corr != 0 || doppler_corr != 0
        meta.corrections_applied == "YES" && (meta.correction_range != 0 || meta.correction_doppler != 0) &&
            throw(ArgumentError(
                "write_records: the segment along $along says its corrections are applied (CORRECTIONS_APPLIED = YES), " *
                "and its observations carry corrections not yet applied; a TDM segment is one or the other (§3.4.15.3)"))
        doppler_corr != 0 && push!(lines, "CORRECTION_DOPPLER = " * _format_value(doppler_corr, along))     # table 3-3 order
        range_corr != 0 && push!(lines, "CORRECTION_RANGE = " * _format_value(range_corr, along))
        push!(lines, "CORRECTIONS_APPLIED = NO")
    elseif meta.corrections_applied == "YES" && (meta.correction_range != 0 || meta.correction_doppler != 0)
        meta.correction_doppler != 0 && push!(lines, "CORRECTION_DOPPLER = " * _format_value(meta.correction_doppler, along))
        meta.correction_range != 0 && push!(lines, "CORRECTION_RANGE = " * _format_value(meta.correction_range, along))
        push!(lines, "CORRECTIONS_APPLIED = YES")
    end
    return lines
end

# The time tag a segment's observations share, as the TDM's keywords. Only an integrated Doppler
# observation has a place in its count.
function _segment_tags(observations, describe)
    tags = unique(timetag(o) for o in observations)
    refs = unique(integration_ref(o) for o in observations if o isa TwoWayDopplerObservation && o.count_time > 0)
    (length(tags) == 1 && length(refs) <= 1) || throw(ArgumentError(
        "write_records: the observations along $describe are tagged differently, and a TDM segment has one " *
        "TIMETAG_REF and INTEGRATION_REF; write them to separate segments"))
    rev(d, v) = only(k for (k, s) in d if s === v)
    return rev(_TIMETAG_REFS, only(tags)), rev(_INTEGRATION_REFS, isempty(refs) ? :middle : only(refs))
end

function write_records(file::TDMFile{CCSDS_KVN},
                       observations::AbstractVector{<:AbstractObservation},
                       header::TDMHeader,
                       metas::AbstractVector{TDMSegmentMeta})
    isempty(observations) && throw(ArgumentError(
        "write_records: observations must hold at least one observation; got an empty vector"))
    isempty(metas) && throw(ArgumentError(
        "write_records: metas must hold at least one segment; got an empty vector"))
    (occursin(_CALENDAR_TIME, header.creation_date) || occursin(_DAY_OF_YEAR_TIME, header.creation_date)) ||
        throw(ArgumentError(
            "write_records: CREATION_DATE is a UTC epoch such as \"2020-03-01T00:00:00\" (§3.2.6, §4.3.9); " *
            "got $(repr(header.creation_date))"))
    isempty(strip(header.originator)) && throw(ArgumentError(
        "write_records: ORIGINATOR names who made the file and is mandatory (table 3-2); got an empty string"))

    for meta in metas
        meta.time_system in ALLOWED_TIME_SYSTEMS ||
            throw(ArgumentError(
                "write_records: meta TIME_SYSTEM must be one of " *
                "$(join(ALLOWED_TIME_SYSTEMS, ", ")); got $(repr(meta.time_system))"))
        meta.mode in ALLOWED_MODES ||
            throw(ArgumentError(
                "write_records: meta MODE must be one of " *
                "$(join(ALLOWED_MODES, ", ")); got $(repr(meta.mode))"))
    end

    # No two metas may describe the same participants (segment routing would be ambiguous).
    names = [_path_names(m) for m in metas]
    describe(ns) = join(ns, " → ")
    for (i, ni) in enumerate(names), j in 1:i - 1
        ni == names[j] && throw(ArgumentError(
            "write_records: each segment meta must carry distinct participants, " *
            "since observations are routed to segments by them; got $(describe(ni)) twice"))
    end

    foreach(_tdm_keyword, observations)

    # Route each observation to the meta its participants fit. One naming none belongs to the only
    # meta when there is one.
    groups = [AbstractObservation[] for _ in metas]
    for (i, o) in pairs(observations)
        ps = _participants(o)
        if all(isempty, ps)
            length(metas) == 1 ||
                throw(ArgumentError(
                    "write_records: observation $i must name its participants when more than one " *
                    "segment meta is given, since there is no single segment to route it to; " *
                    "got no names with $(length(metas)) metas"))
            push!(groups[1], o)
            continue
        end
        fits = findall(ns -> _names_match(ps, ns), names)
        isempty(fits) &&
            throw(ArgumentError(
                "write_records: observation $i must fit a segment meta's participants; " *
                "got $(describe(ps)), and the metas describe " *
                "$(join((describe(ns) for ns in names), "; "))"))
        length(fits) == 1 ||
            throw(ArgumentError(
                "write_records: observation $i, $(describe(ps)), fits $(length(fits)) segment metas; " *
                "name more of its participants to tell them apart"))
        push!(groups[only(fits)], o)
    end

    # Drop metas whose group is empty — a TDM segment with no data
    # lines is malformed.  If *all* groups are empty, that's an error
    # because the user asked us to write nothing.
    kept = [k for k in eachindex(metas) if !isempty(groups[k])]
    isempty(kept) &&
        throw(ArgumentError(
            "write_records: at least one observation must match a segment meta, or the file would " *
            "have no data lines; none of the $(length(observations)) observations matched"))
    nonempty_metas = metas[kept]
    nonempty_groups = groups[kept]

    for (meta, group) in zip(nonempty_metas, nonempty_groups)
        any(o -> o isa TwoWayRangeObservation, group) && meta.range_units != "km" && throw(ArgumentError(
            "write_records: two-way range is written in km, and the segment along $(describe(_path_names(meta))) " *
            "says RANGE_UNITS = $(meta.range_units)"))
    end

    # Each segment's lines, built before the file is opened so that a refusal leaves no file behind.
    segments = map(zip(nonempty_metas, nonempty_groups)) do (meta, group)
        along = describe(_path_names(meta))
        epochs = [_in_scale(_epoch(o), meta.time_system) for o in group]
        order = sortperm(epochs; by = t -> _seconds_between(t, epochs[1]))
        sorted, epochs = group[order], epochs[order]
        tag_ref, count_ref = _segment_tags(sorted, along)
        interval = _segment_interval(meta, sorted, along)
        delay, modulus = _segment_corrections(sorted, along)
        range_corr, doppler_corr = _segment_pending(sorted, along)

        lines = String[]
        push!(lines, "META_START")
        push!(lines, "TIME_SYSTEM = " * meta.time_system)
        push!(lines, "START_TIME = " * _format_isot(_epoch(sorted[1]).utc))
        push!(lines, "STOP_TIME = " * _format_isot(_epoch(sorted[end]).utc))
        for (k, p) in enumerate(meta.participants)
            push!(lines, "PARTICIPANT_$k = " * p)
        end
        push!(lines, "MODE = " * meta.mode)
        push!(lines, "PATH = " * meta.path)
        tag_ref == "RECEIVE" || push!(lines, "TIMETAG_REF = " * tag_ref)
        if isfinite(interval)
            push!(lines, "INTEGRATION_INTERVAL = " * _format_value(interval, along))
            push!(lines, "INTEGRATION_REF = " * count_ref)
        end
        modulus > 0 && push!(lines, "RANGE_MODULUS = " * _format_value(modulus, along))
        any(o -> o isa TwoWayRangeObservation, sorted) && push!(lines, "RANGE_UNITS = km")
        # The whole delay along the path as the first participant's transmit delay, which the path
        # counts once whatever its legs.
        delay > 0 && push!(lines, "TRANSMIT_DELAY_$(first(_path_steps(meta))) = " * _format_value(delay, along))
        meta.data_quality == "RAW" || push!(lines, "DATA_QUALITY = " * meta.data_quality)
        append!(lines, _correction_lines(meta, range_corr, doppler_corr, along))
        push!(lines, "META_STOP")
        push!(lines, "DATA_START")
        seen = Set{Tuple{String,String}}()
        for (o, t) in zip(sorted, epochs)
            key, stamp = _tdm_keyword(o), _format_isot(t)
            (key, stamp) in seen && throw(ArgumentError(
                "write_records: two $key observations along $along fall on $stamp, and a keyword and timetag " *
                "appear once in a segment (§3.4.11)"))
            push!(seen, (key, stamp))
            push!(lines, key * " = " * stamp * " " * _format_value(_value(o), along))
        end
        push!(lines, "DATA_STOP")
        lines
    end

    open(file.path, "w") do io
        # Header
        println(io, "CCSDS_TDM_VERS = ", TDM_VERSION)
        println(io, "CREATION_DATE = ", header.creation_date)
        println(io, "ORIGINATOR = ", header.originator)
        for lines in segments
            println(io)
            foreach(l -> println(io, l), lines)
        end
    end

    return file
end

# Single-segment convenience overload.  Every observation (if it names participants) must fit the meta's.
write_records(file::TDMFile{CCSDS_KVN},
              observations::AbstractVector{<:AbstractObservation},
              header::TDMHeader,
              meta::TDMSegmentMeta) =
    write_records(file, observations, header, TDMSegmentMeta[meta])

"""
    write_records(file::TDMFile{CCSDS_KVN}, observations; originator = "EPICYCLE")

Write `observations` as a CCSDS TDM with the header and segments made from them: one segment for
each signal path the observations take, its participants in the path's order, in the time scale
of the observations' epochs, with `CREATION_DATE` the time of writing and `ORIGINATOR` as given.
What a [`simulate`](@ref) run makes is written this way.

# Example
```julia
records = simulate(simulated, propagator; span = (epoch, epoch + 2), dt = 10.0)
tdm = write_records(TDMFile("simulated.tdm"), records)
tracking = measurements(tdm, sat, stations)
```
"""
function write_records(file::TDMFile{CCSDS_KVN}, observations::AbstractVector{<:AbstractObservation};
                       originator::AbstractString = "EPICYCLE")
    isempty(observations) && throw(ArgumentError(
        "write_records: observations must hold at least one observation; got an empty vector"))
    scale = string(nameof(typeof(_epoch(first(observations)).scale)))
    metas = [_segment_for(String.(names), scale) for names in unique(_participants(o) for o in observations)]
    now = first(Time(2440587.5 + time() / 86400, UTC(), JD()).isot, 19)         # Unix time to UTC
    return write_records(file, observations, TDMHeader(now, originator), metas)
end

# The segment of one signal path: a round trip from one station is PATH 1,2,1 over two participants.
_segment_for(names, scale) = length(names) == 3 && names[1] == names[3] ?
    TDMSegmentMeta(time_system = scale, participants = names[1:2], path = "1,2,1") :
    TDMSegmentMeta(time_system = scale, participants = names, path = join(eachindex(names), ","))

# =============================================================================
# 9. Reader: CCSDS_KVN
# =============================================================================

"""
    read_records(file::TDMFile{CCSDS_KVN}) -> Vector{AbstractObservation}

Read `file.path` as a CCSDS 503.0-B-2 KVN tracking data message (Blue Book, June 2020).

# Arguments
- `file` — the source, whose `format` selects the KVN reader and whose `two_way` says how the
  file defines two-way and three-way data.

# Notes
The reader reads everything it can and says what it did not use. A `RANGE` line is a two-way
range observation in km (a segment with `RANGE_UNITS = s` gives the light time, converted to km),
a `DOPPLER_INTEGRATED` line a two-way Doppler observation in km/s with the segment's
`INTEGRATION_INTERVAL` as its count, and a `DOPPLER_INSTANTANEOUS` line one with a count of zero.
Range and Doppler need `MODE = SEQUENTIAL` and a two-way or three-way `PATH`. Each observation
keeps its segment's `TIMETAG_REF` and `INTEGRATION_REF`, and the epoch is never moved.

What changes a value is carried, not dropped, and each value is what the file holds. A correction
the segment says is still to be added (`CORRECTION_RANGE` or `CORRECTION_DOPPLER` with
`CORRECTIONS_APPLIED = NO`, "corrections that ... should be added to the data", §3.4.15 and table
3-3), the delay along the path (`TRANSMIT_DELAY_n`, `RECEIVE_DELAY_n`) and the range ambiguity
(`RANGE_MODULUS`) go on the observation, and the measurement model includes them; one that cannot
is refused when the problem is built. Corrections already applied are kept in the segment's
metadata.

Everything else the file holds and the reader does not use is collected into one warning per
file, naming each keyword or data type, how many lines or segments hold it, and why it was not
used: data of kinds Epicycle does not read (angles, frequency and phase, media, weather, clocks,
differenced data, range in range units, one-way data), metadata no model uses, and departures from
the specification that leave the meaning clear (line length, keyword case, order, comment
placement, missing optional keywords, records out of time order, `START_TIME` and `STOP_TIME`
that do not bracket the data).

An error is raised only where the meaning cannot be determined or the data is unusable: a value
or epoch that does not parse, `NaN` or an infinity, a version other than 2.0, a missing or
unsupported `TIME_SYSTEM`, range or Doppler without `MODE` and `PATH`, integrated Doppler without
`INTEGRATION_INTERVAL` or `INTEGRATION_REF` (which has no default), a time tag or unit outside the
specification's list, a correction with no `CORRECTIONS_APPLIED`, two records of one keyword at one
epoch with different values, and sections that are not closed or are nested. An error names the
file, the line, the keyword and value, and the section broken.

What happens to each keyword:

| Keyword | Section | Handling |
|:--|:--|:--|
| `CCSDS_TDM_VERS` | 3.2 | read; must be `2.0` |
| `CREATION_DATE`, `ORIGINATOR` | 3.2 | read; noted when missing |
| `MESSAGE_ID`, `COMMENT` | 3.2, 4.5 | `MESSAGE_ID` noted as unused; comments skipped |
| `TIME_SYSTEM` | 3.3 | read; UTC, TAI, TT, TDB, TCG or TCB; a segment in another is noted and skipped |
| `START_TIME`, `STOP_TIME` | 3.3 | read; UTC; noted when they do not bracket the data |
| `PARTICIPANT_n` | 3.3.1.9 | read |
| `MODE` | 3.3.2 | read; a `SINGLE_DIFF` segment is noted and skipped |
| `PATH` | 3.3.2 | read; one-way and n-way data noted and skipped |
| `TIMETAG_REF` | 3.3, 3.4.9 | read; absent means reception, as §3.4.9 gives for received data |
| `INTEGRATION_INTERVAL`, `INTEGRATION_REF` | 3.3 | read; both required for `DOPPLER_INTEGRATED` |
| `RANGE_UNITS` | 3.3, 3.5.2.7 | read; default `km` |
| `RANGE_MODULUS` | 3.3 | read onto each range observation |
| `TRANSMIT_DELAY_n`, `RECEIVE_DELAY_n` | 3.3 | read; their sum along the path goes onto each observation |
| `CORRECTION_RANGE`, `CORRECTION_DOPPLER`, `CORRECTIONS_APPLIED` | 3.3, 3.4.15 | read into the metadata; a correction not yet applied is carried on each observation |
| `DATA_QUALITY` | 3.3 | read into the metadata; `DEGRADED` is noted |
| `DATA_TYPES` | 3.3 | read; noted when it differs from the data |
| every other metadata keyword of table 3-3 | 3.3 | noted as unused, with the reason |
| `RANGE`, `DOPPLER_INTEGRATED`, `DOPPLER_INSTANTANEOUS` | 3.5.2 | read as observations |
| every other data keyword of table 3-5 | 3.5 | noted and skipped, unless a package reads it ([`tdm_observation`](@ref TrackingDataIO.tdm_observation)) |

A file may carry several META/DATA segments, which is how one file holds passes from more than
one ground station. Each observation names its enclosing segment's participants in the order of
its `PATH`, so the stations and spacecraft a measurement came from survive the read and an
estimator can pick the matching measurement. Observations come back in file order, and each epoch
is parsed in the time scale its segment declares.

# Returns
The observations, as every reader returns them.

# Example
<!-- doc-fragment -->
```julia
observations = read_records(TDMFile("pass.tdm"))
epochs = [o.epoch for o in observations]
```
"""
read_records(file::TDMFile{CCSDS_KVN}) = first(_read_tdm(file))

# The observations, the header and one TDMSegmentMeta per segment in file order, which the tests
# check a write against.
function _read_tdm(file::TDMFile{CCSDS_KVN})
    isfile(file.path) || throw(ArgumentError(
        "read_records: file.path must name a readable file; got $(repr(file.path))"))
    lines = open(readlines, file.path)
    return _read_tdm(file.path, lines, file.two_way)
end

# What a file held that the reader did not use, by item, with a count and the reason: the content
# of the one warning a read gives.
struct _Notes
    order::Vector{String}
    count::Dict{String,Int}
    unit::Dict{String,String}
    why::Dict{String,String}
end
_Notes() = _Notes(String[], Dict{String,Int}(), Dict{String,String}(), Dict{String,String}())

function _note!(n::_Notes, item, unit, why)
    haskey(n.count, item) || (push!(n.order, item); n.count[item] = 0; n.unit[item] = unit; n.why[item] = why)
    n.count[item] += 1
    return nothing
end

function _warn_notes(path, n::_Notes, nobs)
    isempty(n.order) && return nothing
    lines = ["  $item ($(n.count[item]) $(n.unit[item])$(n.count[item] == 1 ? "" : "s")): $(n.why[item])" for item in n.order]
    @warn "read_records: $path: read $nobs observation$(nobs == 1 ? "" : "s"). Not used or noted:\n" * join(lines, "\n")
    return nothing
end

# The metadata keywords no model uses, and why. Each is noted once per segment that holds it.
const _UNUSED_META = Dict(
    "TRACK_ID" => "an identifier, which no model needs",
    "EPHEMERIS_NAME_n" => "names an ephemeris file the reader does not load",
    "EPHEMERIS_NAME" => "names an ephemeris file the reader does not load",
    "TRANSMIT_BAND" => "frequency information, which range in km and range rate do not depend on",
    "RECEIVE_BAND" => "frequency information, which range in km and range rate do not depend on",
    "TURNAROUND_NUMERATOR" => "frequency information, which range in km and range rate do not depend on",
    "TURNAROUND_DENOMINATOR" => "frequency information, which range in km and range rate do not depend on",
    "PATH_1" => "a path of differenced data, which this reader does not read",
    "PATH_2" => "a path of differenced data, which this reader does not read",
    "FREQ_OFFSET" => "applies to received frequency, which this reader does not read",
    "RANGE_MODE" => "relates range tones to the uplink, which matters only for range units",
    "ANGLE_TYPE" => "applies to angle data, which this reader does not read",
    "REFERENCE_FRAME" => "applies to angle data, which this reader does not read",
    "INTERPOLATION" => "applies to phase data, which this reader does not read",
    "INTERPOLATION_DEGREE" => "applies to phase data, which this reader does not read",
    "DOPPLER_COUNT_BIAS" => "applies to Doppler counts, which this reader does not read",
    "DOPPLER_COUNT_SCALE" => "applies to Doppler counts, which this reader does not read",
    "DOPPLER_COUNT_ROLLOVER" => "applies to Doppler counts, which this reader does not read")

function _read_tdm(path, lines, two_way)
    notes = _Notes()
    header = Dict{String,String}()
    metas = TDMSegmentMeta[]
    records = AbstractObservation[]

    section = :header                  # :header, :meta, :between, :data
    header_rank = 0                    # the position in table 3-2 of the last header keyword
    meta_rank = 0                      # the position in table 3-3 of the last metadata keyword
    meta_lines = _MetaLines()
    meta = nothing
    seg = nothing                      # the open data section's state
    saw_first = false

    for (lineno, raw) in enumerate(lines)
        where = _where(path, lineno)
        length(raw) <= 254 || _note!(notes, "lines longer than 254 characters", "line",
                                     "§4.2.1 limits a line to 254; read as written")
        if !all(c -> ' ' <= c <= '~', raw)
            _note!(notes, "TAB or other characters that are not printable ASCII", "line",
                   "§4.2.1 allows printable ASCII only; read as blanks")
            raw = map(c -> ' ' <= c <= '~' ? c : ' ', raw)
        end
        line = strip(raw)
        isempty(line) && continue
        is_comment = line == "COMMENT" || startswith(line, "COMMENT ")

        if !saw_first
            saw_first = true
            startswith(line, "CCSDS_TDM_VERS") || _note!(notes, "lines before CCSDS_TDM_VERS", "line",
                                                         "the version opens a TDM (§3.2.1); skipped")
        end

        if line == "META_START"
            section in (:header, :between) || throw(ArgumentError(
                "read_records: $where: META_START must follow the header or a DATA_STOP; " *
                (section === :meta ? "the previous metadata section is still open" : "the data section is still open")))
            section === :header && _check_header(path, header, lineno, notes)
            section = :meta
            meta_rank = 0
            meta_lines = _MetaLines()
            continue
        elseif line == "META_STOP"
            section === :meta || throw(ArgumentError(
                "read_records: $where: META_STOP must close a metadata section opened by META_START; none is open"))
            meta, skip = _segment_meta(path, meta_lines, lineno, notes)
            push!(metas, meta)
            section = :between
            seg = (skip = skip, meta_lines = meta_lines,
                   names = (isempty(meta.path) || skip !== nothing) ? copy(meta.participants) : _path_names(meta),
                   scale = skip === nothing ? _scale_tag(meta.time_system) : UTC(),
                   stamps = Dict{Tuple{String,String},Float64}(), last = Dict{String,Time}(), used = Set{String}(),
                   first_t = Ref{Union{Nothing,Time}}(nothing), last_t = Ref{Union{Nothing,Time}}(nothing),
                   records = Ref(false))
            continue
        elseif line == "DATA_START"
            section === :between || throw(ArgumentError(
                "read_records: $where: DATA_START must follow META_STOP (§3.4.7); " *
                (section === :meta ? "the metadata section is still open" :
                 section === :data ? "the previous data section is still open" :
                 "no metadata section precedes it, and it says what time system and participants the data uses")))
            section = :data
            continue
        elseif line == "DATA_STOP"
            section === :data || throw(ArgumentError(
                "read_records: $where: DATA_STOP must close a data section opened by DATA_START; none is open"))
            _check_data_section(path, seg, lineno, notes)
            section = :between
            continue
        end

        if section === :header
            if is_comment
                header_rank <= 2 || _note!(notes, "comments after the start of the header", "line",
                                           "§4.5.2 places them right after CCSDS_TDM_VERS; skipped")
                header_rank = max(header_rank, 2)
                continue
            end
            kv = _split_kvn(line, where, notes)
            kv === nothing && continue
            k, v = kv
            rank = findfirst(==(k), _HEADER_ORDER)
            if rank === nothing
                _note!(notes, "header keyword $k", "line", "not a header keyword of table 3-2; skipped")
                continue
            end
            if haskey(header, k)
                header[k] == v || throw(ArgumentError(
                    "read_records: $where: $k = $v, and the header already gives $k = $(header[k]) (table 3-2)"))
                _note!(notes, "header keyword $k given twice", "line", "the same value; read once")
                continue
            end
            rank > header_rank || _note!(notes, "header keywords out of order", "line", "§3.2.3 fixes the order; read as written")
            header_rank = max(header_rank, rank)
            header[k] = v
            k == "CCSDS_TDM_VERS" && v != TDM_VERSION && throw(ArgumentError(
                "read_records: $where: CCSDS_TDM_VERS = $v; this reader implements version $TDM_VERSION of the TDM (§3.2.5)"))
            k == "MESSAGE_ID" && _note!(notes, "MESSAGE_ID", "line", "an identifier, which no model needs")
        elseif section === :meta
            if is_comment
                meta_rank == 0 || _note!(notes, "comments inside a metadata section", "line",
                                         "§4.5.2 places them right after META_START; skipped")
                continue
            end
            kv = _split_kvn(line, where, notes)
            kv === nothing && continue
            k, v = kv
            g = _generic_key(k)
            rank = findfirst(==(g), _META_ORDER)
            if rank === nothing
                _note!(notes, "metadata keyword $k", "line", "not a metadata keyword of table 3-3; skipped")
                continue
            end
            if haskey(meta_lines, k)
                meta_lines[k][1] == v || throw(ArgumentError(
                    "read_records: $where: $k = $v, and this metadata section already gives $k = $(meta_lines[k][1])"))
                _note!(notes, "metadata keyword $k given twice", "line", "the same value; read once")
                continue
            end
            # An indexed keyword may repeat its rank, PARTICIPANT_1 then PARTICIPANT_2.
            rank >= meta_rank || _note!(notes, "metadata keywords out of order", "line", "§3.3.1.8 fixes the order; read as written")
            meta_rank = max(meta_rank, rank)
            meta_lines[k] = (v, lineno)
        elseif section === :data
            if is_comment
                seg.records[] && _note!(notes, "comments among the records", "line",
                                        "§4.5.2 places them right after DATA_START; skipped")
                continue
            end
            seg.records[] = true
            kv = _split_kvn(line, where, notes; strict = true)
            k, v = kv
            g = _generic_key(k)
            if !(g in _DATA_KEYWORDS)
                _note!(notes, "data keyword $k", "line", "not a data keyword of table 3-5; skipped")
                continue
            end
            parts = split(v)
            length(parts) == 2 || throw(ArgumentError(
                "read_records: $where: a $k record is $k = <timetag> <value>, separated by a blank (§3.4.1, §4.2.5); got $(repr(line))"))
            if seg.skip !== nothing
                _note!(notes, k, "record", seg.skip)
                continue
            end
            t = _tdm_time(parts[1], seg.scale, meta.time_system, where, "the timetag")
            val = _tdm_number(parts[2], where, k)
            push!(seg.used, k)
            (seg.first_t[] === nothing || _seconds_between(t, seg.first_t[]) < 0) && (seg.first_t[] = t)
            (seg.last_t[] === nothing || _seconds_between(t, seg.last_t[]) > 0) && (seg.last_t[] = t)
            raw_val = val
            r = g in _IGNORED_DATA ? "signal strength, which no model uses" :
                tdm_observation(Val(Symbol(k)), meta, t, val, seg.names; where, two_way)
            # A keyword and timetag appear once in a data section (§3.4.11). A repeat with the same
            # value is read once; with another value it makes data that is read ambiguous, which is an
            # error, and data that is not read is only noted.
            stamp = (k, _format_isot(t))
            if haskey(seg.stamps, stamp)
                if seg.stamps[stamp] == raw_val
                    _note!(notes, "repeated $k records", "record", "the same epoch and value as an earlier one (§3.4.11); read once")
                elseif r isa AbstractString
                    _note!(notes, "$k records repeating an epoch with another value", "record", "not read, so not resolved (§3.4.11)")
                else
                    throw(ArgumentError(
                        "read_records: $where: a second $k record at $(parts[1]) with a different value, $(seg.stamps[stamp]) " *
                        "then $raw_val; a keyword and timetag appear once in a data section (§3.4.11)"))
                end
                continue
            end
            seg.stamps[stamp] = raw_val
            last_t = get(seg.last, k, nothing)
            (last_t !== nothing && _seconds_between(t, last_t) < 0) &&
                _note!(notes, "$k records out of time order", "record", "§3.4.10 orders each keyword's records; read as written")
            seg.last[k] = t
            r isa AbstractString ? _note!(notes, k, "record", r) : push!(records, r)
        else  # :between
            if is_comment
                _note!(notes, "comments between segments", "line", "§4.5.2 places comments in a section; skipped")
                continue
            end
            throw(ArgumentError(
                "read_records: $where: after a data section comes META_START or the end of the file; got $(repr(line))"))
        end
    end

    saw_first || throw(ArgumentError("read_records: $path: the file is empty; a TDM opens with CCSDS_TDM_VERS (§3.2.1)"))
    section === :meta && throw(ArgumentError(
        "read_records: $path: the file ends inside a metadata section; every META_START is closed by META_STOP (§3.3.1.5)"))
    section === :data && throw(ArgumentError(
        "read_records: $path: the file ends inside a data section; every DATA_START is closed by DATA_STOP (§3.4.7)"))
    section === :header && _check_header(path, header, length(lines), notes)
    isempty(metas) && _note!(notes, "a message with no segment", "file", "a TDM body has a metadata and data section (§3.1.3)")

    _warn_notes(path, notes, length(records))
    return records, TDMHeader(get(header, "CREATION_DATE", ""), get(header, "ORIGINATOR", "")), metas
end

# One metadata section's keywords, by keyword, with the line each came from.
const _MetaLines = Dict{String,Tuple{String,Int}}

# A header or metadata line, KEY = VALUE (§4.2.5). A lowercase keyword is read in uppercase and
# noted (§4.2.6). A line that is not KEY = VALUE or has no value is noted and skipped, or with
# `strict`, as for a data record, is an error.
function _split_kvn(line::AbstractString, where, notes; strict::Bool = false)
    parts = split(line, "="; limit = 2)
    k, v = length(parts) == 2 ? (strip(parts[1]), strip(parts[2])) : ("", "")
    if !occursin(r"^[A-Za-z][A-Za-z0-9_]*$", k) || isempty(v)
        strict && throw(ArgumentError(
            "read_records: $where: the line is not KEYWORD = VALUE with a value (§4.2.5, §4.3.1); got $(repr(line))"))
        _note!(notes, "lines that are not KEYWORD = VALUE", "line", "§4.2.5; skipped")
        return nothing
    end
    if k != uppercase(k)
        _note!(notes, "lowercase keywords", "line", "§4.2.6 writes keywords in uppercase; read in uppercase")
        k = uppercase(k)
    end
    return String(k), String(v)
end

function _check_header(path, header, lineno, notes)
    haskey(header, "CCSDS_TDM_VERS") || throw(ArgumentError(
        "read_records: $(_where(path, lineno)): the file has no CCSDS_TDM_VERS, so it is not a TDM this reader " *
        "can interpret; a TDM opens with CCSDS_TDM_VERS = $TDM_VERSION (§3.2.1)"))
    for k in ("CREATION_DATE", "ORIGINATOR")
        haskey(header, k) || _note!(notes, "no $k", "file", "mandatory in the header (table 3-2); read without it")
    end
    if haskey(header, "CREATION_DATE")
        try
            _tdm_time(header["CREATION_DATE"], UTC(), "UTC", "$path header", "CREATION_DATE")
        catch e
            e isa ArgumentError || rethrow()
            _note!(notes, "CREATION_DATE not in the form of §4.3.9", "file", "not used; read as written")
        end
    end
    return nothing
end

# A metadata section's TDMSegmentMeta and why its data is skipped if it is (`nothing` if not).
function _segment_meta(path, ml::_MetaLines, stop_line, notes)
    at(k) = _where(path, ml[k][2])
    val(k) = ml[k][1]
    has(k) = haskey(ml, k)
    skip = nothing

    has("TIME_SYSTEM") || throw(ArgumentError(
        "read_records: $(_where(path, stop_line)): the metadata section has no TIME_SYSTEM, so its epochs " *
        "cannot be read; it is mandatory (table 3-3)"))
    time_system = _text(val("TIME_SYSTEM"))
    if !(time_system in ALLOWED_TIME_SYSTEMS)
        skip = "in a segment with TIME_SYSTEM = $(val("TIME_SYSTEM")), which Epicycle does not model; it models " *
               join(ALLOWED_TIME_SYSTEMS, ", ")
    end

    numbers = [parse(Int, k[end:end]) for k in keys(ml) if _generic_key(k) == "PARTICIPANT_n"]
    has("PARTICIPANT_1") || _note!(notes, "segments without PARTICIPANT_1", "segment", "mandatory (table 3-3); read without it")
    participants = [has("PARTICIPANT_$n") ? val("PARTICIPANT_$n") : "" for n in 1:max(1, maximum(numbers; init = 0))]

    mode = has("MODE") ? _text(val("MODE")) : ""
    mode in ("", "SEQUENTIAL", "SINGLE_DIFF") || throw(ArgumentError(
        "read_records: $(at("MODE")): MODE = $(val("MODE")) is not SEQUENTIAL or SINGLE_DIFF (table 3-3)"))
    mode == "SINGLE_DIFF" && skip === nothing && (skip = "differenced data (MODE = SINGLE_DIFF), which this reader does not read")

    if has("PATH") && skip === nothing
        steps = occursin(r"^[1-5](,[1-5])+$", val("PATH")) ? parse.(Int, split(val("PATH"), ',')) : nothing
        steps === nothing && throw(ArgumentError(
            "read_records: $(at("PATH")): PATH = $(val("PATH")) is not participant numbers separated by commas with no blanks (table 3-3)"))
        all(s -> s <= length(participants) && !isempty(participants[s]), steps) || throw(ArgumentError(
            "read_records: $(at("PATH")): PATH = $(val("PATH")) names a participant the section does not define (table 3-3)"))
    end

    for k in ("START_TIME", "STOP_TIME")
        has(k) || continue
        try
            _tdm_time(val(k), UTC(), "UTC", at(k), k)                 # UTC whatever the TIME_SYSTEM (§4.3.10)
        catch e
            e isa ArgumentError || rethrow()
            _note!(notes, "$k not in the form of §4.3.9", "segment", "used only to check the data's span; not checked")
        end
    end

    timetag_ref = has("TIMETAG_REF") ? _text(val("TIMETAG_REF")) : "RECEIVE"
    timetag_ref in keys(_TIMETAG_REFS) || throw(ArgumentError(
        "read_records: $(at("TIMETAG_REF")): TIMETAG_REF = $(val("TIMETAG_REF")) is not TRANSMIT or RECEIVE (table 3-3)"))
    interval = has("INTEGRATION_INTERVAL") ? _tdm_number(val("INTEGRATION_INTERVAL"), at("INTEGRATION_INTERVAL"), "INTEGRATION_INTERVAL") : NaN
    (isnan(interval) || interval > 0) || throw(ArgumentError(
        "read_records: $(at("INTEGRATION_INTERVAL")): INTEGRATION_INTERVAL = $(val("INTEGRATION_INTERVAL")) is not positive (table 3-3)"))
    integration_ref = has("INTEGRATION_REF") ? _text(val("INTEGRATION_REF")) : ""
    (isempty(integration_ref) || integration_ref in keys(_INTEGRATION_REFS)) || throw(ArgumentError(
        "read_records: $(at("INTEGRATION_REF")): INTEGRATION_REF = $(val("INTEGRATION_REF")) is not START, MIDDLE or END (table 3-3)"))

    range_units = has("RANGE_UNITS") ? val("RANGE_UNITS") : "km"
    units = Dict("KM" => "km", "S" => "s", "RU" => "RU")
    haskey(units, _text(range_units)) || throw(ArgumentError(
        "read_records: $(at("RANGE_UNITS")): RANGE_UNITS = $range_units is not km, s or RU (§3.5.2.7)"))
    range_units = units[_text(range_units)]
    modulus = has("RANGE_MODULUS") ? _tdm_number(val("RANGE_MODULUS"), at("RANGE_MODULUS"), "RANGE_MODULUS") : 0.0
    modulus >= 0 || throw(ArgumentError(
        "read_records: $(at("RANGE_MODULUS")): RANGE_MODULUS = $(val("RANGE_MODULUS")) is negative (table 3-3)"))

    delays = Dict("TRANSMIT_DELAY_n" => zeros(length(participants)), "RECEIVE_DELAY_n" => zeros(length(participants)))
    for k in keys(ml)
        g = _generic_key(k)
        haskey(delays, g) || continue
        d = _tdm_number(val(k), at(k), k)
        d >= 0 || throw(ArgumentError("read_records: $(at(k)): $k = $(val(k)) is negative (table 3-3)"))
        n = parse(Int, k[end:end])
        n <= length(participants) && !isempty(participants[n]) || throw(ArgumentError(
            "read_records: $(at(k)): $k is the delay of a participant the section does not define (table 3-3)"))
        delays[g][n] = d
    end

    quality = has("DATA_QUALITY") ? _text(val("DATA_QUALITY")) : "RAW"
    if !(quality in _DATA_QUALITIES)
        _note!(notes, "DATA_QUALITY = $(val("DATA_QUALITY"))", "segment", "not RAW, VALIDATED or DEGRADED (table 3-3); read as RAW, the default")
        quality = "RAW"
    end
    quality == "DEGRADED" && _note!(notes, "DATA_QUALITY = DEGRADED", "segment",
                                    "the provider marks the segment's data as having quality issues; read, and kept in its metadata")

    # The range and Doppler corrections as the file gives them; one still to be applied goes on each
    # observation, and the value keeps what the file holds (§3.4.15, table 3-3).
    range_corr = doppler_corr = 0.0
    applied = ""
    used_corrections = ("CORRECTION_RANGE", "CORRECTION_DOPPLER")
    if any(has, used_corrections)
        k = first(filter(has, used_corrections))
        has("CORRECTIONS_APPLIED") || throw(ArgumentError(
            "read_records: $(at(k)): $k is given with no CORRECTIONS_APPLIED, so whether the data already holds it " *
            "cannot be told (§3.4.15.3)"))
        applied = _text(val("CORRECTIONS_APPLIED"))
        applied in ("YES", "NO") || throw(ArgumentError(
            "read_records: $(at("CORRECTIONS_APPLIED")): CORRECTIONS_APPLIED = $(val("CORRECTIONS_APPLIED")) is not YES or NO (table 3-3)"))
        has("CORRECTION_RANGE") && (range_corr = _tdm_number(val("CORRECTION_RANGE"), at("CORRECTION_RANGE"), "CORRECTION_RANGE"))
        has("CORRECTION_DOPPLER") && (doppler_corr = _tdm_number(val("CORRECTION_DOPPLER"), at("CORRECTION_DOPPLER"), "CORRECTION_DOPPLER"))
    end

    for k in sort(collect(keys(ml)); by = k -> ml[k][2])
        g = _generic_key(k)
        if haskey(_UNUSED_META, g)
            _note!(notes, g, "segment", _UNUSED_META[g])
        elseif startswith(g, "CORRECTION_") && !(g in used_corrections)
            _note!(notes, g, "segment", "a correction to data this reader does not read")
        elseif g == "CORRECTIONS_APPLIED" && !any(has, used_corrections) && !any(startswith("CORRECTION_"), keys(ml))
            _note!(notes, g, "segment", "given with no correction")
        end
    end

    if has("DATA_TYPES")
        for t in strip.(split(val("DATA_TYPES"), ','))
            _generic_key(t) in _DATA_KEYWORDS || _note!(notes, "DATA_TYPES entry $t", "segment", "not a data keyword of table 3-5")
        end
    end

    meta = TDMSegmentMeta(; time_system = skip === nothing ? time_system : val("TIME_SYSTEM"), participants, mode,
                          path = (has("PATH") && skip === nothing) ? val("PATH") : "",
                          range_units, integration_interval = interval, timetag_ref, integration_ref,
                          data_quality = quality, range_modulus = modulus,
                          transmit_delays = delays["TRANSMIT_DELAY_n"], receive_delays = delays["RECEIVE_DELAY_n"],
                          corrections_applied = applied, correction_range = range_corr, correction_doppler = doppler_corr)
    return meta, skip
end

# The checks a data section's records make together, at its DATA_STOP.
function _check_data_section(path, seg, stop_line, notes)
    seg.records[] || _note!(notes, "data sections with no record", "segment", "a data section has one or more (§3.4.1)")
    seg.skip === nothing || return nothing
    ml = seg.meta_lines
    for (k, bound, sign) in (("START_TIME", seg.first_t[], 1), ("STOP_TIME", seg.last_t[], -1))
        (haskey(ml, k) && bound !== nothing) || continue
        b = try
            _tdm_time(ml[k][1], UTC(), "UTC", _where(path, ml[k][2]), k)
        catch e
            e isa ArgumentError || rethrow()
            continue                                                   # noted with the metadata
        end
        # Allow a microsecond for the rounding of either epoch.
        sign * _seconds_between(bound.utc, b) >= -1e-6 ||
            _note!(notes, "$k that does not bracket the data", "segment", "the span is taken from the records")
    end
    if haskey(ml, "DATA_TYPES")
        listed = Set(strip.(split(ml["DATA_TYPES"][1], ',')))
        listed == seg.used || _note!(notes, "DATA_TYPES that differs from the data", "segment",
                                     "the records are read by their own keywords")
    end
    return nothing
end

# =============================================================================
# 10. Exports
# =============================================================================

export TDMFile,
       AbstractTrackingDataFormat, CCSDS_KVN,
       TDMHeader, TDMSegmentMeta,
       write_records, read_records,
       TDM_VERSION,
       ALLOWED_TIME_SYSTEMS, ALLOWED_MODES, ALLOWED_RANGE_UNITS,
       REQUIRED_META_KEYS

end # module TrackingDataIO
