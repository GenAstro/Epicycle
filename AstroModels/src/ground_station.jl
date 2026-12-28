# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# A ground station is a participant in a measurement: it has a place on a body,
# it moves as that body rotates, and it can see a spacecraft or not. That makes
# it a model, and it owns quantities the way a spacecraft does.

"""
    AbstractGeodeticReference

`AbstractGeodeticReference` is the common type for shapes against which
geodetic latitude, longitude, and altitude are measured. [`Ellipsoid`](@ref)
uses the body's equatorial radius and flattening.

# Example
```jldoctest
Ellipsoid() isa AbstractGeodeticReference

# output
true
```
"""
abstract type AbstractGeodeticReference end

"""
    Ellipsoid()

An oblate ellipsoid of revolution, taken from the body's equatorial radius and
flattening.

# Example
```jldoctest
Ellipsoid() isa Ellipsoid

# output
true
```
"""
struct Ellipsoid <: AbstractGeodeticReference end

# Station model slots. Each slot is typed on an abstract type whose docstring specifies the
# method a subtype implements. AstroModels defines the identity model for each slot and no
# physical model. A package adds a physical model by defining a subtype and that method.

"""
    AbstractDisplacement

Supertype of station displacement models: models of the time-dependent offset of a station's
reference point from its catalogue position, such as the solid Earth tide, the pole tide and
ocean tidal loading. A `GroundStation` holds its displacement models in `displacements`;
[`get_state`](@ref) adds their sum to the catalogue position.

A subtype implements

    displacement(model, station::GroundStation, t) -> SVector{3,Float64}

returning the offset of the reference point at epoch `t`, in km, in the body-fixed axes of
the station's coordinates.

# Example
```jldoctest
using AstroUniverse: earth
using StaticArrays: SVector
struct Lift <: AbstractDisplacement end
AstroModels.displacement(::Lift, gs::GroundStation, t) = SVector(0.0, 0.0, 1.0e-3)
station = GroundStation(name = "Pole", body = earth, latitude = 90.0, longitude = 0.0,
                        altitude = 0.0, displacements = [Lift()])
collect(displacement(station, nothing))

# output
3-element Vector{Float64}:
 0.0
 0.0
 0.001
```
"""
abstract type AbstractDisplacement end

"""
    AbstractTroposphere

Supertype of tropospheric delay models. A `GroundStation` holds one in `troposphere`,
[`NoTroposphere`](@ref) by default. A measurement model that applies a tropospheric
correction evaluates

    delay(model, station::GroundStation, t, direction) -> Float64

the one-way path delay in km along the ray leaving the station in the unit vector
`direction`, in GCRF, at epoch `t`. A model that depends on further inputs, such as surface
meteorological data, holds them or a source for them, so that every model answers this one
signature.

# Example
```jldoctest
NoTroposphere() isa AbstractTroposphere

# output
true
```
"""
abstract type AbstractTroposphere end

"""
    NoTroposphere()

Tropospheric delay model with zero delay. The default `troposphere` of a `GroundStation`.

# Example
```jldoctest
using AstroUniverse: earth
station = GroundStation(name = "Equator", body = earth, latitude = 0.0, longitude = 0.0,
                        altitude = 0.0)
station.troposphere

# output
NoTroposphere()
```
"""
struct NoTroposphere <: AbstractTroposphere end

"""
    AbstractIonosphere

Supertype of ionospheric delay models. A `GroundStation` holds one in `ionosphere`,
[`NoIonosphere`](@ref) by default. A measurement model that applies an ionospheric
correction evaluates

    delay(model, station::GroundStation, t, direction, frequency) -> Float64

the one-way path delay in km along the ray leaving the station in the unit vector
`direction`, in GCRF, at epoch `t`, for a carrier at `frequency` in Hz. Optical ranging is
not subject to ionospheric delay and uses the default.

# Example
```jldoctest
NoIonosphere() isa AbstractIonosphere

# output
true
```
"""
abstract type AbstractIonosphere end

"""
    NoIonosphere()

Ionospheric delay model with zero delay. The default `ionosphere` of a `GroundStation`.

# Example
```jldoctest
NoIonosphere() isa NoIonosphere

# output
true
```
"""
struct NoIonosphere <: AbstractIonosphere end

"""
    GroundStation(; name, body, latitude, longitude, altitude, tracking_ids = String[],
                  reference = Ellipsoid(), min_elevation = -90.0,
                  displacements = AbstractDisplacement[],
                  troposphere = NoTroposphere(), ionosphere = NoIonosphere())
    GroundStation(; name, body, position, ...)

A fixed site on a rotating body, from which a spacecraft is tracked. The site is given
either geodetically or as a body-fixed position, as station catalogues list it.

# Arguments
- `name`: How the station is identified in a script and in what Epicycle prints.
- `tracking_ids`: The station as its tracking files name it, one identifier or several: its
  pad number in UTDF (`50`), its system number in CRD (`7840`), its DSN number in an ODF (`25`).
  Integers or text, kept as text. Empty by default, when the files use its name.
- `body`: The body it sits on. Only Earth is supported today.
- `latitude`, `longitude`: Geodetic, in degrees. Latitude in `[-90, 90]`, longitude finite.
- `altitude`: Height above the reference shape, in km, finite, and no lower than 1% of the body's
  equatorial radius below it (about 64 km for Earth).
- `position`: The body-fixed position, in km, in place of `latitude`, `longitude` and
  `altitude`, which are computed from it against `reference`. The same depth limit applies, so
  a position at or near the body's center is refused.
- `reference`: The shape latitude is measured against. See
  [`AbstractGeodeticReference`](@ref).
- `min_elevation`: How far above the horizon a spacecraft must be to be seen,
  in degrees. In `[-90, 90)`.
- `displacements`: Displacement models of the reference point, summed by
  [`displacement`](@ref). See [`AbstractDisplacement`](@ref). Empty by default.
- `troposphere`, `ionosphere`: Tropospheric and ionospheric delay models, evaluated by
  [`delay`](@ref). See [`AbstractTroposphere`](@ref) and [`AbstractIonosphere`](@ref). The
  defaults have zero delay.

The coordinates share one numeric type `T`: `Float64`, unless one is given as a wider `Real` such
as a ForwardDiff dual number, which then passes through the station's position and elevations.

# Fields
- `name::String`: The station's name.
- `tracking_ids::Vector{String}`: The identifiers its tracking files use.
- `body::CelestialBody`: Body on which the station is fixed.
- `reference::AbstractGeodeticReference`: Shape used for geodetic coordinates.
- `latitude::T`: Geodetic latitude in degrees.
- `longitude::T`: Geodetic longitude in degrees.
- `altitude::T`: Height above the reference shape in km.
- `min_elevation_deg::Float64`: Visibility cutoff in degrees.
- `displacements::Vector{AbstractDisplacement}`: Displacement models of the reference point.
- `troposphere::AbstractTroposphere`: Tropospheric delay model.
- `ionosphere::AbstractIonosphere`: Ionospheric delay model.

# Returns
A `GroundStation`. [`get_state`](@ref) evaluates its position and velocity at an epoch,
[`elevation`](@ref) evaluates the elevation angle of a position, and [`is_visible`](@ref)
applies the elevation cutoff.

# Example
```julia
goldstone = GroundStation(name = "DSS-14", tracking_ids = 14, body = earth,
                          latitude = 35.4267, longitude = -116.89,
                          altitude = 1.0, min_elevation = 10.0)
wettzell = GroundStation(name = "Wettzell", body = earth,
                         position = [4075.53, 931.78, 4801.62], min_elevation = 10.0)
```
"""
struct GroundStation{B<:CelestialBody, R<:AbstractGeodeticReference, T<:Real}
    name::String
    tracking_ids::Vector{String}
    body::B
    reference::R
    latitude::T
    longitude::T
    altitude::T
    min_elevation_deg::Float64
    displacements::Vector{AbstractDisplacement}
    troposphere::AbstractTroposphere
    ionosphere::AbstractIonosphere
end

# The deepest a station may sit below the reference surface, as a fraction of the body's
# equatorial radius.
const _MAX_DEPTH_FRACTION = 0.01

function GroundStation(; name::AbstractString,
                         tracking_ids = String[],
                         body::CelestialBody,
                         reference::AbstractGeodeticReference = Ellipsoid(),
                         latitude::Union{Nothing,Real} = nothing,
                         longitude::Union{Nothing,Real} = nothing,
                         altitude::Union{Nothing,Real} = nothing,
                         position::Union{Nothing,AbstractVector{<:Real}} = nothing,
                         min_elevation::Real = -90.0,
                         displacements::AbstractVector = AbstractDisplacement[],
                         troposphere::AbstractTroposphere = NoTroposphere(),
                         ionosphere::AbstractIonosphere = NoIonosphere())
    geodetic = (latitude, longitude, altitude)
    if position === nothing
        any(isnothing, geodetic) && throw(ArgumentError(
            "GroundStation $name: give latitude, longitude and altitude, or a body-fixed position"))
    else
        all(isnothing, geodetic) || throw(ArgumentError(
            "GroundStation $name: give a body-fixed position or latitude, longitude and altitude, not both"))
        length(position) == 3 || throw(ArgumentError(
            "GroundStation $name: position must be a body-fixed [x, y, z] in km; got $(length(position)) elements"))
        latitude, longitude, altitude = body_fixed_to_geodetic(body, position, reference)
    end
    me = Float64(min_elevation)
    -90.0 <= me < 90.0 || throw(ArgumentError(
        "GroundStation: min_elevation must lie in [-90, 90) degrees; got $me"))
    -90.0 <= latitude <= 90.0 || throw(ArgumentError(
        "GroundStation: latitude must lie in [-90, 90] degrees; got $latitude"))
    isfinite(longitude) || throw(ArgumentError(
        "GroundStation $name: longitude must be finite; got $longitude"))
    isfinite(altitude) || throw(ArgumentError(
        "GroundStation $name: altitude must be finite; got $altitude"))
    # Deep below the surface "up" stops meaning anything, and at the center it is undefined; a
    # limit relative to the body's size holds for a small body as for Earth.
    depth_limit = _MAX_DEPTH_FRACTION * float(body.equatorial_radius)
    altitude >= -depth_limit || throw(ArgumentError(
        "GroundStation $name: altitude $(round(altitude; sigdigits = 6)) km is more than " *
        "$(round(depth_limit; sigdigits = 3)) km below the surface, 1% of $(body.name)'s radius; " *
        "a station must be near the surface"))
    # Station states are computed through ITRF, which is Earth's.
    body.naifid == 399 || throw(ArgumentError(
        "GroundStation $name: only Earth stations are supported; got $(body.name)"))
    # One numeric type for the coordinates, at least Float64, so a dual number passes through.
    T = promote_type(Float64, typeof(latitude), typeof(longitude), typeof(altitude))
    return GroundStation(String(name), _tracking_ids(tracking_ids), body, reference,
                         T(latitude), T(longitude), T(altitude), me,
                         Vector{AbstractDisplacement}(displacements), troposphere, ionosphere)
end

"""
    displacement(gs::GroundStation, t) -> SVector{3,Float64}

Total displacement of the station's reference point from its catalogue position at epoch
`t`: the sum of the station's displacement models. Zero for a station with no displacement
model.

# Arguments
- `gs`: The station.
- `t`: The epoch.

# Returns
The displacement in km in the body-fixed axes of the station's coordinates.

# Example
```jldoctest
using AstroUniverse: earth
using AstroEpochs: Time, UTC, ISOT
station = GroundStation(name = "Equator", body = earth, latitude = 0.0, longitude = 0.0,
                        altitude = 0.0)
displacement(station, Time("2020-06-01T00:00:00", UTC(), ISOT()))

# output
3-element StaticArraysCore.SVector{3, Float64} with indices SOneTo(3):
 0.0
 0.0
 0.0
```
"""
function displacement(gs::GroundStation, t)
    Δ = zero(SVector{3,Float64})
    for model in gs.displacements
        Δ += displacement(model, gs, t)
    end
    return Δ
end

"""
    delay(model, gs::GroundStation, t, direction) -> Float64
    delay(model, gs::GroundStation, t, direction, frequency) -> Float64

One-way atmospheric path delay in km along the ray leaving the station in the unit vector
`direction`, in GCRF, at epoch `t`. The four-argument method evaluates a tropospheric model;
the five-argument method evaluates an ionospheric model for a carrier at `frequency` in Hz.
Zero for [`NoTroposphere`](@ref) and [`NoIonosphere`](@ref). A physical model defines its own
method. See [`AbstractTroposphere`](@ref) and [`AbstractIonosphere`](@ref).

# Example
```jldoctest
using AstroUniverse: earth
station = GroundStation(name = "Equator", body = earth, latitude = 0.0, longitude = 0.0,
                        altitude = 0.0)
delay(station.troposphere, station, nothing, [1.0, 0.0, 0.0])

# output
0.0
```
"""
delay(::NoTroposphere, ::GroundStation, t, direction) = 0.0
delay(::NoIonosphere, ::GroundStation, t, direction, frequency) = 0.0

# Body-fixed position of the reference point at epoch t, km: catalogue position plus the
# summed displacement.
_body_fixed_position(gs::GroundStation, t) =
    geodetic_to_body_fixed(gs.body, gs.latitude, gs.longitude, gs.altitude, gs.reference) +
    displacement(gs, t)

"""
    geodetic_to_body_fixed(body, lat_deg, lon_deg, alt_km, ::Ellipsoid)

Geodetic coordinates to a body-fixed position vector, in km.

# Returns
The closed-form conversion, using the body's equatorial radius and flattening.
"""
function geodetic_to_body_fixed(body::CelestialBody,
                                lat_deg::Real, lon_deg::Real, alt_km::Real,
                                ::Ellipsoid)
    a  = float(body.equatorial_radius)
    f  = float(body.flattening)
    e2 = 2f - f^2

    φ = deg2rad(lat_deg)
    λ = deg2rad(lon_deg)
    sφ, cφ = sincos(φ)
    sλ, cλ = sincos(λ)

    N = a / sqrt(1 - e2 * sφ^2)
    h = float(alt_km)

    return SVector{3}((N + h) * cφ * cλ,
                      (N + h) * cφ * sλ,
                      (N * (1 - e2) + h) * sφ)
end

"""
    body_fixed_to_geodetic(body, r, ::Ellipsoid)

A body-fixed position vector, in km, to geodetic latitude and longitude in degrees and
altitude in km, the inverse of [`geodetic_to_body_fixed`](@ref).

# Returns
`(latitude, longitude, altitude)`. The latitude is iterated, and reaches machine precision
in a few steps for a point near the surface; the altitude is measured along the normal, so
it holds at the poles too.
"""
function body_fixed_to_geodetic(body::CelestialBody, r::AbstractVector{<:Real}, ::Ellipsoid)
    a  = float(body.equatorial_radius)
    f  = float(body.flattening)
    e2 = 2f - f^2
    x, y, z = float(r[1]), float(r[2]), float(r[3])
    p = hypot(x, y)
    φ = atan(z, p * (1 - e2))
    for _ in 1:10
        N = a / sqrt(1 - e2 * sin(φ)^2)
        φ_next = atan(z + e2 * N * sin(φ), p)
        φ_next == φ && break
        φ = φ_next
    end
    sφ, cφ = sincos(φ)
    h = p * cφ + z * sφ - a * sqrt(1 - e2 * sφ^2)
    return rad2deg(φ), rad2deg(atan(y, x)), h
end

"""
    get_state(gs::GroundStation, t; axes = GCRF())

Where the station is, and how fast it is moving, at an epoch.

# Arguments
- `gs`: The station.
- `t`: The epoch.
- `axes`: The axes to express the answer in. Body-fixed by construction, so an
  inertial answer carries the velocity the body's rotation gives it.

# Returns
A tuple of position and velocity, in km and km/s.

# Notes
The station is fixed in body-fixed axes, so its velocity there is zero and
everything an inertial observer sees comes out of the frame conversion. The displacement
models move the position only; their rate, of order 10 μm/s for the solid Earth tide, is
not added to the velocity.

Which precession-nutation theory applies, and so which Earth orientation data,
is decided by the pair of axes rather than passed by the caller.

# Example
```julia
using AstroModels, AstroUniverse, AstroEpochs, AstroFrames
goldstone = GroundStation(name = "DSS-14", body = earth,
                          latitude = 35.4267, longitude = -116.89, altitude = 1.0)
epoch = Time("2020-06-01T00:00:00", UTC(), ISOT())
r, v = get_state(goldstone, epoch)                 # GCRF
r, v = get_state(goldstone, epoch; axes = ITRF())  # body-fixed, v is zero
```
"""
function get_state(gs::GroundStation, t; axes::AbstractAxes = GCRF())
    r_bf = _body_fixed_position(gs, t)
    v_bf = zero(r_bf)

    fixed = Coordinate(vcat(r_bf, v_bf), CoordinateSystem(gs.body, ITRF()), t)
    out   = Coordinate(fixed, CoordinateSystem(gs.body, axes))
    x     = to_vector(CartesianState(out))
    return SVector{3}(x[1], x[2], x[3]), SVector{3}(x[4], x[5], x[6])
end

"""
    elevation(gs::GroundStation, r, t) -> Float64

Elevation angle of a position as observed from the station at epoch `t`, in degrees.

# Arguments
- `gs`: The station.
- `r`: The position, in km, in GCRF, the default axes of `get_state`.
- `t`: The epoch.

# Returns
The angle in degrees between the station-to-`r` line of sight and the local horizontal plane,
the plane normal to the geodetic vertical at the station. Positive above the horizon. `NaN`
when `r` is within 1 μm of the station, since the line of sight is then undefined.

# Example
```jldoctest
using AstroUniverse: earth
using AstroEpochs: Time, UTC, ISOT
station = GroundStation(name = "Equator", body = earth,
                        latitude = 0.0, longitude = 0.0, altitude = 0.0)
epoch = Time("2020-06-01T00:00:00", UTC(), ISOT())
r_station, _ = get_state(station, epoch)
round(elevation(station, 1.1 .* r_station, epoch); digits = 6)

# output
90.0
```
"""
function elevation(gs::GroundStation, r::AbstractVector, t)
    # The line of sight is evaluated in body-fixed axes, from the displaced station position,
    # against the geodetic vertical of the catalogue coordinates.
    # The element type of `r` is kept, so a gradient can pass through.
    p = SVector{3}(r[1], r[2], r[3])
    inertial = Coordinate(vcat(p, zero(p)), CoordinateSystem(gs.body, GCRF()), t)
    r_bf  = to_vector(CartesianState(Coordinate(inertial, CoordinateSystem(gs.body, ITRF()))))
    ρ     = SVector{3}(r_bf[1], r_bf[2], r_bf[3]) - _body_fixed_position(gs, t)
    nρ    = norm(ρ)
    nρ > 1.0e-9 || return oftype(nρ, NaN)    # within 1 μm of the station: no line of sight
    sinel = clamp(dot(ρ, _local_vertical(gs.latitude, gs.longitude, gs.reference)) / nρ, -1, 1)
    return rad2deg(asin(sinel))
end

"""
    is_visible(gs::GroundStation, r, t) -> Bool

Whether a position is above the station's minimum elevation at an epoch.

# Arguments
- `gs`: The station.
- `r`: The position to check, in km, in GCRF, the axes `get_state` returns by default.
- `t`: The epoch.

# Returns
`true` when [`elevation`](@ref) is at or above `min_elevation`. `false` when `r` coincides with
the station.

# Example
```jldoctest
using AstroUniverse: earth
using AstroEpochs: Time, UTC, ISOT
station = GroundStation(name = "Equator", body = earth,
                        latitude = 0.0, longitude = 0.0, altitude = 0.0)
epoch = Time("2020-06-01T00:00:00", UTC(), ISOT())
r_station, _ = get_state(station, epoch)
is_visible(station, 1.1 .* r_station, epoch)

# output
true
```
"""
function is_visible(gs::GroundStation, r::AbstractVector, t)
    el = elevation(gs, r, t)
    return !isnan(el) && el >= gs.min_elevation_deg
end

# The outward normal to the reference shape at the station, in body-fixed axes. On an
# ellipsoid that is the geodetic vertical, which is what geodetic latitude is measured from.
function _local_vertical(lat_deg::Real, lon_deg::Real, ::Ellipsoid)
    sφ, cφ = sincosd(lat_deg)
    sλ, cλ = sincosd(lon_deg)
    return SVector{3}(cφ * cλ, cφ * sλ, sφ)
end

# =============================================================================
# Visibility of a participant without a mask
# =============================================================================

"""
    is_visible(participant, r, t) -> Bool

Whether a signal-path participant can observe a position at an epoch.

# Arguments
- `participant`: Signal-path participant.
- `r`: Position in km in GCRF.
- `t`: Observation epoch.

# Notes
The fallback method returns `true`: a participant without a visibility constraint observes
every position. `GroundStation` applies its minimum-elevation constraint.

# Returns
`true` when the participant permits the observation.

# Example
```jldoctest
using AstroModels
is_visible((name = "Relay",), [7000.0, 0.0, 0.0], nothing)

# output
true
```
"""
is_visible(::Any, r, t) = true
