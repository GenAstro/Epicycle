# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

"""
    AbstractSRPGeometry

`AbstractSRPGeometry` is the common type for the reflective shape and coefficient
data a solar-radiation-pressure force reads from a spacecraft. `SphericalSRP`
provides the isotropic model; other fidelity levels use additional concrete subtypes.

A subtype with an estimable reflectivity coefficient implements `srp_coefficient(g)` and
`AstroModels.with_srp_coefficient(g, c)`, which returns a copy of `g` with coefficient
`c`, so that [`srp_coefficient!`](@ref) and `Vary(srp_coefficient, sc)` apply to it.

# Example
```jldoctest
SphericalSRP(c_r = 1.8, srp_area = 10.0) isa AbstractSRPGeometry

# output
true
```
"""
abstract type AbstractSRPGeometry end

"""
    SphericalSRP(; c_r, srp_area)

`SphericalSRP` defines isotropic solar-radiation-pressure geometry with a
constant reflectivity coefficient and reference area. A spacecraft stores the
model in `srp`.

# Fields
- `c_r::T`       : reflectivity coefficient (dimensionless)
- `srp_area::T`  : reference cross-sectional area [m²]

# Example
```julia
srp = SphericalSRP(c_r = 1.8, srp_area = 10.0)
```
"""
struct SphericalSRP{T<:Real} <: AbstractSRPGeometry
    c_r::T
    srp_area::T
end

# The coefficient is only required to be finite, since an estimator's iterate can pass through
# values no spacecraft has.
function SphericalSRP(; c_r::Real, srp_area::Real)
    isfinite(c_r) || throw(ArgumentError("SphericalSRP: c_r must be finite; got $c_r"))
    isfinite(srp_area) && srp_area > 0 || throw(ArgumentError(
        "SphericalSRP: srp_area is an area in m² and must be finite and positive; got $srp_area"))
    return SphericalSRP(promote(float(c_r), float(srp_area))...)
end

Base.show(io::IO, g::SphericalSRP) =
    print(io, "SphericalSRP(c_r = ", g.c_r, ", srp_area = ", g.srp_area, " m²)")

function Base.show(io::IO, ::MIME"text/plain", g::SphericalSRP)
    println(io, "SphericalSRP:")
    println(io, "  c_r  = ", g.c_r)
    print(io,   "  area = ", g.srp_area, " m²")
end
