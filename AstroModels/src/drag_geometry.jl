# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

"""
    AbstractDragGeometry

`AbstractDragGeometry` is the common type for the shape and coefficient data a
drag force reads from a spacecraft. `SphericalDrag` provides the isotropic model;
other fidelity levels use additional concrete subtypes.

A subtype with an estimable drag coefficient implements `drag_coefficient(g)` and
`AstroModels.with_drag_coefficient(g, c)`, which returns a copy of `g` with coefficient
`c`, so that [`drag_coefficient!`](@ref) and `Vary(drag_coefficient, sc)` apply to it.

# Example
```jldoctest
SphericalDrag(c_d = 2.2, drag_area = 4.0) isa AbstractDragGeometry

# output
true
```
"""
abstract type AbstractDragGeometry end

"""
    SphericalDrag(; c_d, drag_area)

`SphericalDrag` defines isotropic drag geometry with a constant drag coefficient
and reference area. A spacecraft stores the model in `drag`.

# Fields
- `c_d::T`       : drag coefficient (dimensionless)
- `drag_area::T` : reference cross-sectional area [m²]

# Example
```julia
drag = SphericalDrag(c_d = 2.2, drag_area = 4.0)
```
"""
struct SphericalDrag{T<:Real} <: AbstractDragGeometry
    c_d::T
    drag_area::T
end

# The coefficient is only required to be finite, since an estimator's iterate can pass through
# values no spacecraft has.
function SphericalDrag(; c_d::Real, drag_area::Real)
    isfinite(c_d) || throw(ArgumentError("SphericalDrag: c_d must be finite; got $c_d"))
    isfinite(drag_area) && drag_area > 0 || throw(ArgumentError(
        "SphericalDrag: drag_area is an area in m² and must be finite and positive; got $drag_area"))
    return SphericalDrag(promote(float(c_d), float(drag_area))...)
end

Base.show(io::IO, g::SphericalDrag) =
    print(io, "SphericalDrag(c_d = ", g.c_d, ", drag_area = ", g.drag_area, " m²)")

function Base.show(io::IO, ::MIME"text/plain", g::SphericalDrag)
    println(io, "SphericalDrag:")
    println(io, "  c_d  = ", g.c_d)
    print(io,   "  area = ", g.drag_area, " m²")
end
