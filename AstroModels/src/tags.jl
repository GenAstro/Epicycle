# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

"""
    Mass <: AbstractParamTag

Tag identifying the total mass field on a `Spacecraft` (kg).

Note: `Mass` is currently `AbstractParamTag` because spacecraft mass is treated
as a fixed parameter in the force models.  When the mass ODE is added
(finite-thrust / rocket equation), `Mass` will become `AbstractStateTag`.

It names the mass in a sensitivity, `ModelVariable(sc, Mass())`: how an orbit changes with the
spacecraft's mass, through the forces that depend on it, such as drag and solar radiation pressure.
There is no setter, so a solver cannot vary it.

# Example
```jldoctest
Mass() isa Mass

# output
true
```
"""
struct Mass <: AbstractParamTag end

"""Return the total mass of `sc` (kg)."""
get_field(sc::Spacecraft, ::Mass) = total_mass(sc)

# No `set_field!` for `Mass`. Setting a total requires deciding which tank it came
# from, which the caller cannot know, so the operation is not well posed. Mass changes
# by applying a maneuver. The method that used to be here had no caller anywhere in the
# repository. When the mass model lands, the design variable a solver varies has to be
# named explicitly — dry mass or propellant load, not "mass".

# =============================================================================
# Estimable force-model coefficients. Each is a quantity function on the spacecraft with a
# setter, a label and a parameter tag, so that `Vary(drag_coefficient, sc)` declares it as a
# solve-for parameter and a force selects its parameter partial by the tag.
# =============================================================================

"""
    drag_coefficient(sc::Spacecraft) -> Real

Drag coefficient of the spacecraft's drag geometry.

# Notes
A settable quantity: `drag_coefficient!(sc; to = value)` writes it, and the tag
[`DragCoefficient`](@ref) identifies it to a force model's parameter partial. Throws an
`ArgumentError` when the spacecraft has no drag geometry.

# Example
```jldoctest
sc = Spacecraft(drag = SphericalDrag(c_d = 2.2, drag_area = 4.0))
drag_coefficient(sc)

# output
2.2
```
"""
drag_coefficient(sc::Spacecraft) = drag_coefficient(_geometry(sc, :drag, "drag_coefficient"))
drag_coefficient(g::SphericalDrag) = g.c_d

"""
    drag_coefficient!(sc::Spacecraft; to)

Set the drag coefficient of the spacecraft's drag geometry to `to`. The geometry's other
parameters are unchanged.

# Returns
The spacecraft.
"""
function drag_coefficient!(sc::Spacecraft; to::Real)
    sc.drag = with_drag_coefficient(_geometry(sc, :drag, "drag_coefficient!"), to)
    return sc
end
"""
    with_drag_coefficient(g::AbstractDragGeometry, c)

A copy of the drag geometry `g` with its drag coefficient set to `c`. A geometry with an
estimable coefficient adds a method; see [`AbstractDragGeometry`](@ref).
"""
with_drag_coefficient(g::SphericalDrag, c) =SphericalDrag(c_d = c, drag_area = g.drag_area)

label(::typeof(drag_coefficient)) = "Drag coefficient"
set_quantity!(sc::Spacecraft, ::typeof(drag_coefficient); to) = drag_coefficient!(sc; to = to)

"""
    srp_coefficient(sc::Spacecraft) -> Real

Reflectivity coefficient of the spacecraft's solar radiation pressure geometry.

# Notes
A settable quantity: `srp_coefficient!(sc; to = value)` writes it, and the tag
[`SRPCoefficient`](@ref) identifies it to a force model's parameter partial. Throws an
`ArgumentError` when the spacecraft has no SRP geometry.

# Example
```jldoctest
sc = Spacecraft(srp = SphericalSRP(c_r = 1.3, srp_area = 4.0))
srp_coefficient(sc)

# output
1.3
```
"""
srp_coefficient(sc::Spacecraft) = srp_coefficient(_geometry(sc, :srp, "srp_coefficient"))
srp_coefficient(g::SphericalSRP) = g.c_r

"""
    srp_coefficient!(sc::Spacecraft; to)

Set the reflectivity coefficient of the spacecraft's SRP geometry to `to`. The geometry's
other parameters are unchanged.

# Returns
The spacecraft.
"""
function srp_coefficient!(sc::Spacecraft; to::Real)
    sc.srp = with_srp_coefficient(_geometry(sc, :srp, "srp_coefficient!"), to)
    return sc
end
"""
    with_srp_coefficient(g::AbstractSRPGeometry, c)

A copy of the SRP geometry `g` with its reflectivity coefficient set to `c`. A geometry with
an estimable coefficient adds a method; see [`AbstractSRPGeometry`](@ref).
"""
with_srp_coefficient(g::SphericalSRP, c) =SphericalSRP(c_r = c, srp_area = g.srp_area)

label(::typeof(srp_coefficient)) = "Reflectivity coefficient"
set_quantity!(sc::Spacecraft, ::typeof(srp_coefficient); to) = srp_coefficient!(sc; to = to)

function _geometry(sc::Spacecraft, slot::Symbol, caller::String)
    g = getfield(sc, slot)
    g === nothing && throw(ArgumentError(
        "$caller: $(sc.name) has no $(slot == :drag ? "drag" : "SRP") geometry. Construct " *
        "the spacecraft with `$slot = $(slot == :drag ? "SphericalDrag" : "SphericalSRP")(...)`."))
    return g
end

"""
    DragCoefficient <: AbstractParamTag

Tag identifying the drag coefficient of a `Spacecraft`. `tag(drag_coefficient)` returns it.

# Example
```jldoctest
DragCoefficient() isa DragCoefficient

# output
true
```
"""
struct DragCoefficient <: AbstractParamTag end
tag(::typeof(drag_coefficient)) = DragCoefficient()
get_field(sc::Spacecraft, ::DragCoefficient) = drag_coefficient(sc)
set_field!(sc::Spacecraft, ::DragCoefficient, v) = drag_coefficient!(sc; to = v)

"""
    SRPCoefficient <: AbstractParamTag

Tag identifying the reflectivity coefficient of a `Spacecraft`. `tag(srp_coefficient)`
returns it.

# Example
```jldoctest
SRPCoefficient() isa SRPCoefficient

# output
true
```
"""
struct SRPCoefficient <: AbstractParamTag end
tag(::typeof(srp_coefficient)) = SRPCoefficient()
get_field(sc::Spacecraft, ::SRPCoefficient) = srp_coefficient(sc)
set_field!(sc::Spacecraft, ::SRPCoefficient, v) = srp_coefficient!(sc; to = v)
