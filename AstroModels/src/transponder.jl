# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

"""
    AbstractTransponder

Supertype of transponder models. A transponder receives a tracking signal, applies a
turnaround ratio and a delay, and retransmits. A `Spacecraft` holds its transponders in
`transponders`; [`transponder`](@ref) returns the single transponder of a spacecraft that
carries one.

This is a marker type: it declares no method. The package that implements a signal model
defines its concrete transponder types and the methods its measurement models call on them.
AstroModels defines neither.

# Example
```jldoctest
struct DemoTransponder <: AbstractTransponder end
sc = Spacecraft(transponders = [DemoTransponder()])
transponder(sc) isa DemoTransponder

# output
true
```
"""
abstract type AbstractTransponder end
