# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The path a tracking signal takes: the participants it visits, in order.
# =============================================================================
# 1. SignalPath
# =============================================================================

"""
    SignalPath(participants...)

Ordered sequence of participants traversed by a tracking signal.

# Fields
- `participants::NTuple{N,Any}`: Participants in signal order.
- `names::NTuple{N,String}`: Participant names, used as registry and tracking-data keys.

# Notes
Each participant must have a `name` field convertible to `String`, or be a string. The path
must contain at least one participant, and adjacent participants must have different names.
A participant may appear more than once in non-adjacent positions, as in the two-way path
`SignalPath(station, spacecraft, station)`.

Throws an `ArgumentError` for an empty path or for adjacent participants with the same name.

# Example
```julia
using AstroSolve
station = (name = "DSS-14",)
sat = (name = "Sat",)
SignalPath(station, sat, station)
```
"""
struct SignalPath{N}
    participants::NTuple{N,Any}
    names::NTuple{N,String}
end

function SignalPath(participants...)
    n = length(participants)
    n >= 1 || throw(ArgumentError(
        "SignalPath: a path requires at least one participant; got none"))
    names = ntuple(i -> _participant_name(participants[i]), n)
    for i in 2:n
        names[i] == names[i-1] &&
            throw(ArgumentError(
                "SignalPath: adjacent participants must differ, since a participant " *
                "cannot relay to itself; positions $(i-1) and $(i) are both " *
                "$(repr(names[i]))"))
    end
    return SignalPath{n}(participants, names)
end

# A bare string is a participant reconstructed from a tracking-data file, where only the
# name is available.
function _participant_name(obj)
    hasproperty(obj, :name) || throw(ArgumentError(
        "SignalPath: a participant is a spacecraft, a station or a name; got $(repr(obj))"))
    return String(getproperty(obj, :name))
end
_participant_name(s::AbstractString) = String(s)

Base.length(::SignalPath{N}) where {N} = N
Base.getindex(p::SignalPath, i::Integer) = p.participants[i]
Base.iterate(p::SignalPath, args...) = iterate(p.participants, args...)

"""
    participant_names(path::SignalPath)

Return the participant names in signal order.

# Arguments
- `path::SignalPath`: The signal path.

# Returns
An `NTuple{N,String}` of the registry name of each participant.

# Example
```jldoctest
using AstroSolve
path = SignalPath("DSS-14", "Sat", "DSS-14")
participant_names(path)

# output
("DSS-14", "Sat", "DSS-14")
```
"""
participant_names(p::SignalPath) = p.names
