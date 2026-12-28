# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

__precompile__()

""" 
Module containing physical models such as spacecraft. 
"""
module AstroModels

using AstroEpochs
using AstroStates
using AstroFrames
using AstroUniverse

# Import commonly used types to avoid qualification
using AstroFrames: ICRF, CoordinateSystem
using AstroFrames: AbstractAxes, GCRF, ITRF, Coordinate
using AstroUniverse: CelestialBody
using AstroStates: CartesianState, to_vector
using LinearAlgebra: norm, dot
using StaticArrays: SVector
using AstroUniverse: earth

export Spacecraft, get_state, to_posvel, set_posvel!, total_mass
export AbstractDragGeometry, SphericalDrag
export AbstractSRPGeometry, SphericalSRP
export AbstractTransponder, transponder
export CADModel
export HistorySegment, SpacecraftHistory
export push_segment!, start_segment!, record!, end_segment!
export state_at, coverage, read_ephemeris
export to_float64
export Mass, DragCoefficient, SRPCoefficient
export drag_coefficient, drag_coefficient!, srp_coefficient, srp_coefficient!
export GroundStation, AbstractGeodeticReference, Ellipsoid, is_visible, elevation
export AbstractDisplacement, displacement
export AbstractTroposphere, NoTroposphere, AbstractIonosphere, NoIonosphere, delay

import EpicycleBase: AbstractPoint, AbstractParamTag, get_field, set_field!
import EpicycleBase: label, set_quantity!, tag

include("cadmodel.jl")
include("spacecraft_history.jl")
include("drag_geometry.jl")
include("srp_geometry.jl")
include("transponder.jl")
include("spacecraft.jl")
include("history_evaluation.jl")
include("ground_station.jl")
include("tags.jl")
include("frame_conversion.jl")

end