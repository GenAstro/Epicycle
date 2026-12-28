# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

__precompile__()

"""
    module AstroCallbacks

Quantities read from and written to spacecraft, maneuvers and celestial bodies, and `Calc`, which
holds one unapplied for stopping conditions, solvers and history.
"""
module AstroCallbacks

using LinearAlgebra

using AstroStates
using AstroEpochs
using EpicycleBase
using AstroUniverse
using AstroFrames
using AstroModels: Spacecraft, to_posvel, set_posvel!, state_at
using AstroManeuvers

export position_vector, velocity_vector, raan
export state, state!
export element, epoch, epoch!
export delta_v, delta_v!
export semi_major_axis, eccentricity, inclination, argument_of_periapsis, true_anomaly
export semi_major_axis!, eccentricity!, inclination!, raan!, argument_of_periapsis!,
       true_anomaly!
export position_x, position_y, position_z, position_magnitude, velocity_magnitude
export position_x!, position_y!, position_z!, position_vector!, velocity_vector!
export position_magnitude!, velocity_magnitude!
export position_dot_velocity
export mean_long_sma, mean_long_sma!, outgoing_rla, delta_v_magnitude, delta_v_magnitude!
export gravitational_parameter, gravitational_parameter!
export Calc, reapply
export history, quantities
export label, cycle, set_quantity!, is_settable, output_partial   # from EpicycleBase, so writing a quantity needs only AstroCallbacks
import EpicycleBase: unit   # not exported: Unitful exports a `unit` too; write `AstroCallbacks.unit`

for f in (
    "frame_aware_quantities.jl",
    "quantity_readers.jl",
    "calc.jl",
    "history.jl",
)
    include(f)
end

# The objects a `Calc` reads and writes. A solver uses this to find everything a sequence changes,
# so it can save and restore them. Only the subject is listed: a dependency such as a coordinate
# system is not changed by evaluating the quantity.
_subjects_from_calc(c::Calc) = (first(c.args),)

end
