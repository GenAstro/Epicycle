# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

__precompile__()
"""
    module AstroSolve

Tools for trajectory targeting, optimal control, and orbit estimation.

AstroSolve represents trajectories as events and intervals, with shared variable,
constraint, objective, derivative, and solver interfaces across its problem types.
"""
module AstroSolve

using ForwardDiff
using NLsolve
import Ipopt
using LinearAlgebra
using Printf
import Random        # check_sparsity samples the variable bounds repeatably
using Dates          # the spec layer stamps a solver log with the time
# `solve!` and `step!` are CommonSolve's verbs, the ones SciML's packages export too. Adding
# methods to them, rather than defining our own, keeps a script that loads both from finding two
# functions of the same name and refusing to call either.
import CommonSolve: solve!, step!

using EpicycleBase
using AstroManeuvers
using AstroCallbacks
# A spacecraft has a state and so does a phase. Importing the function is what
# makes the phase methods below extend it rather than shadow it.
import AstroCallbacks: state, calc_numvars
using AstroModels: Spacecraft, to_posvel, set_posvel!
import AstroUniverse
# The spec vocabulary lets a force model be a phase's right-hand side, and `simulate` flies the
# truth spacecraft between observation epochs.
using AstroProp: ForceModel, accel_eval!, OrbitPropagator, propagate!, StopAt,
                 PropDurationSeconds
using AstroFrames: Coordinate
# `using Dates` above makes `Time` mean Dates.Time here, so an epoch is named AstroEpochs.Time.
import AstroEpochs
using AstroStates: CartesianState

# The export list is what a user writes to set up a problem, solve it and read the answer. The
# rest of the package, including the interface a new transcription, phase type or measurement is
# written against, is imported by name: `using AstroSolve: jacobian_chunk`.

# Targeting with events, maneuvers and propagation.
export SolverVariable, Event, Sequence, add_events!, add_sequence!
export solve_trajectory!, target!, report_sequence, report_solution

# Posing and solving a problem: what varies, what must hold, what is minimized, and how.
export Vary, Constraint, Objective, Link, continuity, solve!
export Optimize, Batch, SRIF, EKF, RTS, solver_monitor!
export Initial, Final, Path, Boundary, Min, Max
export SolveFor, Consider, Fixed
export partial, @partial, check_partials
export check_sparsity, dense_jacobian!, dense_jacobian

# Phases and the transcriptions that fly them.
export CollocationPhase, HermiteSimpson, PropulsionModel
export SimsFlanagan, SimsFlanaganPhase, MGAnDSMs, MGAnDSMsPhase

# What a spec can name: the quantities a phase holds. One name serves both directions, so
# `state` is what `Vary(state, phase)` varies and what `@partial(f, state)` differentiates.
export state, control, parameter, segment_durations
export initial_time, final_time, initial_state, final_state
export departure_vinf, arrival_vinf, initial_mass, final_mass
export deep_space_dv, arc_fractions, forward_control, backward_control, trajectory

# Reading a solved phase.
export get_initial_state, get_final_state, get_initial_time, get_final_time
export get_node_times, get_param_value, n_segments, n_dsm, subject_at

# Estimation: the problem, what is observed, how it is weighted, and how it is read in.
export ODProblem, SignalPath, AbstractMeasurement, TwoWayRange, TwoWayDoppler, MeasurementNoise
export SigmaEdit, BatchFit, SRIFFit, FilterFit, Observability, piecewise_intervals, reason_text
export Editor, Accept, Reject, AbstractSelection, selects, rejection
export fit_residuals, ephemeris_residuals, ResidualTable, ResidualSummary, plot_residuals
export measurements, MeasurementSet, is_three_way
export DiagonalSNC, NoNoise, GaussMarkov, PerPass
export TDMFile, CCSDS_KVN, read_records, write_records, simulate
export AbstractObservation, Observation, TwoWayRangeObservation, TwoWayDopplerObservation, observation_type
export measurement_type, participant_names, AbstractMeasurementNoise, SunAngleNoise, AbstractSignalModel, Geometric
export predict, predict_partials, observe, Bias, TimeBias, bias, bias!, time_bias, time_bias!
export TDMHeader, TDMSegmentMeta

# Driving the filter a step at a time, for a caller that wants to look or intervene between
# updates.
export FilterState, step!

"""
    is_astrosolve_stateful(T::Type) -> Bool

Whether objects of type `T` carry state a solve iteration changes, so the
framework must restore them before the next one.

A `Spacecraft` is stateful: an event propagates it and its epoch and state move.
Run the next iteration from where the last one finished and the solver is
differentiating a moving target, which shows up as a Jacobian that will not
converge rather than as an error. A coordinate system or a maneuver's delta-V is
not stateful in this sense.

Declare a method for your own type to opt in. `false` by default, so a type that
holds no such state needs no declaration.

# Arguments
- `T::Type`: Type to test for state restored between solve iterations.

# Returns
`true` when the framework must reset objects of this type between iterations,
`false` otherwise.

# Examples
```jldoctest
using AstroModels
using AstroSolve: is_astrosolve_stateful
is_astrosolve_stateful(Spacecraft), is_astrosolve_stateful(Float64)

# output
(true, false)
```
"""
is_astrosolve_stateful(::Type) = false 
is_astrosolve_stateful(::Type{T}) where {T<:Spacecraft} = true
is_astrosolve_stateful(::Type{T}) where {T<:ImpulsiveManeuver} = true

"""
    Event

An action performed at one point in a trajectory sequence.

# Fields
- `name::String`: Name used in reports.
- `event::Function`: Action executed when the sequence reaches the event.
- `vars::Vector{Any}`: Solver variables associated with the event.
- `funcs::Vector{Any}`: Constraints and objectives evaluated at the event.

# Notes
Variables are applied before the action runs. Constraints and objectives are
evaluated afterward, against the state produced by the event.

# Examples
<!-- doc-fragment -->
```julia
# Simple propagation event
prop_event = Event(
    name = "Propagate to Apoapsis",
    event = () -> propagate!(prop, sat, StopAt(position_dot_velocity, sat; equals = 0.0, direction = -1)),
)

# Event with solver variables and constraints
sc = Spacecraft(); toi = ImpulsiveManeuver();
var_dv = SolverVariable(
    calc = Calc(delta_v, toi),
)
fun_dv = Constraint(delta_v_magnitude, toi; equals = 0.1)
maneuver_event = Event(
    event = () -> maneuver!(sc, toi),
    vars = [var_dv],
    funcs = [fun_dv],
    name = "Departure Maneuver",
)
```
"""
struct Event
    name::String
    event::Function
    vars::Vector{Any}
    funcs::Vector{Any}
end

"""
    Base.show(io::IO, event::Event)

Write the event name and scalar variable and function counts to `io`.
"""
function Base.show(io::IO, event::Event)
    name_str = isempty(event.name) ? "<unnamed>" : "\"$(event.name)\""
    
    # Count actual scalar variables (not just SolverVariable structs)
    total_vars = 0
    for var in event.vars
        if hasfield(typeof(var), :numvars)
            total_vars += var.numvars
        else
            total_vars += 1  # Fallback for unknown types
        end
    end
    
    # Count actual constraint functions (not just Constraint structs)  
    total_funcs = 0
    for func in event.funcs
        if hasfield(typeof(func), :numfuncs)
            total_funcs += func.numfuncs
        elseif hasmethod(length, (typeof(func),))
            # Try to get length if it's a collection
            try
                total_funcs += length(func)
            catch
                total_funcs += 1
            end
        else
            total_funcs += 1  # Fallback for unknown types
        end
    end
    
    print(io, "Event($name_str; $total_vars vars, $total_funcs funcs)")
end 

"""
    Event(; name::String = "", event::Function = () -> nothing, vars = [], funcs = [])

Create an event from its name, action, variables, and functions.
"""
Event(; name::String = "", event::Function = () -> nothing, vars = [], funcs = []) =
    Event(name, event, vars, funcs)

"""
    AbstractRole

What a solver is to do with a variable.

`SolveFor` is the default and the only one an optimizer understands: the value moves. The other two
belong to estimation, and are accepted on the `Vary` form rather than on a transcribed block.
`Fixed` holds the value and ignores its uncertainty. `Consider` is intended to hold the value while
letting its uncertainty propagate into the solution covariance, and is not implemented: both
estimators throw on it. See [`Consider`](@ref).
"""
abstract type AbstractRole end

"""
    SolveFor()

The role of a variable whose value the solver moves. It is the default for `Vary`, and the only
role an optimizer accepts.

See [`AbstractRole`](@ref) for the three roles together.

# Example
<!-- doc-fragment -->
```julia
Vary(state, sat; guess = y_guess, sigma = [10.0, 10.0, 10.0, 0.1, 0.1, 0.1]
```
"""
struct SolveFor <: AbstractRole end

"""
    Consider()

The role of a variable an estimator would hold at its value while letting its uncertainty
propagate into the solution covariance, which is how a parameter the tracking data cannot observe
degrades the answer rather than being ignored.

This role is not implemented. `Vary` accepts it and both estimators reject it, so a `Batch` or
`EKF` solve throws an `ArgumentError` naming the variable and its role. [`Fixed`](@ref)
holds a value, dropping its uncertainty rather than propagating it, and is the role to use until
this one is built.

See [`AbstractRole`](@ref) for the three roles together.

# Example
```julia
epoch = Time("2020-03-01T00:00:00.000", TT(), ISOT())
sat = Spacecraft(state = CartesianState([6878.137, 0.0, 0.0, 0.0, 4.71754, 5.9982]),
                 time = epoch, name = "Sat")

# Accepted here, and rejected by both estimators when the problem is solved
Vary(state, sat; guess = [6878.137, 0.0, 0.0, 0.0, 4.71754, 5.9982],
     sigma = [10.0, 10.0, 10.0, 0.1, 0.1, 0.1], role = Consider())
```
"""
struct Consider <: AbstractRole end

"""
    Fixed()

The role of a variable an estimator holds at its value and whose uncertainty it ignores, so the
variable contributes nothing to the solution covariance and nothing to the estimated state.

Both estimators accept it, on the `Vary` form rather than on a transcribed block: a bounded and
scaled transcription variable takes no role, and passing one throws.

See [`AbstractRole`](@ref) for the three roles together, and [`Consider`](@ref) for the role that
would keep the uncertainty.

# Example
```julia
epoch = Time("2020-03-01T00:00:00.000", TT(), ISOT())
sat = Spacecraft(state = CartesianState([6878.137, 0.0, 0.0, 0.0, 4.71754, 5.9982]),
                 time = epoch, name = "Sat")

Vary(state, sat; guess = [6878.137, 0.0, 0.0, 0.0, 4.71754, 5.9982],
     sigma = [10.0, 10.0, 10.0, 0.1, 0.1, 0.1], role = Fixed())
```
"""
struct Fixed    <: AbstractRole end

"""
    SolverVariable{C}

Represents a solver-controlled variable defined by a calculation container for 
trajectory optimization.

# Fields
- `calc::C`: The `Calc` the solver reads and writes, such as `Calc(delta_v, toi)`
- `numvars::Int`: Number of scalar variables for this calculation
- `lower_bound::Vector{Float64}`: Lower bounds for optimization (length `numvars`, 
  defaults to `-Inf`)
- `upper_bound::Vector{Float64}`: Upper bounds for optimization (length `numvars`, 
  defaults to `+Inf`)
- `shift::Vector{Float64}`: Variable shifting for numerical conditioning 
  (length `numvars`, defaults to `0.0`)
- `scale::Vector{Float64}`: Variable scaling for numerical conditioning 
  (length `numvars`, defaults to `1.0`)
- `name::String`: Optional human-readable identifier

# Constructor
    SolverVariable(; calc, lower_bound=nothing, upper_bound=nothing, shift=nothing,
    scale=nothing, name="")

# Arguments
- `calc`: A `Calc` whose quantity can be set on its subject
- `lower_bound`: Scalar or vector of lower bounds (broadcast to `numvars` if scalar)
- `upper_bound`: Scalar or vector of upper bounds (broadcast to `numvars` if scalar)  
- `shift`: Scalar or vector of shift values for numerical conditioning
- `scale`: Scalar or vector of scale factors for numerical conditioning
- `name`: Optional descriptive name for the variable

# Notes
- `numvars` is the length of the quantity's value
- Bounds, shift, and scale vectors are stored as `Float64` for optimizer compatibility
- The quantity must have a `set_quantity!` method for its subject (`is_settable(calc)`)

# Examples
```julia
using Epicycle

# Spacecraft and maneuver objects
sc = Spacecraft(); toi = ImpulsiveManeuver()

# 3D delta-V vector variable with individual component bounds
var_toi = SolverVariable(
    calc = Calc(delta_v, toi),
    lower_bound = [-2.0, -2.0, -2.0],
    upper_bound = [2.0, 2.0, 2.0],
    scale = [1.0, 1.0, 1.0],  
    name = "Departure DV Vector"
)

# Orbital element variable
var_sma = SolverVariable(
    calc = Calc(semi_major_axis, sc),
    lower_bound = 6700.0,   
    upper_bound = 42000.0,  
    name = "Target Semi-Major Axis"
)
```
"""
mutable struct SolverVariable{C}
    calc::C
    numvars::Int
    lower_bound::Vector{Float64}
    upper_bound::Vector{Float64}
    shift::Vector{Float64}
    scale::Vector{Float64}
    name::String

    # An optimizer bounds a variable in a box and scales it. An estimator gives
    # it a prior covariance and, for a filter, process noise. A variable carries
    # whichever its problem needs; `Vary` refuses the combinations that mean
    # nothing, so a box bound on an estimated state is an error rather than a
    # setting no filter reads.
    role::AbstractRole
    covariance::Any
    process_noise::Any

    # The positions in the quantity's value that the solver moves, or `nothing` for all of them.
    # The rest stay at the values the subject holds.
    components::Union{Nothing,Vector{Int}}

    function SolverVariable{C}(;
        calc::C,
        lower_bound = nothing,
        upper_bound = nothing,
        shift = nothing,
        scale = nothing,
        name::String = "",
        role::AbstractRole = SolveFor(),
        covariance = nothing,
        process_noise = nothing,
        components::Union{Nothing,Vector{Int}} = nothing
    ) where {C}
        n = components === nothing ? calc_numvars(calc) : length(components)

        to_vec(x, n, default) = x === nothing ? fill(default, n) :
                                (x isa AbstractVector ? Float64.(x) : fill(Float64(x), n))

        lb = to_vec(lower_bound, n, -Inf)
        ub = to_vec(upper_bound, n, +Inf)
        sh = to_vec(shift,       n, 0.0)
        sc = to_vec(scale,       n, 1.0)

        (length(lb) == n && length(ub) == n && length(sh) == n && length(sc) == n) ||
            throw(ArgumentError("SolverVariable: all bound/shift/scale vectors must have length $n."))

        new{C}(calc, n, lb, ub, sh, sc, name, role, covariance, process_noise, components)
    end
end

# The keyword constructor that infers `C` from `calc` is in direct_variable.jl,
# because a second variable kind wants the same name. Julia dispatches on
# positional arguments, and both forms take none, so only one method can exist
# and it decides from the keywords it was given. Nothing is defined here.


""" 
   Base.show(io::IO, sv::SolverVariable)

Show method for `SolverVariable` that displays key information about the variable.
"""
function Base.show(io::IO, sv::SolverVariable)
    println(io, "SolverVariable(", sv.calc, ")")
    println(io, "  numvars:     ", sv.numvars)
    println(io, "  lower_bound: ", sv.lower_bound)
    println(io, "  upper_bound: ", sv.upper_bound)
    println(io, "  shift:       ", sv.shift)
    println(io, "  scale:       ", sv.scale)
    println(io, "  name:        ", sv.name)
end

"""
    Vary(quantity, subject, deps...; guess, lower_bound, upper_bound, scale, shift, name,
         sigma, covariance, process_noise, components)

Let a solver change a quantity.

Its first arguments are the same as every other spec. There is no second
vocabulary for writing: the quantity that reads a value also carries the
function that writes it, as the `setter` trait, so naming the quantity once
gets both directions.

```julia
delta_v(toi)                                     # read it
Vary(delta_v, toi; lower_bound = [0.0, 0.0, 0.0],   # let the solver change it
                   upper_bound = [8.0, 0.0, 0.0])
```

The subject is the maneuver, not the spacecraft — a delta-V belongs to the
maneuver, and applying it to a spacecraft is what `maneuver!` does.

`guess` is written immediately, so the starting value lives in the spec rather
than being implied by how the subject was built. It is a guess and not an
`initial` anything: in this domain an initial condition is a boundary condition
of the equations of motion, which is a different idea entirely.

`components` varies part of a quantity whose value is a set, and holds the rest
at the values the subject has. Each entry is a position in the value, or a name
from the labels a fit prints for the quantity when its model names them; a name
that begins a label selects every component it begins, so a group's name selects
all of that group's components. The selected components keep the quantity's
order, and a sigma, covariance, bound or scale covers only them.

```julia
Vary(delta_v, tcm; components = (1, 3), sigma = 1e-3)    # V and B; N is held
```

An estimated quantity's a priori uncertainty is `sigma`, the standard deviation of each
component in the quantity's units, one number for all of them or a vector of one each. The
components are then independent. A prior whose components are correlated is a `covariance`
matrix instead, with one row and column per component. The two cannot both be given.

```julia
Vary(state, sat; sigma = [1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3])   # 1 km and 1 m/s on each axis
Vary(state, sat; covariance = P0)                             # a 6 × 6 matrix
```

A date, such as a spacecraft's epoch, is varied the same way. The guess and bounds are epochs, and
the solver moves the number of days from the guess, counted in TAI so a leap second is elapsed
time. The epoch is written back in the scale and format the subject had.

```julia
t0 = epoch(sat)
Vary(epoch, sat; lower_bound = t0 - 1.0, upper_bound = t0 + 1.0)   # within a day either way
```

# Returns
The `SolverVariable` it created and attached to the subject. Keeping it is only necessary where the
variable is named again later, as an `ODProblem`'s `solve_for` list does; a phase already holds its
own.

Throws an `ArgumentError` when the quantity cannot be set on that subject, since a solver with no
way to write the value has nothing to vary.
"""
function Vary(quantity::Function, subject, deps...;
              guess = nothing, lower_bound = nothing, upper_bound = nothing,
              scale = nothing, shift = nothing, name::String = "",
              role::AbstractRole = SolveFor(),
              sigma = nothing, covariance = nothing, process_noise = nothing, components = nothing)
    calc = Calc(quantity, subject, deps...)

    is_settable(calc) || throw(ArgumentError(
        "Vary: $(EpicycleBase.label(quantity)) cannot be set on a " *
        "$(nameof(typeof(subject))) — there is no `set_quantity!` method for " *
        "that pair, so a solver has no way to change it."))

    # A date is varied as the days from a reference epoch, which a solver can move.
    if calc() isa AstroEpochs.Time
        calc, guess, lower_bound, upper_bound =
            _epoch_variable(quantity, subject, deps, guess, lower_bound, upper_bound)
    end
    value = calc()
    value isa Union{Real, AbstractVector{<:Real}} || throw(ArgumentError(
        "Vary: $(EpicycleBase.label(quantity)) has a $(nameof(typeof(value))) value, and a solver " *
        "varies numbers, so it cannot vary this quantity."))

    positions = components === nothing ? nothing : _component_positions(quantity, subject, calc, components)
    n = positions === nothing ? calc_numvars(calc) : length(positions)
    covariance = _prior_covariance(sigma, covariance, n)

    # A box bound and a covariance are two different claims about one variable,
    # and no solver reads both. Saying so here is what keeps the mistake from
    # becoming a setting that is quietly ignored.
    if covariance !== nothing
        given = sigma === nothing ? "covariance" : "sigma"
        for (kw, v) in (("lower_bound", lower_bound), ("upper_bound", upper_bound),
                        ("scale", scale), ("shift", shift))
            v === nothing || throw(ArgumentError(
                "Vary: $kw and $given cannot both be given. An estimated " *
                "quantity is bounded by its uncertainty, and there is no filter " *
                "for a box bound to act on."))
        end
    end
    process_noise === nothing || covariance !== nothing || throw(ArgumentError(
        "Vary: process_noise needs an a priori sigma or covariance. Process noise is added to a " *
        "covariance between updates, so there is nothing for it to grow."))

    guess === nothing || set_quantity!(calc; to = guess)

    sv = SolverVariable(; calc = calc, lower_bound = lower_bound,
                        upper_bound = upper_bound, scale = scale,
                        shift = shift, name = name, role = role,
                        covariance = covariance, process_noise = process_noise,
                        components = positions)
    return _register_vary!(sv)       # attaches to the next step inside a target! block
end

# ── Varying a date ───────────────────────────────────────────────────────────
#
# A solver moves numbers, so a quantity whose value is a Time is varied through a number: the days
# from a reference epoch, counted in TAI so the count is elapsed time across a leap second.

"""The quantity, its subject and dependencies, and the TAI epoch its offset is counted from."""
struct EpochOffset{F,S,D<:Tuple}
    quantity::F
    subject::S
    deps::D
    reference::AstroEpochs.Time
end

"""Days from the reference epoch to the quantity's epoch, in TAI."""
days_from_reference(o::EpochOffset) = o.quantity(o.subject, o.deps...).tai - o.reference

function EpicycleBase.set_quantity!(o::EpochOffset, ::typeof(days_from_reference); to)
    held  = o.quantity(o.subject, o.deps...)
    scale = Symbol(lowercase(string(nameof(typeof(held.scale)))))
    moved = AstroEpochs.Time(getproperty(o.reference + to, scale), held.format)
    return EpicycleBase.set_quantity!(o.subject, o.quantity, o.deps...; to = moved)
end

EpicycleBase.label(::typeof(days_from_reference)) = "Epoch"
EpicycleBase.unit(::typeof(days_from_reference))  = "days"

# The subject is what the sequence must restore between iterations, not the offset that wraps it.
AstroCallbacks._subjects_from_calc(c::Calc{typeof(days_from_reference)}) = (first(c.args).subject,)

function _epoch_variable(quantity, subject, deps, guess, lower_bound, upper_bound)
    for (kw, v) in (("guess", guess), ("lower_bound", lower_bound), ("upper_bound", upper_bound))
        v === nothing || v isa AstroEpochs.Time || throw(ArgumentError(
            "Vary: $(EpicycleBase.label(quantity)) is a date, so $kw is a Time; got $(typeof(v))."))
    end
    start  = guess === nothing ? quantity(subject, deps...) : guess
    offset = EpochOffset(quantity, subject, deps, start.tai)
    days(t) = t === nothing ? nothing : t.tai - offset.reference
    return Calc(days_from_reference, offset), (guess === nothing ? nothing : 0.0),
           days(lower_bound), days(upper_bound)
end

# The a priori uncertainty of a variable of `n` components: `sigma`, one standard deviation for all
# of them or one each, held as the variances; or `covariance`, a matrix.
function _prior_covariance(sigma, covariance, n)
    if sigma !== nothing
        covariance === nothing || throw(ArgumentError(
            "Vary: give sigma or covariance, not both. sigma is the standard deviation of each " *
            "component, independent of the others, and covariance is a matrix, for components that are correlated."))
        ok = sigma isa Real || (sigma isa Union{AbstractVector,Tuple} && all(s -> s isa Real, sigma))
        ok || throw(ArgumentError(
            "Vary: sigma must be a standard deviation, or a vector of one per component; got $(typeof(sigma))"))
        all(s -> isfinite(s) && s >= 0, sigma) || throw(ArgumentError(
            "Vary: sigma must be finite and non-negative; got $sigma"))
        sigma isa Real && return Float64(sigma)^2
        length(sigma) == n || throw(ArgumentError(
            "Vary: sigma must have one entry per component, so $n; got $(length(sigma))"))
        return Float64.(collect(sigma)) .^ 2
    end
    covariance === nothing && return nothing
    if !(covariance isa AbstractMatrix)
        hint = covariance isa Real && covariance >= 0 ? " sigma = $(sqrt(covariance))" :
               covariance isa AbstractVector{<:Real} && all(>=(0), covariance) ? " sigma = $(sqrt.(covariance))" : " sigma"
        throw(ArgumentError(
            "Vary: covariance is a matrix, for components that are correlated; give independent " *
            "uncertainties as standard deviations with$hint"))
    end
    size(covariance) == (n, n) || throw(ArgumentError(
        "Vary: covariance must be $n × $n, one row and column per component; got $(size(covariance))"))
    return covariance
end

# The positions `components` names in the quantity's value, in the value's order. A name matches a
# label it equals or begins, followed by a space; the labels are the ones a fit prints.
function _component_positions(quantity, subject, calc, components)
    n = calc_numvars(calc)
    what = "$(EpicycleBase.label(quantity)) of a $(nameof(typeof(subject)))"
    t = EpicycleBase.tag(quantity)
    labels = t === nothing ? nothing : AstroProp.component_labels(subject, t)
    entries = components isa Union{Tuple,AbstractVector} ? components : (components,)
    isempty(entries) && throw(ArgumentError("Vary: components is empty; leave it out to vary all of $what"))
    out = Int[]
    for c in entries
        if c isa Integer
            1 <= c <= n || throw(ArgumentError("Vary: $what has $n components; got position $c"))
            push!(out, c)
        elseif c isa Union{Symbol,AbstractString}
            labels === nothing && throw(ArgumentError(
                "Vary: $what has no component names; give positions, 1 to $n"))
            s = string(c)
            found = findall(l -> l == s || startswith(l, s * " "), labels)
            isempty(found) && throw(ArgumentError(
                "Vary: $what has no component $(repr(s)); its components are $(join(repr.(labels), ", "))"))
            append!(out, found)
        else
            throw(ArgumentError("Vary: a component is a name or a position; got $(repr(c))"))
        end
    end
    allunique(out) || throw(ArgumentError("Vary: components names a component of $what twice"))
    return sort(out)
end

# ── Reading and writing a variable ───────────────────────────────────────────
#
# What a solver needs of a variable, whether it optimises or estimates: how many
# scalars it is, what it reads now, and how to write an iterate back. Everything
# goes through the Calc, so the subject is updated in place and the next
# propagation sees it.

"""
    length_of(v::SolverVariable)

How many scalars the variable contributes to the solver's vector.
"""
length_of(v::SolverVariable) = v.numvars

"""
    current_value(v::SolverVariable)

Read the variable's present value from its subject: the components it varies, when it varies
some of them.
"""
current_value(v::SolverVariable) = v.components === nothing ? v.calc() : v.calc()[v.components]

"""
    assign!(v::SolverVariable, x)

Write a solver iterate back onto the variable's subject. A variable of some components writes
those and leaves the rest as the subject has them.

# Returns
`nothing`. The subject is modified in place.
"""
function assign!(v::SolverVariable, x)
    set_quantity!(v.calc; to = _with_components(v, x))
    return nothing
end

# The full value with the variable's components replaced by x, or x for a variable of all of them.
function _with_components(v::SolverVariable, x)
    v.components === nothing && return x
    full = collect(Float64, v.calc())
    full[v.components] .= x
    return full
end

"""
    set_sol_var(var::SolverVariable, val::Vector)

Set the value(s) of the solver variable struct
"""
function set_sol_var(var::SolverVariable,val::Vector)
    # Test this calc is settable
    if !is_settable(var.calc)
        throw(ArgumentError("set_sol_var: calc type $(typeof(var.calc)) does not support setting values."))
    end

    # Delegate to AstroCallbacks; accept vectors for both scalar and vector calcs
    n = var.numvars
    length(val) == n || throw(ArgumentError("set_sol_var: expected length $n (got $(length(val)))."))
    if var.components !== nothing
        set_quantity!(var.calc; to = _with_components(var, val))
    elseif n == 1
        set_quantity!(var.calc; to = val[1])
    else
        set_quantity!(var.calc; to = val)
    end
    return var
end

"""
    get_sol_var(var::SolverVariable)

Get the solver variable values from the struct.
"""
function get_sol_var(var::SolverVariable)
    # Always return a Vector for SequenceManager
    vals = current_value(var)
    return vals isa AbstractVector ? vals : [vals]
end

"""
    apply_event(event::Event)

Execute the event's function closure.
"""
function apply_event(event::Event)
    event.event()
    return nothing
end

include("constraint.jl")
include("transcription.jl")
include("hermite_simpson.jl")
include("solver_monitor.jl")       # the live status box; the IPOPT driver below feeds it
include("ipopt_backend.jl")
include("sequence.jl")
include("sequence_report.jl")

# The direct transcription layer. Order matters: each file assumes what the ones
# before it define, and the tags and the phase come before anything that
# dispatches on them.
include("element_interface.jl")
include("autodiff.jl")
include("collocation_phase.jl")
include("direct_variable.jl")
include("path_constraint.jl")
include("collocation.jl")
include("linkage.jl")
include("jacobian_storage.jl")
include("system_function.jl")
include("collocation_sequence.jl")
include("spec_api.jl")
include("diagnostics.jl")
include("collocation_eval.jl")


# Shooting. The manager and the do-block verbs come first, then the two
# transcriptions that subtype AbstractShootingPhase.
include("kepler_time_domain.jl")
include("shooting_sequence.jl")
include("spec_api_shooting.jl")
include("sims_flanagan.jl")
include("mga_ndsms.jl")

# One NLP from any mix of collocation and shooting phases, so it comes after
# every phase type it may be handed.
include("oc_manager.jl")

# The vocabulary a problem is written in. Last, because every verb in it
# dispatches on something defined above.
include("spec_vocabulary.jl")

# A targeting problem written in flight order, GMAT-style. After the vocabulary it records.
include("target_block.jl")

# Estimation. These stay submodules rather than being flattened in, because each
# is a self-contained subject — a measurement, a factorisation, a file format —
# and their names are re-exported below so a user need not say which.
# Tracking measurements: the models an estimator or simulator computes, the observations they are
# compared with, and `observe`, which computes one for the other from the participants' motion.
import AstroCallbacks: epoch            # an observation's epoch, as a spacecraft's
import EpicycleBase: AbstractParamTag, get_field, set_field!, label, set_quantity!, tag
using EpicycleBase: ModelVariable
using AstroModels: GroundStation, SpacecraftHistory, get_state, state_at, segments, is_visible, elevation
using StaticArrays: SVector
include("measurements/signal_path.jl")
include("measurements/noise.jl")
include("measurements/measurements.jl")
include("measurements/observations.jl")
include("measurements/observe.jl")

include("UDU.jl")
include("ProcessNoiseModels.jl")
include("TrackingDataIO.jl")

# The orbit determination problem, and the trajectory layout, measurement rows and record matching
# the estimators and the simulator share.
include("od_problem.jl")

using .UDU: udu_from_P, udu_to_P, thornton_time_update!, bierman_measurement_update!
using .ProcessNoiseModels: ProcessNoiseModel, NoNoise, DiagonalSNC, GaussMarkov, PerPass, discretize
using Random: Random
using .TrackingDataIO: TDMFile,
                       AbstractTrackingDataFormat, CCSDS_KVN, TDMHeader,
                       TDMSegmentMeta, write_records, read_records, TDM_VERSION,
                       ALLOWED_TIME_SYSTEMS, ALLOWED_MODES, ALLOWED_RANGE_UNITS,
                       REQUIRED_META_KEYS, tdm_observation, tdm_range_units

# Batch least squares and the sequential filter on a TrajectoryData, and simulated tracking data on
# the same trajectories.
include("od_passes.jl")         # per-pass biases for Batch and SRIF
include("od_observability.jl")  # what the data determine apart from the a priori
include("od_batch.jl")
include("od_sequential.jl")
include("od_srif.jl")
include("od_summary.jl")       # what a fit prints
include("od_report.jl")        # the report an estimator writes as it runs
include("od_residuals.jl")     # a fit's residuals as a table
include("od_measurement_set.jl") # the measurements built from records
include("od_ephemeris_residuals.jl")    # the residual table along an ephemeris, with no fit
include("od_editor.jl")          # Editor, Accept, Reject: what a solve may use of its records
include("MeasurementSimulation.jl")

include("precompile.jl")

end
