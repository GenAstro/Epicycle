```@meta
CurrentModule = AstroSolve
```

# API reference

The names a user writes to set up a problem, solve it and read the answer. The interfaces a new
transcription, phase type or measurement is written against are not exported and are imported by
name, as in `using AstroSolve: jacobian_chunk`.

## The interfaces most problems use

```@docs
Vary
Constraint
Objective
Link
continuity
Sequence
solve!
Optimize
solver_monitor!
target!
Event
CollocationPhase
HermiteSimpson
ODProblem
simulate
Batch
EKF
check_partials
```

## Public, not exported

These are referred to by the docstrings above. Call them as `AstroSolve.NLPOptions`.

```@docs
AstroSolve.AbstractRole
AstroSolve.NLPOptions
AstroSolve.JacobianPattern
```

## All exported names

```@index
```

```@autodocs
Modules = [AstroSolve, AstroSolve.TrackingDataIO, AstroSolve.ProcessNoiseModels]
Order   = [:type, :function, :macro, :constant]
Public  = true
Private = false
Filter  = t -> !(t in (Vary, Constraint, Objective, Link, continuity, Sequence, solve!,
                       Optimize, solver_monitor!, target!, Event, CollocationPhase, HermiteSimpson,
                       ODProblem, simulate, Batch, EKF, check_partials,
                       # on the tracking-data page
                       TDMFile, CCSDS_KVN, read_records, write_records, TDMHeader,
                       TDMSegmentMeta,
                       AbstractObservation, TwoWayRange, TwoWayRangeObservation, TwoWayDoppler,
                       TwoWayDopplerObservation, observe, Bias, TimeBias, Geometric))
```
