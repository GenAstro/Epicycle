# History

A spacecraft's `history` records its trajectory, whether propagated or read from a file, and
answers two questions about it: what was the state at a given time, and what times are covered.

The trajectory is held as segments. A segment is one continuous arc: its epochs, its states, its
coordinate system and a name. A maneuver, a gap or a new propagation starts a new segment.

## How a History Is Filled

Most histories are filled for you. Each `propagate!` call records one segment, `maneuver!`
records a one-state segment at the burn, and `read_ephemeris` reads files into a new history with
one segment per data block.

!!! note "Needs AstroProp and AstroManeuvers"
    The setup below uses AstroProp and AstroManeuvers through `Epicycle`. Everything after it
    works on any `SpacecraftHistory`, however it was filled.

```julia
using Epicycle

sat = Spacecraft()

gravity = PointMassGravity(earth)
forces  = ForceModel(gravity)
integ   = IntegratorConfig(DP8(); abstol = 1e-12, reltol = 1e-12, dt = 60.0)
prop    = OrbitPropagator(forces, integ)

toi = ImpulsiveManeuver(axes = VNB(), element1 = 2.518)

propagate!(prop, sat, StopAt(sat, PropDurationDays(), 0.5))
maneuver!(sat, toi)
propagate!(prop, sat, StopAt(sat, PropDurationDays(), 0.5))

sat.history
```
```
SpacecraftHistory, 3 segments, 2015-09-21T12:24:20.184 TT to 2015-09-22T12:24:20.184 TT
  1  propagate  2015-09-21T12:24:20.184 to 2015-09-22T00:24:20.184   368 states
  2  maneuver   2015-09-22T00:24:20.184                              1 state
  3  propagate  2015-09-22T00:24:20.184 to 2015-09-22T12:24:20.184   61 states
```

A history read from files:

```julia
h = read_ephemeris(["day1.oem", "day3.oem"])
```

## Reading States

`state_at` gives the state at any covered time, interpolated within the one segment that covers
it, in that segment's coordinate system:

```julia
c = state_at(sat, t)          # a spacecraft, or a history: state_at(sat.history, t)
```

At a maneuver the trajectory has two states, one before the burn and one after. `state_at` gives
the state after it; `side = :before` gives the state before it:

```julia
state_at(sat, t_burn)                    # after the burn
state_at(sat, t_burn; side = :before)    # before it
```

`coverage` lists the covered intervals in time order. Segments that meet, as at a maneuver, are
joined into one interval, so a second interval means a gap:

```julia
h = read_ephemeris(["day1.oem", "day3.oem"])
coverage(h)
```
```
2-element Vector{Tuple{Time{Float64}, Time{Float64}}}:
 (2026-10-21T00:00:00.000 TAI, 2026-10-22T00:00:00.000 TAI)
 (2026-10-23T00:00:00.000 TAI, 2026-10-24T00:00:00.000 TAI)
```

There is no extrapolation. A time in a gap, or outside the history, is an error that names the
nearest covered times:

```julia
state_at(h, t_day2)
```
```
ERROR: ArgumentError: state_at: 2026-10-22T12:00:00.000 TAI is in a gap. The history before it
ends at 2026-10-22T00:00:00.000 TAI; the history after it starts at 2026-10-23T00:00:00.000 TAI
```

Where a file gives a usable span narrower than its data, the segment covers only that span.

## Overlapping Segments

Segments overlap when two of them cover the same time: propagating the same interval twice, or
reading a predicted and a definitive file for the same days. They may give different states, so
the history does not choose silently. By default, `state_at` in an overlap is an error, and
`show` lists the overlap:

```julia
propagate!(prop, sat, StopAt(sat, PropDurationDays(), 1.0))
sat.state = x0; sat.time = t0                       # start again, with drag
propagate!(prop_drag, sat, StopAt(sat, PropDurationDays(), 1.0))
sat.history
```
```
SpacecraftHistory, 2 segments, 2026-10-21T00:00:00.000 TAI to 2026-10-22T00:00:00.000 TAI
  1  propagate  2026-10-21T00:00:00.000 to 2026-10-22T00:00:00.000   1204 states
  2  propagate  2026-10-21T00:00:00.000 to 2026-10-22T00:00:00.000   1211 states
  Segments 1 and 2 overlap from 2026-10-21T00:00:00.000 to 2026-10-22T00:00:00.000; overlap = :error
```
```julia
state_at(sat, t0)
```
```
ERROR: ArgumentError: state_at: 2026-10-21T00:00:00.000 TAI is covered by segments 1 and 2, which
overlap. Choose with history.overlap = :newest, :oldest, or segments in order of preference
```

The history's `overlap` setting chooses, and every reader follows it, `state_at` and `coverage`
alike:

```julia
sat.history.overlap = :newest      # the segment recorded last; here the drag run
sat.history.overlap = :oldest      # the segment recorded first
sat.history.overlap = [1]          # by segment number, as show prints it
```

For files, name the file to prefer. Every segment read from it wins where it overlaps another, and
the other file fills in elsewhere:

```julia
h = read_ephemeris(["predict.oem", "definitive.oem"])
h.overlap = ["definitive.oem"]
state_at(h, t)
```

A segment recorded twice with identical states, such as the same file read twice, is not an
overlap; `show` notes it.

Segments that only meet, as at a maneuver or between consecutive `propagate!` calls, are not
overlaps and need no choice.

## Recording Your Own Trajectory

To record a trajectory you compute yourself, step by step, start a segment, record each sample
and end the segment:

```julia
cs = sat.coord_sys

start_segment!(sat.history, cs; name = "coast 1")
record!(sat.history, sat.time, to_posvel(sat))
for k in 1:60
    x, t = my_step(sat, 60.0)                  # your integrator, one 60 s step
    set_posvel!(sat, x); sat.time = t
    record!(sat.history, t, x)
end
end_segment!(sat.history)

maneuver!(sat, burn)

start_segment!(sat.history, cs; name = "coast 2")
# ... record! each step ...
end_segment!(sat.history)
```

The history checks what it is given:

- `record!` with no segment started is an error, and so is `start_segment!` while one is open.
- `maneuver!` while a segment is open is an error: end the arc before the burn.
- Each epoch must continue in the segment's direction, forward or, for a backward propagation,
  backward, with no repeats.
- States are copied and stored as `Float64`, so changing your variables afterward, or recording
  from a differentiable calculation, leaves an ordinary record.

A segment can be read while it is open, up to its last sample.

If the loop might throw, the block form ends the segment however the block exits, and keeps the
samples recorded before an error:

```julia
start_segment!(sat.history, cs; name = "coast 1") do
    for k in 1:60
        x, t = my_step(sat, 60.0)
        record!(sat.history, t, x)
    end
end
```

A complete segment, such as one built from data you already have, is added in one call:

```julia
push_segment!(sat.history, HistorySegment(times, states, cs; name = "from data"))
```

## Looking Inside Segments

The history indexes and iterates like a vector of segments, in the order they were recorded:

```julia
history = sat.history

length(history)
segment = history[1]

for segment in history
    println(segment.name, ": ", length(segment.times), " states")
end
```

A segment's fields are its record:

```julia
segment.times                # Vector{Time{Float64}}
segment.states               # Vector{CartesianState{Float64}}
segment.coordinate_system
segment.name
segment.metadata             # for a file: its source, interpolation method and usable span
```

Read them, but do not change them: the history keeps its own account of what each segment covers,
and a change made around it is not seen. Record through `record!` and `push_segment!`.

`state_at(segment, t)` evaluates one segment alone, ignoring the overlap setting.

Segments may be in different coordinate systems, since a propagation can change its origin; read
`segment.coordinate_system` before combining raw samples. `state_at` returns each state with its
own.

## Solver Iterations

A trajectory solver records the trajectory of each iteration in `history.iterations` when asked,
for diagnosing convergence or animating the solution. It is turned on at the solver:
`solve_trajectory!(...; record_iterations = true)` in AstroSolve. Iterations are kept apart from
the trajectory, and `state_at` and `coverage` never read them.

```julia
if !isempty(sat.history.iterations)
    println("solver iterations: ", length(sat.history.iterations))
end
```

To skip recording altogether, for example in a benchmark, set `save_history = false` on the
spacecraft.
