# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0


# Everything reaching the browser goes through `_publish`. Three properties, all
# of which exist because of live update rather than in spite of it:
#
#   atomic    — write a temporary file and rename it, so the dashboard can never fetch half a
#               figure. Polling a file mid-write is otherwise a real, intermittent failure.
#   throttled — a solver callback can publish thousands of times a second. Writes to one id
#               coalesce, last value wins, and the pending one is flushed at exit.
#   immediate — a write is made at once, on the caller's task. A task started to make it, or a
#               timer, waits for the run feeding it to pause, which during a fit may be the whole
#               fit. So a value held back by the throttle also goes out with the next publish
#               after its interval, and `flush_publishes` sends what is left.
#
# This is also where transport changes. Swapping polled files for a websocket changes this file
# and the dashboard's fetch loop, and nothing a user types.

const MIN_INTERVAL = Ref(0.10)          # seconds between writes to one id

const _LAST    = Dict{String, Float64}()      # id => time of last write
const _PENDING = Dict{String, String}()       # id => payload waiting to go out
const _TIMERS  = Dict{String, Timer}()
const _LOCK    = ReentrantLock()

"""Write `payload` to `path` so a reader never sees it partly written."""
function atomic_write(path::AbstractString, payload::AbstractString)
    dir = dirname(path)
    tmp = joinpath(dir, ".tmp_" * basename(path) * "_" * string(getpid()) * "_" * string(rand(UInt32)))
    open(tmp, "w") do io
        write(io, payload)
    end
    mv(tmp, path; force = true)          # atomic on Windows and POSIX alike
    return path
end

"""
    _publish(id, payload)

Write a payload for the page and return. Writes to the same id inside `MIN_INTERVAL`
coalesce, so a solver publishing every iteration costs one write per interval rather than one
per iteration.
"""
function _publish(id::AbstractString, payload::AbstractString)
    lock(_LOCK) do
        now  = time()
        last = get(_LAST, id, 0.0)

        if now - last >= MIN_INTERVAL[]
            _LAST[id] = now
            delete!(_PENDING, id)
            _write_now(id, payload)
        else
            _PENDING[id] = payload                     # last value wins
            if !haskey(_TIMERS, id)
                wait_for = MIN_INTERVAL[] - (now - last)
                _TIMERS[id] = Timer(wait_for) do _
                    lock(_LOCK) do
                        delete!(_TIMERS, id)
                        p = pop!(_PENDING, id, nothing)
                        p === nothing && return
                        _LAST[id] = time()
                        _write_now(id, p)
                    end
                end
            end
        end
        # Held-back values whose interval has passed, which their timers would write only when
        # the run pauses.
        for (other, p) in collect(_PENDING)
            other == id && continue
            now - get(_LAST, other, 0.0) >= MIN_INTERVAL[] || continue
            delete!(_PENDING, other)
            _LAST[other] = now
            _write_now(other, p)
        end
    end
    return nothing
end

function _write_now(id::AbstractString, payload::AbstractString)
    try
        atomic_write(joinpath(assets_dir(), id), payload)
    catch e
        @warn "EpicycleIO: could not publish $id" exception = e
    end
end

"""
    flush_publishes()

Write out anything still waiting, and return once every publish made so far is on disk. Called
before the process exits so the last state of a live plot is never the one that got dropped, and
by a run that has drawn a set of panels and goes back to computing.
"""
function flush_publishes()
    lock(_LOCK) do
        for (_, t) in _TIMERS
            close(t)
        end
        empty!(_TIMERS)
        for (id, payload) in _PENDING
            _LAST[id] = time()
            _write_now(id, payload)
        end
        empty!(_PENDING)
    end
    return nothing
end
# ─── What gets published ──────────────────────────────────────────────────────────────────────

# A scene is CZML, which Cesium wants under its own extension.
panel_file(p::Panel) = "panel_" * p.id * (p.family === :scene ? ".czml" : ".json")

"""Publish one panel's figure, and the manifest if the set of panels changed."""
function publish_panel(p::Panel)
    ensure_server()
    _publish(panel_file(p), payload(p))
    publish_manifest()
    return nothing
end

const _LAST_MANIFEST = Ref("")

function publish_manifest()
    m = JSON.json(manifest())
    m == _LAST_MANIFEST[] && return nothing
    _LAST_MANIFEST[] = m
    _publish("dashboard.json", m)
    return nothing
end
