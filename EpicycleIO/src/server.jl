# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The dashboard's server: started on the first plot, in a process of its own (file_server.jl),
# serving a Scratch space the package writes into and the page reads from over 127.0.0.1. The
# dashboard cannot run from file:// — browsers block fetch there.

mutable struct ServerHandle
    port::Int
    process::Base.Process
end

const _SERVER  = Ref{Union{Nothing, ServerHandle}}(nothing)
const _ASSETS  = Ref{Union{Nothing, String}}(nothing)

# Whether anyone is watching is a question, not something to remember. The page polls several
# times a second, so a recent request means a live viewer and a long silence means the tab was
# closed. Remembering that we once opened one is what left a closed window unreopened. The server
# process sees the requests; `_refresh_last_request!` asks it when they were.
const _LAST_REQUEST = Ref(0.0)
const _LAST_OPEN    = Ref(0.0)

const VIEWER_TIMEOUT = Ref(4.0)    # no request in this long: nobody is looking
const OPEN_GRACE     = Ref(15.0)   # a tab existed and went away: allow this long before another
const COLD_GRACE     = Ref(120.0)  # nothing has ever connected: a browser can be slow to start

"""Set false to stop plots opening a dashboard tab. On by default; tests and scripts turn it off."""
const AUTO_OPEN = Ref(true)

"""
    auto_open!(on::Bool)

Whether drawing opens a dashboard tab when none is watching. On by default.
"""
auto_open!(on::Bool) = (AUTO_OPEN[] = on)

"""The writable directory the dashboard is served from."""
function assets_dir()
    if _ASSETS[] === nothing
        dir = @get_scratch!("epicycle_io")
        _ASSETS[] = dir
    end
    stage_assets(_ASSETS[])
    return _ASSETS[]
end

# Copy packaged assets across when they are missing or older than the source. Skipping unchanged
# files matters: the dashboard polls modification times, so copying unconditionally would make it
# reload on every call.
function stage_assets(dir::AbstractString)
    src_dir = joinpath(@__DIR__, "assets")
    isdir(src_dir) || return dir
    for name in readdir(src_dir)
        src = joinpath(src_dir, name)
        isfile(src) || continue
        dst = joinpath(dir, name)
        if !isfile(dst) || mtime(src) > mtime(dst)
            cp(src, dst; force = true)
        end
    end
    return dir
end

const FILE_SERVER = joinpath(@__DIR__, "file_server.jl")

"""
    server_log() -> String

The file the dashboard server writes its errors to, rewritten each time it starts. It is kept
apart from the directory the dashboard is served from.
"""
server_log() = joinpath(@get_scratch!("epicycle_io_logs"), "dashboard_server.log")

# Run `spawn` with our standard output and error kept from the child. On Windows, a redirected
# stdout or stderr (a pipe, under output capture) is an inheritable handle, and a child inherits
# it even when its own output goes elsewhere, holding the pipe open for as long as it runs.
# Elsewhere descriptors are closed on exec, and nothing needs doing.
function _without_inherited_output(spawn)
    Sys.iswindows() || return spawn()
    handles = [ccall(:_get_osfhandle, Ptr{Cvoid}, (Cint,), fd) for fd in (1, 2)]
    handles = filter(h -> h != Ptr{Cvoid}(-1) && h != Ptr{Cvoid}(-2), handles)
    inherit(h, on) = ccall((:SetHandleInformation, "kernel32"), stdcall, Cint,
                           (Ptr{Cvoid}, UInt32, UInt32), h, 0x1, on ? 0x1 : 0x0)
    was = [begin
        flags = Ref{UInt32}(0)
        ok = ccall((:GetHandleInformation, "kernel32"), stdcall, Cint, (Ptr{Cvoid}, Ref{UInt32}), h, flags)
        ok != 0 && (flags[] & 0x1) != 0
    end for h in handles]
    foreach((h, w) -> w && inherit(h, false), handles, was)
    try
        return spawn()
    finally
        foreach((h, w) -> w && inherit(h, true), handles, was)
    end
end

# The log's contents for an error message, or nothing when it is empty or unreadable.
function _server_log_text(log::AbstractString)
    text = try
        strip(read(log, String))
    catch
        ""
    end
    return isempty(text) ? "" : "\nIts log, $log:\n" * text
end

"""Start the server if it is not already up, and return its handle."""
function ensure_server()
    h = _SERVER[]
    h === nothing || !process_running(h.process) || return h

    dir = assets_dir()

    # The served directory outlives the process. Starting a session onto the last one's panels
    # would show plots this Julia knows nothing about, and they would never go away because
    # nothing here would ever republish them.
    sweep_panel_files()
    atomic_write(joinpath(dir, "dashboard.json"), "{\"panels\":[]}")
    atomic_write(joinpath(dir, NARRATION_FILE), "{}")      # nor an earlier session's caption
    sweep_narration_files()
    _LAST_MANIFEST[] = ""

    # The server needs only Sockets, so it starts in under a second. Its standard input is ours:
    # when this session exits, the pipe closes and the server goes with it.
    # Its errors go to a log file of its own, not to our stderr. A caller capturing output, as
    # Documenter does around every example, reads its stderr pipe to the end, and a server holding
    # that pipe would keep the end from ever coming.
    log = server_log()
    cmd = `$(Base.julia_cmd()) --startup-file=no --history-file=no $FILE_SERVER $dir`
    process = _without_inherited_output() do
        open(pipeline(cmd; stderr = log); read = true, write = true)
    end
    line = readline(process)
    port = tryparse(Int, strip(line))
    port === nothing && error("EpicycleIO: the dashboard server did not start; it said: ", repr(line),
                              _server_log_text(log))
    h = ServerHandle(port, process)
    _SERVER[] = h
    # A restart after close_dashboard: the panels this session holds were swept with the files
    # above, so every one is published again, not only the one whose plot started the server.
    for p in panels()
        _publish(panel_file(p), payload(p))
    end
    isempty(panels()) || (_LAST_MANIFEST[] = ""; publish_manifest())
    return h
end

# Ask the server when a page last asked it for anything.
function _refresh_last_request!()
    h = _SERVER[]
    h === nothing && return nothing
    age = try
        sock = Sockets.connect(Sockets.localhost, h.port)
        try
            write(sock, "GET /_last_request HTTP/1.1\r\nHost: 127.0.0.1\r\nConnection: close\r\n\r\n")
            raw = read(sock, String)
            parse(Float64, last(split(raw, "\r\n\r\n"; limit = 2)))
        finally
            close(sock)
        end
    catch e
        e isa Base.IOError || e isa ArgumentError || rethrow()
        return nothing                  # a server that does not answer is one ensure_server restarts
    end
    _LAST_REQUEST[] = age < 0 ? 0.0 : time() - age
    return nothing
end

"""
    dashboard_url(panels...)

The dashboard's address. Naming panels scopes the page to just those, which is how one browser
tab shows a subset without the panels themselves being anywhere different.
"""
function dashboard_url(titles::AbstractString...)
    base = "http://127.0.0.1:$(ensure_server().port)/dashboard.html"
    isempty(titles) && return base
    return base * "?panels=" * join(panel_id.(titles), ",")
end

"""
    open_dashboard()
    open_dashboard(panel, more...)

Open the dashboard: in an editor tab in the VS Code Julia REPL, in a browser tab anywhere else.

With no arguments you get every panel. Naming panels opens a tab showing only those, which is
how you spread twelve plots across a few windows without splitting where they live:

```julia
open_dashboard("Range residuals", "Range-rate residuals")   # navigation, in its own tab
open_dashboard("Porkchop")                                  # one plot, full size
```

The panels are still one set on one server. A scoped tab is a view of it, so a panel that
several tabs show updates in all of them. In VS Code, opening the same panels again brings their
tab back rather than adding another.

# Arguments
- `titles`: the panels to show. With none, the tab shows every panel.

# Notes
A browser tab opens through the operating system's usual handler. If that fails — no browser, or
a headless machine — you get a warning carrying the URL rather than an error, because failing to
open a window is not a reason to stop a run.

# Returns
`nothing`.
"""
function open_dashboard(titles::AbstractString...)
    url = dashboard_url(titles...)
    _show_in_vscode(titles) || _open_browser(url)
    _LAST_OPEN[] = time()
    return nothing
end

# The Julia extension shows HTML given this MIME type in an editor tab of its own, one per id. The
# tab holds the page rather than its address, so the page is told where its server is (`<base>`)
# and which panels to draw.
function _show_in_vscode(titles)
    isdefined(Main, :VSCodeServer) || return false
    ids = panel_id.(collect(titles))
    title = isempty(titles) ? "Epicycle" : "Epicycle: " * join(titles, ", ")
    id = "epicycle-dashboard" * (isempty(ids) ? "" : "-" * join(ids, "-"))
    try
        display(MIME("application/vnd.julia-vscode.custompane+html;id=$id;title=\"$title\""), vscode_page(ids))
        return true
    catch e
        e isa MethodError || rethrow()
        return false
    end
end

"""The dashboard page as a VS Code tab holds it: told its server's address and its panels."""
function vscode_page(ids = String[])
    page = read(joinpath(assets_dir(), "dashboard.html"), String)
    setup = "<base href=\"http://127.0.0.1:$(ensure_server().port)/\" />\n" *
            (isempty(ids) ? "" : "<script>window.DASHBOARD_PANELS = $(JSON.json(join(ids, ",")));</script>\n")
    return replace(page, "<head>" => "<head>\n" * setup; count = 1)
end

function _open_browser(url)
    try
        if Sys.iswindows()
            run(`cmd /c start "" $url`; wait = false)
        elseif Sys.isapple()
            run(`open $url`; wait = false)
        else
            run(`xdg-open $url`; wait = false)
        end
    catch e
        @warn "EpicycleIO: could not open a browser. Go to $url yourself." exception = e
    end
end

"""
Open a tab when nothing is watching.

Asks rather than remembers: the page polls several times a second, so a request in the last few
seconds means a viewer is alive. Closing the window therefore brings a new one back on the next
plot, which remembering that a tab was once opened did not.
"""
function wants_browser()
    now = time()
    now - _LAST_REQUEST[] < VIEWER_TIMEOUT[] && return false      # someone is looking

    if _LAST_REQUEST[] == 0.0
        # Nothing has ever connected, so a tab we opened is still starting. A cold browser can
        # take longer than a script does to run, and treating that silence as "no viewer" is
        # what opened a second tab onto the same plots.
        return now - _LAST_OPEN[] >= COLD_GRACE[]
    end

    # Something did connect and then stopped, so a tab existed and was closed.
    return now - _LAST_OPEN[] >= OPEN_GRACE[]
end

const _LAST_ASKED = Ref(0.0)

function ensure_browser()
    AUTO_OPEN[] || return nothing
    if time() - _LAST_ASKED[] > 0.5                # a plot drawn trace by trace asks once
        _LAST_ASKED[] = time()
        _refresh_last_request!()
    end
    wants_browser() && open_dashboard()
    return nothing
end

"""
    close_dashboard()

Stop the local server.

An open tab stops updating and reports that it is disconnected. Your panels are untouched — they
live in Julia, not in the page — so the next plot starts the server again and a new tab picks up
where this one left off.

# Notes
Calling this when nothing is serving does nothing.

# Returns
`nothing`.

# Examples
```julia
close_dashboard()
```
"""
function close_dashboard()
    h = _SERVER[]
    h === nothing && return nothing
    close(h.process)                    # the server exits when its input closes
    timedwait(() -> !process_running(h.process), 5.0) === :ok || kill(h.process)
    _LAST_ASKED[] = 0.0
    _SERVER[] = nothing
    _LAST_REQUEST[] = 0.0
    _LAST_OPEN[] = 0.0
    # The next server start sweeps the served directory and writes an empty manifest, so the
    # manifest this session already published is no longer on disk. Forget it, or the next publish
    # compares equal, skips the write, and the page loads an empty panel list.
    _LAST_MANIFEST[] = ""
    return nothing
end
