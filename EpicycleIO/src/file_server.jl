# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The dashboard's file server, on Sockets alone so the package takes no HTTP dependency, and run
# in a process of its own.
#
# A server inside the Julia session cannot answer while the session computes: socket I/O on any
# thread waits for the main thread to reach the scheduler, so a page asking for the panels during
# a fit hears nothing until the fit pauses. This process only serves, so it always answers. The
# session writes the panel files into the served directory, and a file write needs no scheduler.
#
# The package includes this file for the content types and the port range; `ensure_server` runs
# it as a script with the served directory as its argument. It prints the port it listens on,
# then serves until its standard input closes, which happens when the session closes the
# dashboard or exits.
#
# Beside the files, `/_last_request` answers how many seconds ago a page last asked for anything,
# or -1 if none ever has, which is how the session tells whether anyone is watching.

using Sockets

const _MIME = Dict(".html" => "text/html; charset=utf-8",
                   ".js"   => "text/javascript; charset=utf-8",
                   ".css"  => "text/css; charset=utf-8",
                   ".json" => "application/json; charset=utf-8",
                   ".czml" => "application/json; charset=utf-8",
                   ".jpg"  => "image/jpeg",
                   ".png"  => "image/png",
                   ".glb"  => "model/gltf-binary")

content_type(path) = get(_MIME, lowercase(splitext(path)[2]), "application/octet-stream")

# A fixed range, so a dashboard left open from an earlier session usually finds the same address
# and a bookmarked URL keeps working. Nothing is special about these numbers beyond being high,
# unassigned, and clear of the ports the common local dev servers take.
const PORT_RANGE = 8731:8780

function _listen_on_free_port()
    for port in PORT_RANGE
        try
            return Sockets.listen(Sockets.localhost, port), port
        catch e
            # Already taken — try the next one. Anything else is a real problem with the
            # machine's networking and should be seen rather than scanned past fifty times.
            e isa Base.IOError || rethrow()
        end
    end
    socket = Sockets.listen(Sockets.localhost, 0)      # let the OS pick
    return socket, Int(Sockets.getsockname(socket)[2])
end

# CORS and CORP so a page held by a VS Code tab, whose origin is not this server's, may fetch.
const _CROSS_ORIGIN = "Access-Control-Allow-Origin: *\r\nCross-Origin-Resource-Policy: cross-origin\r\n"

function _respond(conn, status, type, body)
    write(conn, "HTTP/1.1 ", status, "\r\n",
                "Content-Type: ", type, "\r\n",
                "Content-Length: ", string(sizeof(body)), "\r\n",
                "Cache-Control: no-store\r\n", _CROSS_ORIGIN, "\r\n")
    write(conn, body)
end

function _handle(conn, dir, last_request::Ref{Float64})
    line = readline(conn)
    isempty(line) && return
    parts = split(line)
    length(parts) >= 2 || return
    target = parts[2]

    while true                          # discard headers
        h = readline(conn)
        (isempty(h) || h == "\r") && break
    end

    path = split(target, '?')[1]
    if path == "/_last_request"         # the session asking, not a viewer
        age = last_request[] == 0.0 ? -1.0 : time() - last_request[]
        return _respond(conn, "200 OK", "text/plain", string(age))
    end
    last_request[] = time()
    path = path == "/" ? "/dashboard.html" : path
    name = basename(path)               # no directory traversal: filename only

    file = joinpath(dir, name)
    if isfile(file)
        _respond(conn, "200 OK", content_type(file), read(file))
    else
        _respond(conn, "404 Not Found", "text/plain", "not found: $name")
    end
end

function serve_files(dir)
    socket, port = _listen_on_free_port()
    println(port)
    flush(stdout)
    last_request = Ref(0.0)
    @async begin
        try
            read(stdin)                 # returns when the session closes it or exits
        finally
            exit(0)
        end
    end
    while true
        conn = Sockets.accept(socket)
        @async try
            _handle(conn, dir, last_request)
        catch e
            # A browser hanging up mid-response is ordinary and says nothing. Anything else is a
            # fault in our own handling, and swallowing it silently would make the page simply
            # stop working with nothing anywhere to say why.
            if !(e isa Base.IOError || e isa EOFError)
                @warn "EpicycleIO: failed to serve a request" exception = (e, catch_backtrace())
            end
        finally
            close(conn)
        end
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && serve_files(ARGS[1])
