# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LGPL-3.0-only OR LicenseRef-GenAstro-Commercial OR LicenseRef-GenAstro-Evaluation

# Run every package's test suite with Pkg.test from an existing environment that has the packages
# developed, one Julia process per package, so each suite gets its own test dependencies. Each
# suite's output goes to <logdir>/<package>.log, and a status line is printed as each one starts
# and finishes, so a long run can be followed.
#
#     julia ci/test_system.jl <environment> <logdir> [package or path ...]
#
# With no packages, every workspace package runs in dependency order. A path to another
# package directory can be given as well; its directory name is the package name.

using Dates, Printf, TOML

const REPO_ROOT = dirname(@__DIR__)

env, logdir = abspath(ARGS[1]), abspath(ARGS[2])
targets = length(ARGS) > 2 ? ARGS[3:end] : TOML.parsefile(joinpath(REPO_ROOT, "Project.toml"))["workspace"]["projects"]
mkpath(logdir)

dir_of(t) = isdir(t) ? abspath(t) : joinpath(REPO_ROOT, t)
name_of(t) = basename(normpath(dir_of(t)))

# The last "Test Summary" header and its first row, which carry the totals.
function summary(log)
    lines = readlines(log)
    i = findlast(l -> occursin("Test Summary:", l), lines)
    i === nothing && return "no test summary"
    return strip(lines[i]) * " | " * strip(get(lines, i + 1, ""))
end

results = Tuple{String,Bool,Float64,String}[]
t_all = time()
for t in targets
    name = name_of(t)
    script = joinpath(dir_of(t), "test", "runtests.jl")
    if !isfile(script)
        println("$(now()) skip   $name: no test/runtests.jl")
        continue
    end
    log = joinpath(logdir, "$name.log")
    println("$(now()) start  $name")
    flush(stdout)
    t0 = time()
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$env -e "using Pkg; Pkg.test(\"$name\")"`
    ok = success(pipeline(cmd; stdout = log, stderr = log))
    s = summary(log)
    push!(results, (name, ok, time() - t0, s))
    @printf("%s %s %s in %.0f s: %s\n", now(), ok ? "pass  " : "FAIL  ", name, time() - t0, s)
    flush(stdout)
end

println("\nSummary, $(round(Int, (time() - t_all) / 60)) min")
for (name, ok, dt, s) in results
    @printf("  %-6s %-20s %6.0f s  %s\n", ok ? "pass" : "FAIL", name, dt, s)
end
exit(all(r -> r[2], results) ? 0 : 1)
