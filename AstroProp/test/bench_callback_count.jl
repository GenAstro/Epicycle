# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0
#
# Instrumentation: count how many times the mean semi-major axis is evaluated per accepted ODE
# step during a propagate! that stops on it.
#
# Method: stop on `counted_mean_sma`, which calls `mean_long_sma` and increments a Ref. Runs one
# full propagation (no benchmarking wrapper) and prints:
#   - wall time
#   - final time (days)

#   - accepted ODE steps
#   - total mean SMA evaluations
#   - calls per accepted step   <-- the number we care about
#
# Hypothesis: this ratio is ~28, based on the earlier ratio of alloc counts.
# If confirmed, the fix is in the callback wiring (ContinuousCallback config or the
# root-finding polling schedule), not in the mean SMA quantity itself.
#
# Run manually:
#   using Pkg; Pkg.activate("<environment>")
#   include("AstroProp/test/bench_callback_count.jl")

using AstroProp
using SciMLBase: ContinuousCallback
using AstroModels, AstroStates, AstroEpochs
using AstroCallbacks
using AstroUniverse: earth
using OrdinaryDiffEqVerner: Vern9

const MEAN_SMA_TARGET = 6768.0    # km
const _MEANSMA_CALLS  = Ref(0)

# The quantity the stop reads, with a counter bump.
counted_mean_sma(sat) = (_MEANSMA_CALLS[] += 1; mean_long_sma(sat))


function make_sat()
    kep = KeplerianState(6778.137, 0.0, deg2rad(51.6), 0.0, 0.0, 0.0)
    Spacecraft(;
        state = CartesianState(kep, earth.mu),
        time  = Time("2020-01-01T00:00:00", UTC(), ISOT()),
        name  = "SKSat",
        mass  = 1000.0,
        drag  = SphericalDrag(c_d = 2.2, drag_area = 10.0),
        save_history = false,
    )
end

function make_prop()
    gravity = PointMassGravity(earth, ())
    drag    = AtmosphericDrag(earth; model = Exponential())
    forces  = ForceModel(gravity, drag)
    integ   = IntegratorConfig(Vern9(); reltol = 1e-10, abstol = 1e-10, dt = 60.0)
    return OrbitPropagator(forces, integ)
end

# ── Warmup (compile everything) ──────────────────────────────────────────────
println("Warmup pass (short prop, discards counter)...")
sat = make_sat(); prop = make_prop()
propagate!(prop, sat,
    StopAt(counted_mean_sma, sat; equals = MEAN_SMA_TARGET, direction=-1),
    StopAt(sat, PropDurationSeconds(), 3600.0))     # 1 hour, just to compile

# ── Instrumented run ─────────────────────────────────────────────────────────
println("\nInstrumented propagation to a mean SMA of $(MEAN_SMA_TARGET) km ...")
sat = make_sat(); prop = make_prop()
_MEANSMA_CALLS[] = 0
t0  = time()
sol = propagate!(prop, sat, StopAt(counted_mean_sma, sat; equals = MEAN_SMA_TARGET, direction=-1))
elapsed_s = time() - t0

nsteps          = length(sol.t)
ncalls          = _MEANSMA_CALLS[]
calls_per_step  = ncalls / nsteps
tf_days         = sol.t[end] / 86400.0
us_per_call     = 1e6 * elapsed_s / ncalls
us_per_step     = 1e6 * elapsed_s / nsteps

println()
println("═══════════════════════════════════════════════════════════════")
println("  wall time                = ", round(elapsed_s;      digits=2), " s")
println("  final time               = ", round(tf_days;        digits=3), " days")
println("  ODE steps (accepted)     = ", nsteps)
println("  mean SMA evaluations     = ", ncalls)
println("  ── calls per accepted step = ", round(calls_per_step; digits=2))
println("  wall time per step       = ", round(us_per_step;   digits=1), " μs")
println("  wall time per calc call  = ", round(us_per_call;   digits=1), " μs")
println("═══════════════════════════════════════════════════════════════")

println("\nBENCH_CALLBACK_COUNT_DONE")
