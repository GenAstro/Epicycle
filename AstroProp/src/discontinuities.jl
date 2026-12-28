# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0
#
# Ending a step where a force's acceleration has a kink.
#
# The dual-cone shadow's lighting factor is continuous, but its derivative jumps where the
# occulting body's disk first touches the Sun's (the penumbra's outer edge) and where one disk first
# lies inside the other (the umbra, or an annular eclipse). The penumbra is a few seconds wide in
# LEO. A step whose stages straddle a kink commits an error its error estimate does not see: in a
# one-day LEO full-force case Vern9 was 4 to 40 cm from its converged answer at tolerances from
# 1e-9 to 1e-12, and 0.1 to 4 mm with the shadow taken out (the full-force benchmark).
#
# Locating the kink after the fact does not help. A continuous callback finds the root on the
# interpolant of a step that already straddles it, and that interpolant carries the same error.
# The step has to end at the kink instead. So after each accepted step a predictor looks across the
# step the integrator proposes next, and 5 % beyond, for a zero of each kink function and adds its
# time as a tstop: that step ends at the kink and the next starts there, and no step straddles it.
# The look-ahead covers the whole proposed step however long it is; a kink missed by a shorter
# look-ahead would be straddled by the step. One within _KINK_MIN_GAP of a stop already pending is
# that stop, so each gets one.
#
# The predictor integrates two-body motion plus the rest of the acceleration, taken as the constant
# the last step measured, with RK4 at sub-steps of at most _KINK_MAX_SUBSTEP (at least
# _KINK_SAMPLES of them, at most _KINK_MAX_SAMPLES), and the Sun moving linearly across the
# look-ahead. Over a LEO step that places a shadow edge to within milliseconds. A kink nearer than
# _KINK_MIN_GAP is taken as reached: a step landing a hair short of one would otherwise get a stop
# a fraction of a millisecond on, and the step size would take several steps to grow back, while
# straddling a kink by 0.05 s in a step of a minute costs about (0.05/60)² of the error it causes.
#
# A stop cuts the step it ends short, and the step-size controller would grow back from the short
# step over several steps. The dynamics on the far side of the kink are as smooth as on the near
# side, so the step after a kink is given the size the controller had proposed before the cut. The acceleration is continuous at
# a kink, so a state transition matrix needs no saltation.

"""
    force_breakpoints(force) -> Vector{Time}

The epochs at which a force changes in a way an integration step must not straddle: the
boundaries of a piecewise-constant empirical acceleration, for instance. A step ends at each of
them. A force with none, which is every force unless it says otherwise, returns an empty vector.
"""
force_breakpoints(::OrbitODE) = Time[]

# A step ends at each breakpoint, but ending there is not enough. A high-order step evaluates the
# forces at its end point too, and on the breakpoint itself a piecewise force cannot tell from the
# epoch which side it is on: an empirical constant looked up at its boundary gives the next
# interval's, so the step that ends there takes part of the next interval's acceleration. The
# state transition and parameter columns carry that error even when the constant is zero. So the
# integration keeps, in the force context, an epoch inside the stretch it is in, moved on by a
# callback after the step that lands on each breakpoint, and a force that declares breakpoints is
# evaluated on the side of that stretch when the epoch is on one of them.
const _PIECE_EDGE  = 1e-4    # s: an epoch this close to a breakpoint is on it
const _PIECE_NUDGE = 1e-3    # s: and is evaluated this far inside the stretch

_seconds_after(t0::Time, t::Time) = ((t.tt.jd1 - t0.tt.jd1) + (t.tt.jd2 - t0.tt.jd2)) * 86400.0

# The same difference on the two epochs' own Julian dates, with no scale conversion. It is within
# the offset between their scales of the exact one, and no two scales differ by 100 s.
_raw_seconds_after(t0::Time, t::Time) = ((t.jd1 - t0.jd1) + (t.jd2 - t0.jd2)) * 86400.0
const _SCALES_APART = 100.0  # s

# The epoch `force` is evaluated at: `t`, unless `t` is on one of its breakpoints during a solve
# that tracks the stretch, then just inside the stretch. This runs at every evaluation of the
# forces, for every breakpoint, so a breakpoint plainly far from `t` is passed over before the
# exact difference, whose scale conversions are the expensive part, is taken.
function _piece_time(force, t, params)
    params isa NamedTuple && haskey(params, :context) || return t
    ctx = params.context
    (ctx isa ForceContext && ctx.piece !== nothing && t isa Time) || return t
    for b in force_breakpoints(force)
        abs(_raw_seconds_after(b, t)) < _SCALES_APART || continue
        d = _seconds_after(b, t)
        abs(d) < _PIECE_EDGE || continue
        return b + sign(_seconds_after(b, ctx.piece)) * _PIECE_NUDGE / 86400.0
    end
    return t
end

# The callback that keeps `ctx.piece` in the stretch being integrated, from τ_from to τ_to
# (seconds from `start_epoch`), or `nothing` when no breakpoint falls inside; it sets the first
# stretch now.
function _piece_callback(forces, ctx::ForceContext, start_epoch::Time, τ_from, τ_to)
    stops = _breakpoints_between(forces, start_epoch, τ_from, τ_to)
    if isempty(stops)
        ctx.piece = nothing
        return nothing
    end
    τ_to < τ_from && reverse!(stops)
    edges = [τ_from; stops; τ_to]
    middle(k) = start_epoch + ((edges[k] + edges[k + 1]) / 2) / 86400.0
    ctx.piece = middle(1)
    on_stop(t) = findfirst(s -> abs(s - t) <= 1e-9 * max(1.0, abs(s)), stops)
    function advance!(integrator)
        k = on_stop(integrator.t)
        ctx.piece = middle(k + 1)
        u_modified!(integrator, false)
        return nothing
    end
    return DiscreteCallback((u, t, integrator) -> on_stop(t) !== nothing, advance!; save_positions = (false, false))
end

# The breakpoints of every force of every force model, as seconds from `t0`, strictly between
# τ_from and τ_to, for the ODE solver's `tstops`.
function _breakpoints_between(forces, t0::Time, τ_from, τ_to)
    lo, hi = minmax(τ_from, τ_to)
    stops = Float64[]
    for fm in (forces isa ForceModel ? (forces,) : forces), f in fm.forces, t in force_breakpoints(f)
        τ = ((t.tt.jd1 - t0.tt.jd1) + (t.tt.jd2 - t0.tt.jd2)) * 86400.0
        lo < τ < hi && push!(stops, τ)
    end
    return sort!(unique!(stops))
end

# How many kink functions a force has, and their values at position `r` with the Sun at `r_sun`
# (both from the central body, km) written into `out` after index `i`; returns the last index
# written. Forces without kinks have none.
_n_kinks(::OrbitODE) = 0
_kink_values!(out, i, ::OrbitODE, r, r_sun) = i

# Each shadow model's kink functions of the Sun's apparent radius a, the occulting body's b, and
# their apparent separation c. DualCone: the penumbra's outer edge, c = a + b, and its inner edge,
# c = |b − a|, the umbra when b > a and an annular eclipse when a > b. SmoothedConical is smooth.
_shadow_kinks(::AbstractShadowModel) = ()
_shadow_kinks(::DualCone) = ((a, b, c) -> c - (a + b), (a, b, c) -> c - abs(b - a))

# About the Sun there is no shadow, so no edges to stop at.
_n_kinks(f::SolarRadiationPressure) = _sun_centred(f) ? 0 : length(_shadow_kinks(f.shadow))

function _kink_values!(out, i, f::SolarRadiationPressure, r, r_sun)
    kinks = _shadow_kinks(f.shadow)
    (isempty(kinks) || _sun_centred(f)) && return i
    R_ss = r .- r_sun
    a = asin(min(f.R_sun / norm(R_ss), one(f.R_sun)))
    b = asin(min(f.R_occ / norm(r), one(f.R_occ)))
    c = _angle_between(R_ss, r)
    for g in kinks
        i += 1
        out[i] = g(a, b, c)
    end
    return i
end

const _KINK_SAMPLES = 16          # fewest predictor sub-steps over the look-ahead
const _KINK_MAX_SUBSTEP = 60.0    # s; longest predictor sub-step while under _KINK_MAX_SAMPLES
const _KINK_MAX_SAMPLES = 1024    # most predictor sub-steps over the look-ahead
const _KINK_MIN_GAP = 0.05        # s; a kink nearer than this is taken as reached

# The callback that ends a step at every kink of every force, for each spacecraft whose position
# and velocity are at the indices in `posvels`, or `nothing` when no force has a kink. `t` is
# seconds from `start_epoch`, as in the right-hand side.
function _kink_callback(forces::ForceModel, start_epoch, posvels)
    nk = sum(_n_kinks, forces.forces; init = 0)
    nk == 0 && return nothing
    center = forces.center
    center === nothing && return nothing
    μ = center.mu
    g0 = zeros(nk); g1 = zeros(nk)
    stops = Float64[]                 # the kink stops added and not yet reached
    resume_dt = Ref(0.0)              # the step proposed when the last of them was added

    # Values of every kink function at r with the Sun at r_sun.
    kinks!(out, r, r_sun) = foldl((i, f) -> _kink_values!(out, i, f, r, r_sun), forces.forces; init = 0)
    two_body(r) = -μ * r / norm(r)^3

    function predict!(integrator)
        t0 = integrator.t
        dir = sign(integrator.tdir)
        # On a kink stop: resume with the step proposed before the cut.
        i = findfirst(k -> abs(k - t0) ≤ 1e-9 * max(1.0, abs(t0)), stops)
        if i !== nothing
            deleteat!(stops, i)
            abs(resume_dt[]) > abs(get_proposed_dt(integrator)) && set_proposed_dt!(integrator, resume_dt[])
        end
        H = dir * max(1.05 * abs(get_proposed_dt(integrator)), 1e-3)
        tend = last(integrator.sol.prob.tspan)
        dir * (t0 + H - tend) > 0 && (H = tend - t0)
        abs(H) < 1e-6 && return
        e0 = start_epoch + t0 / 86400.0
        s0 = SVector{3}(force_position(nothing, center, sun, e0))
        s1 = SVector{3}(force_position(nothing, center, sun, start_epoch + (t0 + H) / 86400.0))
        u, uprev = integrator.u, integrator.uprev
        hprev = t0 - integrator.tprev
        n = clamp(ceil(Int, abs(H) / _KINK_MAX_SUBSTEP), _KINK_SAMPLES, _KINK_MAX_SAMPLES)
        h = H / n
        for p in posvels
            r = SVector{3}(u[p[1]], u[p[2]], u[p[3]])
            v = SVector{3}(u[p[4]], u[p[5]], u[p[6]])
            # The acceleration beyond two-body, held at what the last step measured.
            δa = zero(r)
            if abs(hprev) > 0
                rp = SVector{3}(uprev[p[1]], uprev[p[2]], uprev[p[3]])
                vp = SVector{3}(uprev[p[4]], uprev[p[5]], uprev[p[6]])
                δa = (v - vp) / hprev - (two_body(r) + two_body(rp)) / 2
            end
            acc(x) = two_body(x) + δa
            kinks!(g0, r, s0)
            τ0 = 0.0
            for k in 1:n
                # One RK4 step of the predictor.
                k1r = v;              k1v = acc(r)
                k2r = v + h/2 * k1v;  k2v = acc(r + h/2 * k1r)
                k3r = v + h/2 * k2v;  k3v = acc(r + h/2 * k2r)
                k4r = v + h * k3v;    k4v = acc(r + h * k3r)
                rn = r + h/6 * (k1r + 2k2r + 2k3r + k4r)
                vn = v + h/6 * (k1v + 2k2v + 2k3v + k4v)
                τ1 = k * h
                kinks!(g1, rn, s0 + (τ1 / H) * (s1 - s0))
                for j in 1:nk
                    if sign(g0[j]) != sign(g1[j]) && g1[j] != 0
                        # Linear interpolation of the root on this sub-step: the kink function is
                        # smooth, and a sub-step is short.
                        τ = τ0 + (τ1 - τ0) * g0[j] / (g0[j] - g1[j])
                        if abs(τ) > _KINK_MIN_GAP &&
                           all(k -> abs(k - (t0 + τ)) > _KINK_MIN_GAP, stops)
                            add_tstop!(integrator, t0 + τ)
                            push!(stops, t0 + τ)
                            resume_dt[] = get_proposed_dt(integrator)
                        end
                    end
                end
                r, v, τ0 = rn, vn, τ1
                g0 .= g1
            end
        end
        u_modified!(integrator, false)
        return nothing
    end
    return DiscreteCallback((u, t, integrator) -> true, predict!;
                            initialize = (c, u, t, integrator) -> predict!(integrator),
                            save_positions = (false, false))
end
_kink_callback(::OrbitODE, start_epoch, posvels) = nothing

# Callbacks combined, either of which may be `nothing`.
_with_callback(cb, ::Nothing) = cb
_with_callback(::Nothing, extra) = extra
_with_callback(::Nothing, ::Nothing) = nothing
_with_callback(cb, extra) = CallbackSet(cb, extra)
