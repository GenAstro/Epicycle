# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Measurement noise: the standard deviation an estimator weights a measurement by and a simulator
# draws from.
# =============================================================================
# 2. Measurement noise
# =============================================================================

"""
    AbstractMeasurementNoise

Supertype of measurement noise models.

# Notes
A concrete subtype implements `draw(noise, rng)` and `variance(noise)`. Scalar models return
one residual sample and one variance. A vector-valued model may return a covariance matrix.

# Example
```jldoctest
using AstroSolve
MeasurementNoise(0.015) isa AstroSolve.AbstractMeasurementNoise

# output
true
```
"""
abstract type AbstractMeasurementNoise end

"""
    MeasurementNoise(sigma)

Zero-mean Gaussian noise model for a scalar measurement.

# Fields
- `sigma::Float64`: Standard deviation in the measurement's units.

# Notes
`sigma` must be non-negative. A value of zero produces deterministic, noise-free
measurements. For a range in kilometres, 15 m of noise is specified as `0.015`.

Throws a `DomainError` when `sigma` is negative.

# Example
```julia
using AstroSolve
MeasurementNoise(15.0e-3)
```
"""
struct MeasurementNoise <: AbstractMeasurementNoise
    sigma::Float64

    function MeasurementNoise(sigma::Real)
        σ = Float64(sigma)
        σ >= 0.0 || throw(DomainError(σ,
            "MeasurementNoise: sigma is a standard deviation and must be " *
            "non-negative; got $(σ)"))
        return new(σ)
    end
end

"""
    draw(noise::MeasurementNoise, rng::AbstractRNG) -> Float64

Draw one Gaussian measurement residual.

# Arguments
- `noise::MeasurementNoise`: Noise model in the measurement's units.
- `rng::AbstractRNG`: Random-number generator.

# Notes
Returns exactly `0.0` when `noise.sigma == 0.0`.

# Returns
A `Float64` residual in the measurement's units.

# Example
```jldoctest
using AstroSolve, Random
AstroSolve.draw(MeasurementNoise(0.0), MersenneTwister(1))

# output
0.0
```
"""
@inline function draw(noise::MeasurementNoise, rng::Random.AbstractRNG)
    return noise.sigma == 0.0 ? 0.0 : noise.sigma * randn(rng)
end

"""
    variance(noise::MeasurementNoise) -> Float64

Return the measurement variance used by an estimator to weight the measurement.

# Arguments
- `noise::MeasurementNoise`: Scalar Gaussian noise model.

# Returns
`noise.sigma^2`, in squared measurement units.

# Example
```jldoctest
using AstroSolve
AstroSolve.variance(MeasurementNoise(0.015))

# output
0.000225
```
"""
variance(noise::MeasurementNoise) = noise.sigma^2

"""
    SunAngleNoise(sigmas)

Gaussian noise whose standard deviation grows as the spacecraft nears the Sun in the sky, for the
graduated weighting deep-space navigation gives radio data near superior conjunction, when the
signal crosses the solar corona.

`sigmas` are `angle => sigma` pairs, the Sun-Earth-probe angle in degrees and the standard deviation
in the measurement's units there. At angles above the largest given the sigma is the largest
angle's, below the smallest it is the smallest angle's, and between two it is interpolated
geometrically, a constant factor per degree.

`variance(noise)` is the nominal variance, the largest angle's. An estimator weights each observation
with `variance(noise, angle)` at its own Sun-Earth-probe angle, and a simulation draws
with it.

Throws an `ArgumentError` when no pair is given, an angle is repeated or outside 0 to 180°, or a
sigma is not positive.

# Example
```julia
using AstroSolve
# Doppler weights of 0.5 mm/s from 10° out, rising to 12 mm/s inside 3°, in km/s for a TwoWayDoppler
# (KinetX's MESSENGER weights, 0.028 Hz and 0.67 Hz at X-band).
SunAngleNoise([10.0 => 5.0e-7, 3.0 => 1.2e-5])
```
"""
struct SunAngleNoise <: AbstractMeasurementNoise
    angles::Vector{Float64}          # degrees, ascending
    sigmas::Vector{Float64}

    function SunAngleNoise(pairs::AbstractVector{<:Pair})
        isempty(pairs) && throw(ArgumentError("SunAngleNoise: give at least one angle => sigma pair"))
        sorted = sort(collect(pairs); by = first)
        angles = Float64[first(p) for p in sorted]; sigmas = Float64[last(p) for p in sorted]
        allunique(angles) || throw(ArgumentError("SunAngleNoise: each angle is given once; got $angles"))
        all(a -> 0 <= a <= 180, angles) || throw(ArgumentError("SunAngleNoise: angles are degrees from 0 to 180; got $angles"))
        all(>(0), sigmas) || throw(ArgumentError("SunAngleNoise: sigmas are standard deviations and must be positive; got $sigmas"))
        return new(angles, sigmas)
    end
end

"""
    sigma(noise::SunAngleNoise, angle) -> Float64

The standard deviation at a Sun-Earth-probe angle in degrees.
"""
function sigma(noise::SunAngleNoise, angle::Real)
    isfinite(angle) || throw(ArgumentError("SunAngleNoise: the Sun-Earth-probe angle must be finite; got $angle"))
    a, s = noise.angles, noise.sigmas
    angle >= a[end] && return s[end]
    angle <= a[1] && return s[1]
    k = searchsortedlast(a, angle)
    w = (angle - a[k]) / (a[k + 1] - a[k])
    return s[k]^(1 - w) * s[k + 1]^w
end

variance(noise::SunAngleNoise) = noise.sigmas[end]^2
variance(noise::SunAngleNoise, angle::Real) = sigma(noise, angle)^2
variance(noise::AbstractMeasurementNoise, angle::Real) = variance(noise)
draw(noise::SunAngleNoise, rng::Random.AbstractRNG) = noise.sigmas[end] * randn(rng)
draw(noise::SunAngleNoise, rng::Random.AbstractRNG, angle::Real) = sigma(noise, angle) * randn(rng)
draw(noise::AbstractMeasurementNoise, rng::Random.AbstractRNG, angle::Real) = draw(noise, rng)
