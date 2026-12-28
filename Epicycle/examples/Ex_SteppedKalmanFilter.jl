# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

#' # Stepped Extended Kalman Filter Orbit Determination
#'
#' Estimate an orbit from six hours of two-way range and Doppler data, advancing an extended Kalman
#' filter one observation at a time. The stepped interface exposes the state, covariance, and
#' residual between updates.
#'
#' This is the same scenario as the extended Kalman filter example, which hands the whole arc to
#' `solve!` and reads the answer at the end. Stepping it is what a navigation filter running
#' alongside a spacecraft does, and what an example needs when something has to happen between one
#' observation and the next.

using Epicycle
using LinearAlgebra

#' ## Configuration
#'
#' Configure two ground stations, a truth spacecraft, and the orbit propagator.

# Configure the tracking stations
goldstone = GroundStation(name = "DSS-14",
                          body = earth,
                          latitude = 35.4267,
                          longitude = -116.89,
                          altitude = 1.0,
                          min_elevation = 5.0)

canberra = GroundStation(name = "DSS-43",
                         body = earth,
                         latitude = -35.4,
                         longitude = 148.98,
                         altitude = 0.7,
                         min_elevation = 5.0)

stations = (goldstone, canberra)

# Configure the orbit propagator
forces = ForceModel(PointMassGravity(earth, ()))
integ = IntegratorConfig(DP8();
                        dt = 60.0,
                        reltol = 1e-12,
                        abstol = 1e-12)
propagator() = OrbitPropagator(forces, integ)

# Set the truth state
epoch   = Time("2020-03-01T00:00:00.000", TT(), ISOT())
y_truth = [6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]
truth = Spacecraft(state = CartesianState(copy(y_truth)),
                   time = epoch,
                   name = "Sat")

#' ## Simulate the tracking data
#'
#' Simulate noisy two-way range and Doppler measurements from both stations.

# Set the measurement noise to 15 m for range and 2 cm/s for Doppler
range_data(sc) = [TwoWayRange(SignalPath(gs, sc, gs);
                              noise = MeasurementNoise(15.0e-3)) for gs in stations]

doppler_data(sc) = [TwoWayDoppler(SignalPath(gs, sc, gs);
                                  noise = MeasurementNoise(2.0e-5)) for gs in stations]

tracking(sc) = AbstractMeasurement[range_data(sc); doppler_data(sc)]

# Simulate a measurement every 30 seconds for six hours
stop = Time("2020-03-01T06:00:00.000", TT(), ISOT())
observations = simulate(tracking(truth), propagator(); span = (epoch, stop), dt = 30.0, seed = 42)

#' ## Build the estimation problem
#'
#' Perturb the truth state and assign its a priori covariance and process noise.

# Form the a priori estimate with position and velocity errors
guess = y_truth .+ [1.0, -1.0, 0.5, 1e-3, -1e-3, 5e-4]
sat   = Spacecraft(state = CartesianState(copy(guess)),
                   time = epoch,
                   name = "Sat")

# Vary the spacecraft state with its covariance and process noise
y0 = Vary(state, sat;
          guess = guess,
          sigma = [10.0, 10.0, 10.0, 0.1, 0.1, 0.1],
          process_noise = DiagonalSNC([0.0, 0.0, 0.0, 1e-12, 1e-12, 1e-12]))

# Build the estimation problem
problem = ODProblem(spacecraft = sat,
                    propagator = propagator(),
                    measurements = tracking(sat),
                    solve_for = [y0])

#' ## Open the filter
#'
#' `FilterState` is the filter `solve!` runs with `EKF`, opened for stepping. It starts
#' at the spacecraft epoch from the a priori state and the covariance on the `Vary`, because that is
#' the epoch the prior belongs to. Starting at the first observation would hand the filter a state
#' that is already out of date, and the covariance converges anyway, so the residuals are what
#' show it and the sigma is not.

# Open the filter at the spacecraft epoch
kf = FilterState(problem)

#' ## Step through the observations
#'
#' Each step propagates to the observation's time, then updates on it. The estimate, its covariance and
#' the residual that just arrived are all readable inside the loop. The observations go in time order,
#' which a tracking file does not promise, so sort them first.

# Process each observation and keep its postfit residual and the position sigma after it
observations = sort(observations; by = r -> r.epoch - epoch)
n_obs = length(observations)
postfit = Vector{Float64}(undef, n_obs)
sigma_position = Vector{Float64}(undef, n_obs)

for k in 1:n_obs
    info = step!(kf, observations[k])

    postfit[k] = info.postfit
    sigma_position[k] = kf.sigma[1]
end

#' ## Report the residuals
#'

# Separate the range and Doppler residuals
is_range = [r isa TwoWayRangeObservation for r in observations]
range_post = postfit[is_range]
doppler_post = postfit[.!is_range]

# Compute the RMS over the last third of the arc, past the filter transient
settled(v) = (tail = v[(2 * length(v) ÷ 3 + 1):end]; sqrt(sum(abs2, tail) / length(tail)))

# Report the residuals against the noise each measurement was simulated with
println("observations        : ", length(observations))
println("postfit RMS, range  : ", round(settled(range_post) * 1e3, digits = 2),
        " m    (noise 15 m)")
println("postfit RMS, Doppler: ", round(settled(doppler_post) * 1e6, digits = 2),
        " mm/s (noise 20 mm/s)")
println("final sigma, position: ", round(sigma_position[end] * 1e3, digits = 2), " m")

#' ## Plot the Residuals
#'
#' The loop above recorded a postfit residual and a position sigma at each observation, so both
#' plot against the same times.

# Split the residuals and their times by measurement type
hours   = [r.epoch - epoch for r in observations] .* 24    # a time difference is in days
t_rng   = hours[is_range]
t_dop   = hours[.!is_range]

# Plot the range residuals in metres
xyplot("Stepped Filter Range Residuals", t_rng, range_post .* 1e3;
       mode = "markers", name = "postfit")
panel!("Stepped Filter Range Residuals";
       xaxis_title = "hours from epoch", yaxis_title = "range residual (m)",
       yaxis_range = [-90.0, 90.0])     # six sigma of the 15 m simulated noise

# Plot the Doppler residuals in millimetres per second
xyplot("Stepped Filter Doppler Residuals", t_dop, doppler_post .* 1e6;
       mode = "markers", name = "postfit")
panel!("Stepped Filter Doppler Residuals";
       xaxis_title = "hours from epoch", yaxis_title = "Doppler residual (mm/s)",
       yaxis_range = [-120.0, 120.0])   # six sigma of the 20 mm/s simulated noise

# Plot the formal position sigma as the filter converges
xyplot("Stepped Filter Position Sigma", hours, sigma_position .* 1e3)
panel!("Stepped Filter Position Sigma";
       xaxis_title = "hours from epoch", yaxis_title = "position sigma (m)",
       yaxis_type = "log")
