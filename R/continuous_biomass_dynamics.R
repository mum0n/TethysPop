# continuous_biomass_dynamics.R
# Continuous-time logistic biomass dynamics with semi-implicit Euler
# integration and equilibrium reference points.

#' Integrate continuous logistic biomass dynamics.
#'
#' Uses the semi-implicit Euler step
#' \deqn{B_{t+1} = \max(0, (B_t + \Delta t r B_t - C_t) / (1 + \Delta t r B_t / K)).}
#'
#' @param r Intrinsic growth rate.
#' @param k Carrying capacity.
#' @param b0 Initial biomass.
#' @param catches Interval removal mass per step.
#' @param dt Step duration.
#' @param survey_q Survey catchability.
#' @return List with `times`, `biomass`, `surplus`, and `removals`.
#' @export
integrate_continuous_biomass = function(r, k, b0, catches, dt = 1, survey_q = 1) {
  if (!is.finite(r) || r <= 0) {
    stop("Model growth rate r must be positive")
  }
  if (r >= 10) {
    stop("Model growth rate r is abnormally high (>= 10)")
  }
  if (!is.finite(k) || k <= 0) {
    stop("Carrying capacity k must be positive")
  }
  if (b0 > 2 * k) {
    stop("Initial biomass b0 exceeds twice carrying capacity k")
  }
  if (!is.finite(dt) || dt <= 0) {
    stop("Step size dt must be positive")
  }
  catches = as.numeric(catches)
  n = length(catches)
  times = seq(0, by = dt, length.out = n + 1L)
  biomass = numeric(n + 1L)
  surplus = numeric(n + 1L)
  removals = numeric(n + 1L)

  biomass[1] = b0
  surplus[1] = r * b0 * (1 - b0 / k)
  removals[1] = 0
  b = b0
  for (i in seq_len(n)) {
    c = catches[i]
    if (!is.finite(c) || c < 0) {
      stop(sprintf("Catch at index %d must be non-negative and finite", i))
    }
    b_next = (b + dt * r * b - c) / (1 + dt * r * b / k)
    b = max(0, b_next)
    biomass[i + 1L] = b
    surplus[i + 1L] = r * b * (1 - b / k)
    removals[i + 1L] = c
  }
  list(times = times, biomass = biomass, surplus = surplus, removals = removals)
}

#' Stationary reference points for continuous logistic dynamics.
#'
#' @param r Intrinsic growth rate.
#' @param k Carrying capacity.
#' @return Named list with `bmsy`, `msy`, `fmsy`, and `umsy`.
#' @export
continuous_msy_reference_points = function(r, k) {
  if (!is.finite(r) || r <= 0) {
    stop("Model growth rate r must be positive")
  }
  if (!is.finite(k) || k <= 0) {
    stop("Carrying capacity k must be positive")
  }
  fmsy = r / 2
  list(bmsy = k / 2, msy = r * k / 4, fmsy = fmsy, umsy = 1 - exp(-fmsy))
}

#' Stochastic ensemble of continuous logistic trajectories.
#'
#' Draws bias-corrected lognormal perturbations of the growth rate and
#' lognormal survey observations.
#'
#' @param r,k,b0,catches,dt Parameters passed to `integrate_continuous_biomass`.
#' @param n_sims Number of realizations.
#' @param process_cv Log-scale standard deviation of growth perturbations.
#' @param obs_cv Log-scale observation error.
#' @param survey_q Survey catchability.
#' @param seed Optional random seed.
#' @return List with `trajectories` and `observations`, each a matrix of
#'   `n_sims` rows.
#' @export
simulate_continuous_biomass = function(r, k, b0, catches, dt = 1, n_sims = 200,
                                       process_cv = 0.15, obs_cv = 0.20,
                                       survey_q = 1, seed = NULL) {
  if (n_sims < 1L) {
    stop("n_sims must be at least 1")
  }
  if (process_cv < 0 || obs_cv < 0) {
    stop("process_cv and obs_cv must be non-negative")
  }
  if (!is.null(seed)) {
    set.seed(seed)
  }
  n_time = length(catches) + 1L
  trajectories = matrix(NA_real_, nrow = n_sims, ncol = n_time)
  observations = matrix(NA_real_, nrow = n_sims, ncol = n_time)
  for (s in seq_len(n_sims)) {
    r_i = r * exp(process_cv * stats::rnorm(1) - 0.5 * process_cv^2)
    out = integrate_continuous_biomass(r_i, k, b0, catches, dt, survey_q)
    trajectories[s, ] = out$biomass
    mu = pmax(1e-6, survey_q * out$biomass)
    observations[s, ] = exp(log(mu) + obs_cv * stats::rnorm(n_time))
  }
  list(trajectories = trajectories, observations = observations)
}

#' Bayesian continuous logistic model through NIMBLE.
#'
#' @param removals Interval removal mass.
#' @param survey_obs Observed survey index.
#' @param dt Step duration.
#' @param q Survey catchability.
#' @param method Inference engine, `"map"` or `"mcmc"`.
#' @param ... Arguments forwarded to `estimate`.
#' @return Inference result from `estimate`.
#' @export
bayesian_continuous_logistic_model = function(removals, survey_obs, dt = 1,
                                              q = 1, method = "map", ...) {
  spec = nimble_logistic_continuous(survey_obs, removals, dt = dt, q = q)
  model = build_nimble_model(spec$code, spec$data, spec$constants, spec$inits)
  estimate(model, unlist(spec$inits), method = method, ...)
}
