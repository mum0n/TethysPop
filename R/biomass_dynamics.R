# biomass_dynamics.R
# Discrete Schaefer surplus production: forward simulation, reference
# points, and Bayesian state-space inference through NIMBLE.

#' One discrete Schaefer surplus-production step.
#'
#' @param b Current pre-fishery biomass.
#' @param r Intrinsic growth rate.
#' @param k Carrying capacity.
#' @param c Annual removal.
#' @return Next pre-fishery biomass, bounded below at zero.
#' @export
logistic_step = function(b, r, k, c) {
  if (!is.finite(k) || k <= 0) {
    stop("logistic_step: carrying capacity k must be strictly positive")
  }
  next_b = b + r * b * (1 - b / k) - c
  max(0, next_b)
}

#' One step on the depletion scale m = B / K.
#'
#' @param m Current depletion.
#' @param r Intrinsic growth rate.
#' @param k Carrying capacity.
#' @param c Annual removal.
#' @return Next depletion.
#' @export
logistic_step_frac = function(m, r, k, c) {
  if (!is.finite(k) || k <= 0) {
    stop("logistic_step_frac: carrying capacity k must be strictly positive")
  }
  max(0, m + r * m * (1 - m) - c / k)
}

#' Simulate discrete logistic surplus production.
#'
#' @param years Integer year vector.
#' @param removals Annual removals matching `years`.
#' @param r Intrinsic growth rate.
#' @param k Carrying capacity.
#' @param b0 Initial pre-fishery biomass.
#' @param q Survey catchability.
#' @param survey_transition Year index at which survey timing switches from
#'   pre-fishery to post-fishery; zero means post-fishery throughout.
#' @return List with `years`, `biomass`, `biomass_post`, `removals`,
#'   `survey_pred`, `harvest_rate`, and `surplus_production`.
#' @export
simulate_logistic_discrete = function(years, removals, r, k, b0 = k, q = 1,
                                      survey_transition = 0L) {
  removals = as.numeric(removals)
  years = as.integer(years)
  if (length(removals) != length(years)) {
    stop("removals and years lengths must match")
  }
  if (!is.finite(r) || r <= 0) {
    stop("r must be strictly positive")
  }
  if (!is.finite(k) || k <= 0) {
    stop("k must be strictly positive")
  }
  nt = length(years)
  b = numeric(nt)
  b_post = numeric(nt)
  survey_pred = numeric(nt)
  harvest_rate = numeric(nt)
  production = numeric(nt)

  b[1] = b0
  for (i in seq_len(nt)) {
    rem = removals[i]
    b_post[i] = max(0, b[i] - rem)
    harvest_rate[i] = if (b[i] > 0) rem / b[i] else 0
    production[i] = r * b[i] * (1 - b[i] / k)
    survey_pred[i] = if (survey_transition == 0L) {
      q * b_post[i]
    } else if (i < survey_transition) {
      q * b[i]
    } else if (i == survey_transition) {
      avg_rem = if (i > 1L) 0.5 * (removals[i - 1L] + removals[i]) else removals[i]
      q * max(0, b[i] - avg_rem)
    } else {
      q * b_post[i]
    }
    if (i < nt) {
      b[i + 1L] = k * logistic_step_frac(b[i] / k, r, k, rem)
    }
  }
  list(
    years = years,
    biomass = b,
    biomass_post = b_post,
    removals = removals,
    survey_pred = survey_pred,
    harvest_rate = harvest_rate,
    surplus_production = production
  )
}

#' Schaefer equilibrium reference points.
#'
#' @param r Intrinsic growth rate.
#' @param k Carrying capacity.
#' @return Named list with `bmsy`, `msy`, `fmsy`, `umsy`, and `u_harvest`.
#' @export
logistic_msy_reference_points = function(r, k) {
  if (!is.finite(r) || r <= 0) {
    stop("r must be strictly positive")
  }
  if (!is.finite(k) || k <= 0) {
    stop("k must be strictly positive")
  }
  bmsy = 0.5 * k
  msy = 0.25 * r * k
  fmsy = 0.5 * r
  # umsy is the cohort exploitation fraction 1 - exp(-F_MSY); u_harvest is the
  # equilibrium catch-to-biomass fraction MSY / B_MSY of the discrete map.
  list(bmsy = bmsy, msy = msy, fmsy = fmsy,
       umsy = 1 - exp(-fmsy), u_harvest = msy / bmsy)
}

#' Bayesian state-space discrete logistic model through NIMBLE.
#'
#' @param removals Annual removals.
#' @param survey_obs Observed survey index.
#' @param method Inference engine, `"map"` or `"mcmc"`.
#' @param ... Arguments forwarded to `estimate`.
#' @return Inference result from `estimate`.
#' @export
bayesian_logistic_discrete = function(removals, survey_obs, method = "map", ...) {
  spec = nimble_logistic_discrete(survey_obs, removals)
  model = build_nimble_model(spec$code, spec$data, spec$constants, spec$inits)
  estimate(model, unlist(spec$inits), method = method, ...)
}
