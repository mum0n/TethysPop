# empirical.R
# Direct estimators: Chapman-Robson survival, log-linear catch curves,
# Leslie and DeLury depletion, and age-length keys.

#' Chapman-Robson minimum-variance unbiased survival estimator.
#'
#' @param ages Observed ages.
#' @param catches Catch counts.
#' @param recruitment_age Age of full recruitment; defaults to the modal age.
#' @return List with `s`, `z`, `var_s`, `se_s`, `se_z`, `mean_t`, and `n`.
#' @export
chapman_robson = function(ages, catches, recruitment_age = NULL) {
  if (length(ages) != length(catches)) {
    stop("ages and catches must have equal lengths")
  }
  a0 = if (is.null(recruitment_age)) ages[which.max(catches)] else recruitment_age
  keep = ages >= a0 & catches > 0
  if (sum(keep) < 2L) {
    stop(sprintf("At least two age classes with positive catch are required at or above recruitment age %g", a0))
  }
  recoded = as.numeric(ages[keep] - a0)
  sub_catches = as.numeric(catches[keep])
  n = sum(sub_catches)
  t_sum = sum(recoded * sub_catches)
  mean_t = t_sum / n
  s = t_sum / (n + t_sum - 1)
  var_term = (t_sum - 1) / (n + t_sum - 2)
  var_s = max(0, s * (s - var_term))
  se_s = sqrt(var_s)
  z = -log(s)
  list(s = s, z = z, var_s = var_s, se_s = se_s, se_z = se_s / s,
       mean_t = mean_t, n = n)
}

#' Log-linear catch-curve regression.
#'
#' @param ages Observed ages.
#' @param catches Catch counts.
#' @param recruitment_age Age of full recruitment; defaults to the modal age.
#' @param max_age Optional upper age truncation.
#' @param weighted Weight residuals by observed catch.
#' @return List with `z`, `intercept`, `se_z`, `r2`, `ages_fitted`, and
#'   `log_catches`.
#' @export
catch_curve_linear = function(ages, catches, recruitment_age = NULL,
                              max_age = NULL, weighted = FALSE) {
  if (length(ages) != length(catches)) {
    stop("ages and catches must have equal lengths")
  }
  a0 = if (is.null(recruitment_age)) ages[which.max(catches)] else recruitment_age
  keep = ages >= a0 & catches > 0
  if (!is.null(max_age)) {
    keep = keep & ages <= max_age
  }
  if (sum(keep) < 3L) {
    stop("At least 3 observations are required for catch-curve regression")
  }
  x = as.numeric(ages[keep])
  y = log(as.numeric(catches[keep]))
  w = if (weighted) as.numeric(catches[keep]) else rep(1, length(x))
  x_bar = sum(w * x) / sum(w)
  y_bar = sum(w * y) / sum(w)
  ss_xx = sum(w * (x - x_bar)^2)
  ss_xy = sum(w * (x - x_bar) * (y - y_bar))
  ss_yy = sum(w * (y - y_bar)^2)
  slope = ss_xy / ss_xx
  intercept = y_bar - slope * x_bar
  residuals = y - (intercept + slope * x)
  rss = sum(w * residuals^2)
  df = length(x) - 2L
  s2 = rss / df
  se_slope = sqrt(s2 / ss_xx)
  r2 = 1 - rss / ss_yy
  list(z = -slope, intercept = intercept, se_z = se_slope, r2 = r2,
       ages_fitted = x, log_catches = y)
}

#' Leslie and Davis linear depletion estimator.
#'
#' @param catch_seq Sequential catch removals.
#' @param effort_seq Sequential effort.
#' @param midpoint_adjustment Include half of the current catch in cumulative catch.
#' @return List with `n0`, `q`, `se_n0`, `se_q`, `r2`, `cum_catch`, and `cpue`.
#' @export
leslie_depletion = function(catch_seq, effort_seq, midpoint_adjustment = TRUE) {
  n = length(catch_seq)
  if (length(effort_seq) != n) {
    stop("catch_seq and effort_seq must have identical lengths")
  }
  if (n < 3L) {
    stop("Leslie depletion requires at least 3 consecutive observations")
  }
  c_vec = as.numeric(catch_seq)
  f_vec = as.numeric(effort_seq)
  if (any(f_vec <= 0)) {
    stop("All effort values must be strictly positive")
  }
  cpue = c_vec / f_vec
  k = numeric(n)
  cum = 0
  for (t in seq_len(n)) {
    k[t] = if (midpoint_adjustment) cum + 0.5 * c_vec[t] else cum
    cum = cum + c_vec[t]
  }
  x = k
  y = cpue
  x_bar = mean(x)
  y_bar = mean(y)
  ss_xx = sum((x - x_bar)^2)
  ss_xy = sum((x - x_bar) * (y - y_bar))
  ss_yy = sum((y - y_bar)^2)
  slope = ss_xy / ss_xx
  intercept = y_bar - slope * x_bar
  if (slope >= 0) {
    warning(sprintf("Leslie depletion slope is positive (%g); CPUE increased with removals", slope))
  }
  q = -slope
  n0 = intercept / q
  residuals = y - (intercept + slope * x)
  rss = sum(residuals^2)
  df = n - 2L
  s2 = rss / df
  var_slope = s2 / ss_xx
  var_intercept = s2 * (1 / n + x_bar^2 / ss_xx)
  cov_int_slope = -s2 * x_bar / ss_xx
  se_q = sqrt(var_slope)
  beta = -slope
  alpha = intercept
  var_n0 = (1 / beta^2) * var_intercept + (alpha^2 / beta^4) * var_slope -
    2 * (alpha / beta^3) * (-cov_int_slope)
  list(n0 = n0, q = q, se_n0 = if (var_n0 > 0) sqrt(var_n0) else NaN,
       se_q = se_q, r2 = 1 - rss / ss_yy, cum_catch = x, cpue = y)
}

#' DeLury log-linear depletion estimator.
#'
#' @inheritParams leslie_depletion
#' @return List with `n0`, `q`, `se_n0`, `se_q`, `r2`, `cum_effort`, and
#'   `log_cpue`.
#' @export
delury_depletion = function(catch_seq, effort_seq, midpoint_adjustment = TRUE) {
  n = length(catch_seq)
  if (length(effort_seq) != n) {
    stop("catch_seq and effort_seq must have identical lengths")
  }
  if (n < 3L) {
    stop("DeLury depletion requires at least 3 consecutive observations")
  }
  c_vec = as.numeric(catch_seq)
  f_vec = as.numeric(effort_seq)
  if (any(f_vec <= 0)) {
    stop("All effort values must be strictly positive")
  }
  if (any(c_vec <= 0)) {
    stop("All catch values must be strictly positive for log(CPUE)")
  }
  y = log(c_vec / f_vec)
  x = numeric(n)
  cum_e = 0
  for (t in seq_len(n)) {
    x[t] = if (midpoint_adjustment) cum_e + 0.5 * f_vec[t] else cum_e
    cum_e = cum_e + f_vec[t]
  }
  x_bar = mean(x)
  y_bar = mean(y)
  ss_xx = sum((x - x_bar)^2)
  ss_xy = sum((x - x_bar) * (y - y_bar))
  ss_yy = sum((y - y_bar)^2)
  slope = ss_xy / ss_xx
  intercept = y_bar - slope * x_bar
  if (slope >= 0) {
    warning(sprintf("DeLury depletion slope is positive (%g); log(CPUE) increased with effort", slope))
  }
  q = -slope
  n0 = exp(intercept) / q
  residuals = y - (intercept + slope * x)
  rss = sum(residuals^2)
  df = n - 2L
  s2 = rss / df
  var_slope = s2 / ss_xx
  var_intercept = s2 * (1 / n + x_bar^2 / ss_xx)
  cov_int_slope = -s2 * x_bar / ss_xx
  se_q = sqrt(var_slope)
  beta = -slope
  alpha = intercept
  g_alpha = exp(alpha) / beta
  g_beta = -exp(alpha) / beta^2
  var_n0 = g_alpha^2 * var_intercept + g_beta^2 * var_slope +
    2 * g_alpha * g_beta * (-cov_int_slope)
  list(n0 = n0, q = q, se_n0 = if (var_n0 > 0) sqrt(var_n0) else NaN,
       se_q = se_q, r2 = 1 - rss / ss_yy, cum_effort = x, log_cpue = y)
}

#' Build a conditional age-length key matrix.
#'
#' @param aged_counts Matrix of aged subsample counts (lengths x ages).
#' @return Row-stochastic matrix P(age | length); zero rows remain zero.
#' @export
compute_alk_matrix = function(aged_counts) {
  aged_counts = as.matrix(aged_counts)
  row_tot = rowSums(aged_counts)
  alk = matrix(0, nrow(aged_counts), ncol(aged_counts))
  ok = row_tot > 0
  alk[ok, ] = aged_counts[ok, , drop = FALSE] / row_tot[ok]
  alk
}

#' Expand length frequencies into age composition.
#'
#' @param alk_matrix Conditional age-length matrix or raw aged counts.
#' @param length_freq Length-frequency counts.
#' @return List with `age_proportions`, `age_numbers`, and
#'   `transition_matrix`.
#' @export
apply_age_length_key = function(alk_matrix, length_freq) {
  alk_matrix = as.matrix(alk_matrix)
  if (length(length_freq) != nrow(alk_matrix)) {
    stop("length_freq length must match alk_matrix row count")
  }
  alk = compute_alk_matrix(alk_matrix)
  c_a = as.numeric(crossprod(as.numeric(length_freq), alk))
  tot = sum(c_a)
  p_a = if (tot > 0) c_a / tot else rep(0, ncol(alk))
  list(age_proportions = p_a, age_numbers = c_a, transition_matrix = alk)
}

#' Bayesian catch curve through NIMBLE.
#'
#' @param ages,catches Observed ages and counts.
#' @param method Inference engine, `"map"` or `"mcmc"`.
#' @param ... Arguments forwarded to `estimate`.
#' @return Inference result.
#' @export
bayesian_catch_curve = function(ages, catches, method = "map", ...) {
  spec = nimble_catch_curve(ages, catches)
  model = build_nimble_model(spec$code, spec$data, spec$constants, spec$inits)
  estimate(model, unlist(spec$inits), method = method, ...)
}

#' Bayesian Leslie depletion through NIMBLE.
#'
#' @param catch_seq,effort_seq Sequential catch and effort.
#' @param midpoint_adjustment Midpoint cumulative-catch adjustment.
#' @param method Inference engine, `"map"` or `"mcmc"`.
#' @param ... Arguments forwarded to `estimate`.
#' @return Inference result.
#' @export
bayesian_leslie_depletion = function(catch_seq, effort_seq,
                                     midpoint_adjustment = TRUE,
                                     method = "map", ...) {
  n = length(catch_seq)
  if (length(effort_seq) != n) {
    stop("catch_seq and effort_seq must have identical lengths")
  }
  cpue = as.numeric(catch_seq) / as.numeric(effort_seq)
  k = numeric(n)
  cum = 0
  for (t in seq_len(n)) {
    k[t] = if (midpoint_adjustment) cum + 0.5 * catch_seq[t] else cum
    cum = cum + catch_seq[t]
  }
  spec = nimble_leslie_depletion(cpue, k)
  model = build_nimble_model(spec$code, spec$data, spec$constants, spec$inits)
  estimate(model, unlist(spec$inits), method = method, ...)
}
