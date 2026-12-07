# delay_difference.R
# Deriso-Schnute delay-difference dynamics driven by external recruitment.

#' Construct delay-difference parameters.
#'
#' @param s Annual natural survival fraction exp(-M).
#' @param alpha Ford-Brody growth intercept.
#' @param rho Ford-Brody growth slope.
#' @param wk Mean mass at recruitment.
#' @return Named list with class `"DelayDifferenceConfig"`.
#' @export
DelayDifferenceConfig = function(s, alpha, rho, wk) {
  if (!(s >= 0 && s <= 1)) {
    stop("s must lie in [0, 1]")
  }
  structure(list(s = as.numeric(s), alpha = as.numeric(alpha),
                 rho = as.numeric(rho), wk = as.numeric(wk)),
            class = "DelayDifferenceConfig")
}

#' One delay-difference step.
#'
#' @param bt Current fishable biomass.
#' @param nt Current fishable numbers.
#' @param yt Catch in mass.
#' @param rt Incoming recruitment in numbers.
#' @param cfg A `DelayDifferenceConfig` object.
#' @return Numeric vector `c(next_biomass, next_numbers)`.
#' @export
delay_difference_step = function(bt, nt, yt, rt, cfg) {
  b_esc = max(0, bt - yt)
  mean_w = if (nt > 0) bt / nt else cfg$wk
  ct = if (mean_w > 0) yt / mean_w else 0
  n_esc = max(0, nt - ct)
  next_n = cfg$s * n_esc + rt
  next_b = cfg$s * cfg$alpha * n_esc + cfg$s * cfg$rho * b_esc + cfg$wk * rt
  c(max(0, next_b), max(0, next_n))
}

#' Simulate delay-difference dynamics.
#'
#' @param years Integer year vector.
#' @param catches_biomass Annual catch in mass.
#' @param recruits Annual recruitment in numbers.
#' @param cfg A `DelayDifferenceConfig` object.
#' @param b0 Initial fishable biomass.
#' @param n0 Initial fishable numbers; defaults to `b0 / cfg$wk`.
#' @return List with `years`, `biomass`, `numbers`, `recruits`,
#'   `recruits_biomass`, and `catches_biomass`.
#' @export
simulate_delay_difference = function(years, catches_biomass, recruits, cfg,
                                     b0, n0 = b0 / cfg$wk) {
  ny = length(years)
  if (length(catches_biomass) != ny || length(recruits) != ny) {
    stop("catches_biomass, recruits, and years must have equal length")
  }
  b = numeric(ny)
  n = numeric(ny)
  rec_b = numeric(ny)
  b[1] = b0
  n[1] = n0
  rec_b[1] = recruits[1] * cfg$wk
  for (t in seq_len(ny - 1L)) {
    step = delay_difference_step(b[t], n[t], catches_biomass[t], recruits[t + 1L], cfg)
    b[t + 1L] = step[1]
    n[t + 1L] = step[2]
    rec_b[t + 1L] = recruits[t + 1L] * cfg$wk
  }
  list(years = as.integer(years), biomass = b, numbers = n,
       recruits = as.numeric(recruits), recruits_biomass = rec_b,
       catches_biomass = as.numeric(catches_biomass))
}
