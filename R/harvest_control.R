# harvest_control.R
# Hockey-stick harvest control rules, TAC stabilization, and closed-loop
# management strategy evaluation.

#' Construct a hockey-stick harvest control rule.
#'
#' @param blim Limit biomass reference point.
#' @param bpa Precautionary trigger biomass.
#' @param flow Minimum fishing mortality.
#' @param ftarget Target fishing mortality.
#' @return Named list with class `"HockeyStickHCR"`.
#' @export
HockeyStickHCR = function(blim, bpa, flow, ftarget) {
  if (!(blim < bpa)) {
    stop("blim must be strictly less than bpa")
  }
  if (flow < 0) {
    stop("flow must be non-negative")
  }
  if (ftarget < flow) {
    stop("ftarget must be greater than or equal to flow")
  }
  structure(list(blim = as.numeric(blim), bpa = as.numeric(bpa),
                 flow = as.numeric(flow), ftarget = as.numeric(ftarget)),
            class = "HockeyStickHCR")
}

#' Evaluate a hockey-stick HCR.
#'
#' @param hcr A `HockeyStickHCR` object.
#' @param ssb Current spawning biomass or proxy.
#' @return Prescribed fishing mortality.
#' @export
eval_hcr = function(hcr, ssb) {
  b = as.numeric(ssb)
  if (b <= hcr$blim) {
    return(hcr$flow)
  }
  if (b >= hcr$bpa) {
    return(hcr$ftarget)
  }
  slope = (hcr$ftarget - hcr$flow) / (hcr$bpa - hcr$blim)
  hcr$flow + slope * (b - hcr$blim)
}

#' Stabilize interannual TAC changes with a limit-biomass override.
#'
#' @param tac_target Unconstrained target TAC.
#' @param tac_prev Previous TAC.
#' @param max_decrease Maximum proportional decrease.
#' @param max_increase Maximum proportional increase.
#' @param biomass Optional observed biomass for the emergency override.
#' @param blim Optional limit reference point.
#' @return Stabilized TAC.
#' @export
apply_tac_stabilizer = function(tac_target, tac_prev, max_decrease = 0.15,
                                max_increase = 0.15, biomass = NULL,
                                blim = NULL) {
  if (max_decrease < 0 || max_increase < 0) {
    stop("max_decrease and max_increase must be non-negative")
  }
  # With no previous TAC there is nothing to stabilize against; the Julia
  # version applies the target directly.
  if (tac_prev <= 0) {
    return(tac_target)
  }
  upper = min(tac_prev * (1 + max_increase), tac_target)
  if (!is.null(biomass) && !is.null(blim) && biomass < blim) {
    return(upper)
  }
  max(tac_prev * (1 - max_decrease), upper)
}

#' Closed-loop management strategy evaluation.
#'
#' @param years Integer year vector.
#' @param hcr A `HockeyStickHCR` object.
#' @param r Intrinsic growth rate.
#' @param k Carrying capacity.
#' @param b0 Initial biomass.
#' @param obs_cv Observation error CV on the log scale.
#' @param proc_cv Process error CV on the log scale.
#' @param tac_constraint Maximum proportional TAC change.
#' @param emergency_override Whether to suspend the downward TAC constraint
#'   below `hcr$blim`.
#' @param seed Optional random seed.
#' @return List with `years`, `true_biomass`, `observed_biomass`, `catches`,
#'   and `harvest_rate`.
#' @export
simulate_mse = function(years, hcr, r = 0.35, k = 100, b0 = 80, obs_cv = 0.15,
                        proc_cv = 0.05, tac_constraint = 0.15,
                        emergency_override = TRUE, seed = NULL) {
  if (!inherits(hcr, "HockeyStickHCR")) {
    stop("hcr must be a HockeyStickHCR object")
  }
  if (!is.null(seed)) {
    set.seed(seed)
  }
  ny = length(years)
  b_true = numeric(ny)
  b_obs = numeric(ny)
  c_real = numeric(ny)
  hr = numeric(ny)
  b_true[1] = b0
  prev_tac = 0
  for (t in seq_len(ny)) {
    b_obs[t] = max(1e-4, b_true[t] * exp(stats::rnorm(1) * obs_cv - 0.5 * obs_cv^2))
    f_prescribed = eval_hcr(hcr, b_obs[t])
    unconstrained_tac = f_prescribed * b_obs[t]
    tac = apply_tac_stabilizer(
      unconstrained_tac, prev_tac,
      max_decrease = tac_constraint, max_increase = tac_constraint,
      biomass = if (emergency_override) b_obs[t] else NULL,
      blim = if (emergency_override) hcr$blim else NULL
    )
    prev_tac = tac
    catch_t = min(0.90 * b_true[t], tac)
    c_real[t] = catch_t
    hr[t] = if (b_true[t] > 0) catch_t / b_true[t] else 0
    if (t < ny) {
      p_t = r * b_true[t] * (1 - b_true[t] / k)
      dev_p = exp(stats::rnorm(1) * proc_cv - 0.5 * proc_cv^2)
      b_true[t + 1] = max(1e-4, b_true[t] - catch_t + p_t * dev_p)
    }
  }
  list(years = as.integer(years), true_biomass = b_true, observed_biomass = b_obs,
       catches = c_real, harvest_rate = hr)
}
