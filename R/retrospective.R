# retrospective.R
# Retrospective peels and Mohn's rho for surplus-production and ADAPT-VPA
# models.

#' Mohn's retrospective bias statistic.
#'
#' @param terminal_peeled Terminal estimates from each peel.
#' @param terminal_base Base-run estimates at the same years.
#' @return Mean relative bias, or NaN when it is undefined (no peels, or no
#'   base value exceeds 1e-6). A zero would read as "no bias".
#' @export
mohn_rho = function(terminal_peeled, terminal_base) {
  if (length(terminal_peeled) != length(terminal_base)) {
    stop("terminal_peeled and terminal_base must have equal lengths")
  }
  if (length(terminal_peeled) == 0) {
    return(NaN)
  }
  rel = (terminal_peeled - terminal_base) / terminal_base
  keep = abs(terminal_base) > 1e-6
  if (!any(keep)) {
    return(NaN)
  }
  mean(rel[keep])
}

#' Retrospective analysis.
#'
#' @param x Year vector (surplus production) or catch-at-age matrix (VPA).
#' @param ... Model arguments; see the methods.
#' @return A list of class `"RetrospectiveResult"`.
#' @export
retrospective_analysis = function(x, ...) UseMethod("retrospective_analysis")

#' Retrospective peels for discrete logistic surplus production.
#'
#' @param x Year vector.
#' @param removals Annual removals.
#' @param n_peels Number of peels.
#' @param r,k,b0,q,survey_transition Model parameters.
#' @param survey_index Optional positive survey index, one value per year.
#'   When supplied each peel is re-fitted to the truncated index; without it
#'   the peels replay the base run and rho is NaN.
#' @return A `RetrospectiveResult` list.
#' @export
retrospective_analysis.numeric = function(x, removals, n_peels = 5, r = 0.35,
                                          k = 100, b0 = 80, q = 1,
                                          survey_transition = 0,
                                          survey_index = NULL, ...) {
  years = as.integer(x)
  removals = as.numeric(removals)
  nt = length(years)
  if (length(removals) != nt) stop("years and removals must have equal length")
  if (!(n_peels < nt - 2)) {
    stop("n_peels must be at least 2 years less than total assessment length")
  }
  reestimate = !is.null(survey_index)
  if (reestimate) {
    survey_index = as.numeric(survey_index)
    if (length(survey_index) != nt) stop("survey_index must have one value per year")
    if (any(survey_index <= 0)) stop("survey_index must be strictly positive")
  }
  peel_parameters = function(yrs, rems, sidx) {
    if (!reestimate) {
      return(list(r = r, k = k, b0 = b0, q = q))
    }
    objective = function(theta) {
      pp = exp(theta)
      sim = simulate_logistic_discrete(yrs, rems, r = pp[1], k = pp[2],
                                       b0 = pp[3], q = pp[4],
                                       survey_transition = survey_transition)
      sum((log(pmax(sim$survey_pred, 1e-12)) - log(sidx))^2)
    }
    opt = stats::optim(log(c(r, k, b0, q)), objective, method = "L-BFGS-B",
                       lower = log(c(1e-3, 1, 1e-3, 1e-6)),
                       upper = log(c(5, 1e6, 1e6, 1e6)))
    pp = exp(opt$par)
    list(r = pp[1], k = pp[2], b0 = pp[3], q = pp[4])
  }
  base_pars = peel_parameters(years, removals, survey_index)
  base = simulate_logistic_discrete(years, removals, r = base_pars$r,
                                    k = base_pars$k, b0 = base_pars$b0,
                                    q = base_pars$q,
                                    survey_transition = survey_transition)
  labels = "Base (0)"
  peel_years = list(years)
  b_trajs = list(base$biomass)
  f_trajs = list(base$harvest_rate)
  terminal_years = integer(0)
  b_peeled = numeric(0); b_base = numeric(0)
  f_peeled = numeric(0); f_base = numeric(0)
  for (p in seq_len(n_peels)) {
    sub_len = nt - p
    sub_years = years[seq_len(sub_len)]
    sub_removals = removals[seq_len(sub_len)]
    sub_survey = if (reestimate) survey_index[seq_len(sub_len)] else NULL
    pars = peel_parameters(sub_years, sub_removals, sub_survey)
    peel = simulate_logistic_discrete(sub_years, sub_removals, r = pars$r,
                                      k = pars$k, b0 = pars$b0, q = pars$q,
                                      survey_transition = survey_transition)
    labels = c(labels, sprintf("Peel -%d", p))
    peel_years[[length(peel_years) + 1L]] = sub_years
    b_trajs[[length(b_trajs) + 1L]] = peel$biomass
    f_trajs[[length(f_trajs) + 1L]] = peel$harvest_rate
    terminal_years = c(terminal_years, sub_years[sub_len])
    b_peeled = c(b_peeled, peel$biomass[sub_len])
    b_base = c(b_base, base$biomass[sub_len])
    f_peeled = c(f_peeled, peel$harvest_rate[sub_len])
    f_base = c(f_base, base$harvest_rate[sub_len])
  }
  if (!reestimate) {
    warning("retrospective_analysis: no survey_index was given, so every peel ",
            "replays the base run and Mohn's rho is undefined (NaN).")
  }
  structure(list(
    peel_labels = labels, peel_years = peel_years,
    biomass_trajectories = b_trajs, fishing_mortalities = f_trajs,
    terminal_years = terminal_years,
    terminal_biomass_peeled = b_peeled, terminal_biomass_base = b_base,
    rho_biomass = if (reestimate) mohn_rho(b_peeled, b_base) else NaN,
    rho_f = if (reestimate) mohn_rho(f_peeled, f_base) else NaN
  ), class = "RetrospectiveResult")
}

#' Retrospective peels for ADAPT virtual population analysis.
#'
#' @param x Catch-at-age matrix.
#' @param survey_index Survey index matrix.
#' @param M Natural mortality.
#' @param n_peels Number of peels.
#' @param survey_ages Age rows used in the ADAPT calibration.
#' @return A `RetrospectiveResult` list.
#' @export
retrospective_analysis.matrix = function(x, survey_index, M, n_peels = 4,
                                         survey_ages = seq_len(nrow(x)), ...) {
  catches = as.matrix(x)
  survey_index = as.matrix(survey_index)
  na = nrow(catches); ny = ncol(catches)
  if (!(n_peels < ny - 2)) {
    stop(sprintf("n_peels must be less than %d", ny - 2))
  }
  base = adapt_vpa(catches, survey_index, M, survey_ages = survey_ages)
  base_ssb = base$vpa$biomass_ssb
  base_f = rowMeans(base$vpa$F)
  labels = "Base (0)"
  peel_years = list(seq_len(ny))
  b_trajs = list(base_ssb)
  f_trajs = list(base_f)
  terminal_years = integer(0)
  b_peeled = numeric(0); b_base = numeric(0)
  f_peeled = numeric(0); f_base = numeric(0)
  for (p in seq_len(n_peels)) {
    sub_ny = ny - p
    # A matrix natural-mortality schedule must be truncated with the years,
    # as the Julia port does; otherwise every peel fails.
    sub_M = if (is.matrix(M)) M[, seq_len(sub_ny), drop = FALSE] else M
    peel = adapt_vpa(catches[, seq_len(sub_ny), drop = FALSE],
                     survey_index[, seq_len(sub_ny), drop = FALSE], sub_M,
                     survey_ages = survey_ages)
    labels = c(labels, sprintf("Peel -%d", p))
    peel_years[[length(peel_years) + 1L]] = seq_len(sub_ny)
    b_trajs[[length(b_trajs) + 1L]] = peel$vpa$biomass_ssb
    f_trajs[[length(f_trajs) + 1L]] = rowMeans(peel$vpa$F)
    terminal_years = c(terminal_years, sub_ny)
    b_peeled = c(b_peeled, peel$vpa$biomass_ssb[sub_ny])
    b_base = c(b_base, base_ssb[sub_ny])
    f_peeled = c(f_peeled, mean(peel$vpa$F[, sub_ny]))
    f_base = c(f_base, mean(base$vpa$F[, sub_ny]))
  }
  structure(list(
    peel_labels = labels, peel_years = peel_years,
    biomass_trajectories = b_trajs, fishing_mortalities = f_trajs,
    terminal_years = terminal_years,
    terminal_biomass_peeled = b_peeled, terminal_biomass_base = b_base,
    rho_biomass = mohn_rho(b_peeled, b_base),
    rho_f = mohn_rho(f_peeled, f_base)
  ), class = "RetrospectiveResult")
}
