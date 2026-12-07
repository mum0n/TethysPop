# scaa_bayesian.R
# Reduced Bayesian statistical catch-at-age through NIMBLE.
#
# The NIMBLE specification resolves a single gear, aggregate catch, a survey
# index, and age-based Baranov dynamics. Age-composition likelihoods and the
# multi-gear parameter layout remain in the deterministic SCAA port.

#' Bayesian statistical catch-at-age (reduced NIMBLE specification).
#'
#' @param model A `StockModel`.
#' @param method Inference engine, `"map"` or `"mcmc"`.
#' @param ... Arguments forwarded to `estimate`.
#' @return Inference result from `estimate`.
#' @export
bayesian_statistical_catch_at_age = function(model, method = "map", ...) {
  if (!inherits(model, "StockModel")) {
    stop("model must be a StockModel")
  }
  catch_obs = colSums(model$data$obs_ct)
  index_obs = rep(NA_real_, model$ny)
  if (length(model$data$surveys) > 0) {
    s = model$data$surveys[[1]]
    for (i in seq_along(s$year)) {
      t = yrow(model, s$year[i])
      if (t >= 1 && t <= model$ny) {
        index_obs[t] = s$index[i]
      }
    }
  }
  spec = nimble_scaa(catch_obs, index_obs, model$avg_wt, model$data$fixed_m,
                     model$ages)
  nimble_model = build_nimble_model(spec$code, spec$data, spec$constants,
                                    spec$inits)
  estimate(nimble_model, unlist(spec$inits), method = method, ...)
}
