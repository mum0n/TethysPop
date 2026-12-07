# inference_bridge.R
# Unified estimation across MAP and MCMC engines for NIMBLE models.
#
#   fit_map          : maximum a posteriori estimation (stats::optim L-BFGS-B)
#   sample_posterior : posterior sampling (NIMBLE MCMC)
#   fit_vi           : not available; raises an error naming the available engines
#
# The Julia implementation also offers variational inference through AdvancedVI.
# NIMBLE has no ADVI equivalent, and the R port does not silently substitute a
# different algorithm.

#' Require the NIMBLE package.
#' @keywords internal
.require_nimble = function() {
  if (!requireNamespace("nimble", quietly = TRUE)) {
    stop("Package 'nimble' is required for Bayesian inference in the R port")
  }
}

#' Build a NIMBLE model from code, data, constants, and initial values.
#'
#' @param code NIMBLE model code (expression or quoted code).
#' @param data Named list of observed data.
#' @param constants Named list of constants.
#' @param inits Named list of initial values.
#' @return A NIMBLE model object.
#' @export
build_nimble_model = function(code, data = list(), constants = list(), inits = list()) {
  .require_nimble()
  nimble::nimbleModel(code, data = data, constants = constants, inits = inits)
}

#' Maximum a posteriori estimate of a NIMBLE model.
#'
#' @param model NIMBLE model object.
#' @param init Named numeric vector of initial values.
#' @param lower,upper Optional box bounds passed to L-BFGS-B.
#' @param iterations Maximum function evaluations.
#' @param verbose Print the optimizer trace.
#' @return List with `x`, `log_posterior`, `converged`, and `iterations`.
#' @export
fit_map = function(model, init, lower = -Inf, upper = Inf, iterations = 2000,
                   verbose = FALSE) {
  .require_nimble()
  if (is.null(names(init)) || any(!nzchar(names(init)))) {
    stop("init must be a named numeric vector")
  }
  cm = nimble::compileNimble(model)
  par_names = names(init)
  anchor = as.numeric(init)

  log_posterior = function(x) {
    for (k in seq_along(x)) {
      cm[[par_names[k]]] = x[k]
    }
    value = tryCatch(cm$calculate(), error = function(e) -Inf)
    if (!is.finite(value)) {
      # Smooth quadratic penalty directing the line search back to the anchor.
      return(-1e6 * (1 + sum((x - anchor)^2)))
    }
    as.numeric(value)
  }

  opt = stats::optim(
    anchor,
    fn = function(x) -log_posterior(x),
    method = "L-BFGS-B",
    lower = lower,
    upper = upper,
    control = list(maxit = iterations, trace = if (verbose) 1 else 0)
  )
  list(
    x = opt$par,
    log_posterior = -opt$value,
    converged = opt$convergence == 0,
    iterations = opt$counts[["function"]]
  )
}

#' Draw posterior samples from a NIMBLE model.
#'
#' @param model NIMBLE model object.
#' @param n_samples Number of MCMC iterations.
#' @param n_chains Number of chains.
#' @param n_burnin Burn-in iterations.
#' @param thin Thinning interval.
#' @param seed Optional random seed.
#' @return A `coda` `mcmc.list` object (or a single `mcmc` object for one chain).
#' @export
sample_posterior = function(model, n_samples = 1000, n_chains = 1, n_burnin = 500,
                            thin = 1, seed = NULL) {
  .require_nimble()
  if (n_samples < 1L) {
    stop("n_samples must be positive")
  }
  if (n_chains < 1L) {
    stop("n_chains must be at least 1")
  }
  conf = nimble::configureMCMC(model)
  mcmc = nimble::buildMCMC(conf)
  cmcmc = nimble::compileNimble(mcmc, project = model)
  nimble::runMCMC(
    cmcmc,
    niter = n_samples,
    nburnin = n_burnin,
    nchains = n_chains,
    thin = thin,
    setSeed = seed,
    samplesAsCodaMCMC = TRUE
  )
}

#' Variational inference is not available in the R port.
#'
#' @param ... Ignored.
#' @export
fit_vi = function(...) {
  stop("Variational inference is not available in the R port: NIMBLE provides MAP (fit_map) and MCMC (sample_posterior) engines only")
}

#' Dispatch estimation across the available engines.
#'
#' @param model NIMBLE model object.
#' @param x0 Named initial vector used by the MAP engine.
#' @param method One of `"map"` or `"mcmc"`.
#' @param ... Engine options forwarded to `fit_map` or `sample_posterior`.
#' @return Engine-specific result.
#' @export
estimate = function(model, x0, method = "map", ...) {
  if (method == "map") {
    return(fit_map(model, x0, ...))
  }
  if (method == "mcmc") {
    return(sample_posterior(model, ...))
  }
  if (method == "vi") {
    return(fit_vi(...))
  }
  stop(sprintf("Unknown method '%s'; use 'map', 'mcmc', or 'vi'", method))
}

#' Dimension of the free parameter vector.
#'
#' @param init Named initial vector.
#' @return Integer length.
#' @export
parameter_dimension = function(init) {
  length(init)
}
