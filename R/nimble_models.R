# nimble_models.R
# NIMBLE model specifications for the Bayesian state-space methods.
#
# Each function returns a list(code, data, constants, inits) suitable for
#   build_nimble_model(spec$code, spec$data, spec$constants, spec$inits)
# Priors are explicit arguments; no prior is hidden in the model body.
#
# Ported specifications: discrete logistic, continuous logistic,
# delay-difference, catch curve, Leslie depletion, stage matrix, and
# per-recruit. The remaining Bayesian models in the Julia package (cohort, DDE,
# multi-series synthesis) follow the same bridge and are documented as not yet
# ported in R/README.md.

#' NIMBLE specification: discrete logistic surplus production.
#'
#' @param index Observed survey index.
#' @param removals Annual removals.
#' @param k_lower,k_upper Bounds for the carrying-capacity prior.
#' @return List with `code`, `data`, `constants`, and `inits`.
#' @export
nimble_logistic_discrete = function(index, removals, k_lower = NULL, k_upper = NULL) {
  .require_nimble()
  if (length(index) != length(removals)) {
    stop("index and removals must have equal length")
  }
  ny = length(index)
  if (is.null(k_lower)) k_lower = max(removals) * 1.01
  if (is.null(k_upper)) k_upper = 10 * max(c(index, removals) + 1)
  code = nimble::nimbleCode({
    # Depletion is modelled on the logit scale so it remains in (0, 1)
    # without a truncated-distribution declaration.
    eta[1] ~ dnorm(0, sd = 1)
    m[1] <- exp(eta[1]) / (1 + exp(eta[1]))
    r ~ dunif(0, 1.5)
    k ~ dunif(k_lower, k_upper)
    q ~ dunif(0, 10)
    sigma_p ~ dunif(0, 0.5)
    sigma_o ~ dunif(0, 0.5)
    for (t in 2:ny) {
      mu[t] <- max(1e-4, min(1 - 1e-4,
        m[t - 1] + r * m[t - 1] * (1 - m[t - 1]) - removals[t - 1] / k))
      eta[t] ~ dnorm(log(mu[t] / (1 - mu[t])), sd = sigma_p)
      m[t] <- exp(eta[t]) / (1 + exp(eta[t]))
    }
    for (t in 1:ny) {
      index[t] ~ dlnorm(meanlog = log(max(1e-6, q * m[t] * k)), sdlog = sigma_o)
    }
  })
  list(
    code = code,
    data = list(index = as.numeric(index)),
    constants = list(ny = ny, removals = as.numeric(removals),
                     k_lower = k_lower, k_upper = k_upper),
    inits = list(eta = rep(0, ny), r = 0.3, k = (k_lower + k_upper) / 2,
                 q = 1, sigma_p = 0.1, sigma_o = 0.1)
  )
}

#' NIMBLE specification: continuous logistic surplus production.
#'
#' @param index Observed survey index.
#' @param removals Interval removal mass per step.
#' @param dt Step duration.
#' @param q Survey catchability.
#' @param k_lower,k_upper Bounds for the carrying-capacity prior.
#' @return List with `code`, `data`, `constants`, and `inits`.
#' @export
nimble_logistic_continuous = function(index, removals, dt = 1, q = 1,
                                      k_lower = NULL, k_upper = NULL) {
  .require_nimble()
  if (length(index) != length(removals)) {
    stop("index and removals must have equal length")
  }
  if (!is.finite(dt) || dt <= 0) {
    stop("dt must be strictly positive")
  }
  ny = length(index)
  if (is.null(k_lower)) k_lower = max(removals) * 1.01
  if (is.null(k_upper)) k_upper = 10 * max(c(index, removals) + 1)
  code = nimble::nimbleCode({
    # Biomass is modelled on the log scale so it remains positive.
    logB[1] ~ dnorm(log(b0), sd = 0.2)
    B[1] <- exp(logB[1])
    r ~ dunif(0, 1.5)
    k ~ dunif(k_lower, k_upper)
    sigma_p ~ dunif(0, 0.5)
    sigma_o ~ dunif(0, 0.5)
    for (t in 2:ny) {
      mu[t] <- max(1e-4, (B[t - 1] + dt * r * B[t - 1] - removals[t - 1]) /
                        (1 + dt * r * B[t - 1] / k))
      logB[t] ~ dnorm(log(mu[t]), sd = sigma_p)
      B[t] <- exp(logB[t])
    }
    for (t in 1:ny) {
      index[t] ~ dlnorm(meanlog = log(max(1e-6, q * B[t])), sdlog = sigma_o)
    }
  })
  list(
    code = code,
    data = list(index = as.numeric(index)),
    constants = list(ny = ny, removals = as.numeric(removals), dt = dt,
                     q = q, b0 = max(index) / q,
                     k_lower = k_lower, k_upper = k_upper),
    inits = list(logB = rep(log(max(index) / q), ny), r = 0.3,
                 k = (k_lower + k_upper) / 2, sigma_p = 0.1, sigma_o = 0.1)
  )
}

#' NIMBLE specification: Deriso-Schnute delay difference.
#'
#' @param index Observed survey index.
#' @param catch_biomass Annual catch in mass.
#' @param recruits Annual recruitment in numbers.
#' @return List with `code`, `data`, `constants`, and `inits`.
#' @export
nimble_delay_difference = function(index, catch_biomass, recruits) {
  .require_nimble()
  ny = length(index)
  if (length(catch_biomass) != ny || length(recruits) != ny) {
    stop("index, catch_biomass, and recruits must have equal length")
  }
  code = nimble::nimbleCode({
    B[1] ~ dlnorm(meanlog = log(b0), sdlog = 0.2)
    N[1] ~ dlnorm(meanlog = log(b0 / wk), sdlog = 0.2)
    s ~ dbeta(8, 2)
    rho ~ dbeta(8, 2)
    alpha ~ dunif(0, 5)
    wk ~ dunif(0.1, 5)
    q ~ dunif(0, 10)
    sigma_n ~ dunif(0, 0.5)
    sigma_b ~ dunif(0, 0.5)
    sigma_o ~ dunif(0, 0.5)
    for (t in 2:ny) {
      cnum[t - 1] <- catch_biomass[t - 1] / max(1e-6, B[t - 1] / N[t - 1])
      muN[t] <- max(1e-6, s * (N[t - 1] - cnum[t - 1]) + recruits[t])
      muB[t] <- max(1e-6, s * alpha * (N[t - 1] - cnum[t - 1]) +
                      s * rho * (B[t - 1] - catch_biomass[t - 1]) +
                      wk * recruits[t])
      N[t] ~ dlnorm(meanlog = log(muN[t]), sdlog = sigma_n)
      B[t] ~ dlnorm(meanlog = log(muB[t]), sdlog = sigma_b)
    }
    for (t in 1:ny) {
      index[t] ~ dlnorm(meanlog = log(max(1e-6, q * B[t])), sdlog = sigma_o)
    }
  })
  list(
    code = code,
    data = list(index = as.numeric(index)),
    constants = list(ny = ny, catch_biomass = as.numeric(catch_biomass),
                     recruits = as.numeric(recruits), b0 = max(index) * 5),
    inits = list(B = rep(max(index) * 5, ny), N = rep(max(index) * 5, ny),
                 s = 0.8, rho = 0.8, alpha = 0.4, wk = 1,
                 q = 1 / 5, sigma_n = 0.1, sigma_b = 0.1, sigma_o = 0.2)
  )
}

#' NIMBLE specification: stage-classified matrix demography.
#'
#' Estimates fertility, survival, retention, and transition with priors,
#' rebuilding the Lefkovitch matrix inside the model.
#'
#' @param index Observed survey index by year.
#' @param stage_weights Biomass per individual by stage.
#' @param initial Initial stage abundance at the first time step.
#' @param q_index Survey catchability.
#' @return List with `code`, `data`, `constants`, and `inits`.
#' @export
nimble_stage_matrix = function(index, stage_weights, initial, q_index = 1) {
  .require_nimble()
  n = length(stage_weights)
  if (length(initial) != n) stop("initial must have one value per stage")
  ny = length(index)
  code = nimble::nimbleCode({
    for (k in 1:n) {
      fertility[k] ~ dgamma(1, 1)
      survival[k] ~ dbeta(2, 2)
      retention[k] ~ dbeta(2, 2)
      transition[k] ~ dbeta(2, 2)
    }
    for (k in 1:n) {
      A[1, k] <- fertility[k]
      # Add, do not overwrite: for k = 1 this would erase fertility[1].
      A[k, k] <- A[k, k] + survival[k] * retention[k]
    }
    for (k in 1:(n - 1)) {
      A[k + 1, k] <- survival[k] * transition[k]
    }
    for (k in 1:n) {
      N[k, 1] <- initial[k]
    }
    for (t in 2:ny) {
      for (k in 1:n) {
        acc[k, 1, t] <- A[k, 1] * N[1, t - 1]
        for (j in 2:n) {
          acc[k, j, t] <- acc[k, j - 1, t] + A[k, j] * N[j, t - 1]
        }
        N[k, t] ~ dlnorm(meanlog = log(max(1e-6, acc[k, n, t])), sdlog = sigma_p)
      }
    }
    for (t in 1:ny) {
      bio[1, t] <- N[1, t] * stage_weights[1]
      for (k in 2:n) {
        bio[k, t] <- bio[k - 1, t] + N[k, t] * stage_weights[k]
      }
      index[t] ~ dlnorm(meanlog = log(max(1e-6, q_index * bio[n, t])), sdlog = sigma_o)
    }
    sigma_p ~ dunif(0, 0.5)
    sigma_o ~ dunif(0, 0.5)
  })
  list(
    code = code,
    data = list(index = as.numeric(index)),
    constants = list(n = n, ny = ny, stage_weights = as.numeric(stage_weights),
                     initial = as.numeric(initial), q_index = q_index),
    inits = list(
      fertility = rep(0.2, n), survival = rep(0.8, n),
      retention = rep(0.3, n), transition = rep(0.5, n),
      N = matrix(1, n, ny), bio = matrix(1, n, ny),
      sigma_p = 0.05, sigma_o = 0.1
    )
  )
}

#' NIMBLE specification: per-recruit yield.
#'
#' @param obs_yield Observed annual yield.
#' @param ages Ages.
#' @param weight Weight at age.
#' @param selectivity Selectivity at age.
#' @param natural_mortality Natural mortality at age.
#' @param f_ref Reference F at age.
#' @return List with `code`, `data`, `constants`, and `inits`.
#' @export
nimble_per_recruit = function(obs_yield, ages, weight, selectivity,
                              natural_mortality, f_ref) {
  .require_nimble()
  nage = length(ages)
  ny = length(obs_yield)
  for (v in list(weight, selectivity, natural_mortality, f_ref)) {
    if (length(v) != nage) stop("all age schedules must have length(ages)")
  }
  code = nimble::nimbleCode({
    f[1] ~ dlnorm(meanlog = log(0.2), sdlog = 0.5)
    for (t in 2:ny) {
      f[t] ~ dlnorm(meanlog = log(f[t - 1]), sdlog = 0.2)
    }
    sigma_obs ~ dunif(0, 0.5)
    for (t in 1:ny) {
      N[1, t] <- 1
      Z[1, t] <- natural_mortality[1] + f[t] * f_ref[1] * selectivity[1]
      C[1, t] <- (f[t] * f_ref[1] * selectivity[1] / Z[1, t]) *
        (1 - exp(-Z[1, t])) * N[1, t]
      for (a in 2:nage) {
        N[a, t] <- N[a - 1, t] * exp(-Z[a - 1, t])
        Z[a, t] <- natural_mortality[a] + f[t] * f_ref[a] * selectivity[a]
        C[a, t] <- (f[t] * f_ref[a] * selectivity[a] / Z[a, t]) *
          (1 - exp(-Z[a, t])) * N[a, t]
      }
      cum[1, t] <- C[1, t] * weight[1]
      for (a in 2:nage) {
        cum[a, t] <- cum[a - 1, t] + C[a, t] * weight[a]
      }
      obs_yield[t] ~ dlnorm(meanlog = log(max(1e-6, cum[nage, t])), sdlog = sigma_obs)
    }
  })
  list(
    code = code,
    data = list(obs_yield = as.numeric(obs_yield)),
    constants = list(nage = nage, ny = ny, weight = as.numeric(weight),
                     selectivity = as.numeric(selectivity),
                     natural_mortality = as.numeric(natural_mortality),
                     f_ref = as.numeric(f_ref)),
    inits = list(f = rep(0.2, ny), N = matrix(1, nage, ny),
                 Z = matrix(0.3, nage, ny), C = matrix(0.1, nage, ny),
                 cum = matrix(0.1, nage, ny), sigma_obs = 0.1)
  )
}

#' NIMBLE specification: reduced single-gear statistical catch-at-age.
#'
#' Age composition and multi-gear selectivity are not part of this NIMBLE
#' specification; the full SCAA objective is implemented in `scaa_estimation.R`.
#'
#' @param catch_obs Observed annual catch (biomass or numbers).
#' @param index_obs Survey index by year; `NA` years are treated as missing.
#' @param weight Weight at age.
#' @param M Baseline natural mortality.
#' @param ages Ages.
#' @return List with `code`, `data`, `constants`, and `inits`.
#' @export
nimble_scaa = function(catch_obs, index_obs, weight, M, ages) {
  .require_nimble()
  na = length(ages)
  ny = length(catch_obs)
  if (length(index_obs) != ny || length(weight) != na) {
    stop("index_obs must match catch_obs and weight must match ages")
  }
  code = nimble::nimbleCode({
    log_r0 ~ dnorm(5, sd = 2)
    log_rbar ~ dnorm(5, sd = 2)
    M_nat ~ dlnorm(meanlog = log(M), sdlog = 0.1)
    q ~ dlnorm(meanlog = 0, sdlog = 1)
    sigma_rec ~ dunif(0, 1)
    sigma_c ~ dunif(0, 1)
    sigma_i ~ dunif(0, 1)
    for (a in 1:na) {
      sel[a] ~ dlnorm(meanlog = 0, sdlog = 0.5)
      init_lx[a] <- exp(-M * (a - 1))
      N[1, a] <- exp(log_r0) * init_lx[a]
    }
    ft[1] ~ dlnorm(meanlog = log(0.1), sdlog = 1)
    for (t in 2:ny) {
      ft[t] ~ dlnorm(meanlog = log(ft[t - 1]), sdlog = 0.2)
    }
    for (t in 1:ny) {
      for (a in 1:na) {
        Z[t, a] <- M_nat + ft[t] * sel[a]
        S[t, a] <- exp(-Z[t, a])
        C[t, a] <- (ft[t] * sel[a] / Z[t, a]) * (1 - exp(-Z[t, a])) * N[t, a]
        contrib[t, a] <- C[t, a] * weight[a]
      }
      cumC[t, 1] <- contrib[t, 1]
      vuln[t, 1] <- N[t, 1] * sel[1]
      for (a in 2:na) {
        cumC[t, a] <- cumC[t, a - 1] + contrib[t, a]
        vuln[t, a] <- vuln[t, a - 1] + N[t, a] * sel[a]
      }
      catch_obs[t] ~ dlnorm(meanlog = log(max(1e-6, cumC[t, na])), sdlog = sigma_c)
      index_obs[t] ~ dlnorm(meanlog = log(max(1e-6, q * vuln[t, na])), sdlog = sigma_i)
      rec_dev[t] ~ dnorm(0, sd = sigma_rec)
      rec[t] <- exp(log_rbar + rec_dev[t])
      N[t + 1, 1] <- rec[t]
      for (a in 2:(na - 1)) {
        N[t + 1, a] <- N[t, a - 1] * S[t, a - 1]
      }
      N[t + 1, na] <- N[t, na - 1] * S[t, na - 1] + N[t, na] * S[t, na]
    }
  })
  list(
    code = code,
    data = list(catch_obs = as.numeric(catch_obs),
                index_obs = as.numeric(index_obs)),
    constants = list(na = na, ny = ny, weight = as.numeric(weight), M = M,
                     ages = as.numeric(ages)),
    inits = list(
      log_r0 = log(max(catch_obs) + 1), log_rbar = log(mean(catch_obs) + 1),
      M_nat = M, q = 1, sel = rep(1, na), ft = rep(0.1, ny),
      rec_dev = rep(0, ny), rec = rep(mean(catch_obs), ny),
      N = matrix(100, ny + 1, na), Z = matrix(0.3, ny, na),
      S = matrix(0.8, ny, na), C = matrix(10, ny, na),
      contrib = matrix(10, ny, na), cumC = matrix(10, ny, na),
      vuln = matrix(10, ny, na),
      sigma_rec = 0.2, sigma_c = 0.1, sigma_i = 0.1
    )
  )
}

#' NIMBLE specification: catch curve.
#'
#' @param ages Observed ages.
#' @param catches Observed catch counts.
#' @return List with `code`, `data`, `constants`, and `inits`.
#' @export
nimble_catch_curve = function(ages, catches) {
  .require_nimble()
  if (length(ages) != length(catches)) {
    stop("ages and catches must have equal length")
  }
  if (any(catches < 0)) {
    stop("catches must be non-negative")
  }
  code = nimble::nimbleCode({
    z ~ dunif(0, 3)
    n0 ~ dlnorm(meanlog = log(max(catch_obs)), sdlog = 1)
    for (i in 1:n) {
      mu[i] <- n0 * exp(-z * ages[i])
      catch_obs[i] ~ dpois(mu[i])
    }
  })
  list(
    code = code,
    data = list(catch_obs = as.numeric(catches)),
    constants = list(n = length(ages), ages = as.numeric(ages)),
    inits = list(z = 0.3, n0 = max(catches))
  )
}

#' NIMBLE specification: Leslie depletion.
#'
#' @param cpue Observed catch per unit effort.
#' @param cum_catch Midpoint cumulative catch.
#' @return List with `code`, `data`, `constants`, and `inits`.
#' @export
nimble_leslie_depletion = function(cpue, cum_catch) {
  .require_nimble()
  if (length(cpue) != length(cum_catch)) {
    stop("cpue and cum_catch must have equal length")
  }
  if (any(cpue <= 0)) {
    stop("cpue must be strictly positive for the lognormal model")
  }
  total_catch = max(cum_catch)
  code = nimble::nimbleCode({
    n0 ~ dunif(n_lower, n_upper)
    q ~ dlnorm(meanlog = log(0.01), sdlog = 1)
    sigma ~ dunif(0, 1)
    for (t in 1:n) {
      mu[t] <- max(1e-9, q * (n0 - cum_catch[t]))
      cpue[t] ~ dlnorm(meanlog = log(mu[t]), sdlog = sigma)
    }
  })
  list(
    code = code,
    data = list(cpue = as.numeric(cpue)),
    constants = list(n = length(cpue), cum_catch = as.numeric(cum_catch),
                     n_lower = total_catch * 1.01,
                     n_upper = total_catch * 20 + 1),
    inits = list(n0 = total_catch * 2, q = 0.01, sigma = 0.2)
  )
}
