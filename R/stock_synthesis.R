# stock_synthesis.R
# Size- and age-structured stock synthesis: size classes, growth transitions,
# selectivity, composition likelihoods, equilibrium reference points, and
# NIMBLE inference specifications.

# ------------------------------------------------------------------
# Size classes and growth
# ------------------------------------------------------------------

#' Evenly spaced size classes.
#' @export
make_size_classes = function(min_size, max_size, n_classes) {
  if (n_classes < 2) stop("Need at least 2 size classes")
  if (!(min_size < max_size)) stop("min_size must be less than max_size")
  edges = seq(min_size, max_size, length.out = n_classes + 1L)
  data.frame(
    midpoint = (edges[-1] + edges[-(n_classes + 1L)]) / 2,
    lower = edges[-(n_classes + 1L)],
    upper = edges[-1],
    width = diff(edges)
  )
}

#' von Bertalanffy growth parameters.
#' @export
growth_parameters = function(linf, k, t0 = 0, cv = 0.1) {
  if (!(linf > 0)) stop("linf must be positive")
  if (!(k > 0)) stop("k must be positive")
  if (!(cv > 0 && cv < 1)) stop("cv must be in (0, 1)")
  list(linf = as.numeric(linf), k = as.numeric(k), t0 = as.numeric(t0),
       cv = as.numeric(cv))
}

#' von Bertalanffy length at age.
#' @export
von_bertalanffy_length = function(age, growth) {
  growth$linf * (1 - exp(-growth$k * (age - growth$t0)))
}

#' Size transition (growth) matrix.
#'
#' @param growth A growth parameter list.
#' @param size_classes A data frame from `make_size_classes`.
#' @param dt Time step.
#' @return Column-stochastic matrix G with G[i, j] the probability of moving
#'   from size j to size i.
#' @export
size_transition_matrix = function(growth, size_classes, dt = 1) {
  n = nrow(size_classes)
  G = matrix(0, n, n)
  for (j in seq_len(n)) {
    Lj = size_classes$midpoint[j]
    if (Lj >= growth$linf) {
      G[j, j] = 1
      next
    }
    L_next = growth$linf - (growth$linf - Lj) * exp(-growth$k * dt)
    sd_growth = growth$cv * (growth$linf - Lj)
    for (i in seq_len(n)) {
      lo = size_classes$lower[i]
      hi = size_classes$upper[i]
      G[i, j] = if (sd_growth > 0) {
        stats::pnorm(hi, L_next, sd_growth) - stats::pnorm(lo, L_next, sd_growth)
      } else {
        as.numeric(lo <= L_next && L_next < hi)
      }
    }
    col_sum = sum(G[, j])
    if (col_sum > 0) {
      G[, j] = G[, j] / col_sum
    } else {
      G[n, j] = 1
    }
  }
  G
}

#' Size selectivity.
#' @export
size_selectivity = function(size_midpoints, params, type = "logistic") {
  n = length(size_midpoints)
  if (type == "logistic") {
    if (length(params) < 2) stop("Logistic selectivity requires [a50, slope]")
    return(1 / (1 + exp(-params[2] * (size_midpoints - params[1]))))
  }
  if (type == "knife_edge") {
    if (length(params) < 1) stop("Knife-edge selectivity requires [min_size]")
    return(as.numeric(size_midpoints >= params[1]))
  }
  if (type == "double_normal") {
    if (length(params) < 4) {
      stop("Double-normal requires [peak, asc_sd, desc_sd, plateau]")
    }
    peak = params[1]; asc_sd = params[2]; desc_sd = params[3]
    plateau = max(0, params[4])
    peak_end = peak + plateau
    return(vapply(size_midpoints, function(x) {
      if (x < peak) exp(-0.5 * ((x - peak) / asc_sd)^2)
      else if (x <= peak_end) 1
      else exp(-0.5 * ((x - peak_end) / desc_sd)^2)
    }, numeric(1)))
  }
  stop(sprintf("Unknown selectivity type: %s", type))
}

#' Size-structured model container.
#' @export
size_structured_model = function(size_classes, growth, n_years, n_fleets,
                                 n_surveys, n_sexes = 1, m = 0.2,
                                 m_size = NULL, w_at_size = NULL,
                                 mat_at_size = NULL, fec_at_size = NULL,
                                 size_weights = NULL, n_sel_params = 2,
                                 survey_n_sel_params = 2, q = NULL,
                                 survey_sel_params = NULL,
                                 catch_sel_params = NULL) {
  n = nrow(size_classes)
  to_sex_matrix = function(v, default) {
    if (is.null(v)) return(default())
    if (is.null(dim(v))) {
      return(matrix(rep(as.numeric(v), each = n_sexes), n_sexes, n, byrow = TRUE))
    }
    as.matrix(v)
  }
  w_mat = to_sex_matrix(w_at_size, function() {
    matrix(rep(size_classes$midpoint^3 * 1e-5, each = n_sexes), n_sexes, n)
  })
  mat_mat = to_sex_matrix(mat_at_size, function() {
    matrix(rep(as.numeric(size_classes$midpoint > 20), each = n_sexes), n_sexes, n)
  })
  list(
    n_size = n, n_sexes = as.integer(n_sexes), size_classes = size_classes,
    growth = growth, n_years = as.integer(n_years),
    n_fleets = as.integer(n_fleets), n_surveys = as.integer(n_surveys),
    m = as.numeric(m),
    m_size = to_sex_matrix(m_size, function() matrix(m, n_sexes, n)),
    w_at_size = w_mat, mat_at_size = mat_mat,
    fec_at_size = to_sex_matrix(fec_at_size, function() w_mat * mat_mat),
    size_weights = to_sex_matrix(size_weights, function() matrix(1, n_sexes, n)),
    sel_params = if (is.null(catch_sel_params)) matrix(0, n_fleets, n_sel_params) else as.matrix(catch_sel_params),
    survey_sel_params = if (is.null(survey_sel_params)) array(0, c(n_surveys, n_sexes, survey_n_sel_params)) else survey_sel_params,
    q = if (is.null(q)) rep(1, n_surveys) else as.numeric(q)
  )
}

# ------------------------------------------------------------------
# Size composition
# ------------------------------------------------------------------

#' Size-composition observations.
#' @export
size_composition_data = function(lengths = NULL, counts = NULL, bin_edges = NULL,
                                 fleet = 1, year = 1, n_bins = 20,
                                 size_weights = NULL) {
  if (!is.null(lengths)) {
    ls = as.numeric(lengths)
    edges = seq(min(ls), max(ls), length.out = n_bins + 1L)
    cnt = bin_lengths(ls, edges)
  } else if (!is.null(counts) && !is.null(bin_edges)) {
    cnt = as.integer(counts)
    edges = as.numeric(bin_edges)
    ls = unlist(lapply(seq_along(cnt), function(i) {
      rep((edges[i] + edges[i + 1L]) / 2, cnt[i])
    }))
    n_bins = length(cnt)
  } else {
    stop("Provide either lengths or counts with bin_edges")
  }
  sw = if (is.null(size_weights)) rep(1, n_bins) else as.numeric(size_weights)
  if (length(sw) != n_bins) stop(sprintf("size_weights must have length %d", n_bins))
  list(lengths = as.numeric(ls), counts = as.integer(cnt),
       bin_edges = as.numeric(edges), n_fish = as.integer(sum(cnt)),
       fleet = as.integer(fleet), year = as.integer(year), size_weights = sw)
}

#' Bin lengths into size classes.
#' @export
bin_lengths = function(lengths, bin_edges) {
  n_bins = length(bin_edges) - 1L
  counts = integer(n_bins)
  for (l in lengths) {
    for (i in seq_len(n_bins)) {
      if ((bin_edges[i] <= l && l < bin_edges[i + 1L]) ||
          (i == n_bins && l == bin_edges[length(bin_edges)])) {
        counts[i] = counts[i] + 1L
        break
      }
    }
  }
  counts
}

#' Counts to proportions.
#' @export
size_proportions = function(counts) {
  total = sum(counts)
  if (total <= 0) return(rep(0, length(counts)))
  as.numeric(counts) / total
}

#' HCAM effective sample size.
#' @export
effective_sample_size = function(counts, proc_err = 0.009) {
  ntot = sum(counts)
  ntot / (1 + proc_err * ntot)
}

#' Dirichlet-multinomial negative log-likelihood.
#' @export
dirichlet_multinomial_nll = function(obs, pred, n_eff) {
  o = as.numeric(obs); p = as.numeric(pred)
  po = sum(o); pp = sum(p)
  if (po <= 0) return(0)
  if (pp <= 0) return(Inf)
  o = o / po; p = p / pp
  n = if (n_eff > 0) as.numeric(n_eff) else po
  x = n * o
  alpha = pmax(n * p, 1e-12)
  alpha0 = sum(alpha)
  ll = lgamma(n + 1) - sum(lgamma(x + 1)) + lgamma(alpha0) -
    lgamma(n + alpha0) + sum(lgamma(x + alpha) - lgamma(alpha))
  -ll
}

#' Multinomial negative log-likelihood.
#' @export
multinomial_nll = function(obs, pred, n_eff = 0) {
  o = as.numeric(obs); p = as.numeric(pred)
  po = sum(o); pp = sum(p)
  if (po <= 0) return(0)
  if (pp <= 0) return(Inf)
  o = o / po; p = p / pp
  n = if (n_eff > 0) as.numeric(n_eff) else po
  x = n * o
  ll = lgamma(n + 1) - sum(lgamma(x + 1)) +
    sum(ifelse(x > 0, x * log(pmax(p, 1e-15)), 0))
  -ll
}

#' Size-composition negative log-likelihood.
#' @export
size_composition_residual = function(obs, pred, likelihood = "multinomial",
                                     n_eff = 0, proc_err = 0.009) {
  if (n_eff == 0) n_eff = effective_sample_size(obs, proc_err = proc_err)
  if (likelihood == "multinomial") {
    return(multinomial_nll(obs, pred, n_eff = n_eff))
  }
  if (likelihood == "dirichlet_multinomial") {
    return(dirichlet_multinomial_nll(obs, pred, n_eff))
  }
  if (likelihood == "lognormal") {
    o = as.numeric(obs); p = as.numeric(pred)
    po = sum(o); pp = sum(p)
    if (po <= 0) return(0)
    if (pp <= 0) return(Inf)
    o = o / po; p = p / pp
    keep = o > 0 & p > 0
    return(sum(0.5 * (log(o[keep]) - log(p[keep]))^2))
  }
  stop(sprintf("Unknown likelihood type: %s", likelihood))
}

# ------------------------------------------------------------------
# Multi-series likelihoods
# ------------------------------------------------------------------

#' A weighted likelihood component.
#' @export
likelihood_spec = function(name, type, data, predicted, weight = 1) {
  list(name = as.character(name), type = type, weight = as.numeric(weight),
       data = data, predicted = predicted)
}

#' Evaluate one likelihood component.
#' @export
evaluate_likelihood = function(spec) {
  d = spec$data; p = spec$predicted; w = spec$weight
  if (spec$type == "normal") {
    return(w * 0.5 * sum((as.numeric(d) - as.numeric(p))^2))
  }
  if (spec$type == "lognormal") {
    ds = pmax(as.numeric(d), 1e-10); ps = pmax(as.numeric(p), 1e-10)
    return(w * 0.5 * sum((log(ds) - log(ps))^2))
  }
  if (spec$type == "multinomial") {
    return(w * multinomial_nll(d, p))
  }
  if (spec$type == "dirichlet_multinomial") {
    return(w * dirichlet_multinomial_nll(d, p, sum(d)))
  }
  if (spec$type == "poisson") {
    ds = pmax(as.numeric(d), 0); ps = pmax(as.numeric(p), 1e-10)
    return(w * sum(ps - ds * log(ps)))
  }
  stop(sprintf("Unknown likelihood type: %s", spec$type))
}

#' Combine multiple likelihood components.
#' @export
multi_series_likelihood = function(obs_series, pred_series, types,
                                   weights = NULL, names = NULL) {
  n = length(obs_series)
  if (length(pred_series) != n || length(types) != n) {
    stop("obs_series, pred_series, and types must have the same length")
  }
  w = if (is.null(weights)) rep(1, n) else as.numeric(weights)
  nm = if (is.null(names)) sprintf("series_%d", seq_len(n)) else as.character(names)
  structure(lapply(seq_len(n), function(i) {
    likelihood_spec(nm[i], types[i], obs_series[[i]], pred_series[[i]], w[i])
  }), class = "MultiSeriesLikelihood")
}

#' Total negative log-likelihood across series.
#' @export
total_nll = function(msl) sum(vapply(msl, evaluate_likelihood, numeric(1)))

# ------------------------------------------------------------------
# Equilibrium reference points
# ------------------------------------------------------------------

#' Equilibrium size-structured MSY reference points.
#'
#' Solves `(I - G diag(exp(-Z))) N = e1` with `Z = M + F v` and maximizes
#' equilibrium yield over `F` with `stats::optimize`.
#' @export
size_msy_reference_points = function(model) {
  n = model$n_size
  midpoints = model$size_classes$midpoint
  w = model$w_at_size[1, ]
  sw = model$size_weights[1, ]
  m_vec = model$m_size[1, ]
  G = size_transition_matrix(model$growth, model$size_classes, 1)
  e1 = c(1, rep(0, n - 1L))
  sel_params = if (nrow(model$sel_params) > 0) model$sel_params[1, ] else numeric(0)
  sel = if (length(sel_params) >= 2 && any(sel_params != 0)) {
    size_selectivity(midpoints, sel_params, type = "logistic")
  } else {
    rep(1, n)
  }
  eq_state = function(F) {
    Z = m_vec + F * sel
    S = exp(-Z)
    N = solve(diag(n) - G %*% diag(S), e1)
    catch_n = ifelse(Z > 0, (F * sel / Z) * (1 - S) * N, 0)
    y = sum(catch_n * w * sw)
    b = sum(N * w * sw)
    c(yield = y, biomass = b)
  }
  opt = stats::optimize(function(F) -eq_state(F)["yield"], c(1e-6, 5))
  fmsy = opt$minimum
  st = eq_state(fmsy)
  list(bmsy = st["biomass"], msy = st["yield"], fmsy = fmsy,
       umsy = st["yield"] / (st["biomass"] + 1e-10))
}

# ------------------------------------------------------------------
# Age composition
# ------------------------------------------------------------------

#' Age-composition observations.
#' @export
age_composition_data = function(counts, ages = NULL, fleet = 1, year = 1,
                                age_weights = NULL) {
  counts = as.integer(counts)
  ages = if (is.null(ages)) seq_along(counts) else as.integer(ages)
  aw = if (is.null(age_weights)) rep(1, length(counts)) else as.numeric(age_weights)
  if (length(aw) != length(counts)) {
    stop(sprintf("age_weights must have length %d", length(counts)))
  }
  list(ages = ages, counts = counts, n_fish = sum(counts),
       fleet = as.integer(fleet), year = as.integer(year), age_weights = aw)
}

#' Normalize age counts to proportions.
#' @export
age_proportions = function(ac) {
  total = sum(ac$counts)
  if (total <= 0) return(rep(0, length(ac$counts)))
  ac$counts / total
}

# ------------------------------------------------------------------
# NIMBLE specifications
# ------------------------------------------------------------------

#' NIMBLE specification: size-structured biomass state-space model.
#'
#' A single-shared-size-bin composition likelihood is used; all composition
#' series must have the same number of bins. The model is the R-port analogue
#' of the Turing `bayesian_size_structured` specification.
#' @export
nimble_size_structured = function(obs_catch, obs_indices, comp_counts,
                                  size_weights, n_fish) {
  .require_nimble()
  nt = length(obs_catch)
  if (length(obs_indices) != nt) stop("obs_catch and obs_indices must have equal length")
  ncomp = length(comp_counts)
  nbin = length(size_weights)
  for (k in seq_len(ncomp)) {
    if (length(comp_counts[[k]]) != nbin) {
      stop("every composition series must have the same number of bins")
    }
  }
  comp_mat = do.call(rbind, lapply(comp_counts, as.numeric))
  nfish = as.numeric(n_fish)
  code = nimble::nimbleCode({
    k ~ dunif(1, 1000)
    r ~ dunif(0.01, 1.5)
    q ~ dunif(0.01, 10)
    u ~ dunif(0.01, 0.9)
    proc_sd ~ dunif(0.01, 0.40)
    obs_sd ~ dunif(0.02, 0.50)
    m[1] ~ dunif(0.01, 1)
    for (t in 2:nt) {
      mu[t] <- max(0.01, min(1, m[t - 1] + r * m[t - 1] * (1 - m[t - 1]) -
                             obs_catch[t - 1] / k))
      m[t] ~ dnorm(mu[t], sd = proc_sd)
    }
    for (t in 1:nt) {
      mu_c[t] <- max(1e-6, u * k * m[t])
      obs_catch[t] ~ dlnorm(meanlog = log(mu_c[t]), sdlog = obs_sd)
      mu_i[t] <- max(1e-6, q * k * m[t])
      obs_indices[t] ~ dlnorm(meanlog = log(mu_i[t]), sdlog = obs_sd)
    }
    for (i in 1:nbin) {
      pred[i] <- size_weights[i] / sum_weights
    }
    for (j in 1:ncomp) {
      comp_counts[j, 1:nbin] ~ dmulti(pred[1:nbin], nfish[j])
    }
  })
  list(code = code,
       data = list(obs_catch = as.numeric(obs_catch),
                   obs_indices = as.numeric(obs_indices),
                   comp_counts = comp_mat),
       constants = list(nt = nt, ncomp = ncomp, nbin = nbin,
                        size_weights = as.numeric(size_weights),
                        sum_weights = sum(size_weights), nfish = nfish),
       inits = list(m = rep(0.5, nt), k = 100, r = 0.35, q = 1, u = 0.25,
                    proc_sd = 0.1, obs_sd = 0.15))
}

#' Fit a size-structured model with NIMBLE.
#' @export
fit_size_structured = function(obs_catch, obs_indices, comp_counts,
                               size_weights, n_fish, method = "map", ...) {
  spec = nimble_size_structured(obs_catch, obs_indices, comp_counts,
                                size_weights, n_fish)
  model = build_nimble_model(spec$code, spec$data, spec$constants, spec$inits)
  estimate(model, unlist(spec$inits), method = method, ...)
}

#' Sample the size-structured posterior.
#' @export
sample_size_structured = function(obs_catch, obs_indices, comp_counts,
                                  size_weights, n_fish, ...) {
  spec = nimble_size_structured(obs_catch, obs_indices, comp_counts,
                                size_weights, n_fish)
  model = build_nimble_model(spec$code, spec$data, spec$constants, spec$inits)
  sample_posterior(model, ...)
}

#' Variational inference for the size-structured model.
#' @export
vi_size_structured = function(...) fit_vi(...)

#' NIMBLE specification: age-structured synthesis.
#' @export
nimble_age_synthesis = function(obs_catch, obs_indices, age_counts, ages,
                                age_weights) {
  .require_nimble()
  nt = length(obs_catch)
  if (length(obs_indices) != nt) stop("obs_catch and obs_indices must have equal length")
  ncomp = length(age_counts)
  nage = length(ages)
  for (k in seq_len(ncomp)) {
    if (length(age_counts[[k]]) != nage) {
      stop("every age-composition series must have the same number of ages")
    }
  }
  comp_mat = do.call(rbind, lapply(age_counts, as.numeric))
  nfish = rowSums(comp_mat)
  code = nimble::nimbleCode({
    k ~ dunif(1, 1000)
    r ~ dunif(0.01, 1.5)
    q ~ dunif(0.01, 10)
    m_nat ~ dunif(0.01, 1)
    f_rate ~ dunif(0.01, 2)
    proc_sd ~ dunif(0.01, 0.40)
    obs_sd ~ dunif(0.02, 0.50)
    m[1] ~ dunif(0.01, 1)
    for (t in 2:nt) {
      mu[t] <- max(0.01, min(1, m[t - 1] + r * m[t - 1] * (1 - m[t - 1]) -
                             obs_catch[t - 1] / k))
      m[t] ~ dnorm(mu[t], sd = proc_sd)
    }
    z_tot <- m_nat + f_rate
    for (t in 1:nt) {
      mu_c[t] <- max(1e-6, (1 - exp(-f_rate)) * k * m[t])
      obs_catch[t] ~ dlnorm(meanlog = log(mu_c[t]), sdlog = obs_sd)
      mu_i[t] <- max(1e-6, q * k * m[t])
      obs_indices[t] ~ dlnorm(meanlog = log(mu_i[t]), sdlog = obs_sd)
    }
    for (i in 1:nage) {
      pred_raw[i] <- exp(-z_tot * (ages[i] - ages[1])) * age_weights[i]
    }
    cum_pred[1] <- pred_raw[1]
    for (i in 2:nage) {
      cum_pred[i] <- cum_pred[i - 1] + pred_raw[i]
    }
    for (i in 1:nage) {
      pred[i] <- pred_raw[i] / cum_pred[nage]
    }
    for (j in 1:ncomp) {
      age_counts[j, 1:nage] ~ dmulti(pred[1:nage], nfish[j])
    }
  })
  list(code = code,
       data = list(obs_catch = as.numeric(obs_catch),
                   obs_indices = as.numeric(obs_indices),
                   age_counts = comp_mat),
       constants = list(nt = nt, ncomp = ncomp, nage = nage,
                        ages = as.numeric(ages),
                        age_weights = as.numeric(age_weights),
                        nfish = as.numeric(nfish)),
       inits = list(m = rep(0.5, nt), k = 100, r = 0.35, q = 1,
                    m_nat = 0.2, f_rate = 0.3, proc_sd = 0.1, obs_sd = 0.15))
}

#' Fit an age-structured synthesis model with NIMBLE.
#' @export
fit_age_synthesis = function(obs_catch, obs_indices, age_counts, ages,
                             age_weights, method = "map", ...) {
  spec = nimble_age_synthesis(obs_catch, obs_indices, age_counts, ages, age_weights)
  model = build_nimble_model(spec$code, spec$data, spec$constants, spec$inits)
  estimate(model, unlist(spec$inits), method = method, ...)
}
