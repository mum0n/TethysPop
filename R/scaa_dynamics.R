# scaa_dynamics.R
# SCAA statistical primitives, splines, selectivity, population dynamics, and
# observation models.

# ------------------------------------------------------------------
# Statistical primitives (negative log densities)
# ------------------------------------------------------------------

#' Tethys logistic: 1 / (1 + exp((mu - x) / sd)).
#' @export
plogis_tethys = function(x, mu, sd) 1 / (1 + exp((mu - x) / sd))

#' Normal negative log density.
#' @export
dnorm_nll = function(x, mu = 0, sd = 1) -sum(stats::dnorm(x, mu, sd, log = TRUE))

#' Lognormal negative log density.
#' @export
dlnorm_nll = function(x, mu = 0, sd = 1) -sum(stats::dlnorm(x, mu, sd, log = TRUE))

#' Beta negative log density.
#' @export
dbeta_nll = function(x, a, b) {
  if (any(x <= 0 | x >= 1)) {
    stop("dbeta requires 0 < x < 1")
  }
  -sum(stats::dbeta(x, a, b, log = TRUE))
}

#' Gamma negative log density with shape and rate.
#' @export
dgamma_nll = function(x, shape, rate) -sum(stats::dgamma(x, shape, rate = rate, log = TRUE))

# ------------------------------------------------------------------
# Splines and interpolation
# ------------------------------------------------------------------

#' Equally spaced nodes on [0, 1].
#' @export
unit_nodes = function(n) {
  if (n < 2) {
    stop(sprintf("At least 2 spline nodes are required, found %d", n))
  }
  seq(0, 1, length.out = n)
}

#' Clamped cubic spline with zero end derivatives.
#'
#' Returns a function evaluating the spline on [x[1], x[n]] with flat
#' extrapolation. Knots must be strictly increasing.
#'
#' @param x Knot locations.
#' @param y Ordinates at the knots.
#' @return A function of the evaluation points.
#' @export
cubic_spline = function(x, y) {
  n = length(x)
  if (n < 2 || length(y) != n) {
    stop("cubic_spline requires at least two knots with matching ordinates")
  }
  if (any(diff(x) <= 0)) {
    stop("cubic_spline requires strictly increasing knots")
  }
  h = diff(x)
  m = numeric(n)
  if (n == 2) {
    # A linear interpolant is the unique clamped cubic with zero end slopes
    # only when the data are flat; fall back to linear and say so.
    return(function(xout) stats::approx(x, y, xout = xout, rule = 2)$y)
  }
  # Tridiagonal system for second derivatives m with y'(x1) = y'(xn) = 0:
  #   row 1  : 2 m[1] + m[2]                      = 6 (y[2]-y[1]) / h[1]^2
  #   row i  : h[i-1] m[i-1] + 2(h[i-1]+h[i]) m[i] + h[i] m[i+1]
  #                                             = 6 [(y[i+1]-y[i])/h[i] - (y[i]-y[i-1])/h[i-1]]
  #   row n  : m[n-1] + 2 m[n]                    = -6 (y[n]-y[n-1]) / h[n-1]^2
  lower = numeric(n); upper = numeric(n); diagv = numeric(n)
  diagv[1] = 2; upper[1] = 1
  diagv[n] = 2; lower[n] = 1
  if (n > 2) {
    lower[2:(n - 1)] = h[1:(n - 2)]
    upper[2:(n - 1)] = h[2:(n - 1)]
    diagv[2:(n - 1)] = 2 * (h[1:(n - 2)] + h[2:(n - 1)])
  }
  rhs = numeric(n)
  rhs[1] = 6 * ((y[2] - y[1]) / h[1]) / h[1]
  rhs[n] = -6 * ((y[n] - y[n - 1]) / h[n - 1]) / h[n - 1]
  if (n > 2) {
    for (i in 2:(n - 1)) {
      rhs[i] = 6 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1])
    }
  }
  # Thomas algorithm.
  cprime = numeric(n)
  dprime = numeric(n)
  cprime[1] = upper[1] / diag[1]
  dprime[1] = rhs[1] / diag[1]
  for (i in 2:n) {
    denom = diagv[i] - lower[i] * cprime[i - 1]
    cprime[i] = upper[i] / denom
    dprime[i] = (rhs[i] - lower[i] * dprime[i - 1]) / denom
  }
  m[n] = dprime[n]
  for (i in seq(n - 1, 1)) {
    m[i] = dprime[i] - cprime[i] * m[i + 1]
  }
  function(xout) {
    xout = pmin(pmax(xout, x[1]), x[n])
    idx = findInterval(xout, x, all.inside = TRUE)
    idx = pmin(idx, n - 1L)
    hi = h[idx]
    tt = (xout - x[idx]) / hi
    (1 - tt) * y[idx] + tt * y[idx + 1] +
      (hi^2 / 6) * (((1 - tt)^3 - (1 - tt)) * m[idx] + (tt^3 - tt) * m[idx + 1])
  }
}

#' Separable cubic interpolation of a knot matrix onto a regular grid.
#'
#' Interpolates each row along the column axis, then each resulting column
#' along the row axis. This is a separable cubic approximation to a true
#' bicubic interpolant.
#' @export
bicubic_spline = function(knots, nrow, ncol) {
  knots = as.matrix(knots)
  m = nrow(knots); n = ncol(knots)
  if (m < 2 || n < 2) {
    stop("bicubic_spline requires at least two rows and two columns")
  }
  r_row = seq(0, 1, length.out = m)
  r_col = seq(0, 1, length.out = n)
  out_row = seq(0, 1, length.out = nrow)
  out_col = seq(0, 1, length.out = ncol)
  along_col = matrix(0, m, ncol)
  for (i in seq_len(m)) {
    along_col[i, ] = cubic_spline(r_col, knots[i, ])(out_col)
  }
  out = matrix(0, nrow, ncol)
  for (j in seq_len(ncol)) {
    out[, j] = cubic_spline(r_row, along_col[, j])(out_row)
  }
  out
}

#' Piecewise-linear interpolation with flat extrapolation.
#' @export
linapprox = function(x, y, xout) {
  if (is.unsorted(x)) {
    stop("linapprox requires sorted x")
  }
  stats::approx(x, y, xout = xout, rule = 2)$y
}

# ------------------------------------------------------------------
# Selectivity
# ------------------------------------------------------------------

SEL_TINY = 1e-10

#' Log selectivity by gear and year.
#' @export
calc_selectivities = function(m, sel_par) {
  ctl = m$control
  data = m$data
  ages = as.numeric(m$ages)
  agegrid = unit_nodes(m$nages)
  out = vector("list", ngear(m))
  for (k in seq_len(ngear(m))) {
    P = as.matrix(sel_par[[k]])
    t = ctl$isel_type[k]
    L = matrix(0, m$ny, m$nages)
    if (t %in% c(1, 6, 8)) {
      v = plogis_tethys(ages, exp(P[1, 1]), exp(P[1, 2]))
      row = if (t == 6) log(v) else log(v + SEL_TINY)
      L[, ] = matrix(row, m$ny, m$nages, byrow = TRUE)
      if (t == 8) {
        if (any(!is.finite(m$wt_dev))) {
          stop(sprintf("Gear %d: selectivity type 8 needs finite weight deviations", k))
        }
        L = L + P[1, 3] * m$wt_dev[seq_len(m$ny), , drop = FALSE]
      }
    } else if (t == 2) {
      row = c(P[1, ], P[1, ncol(P)])
      L[, ] = matrix(row, m$ny, m$nages, byrow = TRUE)
    } else if (t == 3) {
      row = cubic_spline(unit_nodes(ncol(P)), P[1, ])(agegrid)
      L[, ] = matrix(row, m$ny, m$nages, byrow = TRUE)
    } else if (t == 4) {
      nodes = unit_nodes(ncol(P))
      for (i in seq_len(m$ny)) {
        L[i, ] = cubic_spline(nodes, P[i, ])(agegrid)
      }
    } else if (t == 5) {
      L = bicubic_spline(P, m$ny, m$nages)
    } else if (t == 7) {
      p1 = exp(P[1, 1]); p2 = exp(P[1, 2])
      mlw = mean(log(m$wt_obs * 1000))
      for (i in seq_len(m$ny)) {
        xx = log(m$wt_obs[i, ] * 1000) / mlw
        L[i, ] = log(plogis_tethys(xx, p1, p2) + SEL_TINY)
      }
    } else if (t == 11) {
      p1 = exp(P[1, 1]); p2 = exp(P[1, 2])
      for (i in seq_len(m$ny)) {
        len = (m$wt_obs[i, ] / data$a)^(1 / data$b)
        L[i, ] = log(plogis_tethys(len, p1, p2))
      }
    } else if (t == 12) {
      nodes = unit_nodes(ncol(P))
      spl = cubic_spline(nodes, P[1, ])
      for (i in seq_len(m$ny)) {
        len = (m$wt_obs[i, ] / data$a)^(1 / data$b)
        L[i, ] = spl((len - min(len)) / (max(len) - min(len)))
      }
    } else if (t != 0) {
      stop(sprintf("Unknown selectivity type %d for gear %d", t, k))
    }
    for (i in seq_len(m$ny)) {
      L[i, ] = L[i, ] - log(sum(exp(L[i, ])) / m$nages + SEL_TINY)
    }
    out[[k]] = L
  }
  out
}

# ------------------------------------------------------------------
# Population dynamics
# ------------------------------------------------------------------

#' Goodyear compensation ratio from steepness.
#' @export
recruitment_kappa = function(h, rec_type) {
  if (rec_type == 1) return(4 * h / (1 - h))
  if (rec_type == 2) return((5 * h)^1.25)
  stop(sprintf("Unknown recruitment model %d", rec_type))
}

#' Expected recruitment from spawning biomass.
#' @export
stock_recruit = function(s, so, beta, rec_type) {
  if (rec_type == 1) return(so * s / (1 + beta * s))
  if (rec_type == 2) return(so * s * exp(-beta * s))
  stop(sprintf("Unknown recruitment model %d", rec_type))
}

#' Density-dependent stock-recruit parameter.
#' @export
sr_beta = function(kappa, bo, rec_type) {
  if (rec_type == 1) (kappa - 1) / bo else log(kappa) / bo
}

#' Transform the leading parameter vector into model quantities.
#' @export
leading_parameters = function(m, theta) {
  rec_type = m$control$misc$rec_type
  rho = theta[6]; varphi = theta[7]
  list(ro = exp(theta[1]), h = theta[2], M = exp(theta[3]),
       log_avgrec = theta[4], log_recinit = theta[5], rho = rho,
       varphi = varphi, kappa = recruitment_kappa(theta[2], rec_type),
       sig = rho / varphi, tau = (1 - rho) / varphi)
}

#' Fishing, natural, and total mortality.
#' @export
calc_total_mortality = function(m, log_sel, log_ft_pars, log_m_nodes, M, ctx) {
  ng = ngear(m); ny = m$ny; na = m$nages
  ft = matrix(0, ng, ny)
  F_mat = matrix(0, ny, na)
  for (k in seq_len(ng)) {
    for (t in seq_len(ny)) {
      idx = m$ft_index[k, t]
      if (idx == 0) next
      ft[k, t] = exp(log_ft_pars[idx])
      if (m$data$catch_type[k] != 3) {
        F_mat[t, ] = F_mat[t, ] + ft[k, t] * exp(log_sel[[k]][t, ])
      }
    }
  }
  M_tot = matrix(M, ny, na)
  log_m_devs = numeric(ny)
  misc = m$control$misc
  if (misc$n_m_nodes > 0 && is_active(misc$m_dev_phase, ctx)) {
    if (misc$n_m_nodes < 2) {
      stop(sprintf("The natural-mortality random walk needs n_m_nodes >= 2 (got %d)",
                   misc$n_m_nodes))
    }
    spl = cubic_spline(unit_nodes(misc$n_m_nodes), log_m_nodes)
    if (ny > 2) {
      log_m_devs[2:ny] = spl((0:(ny - 2)) / (ny - 1))
    }
    if (any(!is.finite(log_m_devs))) {
      stop("calc_total_mortality: spline interpolation produced non-finite values")
    }
    # R evaluates 2:1 as c(2, 1); guard the single-year case.
    if (ny >= 2) {
      for (t in 2:ny) {
        M_tot[t, ] = M_tot[t - 1, ] * exp(log_m_devs[t])
      }
    }
  }
  rows = yrow(m, m$pf_cntrl[1]):yrow(m, m$pf_cntrl[2])
  m_bar = mean(M_tot[rows, , drop = FALSE])
  Z = M_tot + F_mat
  list(ft = ft, F = F_mat, M_tot = M_tot, log_m_devs = log_m_devs,
       m_bar = m_bar, Z = Z, S = exp(-Z))
}

#' Survivorship schedule.
#' @export
survivorship = function(M, nages, plus_group = TRUE) {
  Mv = if (length(M) == 1) rep(M, nages) else as.numeric(M)
  if (length(Mv) != nages) {
    stop("M must be scalar or have one value per age")
  }
  lx = numeric(nages)
  lx[1] = 1
  if (nages > 1) {
    for (j in 2:nages) {
      lx[j] = lx[j - 1] * exp(-Mv[j - 1])
    }
  }
  if (plus_group && Mv[nages] > 0) {
    lx[nages] = lx[nages] / (1 - exp(-Mv[nages]))
  }
  lx
}

#' Numbers-at-age forward projection.
#' @export
calc_numbers_at_age = function(m, lead, mort, log_rec_devs, init_log_rec_devs) {
  ny = m$ny; na = m$nages
  S = mort$S
  lx = survivorship(mean(mort$M_tot[1, ]), na)
  N = matrix(0, ny + 1, na)
  log_rt = numeric(ny)
  if (m$control$misc$unfished_start) {
    log_rt[1] = log(lead$ro)
    N[1, ] = lead$ro * lx
  } else {
    log_rt[1] = lead$log_avgrec + log_rec_devs[1]
    N[1, 1] = exp(log_rt[1])
    if (na > 1) {
      N[1, 2:na] = exp(lead$log_recinit + init_log_rec_devs) * lx[2:na]
    }
  }
  if (ny > 1) {
    for (t in 2:ny) {
      log_rt[t] = lead$log_avgrec + log_rec_devs[t]
      N[t, 1] = exp(log_rt[t])
    }
  }
  N[ny + 1, 1] = exp(lead$log_avgrec)
  for (t in seq_len(ny)) {
    if (na > 1) {
      N[t + 1, 2:na] = N[t, 1:(na - 1)] * S[t, 1:(na - 1)] + 1e-10
      N[t + 1, na] = N[t + 1, na] + N[t, na] * S[t, na]
    }
  }
  list(N = N, log_rt = log_rt)
}

#' Baranov catch at age.
#' @export
baranov_catch_at_age = function(f_va, Z, N) (f_va / Z) * (1 - exp(-Z)) * N

#' Predicted fishery catches and log residuals.
#' @export
calc_fishery_observations = function(m, log_sel, mort, N) {
  ng = ngear(m); ny = m$ny
  sf = m$control$misc$spawn_fraction
  Chat = lapply(seq_len(ng), function(k) matrix(0, ny, m$nages))
  ct = matrix(0, ng, ny)
  eta = matrix(0, ng, ny)
  for (t in seq_len(ny)) {
    for (k in seq_len(ng)) {
      va = exp(log_sel[[k]][t, ])
      Zt = mort$Z[t, ]
      obs = m$data$obs_ct[k, t]
      if (obs > 0) {
        Chat[[k]][t, ] = baranov_catch_at_age(mort$ft[k, t] * va, Zt, N[t, ])
        ctype = m$data$catch_type[k]
        if (ctype == 1) {
          ct[k, t] = sum(Chat[[k]][t, ] * m$wt_obs[t, ])
        } else if (ctype == 2) {
          ct[k, t] = sum(Chat[[k]][t, ])
        } else {
          ssb = sum(N[t, ] * exp(-Zt * sf) * m$fec[t, ])
          ct[k, t] = (1 - exp(-mort$ft[k, t])) * ssb
        }
        eta[k, t] = log(obs) - log(ct[k, t])
      } else {
        Chat[[k]][t, ] = baranov_catch_at_age(va, Zt, N[t, ])
      }
    }
  }
  list(Chat = Chat, ct = ct, eta = eta)
}

#' Predicted proportions-at-age for each age-composition series.
#' @export
calc_age_proportions = function(m, Chat) {
  out = vector("list", length(m$data$agecomps))
  for (k in seq_along(m$data$agecomps)) {
    a = m$data$agecomps[[k]]
    rows = m$agecomp_rows[[k]]
    cols = (a$sage - m$sage + 1L):(a$nage - m$sage + 1L)
    P = matrix(0, length(rows), length(cols))
    for (ii in seq_along(rows)) {
      r = rows[ii]
      g = a$gear[r]
      if (g > ngear(m)) {
        stop(sprintf("Age-composition gear index %d exceeds ngear", g))
      }
      v = Chat[[g]][yrow(m, a$year[r]), cols]
      P[ii, ] = v / sum(v)
    }
    out[[k]] = P
  }
  out
}

#' Survey vulnerable units.
#' @export
survey_units = function(survey_type, Np, va, w, fec, f_roe) {
  if (survey_type == 1) return(sum(Np * va))
  if (survey_type == 2) return(sum(Np * va * w))
  if (survey_type == 3) return(sum(Np * fec) * exp(-f_roe))
  stop(sprintf("Unknown survey type %d", survey_type))
}

#' Survey predictions and centred log residuals.
#' @export
calc_survey_observations = function(m, log_sel, mort, N) {
  roe = which(m$data$catch_type == 3)
  epsilon = vector("list", length(m$data$surveys))
  pit = vector("list", length(m$data$surveys))
  qt = vector("list", length(m$data$surveys))
  q = numeric(length(m$data$surveys))
  for (i in seq_along(m$data$surveys)) {
    s = m$data$surveys[[i]]
    rows = m$survey_rows[[i]]
    nx = length(rows)
    V = numeric(nx)
    for (jj in seq_along(rows)) {
      r = rows[jj]
      t = yrow(m, s$year[r])
      g = s$gear[r]
      Np = N[t, ] * exp(-mort$Z[t, ] * s$timing[r])
      f_roe = if (length(roe) == 0) 0 else sum(mort$ft[roe, t])
      V[jj] = survey_units(s$survey_type, Np, exp(log_sel[[g]][t, ]),
                           m$wt_obs[t, ], m$fec[t, ], f_roe)
    }
    zt = log(s$index[rows]) - log(V)
    zbar = mean(zt)
    q[i] = exp(zbar)
    if (m$control$q_prior[i] == 2) {
      fd = diff(zt)
      eps = numeric(nx)
      eps[1:(nx - 1)] = fd - mean(fd)
      qi = exp(zt)
    } else {
      eps = zt - zbar
      qi = rep(q[i], nx)
    }
    epsilon[[i]] = eps
    qt[[i]] = qi
    pit[[i]] = V * qi
  }
  list(epsilon = epsilon, pit = pit, qt = qt, q = q)
}

#' Spawning biomass and stock-recruitment residuals.
#' @export
calc_stock_recruitment = function(m, lead, mort, N, log_rt) {
  ny = m$ny; na = m$nages; sage = m$sage
  misc = m$control$misc
  sf = misc$spawn_fraction
  ma = colMeans(mort$M_tot)
  lx = survivorship(ma, na, plus_group = FALSE)
  lw = lx * exp(-ma * sf)
  lw[na] = lw[na] / (1 - exp(-ma[na]))
  phib = sum(lw * m$fa_bar)
  roe = which(m$data$catch_type == 3)
  sbt = numeric(ny + 1)
  for (t in seq_len(ny)) {
    sbt[t] = sum(N[t, ] * exp(-mort$Z[t, ] * sf) * m$fec[t, ])
    for (k in roe) {
      sbt[t] = sbt[t] * exp(-mort$ft[k, t])
    }
  }
  sbt[ny + 1] = sum(N[ny + 1, ] * exp(-mort$M_tot[ny, ] * sf) * m$fec[ny + 1, ])
  sbo = lead$ro * phib
  so = lead$kappa / phib
  beta = sr_beta(lead$kappa, sbo, misc$rec_type)
  st = sbt[1:(ny - sage)]
  pred = stock_recruit(st, so, beta, misc$rec_type)
  rt = exp(log_rt[(sage + 1):ny])
  delta = log(rt) - log(pred) + 0.5 * lead$tau^2
  list(sbt = sbt, sbo = sbo, phib = phib, so = so, beta = beta, rt = rt,
       rt_pred = pred, delta = delta)
}

# ------------------------------------------------------------------
# Composition likelihoods
# ------------------------------------------------------------------

#' Pool composition bins below a minimum observed proportion.
#' @export
pool_age_bins = function(oo, pp, minp) {
  n = sum(oo > minp)
  if (n == 0) {
    stop(sprintf("All observed proportions are <= min_prop = %g; the row cannot be pooled", minp))
  }
  o1 = numeric(n); p1 = numeric(n); bins = integer(n)
  k = 1L
  for (j in seq_along(oo)) {
    o1[k] = o1[k] + oo[j]
    p1[k] = p1[k] + pp[j]
    if (oo[j] > minp) {
      bins[k] = j
      if (k < n) k = k + 1L
    }
  }
  list(o = o1, p = p1, bins = bins)
}

#' Multivariate logistic negative log-likelihood.
#' @export
dmvlogistic = function(O, P, minp) {
  nu = matrix(0, nrow(P), ncol(P))
  df = 0L
  for (i in seq_len(nrow(O))) {
    oo = O[i, ] / sum(O[i, ])
    pp = P[i, ] / sum(P[i, ])
    pooled = pool_age_bins(oo, pp, minp)
    r = log(pooled$o) - log(pooled$p)
    r = r - mean(r)
    nu[i, pooled$bins] = r
    df = df + length(pooled$bins) - 1L
  }
  if (df <= 0) {
    stop("dmvlogistic: no degrees of freedom (every row has one bin)")
  }
  tau2 = sum(nu^2) / df
  # (D/2) log(tau2) is the concentrated NLL; D log(tau2) would double it.
  list(nll = 0.5 * df * log(tau2), nu = nu, tau2 = tau2)
}

#' Pooled multinomial negative log-likelihood with HCAM effective sample size.
#' @export
dmultinom_pooled = function(O, P, minp, proc_err = 0.009) {
  nu = matrix(0, nrow(P), ncol(P))
  absres = numeric(0)
  nll = 0
  for (i in seq_len(nrow(O))) {
    ntot = sum(O[i, ])
    nsamp = ntot / (1 + proc_err * ntot)
    oo = O[i, ] / ntot
    pp = P[i, ] / sum(P[i, ])
    pooled = pool_age_bins(oo, pp, minp)
    r = (pooled$o - pooled$p) / sqrt(pooled$p * (1 - pooled$p) / nsamp)
    nu[i, pooled$bins] = r
    absres = c(absres, abs(r))
    nll = nll + sum(nsamp * pooled$o * (log(pooled$o) - log(pooled$p)))
  }
  if (length(absres) == 0) {
    stop("dmultinom_pooled: no residuals")
  }
  w = sort(absres)
  idx = (length(w) + 1) %/% 2
  list(nll = nll, nu = nu, tau = w[idx])
}

#' Random multivariate logistic proportions.
#' @export
rmvlogistic = function(p, tau, rng = NULL) {
  if (any(p <= 0)) {
    stop("rmvlogistic requires strictly positive proportions")
  }
  eps = if (is.null(rng)) stats::rnorm(length(p), 0, tau) else rng(length(p))
  x = log(p) + eps
  x = x - mean(x)
  e = exp(x)
  e / sum(e)
}
