# scaa_estimation.R
# SCAA objective function, equilibrium reference points, phased fitting,
# projection decision tables, and report writing.
#
# The Julia implementation uses ForwardDiff for exact gradients. The R port
# uses central finite differences; the objective is identical.

# ------------------------------------------------------------------
# Numerical derivatives
# ------------------------------------------------------------------

.num_grad = function(f, x, h = 1e-6) {
  g = numeric(length(x))
  for (i in seq_along(x)) {
    hi = h * max(1, abs(x[i]))
    xp = x; xp[i] = xp[i] + hi
    xm = x; xm[i] = xm[i] - hi
    g[i] = (f(xp) - f(xm)) / (2 * hi)
  }
  g
}

.num_hessian = function(f, x, h = 1e-4) {
  n = length(x)
  H = matrix(0, n, n)
  f0 = f(x)
  for (i in seq_len(n)) {
    hi = h * max(1, abs(x[i]))
    xp = x; xp[i] = xp[i] + hi
    xm = x; xm[i] = xm[i] - hi
    H[i, i] = (f(xp) - 2 * f0 + f(xm)) / hi^2
    if (i < n) {
      for (j in (i + 1):n) {
        hj = h * max(1, abs(x[j]))
        xpp = x; xpp[i] = xpp[i] + hi; xpp[j] = xpp[j] + hj
        xpm = x; xpm[i] = xpm[i] + hi; xpm[j] = xpm[j] - hj
        xmp = x; xmp[i] = xmp[i] - hi; xmp[j] = xmp[j] + hj
        xmm = x; xmm[i] = xmm[i] - hi; xmm[j] = xmm[j] - hj
        val = (f(xpp) - f(xpm) - f(xmp) + f(xmm)) / (4 * hi * hj)
        H[i, j] = val; H[j, i] = val
      }
    }
  }
  H
}

# ------------------------------------------------------------------
# Objective
# ------------------------------------------------------------------

#' Evaluate the integrated SCAA objective.
#'
#' @param m A `StockModel`.
#' @param x Parameter vector.
#' @param ctx A phase context; defaults to the final phase.
#' @return List with `f` and component vectors.
#' @export
objective_function = function(m, x, ctx = phase_context(m$layout$max_phase, TRUE)) {
  p = unpack(m$layout, x)
  lead = leading_parameters(m, p$theta)
  log_sel = calc_selectivities(m, p$sel_par)
  mort = calc_total_mortality(m, log_sel, p$log_ft_pars, p$log_m_nodes, lead$M, ctx)
  pop = calc_numbers_at_age(m, lead, mort, p$log_rec_devs, p$init_log_rec_devs)
  fish = calc_fishery_observations(m, log_sel, mort, pop$N)
  Ahat = calc_age_proportions(m, fish$Chat)
  surv = calc_survey_observations(m, log_sel, mort, pop$N)
  sr = calc_stock_recruitment(m, lead, mort, pop$N, pop$log_rt)

  ng = ngear(m)
  misc = m$control$misc

  sig_c = if (ctx$last_phase) misc$sig_c_last else misc$sig_c_early
  nll_catch = numeric(ng)
  if (is_active(m$layout$log_ft_pars$phase[1], ctx)) {
    for (k in seq_len(ng)) {
      for (t in seq_len(m$ny)) {
        if (m$data$obs_ct[k, t] > 0) {
          nll_catch[k] = nll_catch[k] + dnorm_nll(fish$eta[k, t], 0, sig_c)
        }
      }
    }
  }

  nll_survey = numeric(length(m$data$surveys))
  for (k in seq_along(m$data$surveys)) {
    s = m$data$surveys[[k]]
    sig_k = (lead$rho / lead$varphi) / s$weight[m$survey_rows[[k]]]
    nll_survey[k] = dnorm_nll(surv$epsilon[[k]], 0, sig_k)
  }

  nll_agecomp = numeric(length(m$data$agecomps))
  age_tau2 = numeric(length(m$data$agecomps))
  A_nu = vector("list", length(m$data$agecomps))
  for (k in seq_along(m$data$agecomps)) {
    ac = m$data$agecomps[[k]]
    rows = m$agecomp_rows[[k]]
    if (length(rows) > 0) {
      O = ac$obs[rows, , drop = FALSE]
      P = Ahat[[k]]
      if (misc$agecomp_like == 1) {
        res = dmvlogistic(O, P, misc$min_prop)
        nll_agecomp[k] = res$nll
        A_nu[[k]] = res$nu
        age_tau2[k] = res$tau2
      } else {
        res = dmultinom_pooled(O, P, misc$min_prop,
                               proc_err = m$control$penalties$agecomp_process_error)
        nll_agecomp[k] = res$nll
        A_nu[[k]] = res$nu
        age_tau2[k] = res$tau
      }
    } else {
      A_nu[[k]] = matrix(0, 0, ncol(ac$obs))
    }
  }

  nll_rec = 0
  if (is_active(m$layout$theta$phase[1], ctx)) {
    nll_rec = dnorm_nll(sr$delta, 0, lead$tau)
  }

  nll_sel_diff2 = numeric(ng)
  nll_sel_dome = numeric(ng)
  for (k in seq_len(ng)) {
    t = m$control$isel_type[k]
    if (is_active(m$control$sel_phz[k], ctx) && !(t %in% c(1, 6, 7, 8, 11))) {
      w2 = m$control$sel_2nd_diff_wt[k] / m$nages
      wdome = m$control$sel_dome_wt[k]
      for (i in seq_len(m$ny)) {
        sel_row = log_sel[[k]][i, ]
        df2 = diff(diff(sel_row))
        nll_sel_diff2[k] = nll_sel_diff2[k] + w2 * sum(df2^2)
        for (j in seq_len(m$nages - 1L)) {
          if (sel_row[j] > sel_row[j + 1L]) {
            nll_sel_dome[k] = nll_sel_dome[k] + wdome * (sel_row[j] - sel_row[j + 1L])^2
          }
        }
      }
    }
  }

  pen_sel_zero_mean = numeric(ng)
  w_zero = m$control$penalties$sel_zero_mean_weight
  for (k in seq_len(ng)) {
    t = m$control$isel_type[k]
    if (is_active(m$control$sel_phz[k], ctx) && !(t %in% c(1, 6, 7, 8, 11))) {
      P = p$sel_par[[k]]
      if (t == 5) {
        for (j in seq_len(ncol(P))) {
          pen_sel_zero_mean[k] = pen_sel_zero_mean[k] + w_zero * mean(P[, j])^2
        }
      } else if (t %in% c(3, 4, 12)) {
        for (i in seq_len(nrow(P))) {
          pen_sel_zero_mean[k] = pen_sel_zero_mean[k] + w_zero * mean(P[i, ])^2
        }
      }
    }
  }

  priors_theta = numeric(7)
  tc = m$control$theta_control
  for (i in seq_len(7)) {
    if (is_active(m$layout$theta$phase[i], ctx)) {
      val = p$theta[i]
      ptype = as.integer(tc[i, 5])
      p1 = tc[i, 6]; p2 = tc[i, 7]
      priors_theta[i] =
        if (ptype == 1) dnorm_nll(val, p1, p2)
        else if (ptype == 2) dlnorm_nll(val, p1, p2)
        else if (ptype == 3) {
          scaled = (val - tc[i, 2]) / (tc[i, 3] - tc[i, 2])
          # The optimizer may evaluate exactly on the prior support boundary.
          # Return a smooth penalty there instead of raising, matching the
          # out-of-support convention of the inference bridge.
          if (scaled <= 0 || scaled >= 1) {
            1e6 * (1 + min(abs(scaled), abs(1 - scaled))^2)
          } else {
            dbeta_nll(scaled, p1, p2)
          }
        }
        else if (ptype == 4) if (val > 0) dgamma_nll(val, p1, p2) else 1e6 * (1 + val^2)
        else 1 / (tc[i, 3] - tc[i, 2])
    }
  }

  priors_q = numeric(length(m$data$surveys))
  for (i in seq_along(surv$q)) {
    if (m$control$q_prior[i] == 1) {
      priors_q[i] = dnorm_nll(log(surv$q[i]), m$control$q_mu[i], m$control$q_sd[i])
    }
  }

  pen_fbar = 0
  if (length(p$log_ft_pars) > 0) {
    log_fbar = mean(p$log_ft_pars)
    sd_fbar = if (ctx$last_phase) misc$fbar_sd_last else misc$fbar_sd_early
    pen_fbar = dnorm_nll(log_fbar, log(misc$fbar), sd_fbar)
  }

  pen_rdevs = 0
  pen_init_rdevs = 0
  if (is_active(m$layout$log_rec_devs$phase[1], ctx)) {
    pen_cfg = m$control$penalties
    if (ctx$last_phase) {
      pen_rdevs = dnorm_nll(p$log_rec_devs, 0, pen_cfg$rec_dev_sd)
      pen_init_rdevs = dnorm_nll(p$init_log_rec_devs, 0, pen_cfg$rec_dev_sd)
    } else {
      pen_rdevs = pen_cfg$rec_dev_penalty_weight * sum(p$log_rec_devs^2)
      pen_init_rdevs = pen_cfg$rec_dev_penalty_weight * sum(p$init_log_rec_devs^2)
    }
  }

  pen_mdevs = 0
  if (misc$n_m_nodes > 0 && is_active(misc$m_dev_phase, ctx)) {
    fd_m = diff(mort$log_m_devs[2:length(mort$log_m_devs)])
    w_mnode = m$control$penalties$m_dev_node_weight
    pen_mdevs = dnorm_nll(fd_m, 0, misc$m_dev_sd) + w_mnode * sum(p$log_m_nodes^2)
  }

  f_total = sum(nll_catch) + sum(nll_survey) + sum(nll_agecomp) + nll_rec +
    sum(nll_sel_diff2) + sum(nll_sel_dome) + sum(pen_sel_zero_mean) +
    sum(priors_theta) + sum(priors_q) + pen_fbar + pen_rdevs + pen_init_rdevs +
    pen_mdevs

  list(
    f = f_total, nll_catch = nll_catch, nll_survey = nll_survey,
    nll_agecomp = nll_agecomp, nll_rec = nll_rec,
    nll_sel_diff2 = nll_sel_diff2, nll_sel_dome = nll_sel_dome,
    priors_theta = priors_theta, priors_q = priors_q, pen_fbar = pen_fbar,
    pen_mdevs = pen_mdevs, pen_rdevs = pen_rdevs,
    pen_init_rdevs = pen_init_rdevs, pen_sel_zero_mean = pen_sel_zero_mean,
    age_tau2 = age_tau2, A_nu = A_nu
  )
}

# ------------------------------------------------------------------
# Multi-gear Baranov solver
# ------------------------------------------------------------------

#' Solve the multi-gear Baranov catch equations for fleet fishing mortalities.
#'
#' @param ct Observed catch by gear (weight).
#' @param m Instantaneous natural mortality.
#' @param V Gear-specific selectivity matrix (gears x ages).
#' @param na Numbers at age at the start of the year.
#' @param wa Mean weight at age.
#' @param tol Convergence tolerance on the residual norm.
#' @param max_iter Iteration limit.
#' @param f_lower,f_upper Box bounds for each gear's fishing mortality.
#' @return Vector of fleet fishing mortalities.
#' @export
solve_baranov_f = function(ct, m, V, na, wa, tol = 1e-10, max_iter = 100,
                           f_lower = 1e-15, f_upper = 5) {
  ng = length(ct)
  na_len = length(na)
  ba = na * wa

  catch_and_jacobian = function(ft) {
    F_gear = lapply(seq_len(ng), function(i) ft[i] * V[i, ])
    Z = rep(m, na_len)
    for (i in seq_len(ng)) Z = Z + F_gear[[i]]
    sa = exp(-Z)
    oa = 1 - sa
    chat = numeric(ng)
    J = matrix(0, ng, ng)
    for (i in seq_len(ng)) {
      for (j in seq_len(ng)) {
        if (i == j) {
          k1 = ba * (V[i, ] / Z)
          k2 = k1 * V[i, ]
          k3 = k2 / Z
          J[i, j] = -sum(k1 * oa) - ft[i] * sum(k2 * sa) + ft[i] * sum(k3 * oa)
          chat[i] = ft[i] * sum(k1 * oa)
        } else {
          t1 = (ft[i] * ba * V[i, ]) / Z
          t2 = t1 * V[j, ]
          t3 = t2 / Z
          J[i, j] = -sum(t2 * sa) + sum(t3 * oa)
        }
      }
    }
    list(chat = chat, J = J)
  }

  residual = function(ft) ct - catch_and_jacobian(ft)$chat
  jacobian = function(ft) catch_and_jacobian(ft)$J

  bt = sum(na * exp(-0.5 * m) * wa) + 1e-10
  ft0 = pmin(pmax(as.numeric(ct) / bt, f_lower), f_upper)
  solve_newton_vector(residual, jacobian, ft0, tol = tol, max_iter = max_iter,
                      lower = rep(f_lower, ng), upper = rep(f_upper, ng))
}

# ------------------------------------------------------------------
# Equilibrium reference points
# ------------------------------------------------------------------

.equilibrium_primal = function(fe, ro, h, m, spawn_frac, wa, fa, V, rec_type) {
  nage = length(wa)
  ngear = nrow(V)
  za = rep(m, nage)
  for (k in seq_len(ngear)) {
    za = za + fe[k] * V[k, ]
  }
  sa = exp(-za)
  psa = exp(-(spawn_frac * za))
  oa = 1 - sa
  lz = numeric(nage); lw = numeric(nage)
  lz[1] = 1; lw[1] = psa[1]
  for (j in 2:nage) {
    lz[j] = lz[j - 1] * sa[j - 1]
    if (j == nage) {
      lz[j] = lz[j] / oa[j]
    }
    lw[j] = lz[j] * psa[j]
  }
  lx0 = numeric(nage)
  for (i in seq_len(nage)) {
    lx0[i] = exp(-m * (i - 1) - spawn_frac * m)
    if (i == nage) {
      lx0[i] = lx0[i] / (1 - exp(-m))
    }
  }
  phie = sum(lx0 * fa)
  bo = ro * phie
  phif = sum(lw * fa)
  kappa = recruitment_kappa(h, rec_type)
  re = if (rec_type == 1) {
    ro * (kappa - phie / phif) / (kappa - 1)
  } else if (rec_type == 2) {
    ro * (1 - log(phie / phif) / log(kappa))
  } else {
    stop(sprintf("Unknown recruitment model %d", rec_type))
  }
  phiq = numeric(ngear)
  for (k in seq_len(ngear)) {
    qa_k = (V[k, ] * wa * oa) / za
    phiq[k] = sum(lz * qa_k)
  }
  ye = re * (fe * phiq)
  list(bo = bo, phie = phie, phif = phif, phiq = phiq, re = re, ye = ye,
       be = re * phif, bi = re * sum(lz * fa), spr = phif / phie)
}

#' Equilibrium point and its yield gradient and Hessian.
#' @export
calc_equilibrium_point = function(fe, ro, h, m, spawn_frac, wa, fa, V, rec_type = 1) {
  f_vec = as.numeric(fe)
  primal = .equilibrium_primal(f_vec, ro, h, m, spawn_frac, wa, fa, V, rec_type)
  tot_yield = function(f) sum(.equilibrium_primal(f, ro, h, m, spawn_frac, wa, fa, V, rec_type)$ye)
  c(primal, list(dye = .num_grad(tot_yield, f_vec),
                 d2ye = .num_hessian(tot_yield, f_vec)))
}

#' MSY-based reference points.
#' @export
calc_reference_points = function(m, mort, log_sel, theta = m$x0[m$layout$theta$range]) {
  nfleet = length(m$ifleet)
  if (nfleet == 0) {
    stop("calc_reference_points requires at least one fishing gear with positive allocation")
  }
  V = matrix(0, nfleet, m$nages)
  ak = numeric(nfleet)
  for (k in seq_len(nfleet)) {
    j = m$ifleet[k]
    V[k, ] = exp(log_sel[[j]][m$ny, ])
    ak[k] = m$data$allocation[j]
  }
  ak = ak / sum(ak)

  ro = exp(theta[1]); h = theta[2]
  m_val = mort$m_bar
  spawn_frac = m$control$misc$spawn_fraction
  rec_type = m$control$misc$rec_type
  wa = m$avg_wt; fa = m$avg_fec

  # Finite-difference derivatives in R limit attainable accuracy to about
  # sqrt(eps) ~ 1e-8, so the Newton tolerance is 1e-7 rather than the 1e-9 used
  # with exact ForwardDiff derivatives in Julia.
  f_lower_msy = 1e-5; f_upper_msy = 300; tol_msy = 1e-7
  msy_residual = function(f) calc_equilibrium_point(f, ro, h, m_val, spawn_frac, wa, fa, V, rec_type)$dye
  msy_jacobian = function(f) calc_equilibrium_point(f, ro, h, m_val, spawn_frac, wa, fa, V, rec_type)$d2ye

  fmsy0 = rep(0.6 * m_val, nfleet)
  fmsy = solve_newton_vector(msy_residual, msy_jacobian, fmsy0,
                             tol = tol_msy, max_iter = 300,
                             lower = rep(f_lower_msy, nfleet),
                             upper = rep(f_upper_msy, nfleet))
  eq_msy = calc_equilibrium_point(fmsy, ro, h, m_val, spawn_frac, wa, fa, V, rec_type)

  fbar = 0.6 * m_val
  fall = fbar * ak
  for (iter in seq_len(300)) {
    eq1 = calc_equilibrium_point(fbar * ak, ro, h, m_val, spawn_frac, wa, fa, V, rec_type)
    tot_ye = sum(eq1$ye)
    lambda = ak / ((if (tot_ye > 0) eq1$ye / tot_ye else ak) + 1e-15)
    fk = fbar * lambda
    eq2 = calc_equilibrium_point(fk, ro, h, m_val, spawn_frac, wa, fa, V, rec_type)
    dYe = sum(eq2$dye)
    d2Ye = sum(lambda * (eq2$d2ye %*% lambda))
    if (abs(dYe) < tol_msy) {
      fall = fk
      break
    }
    step = dYe / d2Ye
    fbar = fbar - step
    if ((f_lower_msy - fbar) * (fbar - f_upper_msy) < 0) {
      fbar = fbar + 0.98 * step
    }
    fall = fbar * lambda
  }

  list(bo = eq_msy$bo, bmsy = eq_msy$be, fmsy = fmsy, fall = fall,
       msy = eq_msy$ye, umsy = sum(eq_msy$ye) / (eq_msy$be + 1e-15),
       spr_msy = eq_msy$spr, re = eq_msy$re, be = eq_msy$be)
}

# ------------------------------------------------------------------
# Phased estimation
# ------------------------------------------------------------------

#' Fit the SCAA model by phased box-constrained L-BFGS-B.
#'
#' @param m A `StockModel`.
#' @param max_phase Last phase to run.
#' @param iterations Optional iteration limit overriding the configuration.
#' @param g_abstol Optional gradient tolerance (passed to L-BFGS-B as `pgtol`).
#' @param verbose Print phase progress.
#' @return List with `x`, `f`, `converged`, `details`, `ref_points`, and
#'   `optim_results`.
#' @export
fit = function(m, max_phase = m$layout$max_phase, iterations = NULL,
               g_abstol = NULL, verbose = TRUE) {
  ec = m$control$estimation
  iterations = if (is.null(iterations)) ec$max_iterations else iterations
  g_abstol = if (is.null(g_abstol)) ec$g_abstol else g_abstol
  x = m$x0
  L = m$layout
  optim_runs = list()
  for (ph in seq_len(max_phase)) {
    is_last = ph == max_phase
    ctx = phase_context(ph, is_last)
    act_idx = active_indices(L, ph)
    if (length(act_idx) == 0) next
    if (verbose) {
      cat(sprintf("--- Starting Phase %d / %d (%d active parameters) ---\n",
                  ph, max_phase, length(act_idx)))
    }
    phase_obj = function(sub_x) {
      full_x = x
      full_x[act_idx] = sub_x
      objective_function(m, full_x, ctx)$f
    }
    ctrl = list(maxit = iterations)
    if (!is.null(g_abstol)) ctrl$pgtol = g_abstol
    res = stats::optim(x[act_idx], phase_obj, method = "L-BFGS-B",
                       lower = L$lb[act_idx], upper = L$ub[act_idx],
                       control = ctrl)
    x[act_idx] = res$par
    optim_runs[[ph]] = res
    if (verbose) {
      cat(sprintf("Phase %d finished. Objective: %.6g, Converged: %s\n",
                  ph, res$value, res$convergence == 0))
    }
  }
  final_ctx = phase_context(max_phase, TRUE)
  final = objective_function(m, x, final_ctx)
  p = unpack(L, x)
  lead = leading_parameters(m, p$theta)
  log_sel = calc_selectivities(m, p$sel_par)
  mort = calc_total_mortality(m, log_sel, p$log_ft_pars, p$log_m_nodes, lead$M, final_ctx)
  # The fitted leading parameters, not the initial ones.
  ref = calc_reference_points(m, mort, log_sel, p$theta)
  converged = if (length(optim_runs) == 0) TRUE else
    all(vapply(optim_runs, function(o) o$convergence == 0, logical(1)))
  list(x = x, f = final$f, converged = converged, details = final,
       ref_points = ref, optim_results = optim_runs)
}

# ------------------------------------------------------------------
# Projection and decision table
# ------------------------------------------------------------------

#' Project one year under a TAC and evaluate decision metrics.
#' @export
project_population = function(m, x, tac, n_sim = 1000, seed = NULL) {
  if (n_sim < 1) stop("n_sim must be at least 1")
  if (!is.null(seed)) set.seed(seed)
  p = unpack(m$layout, x)
  ctx = phase_context(m$layout$max_phase, TRUE)
  lead = leading_parameters(m, p$theta)
  log_sel = calc_selectivities(m, p$sel_par)
  mort = calc_total_mortality(m, log_sel, p$log_ft_pars, p$log_m_nodes, lead$M, ctx)
  pop = calc_numbers_at_age(m, lead, mort, p$log_rec_devs, p$init_log_rec_devs)
  ref = calc_reference_points(m, mort, log_sel, p$theta)

  ny = m$ny; na = m$nages
  sf = m$control$misc$spawn_fraction
  tau = lead$tau
  m_M = mort$m_bar
  SB_nyr = sum(pop$N[ny, ] * exp(-mort$Z[ny, ] * sf) * m$fec[ny, ])

  va_bar = matrix(0, ngear(m), na)
  p_ct = numeric(ngear(m))
  for (k in seq_len(ngear(m))) {
    va_bar[k, ] = exp(log_sel[[k]][ny, ])
    p_ct[k] = m$data$allocation[k] * tac
  }
  p_ft = solve_baranov_f(p_ct, m_M, va_bar, pop$N[ny + 1, ], m$avg_wt)
  p_Z = rep(m_M, na)
  for (k in seq_len(ngear(m))) {
    p_Z = p_Z + p_ft[k] * va_bar[k, ]
  }

  dc = m$control$decision
  age_rows = which(m$ages >= dc$age_floor)
  n_base = pop$N[ny + 1, ]
  sb_surv = exp(-p_Z * sf) * m$avg_fec
  b_age_surv = exp(-mort$M_tot[ny, age_rows]) * m$avg_wt[age_rows]
  eps = dc$epsilon
  counts = list(decline = 0L, lt_bo = integer(2), lt_bmsy = integer(2),
                gt_umsy = integer(3), gt_u_floor = 0L)
  dsb5_sum = 0
  for (sim in seq_len(n_sim)) {
    multiplier = if (tau > 0) exp(stats::rnorm(1, 0, tau)) else 1
    n_proj = n_base
    n_proj[1] = n_base[1] * multiplier
    sb = sum(n_proj * sb_surv)
    b_age = sum(n_proj[age_rows] * b_age_surv)
    u = tac / (sb + eps)
    u_age = tac / (b_age + eps)
    counts$decline = counts$decline + (sb < SB_nyr)
    for (i in seq_along(dc$sb_bo_thresholds)) {
      counts$lt_bo[i] = counts$lt_bo[i] + (sb < dc$sb_bo_thresholds[i] * ref$bo)
    }
    for (i in seq_along(dc$sb_bmsy_thresholds)) {
      counts$lt_bmsy[i] = counts$lt_bmsy[i] + (sb < dc$sb_bmsy_thresholds[i] * ref$bmsy)
    }
    for (i in seq_along(dc$u_umsy_thresholds)) {
      counts$gt_umsy[i] = counts$gt_umsy[i] + (u > dc$u_umsy_thresholds[i] * ref$umsy + eps)
    }
    counts$gt_u_floor = counts$gt_u_floor + (u_age > dc$age3_exploitation_limit)
    dsb5_sum = dsb5_sum + log(sb / (SB_nyr + eps))
  }
  list(tac = tac, p_sb_decline = counts$decline / n_sim,
       p_sb_lt_bo_1 = counts$lt_bo[1] / n_sim,
       p_sb_lt_bo_2 = counts$lt_bo[2] / n_sim,
       p_sb_lt_bmsy_1 = counts$lt_bmsy[1] / n_sim,
       p_sb_lt_bmsy_2 = counts$lt_bmsy[2] / n_sim,
       p_u_gt_umsy_1 = counts$gt_umsy[1] / n_sim,
       p_u_gt_umsy_2 = counts$gt_umsy[2] / n_sim,
       p_u_gt_umsy_3 = counts$gt_umsy[3] / n_sim,
       p_u_age_gt_limit = counts$gt_u_floor / n_sim,
       dsb5_rate = dsb5_sum / n_sim)
}

#' Evaluate the decision table across configured TAC options.
#' @export
decision_table = function(m, x, n_sim = 1000, seed = NULL) {
  lapply(m$projection$tac, function(tac) project_population(m, x, tac, n_sim = n_sim, seed = seed))
}

# ------------------------------------------------------------------
# Reporting
# ------------------------------------------------------------------

#' Write a structured text diagnostic report.
#' @export
write_report = function(io_or_path, m, x) {
  con = if (is.character(io_or_path)) {
    # Same lakehouse-namespace resolution as the other writers.
    path = resolve_output_path(io_or_path)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    file(path, open = "wt")
  } else {
    io_or_path
  }
  on.exit(if (is.character(io_or_path)) close(con))
  p = unpack(m$layout, x)
  lead = leading_parameters(m, p$theta)
  ctx = phase_context(m$layout$max_phase, TRUE)
  mort = calc_total_mortality(m, calc_selectivities(m, p$sel_par), p$log_ft_pars,
                              p$log_m_nodes, lead$M, ctx)
  # The fitted leading parameters, not the initial ones.
  ref = calc_reference_points(m, mort, calc_selectivities(m, p$sel_par), p$theta)
  cat("TethysPop SCAA report\n", file = con)
  cat(sprintf("Years: %d-%d\n", m$syr, m$nyr), file = con)
  cat(sprintf("Ages: %d-%d\n", m$sage, m$nage), file = con)
  cat(sprintf("R0: %.6g\n", lead$ro), file = con)
  cat(sprintf("h: %.6g\n", lead$h), file = con)
  cat(sprintf("M: %.6g\n", lead$M), file = con)
  cat(sprintf("B0: %.6g\n", ref$bo), file = con)
  cat(sprintf("BMSY: %.6g\n", ref$bmsy), file = con)
  cat(sprintf("FMSY: %s\n", paste(sprintf("%.6g", ref$fmsy), collapse = ", ")), file = con)
  cat(sprintf("UMSY: %.6g\n", ref$umsy), file = con)
  invisible(NULL)
}
