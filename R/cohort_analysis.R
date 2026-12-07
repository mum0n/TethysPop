# cohort_analysis.R
# Virtual population analysis and Pope's cohort analysis.
#
# Backward cohort reconstruction from catch-at-age, with terminal fishing
# mortality conditioning, optional adult-ratio plus-group rules, exact
# Baranov inversion, and ADAPT survey calibration.

# Expand natural mortality to an age x year matrix.
.expand_M = function(M, na, ny) {
  if (is.matrix(M)) {
    if (!identical(dim(M), c(na, ny))) {
      stop(sprintf("M matrix size must match catches (%d x %d)", na, ny))
    }
    return(matrix(as.numeric(M), na, ny))
  }
  if (is.numeric(M) && length(M) == 1L) {
    return(matrix(as.numeric(M), na, ny))
  }
  if (is.numeric(M) && length(M) == na) {
    return(matrix(rep(as.numeric(M), ny), na, ny))
  }
  stop("Unsupported format for natural mortality M")
}

# Annual spawning abundance from a numbers-at-age matrix.
.spawning_abundance = function(N, weight_at_age = NULL, maturity = NULL) {
  na = nrow(N)
  wa = if (is.null(weight_at_age)) rep(1, na) else as.numeric(weight_at_age)
  ma = if (is.null(maturity)) rep(1, na) else as.numeric(maturity)
  if (length(wa) != na) {
    stop(sprintf("weight_at_age must have %d elements", na))
  }
  if (length(ma) != na) {
    stop(sprintf("maturity must have %d elements", na))
  }
  as.numeric(crossprod(wa * ma, N))
}

# Baranov-predicted catches from N and F.
.baranov_catch = function(N, F, M) {
  Z = F + M
  pred = matrix(0, nrow(N), ncol(N))
  idx = Z > 0
  pred[idx] = (F[idx] / Z[idx]) * (1 - exp(-Z[idx])) * N[idx]
  pred
}

#' Pope's cohort analysis.
#'
#' @param catches Catch-at-age matrix (ages x years).
#' @param M Natural mortality: scalar, age vector, or age x year matrix.
#' @param terminal_f Terminal-year fishing mortality by age.
#' @param plus_group_f Optional plus-group F: scalar or year vector.
#' @param plus_group_age Plus-group row index.
#' @param gamma Optional adult-ratio scaling for plus-group mortality.
#' @param preceding_ages_count Number of preceding ages averaged under gamma.
#' @param weight_at_age Optional weight at age for spawning biomass.
#' @param maturity Optional maturity at age for spawning biomass.
#' @return List with `N`, `F`, `biomass_total`, `biomass_ssb`, and `catch_pred`.
#' @export
popes_cohort_analysis = function(catches, M, terminal_f, plus_group_f = NULL,
                                 plus_group_age = nrow(catches), gamma = NULL,
                                 preceding_ages_count = 2,
                                 weight_at_age = NULL, maturity = NULL) {
  catches = as.matrix(catches)
  na = nrow(catches)
  ny = ncol(catches)
  if (length(terminal_f) != na) {
    stop(sprintf("terminal_f length must match number of ages (%d)", na))
  }
  if (plus_group_age < 1L || plus_group_age > na) {
    stop("plus_group_age must index a row of catches")
  }
  M_mat = .expand_M(M, na, ny)
  N = matrix(0, na, ny)
  F = matrix(0, na, ny)

  F[, ny] = as.numeric(terminal_f)
  for (a in seq_len(na)) {
    fa = F[a, ny]
    za = fa + M_mat[a, ny]
    N[a, ny] = if (fa > 0) catches[a, ny] / ((fa / za) * (1 - exp(-za))) else 0
  }

  if (is.null(gamma)) {
    f_plus = if (is.null(plus_group_f)) {
      rep(terminal_f[plus_group_age], ny)
    } else if (length(plus_group_f) == 1L) {
      rep(as.numeric(plus_group_f), ny)
    } else {
      as.numeric(plus_group_f)
    }
    if (length(f_plus) != ny) {
      stop(sprintf("plus_group_f must have length 1 or %d", ny))
    }
    if (ny > 1L) {
      for (t in seq_len(ny - 1L)) {
        F[plus_group_age, t] = f_plus[t]
        fa = f_plus[t]
        ma = M_mat[plus_group_age, t]
        za = fa + ma
        if (fa > 0) {
          N[plus_group_age, t] = catches[plus_group_age, t] /
            ((fa / za) * (1 - exp(-za)))
        }
      }
    }
  }

  if (!is.null(gamma)) {
    gamma_val = as.numeric(gamma)
    k_ages = max(1L, as.integer(preceding_ages_count))
    for (t in rev(seq_len(ny - 1L))) {
      if (plus_group_age > 1L) {
        for (a in rev(seq_len(plus_group_age - 1L))) {
          m_at = M_mat[a, t]
          N[a, t] = N[a + 1L, t + 1L] * exp(m_at) +
            catches[a, t] * exp(0.5 * m_at)
          F[a, t] = if (N[a, t] > 0 && N[a + 1L, t + 1L] > 0) {
            max(0, log(N[a, t] / N[a + 1L, t + 1L]) - m_at)
          } else {
            0
          }
        }
      }
      ref_start = max(1L, plus_group_age - k_ages)
      ref_end = plus_group_age - 1L
      f_ref = mean(F[ref_start:ref_end, t])
      f_plus_t = gamma_val * f_ref
      F[plus_group_age, t] = f_plus_t
      ma_plus = M_mat[plus_group_age, t]
      za_plus = f_plus_t + ma_plus
      if (f_plus_t > 0) {
        N[plus_group_age, t] = catches[plus_group_age, t] /
          ((f_plus_t / za_plus) * (1 - exp(-za_plus)))
      }
    }
  } else if (plus_group_age > 1L) {
    for (a in rev(seq_len(plus_group_age - 1L))) {
      for (t in rev(seq_len(ny - 1L))) {
        m_at = M_mat[a, t]
        N[a, t] = N[a + 1L, t + 1L] * exp(m_at) +
          catches[a, t] * exp(0.5 * m_at)
        F[a, t] = if (N[a, t] > 0 && N[a + 1L, t + 1L] > 0) {
          max(0, log(N[a, t] / N[a + 1L, t + 1L]) - m_at)
        } else {
          0
        }
      }
    }
  }

  catch_pred = .baranov_catch(N, F, M_mat)
  list(
    N = N,
    F = F,
    biomass_total = as.numeric(colSums(N)),
    biomass_ssb = .spawning_abundance(N, weight_at_age, maturity),
    catch_pred = catch_pred
  )
}

#' Exact Baranov virtual population analysis.
#'
#' @inheritParams popes_cohort_analysis
#' @param tol Root tolerance for the Baranov inversion.
#' @return List with `N`, `F`, `biomass_total`, `biomass_ssb`, and `catch_pred`.
#' @export
standard_vpa = function(catches, M, terminal_f, tol = 1e-8,
                        plus_group_age = nrow(catches), gamma = NULL,
                        preceding_ages_count = 2, weight_at_age = NULL,
                        maturity = NULL) {
  catches = as.matrix(catches)
  na = nrow(catches)
  ny = ncol(catches)
  if (length(terminal_f) != na) {
    stop(sprintf("terminal_f length must match number of ages (%d)", na))
  }
  M_mat = .expand_M(M, na, ny)
  N = matrix(0, na, ny)
  F = matrix(0, na, ny)

  F[, ny] = as.numeric(terminal_f)
  for (a in seq_len(na)) {
    fa = F[a, ny]
    za = fa + M_mat[a, ny]
    if (fa > 0) {
      N[a, ny] = catches[a, ny] / ((fa / za) * (1 - exp(-za)))
    }
  }

  if (is.null(gamma)) {
    if (ny > 1L) {
      for (t in seq_len(ny - 1L)) {
        F[plus_group_age, t] = terminal_f[plus_group_age]
        fa = terminal_f[plus_group_age]
        za = fa + M_mat[plus_group_age, t]
        if (fa > 0) {
          N[plus_group_age, t] = catches[plus_group_age, t] /
            ((fa / za) * (1 - exp(-za)))
        }
      }
    }
    if (plus_group_age > 1L) {
      for (a in rev(seq_len(plus_group_age - 1L))) {
        for (t in rev(seq_len(ny - 1L))) {
          n_next = N[a + 1L, t + 1L]
          c_val = catches[a, t]
          m_val = M_mat[a, t]
          if (n_next <= 0) {
            N[a, t] = 0
            F[a, t] = 0
            next
          }
          if (c_val <= 0) {
            N[a, t] = n_next * exp(m_val)
            F[a, t] = 0
            next
          }
          target_ratio = c_val / n_next
          f_guess = log((n_next * exp(m_val) + c_val * exp(0.5 * m_val)) / n_next) - m_val
          residual = function(f) {
            z = f + m_val
            ez = exp(-z)
            (f / z) * ((1 - ez) / ez) - target_ratio
          }
          f_cur = solve_scalar_root(residual, max(0.01, f_guess),
                                    lower = 0, upper = 20, tol = tol)
          F[a, t] = f_cur
          z_final = f_cur + m_val
          N[a, t] = catches[a, t] / ((f_cur / z_final) * (1 - exp(-z_final)))
        }
      }
    }
  } else {
    gamma_val = as.numeric(gamma)
    k_ages = max(1L, as.integer(preceding_ages_count))
    for (t in rev(seq_len(ny - 1L))) {
      if (plus_group_age > 1L) {
        for (a in rev(seq_len(plus_group_age - 1L))) {
          n_next = N[a + 1L, t + 1L]
          c_val = catches[a, t]
          m_val = M_mat[a, t]
          if (n_next <= 0) {
            N[a, t] = 0
            F[a, t] = 0
            next
          }
          if (c_val <= 0) {
            N[a, t] = n_next * exp(m_val)
            F[a, t] = 0
            next
          }
          target_ratio = c_val / n_next
          f_guess = log((n_next * exp(m_val) + c_val * exp(0.5 * m_val)) / n_next) - m_val
          residual = function(f) {
            z = f + m_val
            ez = exp(-z)
            (f / z) * ((1 - ez) / ez) - target_ratio
          }
          f_cur = solve_scalar_root(residual, max(0.01, f_guess),
                                    lower = 0, upper = 20, tol = tol)
          F[a, t] = f_cur
          z_final = f_cur + m_val
          N[a, t] = catches[a, t] / ((f_cur / z_final) * (1 - exp(-z_final)))
        }
      }
      ref_start = max(1L, plus_group_age - k_ages)
      ref_end = plus_group_age - 1L
      f_ref = mean(F[ref_start:ref_end, t])
      f_plus_t = gamma_val * f_ref
      F[plus_group_age, t] = f_plus_t
      ma_plus = M_mat[plus_group_age, t]
      za_plus = f_plus_t + ma_plus
      if (f_plus_t > 0) {
        N[plus_group_age, t] = catches[plus_group_age, t] /
          ((f_plus_t / za_plus) * (1 - exp(-za_plus)))
      }
    }
  }

  catch_pred = .baranov_catch(N, F, M_mat)
  list(
    N = N,
    F = F,
    biomass_total = as.numeric(colSums(N)),
    biomass_ssb = .spawning_abundance(N, weight_at_age, maturity),
    catch_pred = catch_pred
  )
}

#' ADAPT calibration of virtual population analysis.
#'
#' Terminal fishing mortalities are estimated on the log scale by BFGS,
#' with survey catchability concentrated analytically.
#'
#' @param catches Catch-at-age matrix.
#' @param survey_index Survey index matrix with the same dimensions.
#' @param M Natural mortality.
#' @param survey_ages Age rows included in the calibration.
#' @param init_terminal_f Initial terminal F vector.
#' @param method `"pope"` or `"standard"` reconstruction.
#' @return List with `vpa`, `q`, `residuals`, `terminal_f`, `terminal_n`,
#'   `ssq`, `converged`, `iterations`, and `residual_variance`.
#' @export
adapt_vpa = function(catches, survey_index, M, survey_ages = seq_len(nrow(catches)),
                     init_terminal_f = rep(0.3, nrow(catches)), method = "pope") {
  catches = as.matrix(catches)
  survey_index = as.matrix(survey_index)
  na = nrow(catches)
  ny = ncol(catches)
  if (!identical(dim(survey_index), c(na, ny))) {
    stop("catches and survey_index dimensions must match")
  }
  if (length(init_terminal_f) != na) {
    stop(sprintf("init_terminal_f length must equal number of ages (%d)", na))
  }
  if (!(method %in% c("pope", "standard"))) {
    stop("method must be 'pope' or 'standard'")
  }

  reconstruct = function(ft) {
    if (method == "pope") {
      popes_cohort_analysis(catches, M, terminal_f = ft)
    } else {
      standard_vpa(catches, M, terminal_f = ft)
    }
  }

  objective = function(log_ft) {
    ft = exp(log_ft)
    N_curr = reconstruct(ft)$N
    ssq = 0
    for (a in survey_ages) {
      diffs = numeric(0)
      for (t in seq_len(ny)) {
        s_val = survey_index[a, t]
        if (is.finite(s_val) && s_val > 0 && N_curr[a, t] > 0) {
          diffs = c(diffs, log(s_val) - log(N_curr[a, t]))
        }
      }
      if (length(diffs) > 0) {
        ssq = ssq + sum((diffs - mean(diffs))^2)
      }
    }
    ssq
  }

  x0 = log(pmax(1e-4, init_terminal_f))
  opt = stats::optim(x0, objective, method = "BFGS",
                     control = list(maxit = 300, reltol = 1e-8))
  best_ft = exp(opt$par)
  final_vpa = reconstruct(best_ft)

  q_vec = numeric(na)
  res_mat = matrix(NaN, na, ny)
  for (a in survey_ages) {
    diffs = numeric(0)
    for (t in seq_len(ny)) {
      s_val = survey_index[a, t]
      if (is.finite(s_val) && s_val > 0 && final_vpa$N[a, t] > 0) {
        diffs = c(diffs, log(s_val) - log(final_vpa$N[a, t]))
      }
    }
    if (length(diffs) > 0) {
      q_vec[a] = exp(mean(diffs))
      for (t in seq_len(ny)) {
        s_val = survey_index[a, t]
        if (is.finite(s_val) && s_val > 0 && final_vpa$N[a, t] > 0) {
          res_mat[a, t] = log(s_val) - log(q_vec[a] * final_vpa$N[a, t])
        }
      }
    }
  }
  fin_res = res_mat[is.finite(res_mat)]

  list(
    vpa = final_vpa,
    q = q_vec,
    residuals = res_mat,
    terminal_f = best_ft,
    terminal_n = final_vpa$N[, ny],
    ssq = opt$value,
    converged = opt$convergence == 0,
    iterations = opt$counts[["function"]],
    residual_variance = if (length(fin_res) > 1) sum(fin_res^2) / (length(fin_res) - 1) else 0
  )
}
