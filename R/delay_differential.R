# delay_differential.R
# Multi-stage continuous delay differential equations with impulsive
# removals and cubic Hermite history interpolation.

#' Construct a multi-stage DDE configuration.
#'
#' @param num_stages Number of stages.
#' @param lags Maternal developmental lags in years.
#' @param k_carrying_capacity Per-stage carrying capacity.
#' @param natural_mortality Per-stage baseline mortality.
#' @param density_mortality Per-stage habitat-crowding mortality.
#' @param transition_rates Per-stage moult transition rates.
#' @param reproduction_weights_m Male recruitment weights across lags.
#' @param reproduction_weights_f Female recruitment weights across lags.
#' @return Named list with class `"DdeModelConfig"`.
#' @export
DdeModelConfig = function(num_stages, lags, k_carrying_capacity,
                          natural_mortality, density_mortality,
                          transition_rates, reproduction_weights_m,
                          reproduction_weights_f) {
  n = as.integer(num_stages)
  if (n < 2L) {
    stop("num_stages must be at least 2")
  }
  if (length(k_carrying_capacity) != n || length(natural_mortality) != n ||
      length(density_mortality) != n) {
    stop(sprintf("k_carrying_capacity, natural_mortality, and density_mortality must have %d entries", n))
  }
  if (any(k_carrying_capacity <= 0)) {
    stop("k_carrying_capacity must be strictly positive")
  }
  if (any(natural_mortality < 0) || any(density_mortality < 0)) {
    stop("mortality values must be non-negative")
  }
  structure(list(
    num_stages = n,
    lags = as.numeric(lags),
    k_carrying_capacity = as.numeric(k_carrying_capacity),
    natural_mortality = as.numeric(natural_mortality),
    density_mortality = as.numeric(density_mortality),
    transition_rates = as.numeric(transition_rates),
    reproduction_weights_m = as.numeric(reproduction_weights_m),
    reproduction_weights_f = as.numeric(reproduction_weights_f)
  ), class = "DdeModelConfig")
}

#' Instantaneous DDE derivatives.
#'
#' @param u Current dimensionless state.
#' @param u_lag_1 State one year earlier.
#' @param u_lag_mat Mature-female state at each maternal lag.
#' @param cfg A `DdeModelConfig` object.
#' @param habitat_scalar Normalized viable habitat by stage.
#' @return Numeric derivative vector.
#' @export
dde_derivatives = function(u, u_lag_1, u_lag_mat, cfg,
                           habitat_scalar = rep(1, cfg$num_stages)) {
  n = cfg$num_stages
  if (length(u) != n || length(u_lag_1) != n ||
      length(habitat_scalar) != n) {
    stop(sprintf("u, u_lag_1, and habitat_scalar must have %d entries", n))
  }
  if (length(u_lag_mat) != length(cfg$lags)) {
    stop("u_lag_mat must have one entry per maternal lag")
  }
  K = cfg$k_carrying_capacity
  d = cfg$natural_mortality
  d2 = cfg$density_mortality
  v = cfg$transition_rates
  b5 = cfg$reproduction_weights_m
  b6 = cfg$reproduction_weights_f
  if (length(v) < n - 2L) {
    stop("transition_rates is too short for the number of stages")
  }

  h_val = pmax(1e-4, habitat_scalar)
  dr = d * u + (d2 * u^2) / h_val

  inflow = v[seq_len(n - 2L)] * u_lag_1[2:(n - 1L)]
  outflow = v[seq_len(n - 2L)] * u[2:(n - 1L)]

  rec_m = sum(b5 * u_lag_mat) * (K[6] / K[5])
  rec_f = sum(b6 * u_lag_mat)

  du = numeric(n)
  du[1] = inflow[1] * (K[2] / K[1]) - dr[1]
  # R evaluates 2:0 as c(2, 1, 0); Julia's 2:0 is empty.
  if (n > 3L) {
    for (s in 2:(n - 2L)) {
      du[s] = inflow[s] * (K[s + 1L] / K[s]) - outflow[s - 1L] - dr[s]
    }
  }
  du[n - 1L] = rec_m - outflow[n - 2L] - dr[n - 1L]
  du[n] = rec_f - dr[n]
  du
}

# Cubic Hermite interpolation of a lagged state history.
.hermite_interpolate = function(t_target, times, states, derivatives, u_init,
                               idx_upper) {
  if (t_target <= times[1] || idx_upper <= 1L) {
    return(as.numeric(u_init))
  }
  i0 = idx_upper - 1L
  i1 = idx_upper
  t0 = times[i0]
  t1 = times[i1]
  h = t1 - t0
  if (h <= 1e-12) {
    return(as.numeric(states[i0, ]))
  }
  s = (t_target - t0) / h
  s = min(1, max(0, s))
  s2 = s * s
  s3 = s2 * s
  h00 = 2 * s3 - 3 * s2 + 1
  h10 = (s3 - 2 * s2 + s) * h
  h01 = -2 * s3 + 3 * s2
  h11 = (s3 - s2) * h
  as.numeric(h00 * states[i0, ] + h10 * derivatives[i0, ] +
               h01 * states[i1, ] + h11 * derivatives[i1, ])
}

#' Simulate the multi-stage DDE system.
#'
#' @param cfg A `DdeModelConfig` object.
#' @param tspan Two-element time span.
#' @param dt Integration step.
#' @param removals_times Times of impulsive removals.
#' @param removals_amount Removals in stage-1 abundance units.
#' @return List with `time`, `states` (physical units), and `stage_names`.
#' @export
simulate_dde_system = function(cfg, tspan, dt = 1 / 12,
                               removals_times = numeric(0),
                               removals_amount = numeric(0)) {
  if (length(tspan) != 2L || tspan[2] <= tspan[1]) {
    stop("tspan must be a two-element increasing interval")
  }
  if (!is.finite(dt) || dt <= 0) {
    stop("dt must be strictly positive")
  }
  if (length(removals_times) != length(removals_amount)) {
    stop("removals_times and removals_amount must have equal length")
  }
  times = seq(tspan[1], tspan[2], by = dt)
  nt = length(times)
  n = cfg$num_stages
  K = cfg$k_carrying_capacity
  states = matrix(0, nt, n)
  derivs = matrix(0, nt, n)
  u_init = rep(1, n)
  states[1, ] = u_init
  derivs[1, ] = dde_derivatives(u_init, u_init, rep(u_init[6], length(cfg$lags)), cfg)

  for (i in seq_len(nt - 1L)) {
    t_curr = times[i]
    u_curr = states[i, ]

    t_lag1 = t_curr - 1
    if (t_lag1 <= times[1]) {
      u_lag1 = u_init
    } else {
      idx = findInterval(t_lag1, times[1:i])
      idx_upper = min(i, idx + 1L)
      u_lag1 = .hermite_interpolate(t_lag1, times, states, derivs, u_init, idx_upper)
    }

    u_lag_mat = numeric(length(cfg$lags))
    for (k in seq_along(cfg$lags)) {
      t_lag_k = t_curr - cfg$lags[k]
      if (t_lag_k <= times[1]) {
        u_lag_mat[k] = u_init[6]
      } else {
        idx_k = findInterval(t_lag_k, times[1:i])
        idx_upper_k = min(i, idx_k + 1L)
        u_interp_k = .hermite_interpolate(t_lag_k, times, states, derivs,
                                          u_init, idx_upper_k)
        u_lag_mat[k] = u_interp_k[6]
      }
    }

    du = dde_derivatives(u_curr, u_lag1, u_lag_mat, cfg)
    derivs[i, ] = du
    u_next = pmax(1e-6, u_curr + dt * du)

    for (r_idx in seq_along(removals_times)) {
      r_time = removals_times[r_idx]
      if (t_curr <= r_time && r_time < t_curr + dt) {
        u_next[1] = max(1e-6, u_next[1] - removals_amount[r_idx] / K[1])
      }
    }
    states[i + 1L, ] = u_next
  }

  t_last = times[nt]
  t_lag1_end = t_last - 1
  u_lag1_end = if (t_lag1_end <= times[1]) u_init else
    .hermite_interpolate(t_lag1_end, times, states, derivs, u_init,
                         min(nt, findInterval(t_lag1_end, times) + 1L))
  u_lag_mat_end = numeric(length(cfg$lags))
  for (k in seq_along(cfg$lags)) {
    t_lag_k = t_last - cfg$lags[k]
    u_lag_mat_end[k] = if (t_lag_k <= times[1]) u_init[6] else
      .hermite_interpolate(t_lag_k, times, states, derivs, u_init,
                           min(nt, findInterval(t_lag_k, times) + 1L))[6]
  }
  derivs[nt, ] = dde_derivatives(states[nt, ], u_lag1_end, u_lag_mat_end, cfg)

  states_phys = sweep(states, 2L, K, `*`)
  list(time = times, states = states_phys,
       stage_names = c("M0", "M1", "M2", "M3", "M4", "f_mat")[seq_len(n)])
}
