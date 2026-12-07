# per_recruit.R
# Yield- and spawning-biomass-per-recruit analysis with reference-point
# root finding.
#
# Deterministic per-recruit quantities are computed once by closed-form
# Baranov sums and solved with stats::uniroot / stats::optimize.

#' Per-recruit trajectory.
#'
#' @param weight Weight at age.
#' @param maturity Maturity at age.
#' @param selectivity Gear vulnerability at age.
#' @param natural_mortality Natural mortality at age.
#' @param fishing_mortality_input Reference F at age.
#' @param f_mult Fishing multiplier.
#' @param plus_group Whether the last age is a plus group.
#' @param ages Integer ages (used for length checks and ordering).
#' @return List with `N`, `Z`, and `C`.
#' @export
per_recruit_trajectory = function(ages, weight, maturity, selectivity,
                                  natural_mortality, fishing_mortality_input,
                                  f_mult = 1, plus_group = TRUE) {
  n = length(ages)
  if (length(weight) != n || length(maturity) != n ||
      length(selectivity) != n || length(natural_mortality) != n ||
      length(fishing_mortality_input) != n) {
    stop("all per-recruit schedule vectors must have the same length as ages")
  }
  if (!is.finite(f_mult) || f_mult < 0) {
    stop("f_mult must be non-negative and finite")
  }
  N = numeric(n)
  Z = numeric(n)
  C = numeric(n)
  F = f_mult * fishing_mortality_input * selectivity
  N[1] = 1
  Z[1] = natural_mortality[1] + F[1]
  C[1] = if (Z[1] > 0) (F[1] / Z[1]) * (1 - exp(-Z[1])) * N[1] else 0
  if (n > 1L) {
    for (a in 2:n) {
      N[a] = N[a - 1L] * exp(-Z[a - 1L])
      Z[a] = natural_mortality[a] + F[a]
      if (plus_group && a == n && Z[n] > 0) {
        N[n] = N[n] / (1 - exp(-Z[n]))
      }
      C[a] = if (Z[a] > 0) (F[a] / Z[a]) * (1 - exp(-Z[a])) * N[a] else 0
    }
  }
  list(N = N, Z = Z, C = C)
}

#' Yield per recruit.
#' @export
yield_per_recruit = function(ages, weight, maturity, selectivity,
                             natural_mortality, fishing_mortality_input,
                             f_mult = 1, plus_group = TRUE) {
  tr = per_recruit_trajectory(ages, weight, maturity, selectivity,
                             natural_mortality, fishing_mortality_input,
                             f_mult, plus_group)
  sum(tr$C * weight)
}

#' Spawning biomass per recruit.
#'
#' @param spawn_fraction Fraction of annual mortality before spawning.
#' @inheritParams yield_per_recruit
#' @export
spawn_biomass_per_recruit = function(ages, weight, maturity, selectivity,
                                    natural_mortality, fishing_mortality_input,
                                    f_mult = 0, plus_group = TRUE,
                                    spawn_fraction = 0) {
  tr = per_recruit_trajectory(ages, weight, maturity, selectivity,
                             natural_mortality, fishing_mortality_input,
                             f_mult, plus_group)
  sum(maturity * weight * tr$N * exp(-tr$Z * spawn_fraction))
}

#' Aggregate numerical exploitation fraction.
#' @inheritParams yield_per_recruit
#' @export
exploitation_rate = function(ages, weight, maturity, selectivity,
                             natural_mortality, fishing_mortality_input,
                             f_mult = 1, plus_group = TRUE) {
  tr = per_recruit_trajectory(ages, weight, maturity, selectivity,
                             natural_mortality, fishing_mortality_input,
                             f_mult, plus_group)
  stock = sum(tr$N)
  if (stock > 0) sum(tr$C) / stock else 0
}

#' Fishing multiplier giving a target percentage of unfished SPR.
#'
#' @param percent Target percentage (default 40).
#' @inheritParams yield_per_recruit
#' @param lower,upper Search bracket.
#' @export
f_percent_spawning = function(ages, weight, maturity, selectivity,
                              natural_mortality, fishing_mortality_input,
                              percent = 40, plus_group = TRUE,
                              spawn_fraction = 0, lower = 0, upper = 10) {
  if (!(percent > 0 && percent <= 100)) {
    stop(sprintf("percent must be in (0, 100], got %g", percent))
  }
  target = (percent / 100) * spawn_biomass_per_recruit(
    ages, weight, maturity, selectivity, natural_mortality,
    fishing_mortality_input, 0, plus_group, spawn_fraction)
  residual = function(f) {
    spawn_biomass_per_recruit(ages, weight, maturity, selectivity,
                              natural_mortality, fishing_mortality_input,
                              f, plus_group, spawn_fraction) - target
  }
  stats::uniroot(residual, interval = c(lower, upper), tol = 1e-8)$root
}

#' Fishing multiplier maximizing yield per recruit (F_max).
#' @inheritParams yield_per_recruit
#' @param lower,upper Search bracket.
#' @export
f_msy_proxy = function(ages, weight, maturity, selectivity,
                       natural_mortality, fishing_mortality_input,
                       plus_group = TRUE, lower = 0, upper = 10) {
  objective = function(f) {
    -yield_per_recruit(ages, weight, maturity, selectivity,
                       natural_mortality, fishing_mortality_input, f, plus_group)
  }
  stats::optimize(objective, interval = c(lower, upper), tol = 1e-8)$minimum
}

#' Complete per-recruit summary.
#'
#' @inheritParams yield_per_recruit
#' @param percent Target SPR percentage.
#' @return List with `yield_per_recruit`, `spawn_biomass_per_recruit`,
#'   `exploitation_rate`, `f_threshold_spawning`, and `f_max_yield`.
#' @export
per_recruit_result = function(ages, weight, maturity, selectivity,
                              natural_mortality, fishing_mortality_input,
                              f_mult = 1, plus_group = TRUE,
                              spawn_fraction = 0, percent = 40) {
  list(
    yield_per_recruit = yield_per_recruit(ages, weight, maturity, selectivity,
      natural_mortality, fishing_mortality_input, f_mult, plus_group),
    spawn_biomass_per_recruit = spawn_biomass_per_recruit(ages, weight,
      maturity, selectivity, natural_mortality, fishing_mortality_input,
      f_mult, plus_group, spawn_fraction),
    exploitation_rate = exploitation_rate(ages, weight, maturity, selectivity,
      natural_mortality, fishing_mortality_input, f_mult, plus_group),
    f_threshold_spawning = f_percent_spawning(ages, weight, maturity,
      selectivity, natural_mortality, fishing_mortality_input, percent,
      plus_group, spawn_fraction),
    f_max_yield = f_msy_proxy(ages, weight, maturity, selectivity,
      natural_mortality, fishing_mortality_input, plus_group)
  )
}
