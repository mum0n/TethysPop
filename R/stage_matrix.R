# stage_matrix.R
# Stage-classified (Lefkovitch / Leslie) matrix demography.
#
# The projection matrix is built once and consumed by the deterministic
# projection and every demographic summary, matching the Julia design.

# Dominant eigenvalue of a square matrix.
.dominant_eigenvalue = function(A) {
  ev = eigen(A, only.values = TRUE)$values
  Re(ev[which.max(Mod(ev))])
}

#' Build a Lefkovitch projection matrix.
#'
#' @param fertility Per-capita fertility by stage (first row).
#' @param survival Within-stage survival.
#' @param retention Probability of staying in a stage given survival.
#' @param transition Probability of advancing one stage given survival.
#' @return Square projection matrix.
#' @export
build_projection_matrix = function(fertility, survival, retention, transition) {
  n = length(fertility)
  if (n < 2L) {
    stop("at least two stages are required")
  }
  if (length(survival) != n || length(retention) != n || length(transition) != n) {
    stop("fertility, survival, retention, and transition must have equal length")
  }
  if (any(retention + transition > 1 + 1e-12)) {
    stop("retention + transition must not exceed 1 for any stage")
  }
  A = matrix(0, n, n)
  A[1, ] = as.numeric(fertility)
  for (k in seq_len(n)) {
    A[k, k] = A[k, k] + survival[k] * retention[k]
    if (k < n) {
      A[k + 1L, k] = survival[k] * transition[k]
    }
  }
  A
}

#' Project a stage-classified population.
#'
#' @param A Optional projection matrix; built from the other arguments when NULL.
#' @inheritParams build_projection_matrix
#' @param stage_weights Biomass per individual by stage.
#' @param maturity Fractional maturity by stage.
#' @param initial_abundance Starting stage abundances.
#' @param n_years Number of projection steps.
#' @return List with `abundance`, `biomass`, `spawning_biomass`,
#'   `projection_matrix`, and `growth_rate`.
#' @export
project_stage_matrix = function(n_years, initial_abundance, stage_weights,
                                maturity, A = NULL, fertility = NULL,
                                survival = NULL, retention = NULL,
                                transition = NULL) {
  if (is.null(A)) {
    A = build_projection_matrix(fertility, survival, retention, transition)
  }
  A = as.matrix(A)
  n = nrow(A)
  if (ncol(A) != n) {
    stop("projection matrix must be square")
  }
  if (length(initial_abundance) != n) {
    stop(sprintf("initial_abundance must have %d elements", n))
  }
  if (length(stage_weights) != n || length(maturity) != n) {
    stop(sprintf("stage_weights and maturity must have %d elements", n))
  }
  if (n_years < 1L) {
    stop("n_years must be at least 1")
  }
  N = matrix(0, n, n_years + 1L)
  N[, 1] = as.numeric(initial_abundance)
  for (t in seq_len(n_years)) {
    N[, t + 1L] = A %*% N[, t]
  }
  biomass = as.numeric(crossprod(stage_weights, N))
  spawning = as.numeric(crossprod(stage_weights * maturity, N))
  list(
    abundance = N,
    biomass = biomass,
    spawning_biomass = spawning,
    projection_matrix = A,
    growth_rate = .dominant_eigenvalue(A)
  )
}

#' Net reproductive rate R0.
#'
#' @param A Projection matrix.
#' @return Scalar R0.
#' @export
net_reproductive_rate = function(A) {
  A = as.matrix(A)
  n = nrow(A)
  if (ncol(A) != n) {
    stop("net_reproductive_rate requires a square matrix")
  }
  if (n < 2L) {
    stop("net_reproductive_rate requires at least two stages")
  }
  f = A[1, ]
  T_mat = A
  T_mat[1, ] = 0
  entry = c(1, rep(0, n - 1L))
  residency = solve(diag(n) - T_mat, entry)
  as.numeric(sum(f * residency))
}

#' Generation time.
#'
#' @param A Projection matrix.
#' @return Scalar generation time.
#' @export
generation_time = function(A) {
  r0 = net_reproductive_rate(A)
  lambda = .dominant_eigenvalue(A)
  if (!(r0 > 0 && lambda > 0)) {
    stop(sprintf("Cannot compute generation time for R0=%g, lambda=%g", r0, lambda))
  }
  log(r0) / log(lambda)
}

#' Stable stage distribution.
#'
#' @param A Projection matrix.
#' @return Right eigenvector of the dominant eigenvalue, normalized to sum to 1.
#' @export
stable_stage_distribution = function(A) {
  A = as.matrix(A)
  lambda = .dominant_eigenvalue(A)
  eig = eigen(A)
  i = which.min(abs(eig$values - lambda))
  v = abs(Re(eig$vectors[, i]))
  v / sum(v)
}

#' Reproductive value.
#'
#' @param A Projection matrix.
#' @return Left eigenvector of the dominant eigenvalue, normalized so the
#'   youngest stage equals 1.
#' @export
reproductive_value = function(A) {
  A = as.matrix(A)
  if (nrow(A) != ncol(A)) {
    stop("reproductive_value requires a square matrix")
  }
  lambda = .dominant_eigenvalue(A)
  eig = eigen(t(A))
  j = which.min(abs(eig$values - lambda))
  w = Re(eig$vectors[, j])
  v = stable_stage_distribution(A)
  denom = sum(v * w)
  if (abs(denom) < 1e-14) {
    stop(sprintf("Left and right eigenvectors are orthogonal; cannot normalize (lambda = %g)", lambda))
  }
  w = w / denom
  w / w[1]
}

#' Elasticities of the growth rate.
#'
#' @param A Projection matrix.
#' @return Matrix of elasticities summing to 1.
#' @export
stage_elasticities = function(A) {
  A = as.matrix(A)
  lambda = .dominant_eigenvalue(A)
  w = stable_stage_distribution(A)
  v = reproductive_value(A)
  v = v / v[1]
  denom = sum(w * v)
  if (abs(denom) < 1e-12) {
    stop("Cannot normalize elasticity by w'v when it is zero")
  }
  (A / lambda) * (outer(v, w) / denom)
}
