# solvers.R
# Shared scalar and vector root-finding.
#
# solve_scalar_root() uses bisection when the bracket straddles zero and a
# secant fallback otherwise. solve_newton_vector() uses an analytic Jacobian
# and optional box projection, mirroring the Julia implementation.

#' Find a scalar root of f(x) = 0.
#'
#' @param f Residual function returning a finite scalar.
#' @param guess Initial estimate.
#' @param lower,upper Admissible bracket with upper > lower.
#' @param tol Absolute convergence tolerance.
#' @return Numeric root.
#' @export
solve_scalar_root = function(f, guess, lower = 0, upper = 100, tol = 1e-10) {
  if (!is.function(f)) {
    stop("f must be a function")
  }
  if (!is.finite(guess)) {
    stop("guess must be finite")
  }
  if (!(is.finite(lower) && is.finite(upper) && upper > lower)) {
    stop("require finite upper > lower")
  }
  flo = f(lower)
  fhi = f(upper)
  if (!is.finite(flo) || !is.finite(fhi)) {
    stop("f must return finite values at the bracket endpoints")
  }
  if (flo == 0) {
    return(as.numeric(lower))
  }
  if (fhi == 0) {
    return(as.numeric(upper))
  }
  if (sign(flo) != sign(fhi)) {
    root = stats::uniroot(f, interval = c(lower, upper), tol = tol, maxiter = 200)$root
    return(as.numeric(root))
  }

  # Bracket does not straddle a root: secant iteration from guess.
  x0 = as.numeric(guess)
  x1 = x0 + 1e-4 * max(1, abs(x0))
  f0 = f(x0)
  f1 = f(x1)
  for (iter in seq_len(200L)) {
    if (!is.finite(f1)) {
      break
    }
    if (abs(f1) < tol) {
      return(x1)
    }
    denom = f1 - f0
    if (abs(denom) < .Machine$double.eps) {
      break
    }
    x2 = x1 - f1 * (x1 - x0) / denom
    x0 = x1
    f0 = f1
    x1 = x2
    f1 = f(x1)
    if (abs(x1 - x0) < tol) {
      return(x1)
    }
  }
  stop(sprintf(
    "solve_scalar_root: no root found in [%g, %g] and secant fallback from guess=%g failed (f(lo)=%g, f(hi)=%g)",
    lower, upper, guess, flo, fhi
  ))
}

#' Solve a nonlinear vector system by Newton-Raphson iteration.
#'
#' @param F Residual function returning a numeric vector.
#' @param J Jacobian function returning a square matrix.
#' @param x0 Initial parameter vector.
#' @param tol Euclidean-norm convergence tolerance.
#' @param max_iter Maximum iterations.
#' @param lower,upper Optional box bounds (numeric vectors or NULL).
#' @return Converged parameter vector.
#' @export
solve_newton_vector = function(F, J, x0, tol = 1e-10, max_iter = 100,
                               lower = NULL, upper = NULL) {
  x = as.numeric(x0)
  n = length(x)
  if (n < 1L) {
    stop("x0 must have at least one element")
  }
  if (!is.null(lower) && length(lower) != n) {
    stop(sprintf("lower bound must have %d elements", n))
  }
  if (!is.null(upper) && length(upper) != n) {
    stop(sprintf("upper bound must have %d elements", n))
  }
  if (max_iter < 1L) {
    stop("max_iter must be at least 1")
  }
  fx = F(x)
  if (length(fx) != n) {
    stop(sprintf("F(x) must return %d elements, got %d", n, length(fx)))
  }
  iters = 0L
  while (sqrt(sum(fx^2)) >= tol) {
    iters = iters + 1L
    if (iters > max_iter) {
      stop(sprintf("Newton iteration did not converge in %d iterations (||F|| = %g)",
                   max_iter, sqrt(sum(fx^2))))
    }
    dx = solve(J(x), fx)
    x = x - as.numeric(dx)
    if (!is.null(lower)) {
      x = pmax(x, lower)
    }
    if (!is.null(upper)) {
      x = pmin(x, upper)
    }
    fx = F(x)
  }
  x
}
