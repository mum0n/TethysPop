# visualization.R
# Base-R plotting helpers for trajectories, retrospective peels, fishery
# footprints, harvest control rules, and stage-matrix projections.
#
# The Julia package uses UnicodePlots for terminal output. Base R graphics are
# used here so the port has no plotting dependency.

#' Plot one or more trajectories.
#'
#' @param x Horizontal coordinates.
#' @param y Numeric vector or matrix (one series per column).
#' @param ... Arguments passed to `plot` / `matplot`.
#' @return Invisibly, the plotted data.
#' @export
plot_trajectory = function(x, y, ...) {
  y = as.matrix(y)
  if (length(x) != nrow(y)) {
    stop("x length must match the number of rows of y")
  }
  graphics::matplot(x, y, type = "l", lty = 1, xlab = "Time", ylab = "Value", ...)
  invisible(cbind(x = x, y))
}

#' Plot the state variables of a fitted or simulated model.
#'
#' Recognized inputs are the lists returned by `simulate_logistic_discrete`,
#' `simulate_delay_difference`, `simulate_mse`, and `project_stage_matrix`.
#'
#' @param result Model result list.
#' @param ... Arguments passed to the plotting primitive.
#' @return Invisibly, `result`.
#' @export
plot_state_variables = function(result, ...) {
  if (!is.list(result)) {
    stop("result must be a list produced by a TethysPop model")
  }
  if (!is.null(result$biomass) && !is.null(result$years)) {
    plot_trajectory(result$years, result$biomass, ylab = "Biomass", ...)
  } else if (!is.null(result$biomass) && !is.null(result$numbers)) {
    plot_trajectory(seq_along(result$biomass),
                    cbind(biomass = result$biomass, numbers = result$numbers),
                    ylab = "State", ...)
  } else if (!is.null(result$true_biomass)) {
    plot_trajectory(result$years,
                    cbind(true = result$true_biomass,
                          observed = result$observed_biomass,
                          catch = result$catches),
                    ylab = "Biomass / catch", ...)
  } else if (!is.null(result$abundance)) {
    plot_trajectory(seq_len(ncol(result$abundance)), t(result$abundance),
                    ylab = "Stage abundance", ...)
  } else {
    stop("result has no recognized state variables")
  }
  invisible(result)
}

#' Plot retrospective peel trajectories.
#'
#' @param retro A list of peel results, each with `years` and `value`, or a
#'   matrix of values with one column per peel.
#' @param target Optional label for the plotted quantity.
#' @param ... Arguments passed to `matplot`.
#' @return Invisibly, the retrospective input.
#' @export
plot_retrospective = function(retro, target = "biomass", ...) {
  if (is.matrix(retro)) {
    mat = retro
    years = seq_len(nrow(mat))
  } else if (is.list(retro)) {
    years = retro[[1]]$years
    mat = do.call(cbind, lapply(retro, function(p) p$value))
  } else {
    stop("retro must be a matrix or a list of peel results")
  }
  graphics::matplot(years, mat, type = "l", lty = 1,
                    xlab = "Year", ylab = target, ...)
  invisible(retro)
}

#' Plot the fishery footprint.
#'
#' @param times Time vector.
#' @param b_fished Fished biomass trajectory.
#' @param b_unfished Counterfactual unfished trajectory.
#' @return Invisibly, the footprint vector.
#' @export
plot_fishery_footprint = function(times, b_fished, b_unfished) {
  if (length(times) != length(b_fished) ||
      length(b_fished) != length(b_unfished)) {
    stop("times, b_fished, and b_unfished must have equal length")
  }
  # Match the Julia port: non-positive unfished biomass gives zero footprint
  # rather than an error, and the footprint is clamped at zero.
  footprint = ifelse(b_unfished > 0,
                     pmax(0, (b_unfished - b_fished) / b_unfished), 0)
  graphics::plot(times, footprint, type = "l", ylim = c(0, 1),
                 xlab = "Year", ylab = "Footprint")
  invisible(footprint)
}

#' Plot a hockey-stick harvest control rule.
#'
#' @param hcr A `HockeyStickHCR` object.
#' @param biomass_range Biomass grid.
#' @return Invisibly, the evaluated fishing mortality.
#' @export
plot_hcr = function(hcr, biomass_range = seq(0, hcr$bpa * 1.4, length.out = 200)) {
  f_val = vapply(biomass_range, function(b) eval_hcr(hcr, b), numeric(1))
  graphics::plot(biomass_range, f_val, type = "l", xlab = "Spawning biomass",
                 ylab = "Fishing mortality")
  graphics::abline(v = c(hcr$blim, hcr$bpa), lty = 2)
  invisible(f_val)
}
