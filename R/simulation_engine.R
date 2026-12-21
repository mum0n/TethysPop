# simulation_engine.R
# Forward and backward projection, agent-based projection, and a time-binned
# Gillespie stochastic simulation algorithm.
#
# The deterministic recursion is identical for age-, stage-, per-recruit, and
# surplus-production models because every model is reduced to the same
# BiologicalParameters list.

#' Construct canonical projection parameters.
#'
#' @param n_groups Number of age classes or stages.
#' @param weights Biomass per individual per group.
#' @param maturity Fractional maturity per group.
#' @param fertility Per-capita offspring entering group 1.
#' @param natural_mortality Instantaneous natural mortality per step.
#' @param advance Probability of advancing one group given survival.
#' @param retention Probability of staying given survival.
#' @param selectivity Gear vulnerability matrix (groups x gears).
#' @param fishing_mortality Fishing mortality matrix (groups x 1).
#' @param harvest_rate Resolved harvest rate matrix (groups x years).
#' @param initial_numbers Starting abundance per group.
#' @param source Optional provenance list.
#' @return Named list with class `"BiologicalParameters"`.
#' @export
projection_parameters = function(n_groups, weights, maturity, fertility,
                                 natural_mortality, advance, retention,
                                 selectivity = NULL, fishing_mortality = NULL,
                                 harvest_rate = NULL, initial_numbers = NULL,
                                 source = list(model = "unknown", mode = "point",
                                               n_draws = 0L)) {
  n = as.integer(n_groups)
  if (n < 1L) {
    stop("n_groups must be at least 1")
  }
  uniform = function(v, nm) {
    if (length(v) == 1L) return(rep(as.numeric(v), n))
    if (length(v) != n) {
      stop(sprintf("%s must have length 1 or %d", nm, n))
    }
    as.numeric(v)
  }
  weights = uniform(weights, "weights")
  maturity = uniform(maturity, "maturity")
  fertility = uniform(fertility, "fertility")
  advance = uniform(advance, "advance")
  retention = uniform(retention, "retention")
  if (any(advance + retention > 1 + 1e-12)) {
    stop("advance + retention must not exceed 1")
  }
  if (any(weights < 0) || any(maturity < 0) || any(fertility < 0)) {
    stop("weights, maturity, and fertility must be non-negative")
  }
  as_group_matrix = function(v, default, nm) {
    if (is.null(v)) return(matrix(default, n, 1))
    if (length(v) == 1L) return(matrix(as.numeric(v), n, 1))
    out = as.matrix(v)
    if (nrow(out) != n) {
      stop(sprintf("%s must have %d rows", nm, n))
    }
    out
  }
  sel = as_group_matrix(selectivity, 1, "selectivity")
  fm = as_group_matrix(fishing_mortality, 0, "fishing_mortality")
  hr = as_group_matrix(harvest_rate, 0, "harvest_rate")
  if (nrow(sel) != n || nrow(fm) != n || nrow(hr) != n) {
    stop(sprintf("selectivity, fishing_mortality, and harvest_rate must have %d rows", n))
  }
  n0 = if (is.null(initial_numbers)) rep(1, n) else uniform(initial_numbers, "initial_numbers")
  structure(list(
    n_groups = n, weights = weights, maturity = maturity, fertility = fertility,
    natural_mortality = as.numeric(natural_mortality), advance = advance,
    retention = retention, selectivity = sel, fishing_mortality = fm,
    harvest_rate = hr, initial_numbers = n0, source = source
  ), class = "BiologicalParameters")
}

#' Advancement and retention matrix.
#' @param params A `BiologicalParameters` object.
#' @return Square matrix.
#' @export
projection_matrix = function(params) {
  n = params$n_groups
  A = matrix(0, n, n)
  A[1, ] = params$fertility
  for (i in seq_len(n)) {
    A[i, i] = A[i, i] + params$retention[i]
    if (i < n) {
      A[i + 1L, i] = params$advance[i]
    }
  }
  A
}

#' Construct a projection state snapshot.
#' @export
projection_state = function(numbers, time_index, source_year = 1L,
                            cumulative_removals = 0) {
  numbers = as.numeric(numbers)
  list(numbers = numbers, time_index = as.integer(time_index),
       biomass = NA_real_, spawning_biomass = NA_real_,
       cumulative_removals = cumulative_removals,
       source_year = as.integer(source_year))
}

# Snapshot with derived quantities.
.state_of = function(numbers, params, time_index, source_year,
                     cumulative_removals = 0) {
  list(numbers = as.numeric(numbers), time_index = as.integer(time_index),
       biomass = sum(numbers * params$weights),
       spawning_biomass = sum(numbers * params$weights * params$maturity),
       cumulative_removals = cumulative_removals,
       source_year = as.integer(source_year))
}

#' Project a state forward or backward.
#'
#' @param params A `BiologicalParameters` object.
#' @param state A projection state from `projection_state`.
#' @param direction `"forward"` or `"backward"`.
#' @param n_years Number of steps.
#' @param year_offset Offset into the harvest-rate matrix.
#' @return List of projection states, one per step plus the initial state.
#' @export
project_state = function(params, state, direction = "forward", n_years = 1,
                         year_offset = 1) {
  if (!(direction %in% c("forward", "backward"))) {
    stop(sprintf("direction must be 'forward' or 'backward', got '%s'", direction))
  }
  if (n_years < 1L) {
    stop("n_years must be at least 1")
  }
  A = projection_matrix(params)
  surv = exp(-params$natural_mortality)
  ny = ncol(params$harvest_rate)
  n = state$numbers
  t = state$time_index
  out = list()
  out[[1]] = .state_of(n, params, t, state$source_year, state$cumulative_removals)
  for (step in seq_len(n_years)) {
    step_offset = if (direction == "forward") step - 1L else n_years - step
    yidx = ((state$source_year - 1L) + (year_offset - 1L) + step_offset) %% ny + 1L
    u = params$harvest_rate[, yidx]
    if (direction == "forward") {
      survivors = as.numeric(A %*% n) * surv
      removed = sum(survivors * u * params$weights)
      n = survivors - survivors * u
    } else {
      scale = surv * (1 - u)
      if (any(scale <= 0)) {
        stop("backward projection is undefined when surv * (1 - u) is zero")
      }
      n = as.numeric(solve(A, n / scale))
      removed = 0
    }
    t = t + if (direction == "forward") 1L else -1L
    out[[step + 1L]] = .state_of(
      n, params, t, state$source_year,
      out[[step]]$cumulative_removals + removed
    )
  }
  out
}

#' Agent-based projection with binomial survival and Poisson recruitment.
#'
#' @param params A `BiologicalParameters` object.
#' @param n_years Number of annual steps.
#' @param n_agents Initial number of agents per group.
#' @param seed Optional random seed.
#' @return Matrix of group abundances (groups x (n_years + 1)).
#' @export
run_agent_projection = function(params, n_years, n_agents = 1000, seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  n = params$n_groups
  ny_hr = ncol(params$harvest_rate)
  counts = matrix(0, n, n_years + 1L)
  counts[, 1] = round(rep(n_agents, n) * params$initial_numbers / sum(params$initial_numbers))
  surv = exp(-params$natural_mortality)
  for (t in seq_len(n_years)) {
    prev = counts[, t]
    yidx = ((t - 1L) %% ny_hr) + 1L
    u = params$harvest_rate[, yidx]
    survivors = stats::rbinom(n, size = prev, prob = surv)
    advanced = stats::rbinom(n, size = survivors, prob = pmin(1, params$advance))
    retained = survivors - advanced
    # Harvest acts on both transition outcomes, as in the Julia agent step.
    kept_adv = stats::rbinom(n, size = advanced, prob = pmax(0, 1 - u))
    kept_ret = stats::rbinom(n, size = retained, prob = pmax(0, 1 - u))
    # Recruitment uses the same exp(-M) survivorship factor as the closed form.
    recruits = stats::rpois(1, max(0, sum(params$fertility * prev * surv)))
    rec_keep = if (recruits > 0) stats::rbinom(1, size = recruits, prob = pmax(0, 1 - u[1])) else 0L
    next_counts = kept_ret
    next_counts[1] = next_counts[1] + rec_keep
    if (n > 1L) {
      next_counts[2:n] = next_counts[2:n] + kept_adv[1:(n - 1L)]
    }
    counts[, t + 1L] = next_counts
  }
  counts
}

#' Build a reaction network from projection parameters.
#'
#' Reactions are advancement, mortality, and recruitment. Each reaction has a
#' name, a stoichiometric change vector, and a propensity function of state.
#'
#' @param params A `BiologicalParameters` object.
#' @return List of reactions with class `"ReactionNetwork"`.
#' @export
build_reaction_network = function(params) {
  n = params$n_groups
  ny_hr = ncol(params$harvest_rate)
  reactions = list()
  add = function(name, change, propensity) {
    reactions[[length(reactions) + 1L]] <<- list(
      name = name, change = change, propensity = propensity
    )
  }
  # Recruitment carries the same exp(-M) survivorship factor as the Julia
  # reaction network and the closed-form recursion.
  change_recruit = numeric(n)
  change_recruit[1] = 1
  add("recruit", change_recruit,
      function(x, t = 0) max(0, sum(params$fertility * exp(-params$natural_mortality) * x)))

  for (i in seq_len(n - 1L)) {
    change = numeric(n)
    change[i] = change[i] - 1
    change[i + 1L] = change[i + 1L] + 1
    local({
      ii = i
      add(sprintf("advance_%d", ii),
          change,
          function(x, t = 0) params$advance[ii] * x[ii])
    })
  }
  for (i in seq_len(n)) {
    local({
      ii = i
      # Retention has no net stoichiometric change but consumes an SSA step.
      add(sprintf("retain_%d", ii), numeric(n),
          function(x, t = 0) params$retention[ii] * x[ii])
      change_loss = numeric(n)
      change_loss[ii] = -1
      add(sprintf("natural_%d", ii), change_loss,
          function(x, t = 0) params$natural_mortality * x[ii])
      # Harvest is time dependent through the annual harvest-rate schedule.
      add(sprintf("harvest_%d", ii), change_loss,
          function(x, t = 0) {
            yidx = (floor(t) %% ny_hr) + 1L
            params$harvest_rate[ii, yidx] * x[ii]
          })
    })
  }
  structure(reactions, class = "ReactionNetwork", params = params)
}

#' Time-binned Gillespie stochastic simulation.
#'
#' @param net A reaction network from `build_reaction_network`.
#' @param initial Initial state vector.
#' @param t_end End time.
#' @param n_bins Number of output bins.
#' @param seed Optional random seed.
#' @return List with `time`, `states` (binned means), and `events`.
#' @export
simulate_ssa = function(net, initial, t_end, n_bins = 50, seed = NULL) {
  if (!is.list(net) || length(net) == 0L) {
    stop("net must be a non-empty reaction network")
  }
  if (!is.finite(t_end) || t_end <= 0) {
    stop("t_end must be strictly positive")
  }
  if (!is.null(seed)) {
    set.seed(seed)
  }
  x = as.numeric(initial)
  n = length(x)
  t = 0
  bin_width = t_end / n_bins
  bin_edges = seq(0, t_end, length.out = n_bins + 1L)
  states = matrix(0, n_bins, n)
  events = data.frame(time = numeric(0), reaction = character(0))
  for (b in seq_len(n_bins)) {
    acc = numeric(n)
    steps = 0L
    while (t < bin_edges[b + 1L]) {
      # Time is passed so time-dependent reactions (harvest) can use it.
      props = vapply(net, function(rxn) as.numeric(rxn$propensity(x, t)), numeric(1))
      props[!is.finite(props) | props < 0] = 0
      a0 = sum(props)
      if (a0 <= 0) {
        t = bin_edges[b + 1L]
        break
      }
      tau = stats::rexp(1, rate = a0)
      if (t + tau > bin_edges[b + 1L]) {
        acc = acc + (bin_edges[b + 1L] - t) * x
        t = bin_edges[b + 1L]
        break
      }
      acc = acc + tau * x
      t = t + tau
      j = sample.int(length(props), 1L, prob = props)
      x = x + net[[j]]$change
      if (any(x < 0)) {
        stop("reaction network produced a negative state; check propensities")
      }
      events = rbind(events, data.frame(time = t, reaction = net[[j]]$name,
                                        stringsAsFactors = FALSE))
      steps = steps + 1L
    }
    states[b, ] = if (steps > 0) acc / bin_width else x
  }
  list(time = bin_edges[-1], states = states, events = events)
}

#' Persist a parameter ensemble with R's native serializer.
#'
#' The Julia implementation archives ensembles in Zarr. The R port uses RDS
#' because it needs no external dependency; the format difference is explicit.
#'
#' @param path Destination path.
#' @param ensemble List of parameter draws.
#' @return Normalized path.
#' @export
save_ensemble = function(path, ensemble) {
  if (!is.list(ensemble)) {
    stop("ensemble must be a list")
  }
  saveRDS(ensemble, file = path)
  normalizePath(path, winslash = "/", mustWork = FALSE)
}

#' Load a parameter ensemble written by `save_ensemble`.
#' @param path Source path.
#' @return The ensemble list.
#' @export
load_ensemble = function(path) {
  if (!file.exists(path)) {
    stop(sprintf("ensemble file not found: %s", path))
  }
  readRDS(path)
}
