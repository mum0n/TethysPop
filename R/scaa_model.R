# scaa_model.R
# Statistical catch-at-age: data and control containers, derived quantities,
# parameter layout, and parameter-vector packing.
#
# Indexing convention: row t of a year-by-age matrix is year syr + t - 1;
# column j is age sage + j - 1. Numbers-at-age N has ny + 1 rows, the last
# being the start of year nyr + 1.

# ------------------------------------------------------------------
# Data containers
# ------------------------------------------------------------------

#' Survey index series.
#' @export
survey_series = function(year, index, gear, weight, timing, survey_type) {
  structure(list(year = as.integer(year), index = as.numeric(index),
                 gear = as.integer(gear), weight = as.numeric(weight),
                 timing = as.numeric(timing), survey_type = as.integer(survey_type)),
            class = "SurveySeries")
}

#' Age-composition series.
#' @export
agecomp_series = function(year, gear, sage, nage, obs) {
  structure(list(year = as.integer(year), gear = as.integer(gear),
                 sage = as.integer(sage), nage = as.integer(nage),
                 obs = as.matrix(obs)), class = "AgeCompSeries")
}

#' Primary assessment dataset.
#' @export
stock_data = function(syr, nyr, sage, nage, ngear, allocation, catch_type,
                      fixed_m, linf, vonbk, to, a, b, ah, gh, obs_ct,
                      surveys, agecomps, wt_input) {
  structure(list(
    syr = as.integer(syr), nyr = as.integer(nyr), sage = as.integer(sage),
    nage = as.integer(nage), ngear = as.integer(ngear),
    allocation = as.numeric(allocation), catch_type = as.integer(catch_type),
    fixed_m = as.numeric(fixed_m), linf = as.numeric(linf),
    vonbk = as.numeric(vonbk), to = as.numeric(to), a = as.numeric(a),
    b = as.numeric(b), ah = as.numeric(ah), gh = as.numeric(gh),
    obs_ct = as.matrix(obs_ct), surveys = surveys, agecomps = agecomps,
    wt_input = as.matrix(wt_input)
  ), class = "StockData")
}

# ------------------------------------------------------------------
# Controls
# ------------------------------------------------------------------

#' Miscellaneous SCAA controls from the 14-element control vector.
#' @export
misc_controls = function(c) {
  c = as.numeric(c)
  if (length(c) != 14L) {
    stop(sprintf("cntrl must have 14 elements, found %d", length(c)))
  }
  for (i in c(2L, 10L, 12L, 14L)) {
    if (c[i] != round(c[i])) {
      stop(sprintf("cntrl(%d) must be an integer, found %g", i, c[i]))
    }
  }
  if (!(c[2] %in% c(1, 2))) {
    stop("cntrl(2) recruitment model must be 1 or 2")
  }
  if (!(c[14] %in% c(1, 2))) {
    stop("cntrl(14) age-composition likelihood must be 1 or 2")
  }
  if (c[12] < 0) {
    stop("cntrl(12) number of M nodes must be non-negative")
  }
  if (c[13] < 0 || c[13] > 1) {
    stop(sprintf("cntrl(13) spawn fraction must lie in [0, 1], found %g", c[13]))
  }
  structure(list(
    verbose = c[1] != 0, rec_type = as.integer(c[2]),
    sig_c_early = c[3], sig_c_last = c[4], unfished_start = c[5] != 0,
    min_prop = c[6], fbar = c[7], fbar_sd_early = c[8], fbar_sd_last = c[9],
    m_dev_phase = as.integer(c[10]), m_dev_sd = c[11],
    n_m_nodes = as.integer(c[12]), spawn_fraction = c[13],
    agecomp_like = as.integer(c[14]), raw = c
  ), class = "MiscControls")
}

#' Estimation solver controls.
#' @export
estimation_controls = function(max_iterations, g_abstol) {
  if (max_iterations < 1) {
    stop("max_iterations must be at least 1")
  }
  if (!is.finite(g_abstol) || g_abstol <= 0) {
    stop("g_abstol must be strictly positive")
  }
  structure(list(max_iterations = as.integer(max_iterations),
                 g_abstol = as.numeric(g_abstol)), class = "EstimationControls")
}

#' Objective penalty weights.
#' @export
penalty_controls = function(rec_dev_sd, rec_dev_penalty_weight, sel_zero_mean_weight,
                            m_dev_node_weight, agecomp_process_error) {
  vals = c(rec_dev_sd, rec_dev_penalty_weight, sel_zero_mean_weight,
           m_dev_node_weight, agecomp_process_error)
  if (vals[1] <= 0 || any(vals[2:5] < 0)) {
    stop("rec_dev_sd must be positive and penalty weights non-negative")
  }
  structure(list(rec_dev_sd = rec_dev_sd,
                 rec_dev_penalty_weight = rec_dev_penalty_weight,
                 sel_zero_mean_weight = sel_zero_mean_weight,
                 m_dev_node_weight = m_dev_node_weight,
                 agecomp_process_error = agecomp_process_error),
            class = "PenaltyControls")
}

#' Decision-table thresholds.
#' @export
decision_controls = function(sb_bo_thresholds, sb_bmsy_thresholds,
                             u_umsy_thresholds, age_floor,
                             age3_exploitation_limit, epsilon) {
  if (length(sb_bo_thresholds) != 2L || length(sb_bmsy_thresholds) != 2L ||
      length(u_umsy_thresholds) != 3L) {
    stop("threshold vectors must have lengths 2, 2, and 3")
  }
  if (any(c(sb_bo_thresholds, sb_bmsy_thresholds, u_umsy_thresholds) <= 0)) {
    stop("all decision thresholds must be positive")
  }
  if (age_floor < 1) {
    stop("age_floor must be at least 1")
  }
  if (age3_exploitation_limit <= 0 || epsilon <= 0) {
    stop("age3_exploitation_limit and epsilon must be positive")
  }
  structure(list(sb_bo_thresholds = as.numeric(sb_bo_thresholds),
                 sb_bmsy_thresholds = as.numeric(sb_bmsy_thresholds),
                 u_umsy_thresholds = as.numeric(u_umsy_thresholds),
                 age_floor = as.integer(age_floor),
                 age3_exploitation_limit = as.numeric(age3_exploitation_limit),
                 epsilon = as.numeric(epsilon)),
            class = "DecisionControls")
}

#' Stock control parameters.
#' @export
stock_control = function(theta_control, isel_type, ahat, ghat, age_nodes,
                         yr_nodes, sel_phz, sel_2nd_diff_wt, sel_dome_wt,
                         q_prior, q_mu, q_sd, misc, estimation, penalties,
                         decision) {
  structure(list(
    theta_control = as.matrix(theta_control),
    isel_type = as.integer(isel_type), ahat = as.numeric(ahat),
    ghat = as.numeric(ghat), age_nodes = as.integer(age_nodes),
    yr_nodes = as.integer(yr_nodes), sel_phz = as.integer(sel_phz),
    sel_2nd_diff_wt = as.numeric(sel_2nd_diff_wt),
    sel_dome_wt = as.numeric(sel_dome_wt),
    q_prior = as.integer(q_prior), q_mu = as.numeric(q_mu),
    q_sd = as.numeric(q_sd), misc = misc, estimation = estimation,
    penalties = penalties, decision = decision
  ), class = "StockControl")
}

#' Projection controls.
#' @export
projection_control = function(tac, pf_cntrl) {
  structure(list(tac = as.numeric(tac), pf_cntrl = as.integer(pf_cntrl)),
            class = "ProjectionControl")
}

# ------------------------------------------------------------------
# Model assembly
# ------------------------------------------------------------------

#' Number of gears in a stock model.
#' @export
ngear = function(m) m$data$ngear

#' Year row index.
#' @export
yrow = function(m, year) as.integer(year) - m$syr + 1L

#' Assemble a statistical catch-at-age model from parsed inputs.
#'
#' @param data A `StockData` object.
#' @param control A `StockControl` object.
#' @param projection Optional `ProjectionControl`.
#' @param retro_yrs Number of most recent years to peel.
#' @return A `StockModel` list with derived quantities and parameter layout.
#' @export
stock_model = function(data, control, projection = NULL, retro_yrs = 0L) {
  if (!inherits(data, "StockData") || !inherits(control, "StockControl")) {
    stop("data and control must be StockData and StockControl objects")
  }
  if (!(retro_yrs >= 0)) {
    stop("retro_yrs must be non-negative")
  }
  syr = data$syr
  sage = data$sage
  nage = data$nage
  nyr = data$nyr - retro_yrs
  if (!(nyr - sage > syr)) {
    stop("Too many retrospective years: the stock-recruitment series is empty")
  }
  if (is.null(projection)) {
    projection = projection_control(0, c(syr, data$nyr, syr, data$nyr, syr, data$nyr))
  }
  pf = as.integer(projection$pf_cntrl)
  if (length(pf) != 6L) {
    stop("pf_cntrl must have 6 elements")
  }
  if (pf[1] < syr || pf[3] < syr || pf[5] < syr) {
    stop(sprintf("A start year in the projection control file precedes %d", syr))
  }
  if (pf[2] > data$nyr || pf[4] > data$nyr || pf[6] > data$nyr) {
    stop(sprintf("An end year in the projection control file exceeds %d", data$nyr))
  }
  if (!(pf[1] <= pf[2] && pf[3] <= pf[4])) {
    stop("Projection control year ranges reversed")
  }

  ages = seq(sage, nage)
  nages = length(ages)
  la = data$linf * (1 - exp(-data$vonbk * (ages - data$to)))
  wa = data$a * la^data$b
  mat = plogis_tethys(ages, data$ah, data$gh)

  nyw = data$nyr - syr + 2L
  wt_obs = matrix(rep(wa, each = nyw), nrow = nyw)
  if (nrow(data$wt_input) > 0) {
    # R would recycle a short row into the remaining age columns; require the
    # same width the Julia port does.
    if (ncol(data$wt_input) - 1L != nages) {
      stop(sprintf("weight-at-age has %d age columns; expected %d",
                   ncol(data$wt_input) - 1L, nages))
    }
    for (i in seq_len(nrow(data$wt_input))) {
      yr = data$wt_input[i, 1]
      if (yr != round(yr) || yr < syr || yr > data$nyr + 1) {
        stop(sprintf("Empirical weight-at-age year %g outside %d:%d", yr, syr, data$nyr + 1))
      }
      wt_obs[as.integer(yr) - syr + 1L, ] = data$wt_input[i, -1]
    }
  }
  fec = wt_obs * matrix(rep(mat, each = nyw), nrow = nyw)
  r34 = (pf[3] - syr + 1L):(pf[4] - syr + 1L)
  avg_wt = colMeans(wt_obs[r34, , drop = FALSE])
  avg_fec = colMeans(fec[r34, , drop = FALSE])
  wt_obs[nrow(wt_obs), ] = avg_wt
  fa_bar = colMeans(fec[1:(data$nyr - syr + 1L), , drop = FALSE])
  if (any(wt_obs <= 0)) {
    stop("Observed mean weight-at-age of 0; weight-at-age must be positive")
  }
  wt_dev = wt_obs
  for (j in seq_len(nages)) {
    col = wt_obs[, j]
    mu = mean(col)
    sd = sqrt(mean((col - mu)^2))
    # A zero-variance column yields NaN, as in the Julia implementation. The
    # error is raised only when selectivity type 8 actually consumes the
    # deviations (see calc_selectivities).
    wt_dev[, j] = if (sd > 0) (col - mu) / sd else NaN
  }

  if (retro_yrs > 0) {
    pf[2] = min(pf[2], nyr)
    pf[4] = min(pf[4], nyr)
    pf[6] = min(pf[6], nyr)
    if (!(pf[1] <= pf[2])) {
      stop("Retrospective peel removes the mean-M year range")
    }
  }

  ny = nyr - syr + 1L
  ng = data$ngear
  ft_index = matrix(0L, ng, ny)
  count = 0L
  for (k in seq_len(ng)) {
    for (t in seq_len(ny)) {
      if (data$obs_ct[k, t] > 0) {
        count = count + 1L
        ft_index[k, t] = count
      }
    }
  }
  ifleet = which(data$allocation > 0)

  survey_rows = vector("list", length(data$surveys))
  for (i in seq_along(data$surveys)) {
    s = data$surveys[[i]]
    if (any(!(s$gear %in% seq_len(ng)))) {
      stop(sprintf("Survey %d refers to an undefined gear", i))
    }
    if (any(s$year < syr)) {
      stop(sprintf("Survey %d has years before %d", i, syr))
    }
    rows = which(s$year <= nyr)
    if (length(rows) < 2L) {
      stop(sprintf("Survey %d has fewer than 2 observations to fit", i))
    }
    survey_rows[[i]] = rows
  }
  agecomp_rows = vector("list", length(data$agecomps))
  for (k in seq_along(data$agecomps)) {
    ac = data$agecomps[[k]]
    if (any(!(ac$gear %in% seq_len(ng)))) {
      stop(sprintf("Age-composition series %d refers to an undefined gear", k))
    }
    if (any(ac$year < syr)) {
      stop(sprintf("Age-composition series %d has years before %d", k, syr))
    }
    agecomp_rows[[k]] = which(ac$year <= nyr)
  }

  layout = build_layout(data, control, ny, count)
  structure(list(
    data = data, control = control, projection = projection, pf_cntrl = pf,
    retro_yrs = as.integer(retro_yrs), syr = syr, nyr = nyr, sage = sage,
    nage = nage, ny = ny, nages = nages, ages = ages, la = la, wa = wa,
    wt_obs = wt_obs, fec = fec, avg_wt = avg_wt, avg_fec = avg_fec,
    fa_bar = fa_bar, wt_dev = wt_dev, ft_index = ft_index, ifleet = ifleet,
    survey_rows = survey_rows, agecomp_rows = agecomp_rows,
    layout = layout, x0 = layout$x0
  ), class = "StockModel")
}

#' Selectivity parameter dimensions for one gear.
#' @export
selectivity_dims = function(t, age_nodes, yr_nodes, nages, ny) {
  if (t == 0) return(c(1L, 0L))
  if (t %in% c(1, 6, 7, 11)) return(c(1L, 2L))
  if (t %in% c(2, 12)) return(c(1L, nages - 1L))
  if (t == 3) return(c(1L, age_nodes))
  if (t == 4) return(c(ny, age_nodes))
  if (t == 5) return(c(age_nodes, yr_nodes))
  if (t == 8) return(c(1L, 3L))
  stop(sprintf("Unknown selectivity type %d", t))
}

# Parameter layout: ordering, bounds, phases, and initial values.
build_layout = function(data, ctl, ny, ft_count) {
  nages = data$nage - data$sage + 1L
  lb = numeric(0); ub = numeric(0); phase = integer(0)
  names = character(0); x0 = numeric(0)
  pos = 0L
  add_block = function(name, n, dims, lo, hi, ph, init) {
    # R's (pos+1):pos is a two-element descending range when n == 0; an empty
    # block must have an empty index, as in Julia.
    r = if (n == 0L) integer(0) else (pos + 1L):(pos + n)
    pos <<- pos + n
    lb <<- c(lb, rep_len(lo, n))
    ub <<- c(ub, rep_len(hi, n))
    phase <<- c(phase, rep_len(as.integer(ph), n))
    x0 <<- c(x0, rep_len(init, n))
    structure(list(name = name, range = r, dims = as.integer(dims),
                   phase = as.integer(rep_len(ph, n))), class = "ParameterBlock")
  }

  tc = ctl$theta_control
  if (nrow(tc) != 7L || ncol(tc) != 7L) {
    stop("theta_control must be a 7 x 7 matrix")
  }
  theta = add_block("theta", 7L, c(7L, 1L), tc[, 2], tc[, 3], tc[, 4], tc[, 1])
  names = c(names, sprintf("theta[%d]", 1:7))

  sel = vector("list", data$ngear)
  for (k in seq_len(data$ngear)) {
    t = ctl$isel_type[k]
    if (t %in% c(3, 4, 5) && ctl$age_nodes[k] < 2) {
      stop(sprintf("Gear %d: spline selectivity needs at least 2 age nodes", k))
    }
    if (t == 5 && ctl$yr_nodes[k] < 2) {
      stop(sprintf("Gear %d: bicubic selectivity needs at least 2 year nodes", k))
    }
    dims = selectivity_dims(t, ctl$age_nodes[k], ctl$yr_nodes[k], nages, ny)
    n = dims[1] * dims[2]
    ph = if (t == 6 && ctl$sel_phz[k] > 0) -1L else ctl$sel_phz[k]
    init = numeric(n)
    if (t %in% c(1, 6, 7, 8, 11) && n >= 2) {
      if (!(ctl$ahat[k] > 0 && ctl$ghat[k] > 0)) {
        stop(sprintf("Gear %d: ahat and ghat must be positive for logistic forms", k))
      }
      init[1] = log(ctl$ahat[k])
      init[2] = log(ctl$ghat[k])
    }
    sel[[k]] = add_block(sprintf("sel_par[%d]", k), n, dims,
                         -15, 15, ph, init)
    if (dims[2] > 0) {
      names = c(names, sprintf("sel_par[%d][%d,%d]", k,
                               rep(1:dims[1], times = dims[2]),
                               rep(1:dims[2], each = dims[1])))
    }
  }

  ft = add_block("log_ft_pars", ft_count, c(ft_count, 1L), -30, 3, 1, log(0.1))
  names = c(names, sprintf("log_ft_pars[%d]", seq_len(ft_count)))

  ni = nages - 1L
  init_phz = if (ctl$misc$unfished_start) -1L else 2L
  idev = add_block("init_log_rec_devs", ni, c(ni, 1L), -15, 15, init_phz, 0)
  names = c(names, sprintf("init_log_rec_devs[%d]", data$sage + seq_len(ni)))
  rdev = add_block("log_rec_devs", ny, c(ny, 1L), -15, 15, 2, 0)
  names = c(names, sprintf("log_rec_devs[%d]", data$syr + seq_len(ny) - 1L))
  nm = ctl$misc$n_m_nodes
  mph = if (nm > 0) ctl$misc$m_dev_phase else -1L
  mnod = add_block("log_m_nodes", nm, c(nm, 1L), -5, 5, mph, 0)
  names = c(names, sprintf("log_m_nodes[%d]", seq_len(nm)))

  pos_phases = phase[phase > 0]
  max_phase = if (length(pos_phases) == 0) 1L else max(pos_phases)
  structure(list(
    theta = theta, sel_par = sel, log_ft_pars = ft,
    init_log_rec_devs = idev, log_rec_devs = rdev, log_m_nodes = mnod,
    n = pos, lb = lb, ub = ub, phase = phase, names = names,
    max_phase = as.integer(max_phase), x0 = x0
  ), class = "ParameterLayout")
}

#' Split a parameter vector into named blocks.
#' @export
unpack = function(L, x) {
  if (length(x) != L$n) {
    stop(sprintf("Parameter vector has length %d; expected %d", length(x), L$n))
  }
  sel = lapply(L$sel_par, function(bl) {
    matrix(x[bl$range], nrow = bl$dims[1], ncol = bl$dims[2])
  })
  list(theta = x[L$theta$range], sel_par = sel,
       log_ft_pars = x[L$log_ft_pars$range],
       init_log_rec_devs = x[L$init_log_rec_devs$range],
       log_rec_devs = x[L$log_rec_devs$range],
       log_m_nodes = x[L$log_m_nodes$range])
}

#' Concatenate named parameter blocks into a full vector.
#' @export
assemble_x = function(L, parts) {
  out = numeric(L$n)
  out[L$theta$range] = as.numeric(parts$theta)
  for (k in seq_along(L$sel_par)) {
    bl = L$sel_par[[k]]
    mtx = parts$sel_par[[k]]
    if (!identical(dim(mtx), bl$dims)) {
      stop(sprintf("sel_par[%d] has size %s; expected %s", k,
                   paste(dim(mtx), collapse = " x "),
                   paste(bl$dims, collapse = " x ")))
    }
    out[bl$range] = as.numeric(mtx)
  }
  out[L$log_ft_pars$range] = as.numeric(parts$log_ft_pars)
  out[L$init_log_rec_devs$range] = as.numeric(parts$init_log_rec_devs)
  out[L$log_rec_devs$range] = as.numeric(parts$log_rec_devs)
  out[L$log_m_nodes$range] = as.numeric(parts$log_m_nodes)
  if (any(!is.finite(out))) {
    stop("assemble_x: at least one value is non-finite")
  }
  out
}

#' Indices of parameters active in an estimation phase.
#' @export
active_indices = function(L, phase) which(L$phase > 0 & L$phase <= phase)

#' Estimation phase context.
#' @export
phase_context = function(phase, last_phase) {
  structure(list(phase = as.integer(phase), last_phase = isTRUE(last_phase)),
            class = "PhaseContext")
}

#' Whether a parameter phase is active in a context.
#' @export
is_active = function(phase, ctx) phase > 0 && phase <= ctx$phase
