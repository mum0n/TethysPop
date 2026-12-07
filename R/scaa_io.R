# scaa_io.R
# Native TOML and CSV dataset loader and report writers for the SCAA port.

# Read a CSV with a header row into a matrix.
.read_csv_matrix = function(path) {
  if (!file.exists(path)) {
    stop(sprintf("File not found: %s", path))
  }
  as.matrix(utils::read.csv(path, header = TRUE, check.names = FALSE))
}

#' Load a complete SCAA dataset from a directory.
#'
#' The directory must contain `config.toml` and `catches.csv`, and may contain
#' `survey_series_*.csv`, `agecomp_series_*.csv`, and `weight_at_age.csv`.
#'
#' @param dir Dataset directory.
#' @return List with `data`, `control`, and `projection`.
#' @export
load_dataset = function(dir) {
  cfg_file = file.path(dir, "config.toml")
  if (!file.exists(cfg_file)) {
    stop(sprintf("Configuration file not found: %s", cfg_file))
  }
  cfg = parse_file(cfg_file)
  dim = require_section(cfg, "dimensions", cfg_file)
  bio = require_section(cfg, "biology", cfg_file)
  ctrl = require_section(cfg, "controls", cfg_file)
  sel = require_section(cfg, "selectivity", cfg_file)
  qp = require_section(cfg, "survey_priors", cfg_file)
  th = require_section(cfg, "theta_control", cfg_file)

  syr = as.integer(load_float(dim, "syr", cfg_file))
  nyr = as.integer(load_float(dim, "nyr", cfg_file))
  sage = as.integer(load_float(dim, "sage", cfg_file))
  nage = as.integer(load_float(dim, "nage", cfg_file))
  ngear = as.integer(load_float(dim, "ngear", cfg_file))
  allocation = load_reals(dim, "allocation", cfg_file)
  catch_type = if (is.null(dim$catch_type)) rep(1L, ngear) else load_ints(dim, "catch_type", cfg_file)

  catch_file = file.path(dir, "catches.csv")
  catch_tab = .read_csv_matrix(catch_file)
  nyears = nyr - syr + 1L
  if (nrow(catch_tab) < nyears || ncol(catch_tab) < ngear + 1L) {
    stop(sprintf("catches.csv must have at least %d rows and %d columns", nyears, ngear + 1L))
  }
  obs_ct = t(catch_tab[seq_len(nyears), 2:(ngear + 1L), drop = FALSE])
  storage.mode(obs_ct) = "double"

  surveys = list()
  s_idx = 1L
  repeat {
    sf = file.path(dir, sprintf("survey_series_%d.csv", s_idx))
    if (!file.exists(sf)) break
    tab = .read_csv_matrix(sf)
    surveys[[s_idx]] = survey_series(
      year = tab[, 1], index = tab[, 2], gear = tab[, 3],
      weight = tab[, 4], timing = tab[, 5], survey_type = tab[nrow(tab), 6]
    )
    s_idx = s_idx + 1L
  }

  agecomps = list()
  ac_idx = 1L
  n_ages = nage - sage + 1L
  repeat {
    acf = file.path(dir, sprintf("agecomp_series_%d.csv", ac_idx))
    if (!file.exists(acf)) break
    tab = .read_csv_matrix(acf)
    if (ncol(tab) < 2L + n_ages) {
      stop(sprintf("%s must have year, gear, and %d age columns", acf, n_ages))
    }
    agecomps[[ac_idx]] = agecomp_series(
      year = tab[, 1], gear = tab[, 2], sage = sage, nage = nage,
      obs = tab[, (2L + seq_len(n_ages)), drop = FALSE]
    )
    ac_idx = ac_idx + 1L
  }

  wt_file = file.path(dir, "weight_at_age.csv")
  wt_input = if (file.exists(wt_file)) {
    .read_csv_matrix(wt_file)
  } else {
    matrix(0, 0, nage - sage + 2L)
  }

  data = stock_data(
    syr, nyr, sage, nage, ngear, allocation, catch_type,
    load_float(bio, "fixed_m", cfg_file), load_float(bio, "linf", cfg_file),
    load_float(bio, "vonbk", cfg_file), load_float(bio, "to", cfg_file),
    load_float(bio, "a", cfg_file), load_float(bio, "b", cfg_file),
    load_float(bio, "ah", cfg_file), load_float(bio, "gh", cfg_file),
    obs_ct, surveys, agecomps, wt_input
  )

  misc_raw = c(
    as.numeric(load_bool(ctrl, "verbose", cfg_file)),
    load_float(ctrl, "rec_type", cfg_file),
    load_float(ctrl, "sig_c_early", cfg_file),
    load_float(ctrl, "sig_c_last", cfg_file),
    as.numeric(load_bool(ctrl, "unfished_start", cfg_file)),
    load_float(ctrl, "min_prop", cfg_file),
    load_float(ctrl, "fbar", cfg_file),
    load_float(ctrl, "fbar_sd_early", cfg_file),
    load_float(ctrl, "fbar_sd_last", cfg_file),
    load_float(ctrl, "m_dev_phase", cfg_file),
    load_float(ctrl, "m_dev_sd", cfg_file),
    load_float(ctrl, "n_m_nodes", cfg_file),
    load_float(ctrl, "spawn_fraction", cfg_file),
    load_float(ctrl, "agecomp_like", cfg_file)
  )
  misc = misc_controls(misc_raw)

  theta_keys = c("log_ro", "steepness_h", "log_m", "log_rbar", "log_rinit",
                 "rho", "vartheta")
  tc = matrix(0, length(theta_keys), 7L)
  for (i in seq_along(theta_keys)) {
    entry = require_section(th, theta_keys[i], cfg_file)
    tc[i, ] = c(
      load_float(entry, "initial", cfg_file), load_float(entry, "lower", cfg_file),
      load_float(entry, "upper", cfg_file), load_float(entry, "phase", cfg_file),
      load_float(entry, "prior_type", cfg_file), load_float(entry, "p1", cfg_file),
      load_float(entry, "p2", cfg_file)
    )
  }

  est = require_section(cfg, "estimation", cfg_file)
  pen = require_section(cfg, "penalties", cfg_file)
  dec = require_section(cfg, "decision", cfg_file)

  control = stock_control(
    theta_control = tc,
    isel_type = load_ints(sel, "isel_type", cfg_file),
    ahat = load_reals(sel, "ahat", cfg_file),
    ghat = load_reals(sel, "ghat", cfg_file),
    age_nodes = load_ints(sel, "age_nodes", cfg_file),
    yr_nodes = load_ints(sel, "yr_nodes", cfg_file),
    sel_phz = load_ints(sel, "sel_phz", cfg_file),
    sel_2nd_diff_wt = load_reals(sel, "sel_2nd_diff_wt", cfg_file),
    sel_dome_wt = load_reals(sel, "sel_dome_wt", cfg_file),
    q_prior = load_ints(qp, "q_prior", cfg_file),
    q_mu = load_reals(qp, "q_mu", cfg_file),
    q_sd = load_reals(qp, "q_sd", cfg_file),
    misc = misc,
    estimation = estimation_controls(
      load_int(est, "max_iterations", cfg_file), positive(load_float(est, "g_abstol", cfg_file), "g_abstol")
    ),
    penalties = penalty_controls(
      positive(load_float(pen, "rec_dev_sd", cfg_file), "rec_dev_sd"),
      non_negative(load_float(pen, "rec_dev_penalty_weight", cfg_file), "rec_dev_penalty_weight"),
      non_negative(load_float(pen, "sel_zero_mean_weight", cfg_file), "sel_zero_mean_weight"),
      non_negative(load_float(pen, "m_dev_node_weight", cfg_file), "m_dev_node_weight"),
      non_negative(load_float(pen, "agecomp_process_error", cfg_file), "agecomp_process_error")
    ),
    decision = decision_controls(
      load_reals(dec, "sb_bo_thresholds", cfg_file),
      load_reals(dec, "sb_bmsy_thresholds", cfg_file),
      load_reals(dec, "u_umsy_thresholds", cfg_file),
      load_int(dec, "age_floor", cfg_file),
      positive(load_float(dec, "age3_exploitation_limit", cfg_file), "age3_exploitation_limit"),
      positive(load_float(dec, "epsilon", cfg_file), "epsilon")
    )
  )

  projection = if (!is.null(cfg$projection)) {
    projection_control(load_reals(cfg$projection, "tac", cfg_file),
                       load_ints(cfg$projection, "pf_cntrl", cfg_file))
  } else {
    NULL
  }

  list(data = data, control = control, projection = projection)
}

#' Load benchmark parameter values from a TOML file.
#' @export
load_parameters = function(path) {
  if (!file.exists(path)) {
    stop(sprintf("Parameters file not found: %s", path))
  }
  cfg = parse_file(path)
  if (is.null(cfg$parameters)) {
    stop(sprintf("Key 'parameters' not found in %s", path))
  }
  as.numeric(unlist(cfg$parameters))
}

#' Export a trajectory table to Parquet.
#'
#' Requires the `arrow` R package. If it is not installed an explicit error is
#' raised rather than writing a different format under a `.parquet` name.
#' @export
write_parquet = function(filepath, table) {
  if (!requireNamespace("arrow", quietly = TRUE)) {
    stop("write_parquet requires the 'arrow' R package; no substitute format is written")
  }
  arrow::write_parquet(as.data.frame(table), filepath)
  invisible(filepath)
}

#' Export state arrays to Zarr.
#'
#' Requires the `zarr` R package (or an implementation exposing
#' `zarr::create_zarr`). If unavailable an explicit error is raised.
#' @export
write_zarr = function(zarr_dir, arrays) {
  if (!requireNamespace("zarr", quietly = TRUE)) {
    stop("write_zarr requires an R Zarr implementation; no substitute format is written")
  }
  stop("The R port does not yet implement the Zarr array layout; use writeRDS() or install a zarr writer")
}
