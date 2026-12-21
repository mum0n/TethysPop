# Smoke test for the R port (deterministic methods only).
# Run from the TethysPop project root:
#     Rscript R/test_port.R

source("R/TethysPop.R")

## Surplus production
sim = simulate_logistic_discrete(2000:2020, rep(10, 21), r = 0.35, k = 100)
stopifnot(length(sim$biomass) == 21L, all(sim$biomass >= 0))
rp = logistic_msy_reference_points(0.35, 100)
stopifnot(abs(rp$bmsy - 50) < 1e-12, abs(rp$msy - 8.75) < 1e-12,
          abs(rp$umsy - (1 - exp(-0.175))) < 1e-12,
          abs(rp$u_harvest - rp$msy / rp$bmsy) < 1e-12)

## Stage matrix
A = build_projection_matrix(
  fertility = c(0, 0, 2, 5), survival = c(0.5, 0.6, 0.7, 0.8),
  retention = c(0.2, 0.2, 0.3, 0.5), transition = c(0.6, 0.6, 0.5, 0.2)
)
proj = project_stage_matrix(
  n_years = 20, initial_abundance = c(500, 300, 150, 80),
  stage_weights = c(0.1, 0.5, 1.5, 3.0), maturity = c(0, 0.2, 0.8, 1.0),
  A = A
)
stopifnot(proj$growth_rate > 0, abs(sum(stable_stage_distribution(A)) - 1) < 1e-10,
          abs(sum(stage_elasticities(A)) - 1) < 1e-10)

## Per recruit
ages = 1:12
ypr = yield_per_recruit(ages, rep(1, 12), rep(1, 12), rep(1, 12),
                        rep(0.2, 12), rep(0.5, 12), f_mult = 1)
stopifnot(is.finite(ypr), ypr > 0)
f40 = f_percent_spawning(ages, rep(1, 12), rep(1, 12), rep(1, 12),
                         rep(0.2, 12), rep(0.5, 12), percent = 40)
stopifnot(f40 > 0)

## Empirical estimators
cr = chapman_robson(3:12, round(100 * exp(-0.4 * (0:9))))
stopifnot(cr$z > 0, cr$n > 0)
cc = catch_curve_linear(3:12, round(100 * exp(-0.4 * (0:9))))
stopifnot(cc$z > 0)

## Depletion
effort = c(20, 18, 16, 15, 13, 12, 10)
n_left = 1000
catch = numeric(length(effort))
for (i in seq_along(effort)) {
  catch[i] = n_left * 0.01 * effort[i]
  n_left = n_left - catch[i]
}
les = leslie_depletion(catch, effort)
stopifnot(les$q > 0, les$n0 > 0)

## Cohort analysis
catches = matrix(c(100, 80, 60, 40, 50, 40, 30, 20, 25, 20, 15, 10), nrow = 3, ncol = 4)
M = 0.2
pope = popes_cohort_analysis(catches, M, terminal_f = rep(0.3, 3))
vpa = standard_vpa(catches, M, terminal_f = rep(0.3, 3))
stopifnot(all(dim(pope$N) == c(3, 4)), all(dim(vpa$F) == c(3, 4)),
          all(is.finite(pope$N)), all(is.finite(vpa$N)))

survey = matrix(c(10, 8, 6, 4, 5, 4, 3, 2, 2.5, 2, 1.5, 1), nrow = 3, ncol = 4)
adapt = adapt_vpa(catches, survey, M, init_terminal_f = rep(0.3, 3))
stopifnot(is.finite(adapt$ssq))

## Delay difference
cfg = DelayDifferenceConfig(exp(-0.2), 0.36, 0.8, 1.0)
dd = simulate_delay_difference(2000:2010, rep(10, 11), rep(50, 11), cfg, b0 = 400)
stopifnot(length(dd$biomass) == 11L, all(dd$biomass >= 0))

## DDE
dde_cfg = DdeModelConfig(
  num_stages = 6, lags = c(7, 8, 9),
  k_carrying_capacity = c(100, 80, 60, 50, 40, 30),
  natural_mortality = rep(0.2, 6),
  density_mortality = rep(0.05, 6),
  transition_rates = c(0.8, 0.8, 0.8, 0.8),
  reproduction_weights_m = c(0.1, 0.1, 0.1),
  reproduction_weights_f = c(0.1, 0.1, 0.1)
)
dde = simulate_dde_system(dde_cfg, c(0, 2), dt = 1 / 12)
stopifnot(all(dim(dde$states) == c(25, 6)), all(is.finite(dde$states)))

## Harvest control and MSE
hcr = HockeyStickHCR(100, 250, 0.05, 0.30)
stopifnot(abs(eval_hcr(hcr, 50) - 0.05) < 1e-12,
          abs(eval_hcr(hcr, 300) - 0.30) < 1e-12)
mse = simulate_mse(2020:2040, hcr, r = 0.35, k = 100, b0 = 80, seed = 1)
stopifnot(length(mse$true_biomass) == 21L)

## Projection engine
params = projection_parameters(
  n_groups = 3, weights = c(0.1, 0.5, 1.0), maturity = c(0, 0.5, 1),
  fertility = c(0, 1, 2), natural_mortality = 0.2,
  advance = c(0.5, 0.5, 0), retention = c(0.2, 0.2, 0.5),
  harvest_rate = 0.1, initial_numbers = c(100, 50, 20)
)
state = projection_state(c(100, 50, 20), 1)
traj = project_state(params, state, n_years = 5)
stopifnot(length(traj) == 6L, all(vapply(traj, function(s) s$biomass, numeric(1)) >= 0))

## Backward projection inverts the forward map
state2 = projection_state(c(50, 30, 10), 1)
fwd = project_state(params, state2, n_years = 3)
back = project_state(params, fwd[[4]], direction = "backward", n_years = 3)
stopifnot(max(abs(back[[4]]$numbers - state2$numbers)) < 1e-8)

## Continuous biomass
cont = integrate_continuous_biomass(0.35, 100, 80, rep(5, 12), dt = 1 / 12)
stopifnot(length(cont$biomass) == 13L, all(cont$biomass >= 0),
          all(cont$biomass <= 100 + 1e-8))

## Configuration parsing
tf = tempfile(fileext = ".toml")
writeLines(c("[dde]", "num_stages = 6", "lags = [7, 8, 9]", "flag = true"), tf)
cfg = parse_file(tf)
sec = require_section(cfg, "dde", tf)
stopifnot(load_int(sec, "num_stages", tf) == 6L,
          length(load_reals(sec, "lags", tf)) == 3L,
          isTRUE(load_bool(sec, "flag", tf)))
unlink(tf)

## Lakehouse path resolution
root = tempdir()
pth = resolve_output_path("silver/test.zarr", lakehouse_root = root)
expected_root = suppressWarnings(normalizePath(file.path(root, "TethysPop"),
                                               winslash = "/", mustWork = FALSE))
stopifnot(startsWith(pth, expected_root))
escaped = tryCatch({
  resolve_output_path("../escape", lakehouse_root = root)
  FALSE
}, error = function(e) TRUE)
stopifnot(escaped)

## Age-length key
alk = compute_alk_matrix(matrix(c(10, 0, 5, 5), nrow = 2, byrow = TRUE))
alk_res = apply_age_length_key(alk, c(100, 50))
stopifnot(abs(sum(alk_res$age_proportions) - 1) < 1e-12)

## Gillespie SSA
net = build_reaction_network(params)
ssa = simulate_ssa(net, c(100, 50, 20), t_end = 2, n_bins = 10, seed = 3)
stopifnot(nrow(ssa$states) == 10L, all(ssa$states >= 0))

## SCAA construction, objective, Baranov solver, and reference points
ds = load_dataset("data/silverhake")
m = stock_model(ds$data, ds$control, ds$projection)
stopifnot(m$ny > 0, m$layout$n > 0,
          is.finite(objective_function(m, m$x0)$f))
ft = solve_baranov_f(50, 0.3, matrix(1, 1, m$nages), rep(100, m$nages),
                     m$avg_wt)
stopifnot(length(ft) == 1L, is.finite(ft[1]), ft[1] > 0)
p0 = unpack(m$layout, m$x0)
lead0 = leading_parameters(m, p0$theta)
ls0 = calc_selectivities(m, p0$sel_par)
mort0 = calc_total_mortality(m, ls0, p0$log_ft_pars, p0$log_m_nodes, lead0$M,
                             phase_context(m$layout$max_phase, TRUE))
ref0 = calc_reference_points(m, mort0, ls0)
stopifnot(is.finite(ref0$bo), ref0$bo > 0, ref0$umsy > 0)

## Stock synthesis primitives
sc = make_size_classes(10, 120, 15)
gr = growth_parameters(130, 0.15, t0 = -0.5, cv = 0.1)
G = size_transition_matrix(gr, sc)
stopifnot(all(abs(colSums(G) - 1) < 1e-12))
sel = size_selectivity(sc$midpoint, c(60, 0.2), type = "logistic")
stopifnot(all(sel >= 0 & sel <= 1))
mdl = size_structured_model(sc, gr, n_years = 10, n_fleets = 2, n_surveys = 1)
rp_size = size_msy_reference_points(mdl)
stopifnot(rp_size$msy >= 0, rp_size$fmsy > 0)
ac = age_composition_data(c(10, 20, 15, 5), ages = 1:4)
stopifnot(abs(sum(age_proportions(ac)) - 1) < 1e-12)
msl = multi_series_likelihood(list(1:3), list(1:3), c("normal"))
stopifnot(total_nll(msl) == 0)

## Retrospective analysis: peels are re-estimated against a survey series,
## so rho is defined.
base_sim = simulate_logistic_discrete(2000:2010, rep(10, 11),
                                      r = 0.35, k = 100, b0 = 80)
retro = retrospective_analysis(2000:2010, rep(10, 11), n_peels = 3,
                               r = 0.35, k = 100, b0 = 80,
                               survey_index = base_sim$biomass_post + 1)
stopifnot(length(retro$peel_labels) == 4L, is.finite(retro$rho_biomass))

cat("R port smoke test passed\n")
