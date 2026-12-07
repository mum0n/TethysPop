# TethysPop.R
# Loader for the R port of TethysPop.jl: fisheries stock assessment,
# population dynamics, harvest control, inference, and simulation.
#
# Source this file from an R session:
#     source("R/TethysPop.R")
#
# Bayesian methods use NIMBLE. Deterministic methods use base R and Matrix.

.tethyspop_source_dir = local({
  ofile = tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(ofile)) getwd() else dirname(normalizePath(ofile))
})

.tethyspop_files = c(
  "config.R",
  "solvers.R",
  "storage.R",
  "scaa_model.R",
  "scaa_dynamics.R",
  "scaa_estimation.R",
  "scaa_io.R",
  "scaa_bayesian.R",
  "inference_bridge.R",
  "nimble_models.R",
  "biomass_dynamics.R",
  "continuous_biomass_dynamics.R",
  "cohort_analysis.R",
  "stage_matrix.R",
  "per_recruit.R",
  "empirical.R",
  "harvest_control.R",
  "delay_difference.R",
  "delay_differential.R",
  "stock_synthesis.R",
  "simulation_engine.R",
  "retrospective.R",
  "visualization.R"
)

for (.tethyspop_file in .tethyspop_files) {
  source(file.path(.tethyspop_source_dir, .tethyspop_file), local = FALSE)
}
rm(.tethyspop_file)
