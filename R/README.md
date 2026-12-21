# TethysPop R port

This directory ports the core methods of `TethysPop.jl` to R. Bayesian
inference uses NIMBLE; deterministic methods use base R and, where needed, the
`Matrix` package.

Load the port from the `TethysPop` project root:

```r
source("R/TethysPop.R")
```

The loader sources every file in the order listed in `R/TethysPop.R`.

## Conventions

The port follows the style of `thermodynamics_onsager/R/onsagernetwork.R`:

- `=` for assignment;
- roxygen-style `#'` documentation above exported functions;
- section banners for major blocks;
- explicit `stop()` calls with the offending value or dimension in the
  message, rather than clamping, recycling, or silent coercion;
- base R data structures (lists, vectors, matrices), with `Matrix` only where
  sparse or structured linear algebra is required.

## File mapping

| R file | Julia source |
| :--- | :--- |
| `TethysPop.R` | `TethysPop.jl` (loader) |
| `config.R` | `Config.jl`, `Tethys.Config` |
| `solvers.R` | `Solvers.jl` |
| `storage.R` | `storage.jl` |
| `scaa_model.R` | `model.jl` |
| `scaa_dynamics.R` | `dynamics.jl`, `selectivity.jl`, `splines.jl`, `stats.jl` |
| `scaa_estimation.R` | `objective.jl`, `baranov_msy.jl`, `estimation.jl`, `simulation_projection.jl`, `report.jl` |
| `scaa_io.R` | `io.jl` |
| `scaa_bayesian.R` | `bayesian_scaa.jl` (reduced NIMBLE specification) |
| `inference_bridge.R` | `InferenceBridge.jl` |
| `nimble_models.R` | Turing model specifications |
| `biomass_dynamics.R` | `biomass_dynamics.jl` |
| `continuous_biomass_dynamics.R` | `ContinuousBiomassDynamics.jl` |
| `cohort_analysis.R` | `cohort_analysis.jl` |
| `stage_matrix.R` | `StageMatrix.jl` |
| `per_recruit.R` | `PerRecruit.jl` |
| `empirical.R` | `catch_curve.jl`, `depletion.jl`, `age_length_key.jl` |
| `harvest_control.R` | `harvest_control.jl` |
| `delay_difference.R` | `delay_difference.jl` |
| `delay_differential.R` | `delay_differential.jl` |
| `stock_synthesis.R` | `size_structure.jl`, `size_composition.jl`, `multilike.jl`, `size_estimation.jl`, `age_synthesis.jl` |
| `simulation_engine.R` | `simulation_engine.jl` |
| `retrospective.R` | `retrospective.jl` |
| `visualization.R` | `visualization.jl` |

## Coverage

Implemented in R:

- TOML configuration parsing and typed accessors for the TOML subset used by
  the project;
- scalar and vector root finding;
- output path resolution for the Tethys lakehouse namespace;
- discrete and continuous logistic surplus production, reference points, and
  forward simulation;
- Pope's cohort analysis, exact Baranov VPA, and ADAPT calibration;
- Lefkovitch/Leslie projection and the closed-form demographic summaries
  (growth rate, stable stage distribution, reproductive value, net reproductive
  rate, generation time, elasticities);
- yield- and spawning-biomass-per-recruit, `F_40`, and `F_max`;
- Chapman-Robson survival, log-linear catch curves, Leslie and DeLury
  depletion, and age-length keys;
- hockey-stick harvest control rules, TAC stabilization, and closed-loop MSE;
- Deriso-Schnute delay-difference dynamics;
- the six-stage delay differential system with cubic Hermite history
  interpolation and impulsive removals;
- deterministic forward/backward projection, a binomial agent projection, and a
  time-binned Gillespie SSA;
- base-R plotting helpers.

Additional implemented pieces:

- SCAA: data and control containers, the full parameter layout, selectivity
  types 0--8 and 11--12, Baranov dynamics, objective components, equilibrium
  reference points, phased L-BFGS-B fitting, TAC projection and decision
  tables, TOML/CSV dataset loading, and a text report writer;
- StockSynthesis: size classes, growth transitions, selectivity, composition
  likelihoods, multi-series likelihoods, size-based MSY reference points,
  age-composition data, NIMBLE size- and age-structured specifications, and
  fitting wrappers;
- retrospective peels and Mohn's rho for surplus production and ADAPT VPA.

NIMBLE specifications are provided for the discrete logistic, continuous
logistic, delay-difference, catch-curve, Leslie depletion, stage-matrix,
per-recruit, and reduced SCAA models.

Known gaps and differences:

- Bayesian DDE inference is not ported: NIMBLE has no delay differential
  equation solver, and the port does not substitute a different model.
- The NIMBLE SCAA specification is reduced to a single gear with aggregate
  catch and survey likelihoods; age-composition likelihoods and the multi-gear
  layout remain in the deterministic SCAA port.
- `fit_vi` is unavailable (see below).
- `write_parquet` requires the `arrow` R package; `write_zarr` raises an
  explicit error until a Zarr writer is available. Neither function writes a
  different format under the requested name.
- SCAA `simulate_data` is not ported.
- The cubic spline in R is a clamped cubic with zero end derivatives; the
  bicubic selectivity type 5 is implemented as a separable cubic interpolation.
  The Julia implementation uses `Interpolations.jl` bicubic interpolation.
- The R SCAA optimizer uses finite-difference gradients rather than
  ForwardDiff, so the Newton tolerance for reference points is 1e-7 rather
  than the Julia 1e-8.

## NIMBLE differences

- `fit_map` estimates the mode with `stats::optim(method = "L-BFGS-B")` over a
  named parameter vector, evaluating the compiled NIMBLE model's log
  probability at each trial value. Out-of-support values receive a smooth
  quadratic penalty so the line search returns toward the initial point.
- `sample_posterior` builds and compiles an MCMC configuration and runs
  `nimble::runMCMC`.
- `fit_vi` raises an error. NIMBLE has no ADVI equivalent, and the port does
  not silently substitute another algorithm. The available engines are named
  in the error.
- `estimate(model, x0, method = "map" | "mcmc" | "vi")` is the dispatch point.

## Simulation engine differences

The Julia engine uses Catalyst.jl and JumpProcesses.jl. The R port implements
the reaction network directly with a time-binned Gillespie algorithm
(`simulate_ssa`) and a binomial agent projection (`run_agent_projection`).
Parameter ensembles are stored with `saveRDS`/`readRDS` rather than Zarr; the
format difference is explicit and documented in the function help.

## Exploitation fractions

`logistic_msy_reference_points` returns two distinct fractions:

- `umsy = 1 - exp(-F_MSY)`, the fraction of a cohort taken over a year under the
  instantaneous rate `F_MSY`;
- `u_harvest = MSY / B_MSY = F_MSY`, the equilibrium catch-to-biomass fraction
  of the discrete map.

Both the Julia implementation and the R port now return both quantities. The
earlier Julia implementation returned only `r/2` under the name `umsy`, while
the earlier R port returned the cohort fraction. The continuous biomass module
uses `umsy = 1 - exp(-F_MSY)` and does not report `u_harvest`.

## Testing

The deterministic port is exercised by `R/test_port.R`, which runs under R
4.6.2 via `make r-check` (or `Rscript R/test_port.R`) and currently passes. It
covers surplus production, stage-matrix demography, per-recruit analysis,
catch curves, depletion, cohort analysis and ADAPT, delay-difference dynamics,
the DDE integrator, harvest control and MSE, forward/backward projection,
continuous biomass, configuration parsing, lakehouse path resolution,
age-length keys, and the Gillespie SSA.

The NIMBLE model specifications have not been executed because NIMBLE is not
installed in the development environment. Install it with
`install.packages("nimble")` before using `fit_map`, `sample_posterior`, or the
`bayesian_*` wrappers.
