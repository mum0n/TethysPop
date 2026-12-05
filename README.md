# TethysPop.jl

A modular fisheries stock assessment and demographic dynamics toolkit in Julia.

## Overview

`TethysPop.jl` implements analytical and numerical methods for marine population dynamics, stock assessment, empirical diagnostics, and harvest control evaluation. It separates macroscopic phenomenological representations of aggregate biomass from structured demographic models that resolve age, size, ontogenetic stage, and developmental lags:

- **Statistical Catch-at-Age (`StatisticalCatchAtAge`)**: Forward-simulating age-structured population dynamics with multi-fleet Baranov catch equations, parametric and spline selectivity formulations, automatic differentiation via `ForwardDiff.jl`, phased L-BFGS optimization, and multi-fleet equilibrium reference points.
- **Biomass Dynamics (`BiomassDynamics`)**: Discrete-time surplus production models (Schaefer logistic difference equations) with seasonal survey timing calibrations and equilibrium reference points ($B_{\mathrm{MSY}}$, $F_{\mathrm{MSY}}$, $\mathrm{MSY}$).
- **Continuous Biomass Dynamics (`ContinuousBiomassDynamics`)**: Continuous-time logistic differential equation models integrated via semi-implicit Euler discretization to preserve non-negativity and upper carrying capacity bounds across arbitrary time steps $\Delta t$.
- **Cohort Analysis (`CohortAnalysis`)**: Backward cohort reconstruction methods including Pope's (1972) mid-year impulse approximation, exact Baranov Virtual Population Analysis (VPA), and ADAPT survey calibration.
- **Delay Differential Dynamics (`DelayDifferential`)**: Multi-stage continuous delay differential equation (DDE) systems resolving developmental lags, maternal reproductive delays, habitat-constrained density dependence, and pulsed seasonal removals (Choi 2023), paired with Deriso-Schnute delay-difference equations.
- **Stage Matrix Models (`StageMatrix`)**: Age- and stage-classified Leslie and Lefkovitch projection matrices with closed-form eigenanalysis for asymptotic growth rate $\lambda$, stable stage distributions, reproductive values, net reproductive rate $R_0$, generation time, and matrix elasticities (Caswell 2001).
- **Per-Recruit Analysis (`PerRecruit`)**: Yield-per-recruit (YPR) and spawning-biomass-per-recruit (SPR) equilibrium summations with root-finding for $F_{x\%}$ and $F_{\max}$ reference points (Gulland 1969).
- **Empirical Diagnostics (`Empirical`)**: Non-parametric and linear regression estimators including the Chapman-Robson (1960) minimum-variance unbiased survival estimator, weighted and unweighted catch curves, Leslie and DeLury depletion regressions, and Age-Length Key (ALK) conditional probability expansions.
- **Harvest Management (`Management`)**: Precautionary piecewise-linear harvest control rules (hockey-stick HCRs), interannual quota change constraints with limit-biomass overrides, and closed-loop Management Strategy Evaluation (MSE).
- **Stock Synthesis (`StockSynthesis`)**: Size- and age-structured assessment combining growth transition matrices with normal, lognormal, multinomial, Dirichlet-multinomial, and Poisson observation likelihoods.
- **Inference and Simulation (`InferenceBridge`, `SimulationEngine`)**: Unified estimation across maximum a posteriori (L-BFGS), Hamiltonian Monte Carlo (NUTS), and variational inference (ADVI) from a single `Turing.jl` model specification, coupled with forward/backward deterministic, agent-based, and Gillespie stochastic reaction projections.
- **Data Persistence**: CSV, TOML, Apache Parquet, and chunked Zarr storage integrated with a shared lakehouse namespace.

For mathematical definitions, dimensional specifications, assumptions, and API contracts across all submodules, refer to [TethysPop.md](TethysPop.md).

## Quick Start

```julia
using TethysPop

# Statistical Catch-at-Age assessment
model = StockModel("data/silverhake")
result = fit(model; verbose = true)
ref_points = calc_reference_points(model, result.x)
risk_table = decision_table(model, result.x)

# Discrete logistic surplus production
using TethysPop.BiomassDynamics
sim_bio = simulate_logistic_discrete(2000:2020, fill(10.0, 21); r = 0.35, k = 100.0)
msy_ref = logistic_msy_reference_points(0.35, 100.0)

# Size-structured stock synthesis
using TethysPop.StockSynthesis
size_classes = make_size_classes(10.0, 120.0, 15)
growth = GrowthParameters(130.0, 0.15; t0 = -0.5, cv = 0.1)
sz_model = SizeStructuredModel(size_classes, growth, 10, 2, 1; m = 0.2)
rp = size_msy_reference_points(sz_model)
result_map = fit_size_structured(obs_catch, obs_indices, size_comps; method = :map)

# Age-structured stock synthesis
ac = AgeCompositionData([10, 20, 15, 5]; ages = [1, 2, 3, 4])
age_res = fit_age_synthesis(obs_catch, obs_indices, [ac]; method = :map)

# Multi-stage delay differential equations (DDE)
using TethysPop.DelayDifferential
dde_cfg = load_dde_config("data/snowcrab/dde.toml")
dde_sim = simulate_dde_system(dde_cfg, (0.0, 10.0); dt = 1.0 / 12.0)

# Empirical diagnostics and harvest control (MSE)
using TethysPop.Empirical
using TethysPop.Management
cr = chapman_robson(ages, catches)
hcr = HockeyStickHCR(1000.0, 2500.0, 0.05, 0.30)
mse_res = simulate_mse(2020:2035, hcr; r = 0.35, k = 100.0)

# Retrospective analysis and visualization
retro_bio = retrospective_analysis(2000:2020, catches; n_peels = 4)
plot_retrospective(retro_bio)
plot_state_variables(sim_bio)

# Columnar and multidimensional array persistence
# Relative paths resolve under the TethysPop lakehouse namespace.
write_parquet("silverhake/trajectories.parquet", model, result.x)
write_zarr("silverhake/state.zarr", model, result.x)
```

## Pluto Workflows

Interactive workflow notebooks are maintained in [notebooks/](notebooks/):

- **Silver Hake Assessment**: [`notebooks/StatisticalCatchAtAge_silver_hake_workflow.jl`](notebooks/StatisticalCatchAtAge_silver_hake_workflow.jl)
  Multi-gear age-structured synthesis with phased automatic differentiation and forward projections.
- **Cusk Assessment**: [`notebooks/StatisticalCatchAtAge_cusk_workflow.jl`](notebooks/StatisticalCatchAtAge_cusk_workflow.jl)
  Four-fleet model with time-varying catchability random walks and Baranov equilibrium reference points.
- **Biomass Dynamics (Discrete)**: [`notebooks/biomass_dynamics_workflow.jl`](notebooks/biomass_dynamics_workflow.jl)
  Scotian Shelf snow crab biomass data ingestion, discrete Schaefer surplus production simulations, and equilibrium reference points.
- **Biomass Dynamics (Continuous)**: [`notebooks/biomass_dynamics_continuous_workflow.jl`](notebooks/biomass_dynamics_continuous_workflow.jl)
  Continuous-time logistic differential equation dynamics with semi-implicit Euler integration and state-space observation likelihoods.
- **Cohort Analysis**: [`notebooks/cohort_analysis_workflow.jl`](notebooks/cohort_analysis_workflow.jl)
  Backward reconstruction of gadoid numbers-at-age and fishing mortality via Pope's approximation, exact Baranov VPA, and ADAPT calibration.
- **Delay Differential Dynamics**: [`notebooks/delay_differential_workflow.jl`](notebooks/delay_differential_workflow.jl)
  Continuous six-stage developmental and maternal lag DDE simulations with seasonal pulse removals (Choi 2023).
- **Delay Difference Dynamics**: [`notebooks/delay_difference_workflow.jl`](notebooks/delay_difference_workflow.jl)
  Deriso-Schnute delay-difference biomass dynamics driven by male recruitment ($M_1$) extracted from the continuous DDE system.
- **Stage Matrix Demography**: [`notebooks/stage_matrix_leslie_workflow.jl`](notebooks/stage_matrix_leslie_workflow.jl)
  Age- and stage-structured Leslie and Lefkovitch matrix demography, stable stage distributions, reproductive values, and elasticities.
- **Empirical Assessment & HCR Methods**: [`notebooks/empirical_and_hcr_methods.jl`](notebooks/empirical_and_hcr_methods.jl)
  Chapman-Robson survival, linear catch curves, Leslie/DeLury depletion, Age-Length Keys, and hockey-stick HCR stabilizers.
- **Stock Synthesis**: [`notebooks/StockSynthesis_workflow.jl`](notebooks/StockSynthesis_workflow.jl)
  Bayesian and maximum a posteriori inference across size- and age-structured observation sets.

To launch an interactive session:
```julia
import Pluto
Pluto.run(notebook = "notebooks/biomass_dynamics_workflow.jl")
```
