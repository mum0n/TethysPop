# ------------------------------------------------------------------------------------
# Main Statistical Catch-at-Age Module
# ------------------------------------------------------------------------------------

"""
    TethysPop.StatisticalCatchAtAge

Age-structured statistical catch-at-age forward simulation and estimation framework:
- Parameter layout, bounded transformations, and sequential estimation phases.
- Multi-fleet Baranov catch equations, age-composition likelihoods, and survey indices.
- Multi-gear MSY equilibrium reference points and Baranov fishing mortality inversion.
- Phased `ForwardDiff.jl` automatic differentiation optimization via L-BFGS.
- Probabilistic decision tables, forward projections, and simulation testing.
- Columnar and multidimensional array persistence (Apache Parquet and Zarr).
"""
module StatisticalCatchAtAge

using LinearAlgebra
using Statistics
using Random
using Printf
using SpecialFunctions
using ForwardDiff
using Optim
using TOML
using DataFrames
using Distributions
using Turing
using Interpolations
using DataInterpolations
using Parquet2
using Roots
using ..Config
using ..Solvers
# Persistence helpers live in the parent module (src/storage.jl); report.jl
# references them, so bind them here instead of relying on a name that is not
# in this submodule's namespace.
import ..resolve_output_path, .._resolve_zarr_output_path
using Zarr

# Primary model definitions
export StockData, StockControl, ProjectionControl, StockModel
export EstimationControls, PenaltyControls, DecisionControls
export PhaseContext, ParameterLayout, ObjectiveComponents
export FitResult, MSYEquilibrium, DecisionMetrics

# File I/O & Storage
export load_dataset, load_parameters
export write_report, write_parquet, write_zarr

# Core modeling & dynamics
export plogis, calc_selectivities, calc_total_mortality, calc_numbers_at_age
export calc_fishery_observations, calc_age_proportions
export calc_survey_observations, calc_stock_recruitment
export objective_function
export bayesian_statistical_catch_at_age

# Reference points & optimization
export solve_baranov_f, calc_reference_points, calc_equilibrium_point
export fit, project_population, decision_table, simulate_data

# Include component sources
include("stats.jl")
include("splines.jl")
include("io.jl")
include("model.jl")
include("selectivity.jl")
include("dynamics.jl")
include("objective.jl")
include("baranov_msy.jl")
include("simulation_projection.jl")
include("estimation.jl")
include("report.jl")
include("bayesian_scaa.jl")

end # module StatisticalCatchAtAge
