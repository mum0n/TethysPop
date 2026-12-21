"""
    TethysPop

Modular fisheries stock assessment, population dynamics, and management analysis toolkit in Julia.
"""
module TethysPop

include("storage.jl")

# Typed configuration accessors: user-level parameters are read from TOML files,
# and missing keys raise an error rather than falling back to compiled-in defaults.
include("Config.jl")

# Numeric root-finding: shared scalar and vector Newton solvers.
include("Solvers.jl")

# Inference bridge: single Turing model specification across Optim, NUTS, and ADVI.
include("InferenceBridge.jl")

# Domain submodules
include("StatisticalCatchAtAge.jl")
include("BiomassDynamics.jl")
include("ContinuousBiomassDynamics.jl")
include("CohortAnalysis.jl")
include("DelayDifferential.jl")
include("Empirical.jl")
include("Management.jl")
include("StageMatrix.jl")
include("PerRecruit.jl")
include("SimulationEngine.jl")
include("StockSynthesis.jl")

using LinearAlgebra
using Statistics
using Random
using UnicodePlots

using .StatisticalCatchAtAge
using .BiomassDynamics
using .CohortAnalysis
using .DelayDifferential
using .Empirical
using .Management
using .StockSynthesis
# These three are re-exported below; without the `using`, the export statements
# would name bindings that do not exist in this module.
using .InferenceBridge
using .StageMatrix
using .PerRecruit

# Re-export submodules for namespaced access
export StatisticalCatchAtAge
export BiomassDynamics, ContinuousBiomassDynamics
export CohortAnalysis
export DelayDifferential
export Empirical
export Management
export StageMatrix, PerRecruit, SimulationEngine
export StockSynthesis

# Re-export StatisticalCatchAtAge API
export StockData, StockControl, ProjectionControl, StockModel
export EstimationControls, PenaltyControls, DecisionControls
export PhaseContext, ParameterLayout, ObjectiveComponents
export FitResult, MSYEquilibrium, DecisionMetrics
export load_dataset, load_parameters, write_report, write_parquet, write_zarr
export resolve_output_path
export plogis, calc_selectivities, calc_total_mortality, calc_numbers_at_age
export calc_fishery_observations, calc_age_proportions
export calc_survey_observations, calc_stock_recruitment, objective_function
export solve_baranov_f, calc_reference_points, calc_equilibrium_point
export fit, project_population, decision_table, simulate_data
export bayesian_statistical_catch_at_age

# Re-export BiomassDynamics API
export LogisticDiscreteResult
export logistic_step, logistic_step_frac, simulate_logistic_discrete
export logistic_msy_reference_points
export bayesian_logistic_discrete

# Re-export CohortAnalysis API
export VpaResult, AdaptResult, popes_cohort_analysis, standard_vpa, adapt_vpa
export bayesian_cohort_analysis, bayesian_adapt_vpa

# Re-export DelayDifferential API
export DdeModelConfig, load_dde_config, dde_derivatives, simulate_dde_system
export bayesian_delay_differential_model
export DelayDifferenceConfig, DelayDifferenceResult
export delay_difference_step, simulate_delay_difference, extract_annual_recruitment
export bayesian_delay_difference_model

# Re-export Empirical API
export ChapmanRobsonResult, CatchCurveResult, chapman_robson, catch_curve_linear
export bayesian_catch_curve
export LeslieResult, DeLuryResult, leslie_depletion, delury_depletion
export bayesian_leslie_depletion, bayesian_delury_depletion
export AlkResult, compute_alk_matrix, apply_age_length_key

# Re-export Management API
export HockeyStickHCR, eval_hcr, apply_tac_stabilizer
export MseResult, simulate_mse, bayesian_mse_feedback

# Re-export StageMatrix API
export StageMatrixConfig, StageMatrixResult, load_stage_matrix_config
export build_projection_matrix, project_stage_matrix
export net_reproductive_rate, generation_time, stable_stage_distribution
export reproductive_value, stage_elasticities
export bayesian_stage_matrix_model

# Re-export PerRecruit API
export PerRecruitConfig, PerRecruitResult, load_per_recruit_config
export per_recruit_trajectory, yield_per_recruit, spawn_biomass_per_recruit
export exploitation_rate, f_percent_spawning, f_msy_proxy, per_recruit_result
export bayesian_per_recruit_model

# Diagnostics and visualization
include("retrospective.jl")
include("visualization.jl")

export mohn_rho, RetrospectiveResult, retrospective_analysis
export plot_trajectory, plot_trajectory!, plot_state_variables, plot_retrospective
export plot_fishery_predictions, plot_fishery_footprint
export TethysPop

end # module TethysPop
