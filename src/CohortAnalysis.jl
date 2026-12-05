# ------------------------------------------------------------------------------------
# Module for Cohort Analysis and Virtual Population Analysis (VPA).
# ------------------------------------------------------------------------------------

"""
    TethysPop.CohortAnalysis

Backward cohort reconstruction and Virtual Population Analysis:
- Pope's (1972) mid-year impulse cohort approximation.
- Exact Gulland (1965) / Baranov (1918) VPA solved via [`Solvers.solve_scalar_root`](@ref).
- ADAPT conditional maximum likelihood survey calibration (Gavaris 1988).
- Bayesian state-space cohort analysis and ADAPT VPA in `Turing.jl`.
"""
module CohortAnalysis

using LinearAlgebra
using Statistics
using Distributions
using Turing
using Optim
using ..Solvers

export VpaResult, AdaptResult
export popes_cohort_analysis, standard_vpa, adapt_vpa
export bayesian_cohort_analysis, bayesian_adapt_vpa

include("cohort_analysis.jl")

end # module CohortAnalysis
