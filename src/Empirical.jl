# ------------------------------------------------------------------------------------
# Module wrapper for empirical fisheries assessment methods.
# ------------------------------------------------------------------------------------

"""
    TethysPop.Empirical

Empirical assessment estimators for mortality, initial abundance, and age-length
conversion:
- Chapman-Robson (1960) minimum-variance unbiased survival and total mortality estimator.
- Weighted and unweighted linear catch-curve regressions.
- Leslie (1939) and DeLury (1947) cumulative depletion regressions.
- Age-Length Key (ALK) conditional probability matrices and length-frequency expansions.
"""
module Empirical

using LinearAlgebra
using Statistics
using Distributions
using Turing

export ChapmanRobsonResult, CatchCurveResult, chapman_robson, catch_curve_linear
export bayesian_catch_curve
export LeslieResult, DeLuryResult, leslie_depletion, delury_depletion
export bayesian_leslie_depletion, bayesian_delury_depletion
export AlkResult, compute_alk_matrix, apply_age_length_key

include("catch_curve.jl")
include("depletion.jl")
include("age_length_key.jl")

end # module Empirical
