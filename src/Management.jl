# ------------------------------------------------------------------------------------
# Module for harvest control rules and closed-loop management strategy evaluation.
# ------------------------------------------------------------------------------------

"""
    TethysPop.Management

Precautionary harvest control rules and closed-loop Management Strategy Evaluation (MSE):
- Piecewise-linear hockey-stick harvest control rules parameterized by limit and
  precautionary biomass thresholds.
- Interannual TAC change constraints with precautionary limit-biomass overrides.
- Closed-loop operating-model feedback simulation and Bayesian state-space feedback models.
"""
module Management

using LinearAlgebra
using Statistics
using Random
using Distributions
using Turing

export HockeyStickHCR, eval_hcr, apply_tac_stabilizer
export MseResult, simulate_mse, bayesian_mse_feedback

include("harvest_control.jl")

end # module Management
