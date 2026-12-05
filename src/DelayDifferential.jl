# ------------------------------------------------------------------------------------
# Module for continuous multi-stage delay differential and delay-difference models.
# ------------------------------------------------------------------------------------

"""
    TethysPop.DelayDifferential

Continuous stage- and sex-structured delay differential equation (DDE) population
dynamics (Choi 2023) and Deriso-Schnute delay-difference dynamics (Deriso 1980;
Schnute 1985):
- Multi-stage coupled DDE systems resolving 1-year moult lags and 7–9 year maternal
  reproductive delays with cubic Hermite history interpolation.
- First-order natural mortality and second-order habitat-constrained crowding mortality.
- Intra-annual time steps with impulsive seasonal catch removals.
- Deriso-Schnute delay-difference projections and Bayesian state-space inference.
"""
module DelayDifferential

using LinearAlgebra
using Statistics
using Distributions
using Turing
using ..Config

export DdeModelConfig, load_dde_config
export dde_derivatives, simulate_dde_system
export bayesian_delay_differential_model
export DelayDifferenceConfig, DelayDifferenceResult
export delay_difference_step, simulate_delay_difference, extract_annual_recruitment
export bayesian_delay_difference_model

include("delay_differential.jl")
include("delay_difference.jl")

end # module DelayDifferential
