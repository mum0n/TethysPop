# ------------------------------------------------------------------------------------
# Module for discrete-time logistic surplus production models.
# ------------------------------------------------------------------------------------

"""
    TethysPop.BiomassDynamics

Discrete-time surplus production models treating exploitable stock biomass as an
aggregate state variable:
- Schaefer (1954) discrete logistic dynamics with seasonal survey timing adjustments.
- Stationary equilibrium biological reference points (``B_{\\mathrm{MSY}}``,
  ``F_{\\mathrm{MSY}}``, ``\\mathrm{MSY}``, ``U_{\\mathrm{MSY}}``).
- Bayesian state-space inference in `Turing.jl`.
"""
module BiomassDynamics

using LinearAlgebra
using Statistics
using Distributions
using Turing

export LogisticDiscreteResult
export logistic_step, logistic_step_frac, simulate_logistic_discrete
export logistic_msy_reference_points
export bayesian_logistic_discrete

include("biomass_dynamics.jl")

end # module BiomassDynamics
