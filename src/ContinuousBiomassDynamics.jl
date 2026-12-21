# ------------------------------------------------------------------------------------
# Continuous-time logistic biomass dynamics.
#
# Formulates the aggregate surplus production ODE:
#     dB/dt = r B (1 - B/K) - Y(t)   or   dB/dt = r B (1 - B/K) - F(t) B
# where Y(t) is instantaneous removal rate [mass * time^-1] and F(t) is instantaneous
# fishing mortality [time^-1]. Interval catch mass C_t [mass] over step dt corresponds
# to mean removal rate Y_t = C_t / dt.
# ------------------------------------------------------------------------------------

"""
    TethysPop.ContinuousBiomassDynamics

Continuous-time logistic biomass dynamics with semi-implicit Euler integration,
stationary equilibrium reference points, stochastic ensemble simulation, and Bayesian
state-space inference.
"""
module ContinuousBiomassDynamics

using LinearAlgebra
using Statistics
using Distributions
using Turing
using Random
import ..Config

export ContinuousBiomassConfig, ContinuousBiomassResult
export load_continuous_biomass_config
export logistic_growth_ode!, integrate_continuous_biomass
export continuous_msy_reference_points, simulate_continuous_biomass
export bayesian_continuous_logistic_model

"""
    ContinuousBiomassConfig

Configuration container for the continuous-time logistic biomass model, populated from
a TOML file via [`load_continuous_biomass_config`](@ref).

# Fields
- `r::Float64`: Intrinsic specific growth rate [``\\mathrm{time}^{-1}``] (``0 < r < 10``).
- `k::Float64`: Environmental carrying capacity [mass] (``k > 0``).
- `b0::Float64`: Initial biomass [mass] (``0 \\le b_0 \\le 2 k``).
- `n_hours::Int`: Number of discrete integration steps in the horizon.
- `dt::Float64`: Integration step duration ``\\Delta t`` [time] (``0 < \\Delta t \\le 10``).
- `catches::Vector{Float64}`: Interval removal mass ``C_t`` [mass] harvested across
  ``[t, t + \\Delta t]``, corresponding to average removal rate ``\\bar{Y}_t = C_t / \\Delta t``
  [``\\mathrm{mass} \\cdot \\mathrm{time}^{-1}``].
- `survey_q::Float64`: Survey catchability coefficient (``q > 0``).
"""
struct ContinuousBiomassConfig
    r::Float64
    k::Float64
    b0::Float64
    n_hours::Int
    dt::Float64
    catches::Vector{Float64}
    survey_q::Float64
end

"""
    ContinuousBiomassResult

Output container returned by [`integrate_continuous_biomass`](@ref).

# Fields
- `times::Vector{Float64}`: Simulation time stamps [time].
- `biomass::Vector{Float64}`: Standing biomass trajectory ``B(t)`` [mass].
- `surplus::Vector{Float64}`: Instantaneous surplus production rate ``r B(1 - B/K)``
  [``\\mathrm{mass} \\cdot \\mathrm{time}^{-1}``].
- `removals::Vector{Float64}`: Applied interval catch mass ``C_t`` [mass].
"""
struct ContinuousBiomassResult
    times::Vector{Float64}
    biomass::Vector{Float64}
    surplus::Vector{Float64}
    removals::Vector{Float64}
end

"""
    load_continuous_biomass_config(path::AbstractString) -> ContinuousBiomassConfig

Parses and validates the `[continuous]` section of a TOML configuration file. Missing
keys raise an error rather than falling back to compiled-in defaults.

Expected keys: `r`, `k`, `b0`, `n_hours`, `dt`, `catches`, `survey_q`.

# Inputs
- `path`: Path to TOML configuration file.

# Outputs
- Validated [`ContinuousBiomassConfig`](@ref).
"""
function load_continuous_biomass_config(path::AbstractString)
    cfg = Config.parse_file(path)
    d = Config.require_section(cfg, "continuous", path)
    where = "$path section [continuous]"

    n = Config.load_int(d, "n_hours", where)
    n >= 1 || error("'n_hours' in $where must be at least 1, got $n.")
    dt = Config.positive(d, "dt", where)
    dt <= 10.0 || error("'dt' in $where must be <= 10.0 time units, got $dt.")
    k = Config.positive(d, "k", where)
    b0 = Config.non_negative(d, "b0", where)
    b0 <= 2.0 * k ||
        error("'b0' ($b0) in $where exceeds twice carrying capacity 'k' ($k).")
    r = Config.positive(d, "r", where)
    r < 10.0 ||
        error("'r' ($r) in $where is abnormally large (>= 10.0); check time units.")
    catches = Config.load_reals(d, "catches", where)
    length(catches) == n ||
        error("'catches' in $where must have $n entries, got $(length(catches)).")
    all(c -> c >= 0.0, catches) ||
        error("All entries in 'catches' in $where must be non-negative.")
    q = Config.positive(d, "survey_q", where)

    return ContinuousBiomassConfig(r, k, b0, n, dt, catches, q)
end

"""
    logistic_growth_ode!(dB, B, p, t) -> Nothing

In-place right-hand side of the continuous logistic surplus production ODE:

```math
\\frac{dB}{dt} = r B \\left(1 - \\frac{B}{K}\\right) - Y(t)
```

# Inputs
- `dB`: Output derivative vector (modified in place).
- `B`: Single-element state vector containing current biomass ``B(t)`` [mass].
- `p`: Parameter tuple `(r, k, y_now)` with growth rate ``r`` [``\\mathrm{time}^{-1}``],
  carrying capacity ``K`` [mass], and removal rate ``Y(t)`` [``\\mathrm{mass}\\cdot\\mathrm{time}^{-1}``].
- `t`: Current time coordinate.

# Outputs
- `nothing` (updates `dB[1]` in place).
"""
function logistic_growth_ode!(dB, B, p, t)
    r, k, y_now = p
    surplus = r * B[1] * (1.0 - B[1] / k)
    dB[1] = surplus - y_now
    return nothing
end

"""
    integrate_continuous_biomass(cfg::ContinuousBiomassConfig;
                                 r::Real = cfg.r, k::Real = cfg.k) -> ContinuousBiomassResult

Integrates continuous logistic biomass dynamics under interval catch schedule `cfg.catches`
using semi-implicit Euler discretization:

```math
B_{t+1} = \\max\\left(0, \\; \\frac{B_t + \\Delta t\\, r\\, B_t - C_t}{1 + \\Delta t\\, r\\, B_t / K}\\right)
```

where ``C_t`` [mass] is the removal mass extracted over ``[t, t + \\Delta t]``. This
first-order semi-implicit scheme preserves the equilibrium fixed points ``B^* = K`` and
``B^* = K/2`` and prevents overshooting above ``K`` for any step size ``\\Delta t > 0``.

# Inputs
- `cfg`: [`ContinuousBiomassConfig`](@ref).
- `r`: Optional override for intrinsic growth rate ``r`` [``\\mathrm{time}^{-1}``].
- `k`: Optional override for carrying capacity ``K`` [mass].

# Outputs
- [`ContinuousBiomassResult`](@ref) containing `cfg.n_hours + 1` time frames including
  the initial state.
"""
function integrate_continuous_biomass(
    cfg::ContinuousBiomassConfig;
    r::Real = cfg.r,
    k::Real = cfg.k
)
    r > 0.0 || error("Model growth rate r must be positive, got $r.")
    r < 10.0 || error("Model growth rate r ($r) is abnormally high (>= 10.0).")
    k > 0.0 || error("Carrying capacity k must be positive, got $k.")
    cfg.b0 <= 2.0 * k ||
        error("Initial biomass b0 ($(cfg.b0)) exceeds twice carrying capacity k ($k).")
    cfg.dt > 0.0 || error("Step size dt must be positive, got $(cfg.dt).")

    n = cfg.n_hours
    times = Vector{Float64}(undef, n + 1)
    biomass = Vector{Float64}(undef, n + 1)
    surplus = Vector{Float64}(undef, n + 1)
    removals = Vector{Float64}(undef, n + 1)

    biomass[1] = cfg.b0
    surplus[1] = r * cfg.b0 * (1.0 - cfg.b0 / k)
    removals[1] = 0.0
    times[1] = 0.0

    b = cfg.b0
    for i in 1:n
        h = cfg.dt
        c = cfg.catches[i]
        c >= 0.0 || error("Catch at index $i must be non-negative, got $c.")
        b_next = (b + h * r * b - c) / (1.0 + h * r * b / k)
        b = max(0.0, b_next)
        biomass[i + 1] = b
        surplus[i + 1] = r * b * (1.0 - b / k)
        removals[i + 1] = c
        times[i + 1] = i * h
    end

    return ContinuousBiomassResult(times, biomass, surplus, removals)
end

"""
    continuous_msy_reference_points(cfg::ContinuousBiomassConfig;
                                    r = cfg.r, k = cfg.k) -> NamedTuple

Computes stationary equilibrium MSY reference points where ``dB/dt = 0``:
- `bmsy`: ``K / 2`` [mass]
- `msy`: ``r K / 4`` [``\\mathrm{mass} \\cdot \\mathrm{time}^{-1}``]
- `fmsy`: ``r / 2`` [``\\mathrm{time}^{-1}``]
- `umsy`: ``1 - \\exp(-r / 2)`` (annual exploitation fraction corresponding to ``F_{\\mathrm{MSY}}``)

# Inputs
- `cfg`: [`ContinuousBiomassConfig`](@ref).
- `r`, `k`: Optional parameter overrides.

# Outputs
- `NamedTuple` with fields `(bmsy, msy, fmsy, umsy)`.
"""
function continuous_msy_reference_points(
    cfg::ContinuousBiomassConfig;
    r::Real = cfg.r,
    k::Real = cfg.k
)
    r > 0 || error("Model growth rate r must be positive, got $r.")
    k > 0 || error("Carrying capacity k must be positive, got $k.")
    bmsy = k / 2.0
    msy = r * k / 4.0
    fmsy = r / 2.0
    umsy = 1.0 - exp(-fmsy)
    return (bmsy = bmsy, msy = msy, fmsy = fmsy, umsy = umsy)
end

"""
    simulate_continuous_biomass(cfg::ContinuousBiomassConfig;
                                n_sims = 200, process_cv = 0.15, obs_cv = 0.20,
                                rng = Random.default_rng()) -> Tuple{Matrix{Float64}, Matrix{Float64}}

Generates `n_sims` stochastic biomass realizations by drawing bias-corrected lognormal
perturbations of intrinsic growth rate ``r_s = r \\exp(\\sigma_p z_s - \\frac{1}{2}\\sigma_p^2)``
and corresponding lognormal survey index observations ``I_{s,t} = q B_{s,t} \\exp(\\sigma_o \\epsilon_{s,t})``.

# Inputs
- `cfg`: [`ContinuousBiomassConfig`](@ref).
- `n_sims`: Number of Monte Carlo realizations.
- `process_cv`: Log-scale standard deviation of growth rate perturbations.
- `obs_cv`: Log-scale observation error standard deviation for synthetic survey indices.
- `rng`: Random number generator.

# Outputs
- `(trajectories, observations)`: Two `(n_sims, cfg.n_hours + 1)` matrices of latent
  biomass and synthetic survey observations.
"""
function simulate_continuous_biomass(
    cfg::ContinuousBiomassConfig;
    n_sims::Integer = 200,
    process_cv::Real = 0.15,
    obs_cv::Real = 0.20,
    rng::AbstractRNG = Random.default_rng()
)
    n_sims >= 1 || error("n_sims must be at least 1, got $n_sims.")
    process_cv >= 0 || error("process_cv must be non-negative, got $process_cv.")
    obs_cv >= 0 || error("obs_cv must be non-negative, got $obs_cv.")

    trajectories = Matrix{Float64}(undef, n_sims, cfg.n_hours + 1)
    observations = Matrix{Float64}(undef, n_sims, cfg.n_hours + 1)
    for s in 1:n_sims
        r_i = cfg.r * exp(process_cv * randn(rng) - 0.5 * process_cv^2)
        out = integrate_continuous_biomass(cfg; r = r_i)
        trajectories[s, :] .= out.biomass
        for i in 1:(cfg.n_hours + 1)
            mu = max(1.0e-6, cfg.survey_q * out.biomass[i])
            observations[s, i] = exp(log(mu) + obs_cv * randn(rng))
        end
    end
    return trajectories, observations
end

"""
    bayesian_continuous_logistic_model(removals, survey_obs, cfg; ...)

Bayesian state-space formulation of continuous-time logistic biomass dynamics in
`Turing.jl`:

```math
\\begin{aligned}
K &\\sim \\mathrm{TruncatedNormal}(\\mu_K, \\sigma_K, K_{\\mathrm{low}}, f_K \\mu_K) \\\\
r &\\sim \\mathrm{TruncatedNormal}(\\mu_r, \\sigma_r, r_{\\mathrm{low}}, r_{\\mathrm{up}}) \\\\
B_{t+1} &\\sim \\mathrm{Normal}\\!\\left(\\frac{B_t + \\Delta t\\, r B_t - C_t}{1 + \\Delta t\\, r B_t / K}, \\; \\sigma_p B_t\\right) \\\\
I_t &\\sim \\mathrm{LogNormal}\\!\\left(\\log(q B_t), \\; \\sigma_o\\right)
\\end{aligned}
```

Process standard deviation scales proportionally with standing biomass ``B_t``, preserving
scale invariance across stocks of different magnitudes.

# Inputs
- `removals`: Vector of interval catch removals ``C_t`` [mass].
- `survey_obs`: Vector of observed survey indices ``I_t`` (length `length(removals) + 1` or matching).
- `cfg`: [`ContinuousBiomassConfig`](@ref) providing `dt` and `b0`.
- Prior keywords: `prior_r`, `prior_k`, `prior_q`, `prior_proc_sd`, `proc_sd_sd`,
  `prior_obs_sd`, `obs_sd_sd`, and support bounds.

# Outputs
- `DynamicPPL.Model` returning `(biomass, k, r, q, proc_sd, obs_sd)`.
"""
@model function bayesian_continuous_logistic_model(
    removals::AbstractVector{<:Real},
    survey_obs::AbstractVector,
    cfg::ContinuousBiomassConfig;
    prior_r::Tuple{Real, Real} = (0.35, 0.15),
    prior_k::Tuple{Real, Real} = (100.0, 30.0),
    prior_q::Tuple{Real, Real} = (1.0, 0.25),
    prior_proc_sd::Real = 0.08,
    proc_sd_sd::Real = 0.04,
    prior_obs_sd::Real = 0.15,
    obs_sd_sd::Real = 0.05,
    k_lower::Real = 1.0,
    k_upper_factor::Real = 10.0,
    r_lower::Real = 0.01,
    r_upper::Real = 1.5,
    proc_sd_lower::Real = 0.01,
    proc_sd_upper::Real = 0.40,
    obs_sd_lower::Real = 0.02,
    obs_sd_upper::Real = 0.50
)
    nt = length(removals)
    # The state has nt + 1 entries (including the terminal state), so a survey
    # vector of either length is meaningful; the docstring promised both.
    length(survey_obs) in (nt, nt + 1) || error(
        "survey_obs must have length $(nt) or $(nt + 1), got $(length(survey_obs))."
    )
    nt >= 2 || error("At least 2 observations are required.")

    k ~ truncated(Normal(prior_k[1], prior_k[2]), k_lower, k_upper_factor * prior_k[1])
    r ~ truncated(Normal(prior_r[1], prior_r[2]), r_lower, r_upper)
    q ~ truncated(Normal(prior_q[1], prior_q[2]), 0.01, 10.0)
    proc_sd ~ truncated(Normal(prior_proc_sd, proc_sd_sd), proc_sd_lower, proc_sd_upper)
    obs_sd ~ truncated(Normal(prior_obs_sd, obs_sd_sd), obs_sd_lower, obs_sd_upper)

    T = promote_type(typeof(k), typeof(r), typeof(q), typeof(proc_sd), typeof(obs_sd), Float64)
    b = Vector{T}(undef, nt + 1)
    b[1] ~ LogNormal(log(max(1.0e-6, cfg.b0)), 1.0e-3)
    for t in 1:nt
        mu_next = (b[t] + cfg.dt * r * b[t] - removals[t]) /
                  (1.0 + cfg.dt * r * b[t] / k)
        b[t + 1] ~ truncated(Normal(max(1.0e-6, mu_next), proc_sd * max(b[t], 1.0e-6)),
                             1.0e-6, 2.0 * k)
    end

    for i in eachindex(survey_obs)
        mu = max(1.0e-6, q * b[i])
        survey_obs[i] ~ LogNormal(log(mu), obs_sd)
    end

    return (biomass = b, k = k, r = r, q = q, proc_sd = proc_sd, obs_sd = obs_sd)
end

end # module ContinuousBiomassDynamics
