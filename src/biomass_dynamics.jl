# ------------------------------------------------------------------------------------
# Discrete logistic surplus production models (Schaefer 1954).
# Provides deterministic forward simulation, stationary MSY reference points,
# and Bayesian state-space inference with seasonal survey timing adjustments.
# ------------------------------------------------------------------------------------

"""
    LogisticDiscreteResult

Container for forward simulation or state reconstruction from a discrete logistic
surplus production model.

# Fields
- `years::Vector{Int}`: Calendar years of the simulation horizon.
- `biomass::Vector{Float64}`: Pre-fishery exploitable biomass trajectory ``B_t`` [mass].
- `biomass_post::Vector{Float64}`: Post-fishery biomass trajectory ``\\max(0, B_t - C_t)`` [mass].
- `removals::Vector{Float64}`: Harvest removals ``C_t`` [mass].
- `survey_pred::Vector{Float64}`: Predicted relative abundance index ``\\hat{I}_t``.
- `harvest_rate::Vector{Float64}`: Realized exploitation fraction ``H_t = C_t / B_t``.
- `surplus_production::Vector{Float64}`: Annual surplus production ``r B_t (1 - B_t / K)`` [mass].
"""
struct LogisticDiscreteResult
    years::Vector{Int}
    biomass::Vector{Float64}
    biomass_post::Vector{Float64}
    removals::Vector{Float64}
    survey_pred::Vector{Float64}
    harvest_rate::Vector{Float64}
    surplus_production::Vector{Float64}
end

"""
    logistic_step(b::Real, r::Real, k::Real, c::Real) -> Real

Evaluates one discrete annual step of the Schaefer (1954) surplus production map:

```math
B_{t+1} = \\max\\left(0, \\; B_t + r B_t \\left(1 - \\frac{B_t}{K}\\right) - C_t\\right)
```

# Inputs
- `b`: Current pre-fishery exploitable biomass ``B_t`` [mass].
- `r`: Intrinsic specific growth rate [``\\mathrm{yr}^{-1}``].
- `k`: Environmental carrying capacity ``K > 0`` [mass].
- `c`: Annual harvest removal ``C_t`` [mass].

# Outputs
- Next-step pre-fishery biomass ``B_{t+1} \\ge 0`` [mass].
"""
function logistic_step(b::Real, r::Real, k::Real, c::Real)
    k > 0 || error("logistic_step: carrying capacity K must be strictly positive.")
    next_b = b + r * b * (1.0 - b / k) - c
    return next_b > 0.0 ? next_b : 0.0
end

"""
    logistic_step_frac(m::Real, r::Real, k::Real, c::Real) -> Real

Evaluates one step of the discrete logistic surplus production map on the
non-dimensional depletion scale ``m_t = B_t / K``:

```math
m_{t+1} = \\max\\left(0, \\; m_t + r m_t (1 - m_t) - \\frac{C_t}{K}\\right)
```

Shared by both [`simulate_logistic_discrete`](@ref) and
[`bayesian_logistic_discrete`](@ref) so deterministic and state-space trajectories use
a single transition law.

# Inputs
- `m`: Current relative depletion ``m_t = B_t / K``.
- `r`: Intrinsic specific growth rate [``\\mathrm{yr}^{-1}``].
- `k`: Environmental carrying capacity ``K > 0`` [mass].
- `c`: Annual harvest removal ``C_t`` [mass].

# Outputs
- Next-step relative depletion ``m_{t+1} \\ge 0``.
"""
function logistic_step_frac(m::Real, r::Real, k::Real, c::Real)
    k > 0 || error("logistic_step_frac: K must be strictly positive.")
    return max(0.0, m + r * m * (1.0 - m) - c / k)
end

"""
    simulate_logistic_discrete(years::AbstractVector{<:Integer},
                               removals::AbstractVector{<:Real};
                               r::Real, k::Real, b0::Real = k, q::Real = 1.0,
                               survey_transition::Integer = 0) -> LogisticDiscreteResult

Simulates annual biomass, surplus production, harvest rate, and predicted survey index
trajectories under the discrete Schaefer surplus production model.

# Inputs
- `years`: Vector of assessment calendar years.
- `removals`: Vector of annual catch removals ``C_t`` [mass] matching `years`.
- `r`: Intrinsic specific growth rate [``\\mathrm{yr}^{-1}``].
- `k`: Carrying capacity ``K > 0`` [mass].
- `b0`: Initial pre-fishery biomass ``B_1`` [mass] (defaults to `k`).
- `q`: Survey catchability scalar mapping exploitable biomass to index units.
- `survey_transition`: Year index at which survey timing shifted from pre-fishery
  (spring) to post-fishery (autumn). When `0`, all surveys are treated as post-fishery.

# Outputs
- [`LogisticDiscreteResult`](@ref) holding state trajectories and survey predictions.
"""
function simulate_logistic_discrete(
    years::AbstractVector{<:Integer},
    removals::AbstractVector{<:Real};
    r::Real,
    k::Real,
    b0::Real = k,
    q::Real = 1.0,
    survey_transition::Integer = 0
)
    nt = length(years)
    length(removals) == nt || error("removals and years lengths must match.")

    b = zeros(Float64, nt)
    b_post = zeros(Float64, nt)
    s_pred = zeros(Float64, nt)
    hr = zeros(Float64, nt)
    p = zeros(Float64, nt)

    b[1] = b0
    for i in 1:nt
        rem = removals[i]
        b_post[i] = max(0.0, b[i] - rem)
        hr[i] = b[i] > 0.0 ? rem / b[i] : 0.0
        p[i] = r * b[i] * (1.0 - b[i] / k)

        # Predicted survey index adjusted for pre-fishery vs. post-fishery timing
        if survey_transition == 0
            s_pred[i] = q * b_post[i]
        elseif i < survey_transition
            s_pred[i] = q * b[i]
        elseif i == survey_transition
            avg_rem = i > 1 ? 0.5 * (removals[i - 1] + rem) : rem
            s_pred[i] = q * max(0.0, b[i] - avg_rem)
        else
            s_pred[i] = q * b_post[i]
        end

        if i < nt
            b[i + 1] = k * logistic_step_frac(b[i] / k, r, k, rem)
        end
    end

    return LogisticDiscreteResult(
        collect(years), b, b_post, collect(removals), s_pred, hr, p
    )
end

"""
    logistic_msy_reference_points(r::Real, k::Real) -> NamedTuple

Computes stationary Schaefer (1954) maximum sustainable yield equilibrium reference
points:

```math
B_{\\mathrm{MSY}} = \\frac{K}{2}, \\quad
\\mathrm{MSY} = \\frac{r K}{4}, \\quad
F_{\\mathrm{MSY}} = \\frac{r}{2}, \\quad
U_{\\mathrm{MSY}} = 1 - \\exp(-F_{\\mathrm{MSY}})
```

Two exploitation fractions are reported. ``U_{\\mathrm{MSY}} = 1 - \\exp(-F_{\\mathrm{MSY}})``
is the fraction of a cohort taken over a year under the instantaneous rate
``F_{\\mathrm{MSY}}``. ``u_{\\mathrm{harvest}} = \\mathrm{MSY}/B_{\\mathrm{MSY}} = F_{\\mathrm{MSY}}``
is the equilibrium catch-to-biomass fraction of the discrete map, because at
equilibrium the annual removal equals surplus production.

# Inputs
- `r`: Intrinsic specific growth rate ``r > 0`` [``\\mathrm{yr}^{-1}``].
- `k`: Carrying capacity ``K > 0`` [mass].

# Outputs
- `NamedTuple` with fields `(bmsy, msy, fmsy, umsy, u_harvest)`.
"""
function logistic_msy_reference_points(r::Real, k::Real)
    r > 0 || error("r must be strictly positive.")
    k > 0 || error("k must be strictly positive.")
    bmsy = 0.5 * k
    msy = 0.25 * r * k
    fmsy = 0.5 * r
    umsy = 1.0 - exp(-fmsy)
    u_harvest = msy / bmsy
    return (bmsy = bmsy, msy = msy, fmsy = fmsy, umsy = umsy,
            u_harvest = u_harvest)
end

"""
    bayesian_logistic_discrete(removals, survey_obs; survey_transition = 0, ...)

Bayesian state-space discrete Schaefer surplus production model in `Turing.jl`:

```math
\\begin{aligned}
m_1 &\\sim \\mathrm{TruncatedNormal}(\\mu_{m_0}, \\sigma_{m_0}, m_{\\mathrm{low}}, m_{\\mathrm{up}}) \\\\
m_{t+1} &\\sim \\mathrm{TruncatedNormal}\\!\\left(m_t + r m_t (1 - m_t) - \\frac{C_t}{K}, \\; \\sigma_p, \\; m_{\\mathrm{low}}, \\; m_{\\mathrm{up}}\\right) \\\\
I_t &\\sim \\mathrm{LogNormal}\\!\\left(\\log(q B_t^{\\mathrm{exp}}), \\; \\sigma_o\\right)
\\end{aligned}
```

where ``B_t^{\\mathrm{exp}}`` adjusts latent biomass ``K m_t`` for seasonal survey timing
relative to removals ``C_t``.

# Inputs
- `removals`: Vector of annual harvest removals ``C_t`` [mass].
- `survey_obs`: Vector of observed relative abundance indices ``I_t`` (missing or
  non-finite entries are skipped).
- `survey_transition`: Year index of spring-to-autumn survey transition (`0` implies
  post-fishery throughout).
- `prior_r`, `prior_k`, `prior_q`, `prior_m0`: `(mean, sd)` prior tuples for ``r``,
  ``K``, ``q``, and initial depletion ``m_1``.
- `prior_proc_sd`, `prior_proc_sd_sd`, `proc_sd_range`: Prior parameters for process
  error standard deviation ``\\sigma_p``.
- `prior_obs_sd`, `prior_obs_sd_sd`, `obs_sd_range`: Prior parameters for observation
  error standard deviation ``\\sigma_o``.
- `k_lower`, `k_upper_factor`, `r_lower`, `r_upper`, `q_lower`, `q_upper`, `m_lower`,
  `m_upper`: Support bounds on truncated normal priors.
- `b_floor`: Positivity floor guarding logarithms against zero expected biomass.

# Outputs
- `DynamicPPL.Model` returning `(biomass, m, k, r, q)`.
"""
@model function bayesian_logistic_discrete(
    removals::AbstractVector{<:Real},
    survey_obs::AbstractVector;
    survey_transition::Integer = 0,
    prior_r::Tuple{Real, Real} = (0.35, 0.15),
    prior_k::Tuple{Real, Real} = (100.0, 30.0),
    prior_q::Tuple{Real, Real} = (1.0, 0.25),
    prior_m0::Tuple{Real, Real} = (0.8, 0.2),
    prior_proc_sd::Real = 0.10,
    prior_proc_sd_sd::Real = 0.05,
    prior_obs_sd::Real = 0.15,
    prior_obs_sd_sd::Real = 0.05,
    proc_sd_range::Tuple{Real, Real} = (0.01, 0.40),
    obs_sd_range::Tuple{Real, Real} = (0.02, 0.50),
    k_lower::Real = 1.0,
    k_upper_factor::Real = 10.0,
    r_lower::Real = 0.01,
    r_upper::Real = 1.5,
    q_lower::Real = 0.01,
    q_upper::Real = 10.0,
    m_lower::Real = 0.01,
    m_upper::Real = 1.0,
    b_floor::Real = 1.0e-4
)
    nt = length(removals)
    length(survey_obs) == nt || error("removals and survey_obs lengths must match.")

    k ~ truncated(Normal(prior_k[1], prior_k[2]), k_lower, k_upper_factor * prior_k[1])
    r ~ truncated(Normal(prior_r[1], prior_r[2]), r_lower, r_upper)
    q ~ truncated(Normal(prior_q[1], prior_q[2]), q_lower, q_upper)
    proc_sd ~ truncated(
        Normal(prior_proc_sd, prior_proc_sd_sd),
        proc_sd_range[1], proc_sd_range[2]
    )
    obs_sd ~ truncated(
        Normal(prior_obs_sd, prior_obs_sd_sd),
        obs_sd_range[1], obs_sd_range[2]
    )

    T = promote_type(typeof(k), typeof(r), typeof(q), typeof(proc_sd), typeof(obs_sd), Float64)
    m = Vector{T}(undef, nt)
    m[1] ~ truncated(Normal(prior_m0[1], prior_m0[2]), m_lower, m_upper)

    for i in 1:(nt - 1)
        mu_safe = max(m_lower, min(m_upper, logistic_step_frac(m[i], r, k, removals[i])))
        m[i + 1] ~ truncated(Normal(mu_safe, proc_sd), m_lower, m_upper)
    end

    for i in 1:nt
        s_obs = survey_obs[i]
        if !ismissing(s_obs) && isfinite(s_obs) && s_obs > 0.0
            b_exp = if survey_transition == 0
                max(b_floor, k * m[i] - removals[i])
            elseif i < survey_transition
                k * m[i]
            elseif i == survey_transition
                c_avg = i > 1 ? 0.5 * (removals[i - 1] + removals[i]) : removals[i]
                max(b_floor, k * m[i] - c_avg)
            else
                max(b_floor, k * m[i] - removals[i])
            end
            s_pred = max(b_floor, q * b_exp)
            survey_obs[i] ~ LogNormal(log(s_pred), obs_sd)
        end
    end

    return (biomass = k .* m, m = m, k = k, r = r, q = q)
end
