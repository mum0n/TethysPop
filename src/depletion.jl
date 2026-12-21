# ------------------------------------------------------------------------------------
# Population depletion estimation via Leslie and DeLury regression methods.
# ------------------------------------------------------------------------------------

"""
    LeslieResult

Container for Leslie and Davis (1939) cumulative catch depletion regression results.

# Fields
- `n0::Float64`: Estimated initial population abundance ``N_0``.
- `q::Float64`: Estimated catchability coefficient ``q`` [``\\mathrm{effort}^{-1}``].
- `se_n0::Float64`: Delta-method standard error of initial abundance ``\\mathrm{SE}(N_0)``.
- `se_q::Float64`: Standard error of catchability ``\\mathrm{SE}(q)``.
- `r2::Float64`: Coefficient of determination ``R^2``.
- `cum_catch::Vector{Float64}`: Cumulative prior catch vector ``K_t``.
- `cpue::Vector{Float64}`: Observed catch per unit effort ``\\mathrm{CPUE}_t = C_t / f_t``.
"""
struct LeslieResult
    n0::Float64
    q::Float64
    se_n0::Float64
    se_q::Float64
    r2::Float64
    cum_catch::Vector{Float64}
    cpue::Vector{Float64}
end

"""
    DeLuryResult

Container for DeLury (1947) cumulative effort log-CPUE depletion regression results.

# Fields
- `n0::Float64`: Estimated initial population abundance ``N_0``.
- `q::Float64`: Estimated catchability coefficient ``q`` [``\\mathrm{effort}^{-1}``].
- `se_n0::Float64`: Delta-method standard error of initial abundance ``\\mathrm{SE}(N_0)``.
- `se_q::Float64`: Standard error of catchability ``\\mathrm{SE}(q)``.
- `r2::Float64`: Coefficient of determination ``R^2``.
- `cum_effort::Vector{Float64}`: Cumulative prior fishing effort vector ``E_t``.
- `log_cpue::Vector{Float64}`: Natural logarithm of catch per unit effort ``\\log(\\mathrm{CPUE}_t)``.
"""
struct DeLuryResult
    n0::Float64
    q::Float64
    se_n0::Float64
    se_q::Float64
    r2::Float64
    cum_effort::Vector{Float64}
    log_cpue::Vector{Float64}
end

"""
    leslie_depletion(catch_seq::AbstractVector{<:Real},
                     effort_seq::AbstractVector{<:Real};
                     midpoint_adjustment::Bool = true) -> LeslieResult

Estimates initial abundance ``N_0`` and catchability ``q`` from sequential catch and
effort observations using the Leslie and Davis (1939) linear depletion estimator.

# Mathematical Formulation
For a closed population subject to sequential harvest removals ``C_t`` with negligible
natural mortality, recruitment, or migration during the depletion window, remaining
abundance at period ``t`` is ``N_t = N_0 - K_t``, where cumulative catch ``K_t`` with
Braaten (1969) midpoint adjustment is:

```math
K_t = \\sum_{i=1}^{t-1} C_i + \\frac{1}{2} C_t
```

Assuming catch per unit effort is proportional to abundance (``\\mathrm{CPUE}_t = C_t / f_t = q N_t``):

```math
\\mathrm{CPUE}_t = q N_0 - q K_t = \\alpha - \\beta K_t
```

Linear regression yields ``q = \\beta`` and ``N_0 = \\alpha / \\beta``, with first-order
delta-method variance:

```math
\\mathrm{Var}(N_0) \\approx \\frac{1}{\\beta^2} \\mathrm{Var}(\\alpha) +
  \\frac{\\alpha^2}{\\beta^4} \\mathrm{Var}(\\beta) -
  2 \\frac{\\alpha}{\\beta^3} \\mathrm{Cov}(\\alpha, \\beta)
```

# Inputs
- `catch_seq`: Vector of sequential catch removals ``C_t``.
- `effort_seq`: Vector of sequential nominal fishing effort ``f_t > 0``.
- `midpoint_adjustment`: If `true`, includes ``0.5 C_t`` in cumulative catch ``K_t``.

# Outputs
- [`LeslieResult`](@ref) containing ``N_0``, ``q``, standard errors, ``R^2``, and series.

# References
- Leslie, P.H., and Davis, D.H.S. 1939. An attempt to determine the absolute number of
  rats on a given area. *J. Anim. Ecol.* 8: 94–113.
- Braaten, D.O. 1969. Robustness of the DeLury population estimator. *J. Fish. Res.
  Board Can.* 26: 339–355.
- Ricker, W.E. 1975. Computation and interpretation of biological statistics of fish
  populations. *Bull. Fish. Res. Board Can.* 191: 1–382.
"""
function leslie_depletion(
    catch_seq::AbstractVector{<:Real},
    effort_seq::AbstractVector{<:Real};
    midpoint_adjustment::Bool = true
)
    n = length(catch_seq)
    length(effort_seq) == n ||
        throw(DimensionMismatch("catch_seq and effort_seq must have identical lengths"))
    n >= 3 || error("Leslie depletion requires at least 3 consecutive observations")

    c = Float64.(catch_seq)
    f = Float64.(effort_seq)
    all(f .> 0) || error("All effort values must be strictly positive")

    cpue = c ./ f

    k = zeros(Float64, n)
    cum = 0.0
    for t in 1:n
        k[t] = midpoint_adjustment ? (cum + 0.5 * c[t]) : cum
        cum += c[t]
    end

    x = k
    y = cpue

    x_bar = mean(x)
    y_bar = mean(y)

    ss_xx = sum((x .- x_bar) .^ 2)
    ss_xy = sum((x .- x_bar) .* (y .- y_bar))
    ss_yy = sum((y .- y_bar) .^ 2)

    slope = ss_xy / ss_xx
    intercept = y_bar - slope * x_bar

    # A positive slope implies q <= 0 and an invalid (possibly negative) N0;
    # returning them as ordinary estimates would hide that the model is wrong.
    slope < 0.0 || throw(ArgumentError(
        "Leslie depletion slope is positive ($(slope)): CPUE increased with " *
        "cumulative removals. The depletion model does not apply to this series."))

    q = -slope
    n0 = intercept / q

    residuals = y .- (intercept .+ slope .* x)
    rss = sum(residuals .^ 2)
    df = n - 2
    s2 = rss / df

    var_slope = s2 / ss_xx
    var_intercept = s2 * (1.0 / n + (x_bar^2 / ss_xx))
    cov_int_slope = -s2 * x_bar / ss_xx

    se_q = sqrt(var_slope)

    beta = -slope
    alpha = intercept
    var_beta = var_slope
    var_alpha = var_intercept
    cov_alpha_beta = -cov_int_slope

    var_n0 = (1.0 / beta^2) * var_alpha +
             (alpha^2 / beta^4) * var_beta -
             2.0 * (alpha / beta^3) * cov_alpha_beta

    se_n0 = var_n0 > 0.0 ? sqrt(var_n0) : NaN
    r2 = 1.0 - (rss / ss_yy)

    return LeslieResult(n0, q, se_n0, se_q, r2, x, y)
end

"""
    delury_depletion(catch_seq::AbstractVector{<:Real},
                     effort_seq::AbstractVector{<:Real};
                     midpoint_adjustment::Bool = true) -> DeLuryResult

Estimates initial population abundance ``N_0`` and catchability ``q`` using the DeLury
(1947) exponential effort-depletion regression.

# Mathematical Formulation
In a closed population where instantaneous fishing mortality is proportional to effort
(``F_t = q f_t``) and natural mortality is negligible over the removal window, abundance
decays exponentially with cumulative effort ``E_t = \\sum_{i < t} f_i + \\frac{1}{2} f_t``:

```math
\\log(\\mathrm{CPUE}_t) = \\log(q N_0) - q E_t = \\alpha - \\beta E_t
```

Linear regression of ``y_t = \\log(\\mathrm{CPUE}_t)`` on ``x_t = E_t`` yields
``q = \\beta`` and ``N_0 = \\exp(\\alpha) / \\beta``, with standard error ``\\mathrm{SE}(N_0)``
derived via the first-order delta method on ``g(\\alpha, \\beta) = \\exp(\\alpha) / \\beta``.

# Inputs
- `catch_seq`: Vector of sequential catch removals ``C_t > 0``.
- `effort_seq`: Vector of sequential nominal fishing effort ``f_t > 0``.
- `midpoint_adjustment`: If `true`, adds ``0.5 f_t`` to cumulative effort ``E_t``.

# Outputs
- [`DeLuryResult`](@ref) containing ``N_0``, ``q``, standard errors, ``R^2``, and series.

# References
- DeLury, D.B. 1947. On the estimation of biological populations. *Biometrics* 3: 145–167.
"""
function delury_depletion(
    catch_seq::AbstractVector{<:Real},
    effort_seq::AbstractVector{<:Real};
    midpoint_adjustment::Bool = true
)
    n = length(catch_seq)
    length(effort_seq) == n ||
        throw(DimensionMismatch("catch_seq and effort_seq must have identical lengths"))
    n >= 3 || error("DeLury depletion requires at least 3 consecutive observations")

    c = Float64.(catch_seq)
    f = Float64.(effort_seq)
    all(f .> 0) || error("All effort values must be strictly positive")
    all(c .> 0) || error("All catch values must be strictly positive for log(CPUE)")

    cpue = c ./ f
    log_cpue = log.(cpue)

    e = zeros(Float64, n)
    cum_e = 0.0
    for t in 1:n
        e[t] = midpoint_adjustment ? (cum_e + 0.5 * f[t]) : cum_e
        cum_e += f[t]
    end

    x = e
    y = log_cpue

    x_bar = mean(x)
    y_bar = mean(y)

    ss_xx = sum((x .- x_bar) .^ 2)
    ss_xy = sum((x .- x_bar) .* (y .- y_bar))
    ss_yy = sum((y .- y_bar) .^ 2)

    slope = ss_xy / ss_xx
    intercept = y_bar - slope * x_bar

    slope < 0.0 ||
        @warn "DeLury depletion slope is positive ($slope); log(CPUE) increased with effort"

    q = -slope
    n0 = exp(intercept) / q

    residuals = y .- (intercept .+ slope .* x)
    rss = sum(residuals .^ 2)
    df = n - 2
    s2 = rss / df

    var_slope = s2 / ss_xx
    var_intercept = s2 * (1.0 / n + (x_bar^2 / ss_xx))
    cov_int_slope = -s2 * x_bar / ss_xx

    se_q = sqrt(var_slope)

    beta = -slope
    alpha = intercept
    g_alpha = exp(alpha) / beta
    g_beta = -exp(alpha) / (beta^2)

    var_n0 = (g_alpha^2) * var_intercept +
             (g_beta^2) * var_slope +
             2.0 * g_alpha * g_beta * (-cov_int_slope)

    se_n0 = var_n0 > 0.0 ? sqrt(var_n0) : NaN
    r2 = 1.0 - (rss / ss_yy)

    return DeLuryResult(n0, q, se_n0, se_q, r2, x, y)
end

"""
    bayesian_leslie_depletion(catch_seq, effort_seq; midpoint_adjustment = true,
                              prior_n0 = 10000.0, prior_n0_sd = 5000.0, ...)

Bayesian Leslie depletion model in `Turing.jl`:

```math
\\mathrm{CPUE}_t \\sim \\mathrm{Normal}\\left(\\max(\\mu_{\\min}, \\; q(N_0 - K_t)), \\; \\sigma\\right)
```

where the prior on initial abundance ``N_0`` is truncated below at cumulative total catch
``\\sum_{t} C_t`` to enforce physical mass conservation.

# Inputs
- `catch_seq`: Vector of sequential catch removals ``C_t``.
- `effort_seq`: Vector of sequential fishing effort ``f_t``.
- `midpoint_adjustment`: If `true`, includes ``0.5 C_t`` in cumulative catch ``K_t``.
- `prior_n0`, `prior_n0_sd`, `n0_upper_factor`: Prior mean, standard deviation, and upper
  bound multiplier for ``N_0``.
- `prior_q_mu`, `prior_q_sd`, `q_lower`, `q_upper`: Prior parameters for catchability ``q``.
- `prior_sigma_mu`, `prior_sigma_sd`, `sigma_lower`, `sigma_upper`: Prior parameters for
  observation standard deviation ``\\sigma``.
- `mu_floor`: Positivity floor on predicted CPUE.

# Outputs
- `DynamicPPL.Model` returning `(n0 = n0, q = q, sigma = sigma)`.
"""
@model function bayesian_leslie_depletion(
    catch_seq::AbstractVector{<:Real},
    effort_seq::AbstractVector{<:Real};
    midpoint_adjustment::Bool = true,
    prior_n0::Real = 10000.0,
    prior_n0_sd::Real = 5000.0,
    n0_upper_factor::Real = 10.0,
    prior_q_mu::Real = 0.001,
    prior_q_sd::Real = 0.001,
    q_lower::Real = 1.0e-7,
    q_upper::Real = 0.1,
    prior_sigma_mu::Real = 0.20,
    prior_sigma_sd::Real = 0.10,
    sigma_lower::Real = 0.01,
    sigma_upper::Real = 2.0,
    mu_floor::Real = 1.0e-4
)
    n = length(catch_seq)
    length(effort_seq) == n ||
        throw(DimensionMismatch("catch_seq and effort_seq lengths must match."))

    cpue = Float64.(catch_seq) ./ Float64.(effort_seq)
    k_t = zeros(Float64, n)
    cum = 0.0
    for i in 1:n
        k_t[i] = midpoint_adjustment ? cum + 0.5 * Float64(catch_seq[i]) : cum
        cum += Float64(catch_seq[i])
    end

    n0_upper = n0_upper_factor * prior_n0
    cum < n0_upper || error(
        "Cumulative catch ($cum) must be less than prior upper bound ($n0_upper)."
    )
    n0 ~ truncated(Normal(prior_n0, prior_n0_sd), cum, n0_upper)
    q ~ truncated(Normal(prior_q_mu, prior_q_sd), q_lower, q_upper)
    sigma ~ truncated(Normal(prior_sigma_mu, prior_sigma_sd), sigma_lower, sigma_upper)

    for i in 1:n
        mu = max(mu_floor, q * (n0 - k_t[i]))
        @addlogprob!(logpdf(Normal(mu, sigma), cpue[i]))
    end

    return (n0 = n0, q = q, sigma = sigma)
end

"""
    bayesian_delury_depletion(catch_seq, effort_seq; prior_n0 = 10000.0,
                              prior_n0_sd = 5000.0, ...)

Bayesian DeLury log-CPUE depletion model in `Turing.jl`:

```math
\\log(\\mathrm{CPUE}_t) \\sim \\mathrm{Normal}\\left(\\log(q N_0) - q E_t, \\; \\sigma\\right)
```

where the prior on initial abundance ``N_0`` is truncated below at cumulative total catch
``\\sum_{t} C_t``.

# Inputs
- `catch_seq`: Vector of sequential catch removals ``C_t > 0``.
- `effort_seq`: Vector of sequential fishing effort ``f_t > 0``.
- `prior_n0`, `prior_n0_sd`, `n0_upper_factor`: Prior mean, standard deviation, and upper
  bound multiplier for ``N_0``.
- `prior_q_mu`, `prior_q_sd`, `q_lower`, `q_upper`: Prior parameters for catchability ``q``.
- `prior_sigma_mu`, `prior_sigma_sd`, `sigma_lower`, `sigma_upper`: Prior parameters for
  log-CPUE observation standard deviation ``\\sigma``.
- `mu_floor`: Positivity floor on ``q N_0``.

# Outputs
- `DynamicPPL.Model` returning `(n0 = n0, q = q, sigma = sigma)`.
"""
@model function bayesian_delury_depletion(
    catch_seq::AbstractVector{<:Real},
    effort_seq::AbstractVector{<:Real};
    prior_n0::Real = 10000.0,
    prior_n0_sd::Real = 5000.0,
    n0_upper_factor::Real = 10.0,
    prior_q_mu::Real = 0.001,
    prior_q_sd::Real = 0.001,
    q_lower::Real = 1.0e-7,
    q_upper::Real = 0.1,
    prior_sigma_mu::Real = 0.20,
    prior_sigma_sd::Real = 0.10,
    sigma_lower::Real = 0.01,
    sigma_upper::Real = 2.0,
    mu_floor::Real = 1.0e-4
)
    n = length(catch_seq)
    length(effort_seq) == n ||
        throw(DimensionMismatch("catch_seq and effort_seq lengths must match."))

    log_cpue = log.(Float64.(catch_seq) ./ Float64.(effort_seq))
    e_t = zeros(Float64, n)
    cum = 0.0
    for i in 1:n
        e_t[i] = cum + 0.5 * Float64(effort_seq[i])
        cum += Float64(effort_seq[i])
    end

    cum_catch = sum(catch_seq)
    n0_upper = n0_upper_factor * prior_n0
    cum_catch < n0_upper || error(
        "Cumulative catch ($cum_catch) must be less than prior upper bound ($n0_upper)."
    )
    n0 ~ truncated(Normal(prior_n0, prior_n0_sd), cum_catch, n0_upper)
    q ~ truncated(Normal(prior_q_mu, prior_q_sd), q_lower, q_upper)
    sigma ~ truncated(Normal(prior_sigma_mu, prior_sigma_sd), sigma_lower, sigma_upper)

    for i in 1:n
        mu = log(max(mu_floor, q * n0)) - q * e_t[i]
        @addlogprob!(logpdf(Normal(mu, sigma), log_cpue[i]))
    end

    return (n0 = n0, q = q, sigma = sigma)
end
