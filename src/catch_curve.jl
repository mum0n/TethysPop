# ------------------------------------------------------------------------------------
# Mortality estimation via catch curves and Chapman-Robson estimators.
# ------------------------------------------------------------------------------------

"""
    ChapmanRobsonResult

Container for Chapman and Robson (1960) survival and total mortality estimates.

# Fields
- `s::Float64`: Minimum-variance unbiased estimate of annual survival fraction ``S``.
- `z::Float64`: Instantaneous total mortality rate ``Z = -\\log(S)`` [``\\mathrm{time}^{-1}``].
- `var_s::Float64`: Analytical variance of the survival estimator ``\\widehat{\\mathrm{Var}}(S)``.
- `se_s::Float64`: Standard error of survival ``\\mathrm{SE}(S) = \\sqrt{\\widehat{\\mathrm{Var}}(S)}``.
- `se_z::Float64`: Delta-method standard error of total mortality ``\\mathrm{SE}(Z) \\approx \\mathrm{SE}(S) / S``.
- `mean_t::Float64`: Sample mean recoded age above recruitment ``\\bar{T}``.
- `n::Float64`: Total sample size of aged individuals on the descending limb.
"""
struct ChapmanRobsonResult
    s::Float64
    z::Float64
    var_s::Float64
    se_s::Float64
    se_z::Float64
    mean_t::Float64
    n::Float64
end

"""
    chapman_robson(ages::AbstractVector{<:Real}, catches::AbstractVector{<:Real};
                   recruitment_age::Union{Nothing, Real} = nothing) -> ChapmanRobsonResult

Computes the Chapman and Robson (1960) minimum-variance unbiased estimator (MVUE) of
annual survival ``S`` and instantaneous total mortality ``Z`` from age-composition counts.

# Mathematical Formulation
Let ``a_0`` denote the age of full recruitment to the sampling gear (the modal peak of
the catch curve), and let ``i = a - a_0 \\ge 0`` denote recoded age. Under stationary
recruitment and constant mortality across ``i \\in \\{0, 1, \\dots, k\\}``, the sufficient
statistics are total sample size ``n`` and cumulative recoded age ``T``:

```math
n = \\sum_{i=0}^k C_i, \\qquad T = \\sum_{i=0}^k i C_i, \\qquad \\bar{T} = \\frac{T}{n}
```

The MVUE of annual survival ``S`` and its analytical variance are:

```math
S = \\frac{T}{n + T - 1} = \\frac{\\bar{T}}{1 + \\bar{T} - 1/n}, \\qquad
\\widehat{\\mathrm{Var}}(S) = S \\left( S - \\frac{T - 1}{n + T - 2} \\right)
```

Instantaneous total mortality ``Z`` and its first-order delta-method standard error follow as:

```math
Z = -\\log(S), \\qquad \\mathrm{SE}(Z) \\approx \\frac{\\mathrm{SE}(S)}{S}
```

# Inputs
- `ages`: Vector of chronological ages.
- `catches`: Vector of observed sample counts corresponding to `ages`.
- `recruitment_age`: Optional minimum fully recruited age ``a_0``. When `nothing`,
  defaults to the age class with maximum observed catch.

# Outputs
- [`ChapmanRobsonResult`](@ref) containing survival, mortality, variance, and sample statistics.

# References
- Chapman, D.G., and Robson, D.S. 1960. The analysis of a catch curve. *Biometrics* 16:
  354–368.
- Robson, D.S., and Chapman, D.G. 1961. Catch curves and mortality rates. *Trans. Am.
  Fish. Soc.* 90: 181–189.
"""
function chapman_robson(
    ages::AbstractVector{<:Real},
    catches::AbstractVector{<:Real};
    recruitment_age::Union{Nothing, Real} = nothing
)
    length(ages) == length(catches) ||
        throw(DimensionMismatch("ages and catches must have equal lengths"))

    a0 = isnothing(recruitment_age) ? ages[argmax(catches)] : recruitment_age

    valid_mask = (ages .>= a0) .& (catches .> 0)
    sum(valid_mask) >= 2 || error(
        "At least two age classes with positive catch are required at or above recruitment age $a0."
    )

    sub_ages = ages[valid_mask]
    sub_catches = catches[valid_mask]

    recoded_ages = Float64.(sub_ages .- a0)
    n = Float64(sum(sub_catches))
    t_sum = sum(recoded_ages .* sub_catches)
    mean_t = t_sum / n

    denom = n + t_sum - 1.0
    s = t_sum / denom

    var_term = (t_sum - 1.0) / (n + t_sum - 2.0)
    var_s = max(0.0, s * (s - var_term))
    se_s = sqrt(var_s)

    z = -log(s)
    se_z = se_s / s

    return ChapmanRobsonResult(s, z, var_s, se_s, se_z, mean_t, n)
end

"""
    CatchCurveResult

Container for log-linear catch-curve regression results.

# Fields
- `z::Float64`: Estimated instantaneous total mortality rate ``Z`` [``\\mathrm{time}^{-1}``].
- `intercept::Float64`: Log-abundance regression intercept ``\\alpha``.
- `se_z::Float64`: Standard error of the slope estimator ``\\mathrm{SE}(Z)``.
- `r2::Float64`: Coefficient of determination ``R^2``.
- `ages_fitted::Vector{Float64}`: Age classes included on the descending limb.
- `log_catches::Vector{Float64}`: Observed log catches ``\\log(C_a)`` across `ages_fitted`.
"""
struct CatchCurveResult
    z::Float64
    intercept::Float64
    se_z::Float64
    r2::Float64
    ages_fitted::Vector{Float64}
    log_catches::Vector{Float64}
end

"""
    catch_curve_linear(ages::AbstractVector{<:Real}, catches::AbstractVector{<:Real};
                       recruitment_age::Union{Nothing, Real} = nothing,
                       max_age::Union{Nothing, Real} = nothing,
                       weighted::Bool = false) -> CatchCurveResult

Fits a log-linear catch-curve regression to the descending limb of an age-composition
distribution under constant mortality and stationary recruitment assumptions.

# Mathematical Formulation
For fully recruited ages ``a \\ge a_0``, cohort exponential decay ``C_a = C_0 \\exp(-Z a)``
is linearized in log space:

```math
\\log(C_a) = \\alpha - Z a + \\epsilon_a, \\qquad \\epsilon_a \\sim \\mathcal{N}(0, \\sigma^2 / w_a)
```

where ``Z`` is instantaneous total mortality. When `weighted = true`, weighted least
squares is applied with weights ``w_a = C_a`` (Maceina and Bettoli 1998) to reduce the
leverage of sparsely sampled older age classes.

# Inputs
- `ages`: Vector of chronological ages.
- `catches`: Vector of observed catch counts or relative abundances.
- `recruitment_age`: Optional minimum fully recruited age ``a_0`` (defaults to modal catch age).
- `max_age`: Optional upper age truncation bound.
- `weighted`: If `true`, weights regression residuals by observed catch ``w_a = C_a``.

# Outputs
- [`CatchCurveResult`](@ref) containing ``Z``, ``\\alpha``, ``\\mathrm{SE}(Z)``, ``R^2``, and fitted series.

# References
- Ricker, W.E. 1975. Computation and interpretation of biological statistics of fish
  populations. *Bull. Fish. Res. Board Can.* 191: 1–382.
- Maceina, M.J., and Bettoli, P.W. 1998. Variation in abundance, growth, and mortality of
  black crappies in Tennessee reservoirs. *N. Am. J. Fish. Manage.* 18: 856–867.
"""
function catch_curve_linear(
    ages::AbstractVector{<:Real},
    catches::AbstractVector{<:Real};
    recruitment_age::Union{Nothing, Real} = nothing,
    max_age::Union{Nothing, Real} = nothing,
    weighted::Bool = false
)
    length(ages) == length(catches) ||
        throw(DimensionMismatch("ages and catches must have equal lengths"))

    a0 = isnothing(recruitment_age) ? ages[argmax(catches)] : recruitment_age

    mask = (ages .>= a0) .& (catches .> 0)
    if !isnothing(max_age)
        mask = mask .& (ages .<= max_age)
    end
    sum(mask) >= 3 || error("At least 3 observations are required for catch-curve regression.")

    x = Float64.(ages[mask])
    c = Float64.(catches[mask])
    y = log.(c)
    n = length(x)

    w = weighted ? c : ones(Float64, n)
    w_sum = sum(w)

    x_bar = sum(w .* x) / w_sum
    y_bar = sum(w .* y) / w_sum

    ss_xx = sum(w .* (x .- x_bar) .^ 2)
    ss_xy = sum(w .* (x .- x_bar) .* (y .- y_bar))
    ss_yy = sum(w .* (y .- y_bar) .^ 2)

    slope = ss_xy / ss_xx
    intercept = y_bar - slope * x_bar

    residuals = y .- (intercept .+ slope .* x)
    rss = sum(w .* residuals .^ 2)
    df = n - 2
    s2 = rss / df

    se_slope = sqrt(s2 / ss_xx)
    r2 = 1.0 - (rss / ss_yy)

    z = -slope
    se_z = se_slope

    return CatchCurveResult(z, intercept, se_z, r2, x, y)
end

"""
    bayesian_catch_curve(ages, catches; recruitment_age = nothing, max_age = nothing,
                         prior_z_mu = 0.40, prior_z_sd = 0.30, z_lower = 0.0, z_upper = 3.0,
                         alpha_sd = 5.0, prior_sigma_mu = 0.20, prior_sigma_sd = 0.10,
                         sigma_lower = 0.01, sigma_upper = 1.0)

Bayesian log-linear catch-curve regression model in `Turing.jl`:

```math
\\begin{aligned}
Z &\\sim \\mathrm{TruncatedNormal}(\\mu_Z, \\sigma_Z, Z_{\\mathrm{low}}, Z_{\\mathrm{up}}) \\\\
\\alpha &\\sim \\mathrm{Normal}(\\overline{\\log C}, \\sigma_\\alpha) \\\\
\\sigma &\\sim \\mathrm{TruncatedNormal}(\\mu_\\sigma, \\sigma_{\\sigma}, \\sigma_{\\mathrm{low}}, \\sigma_{\\mathrm{up}}) \\\\
\\log(C_a) &\\sim \\mathrm{Normal}(\\alpha - Z a, \\sigma)
\\end{aligned}
```

# Inputs
- `ages`: Vector of chronological ages.
- `catches`: Vector of observed catch counts.
- `recruitment_age`: Optional minimum fully recruited age ``a_0``.
- `max_age`: Optional upper age truncation bound.
- `prior_z_mu`, `prior_z_sd`, `z_lower`, `z_upper`: Prior location, scale, and bounds for ``Z``.
- `alpha_sd`: Prior standard deviation for intercept ``\\alpha`` centered on mean log catch.
- `prior_sigma_mu`, `prior_sigma_sd`, `sigma_lower`, `sigma_upper`: Prior parameters for
  residual standard deviation ``\\sigma``.

# Outputs
- `DynamicPPL.Model` returning `(z = z, alpha = alpha, sigma = sigma)`.
"""
@model function bayesian_catch_curve(
    ages::AbstractVector{<:Real},
    catches::AbstractVector{<:Real};
    recruitment_age::Union{Nothing, Real} = nothing,
    max_age::Union{Nothing, Real} = nothing,
    prior_z_mu::Real = 0.40,
    prior_z_sd::Real = 0.30,
    z_lower::Real = 0.0,
    z_upper::Real = 3.0,
    alpha_sd::Real = 5.0,
    prior_sigma_mu::Real = 0.20,
    prior_sigma_sd::Real = 0.10,
    sigma_lower::Real = 0.01,
    sigma_upper::Real = 1.0
)
    length(ages) == length(catches) ||
        throw(DimensionMismatch("ages and catches lengths must match."))

    a0 = isnothing(recruitment_age) ? ages[argmax(catches)] : recruitment_age
    mask = (ages .>= a0) .& (catches .> 0)
    if !isnothing(max_age)
        mask = mask .& (ages .<= max_age)
    end
    sum(mask) >= 2 || error("At least 2 observations are required for catch-curve regression.")

    sub_ages = Float64.(ages[mask])
    log_catches = log.(Float64.(catches[mask]))

    z ~ truncated(Normal(prior_z_mu, prior_z_sd), z_lower, z_upper)
    alpha ~ Normal(mean(log_catches), alpha_sd)
    sigma ~ truncated(Normal(prior_sigma_mu, prior_sigma_sd), sigma_lower, sigma_upper)

    for i in eachindex(sub_ages)
        mu = alpha - z * sub_ages[i]
        @addlogprob!(logpdf(Normal(mu, sigma), log_catches[i]))
    end

    return (z = z, alpha = alpha, sigma = sigma)
end
