# ------------------------------------------------------------------------------------
# Retrospective analysis and Mohn's rho diagnostics for stock assessment models.
# ------------------------------------------------------------------------------------

using Optim

"""
    mohn_rho(terminal_peeled::AbstractVector{<:Real},
             terminal_base::AbstractVector{<:Real}) -> Float64

Computes Mohn's (1999) retrospective bias metric ``\\rho`` across ``P`` sequential
terminal-year data truncations (peels):

```math
\\rho = \\frac{1}{P} \\sum_{p=1}^P \\frac{\\hat{X}_{T-p, \\, p} - \\hat{X}_{T-p, \\, 0}}{\\hat{X}_{T-p, \\, 0}}
```

Positive ``\\rho`` indicates systematic retrospective overestimation of terminal stock
state relative to the full time series; negative ``\\rho`` indicates systematic
underestimation. When there are no peels, or no terminal value is non-zero, the
metric is undefined and `NaN` is returned rather than an uninformative `0`. Values within ``[-0.15, 0.20]`` are commonly used as an empirical
consistency bound for long-lived stocks (Hurtado-Ferro et al. 2015).

# Inputs
- `terminal_peeled`: Vector of terminal-year estimates ``\\hat{X}_{T-p, p}`` from each peel.
- `terminal_base`: Vector of corresponding estimates ``\\hat{X}_{T-p, 0}`` from the full
  unpeeled base assessment.

# Outputs
- `Float64`: Mean relative retrospective bias ``\\rho``.

# References
- Mohn, R. 1999. The retrospective problem in sequential population analysis: an
  investigation using cod fishery and simulated data. *ICES J. Mar. Sci.* 56: 473–488.
- Hurtado-Ferro, F., et al. 2015. Looking in the rear-view mirror: bias and retrospective
  patterns in integrated, age-structured stock assessment models. *ICES J. Mar. Sci.* 72:
  99–110.
"""
function mohn_rho(
    terminal_peeled::AbstractVector{<:Real},
    terminal_base::AbstractVector{<:Real}
)
    length(terminal_peeled) == length(terminal_base) ||
        error("terminal_peeled and terminal_base must have equal lengths.")
    n = length(terminal_peeled)
    # No peels is no evidence of absence of bias; 0.0 would read as "no bias".
    n == 0 && return NaN

    total_rel = 0.0
    valid_count = 0
    for i in 1:n
        b = Float64(terminal_base[i])
        p = Float64(terminal_peeled[i])
        if abs(b) > 1e-6
            total_rel += (p - b) / b
            valid_count += 1
        end
    end
    return valid_count > 0 ? (total_rel / valid_count) : NaN
end

"""
    _fit_logistic_survey(years, removals, survey_index; survey_transition,
                         r0, k0, b0_init, q0) -> NamedTuple

Fit `(r, k, b0, q)` of the discrete Schaefer model to a survey index by
least squares on log residuals. This is what makes a retrospective peel differ
from the base run: each peel re-estimates the parameters from its truncated
series instead of replaying the same recursion.

Returns `(r, k, b0, q, converged, objective)`.
"""
function _fit_logistic_survey(
    years::AbstractVector{<:Integer},
    removals::AbstractVector{<:Real},
    survey_index::AbstractVector{<:Real};
    survey_transition::Integer = 0,
    r0::Real = 0.35,
    k0::Real = 100.0,
    b0_init::Real = 80.0,
    q0::Real = 1.0,
)
    length(survey_index) == length(years) || error(
        "survey_index has $(length(survey_index)) entries for $(length(years)) years.")
    all(>(0.0), survey_index) || error(
        "survey_index must be strictly positive for a lognormal fit.")

    lower = [log(1.0e-3), log(1.0), log(1.0e-3), log(1.0e-6)]
    upper = [log(5.0), log(1.0e6), log(1.0e6), log(1.0e6)]
    x0 = clamp.(log.([Float64(r0), Float64(k0), Float64(b0_init), Float64(q0)]),
                lower .+ 1.0e-6, upper .- 1.0e-6)

    function objective(x)
        res = simulate_logistic_discrete(
            years, removals;
            r = exp(x[1]), k = exp(x[2]), b0 = exp(x[3]), q = exp(x[4]),
            survey_transition = survey_transition,
        )
        pred = max.(res.survey_pred, 1.0e-12)
        return sum(abs2, log.(pred) .- log.(survey_index))
    end

    opt = Optim.optimize(objective, lower, upper, x0,
                         Optim.Fminbox(Optim.LBFGS()),
                         Optim.Options(iterations = 1000))
    θ = Optim.minimizer(opt)
    return (r = exp(θ[1]), k = exp(θ[2]), b0 = exp(θ[3]), q = exp(θ[4]),
            converged = Optim.converged(opt), objective = Optim.minimum(opt))
end

"""
    RetrospectiveResult

Container holding sequential retrospective peel trajectories and Mohn's ``\\rho`` summary
statistics.

# Fields
- `peel_labels::Vector{String}`: Labels identifying the base run and each truncated peel.
- `peel_years::Vector{Vector{Int}}`: Year vectors corresponding to each peel.
- `biomass_trajectories::Vector{Vector{Float64}}`: Reconstructed biomass trajectories per peel.
- `fishing_mortalities::Vector{Vector{Float64}}`: Reconstructed fishing mortality or harvest
  rate trajectories per peel.
- `terminal_years::Vector{Int}`: Terminal year index for each truncated peel.
- `terminal_biomass_peeled::Vector{Float64}`: Terminal biomass estimates from each peel.
- `terminal_biomass_base::Vector{Float64}`: Base-model biomass estimates at those same years.
- `rho_biomass::Float64`: Mohn's ``\\rho`` evaluated on stock biomass (`NaN` when
  undefined, e.g. when the peels were not re-estimated).
- `rho_f::Float64`: Mohn's ``\\rho`` evaluated on fishing mortality or harvest rate
  (`NaN` when undefined).
"""
struct RetrospectiveResult
    peel_labels::Vector{String}
    peel_years::Vector{Vector{Int}}
    biomass_trajectories::Vector{Vector{Float64}}
    fishing_mortalities::Vector{Vector{Float64}}
    terminal_years::Vector{Int}
    terminal_biomass_peeled::Vector{Float64}
    terminal_biomass_base::Vector{Float64}
    rho_biomass::Float64
    rho_f::Float64
end

"""
    retrospective_analysis(years, removals; n_peels = 5, r = 0.35, k = 100.0,
                           b0 = 80.0, q = 1.0, survey_transition = 0,
                           survey_index = nothing) -> RetrospectiveResult

Sequential retrospective peeling for a discrete logistic surplus production
model, evaluating Mohn's ``\\rho`` on biomass and harvest rate.

Each peel truncates the terminal years. When `survey_index` is supplied (one
strictly positive index per year), every peel **re-fits** `(r, k, b0, q)` to its
truncated survey series with [`_fit_logistic_survey`](@ref) before projecting,
so the peel is a genuinely different assessment and ``\\rho`` measures
retrospective bias. Without a survey series the parameters stay fixed, every
peel replays the base recursion exactly, and ``\\rho`` is undefined: the
trajectories are still returned, but `rho_biomass` and `rho_f` are `NaN` and a
warning is emitted.

# Inputs
- `years`: Vector of calendar years.
- `removals`: Vector of annual catch removals.
- `n_peels`: Number of sequential terminal-year truncations (must satisfy
  `n_peels < length(years) - 2`).
- `r`, `k`, `b0`, `q`, `survey_transition`: Initial discrete logistic parameters
  passed to [`simulate_logistic_discrete`](@ref); also the starting point of the
  per-peel fit when `survey_index` is given.
- `survey_index`: Optional observed survey index, one value per year. Required
  for a defined Mohn's ``\\rho``.

# Outputs
- [`RetrospectiveResult`](@ref) containing peel trajectories and Mohn's
  ``\\rho`` diagnostics (`NaN` when the peels were not re-estimated).
"""
function retrospective_analysis(
    years::AbstractVector{<:Integer},
    removals::AbstractVector{<:Real};
    n_peels::Integer = 5,
    r::Real = 0.35,
    k::Real = 100.0,
    b0::Real = 80.0,
    q::Real = 1.0,
    survey_transition::Integer = 0,
    survey_index::Union{Nothing, AbstractVector{<:Real}} = nothing
)
    nt = length(years)
    n_peels < nt - 2 ||
        error("n_peels must be at least 2 years less than total assessment length.")
    reestimate = !isnothing(survey_index)
    reestimate && length(survey_index) != nt && error(
        "survey_index has $(length(survey_index)) entries for $(nt) years.")

    # Fixed parameters reproduce the base run exactly on every peel; fitted ones
    # make each peel a separate assessment of its truncated series.
    function peel_parameters(yrs, rems, sidx)
        if reestimate
            return _fit_logistic_survey(
                yrs, rems, sidx;
                survey_transition = survey_transition,
                r0 = r, k0 = k, b0_init = b0, q0 = q,
            )
        end
        return (r = Float64(r), k = Float64(k), b0 = Float64(b0), q = Float64(q))
    end

    base_pars = peel_parameters(years, removals, survey_index)
    base_res = simulate_logistic_discrete(
        years, removals;
        r = base_pars.r, k = base_pars.k, b0 = base_pars.b0, q = base_pars.q,
        survey_transition = survey_transition
    )

    labels = ["Base (0)"]
    peel_yrs = [collect(years)]
    b_trajs = [base_res.biomass]
    f_trajs = [base_res.harvest_rate]

    term_yrs = Int[]
    term_b_peeled = Float64[]
    term_b_base = Float64[]
    term_f_peeled = Float64[]
    term_f_base = Float64[]

    for p in 1:n_peels
        sub_len = nt - p
        sub_years = years[1:sub_len]
        sub_removals = removals[1:sub_len]
        sub_survey = reestimate ? collect(survey_index[1:sub_len]) : nothing

        pars = peel_parameters(sub_years, sub_removals, sub_survey)
        peel_res = simulate_logistic_discrete(
            sub_years, sub_removals;
            r = pars.r, k = pars.k, b0 = pars.b0, q = pars.q,
            survey_transition = survey_transition
        )

        push!(labels, "Peel -$p")
        push!(peel_yrs, collect(sub_years))
        push!(b_trajs, peel_res.biomass)
        push!(f_trajs, peel_res.harvest_rate)

        push!(term_yrs, sub_years[end])
        push!(term_b_peeled, peel_res.biomass[end])
        push!(term_b_base, base_res.biomass[sub_len])
        push!(term_f_peeled, peel_res.harvest_rate[end])
        push!(term_f_base, base_res.harvest_rate[sub_len])
    end

    if !reestimate
        @warn "retrospective_analysis: no survey_index was given, so every peel " *
              "replays the base recursion with fixed parameters and Mohn's rho is " *
              "undefined (returned as NaN). Pass survey_index to re-estimate each peel."
    end
    rho_b = reestimate ? mohn_rho(term_b_peeled, term_b_base) : NaN
    rho_f = reestimate ? mohn_rho(term_f_peeled, term_f_base) : NaN

    return RetrospectiveResult(
        labels, peel_yrs, b_trajs, f_trajs, term_yrs,
        term_b_peeled, term_b_base, rho_b, rho_f
    )
end

"""
    retrospective_analysis(catches::AbstractMatrix{<:Real},
                           survey_index::AbstractMatrix, M;
                           n_peels = 4,
                           survey_ages = 1:size(catches, 1)) -> RetrospectiveResult

Executes sequential retrospective peeling for ADAPT Virtual Population Analysis by
iteratively truncating terminal columns of `catches` and `survey_index`, recalibrating
terminal fishing mortalities via [`adapt_vpa`](@ref), and evaluating Mohn's ``\\rho`` on
the numerical biomass proxy and mean fishing mortality.

# Inputs
- `catches`: Catch-at-age matrix `(nages, nyears)`.
- `survey_index`: Survey abundance index matrix `(nages, nyears)`.
- `M`: Natural mortality rate (scalar, vector, or matrix).
- `n_peels`: Number of sequential terminal-year truncations (`n_peels < nyears - 2`).
- `survey_ages`: Age indices used in ADAPT survey calibration.

# Outputs
- [`RetrospectiveResult`](@ref) containing peel trajectories and Mohn's ``\\rho`` diagnostics.
"""
function retrospective_analysis(
    catches::AbstractMatrix{<:Real},
    survey_index::AbstractMatrix,
    M;
    n_peels::Integer = 4,
    survey_ages::AbstractVector{<:Integer} = 1:size(catches, 1)
)
    na, ny = size(catches)
    n_peels < ny - 2 || error("n_peels must be less than $(ny - 2).")

    base_adapt = adapt_vpa(catches, survey_index, M; survey_ages = survey_ages)
    base_ssb = base_adapt.vpa.biomass_ssb
    base_f = vec(mean(base_adapt.vpa.F, dims = 1))

    labels = ["Base (0)"]
    peel_yrs = [collect(1:ny)]
    b_trajs = [base_ssb]
    f_trajs = [base_f]

    term_yrs = Int[]
    term_b_peeled = Float64[]
    term_b_base = Float64[]
    term_f_peeled = Float64[]
    term_f_base = Float64[]

    for p in 1:n_peels
        sub_ny = ny - p
        sub_c = catches[:, 1:sub_ny]
        sub_s = survey_index[:, 1:sub_ny]

        sub_M = M isa AbstractMatrix ? M[:, 1:sub_ny] : M
        sub_adapt = adapt_vpa(sub_c, sub_s, sub_M; survey_ages = survey_ages)
        sub_ssb = sub_adapt.vpa.biomass_ssb
        sub_f = vec(mean(sub_adapt.vpa.F, dims = 1))

        push!(labels, "Peel -$p")
        push!(peel_yrs, collect(1:sub_ny))
        push!(b_trajs, sub_ssb)
        push!(f_trajs, sub_f)

        push!(term_yrs, sub_ny)
        push!(term_b_peeled, sub_ssb[end])
        push!(term_b_base, base_ssb[sub_ny])
        push!(term_f_peeled, sub_f[end])
        push!(term_f_base, base_f[sub_ny])
    end

    rho_b = mohn_rho(term_b_peeled, term_b_base)
    rho_f = mohn_rho(term_f_peeled, term_f_base)

    return RetrospectiveResult(
        labels, peel_yrs, b_trajs, f_trajs, term_yrs,
        term_b_peeled, term_b_base, rho_b, rho_f
    )
end
