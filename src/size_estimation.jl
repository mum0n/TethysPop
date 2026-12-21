# ------------------------------------------------------------------------------------
# Size-structured estimation: Turing-based inference (MCMC, VI, MAP, ML).
# Uses InferenceBridge for a uniform interface across all engines.
# ------------------------------------------------------------------------------------

using Turing
using Distributions
using ..InferenceBridge
using ..InferenceBridge: fit_map, sample_posterior, fit_vi, estimate, parameter_dimension
using Optim

"""
    size_msy_reference_points(model::SizeStructuredModel) -> NamedTuple

Compute equilibrium per-recruit MSY reference points for a size-structured model using
the von Bertalanffy size-transition matrix ``G`` and the Baranov catch equation.

At fishing mortality ``F``, equilibrium numbers per recruit solve
``(I - G\\,\\mathrm{diag}(e^{-Z}))\\,\\mathbf{N} = \\mathbf{e}_1`` with
``Z_i = M_i + F v_i``, and equilibrium yield is maximized over ``F \\in [10^{-6}, 5]``
via Brent's method (`Optim.Brent()`).

# Outputs
- `NamedTuple` with fields `(bmsy, msy, fmsy, umsy)`.
"""
function size_msy_reference_points(model::SizeStructuredModel)
    n = model.n_size
    midpoints = [sc.midpoint for sc in model.size_classes]
    w = model.w_at_size[1, :]
    sw = model.size_weights[1, :]
    m_vec = model.m_size[1, :]
    G = size_transition_matrix(model.growth, model.size_classes, 1.0)
    e1 = zeros(Float64, n)
    e1[1] = 1.0

    # Catch selectivity from first fleet (or flat)
    sel_params = size(model.sel_params, 1) > 0 ? model.sel_params[1, :] : Float64[]
    if length(sel_params) >= 2 && any(!=(0.0), sel_params)
        sel = size_selectivity(midpoints, sel_params; type = :logistic)
    else
        sel = ones(Float64, n)
    end

    function eq_state(F::Real)
        Z = m_vec .+ F .* sel
        S = exp.(-Z)
        N = (I - G * Diagonal(S)) \ e1
        catch_n = [Z[i] > 0.0 ? (F * sel[i] / Z[i]) * (1.0 - S[i]) * N[i] : 0.0 for i in 1:n]
        y = sum(catch_n .* w .* sw)
        b = sum(N .* w .* sw)
        return y, b
    end

    opt = Optim.optimize(F -> -first(eq_state(F)), 1.0e-6, 5.0, Optim.Brent())
    fmsy = Optim.minimizer(opt)
    msy, bmsy = eq_state(fmsy)

    return (bmsy = bmsy, msy = msy, fmsy = fmsy, umsy = msy / (bmsy + 1.0e-10))
end

"""
    bayesian_size_structured(obs_catch::AbstractVector{<:Real},
                             obs_indices::AbstractVector{<:Real},
                             size_comps::Vector{SizeCompositionData};
                             prior_r::Tuple{Real, Real} = (0.35, 0.15),
                             prior_k::Tuple{Real, Real} = (100.0, 30.0),
                             prior_q::Tuple{Real, Real} = (1.0, 0.25),
                                          prior_proc_sd::Real = 0.10,
                                          proc_sd_range::Tuple{Real, Real} = (0.01, 0.40),
                                          obs_sd_range::Tuple{Real, Real} = (0.02, 0.50)) -> DynamicPPL.Model

Bayesian size-structured model in Turing.jl. Uses multiple likelihoods:
- Catch: lognormal on total catch
- Survey: lognormal on survey index
- Size composition: multinomial on length frequencies

This is the single model definition that drives all inference engines (MCMC, VI, MAP, ML)
via InferenceBridge.
"""
@model function bayesian_size_structured(obs_catch::AbstractVector{<:Real},
                                          obs_indices::AbstractVector{<:Real},
                                          size_comps::Vector{SizeCompositionData};
                                          prior_r::Tuple{Real, Real} = (0.35, 0.15),
                                          prior_k::Tuple{Real, Real} = (100.0, 30.0),
                                          prior_q::Tuple{Real, Real} = (1.0, 0.25),
                                          prior_proc_sd::Real = 0.10,
                                          proc_sd_range::Tuple{Real, Real} = (0.01, 0.40),
                                          obs_sd_range::Tuple{Real, Real} = (0.02, 0.50))
    nt = length(obs_catch)
    length(obs_indices) == nt || error("obs_catch and obs_indices must have same length.")

    # Priors
    k ~ truncated(Normal(prior_k[1], prior_k[2]), 1.0, 10.0 * prior_k[1])
    r ~ truncated(Normal(prior_r[1], prior_r[2]), 0.01, 1.5)
    q ~ truncated(Normal(prior_q[1], prior_q[2]), 0.01, 10.0)
    u ~ truncated(Normal(0.25, 0.15), 0.01, 0.90)
    proc_sd ~ truncated(Normal(prior_proc_sd, 0.05), proc_sd_range[1], proc_sd_range[2])
    obs_sd ~ truncated(Normal(0.15, 0.05), obs_sd_range[1], obs_sd_range[2])

    # Size selectivity for the composition likelihood. The state is biomass
    # only, so the composition cannot estimate abundance structure, but it can
    # estimate the observation model's selectivity, which is what makes those
    # data informative rather than a constant term.
    mids_by_comp = [size_midpoints(sc) for sc in size_comps]
    all_mids = reduce(vcat, mids_by_comp; init = Float64[])
    if isempty(all_mids) || minimum(all_mids) == maximum(all_mids)
        sel_l50 = 0.0
        sel_slope = 1.0
    else
        sel_l50 ~ Uniform(minimum(all_mids), maximum(all_mids))
        sel_slope ~ LogNormal(0.0, 1.0)
    end

    # State dynamics (Schaefer-like on biomass, normalized, AD-safe)
    T = promote_type(typeof(k), typeof(r), typeof(q), typeof(u), typeof(proc_sd),
                     typeof(obs_sd), Float64)
    m = Vector{T}(undef, nt)
    m[1] ~ truncated(Normal(0.5, 0.2), 0.01, 1.0)
    for t in 1:(nt - 1)
        mu_safe = max(0.01, min(1.0, m[t] + r * m[t] * (1.0 - m[t]) - obs_catch[t] / k))
        m[t + 1] ~ truncated(Normal(mu_safe, proc_sd), 0.01, 1.0)
    end

    # Catch likelihood (lognormal)
    for t in 1:nt
        if obs_catch[t] > 0
            mu_c = max(1e-6, u * k * m[t])
            obs_catch[t] ~ LogNormal(log(mu_c), obs_sd)
        end
    end

    # Survey likelihood (lognormal)
    for t in 1:nt
        if obs_indices[t] > 0
            mu_i = max(1e-6, q * k * m[t])
            obs_indices[t] ~ LogNormal(log(mu_i), obs_sd)
        end
    end

    # Size composition likelihood (multinomial via @addlogprob!). The predicted
    # proportions come from the logistic selectivity at the bin midpoints,
    # weighted by the per-bin weights, so the data inform `sel_l50`/`sel_slope`.
    for (ci, sc) in enumerate(size_comps)
        obs_counts = sc.counts
        n_fish = sum(obs_counts)
        n_fish > 0 || continue
        sel = 1.0 ./ (1.0 .+ exp.(-(mids_by_comp[ci] .- sel_l50) ./ sel_slope))
        pred_prop = sel .* sc.size_weights
        sum(pred_prop) > 0.0 || error(
            "Size composition $(ci) has zero predicted weight; check its size_weights.")
        pred_prop ./= sum(pred_prop)
        @addlogprob!(logpdf(Multinomial(n_fish, pred_prop), obs_counts))
    end

    return (biomass = k .* m, r = r, k = k, q = q, u = u, proc_sd = proc_sd, obs_sd = obs_sd)
end

"""
    fit_size_structured(obs_catch::AbstractVector{<:Real},
                        obs_indices::AbstractVector{<:Real},
                        size_comps::Vector{SizeCompositionData};
                        method::Symbol = :map,
                        x0::Union{Nothing, AbstractVector{<:Real}} = nothing,
                        kwargs...) -> Any

Unified fitting interface. Dispatches to InferenceBridge:
- `method = :map` → MAP/ML point estimate (Optim L-BFGS)
- `method = :mcmc` → posterior sampling (NUTS)
- `method = :vi` → variational inference (AdvancedVI)

Returns the result of the chosen engine. For `:map`, returns `MapFitResult`.
For `:mcmc`, returns MCMC chains. For `:vi`, returns `ViResult`.
"""
function fit_size_structured(obs_catch::AbstractVector{<:Real},
                             obs_indices::AbstractVector{<:Real},
                             size_comps::Vector{SizeCompositionData};
                             method::Symbol = :map,
                             x0::Union{Nothing, AbstractVector{<:Real}} = nothing,
                             kwargs...)
    turing_model = bayesian_size_structured(obs_catch, obs_indices, size_comps)

    if method === :map
        if isnothing(x0)
            n_params = InferenceBridge.parameter_dimension(turing_model)
            x0 = zeros(Float64, n_params)
            if n_params >= 1
                x0[1] = log(100.0)
            end
            if n_params >= 2
                x0[2] = log(0.35)
            end
            if n_params >= 3
                x0[3] = 0.0
            end
        end
        return InferenceBridge.fit_map(turing_model, x0; kwargs...)
    elseif method === :mcmc
        sampler = get(kwargs, :sampler, nothing)
        n_samples = get(kwargs, :n_samples, 1000)
        n_chains = get(kwargs, :n_chains, 1)
        rng = get(kwargs, :rng, Random.default_rng())
        smp = isnothing(sampler) ? NUTS() : sampler
        return InferenceBridge.sample_posterior(turing_model, smp;
            n_samples = n_samples, n_chains = n_chains, rng = rng)
    elseif method === :vi
        family = get(kwargs, :family, :meanfield)
        max_iter = get(kwargs, :max_iter, 100)
        n_samples = get(kwargs, :n_samples, 1000)
        rng = get(kwargs, :rng, Random.default_rng())
        return InferenceBridge.fit_vi(turing_model; family = family,
            max_iter = max_iter, n_samples = n_samples, rng = rng)
    else
        error("Unknown method :$(method); use :map, :mcmc, or :vi.")
    end
end

"""
    sample_size_structured(obs_catch, obs_indices, size_comps;
                           sampler = nothing, n_samples = 1000,
                           n_chains = 1, rng = Random.default_rng(),
                           kwargs...) -> Any

Draw posterior samples from the size-structured Bayesian model using MCMC.
Convenience wrapper around `InferenceBridge.sample_posterior`.
"""
function sample_size_structured(obs_catch::AbstractVector{<:Real},
                                obs_indices::AbstractVector{<:Real},
                                size_comps::Vector{SizeCompositionData};
                                sampler = nothing, n_samples::Integer = 1000,
                                n_chains::Integer = 1,
                                rng::AbstractRNG = Random.default_rng(),
                                kwargs...)
    turing_model = bayesian_size_structured(obs_catch, obs_indices, size_comps)
    smp = isnothing(sampler) ? NUTS() : sampler
    return InferenceBridge.sample_posterior(turing_model, smp;
        n_samples = n_samples, n_chains = n_chains, rng = rng)
end

"""
    vi_size_structured(obs_catch, obs_indices, size_comps;
                       family = :meanfield, max_iter = 100,
                       n_samples = 1000, rng = Random.default_rng(),
                       kwargs...) -> Any

Fit a variational approximation to the size-structured Bayesian model.
Convenience wrapper around `InferenceBridge.fit_vi`.
"""
function vi_size_structured(obs_catch::AbstractVector{<:Real},
                            obs_indices::AbstractVector{<:Real},
                            size_comps::Vector{SizeCompositionData};
                            family::Symbol = :meanfield,
                            max_iter::Integer = 100,
                            n_samples::Integer = 1000,
                            rng::AbstractRNG = Random.default_rng(),
                            kwargs...)
    turing_model = bayesian_size_structured(obs_catch, obs_indices, size_comps)
    return InferenceBridge.fit_vi(turing_model; family = family,
        max_iter = max_iter, n_samples = n_samples, rng = rng)
end