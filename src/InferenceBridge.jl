# ------------------------------------------------------------------------------------
# InferenceBridge: unified estimation across MAP, MCMC (NUTS), and VI (ADVI).
#
# Each estimation problem is specified once as a Turing `@model` and evaluated by:
#   - `fit_map`          : maximum a posteriori point estimation (Optim L-BFGS)
#   - `sample_posterior` : Markov Chain Monte Carlo sampling (AbstractMCMC / NUTS)
#   - `fit_vi`           : variational inference (AdvancedVI)
# ------------------------------------------------------------------------------------

"""
    TethysPop.InferenceBridge

Unified statistical inference module connecting `Turing.jl` (`DynamicPPL.Model`)
specifications to L-BFGS maximum a posteriori optimization, No-U-Turn Hamiltonian
Monte Carlo sampling, and automatic differentiation variational inference.
"""
module InferenceBridge

using DynamicPPL
using LogDensityProblems
using AbstractMCMC
using LinearAlgebra
using ForwardDiff
using Optim
using Random
using Turing

export LogPosterior, condition_model
export MapFitResult, ViResult, parameter_dimension
export fit_map, sample_posterior, fit_vi, estimate, sample_prior

"""
    LogPosterior(model::DynamicPPL.Model, anchor::AbstractVector)

Callable wrapper around the log-posterior density of a `DynamicPPL.Model`. Calling
`lp(x)` evaluates the log posterior at unconstrained parameter vector `x`, and
`gradient!(g, lp, x)` evaluates its gradient via `ForwardDiff.jl`.

Because `Optim` line searches cannot step through `-Inf` objective values outside
truncated prior support, inadmissible points return a smooth quadratic penalty
``-P_{\\max}(1 + \\|\\mathbf{x} - \\mathbf{x}_{\\text{anchor}}\\|_2^2)`` whose gradient
directs the line search back toward `anchor`.

# Fields
- `model::DynamicPPL.Model`: Underlying Turing model.
- `ldf::Any`: `DynamicPPL.LogDensityFunction` evaluator.
- `anchor::Vector{Float64}`: Reference parameter vector for out-of-support penalty.
"""
struct LogPosterior
    model::DynamicPPL.Model
    ldf::Any
    anchor::Vector{Float64}
end

function LogPosterior(model::DynamicPPL.Model, anchor::AbstractVector{<:Real})
    return LogPosterior(
        model,
        DynamicPPL.LogDensityFunction(model),
        collect(Float64, anchor)
    )
end

const MAX_GRAD_NORM_PENALTY = 1.0e6

@inline function _penalty(lp::LogPosterior, x::AbstractVector)
    d = x .- lp.anchor
    return -MAX_GRAD_NORM_PENALTY .* (1.0 .+ sum(abs2, d))
end

@inline function _safe_logdensity(lp::LogPosterior, x::AbstractVector)
    v = try
        w = LogDensityProblems.logdensity(lp.ldf, x)
        isfinite(w) ? w : oftype(w, -Inf)
    catch err
        err isa DomainError || rethrow()
        oftype(x[1], -Inf)
    end
    return isfinite(v) ? v : _penalty(lp, x)
end

@inline (lp::LogPosterior)(x::AbstractVector) = _safe_logdensity(lp, x)

Base.length(lp::LogPosterior) = LogDensityProblems.dimension(lp.ldf)

function gradient!(g::AbstractVector, lp::LogPosterior, x::AbstractVector)
    ForwardDiff.gradient!(g, y -> _safe_logdensity(lp, y), x)
    return g
end

"""
    MapFitResult

Result container for maximum a posteriori (MAP) optimization via [`fit_map`](@ref).

# Fields
- `x::Vector{Float64}`: Estimated parameter vector at the optimum.
- `log_posterior::Float64`: Log-posterior density evaluated at `x`.
- `converged::Bool`: Convergence status reported by `Optim`.
- `iterations::Int`: Number of L-BFGS iterations executed.
"""
struct MapFitResult
    x::Vector{Float64}
    log_posterior::Float64
    converged::Bool
    iterations::Int
end

"""
    fit_map(model, x0; iterations = 2000, g_abstol = 1e-8, verbose = false) -> MapFitResult

Estimates the maximum a posteriori (MAP) parameter vector of a Turing `model` using
`Optim.LBFGS()` with exact `ForwardDiff` gradients.

# Inputs
- `model`: `DynamicPPL.Model` instance.
- `x0`: Initial parameter vector of length `parameter_dimension(model)`.
- `iterations`: Maximum L-BFGS iterations.
- `g_abstol`: Absolute gradient infinity-norm convergence tolerance.
- `verbose`: If `true`, prints optimization trace and convergence summary.

# Outputs
- [`MapFitResult`](@ref) containing the minimizer, log-posterior value, and convergence metadata.
"""
function fit_map(
    model::DynamicPPL.Model,
    x0::AbstractVector{<:Real};
    iterations::Integer = 2000,
    g_abstol::Real = 1e-8,
    verbose::Bool = false
)
    lp = LogPosterior(model, x0)
    length(x0) == length(lp) || error(
        "Starting vector has length $(length(x0)); model expects $(length(lp))."
    )

    fval = y -> -lp(y)
    function fgrad!(G, y)
        gradient!(G, lp, y)
        G .*= -1
        return G
    end

    opt = Optim.Options(
        iterations = iterations,
        g_abstol = g_abstol,
        show_trace = verbose
    )
    res = Optim.optimize(fval, fgrad!, collect(Float64, x0), Optim.LBFGS(), opt)

    if verbose
        println(
            "MAP fit: log posterior = ", -Optim.minimum(res),
            ", converged = ", Optim.converged(res),
            ", iterations = ", Optim.iterations(res)
        )
    end

    return MapFitResult(
        Optim.minimizer(res),
        -Optim.minimum(res),
        Optim.converged(res),
        Optim.iterations(res)
    )
end

"""
    ViResult

Result container for automatic differentiation variational inference via [`fit_vi`](@ref).

# Fields
- `result::Any`: Fitted `Turing.Variational` approximation object.
- `model::DynamicPPL.Model`: Underlying Turing model.
- `samples::Any`: Matrix or collection of posterior draws sampled from the variational distribution.
"""
struct ViResult
    result::Any
    model::DynamicPPL.Model
    samples::Any
end

"""
    fit_vi(model; family = :meanfield, max_iter = 100, n_samples = 1000,
           rng = Random.default_rng(), verbose = false) -> ViResult

Fits a Gaussian variational approximation to a Turing `model` using `AdvancedVI` and
draws `n_samples` realizations from the fitted distribution.

# Inputs
- `model`: `DynamicPPL.Model` instance.
- `family`: Variational family (`:meanfield` for diagonal Gaussian, `:fullrank` for
  lower-triangular Cholesky covariance Gaussian).
- `max_iter`: Number of variational ELBO gradient steps.
- `n_samples`: Number of posterior draws sampled from the fitted variational family.
- `rng`: Random number generator.
- `verbose`: Verbose flag.

# Outputs
- [`ViResult`](@ref) holding the variational distribution, model, and posterior draws.
"""
function fit_vi(
    model::DynamicPPL.Model;
    family::Symbol = :meanfield,
    max_iter::Integer = 100,
    n_samples::Integer = 1000,
    rng::AbstractRNG = Random.default_rng(),
    verbose::Bool = false
)
    # Initialize variational location at the model's linked initial state with a tight
    # initial scale so initial ELBO evaluations fall within finite log-density support.
    ld0 = DynamicPPL.LogDensityFunction(model)
    x_start = collect(Float64, ld0._x)
    sigma0 = fill(max(0.02, 0.01 * maximum(abs, x_start, init = 0.0)), length(x_start))

    family_fn = if family === :meanfield
        (r, prob) -> Turing.Variational.q_meanfield_gaussian(
            r, prob;
            location = x_start,
            scale = Diagonal(sigma0)
        )
    elseif family === :fullrank
        (r, prob) -> Turing.Variational.q_fullrank_gaussian(
            r, prob;
            location = x_start,
            scale = LowerTriangular(Diagonal(sigma0))
        )
    else
        error("Unknown variational family :$(family); use :meanfield or :fullrank.")
    end

    local res
    try
        res = Turing.Variational.vi(model, family_fn, max_iter)
    catch err
        if err isa DomainError
            error("""
fit_vi: model parameters are not defined on an unconstrained space.

Variational inference samples across the full real coordinate space; declare positive
or bounded parameters via smooth transformations (e.g. log or logistic links) or
bijector-supported distributions.
""")
        end
        rethrow()
    end

    samples = n_samples > 0 ? rand(rng, res, n_samples) : nothing
    return ViResult(res, model, samples)
end

"""
    sample_posterior(model, sampler; initial_params = nothing, n_samples = 1000,
                     n_chains = 1, rng = Random.default_rng(), verbose = false)

Draws Markov Chain Monte Carlo posterior samples from a Turing `model` using `sampler`
(such as `NUTS()`).

# Inputs
- `model`: `DynamicPPL.Model` instance.
- `sampler`: AbstractMCMC / Turing sampler algorithm.
- `initial_params`: Optional starting parameter vector.
- `n_samples`: Number of MCMC transitions per chain.
- `n_chains`: Number of independent chains.
- `rng`: Random number generator.
- `verbose`: Verbose flag.

# Outputs
- `MCMCChains.Chains` when `n_chains == 1`, or a `Vector` of chain objects when `n_chains > 1`.
"""
function sample_posterior(
    model::DynamicPPL.Model,
    sampler;
    initial_params = nothing,
    n_samples::Integer = 1000,
    n_chains::Integer = 1,
    rng::AbstractRNG = Random.default_rng(),
    verbose::Bool = false
)
    n_samples >= 1 || error("n_samples must be positive.")
    n_chains >= 1 || error("n_chains must be at least 1.")

    draw_one = function ()
        if isnothing(initial_params)
            return AbstractMCMC.sample(rng, model, sampler, n_samples)
        end
        x0 = collect(Float64, initial_params)
        return AbstractMCMC.sample(
            rng, model, sampler, n_samples,
            initial_params = x0
        )
    end

    return n_chains == 1 ? draw_one() : [draw_one() for _ in 1:n_chains]
end

"""
    parameter_dimension(model::DynamicPPL.Model) -> Int

Returns the number of free parameters in the unconstrained linked space of `model`.

# Inputs
- `model`: `DynamicPPL.Model` instance.

# Outputs
- `Int`: Unconstrained parameter vector length required by [`fit_map`](@ref).
"""
function parameter_dimension(model::DynamicPPL.Model)
    return LogDensityProblems.dimension(DynamicPPL.LogDensityFunction(model))
end

"""
    condition_model(model, fixed::NamedTuple) -> DynamicPPL.Model

Returns a conditioned copy of `model` with the named random variables fixed to the
values in `fixed` (for example, `condition_model(m, (q = 0.001,))`).

# Inputs
- `model`: `DynamicPPL.Model` instance.
- `fixed`: `NamedTuple` of parameter symbols and fixed values.

# Outputs
- Conditioned `DynamicPPL.Model`.
"""
function condition_model(model::DynamicPPL.Model, fixed::NamedTuple)
    return DynamicPPL.condition(model; fixed...)
end

"""
    estimate(model, x0; method = :map, sampler = nothing, family = :meanfield,
             n_samples = 1000, max_iter = 100, iterations = 2000,
             rng = Random.default_rng(), verbose = false)

Dispatches estimation of `model` across the three inference engines:
- `:map`: Maximum a posteriori estimation via [`fit_map`](@ref) using initial vector `x0`.
- `:mcmc`: Posterior MCMC sampling via [`sample_posterior`](@ref) (defaults to `NUTS()`).
- `:vi`: Variational inference via [`fit_vi`](@ref).

# Inputs
- `model`: `DynamicPPL.Model` instance.
- `x0`: Initial parameter vector (used when `method === :map`).
- `method`: Engine selector (`:map`, `:mcmc`, or `:vi`).
- `sampler`, `family`, `n_samples`, `max_iter`, `iterations`, `rng`, `verbose`: Engine options.

# Outputs
- Engine-specific fit result ([`MapFitResult`](@ref), `Chains`, or [`ViResult`](@ref)).
"""
function estimate(
    model::DynamicPPL.Model,
    x0::AbstractVector{<:Real};
    method::Symbol = :map,
    sampler = nothing,
    family::Symbol = :meanfield,
    n_samples::Integer = 1000,
    max_iter::Integer = 100,
    iterations::Integer = 2000,
    rng::AbstractRNG = Random.default_rng(),
    verbose::Bool = false
)
    if method === :map
        return fit_map(model, x0; iterations = iterations, verbose = verbose)
    elseif method === :mcmc
        smp = isnothing(sampler) ? NUTS() : sampler
        return sample_posterior(
            model, smp;
            n_samples = n_samples, rng = rng, verbose = verbose
        )
    elseif method === :vi
        return fit_vi(
            model;
            family = family, max_iter = max_iter,
            n_samples = n_samples, rng = rng, verbose = verbose
        )
    else
        error("Unknown method :$(method); use :map, :mcmc, or :vi.")
    end
end

"""
    sample_prior(model; rng = Random.default_rng())

Draws a single prior predictive realization from `model`.

# Inputs
- `model`: `DynamicPPL.Model` instance.
- `rng`: Random number generator.

# Outputs
- Prior sample draw returned by `rand(rng, model)`.
"""
function sample_prior(model::DynamicPPL.Model; rng::AbstractRNG = Random.default_rng())
    return rand(rng, model)
end

end # module InferenceBridge
