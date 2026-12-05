# ------------------------------------------------------------------------------------
# Solvers: shared scalar and vector root-finding facility backed by Roots.jl.
#
# Provides scalar root bracketing/secant search and vector Newton-Raphson iteration
# used across Baranov catch inversion, Virtual Population Analysis, per-recruit
# reference points, and multi-fleet MSY equilibrium calculations.
# ------------------------------------------------------------------------------------

"""
    TethysPop.Solvers

Shared numerical root-finding module providing [`solve_scalar_root`](@ref) and
[`solve_newton_vector`](@ref).
"""
module Solvers

using Roots
using LinearAlgebra

export solve_scalar_root, solve_newton_vector

"""
    solve_scalar_root(f, guess; lower = 0.0, upper = 100.0, tol = 1e-10) -> Float64

Finds a single real root of `f(x) = 0` near `guess` within `[lower, upper]`.

When `f(lower)` and `f(upper)` straddle zero, bisection (`Roots.Bisection()`) is used
to guarantee convergence inside the admissible bracket (preventing secant excursions
into negative fishing mortality when Baranov catch residuals flatten near zero). When
the bracket endpoints share the same sign, the solver falls back to a secant iteration
(`Roots.Order1()`) initialized at `guess`, raising an error if neither converges.

# Inputs
- `f`: Scalar residual function returning a `Real` (compatible with `ForwardDiff`).
- `guess`: Initial root estimate.
- `lower`, `upper`: Admissible search bracket bounds (`upper > lower`).
- `tol`: Absolute convergence tolerance `xatol` passed to `Roots.find_zero`.

# Outputs
- `Float64`: Converged root `x` satisfying `f(x) ≈ 0`.
"""
function solve_scalar_root(
    f::Function,
    guess::Real;
    lower::Real = 0.0,
    upper::Real = 100.0,
    tol::Real = 1.0e-10
)
    upper > lower || error("require upper ($upper) > lower ($lower).")
    isfinite(guess) || error("guess must be finite, got $guess.")
    lo = min(lower, upper)
    hi = max(lower, upper)

    flo, fhi = f(lo), f(hi)
    if flo == 0.0
        return Float64(lo)
    end
    if fhi == 0.0
        return Float64(hi)
    end
    if sign(flo) != sign(fhi)
        return find_zero(f, (lo, hi), Roots.Bisection(), xatol = tol, maxiter = 200)
    end

    # Bracket does not straddle a root; fall back to secant iteration from guess.
    try
        return find_zero(f, guess, Roots.Order1(), xatol = tol, maxiter = 200)
    catch
        error(
            "solve_scalar_root: no root found in bracket [$lo, $hi] and secant " *
            "fallback from guess=$guess failed. f(lo)=$flo, f(hi)=$fhi."
        )
    end
end

"""
    solve_newton_vector(F, J, x0; tol = 1e-10, max_iter = 100,
                        lower = nothing, upper = nothing) -> Vector{Float64}

Solves a nonlinear vector system ``\\mathbf{F}(\\mathbf{x}) = \\mathbf{0}`` via
Newton-Raphson iteration using an analytic Jacobian ``\\mathbf{J}(\\mathbf{x})``.

At each iteration, the linear system ``\\mathbf{J}(\\mathbf{x}_k)\\,\\Delta\\mathbf{x} =
\\mathbf{F}(\\mathbf{x}_k)`` is solved directly by matrix factorization and updated via
``\\mathbf{x}_{k+1} = \\mathbf{x}_k - \\Delta\\mathbf{x}``, projecting onto the box
``[\\text{lower}, \\text{upper}]`` when bounds are provided. Iteration terminates when
``\\|\\mathbf{F}(\\mathbf{x})\\|_2 < \\text{tol}`` or raises an error after `max_iter`
steps.

# Inputs
- `F`: Vector residual callable `F(x) -> Vector{Float64}`.
- `J`: Analytic Jacobian callable `J(x) -> Matrix{Float64}`.
- `x0`: Initial parameter vector of length `n`.
- `tol`: Euclidean norm convergence threshold on `F(x)`.
- `max_iter`: Maximum allowed Newton iterations.
- `lower`, `upper`: Optional element-wise box constraints of length `n`.

# Outputs
- `Vector{Float64}`: Converged solution vector `x`.
"""
function solve_newton_vector(
    F::Function,
    J::Function,
    x0::AbstractVector{<:Real};
    tol::Real = 1.0e-10,
    max_iter::Integer = 100,
    lower::Union{Nothing, AbstractVector} = nothing,
    upper::Union{Nothing, AbstractVector} = nothing
)
    n = length(x0)
    isnothing(lower) || length(lower) == n || error("lower bound must have $n elements.")
    isnothing(upper) || length(upper) == n || error("upper bound must have $n elements.")
    max_iter >= 1 || error("max_iter must be at least 1.")

    x = collect(Float64, x0)
    fx = F(x)
    iters = 0
    while norm(fx) >= tol
        iters += 1
        iters > max_iter && error(
            "Newton iteration did not converge in $max_iter iterations (‖F‖ = $(norm(fx)))."
        )
        dx = J(x) \ fx
        x .-= dx
        if !isnothing(lower) || !isnothing(upper)
            @inbounds for i in 1:n
                if !isnothing(lower) && x[i] < lower[i]
                    x[i] = lower[i]
                end
                if !isnothing(upper) && x[i] > upper[i]
                    x[i] = upper[i]
                end
            end
        end
        fx = F(x)
    end
    return x
end

end # module Solvers
