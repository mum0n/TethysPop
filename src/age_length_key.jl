# ------------------------------------------------------------------------------------
# Age-Length Key (ALK) expansion and conditional age assignment.
# ------------------------------------------------------------------------------------

"""
    AlkResult

Container for Age-Length Key (ALK) conditional probability expansion results.

# Fields
- `age_proportions::Vector{Float64}`: Estimated marginal age proportions ``P(a)``.
- `age_numbers::Vector{Float64}`: Expanded numbers at age ``C_a``.
- `transition_matrix::Matrix{Float64}`: Row-stochastic conditional probability matrix
  ``P(a \\mid l)`` with rows indexing length bins and columns indexing age classes.
"""
struct AlkResult
    age_proportions::Vector{Float64}
    age_numbers::Vector{Float64}
    transition_matrix::Matrix{Float64}
end

"""
    compute_alk_matrix(aged_counts::AbstractMatrix{<:Real}) -> Matrix{Float64}

Normalizes a two-way contingency table of aged subsample counts into a conditional
probability matrix ``P(a \\mid l)``, where rows correspond to length intervals and
columns correspond to age classes.

# Mathematical Formulation
```math
P(a \\mid l) = \\frac{A_{l,a}}{\\sum_{a'} A_{l,a'}}
```
Rows with zero total sampled individuals are left at zero.

# Inputs
- `aged_counts`: Matrix of dimensions `(n_lengths, n_ages)` where element `(l, a)` is
  the count of subsampled individuals in length bin `l` determined to be of age `a`.

# Outputs
- `Matrix{Float64}`: Row-stochastic conditional transition matrix of size
  `(n_lengths, n_ages)`.
"""
function compute_alk_matrix(aged_counts::AbstractMatrix{<:Real})
    n_len, n_age = size(aged_counts)
    alk = zeros(Float64, n_len, n_age)

    for l in 1:n_len
        row_tot = sum(aged_counts[l, :])
        if row_tot > 0
            alk[l, :] .= aged_counts[l, :] ./ row_tot
        end
    end
    return alk
end

"""
    apply_age_length_key(alk_matrix::AbstractMatrix{<:Real},
                         length_freq::AbstractVector{<:Real}) -> AlkResult

Applies an Age-Length Key conditional probability matrix to expand an observed length
frequency distribution into estimated numbers and proportions at age.

# Mathematical Formulation
Given observed length-class frequencies ``L_l`` across ``N_L`` length intervals and
conditional probabilities ``P(a \\mid l)``:

```math
C_a = \\sum_{l=1}^{N_L} L_l \\, P(a \\mid l), \\qquad
P(a) = \\frac{C_a}{\\sum_{a'} C_{a'}}
```

Assumes that the aged subsample and the bulk length-frequency sample are drawn from a
population sharing the same conditional age-at-length distribution ``P(a \\mid l)``.

# Inputs
- `alk_matrix`: Matrix of size `(n_lengths, n_ages)` containing conditional
  probabilities ``P(a \\mid l)`` or raw aged counts ``A_{l,a}``.
- `length_freq`: Vector of length `n_lengths` containing total length-frequency counts.

# Outputs
- [`AlkResult`](@ref) containing marginal age proportions, expanded numbers at age, and
  the row-normalized conditional probability matrix.

# References
- Fridriksson, A. 1934. On the calculation of age-distribution within a stock of cod by
  means of relatively few age-determinations as a key to measurements on a large scale.
  *Rapp. P.-V. Réun. Cons. Int. Explor. Mer* 86: 1–14.
- Kimura, D.K. 1977. Statistical study of the age-length key method. *Fish. Bull.* 75:
  191–198.
"""
function apply_age_length_key(
    alk_matrix::AbstractMatrix{<:Real},
    length_freq::AbstractVector{<:Real}
)
    n_len, n_age = size(alk_matrix)
    length(length_freq) == n_len ||
        throw(DimensionMismatch("length_freq length must match alk_matrix row count"))

    alk = compute_alk_matrix(alk_matrix)
    l_vec = Float64.(length_freq)
    c_a = vec(l_vec' * alk)

    tot = sum(c_a)
    p_a = tot > 0.0 ? c_a ./ tot : zeros(Float64, n_age)

    return AlkResult(p_a, c_a, alk)
end
