# StockSynthesis.jl — Size- and Age-Structured Stock Assessment

## Overview

`TethysPop.StockSynthesis` extends the age-structured `StatisticalCatchAtAge` framework to length- and size-structured population dynamics following the Stock Synthesis formulation (Methot and Wetzel 2013). It integrates somatic growth transition matrices, sex-specific selectivity and maturity schedules, size- and age-composition binning, and multi-series observation likelihoods within `Turing.jl` and `InferenceBridge`.

## Mathematical Formulation

### Size-Structured Population Dynamics

The population is partitioned into $n$ discrete length bins with midpoints $l_i$ and bounds $[l_i^{\mathrm{low}}, l_i^{\mathrm{high}}]$. The state vector $\mathbf{N}_t \in \mathbb{R}_{\ge 0}^n$ records numerical abundance across size classes at time step $t$.

#### Somatic Growth (von Bertalanffy)
Mean length at age $a$ follows the von Bertalanffy (1938) growth trajectory:

$$L(a) = L_\infty \left(1 - \exp\left(-k (a - t_0)\right)\right),$$

where $L_\infty$ is asymptotic length, $k$ is the Brody growth rate coefficient [$\mathrm{time}^{-1}$], and $t_0$ is the theoretical age at zero length.

#### Size Transition Matrix
The column-stochastic growth transition matrix $\mathbf{G} \in \mathbb{R}^{n \times n}$ specifies the conditional probability $G_{i,j}$ that an individual in size bin $j$ (at midpoint $l_j < L_\infty$) grows into size bin $i$ over time step $\Delta t$. Inverting the von Bertalanffy curve yields the effective age $a_j = t_0 - k^{-1} \log(1 - l_j / L_\infty)$ and expected post-growth length $\mu_{j} = L(a_j + \Delta t)$. Integrating a normal growth-increment distribution with standard deviation $\sigma_j = \mathrm{CV} \cdot (L_\infty - l_j)$ across target bin $i$ gives:

$$G_{i,j} = \frac{\Phi\left(\dfrac{l_i^{\mathrm{high}} - \mu_j}{\sigma_j}\right) - \Phi\left(\dfrac{l_i^{\mathrm{low}} - \mu_j}{\sigma_j}\right)}{\sum_{m=1}^n \left[\Phi\left(\dfrac{l_m^{\mathrm{high}} - \mu_j}{\sigma_j}\right) - \Phi\left(\dfrac{l_m^{\mathrm{low}} - \mu_j}{\sigma_j}\right)\right]},$$

where $\Phi$ denotes the standard normal cumulative distribution function.

#### State Transition Recurrence
Given natural mortality vector $\mathbf{M}$ (either constant $M$ or size- and sex-specific $M_{s,i}$) and catch removals $\mathbf{C}_t$, size-structured abundance advances according to:

$$\mathbf{N}_{t+1} = \mathbf{G} \left(\mathbf{N}_t \odot \exp(-\mathbf{M})\right) - \mathbf{C}_t.$$

### Selectivity and Life-History Schedules

Size-based vulnerability and biological schedules support sex-specific parameterization across $n_{\mathrm{sexes}}$ sex classes:
- **Commercial catch selectivity** (`sel_params`, dimension $n_{\mathrm{fleets}} \times n_{\mathrm{sel\_params}}$): Controls fishery vulnerability by size class.
- **Survey selectivity** (`survey_sel_params`, dimension $n_{\mathrm{surveys}} \times n_{\mathrm{sexes}} \times n_{\mathrm{sel\_params}}$): Controls sex-specific survey catchability by size class.
- **Maturity ogives** (`mat_at_size`, dimension $n_{\mathrm{sexes}} \times n_{\mathrm{size}}$): Fraction mature by sex and size bin.
- **Somatic weight-at-size** (`w_at_size`, dimension $n_{\mathrm{sexes}} \times n_{\mathrm{size}}$): Mean body mass per individual.
- **Fecundity-at-size** (`fec_at_size`, dimension $n_{\mathrm{sexes}} \times n_{\mathrm{size}}$): Per-capita reproductive output.
- **Natural mortality** (`m_size`, dimension $n_{\mathrm{sexes}} \times n_{\mathrm{size}}$): Instantaneous background mortality rate.

Three functional forms are implemented in `size_selectivity`:
- **Logistic**: $v(l) = \left[1 + \exp\left(-\gamma (l - l_{50})\right)\right]^{-1}$ for 50% selectivity length $l_{50}$ and slope $\gamma$.
- **Knife-edge**: $v(l) = \mathbb{I}(l \ge l_{\min})$.
- **Double-normal**: Dome-shaped vulnerability parameterized by peak length $l_{\mathrm{peak}}$, ascending width $\sigma_{\mathrm{asc}}$, descending width $\sigma_{\mathrm{desc}}$, and terminal plateau height.

### Observation Likelihood Components

Multiple observation series with distinct statistical error models can be combined into a joint objective function:

| Likelihood Type | Observation Domain | Negative Log-Likelihood Kernel |
|---|---|---|
| `:normal` | Continuous deviations | $\dfrac{1}{2 n} \sum_{i=1}^n (y_i - \hat{y}_i)^2$ |
| `:lognormal` | Positive continuous indices and catches | $\dfrac{1}{2} \sum_{i=1}^n \left(\log y_i - \log \hat{y}_i\right)^2$ |
| `:multinomial` | Size and age frequency counts | $-\log \mathrm{Multinomial}(\mathbf{n} \mid N_{\mathrm{eff}}, \hat{\mathbf{p}})$ |
| `:dirichlet_multinomial` | Overdispersed composition counts | $-\log \mathrm{DirichletMultinomial}(\mathbf{n} \mid N_{\mathrm{eff}}, N_{\mathrm{eff}} \hat{\mathbf{p}})$ |
| `:poisson` | Discrete count observations | $\sum_{i=1}^n \left(\hat{y}_i - y_i \log \hat{y}_i\right)$ |

### Size-Composition Processing

`SizeCompositionData` ingests either raw individual length measurements or pre-binned count vectors:
- Raw individual lengths are partitioned into uniform bins via `bin_lengths`.
- Sample counts are normalized to empirical proportions via `size_proportions`.
- Effective sample size is adjusted for within-haul correlation and process overdispersion via the HCAM relation:

$$N_{\mathrm{eff}} = \frac{N}{1 + \epsilon_{\mathrm{proc}} N}, \quad N = \sum_{i} n_i.$$

### Multi-Series Integration

Heterogeneous observation series are combined in a unified `Turing.jl` model (`bayesian_multi_series`) compatible with maximum a posteriori (`fit_map`), No-U-Turn MCMC (`sample_posterior`), and variational inference (`fit_vi`) via `InferenceBridge`:

```julia
obs_series = [[10.0, 12.0, 15.0], [50.0, 55.0, 60.0], counts]
pred_series = [[9.5, 11.5, 14.0], [48.0, 53.0, 58.0], pred_counts]
types = [:lognormal, :lognormal, :multinomial]

model = bayesian_multi_series(obs_series, pred_series, types)
# MAP estimation: fit_map(model, x0)
# MCMC sampling:  sample_posterior(model, NUTS(); n_samples = 1000)
# Variational VI: fit_vi(model)
```

For deterministic negative log-likelihood evaluation without instantiating a `DynamicPPL.Model`, `MultiSeriesLikelihood` and `total_nll` evaluate the weighted sum across `LikelihoodSpec` components directly.

### Size-Structured Equilibrium Reference Points

`size_msy_reference_points(model)` computes stationary equilibrium reference points by solving the yield-maximizing fishing mortality condition $\partial Y(F) / \partial F = 0$ over size-specific survivorship $l_i(F) = l_{i-1}(F) \exp(-(M_i + F v_i))$:
- `fmsy`: Instantaneous fishing mortality rate $F_{\mathrm{MSY}}$ maximizing equilibrium yield.
- `bmsy`: Equilibrium standing biomass $B_{\mathrm{MSY}} = \sum_{i} l_i(F_{\mathrm{MSY}}) w_i \omega_i$.
- `msy`: Maximum sustainable yield $\mathrm{MSY} = F_{\mathrm{MSY}} \sum_{i} l_i(F_{\mathrm{MSY}}) v_i w_i \omega_i$.
- `umsy`: Equilibrium exploitation fraction $U_{\mathrm{MSY}} = \mathrm{MSY} / B_{\mathrm{MSY}}$.

## Age-Structured Synthesis Variant

`bayesian_age_synthesis` provides an analogous age-structured state-space model coupling biomass depletion transitions with lognormal catch likelihoods, lognormal survey index likelihoods, and multinomial age-composition likelihoods:

```julia
ac = AgeCompositionData([10, 20, 15, 5]; ages = [1, 2, 3, 4])
model = bayesian_age_synthesis(obs_catch, obs_indices, [ac])

# Unified estimation via fit_age_synthesis
res_map  = fit_age_synthesis(obs_catch, obs_indices, [ac]; method = :map)
res_mcmc = sample_age_synthesis(obs_catch, obs_indices, [ac]; n_samples = 1000)
res_vi   = vi_age_synthesis(obs_catch, obs_indices, [ac]; max_iter = 100)
```

## Structural Assumptions and Group Weighting

- Growth transitions follow the von Bertalanffy parameterization across uniform size bins.
- Natural mortality defaults to a scalar $M$ unless a size- and sex-specific matrix `m_size` is supplied.
- Equilibrium reference points assume stationary growth, mortality, and selectivity schedules.
- Per-group weighting factors (`size_weights` on `SizeCompositionData` and `SizeStructuredModel`; `age_weights` on `AgeCompositionData`) scale predicted composition proportions and equilibrium biomass contributions to account for differential habitat availability or spatial sampling coverage (defaulting to unit weights).

## Standard Workflow

- Construct discrete size bins via `make_size_classes(min_size, max_size, n_classes)`.
- Specify somatic growth parameters via `GrowthParameters(linf, k; t0, cv)`.
- Instantiate the assessment container via `SizeStructuredModel(size_classes, growth, n_years, n_fleets, n_surveys)`.
- Bin length-frequency observations into `SizeCompositionData`.
- Estimate parameters via `fit_size_structured(obs_catch, obs_indices, size_comps; method = :map | :mcmc | :vi)`.
- Evaluate equilibrium reference points via `size_msy_reference_points(model)`.

## References

- Bertalanffy, L. von. 1938. A quantitative theory of organic growth (inquiries on growth laws II). *Hum. Biol.* 10: 181–213.
- Fournier, D.A., Hampton, J., and Sibert, J.R. 1998. MULTIFAN-CL: a length-based, age-structured model for fisheries stock assessment, with application to South Pacific albacore, *Thunnus alalunga*. *Can. J. Fish. Aquat. Sci.* 55: 2105–2116.
- Haddon, M. 2011. *Modelling and Quantitative Methods in Fisheries* (2nd ed.). Chapman and Hall/CRC, Boca Raton.
- Maunder, M.N., and Punt, A.E. 2013. A review of integrated analysis in fisheries stock assessment. *Fish. Res.* 142: 61–74.
- Methot, R.D., and Wetzel, C.R. 2013. Stock Synthesis: a biological and statistical framework for fish stock assessment and fishery management. *Fish. Res.* 142: 86–99.
- Quinn, T.J., and Deriso, R.B. 1999. *Quantitative Fish Dynamics*. Oxford University Press, New York.
- Thorson, J.T., and Minto, C. 2015. Mixed-effects models for fish growth. *Can. J. Fish. Aquat. Sci.* 72: 1–13.
