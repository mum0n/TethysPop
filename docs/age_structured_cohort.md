---
title: "Age-structured cohort-based population models"
author: "Jae S. Choi"
date: last-modified
date-format: "YYYY-MM-D"
toc: true
toc-depth: 4
number-sections: false
highlight-style: pygments
editor:
  render-on-save: false
  markdown:
    references:
      location: document
execute:
  echo: true
format:
  html: 
    code-fold: true
    code-overflow: wrap
    html-math-method: katex
    self-contained: true
    embed-resources: true
params:
  year_assessment: 2024
  model_variation: Maximum_likelihood_basic
---

<!-- Preamble

This Quarto document integrates R and Julia workflows for age-structured cohort reconstruction. To render to HTML via Quarto from the project docs directory:

>> make quarto FN=age_structured_cohort YR=2024 SOURCE=../scripts WK=../outputs DOCEXTENSION=html PARAMS="-P year_assessment:2024 -P model_variation:Maximum_likelihood_basic"

>> make quarto FN=age_structured_cohort YR=2024 SOURCE=../scripts WK=../outputs DOCEXTENSION=html PARAMS="-P year_assessment:2024 -P model_variation:Maximum_aposteriori"

-->

---

# Age-Structured Cohort-Based Population Dynamics

Age-structured models track discrete cohorts (year classes) across time to reconstruct demographic structure and exploitation history from commercial catch-at-age observations.

Cohort analysis and Virtual Population Analysis (VPA) rely on backward recursion from terminal boundary conditions:

- Instantaneous mortality is partitioned into natural mortality ($M$) and age-specific fishing mortality ($F_{a,t}$), with boundary conditions specified for the terminal assessment year and the oldest (plus-group) age classes:
  - Background natural mortality is treated as an exogenous constant or schedule (for example, $M = 0.2\;\mathrm{yr}^{-1}$).
  - Terminal fishing mortality across ages and historical fishing mortality for the oldest age classes (such as ages 7 and 8+) close the system of cohort equations.
- Historical cohort abundances are reconstructed backward in time from those terminal boundary values.
- Forward-projecting formulations, such as statistical catch-at-age and stock synthesis, invert this directionality by propagating parameterized initial abundances and recruitment forward through the Baranov catch equations.

In classical cohort reconstruction, commercial catch-at-age in numbers is assumed to be observed without error. Early virtual population reconstructions (Derzhavin 1922; Fry 1949) summed historical catches along cohort diagonals under discrete accounting:

$$N_{a+1, y+1} = N_{a, y} - C_{a, y} - D_{a, y},$$

where $N_{a,y}$ is cohort abundance at age $a$ and year $y$, $C_{a,y}$ is catch in numbers, and $D_{a,y}$ denotes natural deaths.

Continuous-time formulations introduced by Baranov (1918), Ricker (1948), Beverton and Holt (1957), and Paloheimo (1958) express cohort attrition in terms of instantaneous total mortality $Z_{a,t} = F_{a,t} + M_{a,t}$. Gulland (1965) demonstrated that integrating the cohort differential equation backward in time converges toward a stable historical abundance estimate as cumulative mortality increases ($\sum_{\tau} Z_{a+\tau, t+\tau} \gg 1$), whereas forward integration (Murphy 1965) amplifies errors in initial abundance and early-age fishing mortality exponentially.

Within a single annual interval $[t, t+1]$, cohort survival and cumulative catch satisfy:

$$N_{a+1, t+1} = N_{a, t} \exp(-Z_{a, t}) \iff N_{a, t} = N_{a+1, t+1} \exp(Z_{a, t}),$$

$$C_{a, t} = \frac{F_{a, t}}{Z_{a, t}} \left(1 - \exp(-Z_{a, t})\right) N_{a, t}.$$

At the terminal year $t = T$, specifying terminal fishing mortality $F_{a, T}$ and natural mortality $M_{a, T}$ determines terminal abundance directly:

$$N_{a, T} = \frac{C_{a, T}}{\dfrac{F_{a, T}}{Z_{a, T}} \left(1 - \exp(-Z_{a, T})\right)}.$$

For earlier years ($t < T$), substituting $N_{a,t} = N_{a+1,t+1} \exp(Z_{a,t})$ into the Baranov catch equation yields a nonlinear scalar equation in $F_{a,t}$ for each cell $(a,t)$.

To eliminate iterative nonlinear root-finding, Pope (1972) approximated fishery removals as an instantaneous Dirac impulse occurring at the midpoint of the annual cycle ($t + 0.5$), while natural mortality acts continuously at constant rate $M$:

$$N_{a + 0.5, \, t + 0.5} = N_{a, t} \exp\left(-\frac{M}{2}\right) - C_{a, t},$$

$$N_{a+1, t+1} = N_{a + 0.5, \, t + 0.5} \exp\left(-\frac{M}{2}\right) = N_{a, t} \exp(-M) - C_{a, t} \exp\left(-\frac{M}{2}\right).$$

Inverting this relation for $N_{a, t}$ provides an explicit backward recurrence:

$$N_{a, t} = N_{a+1, t+1} \exp(M) + C_{a, t} \exp\left(\frac{M}{2}\right),$$

from which the effective instantaneous fishing mortality follows as:

$$F_{a, t} = \log\left(\frac{N_{a, t}}{N_{a+1, t+1}}\right) - M.$$

Pope's mid-year approximation remains accurate across the domain $F < 1.2\;\mathrm{yr}^{-1}$ and $M < 0.3\;\mathrm{yr}^{-1}$. Independent estimates of $M$ can be obtained from linear regression of total mortality $Z$ against nominal fishing effort $E$ ($Z = M + q E$, where the intercept estimates $M$ and the slope estimates catchability $q$) or from life-history invariants.

When auxiliary fishery-independent survey indices are available, terminal cohort abundances or fishing mortalities can be calibrated by minimizing observation residuals—formulated as ADAPT-VPA (Gavaris 1988) for single or multiple age-structured indices, or Integrated Catch Analysis (ICA) when separable terminal fishing mortality constraints are imposed. Bayesian state-space formulations (Millar and Meyer 2000) extend these frameworks by assigning informative prior distributions to mortality rates, recruitment, and observation variances.

All backward cohort methods share structural boundary sensitivities: ageing imprecision smears cohort signals across adjacent diagonals, natural mortality $M$ is typically fixed rather than estimated, and unrecorded discards or spatial migration violate the closed-cohort conservation balance.

---

# Age-Based Fishery Modeling Implementation

The primary analytical packages used in this workflow are:

- [Julia](https://julialang.org/)
- [Turing.jl](https://turing.ml/stable/)
- `TethysPop.CohortAnalysis`

## Directory Configuration and Input Data

The example below uses the FAO Virtual Population Analysis dataset for Baltic cod (ICES Subdivisions 25–32):

```{julia}
#| eval: false 
#| output: false

using TethysPop
using TethysPop.CohortAnalysis

# Core methods: popes_cohort_analysis, standard_vpa, adapt_vpa,
# bayesian_cohort_analysis, bayesian_adapt_vpa, plot_state_variables

ages, yrs, C, A_yrs, A, body_weight_kg, maturity_ogive = data_baltic_cod_fao()

# Overlapping survey and catch years
yi = findall(x -> x in A_yrs, yrs)

# Catch matrix in floating-point numbers (age x year)
Cobs = Float64.(C)
```

## Cohort Analysis

Pope's cohort analysis initializes the terminal year and plus-group mortality boundaries ($M = 0.2\;\mathrm{yr}^{-1}$, constant fishing mortality across the two oldest age classes) and recurses backward through the catch matrix:

```{julia}
#| eval: false 
#| output: false

na, ny = size(C)
iplus = [na - 1, na]

M = 0.2

Fp = repeat([0.5], ny)
Ft = [0.1, 0.2, 0.4, 0.5, 0.5, 0.5, 0.5]
F = setup_F(Fp, Ft, type = "nonseparable", iplus = iplus)

N0 = setup_N(C, F, M; iplus = iplus)
N = cohort_analysis(N0, C, M; iplus = iplus)

F = compute_fishing_mortality!(F, N, M; iplus = iplus)
Fall, fsubset, pl = summary_fishing_mortality(F, subset = 1:5)
pl

B = N .* body_weight_kg[:, 1]
Bmat, Btot, Bssb, pl = compute_biomass(B, maturity_ogive)
pl

Cpred = catch_cohort_estimate(N, F, M)
```

## Virtual Population Analysis (VPA)

Calibrated VPA tunes the backward cohort reconstruction against fishery-independent survey indices $A_{a,t}$ by estimating age-specific catchability coefficients $q_a$ alongside terminal fishing mortalities $F_{a,T}$ and plus-group fishing mortalities $F_{A,t}$ under separable or non-separable mortality structures:

```{julia}
#| eval: false 
#| output: false

Fp0 = repeat([0.5], ny)
Ft0 = [0.1, 0.2, 0.4, 0.5, 0.5, 0.5, 0.5]
q0 = repeat([1.0], na)

Random.seed!(1)

Fishing_mortality_assumption = "separable"

Optim.Options(iterations = 1000)

res = optimize(fmod, MLE(), NelderMead())

Fp = [res.values[Symbol("Fp[$i]")] for i in 1:ny]
Ft_hat = [res.values[Symbol("Ft[$i]")] for i in 1:na]
F = setup_F(Fp, Ft_hat, type = Fishing_mortality_assumption, iplus = iplus)
N = setup_N(C, F, M; iplus = iplus)
N = cohort_analysis(N, C, M; iplus = iplus)

F = compute_fishing_mortality!(F, N, M; iplus = iplus)
Fall, fsubset, pl = summary_fishing_mortality(F, subset = 1:5)
pl

B = N .* body_weight_kg[:, 1]
Bmat, Btot, Bssb, pl = compute_biomass(B, maturity_ogive)
pl

Cpred = catch_cohort_estimate(N, F, M)

# Variational inference approximation (ADVI)
using Turing: Variational
advi = ADVI(10, 1000, AutoForwardDiff())
res = vi(fmod, advi)

n_samples = 100
samples = rand(res, n_samples)

Fp = [res.values[Symbol("Fp[$i]")] for i in 1:ny]
Ft_hat = [res.values[Symbol("Ft[$i]")] for i in 1:na]
q = [res.values[Symbol("q[$i]")] for i in 1:na]
S = [res.values[Symbol("S[$i, $j]")] for i in 1:na for j in 1:ny]

N = reshape(S, na, ny)

F = compute_fishing_mortality!(F, N, M; iplus = iplus)
Fall, fsubset, pl = summary_fishing_mortality(F, subset = 1:5)
pl

B = N .* body_weight_kg[:, 1]
Bmat, Btot, Bssb, pl = compute_biomass(B, maturity_ogive)
pl

Cpred = catch_cohort_estimate(N, F, M)

# Markov Chain Monte Carlo (Prior, SMC, and NUTS)
n_samples = 100
prior = sample(fmod, Prior(), n_samples)
showall(prior)

res = sample(fmod, Turing.SMC(), n_samples)

n_adapts, n_samples, n_chains, thin = 1000, 4000, 4, 0
target_acceptance_rate, max_depth, init_ϵ = 0.65, 8, 0.01

turing_sampler = Turing.NUTS(; adtype = AutoForwardDiff())
res = sample(fmod, turing_sampler, n_samples)

k = 1:n_samples
l = 1

Fp = [res[k, Symbol("Fp[$i]"), l] for i in 1:ny]
Ft = [res[k, Symbol("Ft[$i]"), l] for i in 1:na]
q = [res[k, Symbol("q[$i]"), l] for i in 1:na]
S = [res[k, Symbol("S[$i, $j]"), l] for i in 1:na for j in 1:ny]

S = vec(mean(hcat(S...), dims = 1))
N = reshape(S, na, ny)

F = compute_fishing_mortality!(F, N, M; iplus = iplus)
Fall, fsubset, pl = summary_fishing_mortality(F, subset = 1:5)
pl

B = N .* body_weight_kg[:, 1]
Bmat, Btot, Bssb, pl = compute_biomass(B, maturity_ogive)
pl

Cpred = catch_cohort_estimate(N, F, M)
```

# Diagnostic Output Summaries

The R chunks below compile regional diagnostic figures produced by the assessment run.

```{r}
#| eval: true
#| output: false
#| echo: false
#| label: setup

require(knitr)

knitr::opts_chunk$set(
  root.dir = data_root,
  echo = FALSE,
  out.width = "6.2in", 
  fig.retina = 2,
  dpi = 192
)

require(ggplot2) 
require(aegis)
require(gt)

year.assessment = params$year_assessment 
year_previous = year.assessment - 1

p = bio.snowcrab::load.environment(year.assessment = year.assessment)  
rootdir = file.path("..", "..")
outtabledir = file.path(p$annual.results, "tables")

years = as.character(1996:year.assessment)

lregions = list(region = c("cfanorth", "cfasouth", "cfa4x"))
reg_labels = c("N-ENS", "S-ENS", "CFA 4X")

regions = unlist(lregions)
nregions = length(regions)

loadfunctions("aegis")
loadfunctions("bio.snowcrab")

p$corners = data.frame(plon = c(220, 990), plat = c(4750, 5270))
p$mapyears = year.assessment + c(-5:0)

loc = file.path(rootdir, "model_fishery", "outputs", year.assessment, params$model_variation)
```

## Stock Status: Aggregate Biomass Index {.c}

```{r}
#| results: asis
#| echo: false
#| eval: true
#| output: true
#| fig-dpi: 144
#| fig-height: 4
#| label: fbindex-timeseries

fn = file.path(rootdir, "bio.data", "bio.snowcrab", "modelled", "default_fb", "aggregated_biomass_timeseries", "biomass_M0.png")
include_graphics(fn)
```

Fishable biomass index (t) estimated via CARSTM spatiotemporal conditional autoregressive modeling of snow crab survey densities. Vertical bars indicate 95% Bayesian credible intervals; wider intervals in 2020 reflect imputation across an unsampled survey year.

## Stock Status: Modeled Pre-Fishery Biomass {.c}

```{r}
#| results: asis
#| echo: false
#| eval: true
#| output: true
#| fig-dpi: 144
#| fig-height: 4 
#| label: logisticPredictions

for (r in 1:nregions) {
  reg = regions[r]
  REG = reg_labels[r] 
  cat("#### ", REG, "\n")
  fn = file.path(loc, paste("plot_predictions_", reg, ".png", sep = "")) 
  show_image(fn) 
  cat("\n\n")
} 
```

Posterior mean pre-fishery fishable biomass (kt, dark orange) and individual posterior trajectory draws (light orange) from Model 1. Survey biomass indices scaled by estimated catchability $q$ are shown in gray (post-fishery from 2004 onward; pre-fishery prior to 2004).

## Stock Status: Instantaneous Fishing Mortality {.c}

```{r}
#| results: asis
#| echo: false
#| eval: true
#| output: true
#| fig-dpi: 144
#| fig-height: 4
#| label: logisticFishingMortality

for (r in 1:nregions) {
  reg = regions[r]
  REG = reg_labels[r] 
  cat("#### ", REG, "\n")
  fn = file.path(loc, paste("plot_fishing_mortality_", reg, ".png", sep = "")) 
  show_image(check_file_exists(fn)) 
  cat("\n\n")
} 
```

Time series of estimated instantaneous fishing mortality $F_t$ from Model 1, showing posterior realizations and the posterior mean trajectory (darkest curve).

## Stock Status: Precautionary Reference Points {.c}

```{r}
#| results: asis
#| echo: false
#| eval: true
#| output: true
#| fig-dpi: 144
#| fig-height: 4
#| label: logistic-hcr

for (r in 1:nregions) {
  reg = regions[r]
  REG = reg_labels[r] 
  cat("#### ", REG, "\n")
  fn = file.path(loc, paste("plot_hcr_", reg, ".png", sep = "")) 
  show_image(check_file_exists(fn)) 
  cat("\n\n")
} 
```

Phase-plane trajectory of fishing mortality versus modeled biomass relative to biological reference points from Model 1. The terminal assessment year is indicated by the yellow circle with 95% credible bounds.

## Surplus Production (Schaefer Form) {.c}

```{r}
#| results: asis
#| echo: false
#| eval: true
#| output: true
#| fig-dpi: 144
#| fig-height: 4
#| label: logistic-surplus-production

for (r in 1:nregions) {
  reg = regions[r]
  REG = reg_labels[r] 
  cat("#### ", REG, "\n")
  fn = file.path(loc, paste("plot_surplus_production_", reg, ".png", sep = "")) 
  show_image(check_file_exists(fn)) 
  cat("\n\n")
} 
```

Annual surplus production trajectories from Model 1 across assessment years.

## Prior-Posterior Comparisons: Carrying Capacity ($K$; kt) {.c}

```{r}
#| results: asis
#| echo: false
#| eval: true
#| output: true
#| fig-dpi: 144
#| fig-height: 4
#| label: logistic-prior-posterior-K

for (r in 1:nregions) {
  reg = regions[r]
  REG = reg_labels[r] 
  cat("#### ", REG, "\n")
  fn = file.path(loc, paste("plot_prior_K_", reg, ".png", sep = "")) 
  show_image(check_file_exists(fn)) 
  cat("\n\n")
} 
```

Prior and posterior density comparison for carrying capacity $K$ (kt) from Model 1.

## Prior-Posterior Comparisons: Intrinsic Growth Rate ($r$) {.c}

```{r}
#| results: asis
#| echo: false
#| eval: true
#| output: true
#| fig-dpi: 144
#| fig-height: 4
#| label: logistic-prior-posterior-r

for (r in 1:nregions) {
  reg = regions[r]
  REG = reg_labels[r] 
  cat("#### ", REG, "\n")
  fn = file.path(loc, paste("plot_prior_r_", reg, ".png", sep = "")) 
  show_image(check_file_exists(fn)) 
  cat("\n\n")
} 
```

Prior and posterior density comparison for intrinsic rate of biomass increase $r$ ($\mathrm{yr}^{-1}$) from Model 1.

## Prior-Posterior Comparisons: Catchability Coefficient ($q$) {.c}

```{r}
#| results: asis
#| echo: false
#| eval: true
#| output: true
#| fig-dpi: 144
#| fig-height: 4
#| label: logistic-prior-posterior-q

for (r in 1:nregions) {
  reg = regions[r]
  REG = reg_labels[r] 
  cat("#### ", REG, "\n")
  fn = file.path(loc, paste("plot_prior_q1_", reg, ".png", sep = "")) 
  show_image(check_file_exists(fn)) 
  cat("\n\n")
} 
```

Prior and posterior density comparison for survey catchability coefficient $q$ from Model 1.

## Prior-Posterior Comparisons: Observation Error ($\sigma_o$) {.c}

```{r}
#| results: asis
#| echo: false
#| eval: true
#| output: true
#| fig-dpi: 144
#| fig-height: 4
#| label: logistic-prior-posterior-obserror

for (r in 1:nregions) {
  reg = regions[r]
  REG = reg_labels[r] 
  cat("#### ", REG, "\n")
  fn = file.path(loc, paste("plot_prior_bosd_", reg, ".png", sep = "")) 
  show_image(check_file_exists(fn)) 
  cat("\n\n")
} 
```

Prior and posterior density comparison for observation error standard deviation (kt) from Model 1.

## Prior-Posterior Comparisons: Process Error ($\sigma_p$) {.c}

```{r}
#| results: asis
#| echo: false
#| eval: true
#| output: true
#| fig-dpi: 144
#| fig-height: 4
#| label: logistic-prior-posterior-processerror

for (r in 1:nregions) {
  reg = regions[r]
  REG = reg_labels[r] 
  cat("#### ", REG, "\n")
  fn = file.path(loc, paste("plot_prior_bpsd_", reg, ".png", sep = "")) 
  show_image(check_file_exists(fn)) 
  cat("\n\n")
} 
```

Prior and posterior density comparison for process error standard deviation from Model 1.
