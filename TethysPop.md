---
title: "TethysPop.jl: A Modular Framework for Fisheries Stock Assessment, Population Dynamics, and Harvest Management"
subtitle: "Phenomenological, cohort, age-, size-, and stage-structured representations with a shared inference and simulation substrate"
author:
  - name: Jae S. Choi
    affiliation: Bedford Institute of Oceanography, Fisheries and Oceans Canada, Dartmouth, Nova Scotia, Canada
    email: jae.choi@dfo-mpo.gc.ca
    orcid: 0000-0003-3632-5723
date: "December 2026"
abstract: |
  TethysPop.jl is a modular toolkit for marine population dynamics, stock
  assessment, and harvest management. It separates macroscopic
  phenomenological representations of aggregate biomass from structured
  demographic models that resolve age, size, ontogenetic stage, and
  developmental lags. The package spans discrete and continuous surplus
  production, backward cohort reconstruction (Pope's approximation, exact
  Baranov virtual population analysis, and ADAPT calibration),
  forward-simulating statistical catch-at-age with multi-fleet Baranov
  equations and phased automatic-differentiation optimization, size- and
  age-structured stock synthesis, stage-classified Leslie and Lefkovitch
  demography, yield- and spawning-biomass-per-recruit analysis,
  Deriso--Schnute delay-difference dynamics, and multi-stage continuous delay
  differential equations coupled to non-stationary viable habitat. A single
  inference bridge exposes maximum a posteriori, Hamiltonian Monte Carlo, and
  variational engines over one Turing model specification, and a unified
  simulation engine couples deterministic, agent-based, and Gillespie
  stochastic projections. Every model class is configured from typed TOML
  files in which missing keys raise rather than defaulting silently, and
  results persist to open columnar and multidimensional formats. This paper
  consolidates the mathematical formulation, analytical assumptions,
  implementation, and workflow of each model class, with references and
  demonstration figures.
keywords: |
  Keywords: fisheries stock assessment; surplus production; statistical
  catch-at-age; virtual population analysis; delay differential equations;
  stage matrix models; per-recruit analysis; harvest control rules;
  management strategy evaluation; Bayesian inference; Julia
bibliography: references.bib
citeproc: true
documentclass: article
papersize: letterpaper
fontsize: 11pt
geometry: margin=2.5cm
colorlinks: true
linkcolor: NavyBlue
urlcolor: RoyalBlue
---

# Introduction

Marine stock assessment requires representing population dynamics across a hierarchy of organizational scales, from aggregate standing biomass to age-, size-, and stage-resolved demographic structure. The choice of representation determines which processes are explicit, which are absorbed into apparent parameters, and which remain latent. A phenomenological surplus production model summarizes net population turnover with two parameters and is appropriate when data support only an aggregate index; an age-structured statistical catch-at-age model resolves cohort dynamics and gear selectivity but requires catch-at-age and composition observations; a stage-structured delay differential model resolves developmental lags and habitat-constrained crowding but introduces structural constants that data rarely identify.

TethysPop.jl organizes these representations as independent model classes that share a common configuration, inference, and simulation substrate rather than as a single monolithic assessment. Each model class is a self-contained submodule with a documented mathematical formulation, explicit analytical assumptions, and a typed configuration interface in which user-level parameters are read from TOML files and missing keys raise an error rather than falling back to compiled-in defaults. The design principle is systematic coherence: the same transition function, the same root solver, and the same inference bridge are reused across model classes so that deterministic projection and Bayesian inference cannot diverge, and so that adding a new representation does not require re-deriving shared arithmetic.

The model classes are grouped by the demographic resolution they provide. Aggregate biomass dynamics (discrete and continuous surplus production) treat the population as a single extensive state variable. Cohort analysis and virtual population analysis reconstruct historical abundance backward from catch-at-age. Statistical catch-at-age and stock synthesis propagate parameterized structure forward through the Baranov catch equation. Stage matrix models and per-recruit analysis provide closed-form demographic and per-cohort summaries. Delay-difference and delay differential models resolve developmental lags. Empirical estimators, harvest control rules, and management strategy evaluation support data-poor diagnosis and closed-loop management. A unified inference bridge and simulation engine couple all of these to maximum a posteriori, Hamiltonian Monte Carlo, and variational estimation, and to deterministic, agent-based, and Gillespie stochastic projection.

The package is implemented in Julia [@Bezanson_et_al_2017] and depends on the foundational geospatial, storage, and partitioning layer of the ecosystem, Tethys.jl [@Choi2026Tethys]. Publication figures for partitions and diagnostics are provided by TethysPlots.jl [@Choi2026TethysPlots], while in-package terminal diagnostics use UnicodePlots. The remainder of this paper presents each model class in turn, then the shared data model, inference substrate, and reproducibility workflow.

# Software architecture

The package exposes specialized functional namespaces and shared infrastructure modules:

```
TethysPop
├── Config                      # Typed TOML accessors; missing keys raise errors
├── Solvers                     # Shared scalar and vector root-finding (Roots.jl)
├── InferenceBridge             # MAP (Optim L-BFGS), MCMC (NUTS), VI (ADVI)
├── StatisticalCatchAtAge       # Age-structured synthesis and multi-fleet reference points
├── BiomassDynamics             # Discrete Schaefer surplus production
├── ContinuousBiomassDynamics   # Continuous logistic dynamics, semi-implicit Euler
├── CohortAnalysis              # Pope, exact Baranov VPA, ADAPT calibration
├── DelayDifferential           # Multi-stage DDEs and Deriso-Schnute delay-difference
├── Empirical                   # Catch curves, depletion, age-length keys
├── Management                  # Hockey-stick HCR, TAC stabilizer, closed-loop MSE
├── StageMatrix                 # Leslie and Lefkovitch projection matrices
├── PerRecruit                  # YPR and SPR with reference-point root finding
├── StockSynthesis              # Size- and age-structured assessment
└── SimulationEngine            # Deterministic, agent-based, and Gillespie projection
```

Two cross-cutting facilities coordinate estimation and projection. `InferenceBridge` specifies an estimation problem once as a Turing.jl model [@Ge_et_al_2018] and dispatches across `:map`, `:mcmc`, and `:vi` engines without duplicating likelihood or state-transition code. `SimulationEngine` maps estimated parameters from any model into a canonical `BiologicalParameters` structure and projects state variables forward or backward under deterministic mean-field, discrete-agent, or continuous-time stochastic reaction-network representations.

## Typed configuration

`TethysPop.Config` provides strict TOML parsing and validation. `parse_file(path)` reads a configuration, `require_section` and `require_key` enforce required structure, and typed extractors (`load_float`, `load_int`, `load_bool`, `load_reals`, `load_ints`) apply domain validators such as `positive`, `non_negative`, and `unit_range_ok`. A missing key raises with the section and file name in the message. This convention is deliberate: a stock assessment that silently substitutes a default natural mortality or selectivity parameter produces a plausible but unreproducible result, whereas an explicit error forces the configuration to state the model.

```julia
using TethysPop

model = StockModel("data/silverhake")
result = fit(model; verbose = true)
ref_points = calc_reference_points(model, result.x)
risk_table = decision_table(model, result.x)
```

## Shared solvers

`TethysPop.Solvers` wraps Roots.jl and provides scalar and vector Newton solvers shared by cohort inversion, per-recruit reference points, and equilibrium yield calculations. The multi-gear Baranov solver passes an analytic Jacobian to `solve_newton_vector`; the per-recruit routines use `solve_scalar_root`; the delay-difference and stage-matrix modules reuse the same primitives.

# Aggregate biomass dynamics

## Discrete logistic surplus production

Macroscopic representations of population dynamics aggregate internal demographic degrees of freedom---age structure, somatic growth, maturation, and spatial heterogeneity---into a single extensive state variable such as total numerical abundance $N$ or standing biomass $B$ [@Verhulst_1845; @McKendrick_Pai_1912; @Pearl_Reed_1920; @Lotka_1925; @Bacaer_2011]. This phenomenological perspective summarizes net population turnover using two parameters: an intrinsic specific growth rate $r$ [$\mathrm{time}^{-1}$] governing low-density exponential expansion, and an upper asymptotic carrying capacity $K$ [abundance or mass] representing aggregate environmental and resource constraints.

Lotka [-@Lotka_1925] established a formal dynamical justification for the logistic equation by expanding an arbitrary autonomous growth law $\dot{N} = G(N)$ as a Maclaurin series around extinction ($G(0) = 0$):

$$
\frac{dN}{dt} = G'(0) N + \frac{1}{2} G''(0) N^2 + \mathcal{O}(N^3).
$$

Identifying the linear specific growth rate as $r = G'(0) > 0$ and the leading self-damping coefficient as $-\tfrac{1}{2}G''(0) = rK^{-1} > 0$, truncation at second order yields the canonical logistic differential equation

$$
\frac{dN}{dt} = r N \left(1 - \frac{N}{K}\right) + \mathcal{O}(N^3).
$$

Pianka [-@Pianka_1970] derived the same quadratic form by assuming that per-capita birth rate $\beta(N) = \beta_0 - eN$ and per-capita death rate $\delta(N) = \delta_0 + fN$ vary linearly with density; at stationary equilibrium $N = K$ per-capita births balance deaths, giving $r_0 = \beta_0 - \delta_0 = (e + f)K$.

### Discrete-time formulation

In discrete time, the sigmoid Beverton--Holt recurrence constitutes the exact analytical discrete counterpart to the continuous logistic differential equation [@Beverton_Holt_1957; @Bohner_Chieochan_2013]:

$$
n_{t+1} = \frac{\nu K_t n_t}{K_t + (\nu - 1) n_t},
$$

for time-varying carrying capacity $K_t > 0$, per-step proliferation factor $\nu > 1$, and abundance $n_t > 0$. Defining $r = (\nu - 1)/\nu$ so that $\nu = (1 - r)^{-1}$, algebraic inversion for $\Delta n_t = n_{t+1} - n_t$ gives

$$
\Delta n_t = \frac{r n_{t+1}(K_t - n_{t+1})}{K_t - r n_{t+1}}
= r n_{t+1}\left(1 - \frac{n_t}{K_t}\right),
$$

which converges to the logistic differential equation as $\Delta t \to 0$.

Applying an explicit forward Euler discretization to the continuous logistic equation introduces finite-step truncation artifacts. Normalizing abundance to the non-dimensional depletion variable $z = N/K$ gives $\dot{z} = rz(1 - z)$, and forward Euler integration over a step $\Delta\tau$ yields the quadratic logistic map

$$
z_{t+1} = (1 + \Delta\tau\, r) z_t - \Delta\tau\, r z_t^2.
$$

Because forward Euler extrapolates the instantaneous tangent slope across the full interval, large time steps ($\Delta\tau = 1$ yr) violate the infinitesimal-step assumption whenever $r\Delta\tau$ is appreciable, inducing numerical overshooting, period-doubling oscillations, or negative state excursions. The `TethysPop.BiomassDynamics` module implements the explicit forward Euler map as the standard discrete transition and clamps negative biomass to zero at the boundary, exposing this discretization trade-off directly.

### Surplus production in fisheries

In fisheries stock assessment the logistic model is applied to aggregate standing biomass $B_t$ as a macroscopic mass-balance representation [@Schaefer_1954]. Over an annual interval,

$$
B_{t+1} = B_t + R_t + G_t - M_t - C_t,
$$

where $R_t$ is biomass recruitment, $G_t$ is somatic tissue growth, $M_t$ is natural mortality loss, and $C_t$ is fishery harvest. Combining recruitment, growth, and natural mortality into a single net production function $S(B_t) = R_t + G_t - M_t$ yields

$$
B_{t+1} = B_t + S(B_t) - C_t,
$$

where $S(B_t)$ is surplus production: the net biomass increment harvestable while maintaining standing biomass invariant. Common parameterizations are

- Schaefer [-@Schaefer_1954] symmetric quadratic form: $S(B) = rB(1 - B/K)$;
- Fox [-@Fox_1970] Gompertz logarithmic form: $S(B) = rB(1 - \log B / \log K)$;
- Pella and Tomlinson [-@Pella_Tomlinson_1969] generalized skewed form: $S(B) = (rB/p)[1 - (B/K)^p]$.

The Pella--Tomlinson function reduces to the Schaefer form at $p = 1$ and converges to the Fox form as $p \to 0$.

### Biological reference points

At equilibrium ($\Delta B_t = 0$ and $C_t$ set to the surplus), the Schaefer model admits closed-form reference points:

$$
B_{\mathrm{MSY}} = \frac{K}{2}, \qquad
\mathrm{MSY} = \frac{rK}{4}, \qquad
F_{\mathrm{MSY}} = \frac{r}{2}, \qquad
U_{\mathrm{MSY}} = 1 - e^{-F_{\mathrm{MSY}}}.
$$

The instantaneous harvest rate $F_{\mathrm{MSY}} = r/2$ reflects continuous production; the cohort exploitation fraction $U_{\mathrm{MSY}} = 1 - \exp(-F_{\mathrm{MSY}})$ accounts for non-linear stock depletion across the annual integration cycle. The equilibrium catch-to-biomass fraction of the discrete map is reported separately as $u_{\mathrm{harvest}} = \mathrm{MSY}/B_{\mathrm{MSY}} = F_{\mathrm{MSY}} = r/2$, because at equilibrium the annual removal equals surplus production. Surveys do not always occur at the start of the management year; the model incorporates intra-annual timing fractions $\tau \in [0,1]$ (spring pre-fishery versus autumn post-fishery) and catchability $q$:

$$
I_t = q\left(B_t - \tau C_t\right).
$$

### Bayesian state-space formulation

The state-space formulation separates process error (environmental stochasticity in biological production) from observation error in survey indices [@Hilborn_Walters_1992; @Meyer_Millar_1999; @Polacheck_Hilborn_Punt_1993]:

$$
\log(B_{t+1}) \sim \mathcal{N}\left(\log\left(B_t + rB_t(1 - B_t/K) - C_t\right),\, \sigma_p^2\right),
$$

$$
\log(I_t) \sim \mathcal{N}\left(\log(qB_t),\, \sigma_o^2\right).
$$

The same transition function `logistic_step_frac(m, r, k, c)` with normalized state $m = B/k$ is shared by deterministic simulation and Bayesian inference, so the two views cannot diverge.

### Implementation and workflow

The `TethysPop.BiomassDynamics` submodule exposes `logistic_step`, `logistic_step_frac`, `simulate_logistic_discrete`, `logistic_msy_reference_points`, and `bayesian_logistic_discrete`. `LogisticDiscreteResult` carries `years`, `biomass`, `biomass_post`, `removals`, `survey_pred`, `harvest_rate`, and `surplus_production`. A representative workflow simulates forward dynamics under constant removals, evaluates equilibrium reference points, and computes the fishery depletion footprint

$$
\text{Footprint}_t = \frac{B_t^{\text{unfished}} - B_t^{\text{fished}}}{B_t^{\text{unfished}}}.
$$

```julia
using TethysPop
using TethysPop.BiomassDynamics

years = collect(2000:2024)
catches = fill(150.0, length(years))
sim = simulate_logistic_discrete(years, catches; r = 0.35, k = 2500.0,
                                 b0 = 1800.0, q = 1.0)
rp = logistic_msy_reference_points(0.35, 2500.0)   # bmsy, msy, fmsy, umsy, u_harvest
```

![Discrete Schaefer surplus production. (A) Simulated pre- and post-fishery biomass, predicted survey index, removals, and the $B_{\mathrm{MSY}}$ level. (B) The parabolic surplus production function with its maximum at $B_{\mathrm{MSY}}$.](media/fig_surplus_production.png){#fig_surplus width=95%}

### Assumptions, strengths, and weaknesses

Assumptions: biomass, catch, and survey index share consistent units and refer to the same aggregate stock; the survey index is a fixed proportion of biomass with constant catchability; equilibrium reference points hold only near equilibrium; seasonal timing $\tau$ is constant unless a transition year is specified; log-scale process errors are independent across years.

Strengths: compact parameterization suitable for short or sparse catch-and-index series; closed-form equilibrium reference points; separation of process and observation error avoids the bias of pure observation-error least-squares fits.

Weaknesses: no age structure, selectivity, or ontogenetic shifts in availability; $K$ and $q$ are separately identified only through contrast in the index series; sensitive to assumed survey timing $\tau$; intermittent or impulsive removals violate the equilibrium reference-point derivation, so $F_{\mathrm{MSY}}$ is indicative rather than an exact harvest threshold.

## Continuous-time surplus production

The `TethysPop.ContinuousBiomassDynamics` submodule carries the logistic model in continuous time, so removals enter at their actual timing and the trajectory between removals is resolved. Aggregate biomass obeys

$$
\frac{dB}{dt} = rB\left(1 - \frac{B}{K}\right) - Y(t)
\qquad \text{or} \qquad
\frac{dB}{dt} = rB\left(1 - \frac{B}{K}\right) - F(t)B,
$$

with intrinsic growth rate $r$ [$\mathrm{time}^{-1}$], carrying capacity $K$ [mass], instantaneous removal rate $Y(t)$ [$\mathrm{mass}\cdot\mathrm{time}^{-1}$], and instantaneous fishing mortality $F(t)$ [$\mathrm{time}^{-1}$].

For an integration step $\Delta t$, the interval catch mass extracted over $[t, t + \Delta t]$ is $C_t = \bar{Y}_t \Delta t$. Integration uses the semi-implicit Euler step

$$
B_{t+1} = \frac{B_t + \Delta t\, r B_t - C_t}{1 + \Delta t\, r B_t / K},
$$

which is the exact solution of the logistic ordinary differential equation when the removal rate $\bar{Y}_t = C_t/\Delta t$ is held constant over the step. The `BiomassDynamics` forward Euler map is the same equation integrated with forward Euler over a unit step. Forward Euler is not exact and overshoots $K$ when $r\Delta t$ is large, which is why the semi-implicit form is used here.

The `catches` argument is interval removal mass $C_t$ [mass], not an instantaneous rate. When $\Delta t \ne 1$, passing an instantaneous rate causes a $1/\Delta t$ dimensional error. The instantaneous removal rate is $\bar{Y}_t = C_t/\Delta t$ and the instantaneous fishing mortality is $F_t = C_t/(B_t \Delta t)$. Model error is multiplicative, so a stock an order of magnitude larger has proportionally larger absolute process noise.

Equilibrium reference points are closed-form at $dB/dt = 0$: $B_{\mathrm{MSY}} = K/2$, $\mathrm{MSY} = rK/4$, $F_{\mathrm{MSY}} = r/2$, $U_{\mathrm{MSY}} = 1 - \exp(-r/2)$. The submodule exposes `integrate_continuous_biomass`, `simulate_continuous_biomass`, `continuous_msy_reference_points`, and `bayesian_continuous_logistic_model`, and uses the same three inference engines as every other model class through `InferenceBridge`.

Assumptions: biomass, catch, and index are in consistent units and refer to one aggregate pool; the index is a fixed proportion of biomass with constant catchability; removals are applied continuously over each step rather than as a single impulse. Strengths: $\Delta t < 1$ resolves within-year removal timing; the semi-implicit step cannot overshoot $K$ or produce negative biomass; reference points are closed-form. Weaknesses: no age structure, selectivity, or ontogenetic change; with a weak index, $K$ and $q$ are only jointly identified through the shape of the series; equilibrium reference points assume the stock is near equilibrium.

# Cohort analysis and virtual population analysis

Cohort analysis and virtual population analysis (VPA) reconstruct historical abundance-at-age $N_{a,t}$ and fishing mortality $F_{a,t}$ backward through time from catch observations $C_{a,t}$, following cohorts diagonally across the catch matrix [@Megrey_1989]. Within a single annual interval,

$$
N_{a+1,t+1} = N_{a,t}\exp(-Z_{a,t})
\iff
N_{a,t} = N_{a+1,t+1}\exp(Z_{a,t}),
$$

$$
C_{a,t} = \frac{F_{a,t}}{Z_{a,t}}\left(1 - \exp(-Z_{a,t})\right) N_{a,t},
$$

where $Z_{a,t} = F_{a,t} + M_{a,t}$ is total instantaneous mortality. At the terminal year $t = T$, specifying terminal fishing mortality and natural mortality determines terminal abundance directly:

$$
N_{a,T} = \frac{C_{a,T}}{\dfrac{F_{a,T}}{Z_{a,T}}\left(1 - \exp(-Z_{a,T})\right)}.
$$

## Pope's approximation

Pope [-@Pope_1972] approximated fishery removals as an instantaneous Dirac impulse at the midpoint of the annual cycle while natural mortality acts continuously at constant rate $M$, eliminating iterative nonlinear root-finding:

$$
N_{a,t} = N_{a+1,t+1}\exp(M) + C_{a,t}\exp\left(\frac{M}{2}\right),
$$

from which $F_{a,t} = \log(N_{a,t}/N_{a+1,t+1}) - M$. Pope's mid-year approximation remains accurate across $F < 1.2\;\mathrm{yr}^{-1}$ and $M < 0.3\;\mathrm{yr}^{-1}$. `popes_cohort_analysis` implements it and returns a `VpaResult`.

## Exact Baranov VPA

The exact Baranov VPA [@Gulland_1965] relaxes the mid-year impulse assumption by inverting the continuous Baranov catch equation jointly with exponential cohort survival. Substituting $N_{a,t} = N_{a+1,t+1}\exp(Z_{a,t})$ into the catch equation yields a nonlinear scalar equation in $F_{a,t}$ for each cell, solved by Newton--Raphson until $|f(F)| < 10^{-8}$. Gulland demonstrated that integrating the cohort equation backward in time converges toward a stable historical abundance estimate as cumulative mortality increases, whereas forward integration [@Murphy_1965] amplifies errors in initial abundance and early-age fishing mortality exponentially. `standard_vpa` uses Pope's approximation as the initial iterate.

## ADAPT calibration

ADAPT-VPA [@Gavaris_1988] calibrates terminal abundances $N_{\text{term}}$ by minimizing log-residuals between reconstructed numbers and tuning survey indices $I_{a,t}$, profiling catchability analytically as $\log q_a = \overline{\log I_{a,t} - \log N_{a,t}}$:

$$
I_{a,t} = q_a N_{a,t}^{\gamma_a} e^{\epsilon_{a,t}},
\qquad
\min_{N_{\text{term}}} \sum_{a,t}\left(\log I_{a,t} - \log(q_a N_{a,t})\right)^2.
$$

The age-specific catchabilities are concentrated out, so the optimization runs only over terminal fishing mortalities. `adapt_vpa` returns an `AdaptResult` with `converged`, `iterations`, and `residual_variance` for direct convergence auditing. Bayesian VPA formulations (`bayesian_cohort_analysis`, `bayesian_adapt_vpa`) place priors on terminal abundances, survey catchabilities, and observation variance in Turing.

Assumptions: $M$ is known and constant (or supplied per age and year); catch is known without error and expressed in numbers, not biomass; the plus group is specified by `plus_group_age`; backward recursion conditions on terminal-year $F$, which propagates along each cohort; survey indices map multiplicatively to abundance with log-scale observation errors.

Strengths: requires only catch-at-age and $M$, enabling historical reconstruction without a survey; conditional profiling of $q_a$ removes nuisance parameters and avoids degeneracy; comparing Pope's approximation against Gulland VPA diagnoses departures from mid-year catch timing.

Weaknesses: no stock--recruitment feedback; systematic bias in assumed $M$ maps directly into bias in estimated $F$; ageing imprecision smears cohort signals across adjacent diagonals; with an uninformative survey the ADAPT objective is flat and terminal $F$ is weakly identified.

# Statistical catch-at-age

The `TethysPop.StatisticalCatchAtAge` submodule implements forward-simulating age-structured population dynamics with multi-fleet Baranov catch equations, parametric and spline selectivity, automatic differentiation through ForwardDiff.jl, phased L-BFGS optimization, and multi-fleet equilibrium reference points. It is one instance of the integrated-analysis tradition in fisheries assessment [@Fournier_Archibald_1982; @Fournier_Hampton_Sibert_1998; @Maunder_Punt_2013]. Cohorts advance across ages $1$ to $A$ under continuous exponential decay

$$
N_{t+1,a+1} = N_{t,a}\exp\left(-(M_a + F_{t,a})\right),
$$

with a plus group ($A = A+$) accumulating older survivors

$$
N_{t+1,A} = N_{t,A-1}e^{-(M_{A-1}+F_{t,A-1})} + N_{t,A}e^{-(M_A+F_{t,A})}.
$$

Instantaneous fishing mortality is separable across gears, $F_{t,a} = \sum_g s_{g,a}F_{t,g}$, and catches are integrated via the Baranov catch equation [@Baranov_1918]

$$
C_{t,g,a} = \frac{s_{g,a}F_{t,g}}{Z_{t,a}}\left(1 - e^{-Z_{t,a}}\right)N_{t,a},
$$

where $Z_{t,a} = M_a + \sum_g s_{g,a}F_{t,g}$ is total instantaneous mortality. Survey abundance indices follow a lognormal likelihood with survey catchability $q_s$ and survey selectivity $s_{s,a}$:

$$
I_{t,s} = q_s\sum_a s_{s,a}N_{t,a}\exp\left(-\tau_s Z_{t,a}\right).
$$

The multi-gear Baranov solver `solve_baranov_f(ct, m, V, na, wa; tol, max_iter, f_lower, f_upper)` inverts the coupled system for fleet multipliers $f_k$ given observed catch weights, with the analytic Jacobian passed to the shared Newton solver.

## Stock--recruitment

The Beverton--Holt relationship is parameterized with steepness $h$ and unfished recruitment $R_0$:

$$
R_t = \frac{4hR_0S_{t-1}}{S_0(1-h) + S_{t-1}(5h-1)}
\exp\left(\omega_t - \frac{\sigma_R^2}{2}\right),
$$

where $S_t = \sum_a N_{t,a}w_{t,a}m_a$ is spawning stock biomass and $\omega_t$ are annual recruitment anomalies. The Goodyear compensation ratio is $\kappa = 4h/(1-h)$ for Beverton--Holt [@Myers_et_al_1999]. Length-at-age follows von Bertalanffy growth [@von_Bertalanffy_1938], $l_a = L_\infty(1 - e^{-k(a - t_0)})$, mean weight-at-age is $w_a = \alpha\, l_a^{\beta}$ (the allometric coefficients stored as `a`, `b` in `StockData`), and maturity is $m_a = \mathrm{plogis}(a; a_h, g_h)$. A Ricker form is also available through `rec_type = 2`.

## Objective function and likelihoods

`objective_function(model, x, ctx)` returns the total negative log-posterior and an `ObjectiveComponents` breakdown:

- catches: normal negative log-likelihood on log-catch residuals $\eta_{k,t} = \log C_{k,t}^{\mathrm{obs}} - \log \hat{C}_{k,t}$;
- surveys: lognormal likelihood with conditional maximum likelihood catchability $\hat{q}_i = \exp(\bar{z}_i)$, where $z_{i,t} = \log I_{i,t} - \log V_{i,t}$ [@Walters_Ludwig_1994], or first-difference penalties under a random-walk catchability option;
- age compositions: concentrated multivariate logistic negative log-likelihood (`dmvlogistic`) [@Schnute_Richards_1995] or pooled multinomial with tail-bin pooling and HCAM effective sample size $N_{\mathrm{eff}} = N/(1 + \epsilon_{\mathrm{proc}}N)$;
- stock--recruitment deviations: normal penalty on bias-corrected log recruitment residuals;
- selectivity regularization: second-difference curvature penalties, descending-limb doming penalties, and zero-mean row and column constraints;
- priors and penalties: normal, lognormal, location-scale beta, and gamma priors on leading parameters, normal priors on $\log q_i$, and quadratic regularization on mean log fishing mortality and natural-mortality spline nodes.

## Phased optimization and reference points

Optimization proceeds through sequential parameter phases using ForwardDiff dual numbers with box-constrained L-BFGS in Optim.jl; a negative phase holds a parameter at its initial value throughout estimation. The submodule exposes `StockModel`, `fit`, `project_population`, `decision_table`, `simulate_data`, `calc_reference_points`, `calc_selectivities`, `calc_total_mortality`, `calc_numbers_at_age`, `calc_fishery_observations`, `calc_survey_observations`, `calc_stock_recruitment`, and `objective_function`.

Equilibrium reference points $B_0$, $B_{\mathrm{MSY}}$, $F_{\mathrm{MSY}}$, and $U_{\mathrm{MSY}}$ are solved by Newton--Raphson on the yield-per-recruit and spawner--recruit equilibrium system, using exact first and second derivatives of survivorship, spawning biomass per recruit, and equilibrium recruitment with respect to fleet fishing mortalities. `MSYEquilibrium` reports `bo`, `bmsy`, `fmsy`, `fall`, `msy`, `umsy`, `spr_msy`, `re`, and `be`. Probabilistic decision tables evaluate harvest risk under alternative TAC levels.

## Persistence

`write_report(io_or_path, model, x)` writes a structured diagnostic report, `write_parquet(filepath, model, x)` exports annual trajectories to Zstd-compressed Parquet, and `write_zarr(zarr_dir, model, x)` exports multidimensional state arrays ($N_{t,a}$, $F_{t,a}$) and trajectories to a Blosc/Zstd Zarr store. `resolve_output_path(path)` resolves relative outputs within the TethysPop lakehouse namespace and rejects directory traversal outside it.

Assumptions: catch is fully reported in the units specified by `catch_type`; survey selectivity is proportional to modelled vulnerability; age-composition sample sizes support a multinomial or multivariate-logistic approximation; natural mortality is exogenous unless the random walk is activated; recruitment anomalies are conditionally independent given the prior.

Strengths: phased estimation converges to a reproducible benchmark estimate; weight and maturity derive from declared growth functions; the objective decomposes into auditable components; gear-specific selectivity distinguishes directed and bycatch removals.

Weaknesses: a high parameter count relative to survey indices induces confounding between selectivity and recruitment deviations; equilibrium reference points assume stationary age structure; point estimates do not yield prediction intervals without bootstrap or Bayesian inference; terminal-year estimates for long-lived stocks depend strongly on recruitment assumptions.

# Size-structured stock synthesis

The `TethysPop.StockSynthesis` submodule extends the age-structured framework to length- and size-structured dynamics following the Stock Synthesis formulation [@Methot_Wetzel_2013; @Maunder_Punt_2013]. The population is partitioned into $n$ length bins with midpoints $l_i$, and the state vector $\mathbf{N}_t \in \mathbb{R}_{\ge 0}^n$ records abundance across size classes. Mean length at age follows von Bertalanffy growth [@von_Bertalanffy_1938],

$$
L(a) = L_\infty\left(1 - \exp\left(-k(a - t_0)\right)\right).
$$

The column-stochastic growth transition matrix $\mathbf{G} \in \mathbb{R}^{n \times n}$ gives the probability $G_{i,j}$ that an individual in size bin $j$ grows into bin $i$ over $\Delta t$. Inverting the growth curve gives the effective age $a_j = t_0 - k^{-1}\log(1 - l_j/L_\infty)$ and expected post-growth length $\mu_j = L(a_j + \Delta t)$; integrating a normal growth-increment distribution with $\sigma_j = \mathrm{CV}\cdot(L_\infty - l_j)$ gives

$$
G_{i,j} = \frac{\Phi\left((l_i^{\mathrm{high}} - \mu_j)/\sigma_j\right) - \Phi\left((l_i^{\mathrm{low}} - \mu_j)/\sigma_j\right)}
{\sum_{m=1}^n\left[\Phi\left((l_m^{\mathrm{high}} - \mu_j)/\sigma_j\right) - \Phi\left((l_m^{\mathrm{low}} - \mu_j)/\sigma_j\right)\right]},
$$

where $\Phi$ is the standard normal CDF. Size-structured abundance advances as

$$
\mathbf{N}_{t+1} = \mathbf{G}\left(\mathbf{N}_t \odot \exp(-\mathbf{M})\right) - \mathbf{C}_t.
$$

Three selectivity forms are implemented: logistic $v(l) = [1 + \exp(-\gamma(l - l_{50}))]^{-1}$, knife-edge $v(l) = \mathbb{I}(l \ge l_{\min})$, and double-normal dome-shaped vulnerability. Multiple observation series with distinct error models combine into a joint objective: `:normal`, `:lognormal`, `:multinomial`, `:dirichlet_multinomial`, and `:poisson`. Effective sample size is adjusted for within-haul correlation and process overdispersion via the HCAM relation

$$
N_{\mathrm{eff}} = \frac{N}{1 + \epsilon_{\mathrm{proc}}N}, \qquad N = \sum_i n_i.
$$

Sex-specific parameterization is supported across $n_{\mathrm{sexes}}$ classes for commercial and survey selectivity, maturity ogives, somatic weight-at-size, fecundity-at-size, and natural mortality. Equilibrium reference points from `size_msy_reference_points(model)` solve $\partial Y(F)/\partial F = 0$ over size-specific survivorship.

The submodule exposes `make_size_classes`, `GrowthParameters`, `size_transition_matrix`, `size_selectivity`, `SizeCompositionData`, `AgeCompositionData`, `bayesian_multi_series`, `SizeStructuredModel`, `fit_size_structured`, `bayesian_age_synthesis`, and `fit_age_synthesis`. `fit_size_structured` and `fit_age_synthesis` dispatch across `:map`, `:mcmc`, and `:vi` through `InferenceBridge`.

Assumptions: growth transitions follow the von Bertalanffy parameterization across uniform size bins; natural mortality defaults to a scalar $M$ unless a size- and sex-specific matrix is supplied; equilibrium reference points assume stationary growth, mortality, and selectivity schedules.

Strengths: integrates somatic growth transition matrices, sex-specific schedules, composition binning, and multi-series likelihoods within one Turing model compatible with MAP, NUTS, and ADVI.

Weaknesses: the column-stochastic growth matrix conserves numbers but not necessarily biomass across bin boundaries; composition likelihoods require adequate effective sample sizes; size-structured reference points assume stationary schedules.

# Stage-classified matrix models

The `TethysPop.StageMatrix` submodule implements a Lefkovitch stage-classified projection matrix [@Lefkovitch_1965] for populations organized by life stage (size, instar, maturity) rather than age; the age-classified Leslie matrix [@Leslie_1945] is the special case in which every stage is a single age class. The population vector $\mathbf{N}_t$ propagates by a matrix $\mathbf{A}$ whose first row is reproduction, diagonal is retention, and sub-diagonal is advancement:

$$
\mathbf{N}_{t+1} = \mathbf{A}\mathbf{N}_t, \qquad
A_{1,k} = f_k, \quad A_{k,k} = s_k r_k, \quad A_{k+1,k} = s_k g_k,
$$

where $s_k$ is within-stage survival, and $r_k$ and $g_k$ are the retention and advancement probabilities *given survival*. Because a survivor either advances or stays, $r_k + g_k \le 1$ (equality when every survivor is accounted for); the column sum of $\mathbf{A}$ is then $s_k$ plus any fertility in the first row. The same matrix is the single definition used by the deterministic projection, the demographic analysis, the Bayesian model, and every representation in `SimulationEngine`; nothing is re-derived elsewhere.

The demographic analysis is closed-form and requires no estimation. The dominant eigenvalue gives the asymptotic growth rate $\lambda$, the stable stage distribution and reproductive value follow from `LinearAlgebra.eigen`, and the net reproductive rate $R_0$, generation time $T$, and elasticities identify which elements have the largest proportional influence on $\lambda$ [@Caswell_2001]:

$$
R_0 = \mathbf{f}^{\mathsf{T}}(\mathbf{I} - \mathbf{T})^{-1}\mathbf{e}_1,
\qquad
T_g = \frac{\log R_0}{\log \lambda},
\qquad
e_{ij} = \frac{A_{ij}}{\lambda}\frac{v_i w_j}{\mathbf{v}^{\mathsf{T}}\mathbf{w}},
$$

where $\mathbf{f}$ is the fertility vector, $\mathbf{T}$ is the within-generation transfer matrix (the projection matrix with reproduction removed from its first row), and $T_g$ is the mean generation time. $\mathbf{T}$ and $T_g$ are distinct quantities and are no longer both written $T$.

The submodule exposes `StageMatrixConfig`, `StageMatrixResult`, `load_stage_matrix_config`, `build_projection_matrix`, `project_stage_matrix`, `net_reproductive_rate`, `generation_time`, `stable_stage_distribution`, `reproductive_value`, `stage_elasticities`, and `bayesian_stage_matrix_model`.

```julia
using TethysPop.StageMatrix

cfg = load_stage_matrix_config("data/stage_matrix/lefkovitch.toml")
A = build_projection_matrix(cfg)
res = project_stage_matrix(cfg)
lambda = res.growth_rate
```

![Stage-classified demography for a four-stage Lefkovitch matrix. (A) Stage abundances over 40 projection steps, annotated with the asymptotic growth rate $\lambda$. (B) Stable stage distribution from the dominant right eigenvector.](media/fig_stage_matrix.png){#fig_stage width=95%}

Assumptions: the matrix is constant over the horizon; stages are well defined and observable; there is no size- or age-based fishing selectivity, so removals act on the aggregate.

Strengths: the demographic analysis is closed-form; elasticities identify the matrix elements driving growth; very few parameters, so the approach works on data-poor species.

Weaknesses: deterministic, so demographic variance must come from the stochastic representations; no fishing selectivity; the projection depends entirely on the matrix being right for the whole horizon.

# Per-recruit analysis

The `TethysPop.PerRecruit` submodule computes yield-per-recruit (YPR) and spawning-biomass-per-recruit (SPR) equilibrium summations with root-finding for $F_{x\%}$ and $F_{\max}$ reference points, following Gulland [-@Gulland_1969] and the $F_{40}$ spawning-potential criterion used in prawn and spiny lobster management. Per-recruit numbers at age, total instantaneous mortality, and Baranov catch at age for a fishing multiplier $f$ are

$$
N_a = N_{a-1}\exp(-Z_{a-1}), \qquad
Z_a = M_a + fF_a v_a, \qquad
C_a = \frac{fF_a v_a}{Z_a}\left(1 - \exp(-Z_a)\right)N_a,
$$

initialized at $N_1 = 1$ so all quantities are normalized per single recruit. Yield per recruit is $\sum_a C_a w_a$; spawning biomass per recruit is $\sum_a m_a w_a N_a \exp(-Z_a s)$, where $s$ is the fraction of annual total mortality occurring before spawning.

The submodule exposes `PerRecruitConfig`, `PerRecruitResult`, `load_per_recruit_config`, `per_recruit_trajectory`, `yield_per_recruit`, `spawn_biomass_per_recruit`, `exploitation_rate`, `f_percent_spawning`, `f_msy_proxy`, `per_recruit_result`, and `bayesian_per_recruit_model`. The configuration is fully user-specified; nothing is defaulted in code.

```julia
using TethysPop.PerRecruit

cfg = load_per_recruit_config("data/per_recruit/schedule.toml")
res = per_recruit_result(cfg, 1.0)
println("F_40 = ", res.f_threshold_spawning, ", F_max = ", res.f_max_yield)
```

![Per-recruit analysis. (A) Yield per recruit as a function of the fishing multiplier, with $F_{\max}$ marked. (B) Spawning potential ratio with the 40% reference line and $F_{40}$.](media/fig_per_recruit.png){#fig_perrecruit width=95%}

Assumptions: life-history schedules (weight, maturity, selectivity, natural mortality at age) are supplied and fixed; the fishing multiplier scales a reference fishing mortality vector.

Strengths: closed-form Baranov sums with shared root-finding; the Bayesian model conditions on the same closed-form means rather than reimplementing the arithmetic, so deterministic and Bayesian views cannot diverge.

Weaknesses: per-recruit quantities ignore stock--recruitment feedback and density dependence; equilibrium assumptions apply to a single cohort over its lifetime.

# Delay-difference dynamics (Deriso--Schnute)

The `TethysPop.DelayDifferential` submodule reconstructs fishable biomass $B_t$ and total numbers $N_t$ using the Deriso--Schnute delay-difference model [@Deriso_1980; @Schnute_1985; @Quinn_Deriso_1999] with annual survival $s = \exp(-M)$ and the Ford--Brody growth parameterization

$$
N_{t+1} = s(N_t - C_t) + R_{t+1},
$$

$$
B_{t+1} = s\alpha(N_t - C_t) + s\rho(B_t - Y_t) + w_k R_{t+1},
$$

where $\rho$ is the Brody growth coefficient, $\alpha = w_k - \rho w_{k-1}$, and $w_k$ is mean body weight at entry into the fishable component. The formulation is the delay-difference reduction of age-structured dynamics [@Macdonald_1978; @Gurney_Nisbet_1998]. Catch in numbers is $C_t = Y_t/(B_t/N_t)$ under uniform selectivity across recruited ages. `DelayDifferenceConfig(s, alpha, rho, wk)` carries the parameters and `DelayDifferenceResult` reports `years`, `biomass`, `numbers`, `recruits`, `recruits_biomass`, and `catches_biomass`.

Recruitment can be supplied exogenously or coupled to a stock--recruit function. In the snow crab workflow, male recruitment $M_1$ just before fishable entry is extracted annually from the continuous delay differential system through `extract_annual_recruitment(dde_simulation; stage_index = 2, target_month = 9.0)`.

```julia
cfg = DelayDifferenceConfig(exp(-0.2), 0.36, 0.8, 1.0)
res = simulate_delay_difference(2000:2030, fill(45.0, 31),
                                recruits, cfg; b0 = 600.0)
```

![Delay-difference dynamics. (A) Fishable biomass and annual catch. (B) Exploitable numbers and incoming recruitment.](media/fig_delay_difference.png){#fig_delaydiff width=95%}

Assumptions: annual time steps, so within-year biomass variation is not resolved; the deterministic recursion specifies the conditional mean, with lognormal process deviations independent across years; survey catchability is constant over the fitted period; Ford--Brody growth coefficients are fixed inputs rather than estimated parameters.

Strengths: compact parameterization suitable for short series with a single abundance index; shared transition function between deterministic projection and Bayesian state-space inference.

Weaknesses: cannot represent age-specific selectivity or age-varying fishing mortality; exogenous recruitment prevents forecasting stock-driven recovery without coupling; $s$ and $q$ are weakly identified separately when the index lacks contrast.

# Delay differential equations (multi-stage)

The multi-stage continuous delay differential equation model resolves sex- and instar structure, developmental and maternal reproductive lags, and non-stationary viable habitat area [@Choi_2023_snowcrab]. Its stage and lag structure is informed by snow crab life-history studies [@Comeau_Conan_1992; @Comeau_et_al_1998; @Foyle_et_al_1989; @Kuhn_Choi_2011; @Sainte_Marie_1993; @Sainte_Marie_Hazel_1992; @Sainte_Marie_Lafrance_2002] and regional assessment work [@Choi_2011; @Choi_2020; @Choi_2022]. The population is partitioned into six compartments, ordered from the terminal class to the youngest: $u_1$ legal males (instar 13+), $u_2$ instar 12, $u_3$ instar 11, $u_4$ instar 10, $u_5$ instar 9, and $u_6$ mature reproductive females. They are coupled to time-varying viable habitat area, and each state variable is normalized by its baseline carrying capacity $K_i$ to form the dimensionless vector $\mathbf{u}$. Stage-specific mortality decomposes into first-order background decay and second-order density-dependent loss scaled inversely by normalized viable habitat surface area $H_{i,t} = V_{i,t}/\max_t(V_{i,t}) \in (0,1]$:

$$
w_{i,t} = \omega_i u_{i,t} + \psi_i \frac{u_{i,t}^2}{H_{i,t}}.
$$

The coupled six-stage system is

$$
\begin{aligned}
\frac{\mathrm{d}u_1}{\mathrm{d}t} &= v_1 \frac{K_2}{K_1} u_2(t-1) - w_{1,t} - \frac{L_t}{K_1} \\
\frac{\mathrm{d}u_2}{\mathrm{d}t} &= v_2 \frac{K_3}{K_2} u_3(t-1) - v_1 u_2(t) - w_{2,t} \\
\frac{\mathrm{d}u_3}{\mathrm{d}t} &= v_3 \frac{K_4}{K_3} u_4(t-1) - v_2 u_3(t) - w_{3,t} \\
\frac{\mathrm{d}u_4}{\mathrm{d}t} &= v_4 \frac{K_5}{K_4} u_5(t-1) - v_3 u_4(t) - w_{4,t} \\
\frac{\mathrm{d}u_5}{\mathrm{d}t} &= \frac{K_6}{K_5}\sum_{\ell} b_{5,\ell}\, u_6(t-\ell) - v_4 u_5(t) - w_{5,t} \\
\frac{\mathrm{d}u_6}{\mathrm{d}t} &= \sum_{\ell} b_{6,\ell}\, u_6(t-\ell) - w_{6,t},
\end{aligned}
$$

where $u_i(t-1)$ is the one-year lagged state driving moult influx while losses act on the current state, $K_i$ is each stage's carrying capacity (the $K_{i+1}/K_i$ ratios follow from $u_i = N_i/K_i$), $v_i$ are moult transition rates, $b_{i,\ell}$ are maternal recruitment weights over the configured maturation lags $\ell$ (7--9 years), and commercial landings $L_t$ act as an external deterministic sink on the legal male compartment. The submodule exposes `DdeModelConfig`, `load_dde_config`, `dde_derivatives`, `simulate_dde_system`, and `bayesian_delay_differential_model`. Continuous cubic Hermite interpolation reconstructs lagged state histories between grid steps to prevent phase drift.

## Fishery footprint

Because exogenous habitat forcing renders the system non-autonomous, static equilibrium reference points ($B_{\mathrm{MSY}}$, $F_{\mathrm{MSY}}$) are undefined. Exploitation impact is quantified instead by the relative fishery footprint, the normalized difference between the counterfactual unfished trajectory and the realized fished trajectory:

$$
\mathrm{Footprint}_t = \frac{B_t^{\mathrm{unfished}} - B_t^{\mathrm{fished}}}{B_t^{\mathrm{unfished}}} \in [0,1].
$$

The footprint measures the fraction of potential standing fishable biomass removed by cumulative fishing activity, and remains well defined in non-stationary populations where static equilibrium reference points do not exist.

Assumptions: stages are closed classes joined by single moult transitions without backward moulting; development lags are constants, not temperature-dependent; maturation and sex allocation are represented by recruitment weights; impulsive removal subtracts stock within one time step; initial conditions are set at carrying capacity in each stage.

Strengths: resolves intra-annual dynamics and pulse fisheries that annual-step models cannot represent; incorporates explicit developmental lags of 7--9 years between spawning biomass and recruitment; stage structure supports sex-specific and maturity-specific harvest controls; the continuous formulation yields stable posterior trajectories.

Weaknesses: requires more structural constants than fishery data typically identify; discretization and impulsive-removal handling govern numerical error, and the explicit scheme is conditionally stable in $\Delta t$; initialization at $K$ induces transient behaviour during early years; inter-specific predation and spatial migration remain unparameterized.

# Empirical estimators

## Catch curves and Chapman--Robson survival

The `TethysPop.Empirical` submodule provides non-parametric and linear regression estimators. The Chapman--Robson minimum-variance unbiased estimator of annual survival $S$ and total mortality $Z = -\log(S)$ uses the catch curve recoded so the first fully recruited age is class 0 [@Chapman_Robson_1960]. With $n = \sum C_i$ and coded mean age $\bar{T} = n^{-1}\sum i C_i$:

$$
S = \frac{\bar{T}}{1 + \bar{T} - 1/n},
\qquad
\widehat{\mathrm{Var}}(S) = S\left(S - \frac{\bar{T}-1/n}{1 + \bar{T} - 2/n}\right),
\qquad
Z = -\log(S).
$$

The linear catch curve regresses $\log(C_a) = \alpha - Za + \epsilon_a$ on recoded age, with optional weighting $w_a = C_a$ [@Maceina_Bettoli_1998]. `ChapmanRobsonResult` reports `s`, `z`, `var_s`, `se_s`, `se_z`, `mean_t`, and `n`; `CatchCurveResult` reports `z`, `intercept`, `se_z`, `r2`, `ages_fitted`, and `log_catches`.

![Catch curve for a synthetic age composition. Points are observed log catches on the descending limb; the line is the fitted log-linear regression. The title reports the Chapman--Robson and regression mortality estimates.](media/fig_catch_curve.png){#fig_catchcurve width=72%}

## Depletion estimators

The Leslie and Davis [-@Leslie_Davis_1939] linear depletion estimator regresses $\mathrm{CPUE}_t = C_t/f_t$ on midpoint cumulative catch $K_t = \sum_{i<t}C_i + \tfrac{1}{2}C_t$:

$$
\mathrm{CPUE}_t = qN_0 - qK_t,
$$

giving $q = -\beta$ and $N_0 = \alpha/q$ with delta-method variances. The DeLury [-@DeLury_1947] logarithmic depletion model regresses $\log(\mathrm{CPUE}_t)$ on cumulative effort $E_t = \sum_{i<t}f_i + \tfrac{1}{2}f_t$:

$$
\log(\mathrm{CPUE}_t) = \log(qN_0) - qE_t.
$$

The submodule exposes `chapman_robson`, `catch_curve_linear`, `leslie_depletion`, `delury_depletion`, and their Bayesian counterparts `bayesian_catch_curve`, `bayesian_leslie_depletion`, and `bayesian_delury_depletion`.

![Leslie depletion regression for a simulated closed population. Points are observed CPUE; the line is the fitted linear relation, whose intercept and slope identify $qN_0$ and $-q$.](media/fig_depletion.png){#fig_depletion width=72%}

## Age--length keys

The age--length key converts lengths to age compositions. `compute_alk_matrix` builds the conditional matrix $P(a \mid l) = A_{l,a}/\sum_{a'}A_{l,a'}$ from aged subsamples, and `apply_age_length_key` expands aggregate length frequencies into age composition by normalizing rows, $C_a = \sum_l L_l\,P(a \mid l)$ [@Kimura_1977]. `AlkResult` carries the expanded numbers and age proportions.

Assumptions: the descending limb of the catch curve is a single cohort exposed to constant mortality; the peak marks full recruitment; catch is proportional to abundance; the surveyed stock is closed aside from modelled removal; catchability is constant; the aged subsample is representative of the length composition.

Strengths: closed-form standard errors; almost no data requirement; fast; provides usable $N_0$ and $q$ with honest uncertainty; cheap conversion from length to age data.

Weaknesses: sensitive to a wrong recruitment age and to non-constant asymptotic $Z$; cannot separate fishing from natural mortality; pooling across years mixes cohorts, biasing $S$ low; does not handle density dependence, migration, or catch-rate hyperstability; atypical age structure inside a length bin is invisible.

# Harvest control rules and management strategy evaluation

The `TethysPop.Management` submodule implements precautionary piecewise-linear harvest control rules (hockey-stick HCRs), interannual quota change constraints with limit-biomass overrides, and closed-loop management strategy evaluation [@Punt_et_al_2016]. The hockey-stick decision rule is parameterized by limit ($B_{\mathrm{lim}}$) and precautionary ($B_{\mathrm{pa}}$) biomass reference points:

$$
F(B) =
\begin{cases}
F_{\mathrm{low}}, & B \le B_{\mathrm{lim}}, \\[4pt]
F_{\mathrm{low}} + \dfrac{B - B_{\mathrm{lim}}}{B_{\mathrm{pa}} - B_{\mathrm{lim}}}(F_{\mathrm{target}} - F_{\mathrm{low}}),
& B_{\mathrm{lim}} < B < B_{\mathrm{pa}}, \\[8pt]
F_{\mathrm{target}}, & B \ge B_{\mathrm{pa}}.
\end{cases}
$$

The interannual TAC change constraint bounds annual quota change by a dampener:

$$
\mathrm{TAC}_t = \max\left(\mathrm{TAC}_{t-1}(1-\delta_{\mathrm{dec}}),\;
\min\left(\mathrm{TAC}_{t-1}(1+\delta_{\mathrm{inc}}),\;
\mathrm{TAC}_{\mathrm{target}}\right)\right).
$$

When perceived biomass falls below $B_{\mathrm{lim}}$, the downward constraint is suspended so the quota can drop immediately to the HCR target.

The submodule exposes `HockeyStickHCR`, `eval_hcr`, `apply_tac_stabilizer`, `MseResult`, `simulate_mse`, and `bayesian_mse_feedback`. `simulate_mse` runs the closed-loop cycle of stochastic biological production, observation error, HCR decision-making, and TAC constraints, returning `years`, `true_biomass`, `observed_biomass`, `catches`, and `harvest_rate`.

![Harvest management. (A) Hockey-stick HCR mapping spawning biomass to fishing mortality, with $B_{\mathrm{lim}}$ and $B_{\mathrm{pa}}$ marked. (B) Closed-loop MSE trajectory showing true and observed biomass, realized catch, and the limit reference point.](media/fig_hcr_mse.png){#fig_hcrmse width=95%}

Assumptions: the HCR operative reference point proxies stock status; biomass and catch are in the same units.

Strengths: transparent, auditable, and directly implementable; the change stabilizer prevents quota whiplash.

Weaknesses: purely reactive, with no stock--recruit or environmental signal; the stabilizer slows the response to genuine stock decline unless the emergency override is active.

# Unified inference and forward simulation

## Inference bridge

The `TethysPop.InferenceBridge` submodule provides a single Turing model specification across three estimation engines: maximum a posteriori (L-BFGS through Optim), Hamiltonian Monte Carlo (NUTS), and variational inference (ADVI). The engine is selected by a single keyword:

```julia
estimate(model, x0; method = :map)   # or :mcmc, :vi
```

No likelihood is re-implemented per engine. The optimization and state-space components follow standard practice in ecological model fitting [@Bolker_2008]. Every Bayesian model class in the package---`bayesian_logistic_discrete`, `bayesian_continuous_logistic_model`, `bayesian_cohort_analysis`, `bayesian_adapt_vpa`, `bayesian_delay_difference_model`, `bayesian_delay_differential_model`, `bayesian_stage_matrix_model`, `bayesian_per_recruit_model`, `bayesian_catch_curve`, `bayesian_leslie_depletion`, `bayesian_delury_depletion`, `bayesian_mse_feedback`, `bayesian_multi_series`, and `bayesian_age_synthesis`---is expressed as a Turing model and estimated through the same bridge.

## Simulation engine

The `TethysPop.SimulationEngine` submodule provides forward and backward projection from an arbitrary time slice, driven by the estimated parameters of any model, as a closed-form mean-field recursion plus two interchangeable stochastic representations. In the agent-based representation each group (age class, life stage, cohort, or gear) is an agent whose per-step transition is the producing model's own forward recursion. In the reaction-network representation each group is a species, and recruitment, advancement, retention, natural mortality, and fishing removals are reactions simulated with a time-binned Gillespie stochastic simulation algorithm compiled by Catalyst.jl and executed by JumpProcesses.jl [@Gillespie_1992; @Rackauckas_Nie_2017]. Parameters may come from a point estimate or from posterior draws, so the same engine runs a best-estimate projection and a full uncertainty propagation with no change at the call site. Posterior ensembles are saved and replayed so uncertainty enters the transition at every step rather than being resolved once at the start.

The agent and closed-form representations do not coincide beyond leading order, and the residual gap does not shrink with more agents: with compounding Poisson recruitment the mean of the compounded process is not the process at its mean (Jensen's inequality). The closed form is the correct mean-field projection; the agent representation is the one that carries realized demographic variance.

## Retrospective analysis

`retrospective_analysis` performs Mohn's rho retrospective peels [@Mohn_1999], with `mohn_rho` and `RetrospectiveResult`:

$$
\rho = \frac{1}{P}\sum_{p=1}^{P}
\frac{\hat{X}_{T-p,p} - \hat{X}_{T-p,0}}{\hat{X}_{T-p,0}}.
$$

The `visualization.jl` module provides terminal and notebook visualization through UnicodePlots: `plot_trajectory`, `plot_state_variables`, `plot_retrospective`, `plot_fishery_predictions`, and `plot_fishery_footprint`.

# Data model and persistence

TethysPop represents model state with the Tethys multidimensional containers and persists results through the shared lakehouse namespace [@Choi2026Tethys]. A `TethysDataset` couples a numerical array to named `Dimension` axes with units and a `CoordinateSystem`; a `TethysArray` is the single-variable wrapper. This is the same data model used by TethysPlots for mapping, so a result written by TethysPop can be read and rendered without a metadata translation step.

Datasets follow a modular directory layout under `data/`:

```
data/
├── silverhake/           # Age-structured catch, survey, and age-composition files
├── cusk/                 # Four-fleet time-varying catchability gadoid dataset
├── continuous_biomass/   # Sub-annual continuous logistic configuration
├── per_recruit/          # Life-history schedule configuration for YPR/SPR
├── stage_matrix/         # Lefkovitch stage-transition configuration
└── snowcrab/             # Multi-area biomass and size-structured survey data
    ├── biodyn_biomass.csv
    ├── biodyn_biomass.parquet
    ├── biodyn_number_size_struct.csv
    ├── biodyn_number_size_struct.parquet
    ├── dde.toml
    └── snowcrab.zarr/
```

Generated assessment reports, trajectory tables, state stores, and posterior ensembles resolve relative paths under the TethysPop lakehouse namespace unless an explicit absolute path is provided. CSV, TOML, Apache Parquet, and chunked Zarr are the supported persistence formats.

# Synthesis

The model classes form a resolution hierarchy rather than competing alternatives. Aggregate surplus production is the lowest-resolution representation, appropriate when only an index and catch are available; its equilibrium reference points are closed-form but assume a stationary, well-mixed pool. Cohort analysis and VPA reconstruct historical structure backward from catch-at-age without a forward model. Statistical catch-at-age and stock synthesis propagate structure forward through the Baranov equation and are the highest-resolution age- and size-structured representations. Stage matrix models provide closed-form demographic summaries for stage-classified populations. Per-recruit analysis summarizes a single cohort's lifetime contribution. Delay-difference and delay differential models resolve developmental lags that annual-step and aggregate models cannot represent, and the delay differential model introduces the non-stationary fishery footprint as an exploitation metric that remains well defined when equilibrium reference points do not exist.

The shared substrate---typed TOML configuration that raises on missing keys, a common root solver, a single inference bridge exposing MAP/NUTS/ADVI from one model specification, and a simulation engine coupling deterministic, agent-based, and Gillespie representations---keeps these classes internally consistent. The choice among them should follow the data available and the management question posed, not a preference for a particular formulation.

# References

::: {#refs}
:::

# Nomenclature

| Concept | Canonical symbol | Operational definition |
|---|---|---|
| Initial year, youngest age, plus-group age | `syr`, `sage`, `nage` | Assessment boundary indices |
| Number of years, number of age classes | `ny`, `na` | Matrix dimensions, $n_y = \text{nyr} - \text{syr} + 1$ |
| Instantaneous natural mortality | `M`, `M_tot` | Background non-fishing mortality [$\mathrm{time}^{-1}$] |
| Instantaneous fishing mortality | `F`, `ft` | $Z_{t,a} = M_{t,a} + \sum_k F_{k,t,a}$ [$\mathrm{time}^{-1}$] |
| Numbers at age or stage | `N` | Population numerical abundance |
| Weight at age | `wa`, `avg_wt`, `wt_obs` | Allometric, projection mean, and empirical mass |
| Fecundity, maturity, spawning fraction | `avg_fec`, `maturity`, `spawn_fraction` | Reproductive schedule and pre-spawning mortality |
| Spawning stock biomass | `sbt`, `biomass_ssb` | Maturity- and weight-integrated reproductive biomass |
| Survival, retention, advancement | `survival`, `retention`, `advance` | Stage-transition probabilities |
| Variance proportion and precision | `rho`, `varphi` | SCAA partition, $\sigma = \rho/\vartheta$, $\tau = (1-\rho)/\vartheta$ |
| Steepness and unfished recruitment | `steepness_h`, `ro` | Stock--recruitment parameters |
| Leading SCAA parameter vector | `theta` | $(\log R_0, h, \log M, \log \bar{R}, \log R_{\mathrm{init}}, \rho, \vartheta)$ |
| Harvest rate schedule | `harvest_rate` | Realized removal fraction |
| Posterior parameter archive | `ParameterEnsemble` | Joint posterior draws persisted in Zarr |

# Appendix: Core assessment data structures

The statistical catch-at-age module is organized around four container types. They are documented here because their fields define the contract between a dataset directory and the estimation code.

## `StockData`

Historical observations, biological schedules, and fleet dimensions:

- `syr`, `nyr`: first and terminal calendar years;
- `sage`, `nage`: youngest recruited age and terminal plus-group age;
- `ngear`: number of commercial fleets and survey gears;
- `allocation`: relative catch allocation fractions across fleets, $\sum_k a_k = 1$;
- `catch_type`: observation unit per gear ($1$ = biomass, $2$ = numbers, $3$ = roe or spawn-on-kelp harvest rate);
- `obs_ct`: observed catch matrix of dimension `ngear × ny`;
- `surveys`: vector of `SurveySeries`;
- `agecomps`: vector of `AgeCompSeries`;
- `a`, `b`: allometric length--weight coefficients, $w_a = a\,l_a^b$;
- `linf`, `vonbk`, `to`: von Bertalanffy parameters $L_\infty$, $k$, $t_0$;
- `ah`, `gh`: logistic maturity inflection and scale;
- `wt_input`: optional empirical weight-at-age matrix overriding allometric expectations.

## `SurveySeries`

- `year`: observation years;
- `index`: observed relative abundance;
- `gear`: gear index mapping to a selectivity schedule;
- `weight`: relative precision weights for likelihood scaling;
- `timing`: fraction of annual mortality elapsed before sampling, $0 \le \tau \le 1$;
- `survey_type`: vulnerable numbers ($1$), vulnerable biomass ($2$), or spawning stock biomass ($3$).

## `AgeCompSeries`

- `year`: sampling years;
- `gear`: associated gear index;
- `sage`, `nage`: minimum and maximum age bounds;
- `obs`: observed age-composition matrix, years by age classes.

## `StockControl`

Parameter bounds, priors, selectivity forms, and solver settings:

- `theta_control`: a $7 \times 7$ matrix with columns `[initial, lower, upper, phase, prior_type, p1, p2]` for $(\log R_0, h, \log M, \log \bar{R}, \log R_{\mathrm{init}}, \rho, \vartheta)$, where $\sigma = \rho/\vartheta$ and $\tau = (1-\rho)/\vartheta$;
- `isel_type`: selectivity form per gear, with codes $0$ (uniform), $1$ (logistic in age with numerical floor), $2$ (non-parametric age coefficients), $3$ (time-invariant clamped cubic spline over normalized age), $4$ (time-varying clamped cubic spline), $5$ (bicubic spline over age and year), $6$ (fixed exact logistic in age), $7$ (logistic over standardized log weight-at-age), $8$ (logistic in age plus standardized weight deviations), $11$ (logistic in somatic length), and $12$ (clamped cubic spline over normalized length);
- `ahat`, `ghat`: initial logistic selectivity inflection and scale per gear;
- `age_nodes`, `yr_nodes`: spline node dimensions per gear;
- `sel_phz`: estimation phase per selectivity block;
- `sel_2nd_diff_wt`, `sel_dome_wt`: curvature and dome-shape penalty weights;
- `q_prior`, `q_mu`, `q_sd`: survey catchability prior specification ($0$ = uninformative conditional MLE, $1$ = normal prior on $\log q$, $2$ = random walk in $\log q_t$);
- `misc`, `estimation`, `penalties`, `decision`: structured configuration blocks loaded from `config.toml`.

## `StockModel`

The unified assessment container. It is constructed from a dataset directory (`StockModel("data/silverhake")`) or from parsed components (`StockModel(data, control, projection; retro_yrs = 0)`), and precomputes the parameter layout (`ParameterLayout`), the initial parameter vector `x0`, allometric and empirical weight-at-age matrices, fecundity schedules, and standardized weight deviations.

# R port

A parallel R implementation lives in `R/`. It follows the conventions of the ecosystem's other R ports: `=` assignment, roxygen-style documentation, section banners, and explicit diagnostic errors rather than clamping or silent coercion. Deterministic methods use base R and `Matrix`; Bayesian state-space models are expressed in NIMBLE. The port is loaded with `source("R/TethysPop.R")` and its smoke test is `R/test_port.R`.

The R inference bridge exposes `fit_map` (L-BFGS-B), `sample_posterior` (NIMBLE MCMC), and `fit_vi`, which raises an error naming the available engines because NIMBLE has no ADVI equivalent. The reaction-network projection is implemented directly as a time-binned Gillespie algorithm rather than through Catalyst.jl, and parameter ensembles are persisted with `saveRDS`. The coverage table and the list of model classes not yet ported are maintained in `R/README.md`.

# Reproducibility

The manuscript and figures are generated from source by a Makefile in the project directory:

- `make figures` runs `julia --project=. media/generate_figures.jl` and rewrites every demonstration figure;
- `make pdf` runs pandoc on `TethysPop.md` with `--citeproc`, `--bibliography=references.bib`, and `--pdf-engine=pdflatex`;
- `make html`, `make docx`, and `make epub` produce alternative formats through pandoc;
- `make clean` removes LaTeX intermediates;
- `make view` opens the generated PDF;
- `make r-check` runs the R port smoke test.

The figure script loads TethysPop from its own project and obtains Plots.jl by appending the sibling TethysPlots environment to `LOAD_PATH`; the `TETHYSPLOTS_PROJECT` environment variable overrides that path. This keeps plotting in the ecosystem's visualization layer without adding a plotting dependency to TethysPop itself. The PDF target requires pandoc and a LaTeX installation; the figure target requires Julia and the two project environments.

Reproducibility here means that the numerical content of every figure is determined by a short checked-in script and that the manuscript consumes the outputs by relative path. It does not imply bitwise determinism across Julia versions, since the plotting backend and font stack can alter raster output even when the underlying data are identical.
