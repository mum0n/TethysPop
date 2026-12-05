# TethysPop.jl API Specification and Method Reference

`TethysPop.jl` is a modular fisheries stock assessment and demographic dynamics toolkit developed in Julia. This document specifies the software architecture, core data structures, mathematical definitions, dimensional conventions, input data schemas, API contracts, and methodological assumptions across all submodules.

---

## Package Architecture and Submodules

The package exposes ten specialized functional namespaces and three shared infrastructure modules:

```
TethysPop
├── Config                      # Typed configuration accessors; missing keys raise errors
│                               # rather than falling back to compiled-in defaults
├── Solvers                     # Shared scalar and vector root-finding backed by Roots.jl
├── InferenceBridge             # Unified MAP (Optim L-BFGS), MCMC (NUTS), and VI (ADVI)
│                               # inference over a single Turing.jl model definition
├── StatisticalCatchAtAge       # Age-structured synthesis, forward dynamics, phased AD
│                               # estimation, and multi-fleet equilibrium reference points
├── BiomassDynamics             # Discrete logistic / Schaefer surplus production and
│                               # seasonal survey timing calibrations
├── ContinuousBiomassDynamics   # Continuous-time logistic biomass dynamics with
│                               # semi-implicit Euler integration
├── CohortAnalysis              # Pope's cohort analysis, exact Gulland/Baranov VPA,
│                               # and ADAPT conditional maximum likelihood calibration
├── DelayDifferential           # Continuous size- and stage-structured DDE models with
│                               # reproductive lags; Deriso-Schnute delay-difference
├── Empirical                   # Catch curves, Chapman-Robson mortality, Leslie/DeLury
│                               # depletion regressions, and Age-Length Keys
├── Management                  # Harvest Control Rules (HCR), limit/target reference
│                               # points, TAC stabilization, and closed-loop MSE
├── StageMatrix                 # Leslie and Lefkovitch stage-classified matrix models
├── PerRecruit                  # Yield- and spawning-biomass-per-recruit analysis
├── StockSynthesis              # Size- and age-structured assessment with multi-series
│                               # observation likelihoods and growth transition matrices
└── SimulationEngine            # Forward and backward projection from any time slice with
                                # posterior ensembles, agent-based, and reaction networks
```

Two cross-cutting facilities coordinate estimation and projection across submodules:

- `InferenceBridge`: An estimation problem is specified once as a `Turing.jl` `@model`, and three inference engines operate directly on that object: `fit_map` (maximum a posteriori via `Optim.jl` L-BFGS with `ForwardDiff.jl` automatic differentiation gradients), `sample_posterior` (No-U-Turn Sampler via `AbstractMCMC.jl`), and `fit_vi` (automatic differentiation variational inference via `AdvancedVI.jl`). The `estimate(model, x0; method = :map | :mcmc | :vi)` entry point dispatches across these engines without duplicating likelihood or state-transition code.
- `SimulationEngine`: The projection layer maps estimated parameters from any model in the package—either as point estimates or as archived joint posterior draws—into a canonical `BiologicalParameters` structure and projects state variables forward or backward in time under deterministic mean-field, discrete-agent, or continuous-time stochastic reaction network representations.

Top-level exports re-export primary symbols from each submodule.

---

## StatisticalCatchAtAge Submodule

### Core Types and Structures

#### `StockData`
Encapsulates historical observations, biological growth and maturity schedules, and fleet dimensions:
- `syr::Int`, `nyr::Int`: Initial and terminal calendar years of the assessment horizon.
- `sage::Int`, `nage::Int`: Youngest recruited age class and terminal plus-group age class.
- `ngear::Int`: Total number of commercial fishing fleets and survey gears.
- `allocation::Vector{Float64}`: Relative catch allocation fractions across fleets ($\sum_{k} a_k = 1$).
- `catch_type::Vector{Int}`: Observation unit per gear ($1$ = biomass, $2$ = numbers, $3$ = roe/spawn-on-kelp harvest rate).
- `obs_ct::Matrix{Float64}`: Observed catch matrix of dimension `ngear × ny`, where $n_y = \text{nyr} - \text{syr} + 1$.
- `surveys::Vector{SurveySeries}`: Collection of relative abundance index series.
- `agecomps::Vector{AgeCompSeries}`: Collection of age-composition observation series.
- `a::Float64`, `b::Float64`: Allometric length-weight power-law coefficients ($w_a = a \, l_a^b$).
- `linf::Float64`, `vonbk::Float64`, `to::Float64`: von Bertalanffy somatic growth parameters ($L_\infty, k, t_0$).
- `ah::Float64`, `gh::Float64`: Logistic maturity-at-age inflection age and scale parameter.
- `wt_input::Matrix{Float64}`: Optional empirical weight-at-age matrix overriding allometric expectations.

#### `SurveySeries`
Represents a relative abundance index series:
- `year::Vector{Int}`: Observation calendar years.
- `index::Vector{Float64}`: Observed relative abundance index values.
- `gear::Vector{Int}`: Associated gear index mapping to selectivity schedules.
- `weight::Vector{Float64}`: Relative precision weights for likelihood scaling.
- `timing::Vector{Float64}`: Fraction of annual total mortality elapsed prior to survey sampling ($0 \le \tau \le 1$).
- `survey_type::Int`: Vulnerable stock unit observed ($1$ = vulnerable numbers, $2$ = vulnerable biomass, $3$ = spawning stock biomass).

#### `AgeCompSeries`
Represents age-composition count or proportion samples:
- `year::Vector{Int}`: Sampling calendar years.
- `gear::Vector{Int}`: Associated gear index.
- `sage::Int`, `nage::Int`: Minimum and maximum age bounds for the composition series.
- `obs::Matrix{Float64}`: Observed age-composition matrix (rows correspond to years, columns to age classes).

#### `StockControl`
Encapsulates parameter bounds, prior specifications, selectivity formulations, and solver settings:
- `theta_control::Matrix{Float64}`: A $7 \times 7$ control matrix with columns `[initial, lower, upper, phase, prior_type, p1, p2]` for the leading biological and variance-partitioning parameters:
  - $\log R_0$: Log unfished equilibrium recruitment
  - $h$: Stock-recruitment steepness
  - $\log M$: Log instantaneous natural mortality rate
  - $\log \bar{R}$: Log historical mean recruitment
  - $\log R_{\mathrm{init}}$: Log initial age-structure recruitment scalar
  - $\rho$: Observation-to-total variance proportion ($\sigma = \rho / \vartheta$, $\tau = (1 - \rho) / \vartheta$)
  - $\vartheta$: Total inverse-standard-deviation precision parameter
- `isel_type::Vector{Int}`: Selectivity functional form per gear:
  - `0`: Uniform unit selectivity across ages (no estimated parameters)
  - `1`: Logistic selectivity in age with numerical floor offset ($10^{-10}$)
  - `2`: Non-parametric age-specific log-selectivity coefficients with constant plus-group
  - `3`: Time-invariant clamped cubic spline over normalized age nodes on $[0, 1]$
  - `4`: Time-varying clamped cubic spline estimated independently per year
  - `5`: Two-dimensional bicubic spline over age $\times$ year knot grids
  - `6`: Fixed exact logistic selectivity in age without offset
  - `7`: Logistic selectivity over standardized log weight-at-age
  - `8`: Logistic selectivity in age augmented with standardized empirical weight-at-age deviations
  - `11`: Logistic selectivity in somatic length
  - `12`: Clamped cubic spline over normalized somatic length
- `ahat::Vector{Float64}`, `ghat::Vector{Float64}`: Initial logistic selectivity inflection and scale per gear.
- `age_nodes::Vector{Int}`, `yr_nodes::Vector{Int}`: Spline node dimensions per gear.
- `sel_phz::Vector{Int}`: Estimation phase per gear selectivity block.
- `sel_2nd_diff_wt::Vector{Float64}`, `sel_dome_wt::Vector{Float64}`: Curvature (second-difference) and dome-shape penalty weights.
- `q_prior::Vector{Int}`, `q_mu::Vector{Float64}`, `q_sd::Vector{Float64}`: Survey catchability prior specifications ($0$ = uninformative conditional MLE, $1$ = normal prior on $\log q$, $2$ = random walk in $\log q_t$).
- `misc::MiscControls`, `estimation::EstimationControls`, `penalties::PenaltyControls`, `decision::DecisionControls`: Structured configuration blocks loaded from `config.toml`.

#### `StockModel`
Primary unified assessment container:
- Constructed from a dataset directory (`StockModel("data/silverhake")`) or parsed components (`StockModel(data, control, projection; retro_yrs = 0)`).
- Precomputes parameter layout (`ParameterLayout`), initial parameter vector `x0`, allometric and empirical weight-at-age matrices, fecundity schedules, and standardized weight deviations.

### Forward Dynamics Equations

#### Stock-Recruitment Models
Expected recruitment $R_t$ from spawning stock biomass $S_{t - a_0}$ follows either the Beverton-Holt (`rec_type = 1`) or Ricker (`rec_type = 2`) functional form with lognormal process deviations $\delta_t$:

```math
R_t = \frac{s_0 \, S_{t-a_0}}{1 + \beta \, S_{t-a_0}} \exp\left(\delta_t - \frac{1}{2}\tau^2\right) \quad \text{(Beverton-Holt)}
```

```math
R_t = s_0 \, S_{t-a_0} \exp\left(-\beta \, S_{t-a_0}\right) \exp\left(\delta_t - \frac{1}{2}\tau^2\right) \quad \text{(Ricker)}
```

where $s_0 = \kappa / \phi_B$ is the maximum juvenile survival slope at the origin, $\phi_B$ is unfished spawning biomass per recruit, $B_0 = R_0 \phi_B$ is unfished equilibrium spawning biomass, and $\kappa$ is the Goodyear compensation ratio parameterized via steepness $h$ as $\kappa = 4h / (1 - h)$ for Beverton-Holt or $\kappa = (5h)^{5/4}$ for Ricker (Myers et al. 1999; Martell et al. 2008). The density-dependent parameter is $\beta = (\kappa - 1) / B_0$ for Beverton-Holt and $\beta = \log(\kappa) / B_0$ for Ricker.

#### Cohort Survival and Baranov Catch Equation
Numbers-at-age $N_{t,a}$ advance annually across ages $a \in \{a_{\min}, \dots, A\}$ according to:

```math
N_{t+1, a+1} = N_{t,a} \exp(-Z_{t,a}), \quad N_{t+1, A} = N_{t, A-1} \exp(-Z_{t, A-1}) + N_{t, A} \exp(-Z_{t, A})
```

where total instantaneous mortality is $Z_{t,a} = M_{t,a} + \sum_{k} F_{k,t,a}$ and gear-specific fishing mortality is $F_{k,t,a} = f_{k,t} \, v_{k,t,a}$. Catch in numbers $C_{k,t,a}$ extracted by gear $k$ in year $t$ from age class $a$ satisfies the continuous Baranov (1918) catch equation:

```math
C_{k,t,a} = \frac{F_{k,t,a}}{Z_{t,a}} \left( 1 - \exp(-Z_{t,a}) \right) N_{t,a}
```

#### Multi-Gear Baranov Solver
`solve_baranov_f(ct, m, V, na, wa; tol = 1e-10, max_iter = 100, f_lower = 1e-15, f_upper = 5.0) -> Vector{Float64}`
Inverts the coupled multi-gear Baranov catch system for fleet fishing mortality multipliers $f_k$ given observed catch weights $C_k$, instantaneous natural mortality $M$, gear selectivity matrix $V$, start-of-year abundance $N_a$, and weight-at-age $w_a$. The analytic Jacobian $\partial \hat{C}_i / \partial f_j$ is passed directly to `Solvers.solve_newton_vector`.

### Objective Function and Likelihoods

`objective_function(model, x, ctx) -> (f_total, details::ObjectiveComponents)`
Evaluates the total negative log-posterior density across active estimation phases:
- **Catches**: Normal negative log-likelihood on log-catch residuals $\eta_{k,t} = \log(C_{k,t}^{\mathrm{obs}}) - \log(\hat{C}_{k,t})$.
- **Surveys**: Lognormal likelihood with conditional maximum likelihood catchability $\hat{q}_i = \exp(\bar{z}_i)$ where $z_{i,t} = \log(I_{i,t}) - \log(V_{i,t})$ (Walters and Ludwig 1994), or first-difference penalties under random-walk catchability (`q_prior = 2`).
- **Age Compositions**: Concentrated multivariate logistic negative log-likelihood (`dmvlogistic`, Schnute and Richards 1995) or pooled multinomial likelihood (`dmultinom_pooled`) with Richards et al. (1997) tail-bin pooling and HCAM effective sample size scaling $N_{\mathrm{eff}} = N / (1 + \epsilon_{\mathrm{proc}} N)$.
- **Stock-Recruitment Deviations**: Normal penalty on bias-corrected log recruitment residuals $\delta_t$ with standard deviation $\tau$.
- **Selectivity Regularization**: Second-difference log-selectivity curvature penalties, descending-limb doming penalties, and zero-mean row/column sum constraints.
- **Priors and Penalties**: Normal, lognormal, Location-Scale Beta, and Gamma priors on leading parameters $\theta$, normal priors on $\log q_i$, and quadratic regularization on mean log fishing mortality and natural-mortality spline nodes.

### Biological Reference Points

`calc_reference_points(model, mort, log_sel, theta) -> MSYEquilibrium`
Solves the steady-state yield gradient $\partial Y_e / \partial \mathbf{f} = \mathbf{0}$ via Newton-Raphson iteration using exact first and second derivatives of survivorship, spawning biomass per recruit, and equilibrium recruitment with respect to fleet fishing mortalities:
- `bo`: Unfished equilibrium spawning stock biomass ($B_0$)
- `bmsy`: Equilibrium spawning stock biomass at maximum sustainable yield ($B_{\mathrm{MSY}}$)
- `fmsy`: Unconstrained fleet-specific instantaneous fishing mortality vector at MSY ($F_{\mathrm{MSY}}$)
- `fall`: Fleet fishing mortality vector at MSY constrained by fixed catch allocation fractions $a_k$
- `msy`: Fleet-specific equilibrium yield vector at MSY
- `umsy`: Aggregate exploitation rate at MSY ($U_{\mathrm{MSY}} = \sum_k \mathrm{MSY}_k / B_{\mathrm{MSY}}$)
- `spr_msy`: Spawning potential ratio at MSY ($\phi_F / \phi_E$)
- `re`: Equilibrium recruitment at MSY ($R_e$)
- `be`: Equilibrium spawning biomass at MSY

### Optimization and Bayesian Inference

- `fit(model; max_phase, iterations, g_abstol, verbose) -> FitResult`: Executes sequential multi-phase box-constrained L-BFGS optimization (`Optim.Fminbox(Optim.LBFGS())`) with `ForwardDiff.jl` exact gradients over active parameter subsets.
- `bayesian_statistical_catch_at_age(model; ...)`: Full Bayesian state-space forward model in `Turing.jl` sampling leading biological parameters $\theta$, selectivity matrices, annual fishing mortalities, recruitment deviations, and natural mortality random-walk nodes.

### Persistence and Storage

- `write_report(io_or_path, model, x)`: Writes a structured text diagnostic report.
- `write_parquet(filepath, model, x)`: Exports annual trajectory time series to a Zstd-compressed Apache Parquet table.
- `write_zarr(zarr_dir, model, x)`: Exports multidimensional state arrays ($N_{t,a}$, $F_{t,a}$) and annual trajectories to a Blosc/Zstd-compressed Zarr store.
- `resolve_output_path(path)`: Resolves relative output paths within the `TethysPop` lakehouse namespace and rejects directory traversal outside the namespace root.

---

## BiomassDynamics Submodule

Discrete-time surplus production models treating the exploitable population as an aggregate biomass state variable.

### Discrete Logistic Equations

`simulate_logistic_discrete(years, removals; r, k, b0, q, survey_transition) -> LogisticDiscreteResult`
Integrates the discrete Schaefer (1954) surplus production recurrence relation:

```math
B_{t+1} = \max\left(0, \; B_t + r B_t \left(1 - \frac{B_t}{K}\right) - C_t\right)
```

where $B_t$ is pre-fishery exploitable biomass [mass], $r$ is the intrinsic rate of population increase [$\mathrm{time}^{-1}$], $K$ is environmental carrying capacity [mass], and $C_t$ is annual harvest removal [mass]. On the non-dimensional depletion scale $m_t = B_t / K \in [0, 1]$, `logistic_step_frac` evaluates:

```math
m_{t+1} = \max\left(0, \; m_t + r m_t (1 - m_t) - \frac{C_t}{K}\right)
```

The observation model adjusts predicted survey indices $\hat{I}_t$ for seasonal survey timing relative to fishery removals (pre-fishery spring sampling $q B_t$, transition-year mean removal deduction, or post-fishery autumn sampling $q (B_t - C_t)$).

`logistic_msy_reference_points(r, k) -> NamedTuple`
Evaluates stationary Schaefer equilibrium reference points:

```math
B_{\mathrm{MSY}} = \frac{K}{2}, \quad \mathrm{MSY} = \frac{r K}{4}, \quad F_{\mathrm{MSY}} = \frac{r}{2}, \quad U_{\mathrm{MSY}} = 1 - \exp(-F_{\mathrm{MSY}})
```

### Bayesian State-Space Biomass Dynamics

`bayesian_logistic_discrete(removals, survey_obs; survey_transition = 0, ...)`
Formulates the discrete Schaefer model as a Bayesian state-space process in `Turing.jl`. It places truncated normal priors on $r$, $K$, catchability $q$, initial depletion $m_1$, process error standard deviation $\sigma_p$, and observation error standard deviation $\sigma_o$, propagating latent depletion $m_{t+1} \sim \mathrm{TruncatedNormal}(m_t + r m_t (1 - m_t) - C_t / K, \, \sigma_p, \, m_{\mathrm{low}}, \, m_{\mathrm{up}})$ and evaluating lognormal survey likelihoods $I_t \sim \mathrm{LogNormal}(\log(\hat{I}_t), \sigma_o)$.

---

## ContinuousBiomassDynamics Submodule

Continuous-time logistic biomass dynamics with semi-implicit Euler integration and sub-annual removal scheduling.

### Continuous Surplus Production Differential Equation
Aggregate stock biomass $B(t)$ [mass] evolves continuously according to:

```math
\frac{dB}{dt} = r B(t) \left(1 - \frac{B(t)}{K}\right) - Y(t)
```

where $r$ is intrinsic growth rate [$\mathrm{time}^{-1}$], $K$ is carrying capacity [mass], and $Y(t)$ is the instantaneous removal rate [$\mathrm{mass} \cdot \mathrm{time}^{-1}$] (or $Y(t) = F(t) B(t)$ for instantaneous fishing mortality $F(t)$ [$\mathrm{time}^{-1}$]).

### Semi-Implicit Euler Discretization
For a finite integration step $\Delta t$, the interval catch mass extracted over $[t, t + \Delta t]$ is $C_t = \int_t^{t+\Delta t} Y(s)\,ds = \bar{Y}_t \Delta t$ [mass]. To prevent numerical overshooting above $K$ and spurious negative biomass under large $r \Delta t$, `integrate_continuous_biomass` applies the semi-implicit Euler update:

```math
B_{t+1} = \max\left(0, \; \frac{B_t + \Delta t \, r B_t - C_t}{1 + \Delta t \, r B_t / K}\right)
```

which represents the exact analytical recurrence for the logistic differential equation over step $\Delta t$ when the removal rate is constant across the interval.

### Continuous Reference Points and Bayesian State-Space Formulation
- `continuous_msy_reference_points(cfg; r, k)`: Evaluates stationary equilibrium reference points ($B_{\mathrm{MSY}} = K/2$, $\mathrm{MSY} = rK/4$, $U_{\mathrm{MSY}} = 0.5$) where $dB/dt = 0$.
- `bayesian_continuous_logistic_model(removals, survey_obs, cfg; ...)`: Formulates continuous-time logistic dynamics in `Turing.jl` with biomass-proportional process noise $B_{t+1} \sim \mathrm{Normal}(\mu_{t+1}, \, \sigma_p B_t)$ around the semi-implicit Euler expectation $\mu_{t+1}$ and lognormal survey observation likelihoods.

---

## CohortAnalysis Submodule

Backward cohort reconstruction and Virtual Population Analysis (VPA) from catch-at-age matrices.

### Pope's Cohort Analysis

`popes_cohort_analysis(catches, M; terminal_f, plus_group_f, plus_group_age, gamma, preceding_ages_count, weight_at_age, maturity) -> VpaResult`
Reconstructs historical numbers-at-age $N_{a,t}$ and instantaneous fishing mortalities $F_{a,t}$ backward in time under Pope's (1972) mid-year impulse approximation:

```math
N_{a,t} = N_{a+1, t+1} \exp(M_{a,t}) + C_{a,t} \exp\left(\frac{M_{a,t}}{2}\right), \quad F_{a,t} = \log\left(\frac{N_{a,t}}{N_{a+1, t+1}}\right) - M_{a,t}
```

When the adult-ratio scalar `gamma` ($\gamma$) is specified, historical plus-group fishing mortality $F_{A,t}$ is coupled to the mean fishing mortality of the $k$ preceding recruited age classes:

```math
F_{A, t} = \gamma \, \frac{1}{k} \sum_{j=1}^{k} F_{A-j, \, t}
```

### Exact Baranov VPA

`standard_vpa(catches, M; terminal_f, tol, plus_group_age, gamma, preceding_ages_count, weight_at_age, maturity) -> VpaResult`
Inverts the continuous Baranov catch equation for each cohort cell $(a, t)$ using Pope's approximation as the initial iterate for `Solvers.solve_scalar_root`:

```math
\frac{C_{a,t}}{N_{a+1,t+1}} = \frac{F_{a,t}}{F_{a,t} + M_{a,t}} \frac{1 - \exp(-(F_{a,t} + M_{a,t}))}{\exp(-(F_{a,t} + M_{a,t}))}
```

### ADAPT Conditional Maximum Likelihood and Bayesian VPA

- `adapt_vpa(catches, survey_index, M; survey_ages, init_terminal_f, method) -> AdaptResult`: Calibrates terminal-year fishing mortalities $\mathbf{F}_T$ by minimizing the sum of squared log survey residuals $\sum_{a,t} (\log I_{a,t} - \log(\hat{q}_a N_{a,t}))^2$ via BFGS optimization, where age-specific catchabilities $\log \hat{q}_a = n_a^{-1} \sum_t (\log I_{a,t} - \log N_{a,t})$ are concentrated analytically (Gavaris 1988).
- `bayesian_cohort_analysis` and `bayesian_adapt_vpa`: Probabilistic VPA formulations in `Turing.jl` sampling terminal fishing mortalities $F_{a,T}$ and survey catchabilities $q_a$ under Pope's recursion (`exact = false`) or differentiable fixed-step Newton-Baranov inversion (`exact = true`).

---

## DelayDifferential Submodule

Continuous stage- and sex-structured delay differential equation (DDE) systems (Choi 2023) and Deriso-Schnute delay-difference dynamics (Deriso 1980; Schnute 1985).

### Multi-Stage Delay Differential Equations

`load_dde_config(path) -> DdeModelConfig`
Loads stage-specific carrying capacities $K_s$, baseline natural mortalities $d_s$, second-order density-dependent mortality coefficients $d_{2,s}$, moult transition rates $v_s$, maternal maturation lags $\tau$, and sex-specific recruitment weights $b_5, b_6$ from a TOML configuration file. The six life-history stages for snow crab (*Chionoecetes opilio*) are ordered from terminal to youngest male instars followed by mature females:
- Stage 1 (`M0`): Commercial legal males ($\ge 95\;\mathrm{mm}$ carapace width)
- Stage 2 (`M1`): Pre-recruit males (instar 12)
- Stage 3 (`M2`): Adolescent males (instar 11)
- Stage 4 (`M3`): Immature males (instar 10)
- Stage 5 (`M4`): Entry-instar males (instar 9, receiving lagged maternal recruitment)
- Stage 6 (`f_mat`): Mature reproductive females

`dde_derivatives(u, u_lag_1, u_lag_mat, p, habitat_scalar) -> Vector{Float64}`
Evaluates the coupled non-dimensionalized delay differential system ($u_s = U_s / K_s$):

```math
\begin{aligned}
\frac{du_1}{dt} &= v_1 u_2(t-1) \frac{K_2}{K_1} - d_{r,1} \\
\frac{du_2}{dt} &= v_2 u_3(t-1) \frac{K_3}{K_2} - v_1 u_2(t-1) - d_{r,2} \\
\frac{du_3}{dt} &= v_3 u_4(t-1) \frac{K_4}{K_3} - v_2 u_3(t-1) - d_{r,3} \\
\frac{du_4}{dt} &= v_4 u_5(t-1) \frac{K_5}{K_4} - v_3 u_4(t-1) - d_{r,4} \\
\frac{du_5}{dt} &= \mathbf{b}_5^{\mathsf{T}} \mathbf{u}_6(t-\boldsymbol{\tau}) \frac{K_6}{K_5} - v_4 u_5(t-1) - d_{r,5} \\
\frac{du_6}{dt} &= \mathbf{b}_6^{\mathsf{T}} \mathbf{u}_6(t-\boldsymbol{\tau}) - d_{r,6}
\end{aligned}
```

where stage-specific mortality decomposes into first-order background decay and second-order habitat-crowding loss $d_{r,s} = d_s u_s + d_{2,s} u_s^2 / H_s(t)$, with $H_s(t)$ denoting normalized viable habitat surface area.

`simulate_dde_system(cfg, tspan; dt, removals_times, removals_amount) -> NamedTuple`
Integrates the continuous DDE system across developmental lags $\tau$ with impulsive fishery removals subtracted from stage 1 (`M0`). Continuous cubic Hermite polynomial interpolation (`_hermite_interpolate`) reconstructs lagged state histories $(u(t - \tau), \dot{u}(t - \tau))$ between grid steps to prevent phase drift.

### Deriso-Schnute Delay-Difference Dynamics

- `DelayDifferenceConfig(s, alpha, rho, wk)`: Encapsulates annual natural survival $s = \exp(-M)$, Ford-Brody somatic weight growth parameters ($\rho$, $\alpha = w_k - \rho w_{k-1}$), and recruitment entry weight $w_k$.
- `extract_annual_recruitment(dde_simulation; stage_index = 2, target_month = 9.0)`: Samples annual recruitment counts from a continuous DDE trajectory at a designated seasonal survey month.
- `simulate_delay_difference(years, catches_biomass, recruits, cfg; b0, n0) -> DelayDifferenceResult`: Propagates exploitable numbers $N_t$ and biomass $B_t$ driven by external recruitment $R_{t+1}$:

```math
N_{t+1} = s (N_t - C_t) + R_{t+1}, \quad B_{t+1} = s \alpha (N_t - C_t) + s \rho (B_t - Y_t) + w_k R_{t+1}
```

- `bayesian_delay_differential_model` and `bayesian_delay_difference_model`: State-space `Turing.jl` formulations for parameter inference against survey indices.

---

## Empirical Submodule

Direct non-parametric and linear regression estimators for total mortality, initial abundance, and age-length expansion.

### Catch Curves and Chapman-Robson Survival

`chapman_robson(ages, catches; recruitment_age = nothing) -> ChapmanRobsonResult`
Computes the Chapman and Robson (1960) minimum-variance unbiased estimator (MVUE) of annual survival $S$ and instantaneous total mortality $Z = -\log(S)$ from recoded descending-limb ages $i = a - a_0 \ge 0$:

```math
S = \frac{\bar{T}}{1 + \bar{T} - 1/n}, \quad \widehat{\mathrm{Var}}(S) = S \left( S - \frac{\bar{T} - 1}{n + \bar{T} - 1} \right), \quad \mathrm{SE}(Z) \approx \frac{\mathrm{SE}(S)}{S}
```

where $n = \sum_{i} C_i$ is total sample size on the descending limb and $\bar{T} = n^{-1} \sum_{i} i C_i$ is the mean recoded age above full recruitment age $a_0$.

`catch_curve_linear(ages, catches; recruitment_age = nothing, max_age = nothing, weighted = false) -> CatchCurveResult`
Fits the linear regression $\log(C_a) = \alpha - Z a + \epsilon_a$ across fully recruited ages. When `weighted = true`, observations are weighted by sample abundance $w_a = C_a$ (Maceina and Bettoli 1998) to attenuate the leverage of sparse older age classes. `bayesian_catch_curve` provides the corresponding `Turing.jl` regression model.

### Depletion Estimators

- `leslie_depletion(catch_seq, effort_seq; midpoint_adjustment = true) -> LeslieResult`: Fits the Leslie and Davis (1939) linear depletion regression of catch per unit effort $\mathrm{CPUE}_t = C_t / f_t$ against cumulative prior catch $K_t = \sum_{i < t} C_i + \frac{1}{2} C_t$:

```math
\mathrm{CPUE}_t = q N_0 - q K_t
```

yielding initial abundance $N_0 = \hat{\alpha} / \hat{q}$, catchability $q = -\hat{\beta}$, and delta-method standard error $\mathrm{SE}(N_0)$.
- `delury_depletion(catch_seq, effort_seq; midpoint_adjustment = true) -> DeLuryResult`: Fits the DeLury (1947) log-linear depletion regression against cumulative prior effort $E_t = \sum_{i < t} f_i + \frac{1}{2} f_t$:

```math
\log(\mathrm{CPUE}_t) = \log(q N_0) - q E_t
```

- `bayesian_leslie_depletion` and `bayesian_delury_depletion`: Corresponding `Turing.jl` models with truncated normal priors enforcing $N_0 > \sum C_t$.

### Age-Length Keys

- `compute_alk_matrix(aged_counts) -> Matrix{Float64}`: Normalizes a two-way table of aged subsample counts $A_{l,a}$ (length bin $l \times$ age class $a$) into the row-stochastic conditional probability matrix $P(a \mid l) = A_{l,a} / \sum_{a'} A_{l,a'}$.
- `apply_age_length_key(alk_matrix, length_freq) -> AlkResult`: Expands an aggregate length-frequency vector $L_l$ into estimated numbers-at-age $C_a = \sum_{l} L_l P(a \mid l)$ and age proportions $P(a) = C_a / \sum_{a'} C_{a'}$ (Fridriksson 1934; Kimura 1977).

---

## Management Submodule

### Harvest Control Rules and Quota Stabilization

`HockeyStickHCR(blim, bpa, flow, ftarget)` and `eval_hcr(hcr, ssb) -> Float64`
Defines and evaluates a precautionary piecewise-linear harvest control rule parameterized by limit biomass $B_{\mathrm{lim}}$, precautionary trigger biomass $B_{\mathrm{pa}}$, minimum fishing mortality $F_{\mathrm{low}}$, and target fishing mortality $F_{\mathrm{target}}$:

```math
F(B) = \begin{cases}
F_{\mathrm{low}}, & B \le B_{\mathrm{lim}} \\
F_{\mathrm{low}} + (F_{\mathrm{target}} - F_{\mathrm{low}}) \dfrac{B - B_{\mathrm{lim}}}{B_{\mathrm{pa}} - B_{\mathrm{lim}}}, & B_{\mathrm{lim}} < B < B_{\mathrm{pa}} \\
F_{\mathrm{target}}, & B \ge B_{\mathrm{pa}}
\end{cases}
```

`apply_tac_stabilizer(tac_target, tac_prev; max_decrease = 0.15, max_increase = 0.15, biomass = nothing, blim = nothing) -> Float64`
Bounds interannual quota adjustments within $[\mathrm{TAC}_{t-1}(1 - \delta_{\mathrm{dec}}), \, \mathrm{TAC}_{t-1}(1 + \delta_{\mathrm{inc}})]$, while suspending the downward floor whenever perceived biomass falls below the limit reference point ($B_t < B_{\mathrm{lim}}$):

```math
\mathrm{TAC}_t = \begin{cases}
\min\left(\mathrm{TAC}_{t-1}(1 + \delta_{\mathrm{inc}}), \; \mathrm{TAC}_{\mathrm{target}}\right), & B_t < B_{\mathrm{lim}} \\[6pt]
\max\left(\mathrm{TAC}_{t-1}(1 - \delta_{\mathrm{dec}}), \; \min\left(\mathrm{TAC}_{t-1}(1 + \delta_{\mathrm{inc}}), \; \mathrm{TAC}_{\mathrm{target}}\right)\right), & B_t \ge B_{\mathrm{lim}}
\end{cases}
```

### Management Strategy Evaluation (MSE)

- `simulate_mse(years, hcr; rng, r, k, b0, obs_cv, proc_cv, tac_constraint, emergency_override) -> MseResult`: Executes closed-loop feedback simulation coupling a stochastic Schaefer operating model, lognormal assessment observation errors, HCR evaluation, and TAC stabilization.
- `bayesian_mse_feedback(observed_biomass, catches, hcr; ...)`: State-space `Turing.jl` model jointly estimating operating model productivity $(r, K)$, process noise $\sigma_p$, observation noise $\sigma_o$, and HCR implementation error $\sigma_i$.

---

## StageMatrix, PerRecruit, and StockSynthesis Submodules

### StageMatrix (`StageMatrix.jl`)
Implements stage-classified Lefkovitch (1965) and age-classified Leslie (1945) matrix projection models $\mathbf{N}_{t+1} = \mathbf{A} \mathbf{N}_t$ following Caswell (2001):
- `build_projection_matrix(cfg)`: Constructs $\mathbf{A}$ with per-capita fertility $f_k$ in the first row, within-stage retention $s_k r_k$ on the main diagonal, and stage advancement $s_k g_k$ on the sub-diagonal ($r_k + g_k \le 1$).
- `project_stage_matrix(cfg; A)`: Iterates $\mathbf{N}_{t+1} = \mathbf{A} \mathbf{N}_t$ and extracts the dominant eigenvalue $\lambda$.
- `net_reproductive_rate(A)`: Decomposes $\mathbf{A} = \mathbf{F} + \mathbf{T}$ into reproduction $\mathbf{F}$ and transient stage transfer $\mathbf{T}$, computing $R_0 = \mathbf{f}^{\mathsf{T}} (\mathbf{I} - \mathbf{T})^{-1} \mathbf{e}_1$.
- `generation_time(A)`: Evaluates $T = \log(R_0) / \log(\lambda)$.
- `stable_stage_distribution(A)` and `reproductive_value(A)`: Right and left dominant eigenvectors $\mathbf{w}$ and $\mathbf{v}$ of $\mathbf{A}$, normalized so $\sum_i w_i = 1$, $\mathbf{v}^{\mathsf{T}}\mathbf{w} = 1$, and $v_1 = 1$.
- `stage_elasticities(A)`: Proportional sensitivity matrix $e_{ij} = (A_{ij} / \lambda) (v_i w_j / \mathbf{v}^{\mathsf{T}}\mathbf{w})$ satisfying $\sum_{i,j} e_{ij} = 1$.
- `bayesian_stage_matrix_model`: State-space `Turing.jl` formulation estimating stage survival, retention, advancement, and fertility against vulnerable or spawning survey indices.

### PerRecruit (`PerRecruit.jl`)
Implements equilibrium yield-per-recruit (YPR) and spawning-biomass-per-recruit (SPR) analysis (Gulland 1969):
- `per_recruit_trajectory(cfg, f_mult; natural_mortality)`: Evaluates cohort survivorship $N_a$, total mortality $Z_a = M_a + f F_a v_a$, and Baranov catch per recruit $C_a$ initialized from $N_1 = 1$.
- `yield_per_recruit(cfg, f_mult)` and `spawn_biomass_per_recruit(cfg, f_mult)`: Computes $\mathrm{YPR}(f) = \sum_a C_a w_a$ and $\mathrm{SPR}(f) = \sum_a m_a w_a N_a \exp(-s_{\mathrm{spawn}} Z_a)$.
- `f_percent_spawning(cfg, percent = 40.0)` and `f_msy_proxy(cfg)`: Solves for $F_{x\%}$ satisfying $\mathrm{SPR}(f) / \mathrm{SPR}(0) = x / 100$ and $F_{\max}$ satisfying $\partial \mathrm{YPR} / \partial f = 0$ via `Solvers.solve_scalar_root`.
- `bayesian_per_recruit_model`: State-space `Turing.jl` formulation conditioning observed annual yields on the deterministic per-recruit expectation.

### StockSynthesis (`StockSynthesis.jl`)
Implements size- and age-structured stock assessment with multi-series observation likelihoods (Methot and Wetzel 2013):
- `SizeClass`, `GrowthParameters`, `SizeStructuredModel`: Defines discrete length bins, von Bertalanffy growth increments, sex-specific weight, maturity, fecundity, natural mortality, and gear/survey selectivity schedules (`:logistic`, `:knife_edge`, `:double_normal`).
- `size_transition_matrix(growth, size_classes, dt)`: Constructs the column-stochastic size transition matrix $\mathbf{G}$ where $G_{i,j}$ integrates the normal growth-increment density from bin $j$ midpoint into bin $i$ bounds $[l_i^{\mathrm{low}}, l_i^{\mathrm{high}}]$.
- `SizeCompositionData` and `AgeCompositionData`: Bins raw individual length measurements or pre-binned counts, applies per-bin weighting factors, and computes HCAM effective sample sizes.
- `MultiSeriesLikelihood` and `bayesian_multi_series`: Combines heterogeneous observation series (`:normal`, `:lognormal`, `:multinomial`, `:dirichlet_multinomial`, `:poisson`) into a unified negative log-likelihood or `Turing.jl` model.
- `fit_size_structured` and `fit_age_synthesis`: Dispatches across `:map`, `:mcmc`, and `:vi` inference engines via `InferenceBridge`.

---

## Retrospective Analysis and Visualizations

### Retrospective Diagnostics (`retrospective.jl`)
- `mohn_rho(terminal_peeled, terminal_base) -> Float64`: Evaluates Mohn's (1999) retrospective bias statistic across $P$ sequential terminal-year truncations (peels):

```math
\rho = \frac{1}{P} \sum_{p=1}^P \frac{\hat{X}_{T-p, \, p} - \hat{X}_{T-p, \, 0}}{\hat{X}_{T-p, \, 0}}
```

- `retrospective_analysis`: Automates sequential data peeling and Mohn's $\rho$ calculation for discrete surplus production and ADAPT VPA models.

### Terminal and Notebook Visualizations (`visualization.jl`)
Built on `UnicodePlots.jl`:
- `plot_trajectory` and `plot_trajectory!`: Single and multi-series line plots.
- `plot_state_variables(model_result)`: Dispatches multi-series diagnostic plots for `LogisticDiscreteResult`, `VpaResult`, `AdaptResult`, `DelayDifferenceResult`, and `MseResult`.
- `plot_retrospective(retro_res; target = :biomass)`: Plots retrospective peel trajectories and reports Mohn's $\rho$.
- `plot_fishery_predictions(times, sims; ...)`: Plots ensemble mean trajectories, individual posterior realizations, and survey observations.
- `plot_fishery_footprint(times, b_fished, b_unfished)`: Evaluates and plots the relative fishery depletion footprint:

```math
\mathrm{Footprint}_t = \frac{B_t^{\mathrm{unfished}} - B_t^{\mathrm{fished}}}{B_t^{\mathrm{unfished}}}
```

---

## Input Data Schema

Datasets follow a modular directory layout under `data/`:

```
data/
├── silverhake/           # Age-structured catch, survey, and age-composition files (CSV/TOML)
├── cusk/                 # Four-fleet time-varying catchability gadoid dataset (CSV/TOML)
├── continuous_biomass/   # Sub-annual continuous logistic configuration (TOML)
├── per_recruit/          # Life-history schedule configuration for YPR/SPR (TOML)
├── stage_matrix/         # Lefkovitch stage-transition configuration (TOML)
└── snowcrab/             # Multi-area biomass and size-structured survey data
    ├── biodyn_biomass.csv
    ├── biodyn_biomass.parquet
    ├── biodyn_number_size_struct.csv
    ├── biodyn_number_size_struct.parquet
    ├── dde.toml
    └── snowcrab.zarr/
```

Generated assessment reports, trajectory tables, state stores, and posterior ensembles resolve relative paths under the `TethysPop` lakehouse namespace unless an explicit absolute path is provided.

---

## Methodological Assumptions and Operational Scope

Each model class carries structural assumptions that govern its domain of validity, identifiability limits, and dynamical behavior.

### Statistical Catch-at-Age (`StatisticalCatchAtAge`)

- **Domain of applicability**: Stocks with multi-decade catch-at-age and survey age-composition records where management requires age-specific selectivity estimation and equilibrium MSY reference points.
- **Formulation**: Forward cohort projection conditioned on leading parameters $\theta$, gear selectivities, annual fishing mortalities, and recruitment deviations, estimated via phased box-constrained L-BFGS (`ForwardDiff.jl` gradients) or Hamiltonian Monte Carlo (`Turing.jl`).
- **Boundary assumptions**: Commercial catches are fully reported in the declared unit; survey vulnerability is proportional to modeled age-specific selectivity; age-composition sample sizes support multinomial or multivariate-logistic approximations; natural mortality is exogenous unless the spline random walk is activated; projection weight-at-age `avg_wt` and fecundity `avg_fec` are stationary over the projection window.
- **Analytical properties**: Derives equilibrium reference points ($B_0, B_{\mathrm{MSY}}, F_{\mathrm{MSY}}$) self-consistently from the life-history and terminal selectivity schedules; decomposes the objective function into auditable likelihood and penalty components.
- **Identifiability and structural limits**: High parameter dimensionality relative to scalar survey indices induces confounding between dome-shaped selectivity, natural mortality $M$, and recruitment deviations; equilibrium reference points assume stationary vital rates and can mischaracterize yield potential during non-stationary regime shifts.

### Discrete and Continuous Surplus Production (`BiomassDynamics`, `ContinuousBiomassDynamics`)

- **Domain of applicability**: Data-limited assessments or macroscopic cross-checks where only aggregate catch mass and a relative biomass index are available.
- **Formulation**: Phenomenological logistic mass balance in discrete time ($B_{t+1} = \max(0, B_t + r B_t (1 - B_t / K) - C_t)$) or continuous time ($dB/dt = r B (1 - B / K) - Y(t)$ integrated via semi-implicit Euler discretization).
- **Boundary assumptions**: Exploitable biomass constitutes a homogeneous, well-mixed pool without age or stage lags; survey indices are proportional to exploitable biomass ($I_t = q B_t$) with stationary catchability $q$ and known seasonal timing; environmental carrying capacity $K$ and intrinsic growth rate $r$ are time-invariant.
- **Dimensional specification**: In `ContinuousBiomassDynamics`, `catches` represents interval removal mass $C_t = \int_t^{t+\Delta t} Y(s)\,ds$ [mass] over step duration $\Delta t$ [time], corresponding to an average removal rate $\bar{Y}_t = C_t / \Delta t$ [$\mathrm{mass}\cdot\mathrm{time}^{-1}$] and instantaneous fishing mortality $F_t = C_t / (B_t \Delta t)$ [$\mathrm{time}^{-1}$].
- **Analytical properties**: Low parameter dimension ($r, K, q, \sigma_p, \sigma_o$); closed-form stationary reference points; semi-implicit Euler discretization eliminates discrete-map overshooting when $r \Delta t$ is large.
- **Identifiability and structural limits**: Neglects cohort delays and somatic growth; without informative contrast in exploitation history, $K$ and $q$ are weakly identifiable; predicts immediate positive surplus production at low biomass even when pre-recruit cohorts are absent.

### Cohort Analysis and Virtual Population Analysis (`CohortAnalysis`)

- **Domain of applicability**: Historical catch-at-age series where retrospective cohort reconstruction is needed without assuming an explicit stock-recruitment functional form.
- **Formulation**: Backward recursion along cohort diagonals via Pope's (1972) mid-year impulse approximation or exact Baranov root-finding, calibrated to survey indices via ADAPT conditional maximum likelihood or Bayesian state-space sampling.
- **Boundary assumptions**: Catch-at-age in numbers is observed without error; natural mortality $M$ is known; terminal-year fishing mortalities $F_{a,T}$ and plus-group mortality rules ($F_{A,t} = F_{A,T}$ or adult-ratio scaling $F_{A,t} = \gamma \bar{F}_{A-k:A-1,t}$) close the backward boundary.
- **Analytical properties**: Reconstructs cohort abundance directly from catch numbers and $M$ without recruitment process assumptions; analytical concentration of $\log q_a$ eliminates one nuisance parameter per tuned age class; divergence between Pope's approximation and exact Baranov VPA diagnoses high-$Z$ or mid-year catch-timing violations.
- **Identifiability and structural limits**: Conditioning on exact catches maps observation error in landings directly into reconstructed abundance; errors in assumed $M$ propagate into $F_{a,t}$; backward convergence implies that recent cohorts (near the terminal year $T$) retain the largest uncertainty from terminal $F_{a,T}$ specification.

### Multi-Stage Delay Differential and Delay-Difference Models (`DelayDifferential`)

- **Domain of applicability**: Crustacean and invertebrate stocks (such as snow crab) characterized by discrete moult stanzas, multi-year reproductive lags, sexual dimorphism, time-varying viable habitat, and pulsed seasonal fisheries.
- **Formulation**: Six-stage continuous delay differential system coupling 1-year moult transition lags, 7–9 year maternal recruitment delays, linear background mortality, quadratic habitat-crowding mortality $d_{2,s} u_s^2 / H_s(t)$, and impulsive removals, paired with cubic Hermite history interpolation and Deriso-Schnute delay-difference reductions.
- **Boundary assumptions**: Stages represent closed size-morphometric categories connected by forward moult rates; developmental lags $\tau$ are fixed durations; fishery landings act as known deterministic impulses on stage 1 (`M0`).
- **Analytical properties**: Resolves intra-annual sawtooth depletion and recovery cycles reducing temporal aliasing between survey and fishing seasons; replaces static equilibrium $F_{\mathrm{MSY}}$ assumptions in non-stationary habitats with the relative fishery footprint $(B_t^{\mathrm{unfished}} - B_t^{\mathrm{fished}}) / B_t^{\mathrm{unfished}}$.
- **Identifiability and structural limits**: High structural dimensionality requires informative priors on stage transition and mortality rates; knife-edge size-stage boundaries absorb growth variability into apparent transition rates; open-boundary migration and inter-specific predation are not explicitly parameterized.

### Empirical Estimators (`Empirical`)

- **Domain of applicability**: Rapid diagnostic checks, prior elicitation, and data-limited assessments.
- **Formulation**: Chapman-Robson MVUE survival, weighted and unweighted log-linear catch curves, Leslie and DeLury cumulative depletion regressions, and Age-Length Key conditional probability matrices.
- **Boundary assumptions**: Catch curves assume stationary recruitment, constant mortality $Z$, and full vulnerability across ages $a \ge a_0$; depletion regressions assume a closed population with constant catchability $q$ and negligible natural mortality or recruitment during the removal window; age-length keys assume the aged subsample is drawn from the same age-at-length distribution as the expanded length frequency.
- **Analytical properties**: Closed-form point estimates and delta-method variance expressions with minimal computational overhead.
- **Identifiability and structural limits**: Catch curves confound cohort strength trends with mortality $Z$; depletion slopes fail under catch-rate hyperstability or spatial re-aggregation; age-length keys do not propagate ageing error.

### Stage-Classified Matrix Models (`StageMatrix`)

- **Domain of applicability**: Populations classified by ontogenetic stage, instar, or size bin where asymptotic growth rate $\lambda$, generation time, and life-history elasticities are required.
- **Formulation**: Discrete linear time-invariant projection $\mathbf{N}_{t+1} = \mathbf{A} \mathbf{N}_t$ with spectral decomposition via `LinearAlgebra.eigen` and fundamental matrix residency $(\mathbf{I} - \mathbf{T})^{-1}$.
- **Boundary assumptions**: Conditional on survival, individuals either remain in stage $k$ or advance to stage $k+1$ ($r_k + g_k \le 1$); vital rates are density-independent and time-invariant over the eigenanalysis horizon.
- **Analytical properties**: Exact spectral invariants ($\lambda$, $R_0$, $T$, stable stage vector $\mathbf{w}$, reproductive value $\mathbf{v}$, and elasticities $e_{ij}$) identify which demographic transition governs asymptotic population growth.
- **Identifiability and structural limits**: Linear projection omits density-dependent regulation and fleet-specific size selectivity.

### Per-Recruit Analysis (`PerRecruit`)

- **Domain of applicability**: Setting fishing mortality reference proxies ($F_{40\%}$, $F_{\max}$) when stock-recruitment relationships are unidentifiable but somatic growth, maturity, natural mortality, and gear selectivity schedules are characterized.
- **Formulation**: Cohort life-table summation normalized to a unit initial recruit ($N_1 = 1$).
- **Boundary assumptions**: Somatic growth, maturity, natural mortality, and selectivity are density-independent and stationary; recruitment is invariant across the evaluated fishing mortality range.
- **Analytical properties**: Isolates growth overfishing ($F > F_{\max}$) and spawning potential depletion ($\mathrm{SPR}(F) / \mathrm{SPR}(0)$) from recruitment noise.
- **Identifiability and structural limits**: Provides no estimate of absolute stock abundance or recruitment overfishing thresholds when spawning biomass falls low enough to impair recruitment.

### SimulationEngine: Deterministic, Agent-Based, and Reaction Projections (`SimulationEngine`)

- **Domain of applicability**: Propagating parameter and demographic uncertainty forward or backward from any assessment time slice across all model classes.
- **Formulation**: Maps model estimates into `BiologicalParameters` and projects via closed-form matrix recursion (`project_state`), binomial/Poisson individual agent transitions (`run_agent_projection`), or continuous-time Markov jump processes (`simulate_ssa`, `simulate_ssa_jump` via `Catalyst.jl` and `JumpProcesses.jl`). Posterior ensembles are archived in Zarr stores and sampled as whole joint draws (`:resample_each_step` or `:single_draw`).
- **Boundary assumptions**: Conditional on survival, individuals partition completely between stage advancement and retention (`advance[k] + retention[k] == 1`).
- **Analytical properties**: Preserves joint posterior parameter correlations by resampling whole parameter vectors; backward deterministic projection inverts the forward transition (`reconstruct_backward`); agent and reaction representations quantify finite-population demographic variance.
- **Jensen's inequality in stochastic recruitment**: Under compounding Poisson recruitment in the agent and reaction representations, the expectation of the nonlinearly compounded stochastic trajectory diverges from the deterministic mean-field trajectory beyond leading order. The closed-form recursion defines the mean-field expectation, whereas the agent and SSA representations characterize realized finite-population variance.

---

## Nomenclature

| Concept | Canonical Symbol | Operational Definition |
|---|---|---|
| Initial year, youngest age, plus-group age | `syr`, `sage`, `nage` | Assessment boundary indices |
| Number of years, number of age classes | `ny`, `na` / `nages` | Matrix dimensions ($n_y = \text{nyr} - \text{syr} + 1$) |
| Instantaneous natural mortality | `M`, `M_tot` | Background non-fishing mortality rate [$\mathrm{time}^{-1}$] |
| Instantaneous fishing mortality | `F`, `ft` | $Z_{t,a} = M_{t,a} + \sum_k F_{k,t,a}$ [$\mathrm{time}^{-1}$] |
| Numbers at age or stage | `N` | Population numerical abundance |
| Weight at age | `wa`, `avg_wt`, `wt_obs` | Allometric, projection mean, and empirical mass per individual |
| Fecundity, maturity, spawning fraction | `avg_fec`, `maturity`, `spawn_fraction` | Reproductive schedule and pre-spawning mortality fraction |
| Spawning stock biomass | `sbt`, `biomass_ssb` | Maturity- and weight-integrated reproductive biomass |
| Survival, retention, advancement | `survival`, `retention`, `advance` / `transition` | Stage-transition probabilities ($r_k + g_k = 1$ given survival) |
| Variance proportion and total precision | `rho`, `varphi` | SCAA error partition ($\sigma = \rho/\vartheta$, $\tau = (1-\rho)/\vartheta$) |
| Steepness and unfished recruitment | `steepness_h` / `h`, `ro` | Stock-recruitment parameters |
| Leading SCAA parameter vector | `theta` | $(\log R_0, h, \log M, \log \bar{R}, \log R_{\mathrm{init}}, \rho, \vartheta)$ |
| Harvest rate schedule | `harvest_rate` | Realized removal fraction ($n_{\mathrm{groups}} \times n_y$) |
| Posterior parameter archive | `ParameterEnsemble` | Collection of joint posterior draws persisted in Zarr |
