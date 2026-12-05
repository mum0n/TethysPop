### A Pluto.jl notebook ###
# v1.0.4

using Markdown
using InteractiveUtils

# ╔═╡ 30000001-0000-0000-0000-000000000002
begin
    import Pkg
    Pkg.activate(normpath(joinpath(@__DIR__, "..")))
    using TethysPop
    using TethysPop.CohortAnalysis
    using LinearAlgebra
    using UnicodePlots
end

# ╔═╡ 30000001-0000-0000-0000-000000000001
md"""
# Cohort Analysis, Virtual Population Analysis (VPA) & ADAPT

This notebook demonstrates historical stock reconstruction using the **`TethysPop.CohortAnalysis`** submodule.

### Methodological Concept and Analytical Assumptions
- **Backward Cohort Recursion**:
  Reconstructs historical abundances-at-age $N_{a,t}$ and fishing mortalities $F_{a,t}$ backward through time from catch observations $C_{a,t}$. Cohorts are followed diagonally across the catch matrix:
  $$N_{a,t} \longrightarrow N_{a+1,t+1}$$
- **Pope's Approximation (1972)**:
  Assumes that natural mortality acts continuously throughout the year while annual fishery catches occur as a mid-year pulse ($t + 0.5$):
  $$N_{a,t} = N_{a+1,t+1} e^{M} + C_{a,t} e^{M/2}$$
  Instantaneous fishing mortality follows directly:
  $$F_{a,t} = \log\left(\frac{N_{a,t}}{N_{a+1,t+1}}\right) - M$$
- **Gulland Virtual Population Analysis (1965)**:
  Relaxes the mid-year pulse assumption by inverting the continuous Baranov catch equation jointly with exponential cohort survival:
  $$N_{a+1,t+1} = N_{a,t} e^{-(F_{a,t} + M)}$$
  $$\frac{C_{a,t}}{N_{a+1,t+1}} = \frac{F_{a,t}}{F_{a,t} + M} \frac{1 - e^{-(F_{a,t} + M)}}{e^{-(F_{a,t} + M)}}$$
  $F_{a,t}$ is solved iteratively via Newton-Raphson root finding until convergence ($|f(F)| < 10^{-8}$).
- **ADAPT Calibrated VPA (Gavaris 1988)**:
  Calibrates terminal abundances $N_{\text{term}}$ by minimizing log-residuals between reconstructed numbers and tuning survey indices $I_{a,t}$, profiling catchability analytically as $\log q_a = \overline{\log I_{a,t} - \log N_{a,t}}$:
  $$I_{a,t} = q_a N_{a,t}^{\gamma_a} e^{\epsilon_{a,t}}$$
  $$\min_{N_{\text{term}}} \sum_{a,t} \left(\log(I_{a,t}) - \log(q_a N_{a,t})\right)^2$$
- **Bayesian VPA**:
  Formulates ADAPT calibration probabilistically in `Turing.jl`, estimating posterior distributions for terminal abundances $N_{\text{term}}$, survey catchabilities $q_a$, and observation variance $\sigma_o^2$.

### Key References
- Gulland, J.A. (1965). Estimation of mortality rates. *Annex to Arctic Fisheries Working Group Report*. ICES C.M. 1965, Doc. No. 3.
- Pope, J.G. (1972). An investigation of the accuracy of virtual population analysis using cohort analysis. *ICNAF Res. Bull.*, 9: 65–74.
- Gavaris, S. (1988). An adaptive framework for the estimation of population size. *CAFSAC Res. Doc.* 88/29. 12 p.
- Megrey, B.A. (1989). Review and comparison of age-structured stock assessment models from theoretical and applied points of view. *Am. Fish. Soc. Symp.*, 6: 8–48.

### Assumptions, Strengths, and Weaknesses

**Assumptions**
- $M$ is known and constant (or supplied per age and year).
- Catch is known without error and expressed in numbers, not biomass.
- The plus group is specified by `plus_group_age`; its fishing mortality is constant across years unless `plus_group_f` is supplied.
- Backward recursion conditions on terminal-year $F$, which propagates into earlier years along each cohort.
- Survey indices map multiplicatively to modelled abundance ($I = q N$) with log-scale observation errors.

**Plus-group sensitivity.** Because the oldest class accumulates multiple cohorts, small errors in terminal $F$ amplify into the plus group and adjacent cohorts.

**Strengths**
- Requires only catch-at-age and $M$, enabling historical reconstruction without a survey.
- Conditional profiling of $q_a$ removes nuisance catchability parameters and avoids degeneracy between $q_a$ and $N_{a,t}$.
- Comparing Pope's approximation against Gulland VPA diagnoses departures from mid-year catch timing.
- `adapt_vpa` reports `converged`, `iterations`, and `residual_variance` for direct convergence auditing.

**Weaknesses**
- No stock-recruitment function or feedback from biomass to recruitment.
- Systematic bias in assumed $M$ maps directly into bias in estimated $F$.
- Without `weight_at_age` and `maturity`, `biomass_ssb` equals total abundance rather than spawning stock biomass.
- With an uninformative survey, the ADAPT objective is flat and terminal $F$ is weakly identified.
"""

# ╔═╡ 30000001-0000-0000-0000-000000000003
md"""
## Catch-at-Age Matrix and Terminal Inputs
"""

# ╔═╡ 30000001-0000-0000-0000-000000000004
begin
    # Baltic / Atlantic Gadoid catch numbers at age (ages 2 to 7 across 6 years)
    catches_matrix = [
        35000.0 38000.0 32000.0 30000.0 28000.0 25000.0;
        22000.0 24000.0 21000.0 19000.0 18000.0 16000.0;
        14000.0 15000.0 13000.0 12000.0 11000.0 10000.0;
         8000.0  8500.0  7500.0  7000.0  6500.0  6000.0;
         4000.0  4200.0  3800.0  3500.0  3200.0  3000.0;
         1500.0  1600.0  1400.0  1300.0  1200.0  1100.0
    ]
    
    ages = 2:7
    years = 1990:1995
    natural_mortality = 0.2
    terminal_f = [0.25, 0.35, 0.45, 0.50, 0.55, 0.55]
    
    (
        ages = "$(minimum(ages)) - $(maximum(ages))",
        years = "$(minimum(years)) - $(maximum(years))",
        total_catch_numbers = sum(catches_matrix)
    )
end

# ╔═╡ 30000001-0000-0000-0000-000000000005
md"""
## Reconstruct Numbers-at-Age via Pope's Cohort Analysis
"""

# ╔═╡ 30000001-0000-0000-0000-000000000006
begin
    pope_res = popes_cohort_analysis(
        catches_matrix, natural_mortality; terminal_f = terminal_f
    )
    (
        initial_abundance_yr1 = round(sum(pope_res.N[:, 1]); digits = 0),
        terminal_abundance_yr6 = round(sum(pope_res.N[:, end]); digits = 0),
        mean_fishing_mortality = round.(vec(sum(pope_res.F, dims = 1)) ./ length(ages); digits = 3)
    )
end

# ╔═╡ 30000001-0000-0000-0000-000000000007
md"""
## Reconstruct Dynamics via Standard VPA (Newton-Raphson)
"""

# ╔═╡ 30000001-0000-0000-0000-000000000008
begin
    vpa_res = standard_vpa(
        catches_matrix, natural_mortality; terminal_f = terminal_f
    )
    (
        vpa_abundance_yr1 = round(sum(vpa_res.N[:, 1]); digits = 0),
        vpa_abundance_yr6 = round(sum(vpa_res.N[:, end]); digits = 0),
        pope_vs_vpa_max_diff = maximum(abs.(pope_res.N .- vpa_res.N))
    )
end

# ╔═╡ 30000001-0000-0000-0000-000000000009
md"""
## ADAPT Calibrated VPA and Diagnostics

Calibrate terminal abundances using survey tuning index and inspect state trajectory diagnostics:
"""

# ╔═╡ 30000001-0000-0000-0000-000000000010
begin
    survey_tuning = catches_matrix .* 0.0012
    adapt_res = adapt_vpa(catches_matrix, survey_tuning, natural_mortality)
    p_adapt = plot_state_variables(adapt_res)
    (
        converged = adapt_res.converged,
        terminal_numbers = round.(adapt_res.terminal_n; digits = 1),
        residual_variance = round(adapt_res.residual_variance; digits = 5),
        plot_type = typeof(p_adapt)
    )
end

# ╔═╡ Cell order:
# ╠═30000001-0000-0000-0000-000000000001
# ╠═30000001-0000-0000-0000-000000000002
# ╠═30000001-0000-0000-0000-000000000003
# ╠═30000001-0000-0000-0000-000000000004
# ╠═30000001-0000-0000-0000-000000000005
# ╠═30000001-0000-0000-0000-000000000006
# ╠═30000001-0000-0000-0000-000000000007
# ╠═30000001-0000-0000-0000-000000000008
# ╠═30000001-0000-0000-0000-000000000009
# ╠═30000001-0000-0000-0000-000000000010
