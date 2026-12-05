---
title: "Snow Crab, Scotian Shelf, Canada (NAFO Div. 4VWX) in 2023"
subtitle: "DDE model solutions"
author: "Snow Crab Group"
institute: "Bedford Institute of Oceanography, DFO Science"
output:
  beamer_presentation:
    theme: "metropolis"
    colortheme: "seagull"
    fonttheme: "professionalfonts"
    fig_caption: yes
    latex_engine: lualatex 
    keep_tex: true
classoption: 
  - aspectratio=169
  - t
header-includes: 
  - \usepackage{graphicx}
  - \usepackage[font={scriptsize}, labelfont={bf}]{caption}
params:
  year.assessment: 2023
  media_loc: "media"
  debugging: FALSE
  loc_dde: "../../bio.data/bio.snowcrab/fishery_model/2023/size_structured_dde_normalized"
---

<!-- Preamble

To render to HTML or PDF from the project docs directory:

  make quarto FN=dde YR=2023 SOURCE=../../bio.snowcrab/inst/markdown WK=../../bio.data/bio.snowcrab/assessments

  make rmarkdown FN=dde YR=2023 SOURCE=../../bio.snowcrab/inst/markdown WK=../../bio.data/bio.snowcrab/assessments

  make pdf FN=dde

-->

```{r setup, include=FALSE}
  require(knitr)
  knitr::opts_chunk$set(
    root.dir = data_root,
    echo = FALSE,
    out.width = "6.2in",
    fig.retina = 2,
    dpi = 192
  )

  require(aegis)
  
  year.assessment = params$year.assessment
  year_previous = year.assessment - 1
  p = bio.snowcrab::load.environment(year.assessment = year.assessment)
  SCD = project.datadirectory("bio.snowcrab")
  media_loc = params$media_loc
  
  fishery_model_results = file.path(SCD, "fishery_model")

  sn_env = dde_results(year.assessment, debugging = params$debugging, loc_dde = params$loc_dde, return_as_list = TRUE) 

  attach(sn_env)
 
  require(data.table)
  require(lubridate)
  require(stringr) 
  require(gt)
  library(janitor)
  require(ggplot2)
  require(bio.taxonomy)
 
  if (0) {
    params = list(
      year.assessment = 2023, 
      media_loc = "../../bio.data/bio.snowcrab/assessments/media",
      debugging = FALSE,
      loc_dde = "../../bio.data/bio.snowcrab/fishery_model/2023/size_structured_dde_normalized"
    )
  }
```

This assessment evaluates:

- Stock status of Scotian Shelf snow crab (*Chionoecetes opilio*)
- Relative abundance and exploitation rates across management areas
- Projected consequences of harvest scenarios upon standing abundance and exploitation rates
- Non-target survey bycatch trends

Amendments to the Canadian Fisheries Act in 2022 (*Fish Stock Provisions*) formalized legal management requirements around biological reference points. In the Scotian Shelf Ecosystem (SSE) snow crab fishery, reference points were initially defined heuristically via an aggregate phenomenological biomass model ("Model 1"; Choi 2023), which served as contextual support alongside empirical survey indicators. Because statutory provisions require formal reference points to serve as primary decision triggers, their structural assumptions and robustness under non-stationary environmental forcing must be evaluated against stage-resolved demographic dynamics. This report presents comparative solutions from a six-stage delay differential equation model ("Model 2"; Choi 2023) to evaluate stock status and harvest projections relative to Model 1.

## Stock Status: Model 2 {.c}

- Couples stage-specific demographic transitions directly to time-varying viable habitat area

```{r dde-predictions-everything, fig.show='hold', out.width='32%', echo=FALSE, fig.align='center', fig.cap='Modeled predictions of fishable biomass of Snow Crab (Model 2). N-ENS (left), S-ENS (middle), and 4X (right). Green: unfished counterfactual; orange: fished trajectory; gray: survey biomass index; dark lines indicate post-fishery posterior means.'}
  odir = file.path(fishery_model_results, year.assessment, "size_structured_dde_normalized")
  fn1 = file.path(odir, "plot_predictions_everything_cfanorth.pdf") 
  fn2 = file.path(odir, "plot_predictions_everything_cfasouth.pdf") 
  fn3 = file.path(odir, "plot_predictions_everything_cfa4x.pdf") 
  include_graphics(c(fn1, fn2, fn3))
```

## Viable Habitat in a Stage-Structured Delay Differential Model

The stage-structured delay differential formulation ("Model 2"; Choi 2023) resolves six demographic compartments: five male classes—instar 9 ($40.9\text{--}55.1\;\mathrm{mm}$ carapace width), instar 10 ($55.1\text{--}74.4\;\mathrm{mm}$), instar 11 ($74.4\text{--}95\;\mathrm{mm}$), adolescent sub-legal recruits ($\ge 95\;\mathrm{mm}$, immature/soft-shell), and mature commercial males ($\ge 95\;\mathrm{mm}$)—together with mature reproductive females. Each compartment balances lagged moult or maternal recruitment influxes against first-order background natural mortality, second-order density-dependent mortality inversely scaled by normalized viable habitat area $H_i(t)$, and deterministic pulse fishery removals. Model 2 yields multi-decadal trajectory phases consistent with Model 1 (Figure \@ref(fig:dde-predictions-everything)), but estimates lower absolute standing biomass and correspondingly higher instantaneous fishing mortality rates (Figure \@ref(fig:dde-fishing-mortality)).

```{r dde-predictions-everything-loc, fig.show='hold', out.width='32%', echo=FALSE, fig.align='center', fig.cap='Modeled predictions of fishable biomass of Snow Crab (Model 2). N-ENS (left), S-ENS (middle), and 4X (right). Green: unfished counterfactual; orange: fished trajectory; gray: survey biomass index; dark lines indicate post-fishery posterior means.'}
  fn1 = file.path(loc_dde, "plot_predictions_everything_cfanorth.pdf") 
  fn2 = file.path(loc_dde, "plot_predictions_everything_cfasouth.pdf") 
  fn3 = file.path(loc_dde, "plot_predictions_everything_cfa4x.pdf") 
  include_graphics(c(fn1, fn2, fn3))
```

```{r dde-fishing-mortality, fig.show='hold', out.width='32%', echo=FALSE, fig.align='center', fig.cap='Modeled instantaneous fishing mortality of Snow Crab (Model 2) for N-ENS (left), S-ENS (middle), and 4X (right).'}
  fn1 = file.path(loc_dde, "plot_fishing_mortality_cfanorth.pdf") 
  fn2 = file.path(loc_dde, "plot_fishing_mortality_cfasouth.pdf") 
  fn3 = file.path(loc_dde, "plot_fishing_mortality_cfa4x.pdf") 
  include_graphics(c(fn1, fn2, fn3))
```

Instantaneous fishing mortality trajectories from Model 2 (Figure \@ref(fig:dde-fishing-mortality)) parallel the temporal phase of Model 1 (Figure \@ref(fig:logisticFishingMortality)). Both models indicate that fishing mortality in N-ENS peaked in 2005 and earlier, declined following quota reductions, and rose gradually thereafter. In S-ENS, fishing mortality remained lower and less volatile across the time series. In CFA 4X, fishing mortality was elevated prior to formal assessment adoption in 2005 and subsequently declined into a range comparable to the other areas.

In magnitude, Model 2 estimates higher instantaneous fishing mortality rates than Model 1. For N-ENS in `r year.assessment`, Model 2 estimates $F = `r round(ddeFM_north[t0], 2)`$ (annual exploitation rate $`r round(100 * (exp(ddeFM_north[t0]) - 1), 2)`\%$), compared to $`r round(ddeFM_north[t1], 1)`$ ($`r round(100 * (exp(ddeFM_north[t1]) - 1), 1)`\%$) in `r year_previous`. In S-ENS, `r year.assessment` fishing mortality is estimated at $`r round(ddeFM_south[t0], 2)`$ ($`r round(100 * (exp(ddeFM_south[t0]) - 1), 1)`\%$), down from $`r round(ddeFM_south[t1], 2)`$ ($`r round(100 * (exp(ddeFM_south[t1]) - 1), 1)`\%$) in `r year_previous`. In CFA 4X, `r year.assessment`–`r year.assessment + 1` fishing mortality is estimated at $`r round(ddeFM_4x[t0], 2)`$ ($`r round(100 * (exp(ddeFM_4x[t0]) - 1), 1)`\%$), down from $`r round(ddeFM_4x[t1], 2)`$ ($`r round(100 * (exp(ddeFM_4x[t1]) - 1), 1)`\%$) in `r year_previous`–`r year.assessment`.

Because viable habitat $H_i(t)$ varies exogenously, Model 2 is non-autonomous and does not possess a stationary equilibrium $F_{\mathrm{MSY}}$. Taking the Model 1 stationary proxy $F_{\mathrm{MSY}} \approx 0.5\;\mathrm{yr}^{-1}$ as a nominal scale benchmark, N-ENS approached this level in 2022 (Figure \@ref(fig:dde-hcr)).

The relative fishery footprint (Figure \@ref(fig:dde-footprint-trace)) quantifies the proportional divergence between the realized fished trajectory (orange curves in Figure \@ref(fig:dde-predictions-everything)) and the counterfactual unfished trajectory integrated under identical parameter draws (green curves): $(B_t^{\mathrm{unfished}} - B_t^{\mathrm{fished}}) / B_t^{\mathrm{unfished}}$. Since 2010, harvest removals have depressed standing fishable abundance relative to unfished potential by 25–50% in N-ENS and by 10–30% in S-ENS. In CFA 4X, the fishery footprint declined from above 50% prior to 2010 to below 25% in recent years.

Posterior parameter summaries for the six-stage model are reported in Table 7. Both N-ENS and S-ENS remain within the precautionary healthy zone, whereas CFA 4X lies near the boundary between the healthy and cautious zones.

*Table 7. Posterior parameter estimates from the six-stage delay differential fishery model (Model 2): $K$ is carrying capacity of the fishable component (converted from numerical abundance to biomass in kt via mean individual body mass), and $b$ is the maternal reproductive rate of mature females (dimensionless).*

| Area | $K$ [SD] | $b$ [SD] |
| :---: | :----: | :---: |
| N-ENS | `r Kdde_north` [`r Kdde_north_sd`] | `r bdde2_north` [`r bdde2_north_sd`] |
| S-ENS | `r Kdde_south` [`r Kdde_south_sd`] | `r bdde2_south` [`r bdde2_south_sd`] |
| 4X | `r Kdde_4x` [`r Kdde_4x_sd`] | `r bdde2_4x` [`r bdde2_4x_sd`] |

Forward projections under constant catch scenarios (80%, 100%, and 120% of the 2022 TAC) indicate declining fishable biomass (Figure \@ref(fig:projections-fb)) and rising fishery footprint across all areas (Figure \@ref(fig:projections-footprint)), with N-ENS exceeding a 50% footprint across all evaluated harvest levels. These Model 2 trajectories provide mechanistic context alongside the operational assessment rather than standalone statutory thresholds.

---

## Narrative Discussion: Continuous Multi-Stage Delay Differential Dynamics

To address the structural limitations of aggregate surplus production models, the six-stage continuous Delay Differential Stage-Structured Model (**Model 2**; Choi 2023) resolves male instars 9 through 13+ and mature females. Each stage balances delayed moult or maternal recruitment influxes against first-order background mortality, second-order habitat-constrained crowding loss $d_{2,i} u_i^2 / H_i(t)$, and known pulse fishery landings.

Estimating stage-resolved transition and mortality rates expands the parameter space and introduces multimodality in the posterior surface. Hamiltonian Monte Carlo via the No-U-Turn Sampler (NUTS) traverses this parameter space more reliably than local point-optimization routines, though at substantial computational cost. Two ecological processes remain unparameterized in the current formulation: inter-specific predation mortality and spatial migration across management boundaries.

Because Model 2 is formulated in continuous time, it resolves the intra-annual asymmetry between concentrated seasonal fishery removals and slower moult-driven recruitment recovery, producing the sawtooth trajectory visible in Figure \@ref(fig:dde-predictions-everything) (orange curves). This intra-annual variation illustrates the sensitivity of discrete annual assessments to temporal aliasing: shifts in survey timing or fishery opening dates alter the apparent state of the stock even when underlying biological rates are unchanged. High bottom-temperature volatility and lower total population size in CFA 4X further amplify these sampling and aliasing effects.

Coupling commercial removals, habitat surface area fluctuations, and inter-instar transition constraints bounds the estimated standing biomass in Model 2 below the levels inferred by Model 1 (Tables 6 and 7). Residual discrepancies between predicted trajectories and observed survey indices in N-ENS (2016–present), S-ENS, and CFA 4X (2016–2022) point to unmodeled sub-regional phase decoherence (such as asynchronous inshore-offshore and southwest-northeast sub-legal cohorts), trophic predation, and spatial aliasing across the multi-month survey window.

Under a zero-harvest counterfactual projection for the upcoming year, Model 2 predicts increasing fishable abundance in N-ENS and S-ENS (as the orange fished trajectories relax toward the green unfished trajectories in Figure \@ref(fig:dde-predictions-everything)) but a continued decline in CFA 4X where incoming pre-recruit cohorts are weak. By contrast, the aggregate logistic equation in Model 1 forces positive surplus production whenever standing biomass lies below carrying capacity ($B_t < K$), regardless of whether pre-recruit instars are actually present in the demographic pipeline (Figure \@ref(fig:logisticPredictions)).

Evaluating exploitation through the relative **fishery footprint** (Figure \@ref(fig:dde-footprint-trace))—the proportional reduction in fishable biomass relative to the unfished counterfactual trajectory—avoids direct reliance on stationary $K$, $r$, and $F_{\mathrm{MSY}}$ point estimates. Conditional on:

- Posterior parameter distributions remaining representative over the projection horizon
- Intra-annual seasonal fishing patterns matching the preceding five-year average
- Mean individual body mass in the fishable component remaining stationary
- Viable habitat area $H_i(t)$ persisting at terminal-year levels
- Trophic predation and forage conditions remaining unchanged

forward projections under 80%, 100%, and 120% of the `r year.assessment` TAC indicate declining fishable biomass across all three areas (Figure \@ref(fig:projections-fb)), with the fishery footprint in N-ENS projected to exceed 50% and S-ENS and CFA 4X approaching 40% under status-quo removals (Figure \@ref(fig:projections-footprint)).

\clearpage

```{r dde-footprint-trace, fig.show='hold', out.width='32%', echo=FALSE, fig.align='center', fig.cap='Fishery footprint derived from Snow Crab Model 2 for N-ENS (left), S-ENS (middle), and 4X (right).'}
  fn1 = file.path(loc_dde, "plot_footprint_trace_cfanorth.pdf") 
  fn2 = file.path(loc_dde, "plot_footprint_trace_cfasouth.pdf") 
  fn3 = file.path(loc_dde, "plot_footprint_trace_cfa4x.pdf") 
  include_graphics(c(fn1, fn2, fn3))
```

```{r projections-fb, fig.show='hold', out.width='32%', echo=FALSE, fig.align='center', fig.cap='Forward biomass projections derived from Snow Crab Model 2 across areas (columns: N-ENS, S-ENS, and 4X) and harvest scenarios (rows: 0.8, 1.0, and 1.2 times status-quo TAC).'}
  fn1 = file.path(loc_dde, "plot_trace_projections_cfanorth__0.8__.pdf") 
  fn2 = file.path(loc_dde, "plot_trace_projections_cfasouth__0.8__.pdf") 
  fn3 = file.path(loc_dde, "plot_trace_projections_cfa4x__0.8__.pdf") 
  fn4 = file.path(loc_dde, "plot_trace_projections_cfanorth__1.0__.pdf") 
  fn5 = file.path(loc_dde, "plot_trace_projections_cfasouth__1.0__.pdf") 
  fn6 = file.path(loc_dde, "plot_trace_projections_cfa4x__1.0__.pdf") 
  fn7 = file.path(loc_dde, "plot_trace_projections_cfanorth__1.2__.pdf") 
  fn8 = file.path(loc_dde, "plot_trace_projections_cfasouth__1.2__.pdf") 
  fn9 = file.path(loc_dde, "plot_trace_projections_cfa4x__1.2__.pdf") 
  include_graphics(c(fn1, fn2, fn3, fn4, fn5, fn6, fn7, fn8, fn9))
```

```{r projections-footprint, fig.show='hold', out.width='32%', echo=FALSE, fig.align='center', fig.cap='Forward fishery footprint projections derived from Snow Crab Model 2 across areas (columns: N-ENS, S-ENS, and 4X) and harvest scenarios (rows: 0.8, 1.0, and 1.2 times status-quo TAC).'}
  fn1 = file.path(loc_dde, "plot_trace_footprint_projections_cfanorth__0.8__.pdf") 
  fn2 = file.path(loc_dde, "plot_trace_footprint_projections_cfasouth__0.8__.pdf") 
  fn3 = file.path(loc_dde, "plot_trace_footprint_projections_cfa4x__0.8__.pdf") 
  fn4 = file.path(loc_dde, "plot_trace_footprint_projections_cfanorth__1.0__.pdf") 
  fn5 = file.path(loc_dde, "plot_trace_footprint_projections_cfasouth__1.0__.pdf") 
  fn6 = file.path(loc_dde, "plot_trace_footprint_projections_cfa4x__1.0__.pdf") 
  fn7 = file.path(loc_dde, "plot_trace_footprint_projections_cfanorth__1.2__.pdf") 
  fn8 = file.path(loc_dde, "plot_trace_footprint_projections_cfasouth__1.2__.pdf") 
  fn9 = file.path(loc_dde, "plot_trace_footprint_projections_cfa4x__1.2__.pdf") 
  include_graphics(c(fn1, fn2, fn3, fn4, fn5, fn6, fn7, fn8, fn9))
```

\clearpage

```{r dde-hcr, fig.show='hold', out.width='32%', echo=FALSE, fig.align='center', fig.cap='Phase-plane reference points derived from Snow Crab Model 2 for N-ENS (left), S-ENS (middle), and 4X (right).'}
  fn1 = file.path(loc_dde, "plot_hcr_cfanorth.pdf") 
  fn2 = file.path(loc_dde, "plot_hcr_cfasouth.pdf") 
  fn3 = file.path(loc_dde, "plot_hcr_cfa4x.pdf") 
  include_graphics(c(fn1, fn2, fn3))
```

## Stock Status: Fishery Footprint {.c}

```{r dde-fisheryfootprint, fig.show='hold', out.width='32%', echo=FALSE, fig.align='center', fig.cap='Fishery footprint (Model 2) for N-ENS (left), S-ENS (middle), and 4X (right) under status-quo TAC projections.'}
  odir = file.path(fishery_model_results, year.assessment, "size_structured_dde_normalized")
  fn1 = file.path(odir, "plot_trace_footprint_projections_cfanorth__1.0__.pdf") 
  fn2 = file.path(odir, "plot_trace_footprint_projections_cfasouth__1.0__.pdf") 
  fn3 = file.path(odir, "plot_trace_footprint_projections_cfa4x__1.0__.pdf") 
  include_graphics(c(fn1, fn2, fn3))
```

## Regional Predictions (N-ENS, S-ENS, 4X)

```{r dde-predictions, out.width='32%', fig.show='hold', fig.align='center', fig.cap='Annual biomass predictions across N-ENS, S-ENS, and 4X.'}
  loc = file.path("..", "..", "model_fishery", "outputs", year.assessment, "size_structured_dde_normalized")
  fn1 = file.path(loc, "plot_predictions_cfanorth.pdf") 
  fn2 = file.path(loc, "plot_predictions_cfasouth.pdf") 
  fn3 = file.path(loc, "plot_predictions_cfa4x.pdf") 
  include_graphics(c(fn1, fn2, fn3))
```

## Fishery Footprint Projections {.c}

```{r dde-fisheryfootprint-alt, out.width='32%', fig.show='hold', fig.align='center', fig.cap='Fishery footprint (Model 2) for N-ENS (left), S-ENS (middle), and 4X (right) under status-quo TAC projections.'}
  loc = file.path("..", "..", "model_fishery", "outputs", year.assessment, "size_structured_dde_normalized")
  fn1 = file.path(loc, "plot_trace_footprint_projections_cfanorth__1.0__.pdf") 
  fn2 = file.path(loc, "plot_trace_footprint_projections_cfasouth__1.0__.pdf") 
  fn3 = file.path(loc, "plot_trace_footprint_projections_cfa4x__1.0__.pdf") 
  include_graphics(c(fn1, fn2, fn3))
```

## Harvest Control Rule Phase Planes (N-ENS, S-ENS, 4X)

```{r dde-hcr-alt, out.width='32%', fig.show='hold', fig.align='center', fig.cap='Harvest control rule phase planes across N-ENS, S-ENS, and 4X.'}
  loc = file.path("..", "..", "model_fishery", "outputs", year.assessment, "size_structured_dde_normalized")
  fn1 = file.path(loc, "plot_hcr_cfanorth.pdf") 
  fn2 = file.path(loc, "plot_hcr_cfasouth.pdf") 
  fn3 = file.path(loc, "plot_hcr_cfa4x.pdf") 
  include_graphics(c(fn1, fn2, fn3))
```

## Continuous Footprint Trajectories (N-ENS, S-ENS, 4X)

```{r dde-footprint-trace-alt, out.width='32%', fig.show='hold', fig.align='center', fig.cap='Continuous fishery footprint traces across N-ENS, S-ENS, and 4X.'}
  loc = file.path("..", "..", "model_fishery", "outputs", year.assessment, "size_structured_dde_normalized")
  fn1 = file.path(loc, "plot_footprint_trace_cfanorth.pdf")
  fn2 = file.path(loc, "plot_footprint_trace_cfasouth.pdf")
  fn3 = file.path(loc, "plot_footprint_trace_cfa4x.pdf")
  include_graphics(c(fn1, fn2, fn3))
```

## Harvest Control Rule Footprint Phase Planes (N-ENS, S-ENS, 4X)

```{r dde-hcr-footprint-alt, out.width='32%', fig.show='hold', fig.align='center', fig.cap='Harvest control rule phase planes parameterized by fishery footprint across N-ENS, S-ENS, and 4X.'}
  loc = file.path("..", "..", "model_fishery", "outputs", year.assessment, "size_structured_dde_normalized")
  fn1 = file.path(loc, "plot_hcr_footprint_cfanorth.pdf")
  fn2 = file.path(loc, "plot_hcr_footprint_cfasouth.pdf")
  fn3 = file.path(loc, "plot_hcr_footprint_cfa4x.pdf")
  include_graphics(c(fn1, fn2, fn3))
```

## Continuous Biomass Trajectory Traces (N-ENS, S-ENS, 4X)

```{r dde-predictions-trace, out.width='32%', fig.show='hold', fig.align='center', fig.cap='Continuous biomass trajectory traces across N-ENS, S-ENS, and 4X.'}
  loc = file.path("..", "..", "model_fishery", "outputs", year.assessment, "size_structured_dde_normalized")
  include_graphics(file.path(loc, "plot_predictions_trace_cfanorth.pdf"))
  include_graphics(file.path(loc, "plot_predictions_trace_cfasouth.pdf")) 
  include_graphics(file.path(loc, "plot_predictions_trace_cfa4x.pdf"))
```

## References

\begin{tiny}

Choi, J.S. 2023. A multi-stage, delay differential model of snow crab population dynamics in the Scotian Shelf of Atlantic Canada. bioRxiv. https://doi.org/10.1101/2023.02.13.528296.

\end{tiny}
