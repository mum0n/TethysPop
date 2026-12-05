---
title:  'A multi-stage, delay differential model of snow crab population dynamics\
  in the Scotian Shelf of Atlantic Canada'
header: 'Choi 2024'
date: last-modified
date-format: "YYYY-MM-D"
author:
- name: Jae S. Choi
  email: jae.choi@dfo-mpo.gc.ca
  footnote: 1
  orcid: 0000-0003-3632-5723 
  corresponding: true
affiliation:
- number: 1
  name: Bedford Institute of Oceanography, Fisheries and Oceans Canada
keyword: |
  Keywords - fishery assessment; snow crab; fishery footprint; Bayesian model; Julia; Turing; DifferentialEquations
abstract: |
  Snow crab (*Chionoecetes opilio*) are cold-water stenotherms distributed across the northern hemisphere. Because they are long-lived and exhibit a multi-stage life history with pronounced sexual dimorphism and ontogenetic habitat shifts, formulating an operational population dynamics model under non-stationary environmental and harvest forcing poses substantial challenges. This study reviews population modeling approaches for snow crab across the environmentally heterogeneous Scotian Shelf of the northwest Atlantic in Canada, and develops a six-stage continuous delay differential equation model parameterized via Bayesian state-space inference. The continuous formulation yields stable posterior trajectories that resolve intra-annual harvest depletion and moult-driven recovery. Comparing fished trajectories against counterfactual unfished realizations defines the relative *fishery footprint*, an intensive measure of exploitation impact that remains well-defined in non-stationary populations where static equilibrium reference points do not exist. Residual divergences in sub-legal recruitment and mature female stages indicate that seasonal movement and spatiotemporally structured predation require explicit parameterization as computational capacity permits.
citeproc: true
citeproc-method: biblatex
biblatex: true
biblatexoptions: |
 \usepackage[authordate, maxcitenames=1, uniquename=mininit, backend=biber, natbib]{biblatex-chicago}
csl: media/chicago-author-date.csl
bibliography: references.bib
acknowledgements: |
additionalinformation: | 
documentclass: paper
papersize: letterpaper
fontsize: 12pt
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
  pdf_document:
params:
  year_assessment: 2024
  model_variation: size_structured_dde_normalized
---

<!-- Preamble

This Quarto document integrates the manuscript and R/Julia execution workflows for the six-stage delay differential snow crab model. To render to HTML via Quarto from the project docs directory:

>> make quarto FN=size_structured_dde_normalized YR=2024 SOURCE=../scripts WK=../outputs DOCEXTENSION=html PARAMS="-P year_assessment:2024 -P model_variation:size_structured_dde_normalized"

>> make quarto FN=size_structured_dde_normalized YR=2024 SOURCE=../scripts WK=../outputs DOCEXTENSION=html PARAMS="-P year_assessment:2024 -P model_variation:size_structured_dde_unnormalized"

-->

# Introduction

Snow crab (*Chionoecetes opilio*) are large decapod crustaceans harvested primarily for human consumption, as well as for agricultural fertilizer, bait in other commercial fisheries, and the chitin-derived glucosamine polysaccharide chitosan. Chitosan is utilized in clinical hemostatic dressings (\cite{Zhang_et_al_2015}, \cite{Moghadas_et_al_2016}), agricultural fungicides and bactericides (\cite{Linden_Stoner_2007}), biodegradable polymers (\cite{Tampieri_et_al_2003}), and battery electrolytes (\cite{Poosapati_et_al_2021}). Across North America, including the Scotian Shelf of the northwest Atlantic in Canada (Fig. \ref{figareamap}), commercial fisheries selectively harvest large males ($\ge 95\;\mathrm{mm}$ carapace width) due to higher meat yield and market preference for enlarged chelae—a secondary sexual characteristic acquired only at the terminal moult to morphometric maturity. Because reproductive females never attain the $95\;\mathrm{mm}$ minimum legal size and immature males remain sub-legal across most instars, this size- and sex-selective harvest threshold buffers reproductive potential across a life cycle spanning more than a decade from larval release, partially offsetting directed fishing pressure on mature males.

![The study domain on the Scotian Shelf of the northwest Atlantic Ocean, Canada. The shelf lies at the confluence of the warm Gulf Stream along the southern shelf edge, the cold Labrador Current and St. Lawrence outflow from the northeast, and the nearshore Nova Scotia Current. Mixing of cold, low-salinity northern waters with warm, saline slope waters generates pronounced bottom-temperature heterogeneity. Thick dashed lines delineate managed Crab Fishing Areas: N-ENS (North-Eastern Nova Scotia), S-ENS (South-Eastern Nova Scotia), and CFA 4X (Crab Fishing Area 4X).\label{figareamap}](media/map.png){#figareamap width=70%}

Characterizing snow crab population dynamics is complicated by their longevity, multi-stage ontogeny, and vertical and horizontal habitat shifts across development (Fig. \ref{figlifehistory}). Snow crab couple pelagic larval dynamics to benthic detrital and predatory food webs. Key life-history attributes include pronounced sexual dimorphism in asymptotic body size, pelagic zoeal and megalopal phases followed by benthic pre-adolescent and adult instars, size- and temperature-dependent moult frequencies (including skip-moulting under unfavorable thermal or nutritional conditions), a terminal moult to maturity, and post-settlement longevity up to 15 years. Snow crab are cold-water stenotherms (\cite{Foyle_et_al_1989}; \cite{Sainte-Marie_Lafrance_2002}; \cite{Kuhn_Choi_2011}); laboratory calorimetry indicates that routine metabolic expenditure exceeds assimilative intake above approximately $7^{\circ}\mathrm{C}$ in large males (\cite{Foyle_et_al_1989}), while smaller instars and mature females occupy distinct thermal niches (\cite{Choi_et_al_2022}). Juvenile and moulting instars associate with structurally complex cobble and boulder substrates that provide refuge from predation, whereas late-instar and mature crabs occupy soft mud basins (\cite{Sainte-Marie_Hazel_1992}; \cite{Comeau_et_al_1998}).

On the Scotian Shelf (Fig. \ref{figareamap}), snow crab experience strong bottom-temperature fluctuations driven by the interaction of the Gulf Stream, the Labrador Current, St. Lawrence Estuary outflow, and the coastal Nova Scotia Current. In this domain, snow crab inhabit depths of $50\text{--}300\;\mathrm{m}$ across bottom temperatures ranging from $-1$ to $11^{\circ}\mathrm{C}$ (\cite{Choi_2011}), with spatial distributions shifting both seasonally and interannually under ocean climate forcing.

![Life-history stanzas of snow crab showing approximate developmental timing since larval release against carapace width (mm) and instar number (Roman numerals). Size ranges and developmental durations reflect Scotian Shelf conditions and vary with bottom temperature, forage availability, and maternal status. Egg brooding spans one to two years; terminal moult to maturity (orange and blue trajectories) varies by instar; post-terminal longevity is approximately 5 to 6 years (dashed extensions). The solid green trajectory denotes the legal commercial male component ($\ge 95\;\mathrm{mm}$ carapace width).\label{figlifehistory}](media/life_history.png){#figlifehistory width=90%}

Female snow crab brood fertilized eggs for one to two years depending on ambient bottom temperature, forage production, and maternal parity—up to 27 months in primiparous females and 24 months in multiparous females (\cite{Sainte-Marie_1993}), though 12–18 month brooding cycles occur in warmer regimes (\cite{Elner_Beninger_1995}; \cite{Webb_et_al_2007}). On the Scotian Shelf, over 80% of mature females follow an annual reproductive cycle (\cite{Kuhn_Choi_2011}). A primiparous female of approximately $58\;\mathrm{mm}$ carapace width extrudes $35{,}000\text{--}46{,}000$ eggs between February and April (\cite{Sainte-Marie_1993}), whereas multiparous females produce upwards of $100{,}000$ eggs. Larval hatching occurs from April to June, initiating a three- to five-month pelagic zoeal phase (stages I and II) feeding on microzooplankton, with peak pelagic densities in October and benthic settlement in the megalopal stage beginning in January (\cite{Kuhn_Choi_2011}; \cite{Sainte-Marie_Lafrance_2002}).

Because snow crab shed all calcified hard parts at ecdysis, direct chronological ageing is unavailable, motivating size- and stage-structured assessment models (\cite{Siddeek_et_al_2009}; \cite{Cadigan_et_al_2017}; \cite{Ianelli_et_al_2022}). Existing assessment formulations often invoke restrictive structural simplifications. For example, \cite{Siddeek_et_al_2009} equate commercial male biomass to spawning stock biomass, even though reproductive output is governed by unexploited mature females with distinct mortality and longevity schedules. Similarly, aggregate surplus production models (\cite{Choi_Zisserson_2011}) treat commercial male biomass as a self-regenerating homogeneous pool. Moreover, gear selectivity across size and sex is frequently treated as a stationary monotonic ogive, despite ontogenetic substrate partitioning and restricted trawl access in rugose juvenile habitats.

This study develops a continuous six-stage delay differential equation (DDE) state-space model that resolves sex and instar structure, developmental and maternal reproductive lags, and non-stationary viable habitat area. The dynamical system is integrated in **Julia** (\cite{Bezanson_et_al_2017}) using **DifferentialEquations.jl** (\cite{Rackauckas_Nie_2017}) and coupled to Bayesian posterior inference in **Turing.jl** (\cite{Ge_et_al_2018}). Model behavior is evaluated across the three managed areas of the Scotian Shelf Ecosystem (Fig. \ref{figareamap}), where high oceanographic variability (\cite{Choi_et_al_2004}; \cite{Drinkwater_2005}) has been monitored by standardized bottom-trawl surveys since the late 1990s.

# Methods

Survey sampling design and spatiotemporal index standardization are detailed in \cite{Choi_2020}, \cite{Choi_2022}, and \cite{Choi_et_al_2022}. Because oceanographic and bathymetric gradients operate at spatial scales comparable to the survey strata, classical design-based stratified random estimators exhibit sampling aliasing when environmental fields shift between years. To account for stage-specific habitat affinities and autocorrelation, survey abundance indices and viable habitat surface areas from 1999 to 2022 were estimated using Conditional AutoRegressive Spatiotemporal Models (**CARSTM**, <https://github.com/jae0/carstm>), a hierarchical Bayesian generalized linear mixed modeling framework evaluated via integrated nested Laplace approximation (INLA; \cite{Rue_et_al_2016}). When the 2020 survey was cancelled due to COVID-19 restrictions, the spatiotemporal correlation structure imputed latent 2020 abundance with appropriately widened posterior credible intervals.

As a baseline macroscopic reference, the phenomenological single-component logistic model of Verhulst (\cite{Verhulst_1845}; \cite{Bacaër_2011}) has been applied to Scotian Shelf snow crab assessment (\cite{Choi_Zisserson_2011}; \cite{Smith_et_al_2012}):

$$\frac{dN}{dt} = r N \left(1 - \frac{N}{K}\right), \tag{eq. 1} \label{eq1}$$

parameterized by intrinsic specific growth rate $r$ [$\mathrm{yr}^{-1}$] and carrying capacity $K$. As $N \to 0$, the quadratic loss term vanishes ($N/K \to 0$) and $\dot{N} \to rN$; as $N \to K$, self-limitation balances growth ($\dot{N} \to 0$). Dividing both sides by $K$ yields the non-dimensional depletion dynamics in $n = N / K \in (0, 1)$:

$$\frac{dn}{dt} = r n (1 - n).$$

Non-dimensionalization places the latent state trajectory on unit order, improving numerical conditioning during gradient-based optimization and sampling. In discrete-time fisheries applications (\cite{Schaefer_1954}; \cite{Meyer_Millar_1999}; \cite{Choi_Zisserson_2011}), standing fishable biomass $B_t$ normalized by carrying capacity ($b_t = B_t K^{-1}$) evolves over annual steps as $b_{t+1} = b_t + \Delta b_t$, where:

$$\Delta b_t = r b_t (1 - b_t) - \mathrm{Fishing}_t \, K^{-1}.$$

Here, annual commercial removals $\mathrm{Fishing}_t$ are scaled by $K$ and treated as known external extractions. Any unrecorded discard mortality or illegal removals are absorbed into the apparent demographic parameters, biasing $r$ upward. Discretizing the dynamics to an annual step $\Delta t = 1\;\mathrm{yr}$ also averages over sub-annual harvest pulses and moult recruitment, introducing temporal aliasing between fishery removals and survey observations.

Under the stationary Schaefer formulation, equilibrium maximum sustainable yield ($\mathrm{MSY} = rK / 4$) and the corresponding fishing mortality rate ($F_{\mathrm{MSY}} = r / 2$) provide analytical landmarks for precautionary harvest control rules (\cite{Schaefer_1954}; \cite{Meyer_Millar_1999}; \cite{Smith_et_al_2012}).

Point-estimation methods such as unregularized maximum likelihood or local maximum a posteriori optimization frequently become trapped in local modes when applied to nonlinear latent state-space and delay differential systems. Full Bayesian Markov Chain Monte Carlo (MCMC) inference regularizes parameter estimation by incorporating biologically grounded prior distributions and propagating survey index estimation uncertainties directly into the observation variance terms (\cite{Meyer_Millar_1999}). Earlier implementations used Gibbs sampling in JAGS (\cite{Plummer_2003}) and Hamiltonian Monte Carlo in Stan (\cite{Stan_2022}; \cite{Choi_Zisserson_2011}); the present implementation couples automatic differentiation in **Turing.jl** (\cite{Ge_et_al_2018}) with stiff and delay differential equation integrators in **DifferentialEquations.jl** (\cite{Rackauckas_Nie_2017}).

For the discrete single-component state-space model, latent normalized biomass $b_t$ evolves under Gaussian process error with standard deviation $\sigma_p$ (\cite{Bolker_2008}):

$$b_{t+1} \sim \mathrm{Normal}\left(b_t + r b_t (1 - b_t) - \mathrm{Fishing}_t \, K^{-1}, \; \sigma_p\right). \tag{eq. 2} \label{eq2}$$

Priors on the demographic parameters are specified as $r \sim \mathrm{Normal}(1.0, 0.1)$ and $K \sim \mathrm{Normal}(\kappa, 0.1 \kappa)$, where the regional prior means $\kappa = [5.0, 60.0, 1.25]\;\mathrm{kt}$ for N-ENS, S-ENS, and CFA 4X are informed by historical kriging and generalized additive model analyses (\cite{Choi_et_al_2005b}; \cite{Choi_2011}). The survey biomass index $Y_t$ is linked to latent biomass via a multiplicative catchability scalar $q \sim \mathrm{Normal}(1.0, 0.1)$ and observation error $\sigma_o$:

$$Y_t \sim \mathrm{Normal}\left(q K b_t, \; \sigma_o\right). \tag{eq. 3} \label{eq3}$$

The coupled process equation (\ref{eq2}) and observation equation (\ref{eq3}) define **Model 1**.

![Compartmental flow diagram of *Model 1* (aggregate logistic dynamics; eq. \ref{eq1}). Normalized biomass $b = B K^{-1} \in (0, 1)$ increases via the first-order self-loop $rb$ and is depleted by the quadratic density-dependent loss term $rb^2$ and scaled fishery removals $f = \mathrm{Fishing}\,K^{-1}$, such that $\dot{b} = rb - rb^2 - f$.\label{figlogisticdiag}](media/logistic_diagram.png){#figlogisticdiag width=30%}

As illustrated in Fig. \ref{figlogisticdiag}, Model 1 contains no external recruitment source: it is a closed phenomenological self-loop in which fishable male biomass appears to generate new fishable male biomass at specific rate $r$ up to ceiling $K$. In biological reality, commercial male snow crab do not self-replicate; recruitment into the commercial male class depends on egg production by unexploited mature females 7–9 years earlier and subsequent survival through five benthic pre-recruit instars (\cite{Choi_et_al_2022}). Because Model 1 lacks pre-recruit stage memory, it predicts positive biomass regeneration whenever $B_t < K$, even during multi-year recruitment troughs or following acute thermal habitat contractions such as the 2021 bottom-warming event (\cite{Choi_2011}; \cite{Choi_et_al_2022}).

To resolve ontogenetic recruitment delays and non-stationary environmental capacity, **Model 2** (Fig. \ref{figdddiag}) partitions the population into six size-, sex-, and maturity-defined compartments coupled to time-varying viable habitat area.

![Compartmental architecture of the six-stage delay differential *Model 2* of snow crab numerical flows. $F$ denotes mature reproductive females; $M_5$ through $M_1$ denote male instars 9 through 13+. Each compartment $i$ is parameterized by carrying capacity $K_i$, mortality rate $w_i$, moult transition rates $v_{ij}$, and lagged maternal recruitment rates $b_i$ driven by mature female abundance $F_{t-\tau}$ from $\tau \approx 8$ years prior. Commercial fishing acts as an external deterministic sink on $M_1$.\label{figdddiag}](media/delay_differential_diagram.png){#figdddiag width=60%}

In this manuscript's index convention, mature females $F_{t-8}$ from approximately 8 years prior generate incoming instar 9 females ($F_t$, compartment 6) and instar 9 males ($M_{5,t}$, compartment 5, spanning $\sim 40\text{--}60\;\mathrm{mm}$ carapace width) at effective recruitment rates $b_6$ and $b_5$, which integrate fecundity and larval-to-juvenile survival. Surviving instar 9 males moult sequentially through instar 10 ($M_4$), instar 11 ($M_3$), adolescent instar 12 ($M_2$, sub-legal/soft-shell crab entering the $\ge 95\;\mathrm{mm}$ size range), and terminally moulted mature commercial males ($M_1$, instar 13+ living up to 5 years post-terminal moult), governed by annual moult transition rates $v_{ij}$ with 1-year developmental lags. (In the software implementation `TethysPop.DelayDifferential`, the male compartments are labeled $M_0$ through $M_4$ corresponding to compartments $1$ through $5$ here.) Knife-edge size and morphometric boundaries between stages absorb individual variation in growth increments and skip-moulting into the effective transition coefficients $v_{ij}$.

Each state variable $\mathbf{U} = (M_1, M_2, M_3, M_4, M_5, F)$ is normalized by its baseline carrying capacity $K_i$ to form the dimensionless vector $\mathbf{u} = (U_1 K_1^{-1}, \dots, U_6 K_6^{-1})$. Under normalization, the moult flux from compartment $i = 2$ to compartment $j = 1$ scales by the capacity ratio $a_{21} = K_2 K_1^{-1}$:

$$\begin{aligned}
  v_{21} u_{2, t-1} a_{21} &= v_{21} \left(U_{2, t-1} K_2^{-1}\right) K_2 K_1^{-1} \\
    &= v_{21} U_{2, t-1} K_1^{-1}.
\end{aligned}$$

Stage-specific mortality $w_{i,t}$ is decomposed into a first-order background decay rate $\omega_i u_{i,t}$ and a second-order density-dependent loss term scaled inversely by normalized viable habitat surface area $H_{i,t} = V_{i,t} / \max_t(V_{i,t}) \in (0, 1]$:

$$w_{i,t} = \omega_i u_{i,t} + \psi_i \frac{u_{i,t}^2}{H_{i,t}}.$$

Here $K_i H_{i,t}$ acts as the instantaneous effective carrying capacity of stage $i$, increasing per-capita crowding and competitive mortality proportionally as thermally and bathymetrically viable habitat area $H_{i,t}$ contracts.

The coupled six-stage delay differential equation system is:

$$\begin{aligned}
\frac{\mathrm{d} u_{1}}{\mathrm{d} t} &= v_{21} u_{2, t-1} a_{21} - w_{1,t} - \mathrm{Landings}_{t} \, K_{1,t}^{-1} \\ 
\frac{\mathrm{d} u_{2}}{\mathrm{d} t} &= v_{32} u_{3, t-1} a_{32} - v_{21} u_{2, t-1} - w_{2,t} \\
\frac{\mathrm{d} u_{3}}{\mathrm{d} t} &= v_{43} u_{4, t-1} a_{43} - v_{32} u_{3, t-1} - w_{3,t} \\
\frac{\mathrm{d} u_{4}}{\mathrm{d} t} &= v_{54} u_{5, t-1} a_{54} - v_{43} u_{4, t-1} - w_{4,t} \\
\frac{\mathrm{d} u_{5}}{\mathrm{d} t} &= b_{5} u_{6, t-8} a_{56} - v_{54} u_{5, t-1} - w_{5,t} \\
\frac{\mathrm{d} u_{6}}{\mathrm{d} t} &= b_{6} u_{6, t-8} - w_{6,t}.
\end{aligned} \tag{eq. 4} \label{eq4}$$

Commercial landings in weight were converted to numerical removals using spatiotemporal CARSTM estimates of mean individual body mass and discretized onto biweekly intra-annual steps ($\Delta t = 1/24\;\mathrm{yr}$) to resolve seasonal harvest pulses without numerical discontinuities. Survey numerical abundance indices were estimated via a spatial-temporal Hurdle model (\cite{Choi_et_al_2022}; \cite{Choi_2022}) and converted back to biomass via stage-specific mean body mass for comparison with Model 1.

In Model 1, the strict proportionality $Y_t = q K b_t$ implies constant catchability across all stock densities, habitats, and seasons, and equates a zero trawl catch to true local absence. In practice, bottom-trawl video monitoring demonstrates size- and substrate-dependent escapement over rough microtopography, boulder refugia, and non-trawlable grounds. To accommodate non-zero baseline detection offsets in poorly sampled juvenile instars, Model 2 links normalized survey observations $y_{ti} = Y_{ti} / \max_t(Y_{ti}) \in (0, 1]$ to normalized latent abundance $n_{ti}$ via an affine observation model with slope $m_i$ and intercept $c_i$ centered on the empirical minimum-to-maximum ratio $\mu_i$:

$$\begin{aligned}
  m_i &\sim \mathrm{Normal}(1.0, 0.1) \\
  c_i &\sim \mathrm{Normal}(\mu_i, 0.1) \\
  y_{ti} &\sim \mathrm{Normal}(m_i n_{ti} + c_i, \; \sigma_{ti}).
\end{aligned}$$

Year- and stage-specific observation standard deviations $\sigma_{ti}$ propagate the CARSTM survey coefficients of variation $\mathrm{CV}_{ti}$ via lognormal priors:

$$\sigma_{ti} \sim \mathrm{LogNormal}\left(\log(\mathrm{CV}_{ti}), \; 0.25\right),$$

accompanied by biologically bounded lognormal priors on the structural rate parameters:

$$\begin{aligned}
  K &\sim \mathrm{LogNormal}\left(\log(\kappa), \; 0.25\right) \\
  b &\sim \mathrm{LogNormal}\left(\log(1.0), \; 0.5\right) \\
  \omega &\sim \mathrm{LogNormal}\left(\log(0.22), \; 0.25\right) \\
  \psi &\sim \mathrm{LogNormal}\left(\log(0.49), \; 0.5\right) \\
  v &\sim \mathrm{LogNormal}\left(\log(1.46), \; 0.5\right).
\end{aligned}$$

Because exogenous habitat forcing $H_{i,t}$ renders the dynamical system (\ref{eq4}) non-autonomous, static equilibrium reference points ($B_{\mathrm{MSY}}, F_{\mathrm{MSY}}$) are undefined. Instead, exploitation impact is quantified via the relative *fishery footprint*: the normalized difference between the counterfactual unfished biomass trajectory $B_t^{\mathrm{unfished}}$ (integrated with $\mathrm{Landings}_t \equiv 0$ under identical posterior demographic parameters) and the realized fished trajectory $B_t^{\mathrm{fished}}$:

$$\mathrm{Footprint}_t = \frac{B_t^{\mathrm{unfished}} - B_t^{\mathrm{fished}}}{B_t^{\mathrm{unfished}}} \in [0, 1].$$

Assuming that historical harvest pressure has not altered underlying physiological growth or maturation schedules (\cite{Zwanenburg_et_al_2002}; \cite{Choi_et_al_2004}; \cite{Choi_et_al_2005a}), the fishery footprint measures the fraction of potential standing fishable biomass removed by cumulative fishing activity at time $t$.

# Results and Discussion

Posterior trajectories of fishable biomass across N-ENS, S-ENS, and CFA 4X for Models 1 and 2 are compared in Fig. \ref{figpredictions}. In N-ENS, discrete Model 1 identifies pre-fishery biomass troughs in 2005 and 2017, with post-fishery survey indices falling below pre-fishery biomass except during strong recruitment pulses in 2013 and 2019. Model 2 reproduces this multi-year phase structure at a lower overall biomass amplitude, diverging from the survey index primarily around the unsampled 2020 Covid-19 year. S-ENS exhibits coherent multi-year oscillations across both models, with Model 2 producing a more damped trajectory reflecting flatter estimated recruitment in stage $M_2$ (Fig. \ref{figm2f}). In CFA 4X, both models capture the post-2010 biomass decline, with Model 2 estimating substantially lower absolute biomass in an area subject to boundary migration, warm-water intrusion, and elevated predation.

![Posterior median fishable biomass (dark orange) and individual posterior realizations (light orange) across N-ENS, S-ENS, and CFA 4X for *Model 1* (left, pre-fishery) and *Model 2* (right, continuous trace). Catchability-adjusted survey biomass indices are overlaid in gray (post-fishery from 2004 onward; pre-fishery prior to 2004). Green trajectories in *Model 2* show counterfactual unfished posterior realizations and their posterior mean (dark green).\label{figpredictions}](media/predictions.png){#figpredictions width=80%}

A structural distinction between the two formulations emerges in their zero-harvest projections. Because Model 1 lacks pre-recruit stage memory, it projects immediate biomass growth whenever $B_t < K$, even when pre-recruit year classes are absent. Model 2 increases fishable biomass only when moult influx from stage $M_2$ exceeds natural mortality. Consequently, in the absence of fishing, Model 2 projects a continued decline in CFA 4X, a modest increase in S-ENS, and a stronger recovery in N-ENS (Fig. \ref{figpredictions}).

Furthermore, Model 1 overestimates standing biomass in periods when strong adolescent cohorts suffer elevated pre-recruit mortality from predation or thermal stress before reaching legal size, biasing Model 1 fishing mortality estimates downward. Although the temporal patterns of instantaneous fishing mortality are concordant between models, Model 2 estimates consistently higher fishing mortality magnitudes across all three regions (Fig. \ref{figmort}).

![Instantaneous fishing mortality estimated from *Model 1* (left) and *Model 2* (right) across management areas. Temporal trends are concordant between models, whereas absolute magnitudes are higher in *Model 2*. The CFA 4X fishery was closed in 2018 due to low abundance and warm bottom-temperature anomalies.\label{figmort}](media/fishing_mortality.png){#figmort width="10.5 cm"}

Continuous-time integration in Model 2 resolves the intra-annual sawtooth cycle in which seasonal fishery extractions outpace slower moult-driven biomass regeneration (Fig. \ref{figpredictions}), demonstrating how shifts in survey or harvest timing induce temporal aliasing in discrete annual assessments. The relative fishery footprint (Fig. \ref{figfoot}) tracks the temporal trajectory of instantaneous fishing mortality on a bounded linear depletion scale $[0, 1]$. Since the mid-2000s, the fishery footprint has declined to moderate levels across all regions, remaining most stable in S-ENS. Maintaining a bounded fishery footprint buffers reproductive resilience, size-at-maturity, and benthic competitive dominance against acute oceanographic perturbations (\cite{Comeau_Conan_1992}; \cite{Choi_2011}; \cite{Choi_2022}).

![Posterior realizations and mean trajectories of the relative fishery footprint across N-ENS, S-ENS, and CFA 4X derived from *Model 2*.\label{figfoot}](media/footprint.png){#figfoot width=80% height=80%}

Posterior abundance trajectories for pre-recruit adolescent males ($M_2$) and mature females ($F$) are shown in Fig. \ref{figm2f}. While Model 2 captures the multi-year peaks and troughs across regions, residual phase offsets relative to the survey indices indicate that spatial migration (inshore-offshore and cross-boundary exchange) and time-varying predation by expanding groundfish populations such as Atlantic halibut (\cite{DFO_2021}) violate the closed, well-mixed regional compartment assumption (\cite{Choi_2011}).

![Posterior numerical abundance trajectories from *Model 2* for pre-recruit males $M_2$ (left) and mature females $F$ (right), overlaid with catchability-calibrated survey indices (gray).\label{figm2f}](media/m2_fem.png){#figm2f width="13.5 cm"}

\clearpage

# Conclusions

Most operational marine stock assessments rely on discrete annual difference equations structured by chronological age (\cite{Quinn_2003}). While aligned with annual management cycles, discrete annual aggregation averages over sub-annual harvest pulses and ontogenetic transitions, introducing temporal and spatial aliasing. The six-stage continuous delay differential framework developed here resolves sex-specific life-history delays, habitat-constrained crowding mortality, and intra-annual harvest timing within a Bayesian state-space architecture. It provides a non-stationary measure of harvest impact—the relative *fishery footprint*—and establishes a mechanistic baseline for incorporating spatial advection-diffusion and trophic predation couplings in subsequent work.

---

# Computational Workflow and Quarto Execution

The primary software components used to execute this assessment are:

- [Julia](https://julialang.org/)
- [Turing.jl](https://turing.ml/stable/)
- [SciML / DifferentialEquations.jl](https://docs.sciml.ai/Overview/stable/)
- `TethysPop.DelayDifferential`

## Data Preparation

Spatiotemporal CARSTM stage-specific abundance and habitat indices are generated via:

- [snowcrab_size_structured_dde_biomass_index_carstm.md](https://bitbucket.org/autocatalysis/model_fishery/scripts/snowcrab_size_structured_dde_biomass_index_carstm.md)

## Directory Configuration and Execution Options

```{julia}
#| eval: false 
#| output: false

using TethysPop
using TethysPop.DelayDifferential

# Core methods: load_dde_config, simulate_dde_system,
# bayesian_delay_differential_model, simulate_delay_difference,
# plot_state_variables, plot_fishery_predictions, plot_fishery_footprint

year_assessment = 2024
yrs = 2000:year_assessment  

model_variation = "size_structured_dde_normalized" 
aulab = "cfanorth"

outputs_dir = projectdir("outputs", string(year_assessment), model_variation)
mkpath(outputs_dir)
print("outputs_dir: ", outputs_dir, "\n\n")

res_fn = joinpath(outputs_dir, string("results_turing_", aulab, ".hdf5"))  
print("results file: ", res_fn)

fishery_data = load(projectdir("data", "biodyn_number_size_struct.RData"), convert = true)
```

## Posterior Sampling and Trajectory Extraction

```{julia}
#| eval: false 
#| output: false

PM, M, solver_params = size_structured_dde_data(yrs, aulab, fishery_data, model_variation)
 
Random.seed!(year_assessment)

rand(M)

res = sample(M, Turing.SMC(), 1000)

using Enzyme
res = sample(M, Turing.NUTS(; adtype = AutoEnzyme()), 100)
init_params, vns = init_params_extract(res) 

n_adapts, n_samples, n_chains = 3000, 5000, 4
target_acceptance_rate, max_depth, init_ϵ = 0.65, 7, 0.01
turing_sampler = Turing.NUTS(target_acceptance_rate; max_depth = max_depth, init_ϵ = init_ϵ)

res = sample(
    M, turing_sampler, MCMCThreads(), n_samples, n_chains;
    init_ϵ = init_ϵ, drop_warmup = true, progress = true, init_params = init_params
)

res_fn = joinpath(model_outdir, string("results_turing_", aulab, ".hdf5"))
@save res_fn res

m, num, bio, trace, trace_bio, trace_time = fishery_model_predictions(res) 
Fkt, FR, FM = fishery_model_mortality()

summary_fn = joinpath(model_outdir, string("results_turing_", aulab, "_summary.csv"))  
CSV.write(summary_fn, summarize(res), delim = ";")

bio_fn1 = joinpath(model_outdir, string("results_turing_", aulab, "_bio_fishing.csv"))  
CSV.write(bio_fn1, DataFrame(bio[:, :, 1], :auto), delim = ";")

bio_fn2 = joinpath(model_outdir, string("results_turing_", aulab, "_bio_nofishing.csv"))  
CSV.write(bio_fn2, DataFrame(bio[:, :, 2], :auto), delim = ";")

fm_fn = joinpath(model_outdir, string("results_turing_", aulab, "_fm.csv"))  
CSV.write(fm_fn, DataFrame(FM, :auto), delim = ";")

outformat = "png"

pl = fishery_model_plot(toplot = ("survey", "fishing", "nofishing", "trace"), alphav = 0.025)
savefig(pl, joinpath(model_outdir, string("plot_predictions_everything_", aulab, ".", outformat)))

pl = fishery_model_plot(toplot = ("trace", "survey"), alphav = 0.025)
savefig(pl, joinpath(model_outdir, string("plot_predictions_trace_", aulab, ".", outformat)))

pl = fishery_model_plot(toplot = ("survey", "fishing"))
savefig(pl, joinpath(model_outdir, string("plot_predictions_", aulab, ".", outformat)))

pl = fishery_model_plot(toplot = ("survey", "fishing", "nofishing"))
savefig(pl, joinpath(model_outdir, string("plot_predictions_full_", aulab, ".", outformat)))

pl = fishery_model_plot(toplot = "fishing_mortality")
savefig(pl, joinpath(model_outdir, string("plot_fishing_mortality_", aulab, ".", outformat)))

pl = fishery_model_plot(toplot = "harvest_control_rule", n_sample = 1000)
savefig(pl, joinpath(model_outdir, string("plot_hcr_", aulab, ".", outformat)))

pl = fishery_model_plot(toplot = "harvest_control_rule_footprint", n_sample = 1000)
pl = plot!(pl; ylim = (0, 1.0))
savefig(pl, joinpath(model_outdir, string("plot_hcr_footprint_", aulab, ".", outformat)))
    
pl = fishery_model_plot(toplot = "footprint")
pl = plot!(pl; ylim = (0, 1.0))
savefig(pl, joinpath(model_outdir, string("plot_footprint_", aulab, ".", outformat)))

pl = fishery_model_plot(toplot = "trace_footprint", alphav = 0.02)
pl = plot!(pl; ylim = (0, 1.0))
savefig(pl, joinpath(model_outdir, string("plot_footprint_trace_", aulab, ".", outformat)))

pl = fishery_model_plot(toplot = "fishing_mortality_vs_footprint")
pl = plot!(pl; ylim = (0, 1.0))
pl = plot!(pl; xlim = (0, 2.0))
savefig(pl, joinpath(model_outdir, string("plot_fishing_mortality_vs_footprint_", aulab, ".", outformat)))

for statevar in 1:6
    pl = fishery_model_plot(toplot = "number", si = statevar)
    savefig(pl, joinpath(model_outdir, string("plot_predictions_timeseries_", aulab, "_", statevar, ".", outformat)))
end

prior = sample(M, Prior(), 10000)
posterior = res

for vn in ("K[1]", "q1[1]", "q0[1]", "model_sd[1,1]", "b5[2]", "b6[2]", "d[1]", "d2[1]", "v[1]", "u0[1]")
    pl = plot_prior_posterior(vn, prior, posterior, bw = 0.04)
    save(joinpath(model_outdir, string("plot_prior_", vn, "_", aulab, ".", outformat)), pl)
end

status_quo_tac = [0.97875, 3.9729 + 3.37212, 0.055][ki]
for frac in (0.8, 0.9, 1.0, 1.1, 1.2)
    print("\nFraction: ", frac)
    Catch = status_quo_tac * frac 
    m, num, bio, trace, trace_bio, trace_time = project_with_constant_catch(
        res, 
        solver_params = solver_params, 
        PM = PM, 
        Catch = Catch, 
        ny_fishing_pattern = 5
    )
    Fkt, FR, FM = fishery_model_mortality() 
    
    pl = fishery_model_plot(
        toplot = ("trace_projections"), alphav = 0.025,
        time_range_predictions = (2002, year_assessment + 4)
    )
    savefig(pl, joinpath(model_outdir, string("plot_trace_projections_", aulab, "__", frac, "__.", outformat)))
    
    pl = fishery_model_plot(
        toplot = ("trace_footprint_projections"), alphav = 0.025,
        time_range_predictions = (2002, year_assessment + 4)
    )
    savefig(pl, joinpath(model_outdir, string("plot_trace_footprint_projections_", aulab, "__", frac, "__.", outformat)))
end
```

---

# Diagnostic Output Summaries

The R chunks below render regional diagnostic figures from the completed assessment outputs.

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

Fishable biomass index (t) estimated via CARSTM spatiotemporal conditional autoregressive modeling of snow crab survey densities. Vertical bars represent 95% Bayesian credible intervals; wider intervals in 2020 reflect imputation across an unsampled survey year.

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

Posterior mean pre-fishery fishable biomass (kt, dark orange) and posterior trajectory realizations (light orange) from Model 1. Survey biomass indices scaled by estimated catchability $q$ are shown in gray (post-fishery from 2004 onward; pre-fishery prior to 2004).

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
