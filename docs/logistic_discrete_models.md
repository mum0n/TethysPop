# Logistic Discrete Models

## Phenomenological Representation

Macroscopic representations of population dynamics often aggregate internal demographic degrees of freedom—age structure, somatic growth, maturation, and spatial heterogeneity—into a single extensive state variable such as total numerical abundance $N$ or standing biomass $B$ (Verhulst 1845; McKendrick and Pai 1912; Pearl and Reed 1920; Lotka 1925; Bacaër 2011). This phenomenological perspective summarizes net population turnover using two parameters: an intrinsic specific growth rate $r$ [$\mathrm{time}^{-1}$] governing low-density exponential expansion, and an upper asymptotic carrying capacity $K$ [abundance or mass] representing aggregate environmental and resource constraints.

Verhulst (1845) formulated the continuous logistic equation to describe human demographic trajectories by bounding Malthusian exponential growth with a quadratic self-limiting loss term. McKendrick and Pai (1912) subsequently applied the same functional form to microbial batch cultures, and Pearl and Reed (1920) and Lotka (1925) generalized its use in demography and theoretical ecology (Beverton and Holt 1957; Pianka 1970; Bohner and Chieochan 2013).

## Taylor Series Expansion Around Equilibrium

Lotka (1925) established a formal dynamical justification for the logistic equation by expanding an arbitrary autonomous population growth law $\dot{N} = G(N)$ as a Maclaurin series around the extinction state $N = 0$ (where $G(0) = 0$ in a closed population):

$$\frac{dN}{dt} = G'(0) N + \frac{1}{2} G''(0) N^2 + \mathcal{O}(N^3).$$

Identifying the linear specific growth rate as $r = G'(0) > 0$ and the leading self-damping coefficient as $-\frac{1}{2} G''(0) = r K^{-1} > 0$, truncation at second order yields the canonical logistic differential equation:

$$\frac{dN}{dt} = r N \left(1 - \frac{N}{K}\right) + \mathcal{O}(N^3).$$

## Linear Per-Capita Vital Rates

Pianka (1970) derived the same quadratic form by assuming that per-capita birth rate $\beta(N) = \beta_0 - e N$ and per-capita death rate $\delta(N) = \delta_0 + f N$ vary linearly with population density ($e, f \ge 0$). At stationary equilibrium $N = K$, per-capita births balance deaths ($\beta(K) = \delta(K)$):

$$\beta_0 - e K = \delta_0 + f K \implies r_0 = \beta_0 - \delta_0 = (e + f) K.$$

Away from equilibrium, the net rate of population change is:

$$\frac{dN}{dt} = \left[\beta(N) - \delta(N)\right] N = \left[(\beta_0 - \delta_0) - (e + f) N\right] N = r_0 N \left(1 - \frac{N}{K}\right).$$

## Exact Discretization and the Beverton-Holt Recurrence

In discrete time, the sigmoid Beverton-Holt recurrence relation constitutes the exact analytical discrete counterpart to the continuous logistic differential equation (Beverton and Holt 1957; Bohner and Chieochan 2013):

$$n_{t+1} = \frac{\nu K_t n_t}{K_t + (\nu - 1) n_t},$$

for time-varying carrying capacity $K_t > 0$, per-step proliferation factor $\nu > 1$, and abundance $n_t > 0$. Defining $r = (\nu - 1) / \nu$ so that $\nu = (1 - r)^{-1}$, algebraic inversion for $\Delta n_t = n_{t+1} - n_t$ gives:

$$\Delta n_t = \frac{r n_{t+1} (K_t - n_{t+1})}{K_t - r n_{t+1}} = r n_{t+1} \left(1 - \frac{n_t}{K_t}\right).$$

In the continuous limit as the step interval vanishes ($\Delta t \to 0$), this difference equation converges directly to the logistic differential equation $\dot{n} = r n (1 - n / K_t)$.

## Forward Euler Discretization and the Logistic Map

Whereas the Beverton-Holt rational recurrence preserves monotonicity and positivity for any step size, applying an explicit forward Euler discretization to the continuous logistic equation:

$$\frac{dZ}{dt} = r Z \left(1 - \frac{Z}{K}\right)$$

introduces finite-step truncation artifacts. Normalizing abundance to the non-dimensional depletion variable $z = Z / K$ gives $\dot{z} = r z (1 - z)$. Over a finite step $\Delta \tau = \tau_{t+1} - \tau_t$, forward Euler integration yields:

$$z_{t+1} = z_t + \Delta \tau \, r z_t (1 - z_t) = (1 + \Delta \tau \, r) z_t - \Delta \tau \, r z_t^2.$$

Under the linear rescaling $\rho = 1 + \Delta \tau \, r$ and $n_t = (\Delta \tau \, r / \rho) z_t$, this recurrence reduces to the quadratic logistic map:

$$n_{t+1} = \rho n_t (1 - n_t).$$

Because forward Euler extrapolates the instantaneous tangent slope across the full interval $\Delta \tau$, large time steps ($\Delta \tau = 1\;\mathrm{yr}$) violate the infinitesimal step assumption whenever $r \Delta \tau$ is appreciable, inducing numerical overshooting, period-doubling oscillations, or negative state excursions if $z_t > 1 + (r \Delta \tau)^{-1}$.

## Macroscopic Surplus Production in Fisheries

In fisheries stock assessment, the logistic model is applied to aggregate standing biomass $B_t$ as a macroscopic mass-balance representation (Schaefer 1954). Over an annual interval, standing biomass satisfies conservation of mass:

$$B_{t+1} = B_t + R_t + G_t - M_t - C_t,$$

where $R_t$ is biomass recruitment, $G_t$ is somatic tissue growth, $M_t$ is natural mortality loss, and $C_t$ is fishery harvest removal. Combining recruitment, somatic growth, and natural mortality into a single net production function $S(B_t) = R_t + G_t - M_t$ (while leaving metabolic respiration and boundary migration implicit) yields:

$$B_{t+1} = B_t + S(B_t) - C_t.$$

Here $S(B_t)$ defines surplus production: the net biomass increment that can be harvested during interval $[t, t+1]$ while maintaining standing biomass invariant ($B_{t+1} = B_t$). Common empirical parameterizations of $S(B)$ include:

- Schaefer (1954) symmetric quadratic form: $S(B) = r B \left(1 - \dfrac{B}{K}\right)$
- Fox (1970) Gompertz logarithmic form: $S(B) = r B \left(1 - \dfrac{\log B}{\log K}\right)$
- Pella and Tomlinson (1969) generalized skewed form: $S(B) = \dfrac{r B}{p} \left[1 - \left(\dfrac{B}{K}\right)^p\right]$

The Pella-Tomlinson function reduces to the Schaefer form at $p = 1$ and converges to the Fox form in the limit $p \to 0$.

## Parameter Inference

Parameter estimation for surplus production models has historically proceeded through three formulations:

- Equilibrium yield-effort regression, which equates annual catch $C_t$ directly to stationary surplus production $S(B_t)$ and introduces systematic upward bias during transient stock depletion.
- Process-error regression (Schnute 1977), which linearizes log index ratios against average CPUE and effort ($\log(I_{t+1} / I_t) = r - \frac{r}{qK}\frac{I_t + I_{t+1}}{2} - q \frac{C_t}{I_t}$) but exhibits high variance under measurement noise.
- Observation-error and state-space formulations (Hilborn and Walters 1992; Meyer and Millar 1999;Polacheck et al. 1993), which separate latent biological transitions from survey observation error ($I_t \sim \mathrm{LogNormal}(\log(q B_t), \sigma_o^2)$).

In `TethysPop.BiomassDynamics`, deterministic forward simulation and Bayesian state-space inference are implemented directly in Julia, with diagnostic visualization provided by `plot_state_variables` and `plot_fishery_predictions`:

```{julia}
using TethysPop
using TethysPop.BiomassDynamics

# Simulate forward discrete logistic dynamics
years = collect(2000:2024)
catches = fill(150.0, length(years))
sim = simulate_logistic_discrete(years, catches; r = 0.35, k = 2500.0, b0 = 1800.0, q = 1.0)

# Diagnostic trajectory visualization
plot_state_variables(sim)
```

### References

- Bacaër, N. 2011. Verhulst and the logistic equation (1838). In *A Short History of Mathematical Population Dynamics*, pp. 35–39. Springer, London.
- Bertalanffy, L. von. 1950. The theory of open systems in physics and biology. *Science* 111: 23–29.
- Beverton, R.J.H., and Holt, S.J. 1957. *On the Dynamics of Exploited Fish Populations*. Fishery Investigations Series II, Vol. 19. Ministry of Agriculture, Fisheries and Food, London.
- Bohner, M., and Chieochan, R. 2013. The Beverton-Holt $q$-difference equation. *J. Biol. Dyn.* 7: 86–95.
- Bolker, B.M. 2008. *Ecological Models and Data in R*. Princeton University Press, Princeton.
- Fox, W.W. 1970. An exponential surplus-yield model for optimizing exploited fish populations. *Trans. Am. Fish. Soc.* 99: 80–88.
- Hilborn, R., and Walters, C.J. 1992. *Quantitative Fisheries Stock Assessment: Choice, Dynamics and Uncertainty*. Chapman and Hall, New York.
- Lotka, A.J. 1920. Analytical note on certain rhythmic relations in organic systems. *Proc. Natl. Acad. Sci. U.S.A.* 6: 410–415.
- Lotka, A.J. 1925. *Elements of Physical Biology*. Williams and Wilkins, Baltimore.
- McKendrick, A.G., and Pai, M.K. 1912. The rate of multiplication of micro-organisms: a mathematical study. *Proc. R. Soc. Edinb.* 31: 649–655.
- Meyer, R., and Millar, R.B. 1999. BUGS in Bayesian stock assessments. *Can. J. Fish. Aquat. Sci.* 56: 1078–1086.
- Pearl, R., and Reed, L.J. 1920. On the rate of growth of the population of the United States since 1790 and its mathematical representation. *Proc. Natl. Acad. Sci. U.S.A.* 6: 275–288.
- Pella, J.J., and Tomlinson, P.K. 1969. A generalized stock production model. *Bull. Inter-Am. Trop. Tuna Comm.* 13: 419–496.
- Pianka, E.R. 1970. On $r$- and $K$-selection. *Am. Nat.* 104: 592–597.
- Polacheck, T., Hilborn, R., and Punt, A.E. 1993. Fitting surplus production models: comparing methods and measuring uncertainty. *Can. J. Fish. Aquat. Sci.* 50: 2597–2607.
- Quinn, T.J. 2003. Ruminations on the development and future of population dynamics models in fisheries. *Nat. Resour. Model.* 16: 341–392.
- Schaefer, M.B. 1954. Some aspects of the dynamics of populations important to the management of the commercial marine fisheries. *Bull. Inter-Am. Trop. Tuna Comm.* 1: 27–56.
- Schnute, J. 1977. Improved estimates from the Schaefer production model: theoretical considerations. *J. Fish. Res. Board Can.* 34: 583–603.
- Verhulst, P.F. 1845. Recherches mathématiques sur la loi d'accroissement de la population. *Nouv. Mém. Acad. R. Sci. Belles-Lett. Brux.* 18: 1–41.
- Wangersky, P.J. 1978. Lotka-Volterra population models. *Annu. Rev. Ecol. Syst.* 9: 189–218.
