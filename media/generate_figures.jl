# =============================================================================
# generate_figures.jl
#
# Demonstration figures for the TethysPop manuscript. Each panel exercises a
# public entry point from a different model family: discrete surplus production,
# stage-matrix demography, per-recruit analysis, delay-difference dynamics,
# empirical catch curves and depletion, and harvest control with MSE.
#
# Usage (from the TethysPop project root):
#     julia --project=. media/generate_figures.jl
#
# Plotting is provided by Plots.jl from the sibling TethysPlots environment,
# which is pushed onto LOAD_PATH before the plotting package is loaded.
# =============================================================================

ENV["GKSwstype"] = "100"  # Headless GR backend

plots_project = get(ENV, "TETHYSPLOTS_PROJECT",
                    joinpath(@__DIR__, "..", "..", "TethysPlots"))
isdir(plots_project) && push!(LOAD_PATH, abspath(plots_project))

using TethysPop
using TethysPop.StageMatrix
using TethysPop.PerRecruit
using Plots
using Random
using Statistics

const OUTDIR = @__DIR__
const RNG = MersenneTwister(20261207)

# -----------------------------------------------------------------------------
# Figure 1: discrete surplus production and equilibrium reference points
# -----------------------------------------------------------------------------

years = collect(2000:2024)
catches = fill(120.0, length(years))
sim = simulate_logistic_discrete(years, catches; r = 0.35, k = 2500.0,
                                 b0 = 1800.0, q = 0.8)
rp = logistic_msy_reference_points(0.35, 2500.0)

p1a = plot(years, sim.biomass, lw = 2.0, color = :navy, label = "Pre-fishery B",
           title = "(A) Biomass trajectory", xlabel = "Year", ylabel = "Biomass")
plot!(p1a, years, sim.biomass_post, lw = 1.6, ls = :dash, color = :dodgerblue,
      label = "Post-fishery B")
plot!(p1a, years, sim.survey_pred, lw = 1.4, marker = :circle, ms = 2.5,
      color = :darkorange, label = "Survey index")
plot!(p1a, years, sim.removals, lw = 1.2, ls = :dot, color = :crimson,
      label = "Removals")
hline!(p1a, [rp.bmsy], ls = :dashdot, color = :gray40, label = "B_MSY")

b_grid = range(0.0, 2500.0, length = 200)
production = 0.35 .* b_grid .* (1.0 .- b_grid ./ 2500.0)
p1b = plot(b_grid, production, lw = 2.0, color = :darkgreen, legend = false,
           title = "(B) Surplus production", xlabel = "Biomass B",
           ylabel = "S(B)")
vline!(p1b, [rp.bmsy], ls = :dash, color = :gray40)
scatter!(p1b, [rp.bmsy], [rp.msy], color = :crimson, ms = 6)
annotate!(p1b, rp.bmsy + 120, rp.msy,
          text("MSY = $(round(rp.msy, digits = 1))", 8))

savefig(plot(p1a, p1b, layout = (1, 2), size = (1050, 420)),
              joinpath(OUTDIR, "fig_surplus_production.png"))

# -----------------------------------------------------------------------------
# Figure 2: stage-classified matrix demography
# -----------------------------------------------------------------------------

stage_cfg = StageMatrixConfig(
    4,
    [0.0, 0.0, 2.0, 5.0],          # fertility
    [0.5, 0.6, 0.7, 0.8],          # survival
    [0.2, 0.2, 0.3, 0.5],          # retention
    [0.6, 0.6, 0.5, 0.2],          # transition
    [0.1, 0.5, 1.5, 3.0],          # stage weights
    [0.0, 0.2, 0.8, 1.0],          # maturity
    [0.2, 0.5, 1.0, 1.0],          # catchability
    [500.0, 300.0, 150.0, 80.0],   # initial abundance
    40
)
stage_res = project_stage_matrix(stage_cfg)
A = build_projection_matrix(stage_cfg)
ssd = stable_stage_distribution(A)

p2a = plot(0:stage_cfg.n_years, stage_res.abundance',
           lw = 2.0, title = "(A) Stage abundances (λ = $(round(stage_res.growth_rate, digits = 3)))",
           xlabel = "Time step", ylabel = "Abundance",
           label = ["Stage 1" "Stage 2" "Stage 3" "Stage 4"])
p2b = bar(1:4, ssd, color = :seagreen, legend = false,
          title = "(B) Stable stage distribution", xlabel = "Stage",
          ylabel = "Proportion", xticks = 1:4)
savefig(plot(p2a, p2b, layout = (1, 2), size = (1000, 400)),
              joinpath(OUTDIR, "fig_stage_matrix.png"))

# -----------------------------------------------------------------------------
# Figure 3: yield- and spawning-biomass-per-recruit
# -----------------------------------------------------------------------------

ages = collect(1:12)
lengths = 10.0 .+ 45.0 .* (1.0 .- exp.(-0.25 .* (ages .- 1)))
pr_cfg = PerRecruitConfig(
    ages,
    0.01 .* lengths .^ 3,
    1.0 ./ (1.0 .+ exp.(-0.8 .* (ages .- 4))),
    1.0 ./ (1.0 .+ exp.(-0.7 .* (ages .- 3))),
    fill(0.2, length(ages)),
    fill(0.5, length(ages)),
    0.3
)

f_grid = range(0.0, 2.5, length = 120)
ypr = [yield_per_recruit(pr_cfg, f) for f in f_grid]
spr = [100.0 * spawn_biomass_per_recruit(pr_cfg, f) /
       spawn_biomass_per_recruit(pr_cfg, 0.0) for f in f_grid]
f40 = f_percent_spawning(pr_cfg, 40.0)
fmax = f_msy_proxy(pr_cfg)

p3a = plot(f_grid, ypr, lw = 2.0, color = :navy, legend = false,
           title = "(A) Yield per recruit", xlabel = "F multiplier",
           ylabel = "YPR")
vline!(p3a, [fmax], ls = :dash, color = :crimson)
annotate!(p3a, fmax + 0.05, maximum(ypr) * 0.9,
          text("F_max = $(round(fmax, digits = 2))", 8))

p3b = plot(f_grid, spr, lw = 2.0, color = :darkgreen, legend = false,
           title = "(B) Spawning potential ratio", xlabel = "F multiplier",
           ylabel = "SPR (%)")
hline!(p3b, [40.0], ls = :dash, color = :gray40)
vline!(p3b, [f40], ls = :dash, color = :crimson)
annotate!(p3b, f40 + 0.05, 55.0,
          text("F_40 = $(round(f40, digits = 2))", 8))

savefig(plot(p3a, p3b, layout = (1, 2), size = (1000, 400)),
              joinpath(OUTDIR, "fig_per_recruit.png"))

# -----------------------------------------------------------------------------
# Figure 4: Deriso-Schnute delay-difference dynamics
# -----------------------------------------------------------------------------

dd_cfg = DelayDifferenceConfig(exp(-0.2), 0.36, 0.8, 1.0)
dd_years = collect(2000:2030)
dd_catch = fill(45.0, length(dd_years))
dd_recruits = 120.0 .* exp.(-0.03 .* (0:length(dd_years)-1)) .*
              (1.0 .+ 0.15 .* sin.(2 .* π .* (0:length(dd_years)-1) ./ 6.0))
dd_res = simulate_delay_difference(dd_years, dd_catch, dd_recruits, dd_cfg;
                                  b0 = 600.0)

p4a = plot(dd_years, dd_res.biomass, lw = 2.0, color = :navy,
           label = "Biomass B", title = "(A) Fishable biomass and catch",
           xlabel = "Year", ylabel = "Biomass")
plot!(p4a, dd_years, dd_res.catches_biomass, lw = 1.4, ls = :dash,
      color = :crimson, label = "Catch")
p4b = plot(dd_years, dd_res.numbers, lw = 2.0, color = :seagreen,
           label = "Numbers N", title = "(B) Numbers and recruitment",
           xlabel = "Year", ylabel = "Numbers")
plot!(p4b, dd_years, dd_res.recruits, lw = 1.4, ls = :dot,
      color = :darkorange, label = "Recruits")
savefig(plot(p4a, p4b, layout = (1, 2), size = (1000, 400)),
              joinpath(OUTDIR, "fig_delay_difference.png"))

# -----------------------------------------------------------------------------
# Figure 5: catch curve and Chapman-Robson survival
# -----------------------------------------------------------------------------

cc_ages = collect(3:15)
cc_catches = 800.0 .* exp.(-0.42 .* (cc_ages .- 3)) .* (1.0 .+ 0.18 .* randn(RNG, length(cc_ages)))
cc_catches = max.(cc_catches, 1.0)
cr = chapman_robson(cc_ages, cc_catches; recruitment_age = 3)
cc = catch_curve_linear(cc_ages, cc_catches; recruitment_age = 3)

p5 = scatter(cc_ages, log.(cc_catches), color = :navy, ms = 4,
             label = "Observed", title = "Catch curve (Z = $(round(cc.z, digits = 3)), S = $(round(cr.s, digits = 3)))",
             xlabel = "Age", ylabel = "log(Catch)")
plot!(p5, cc.ages_fitted, cc.intercept .- cc.z .* cc.ages_fitted,
      lw = 2.0, color = :crimson, label = "Fitted")
savefig(p5, joinpath(OUTDIR, "fig_catch_curve.png"))

# -----------------------------------------------------------------------------
# Figure 6: Leslie depletion estimator
# -----------------------------------------------------------------------------

function depletion_series(n0, q, effort)
    n = n0
    out = Float64[]
    for e in effort
        c = n * q * e
        push!(out, c)
        n -= c
    end
    return out
end

q_true = 0.01
effort = [20.0, 18.0, 16.0, 15.0, 13.0, 12.0, 10.0]
dep_catch = depletion_series(1000.0, q_true, effort)
les = leslie_depletion(dep_catch, effort)

p6 = scatter(les.cum_catch, les.cpue, color = :navy, ms = 5,
             label = "CPUE", title = "Leslie depletion (N₀ = $(round(les.n0, digits = 1)), q = $(round(les.q, digits = 4)))",
             xlabel = "Cumulative catch K", ylabel = "CPUE")
plot!(p6, les.cum_catch, les.n0 * les.q .- les.q .* les.cum_catch,
      lw = 2.0, color = :crimson, label = "Fit")
savefig(p6, joinpath(OUTDIR, "fig_depletion.png"))

# -----------------------------------------------------------------------------
# Figure 7: harvest control rule and MSE closed loop
# -----------------------------------------------------------------------------

hcr = HockeyStickHCR(1000.0, 2500.0, 0.05, 0.30)
ssb_grid = range(0.0, 3500.0, length = 250)
f_hcr = [eval_hcr(hcr, b) for b in ssb_grid]

p7a = plot(ssb_grid, f_hcr, lw = 2.2, color = :navy, legend = false,
           title = "(A) Hockey-stick HCR", xlabel = "SSB", ylabel = "F")
vline!(p7a, [hcr.blim, hcr.bpa], ls = :dash, color = :gray40)
annotate!(p7a, hcr.blim + 60, 0.27, text("B_lim", 8))
annotate!(p7a, hcr.bpa + 60, 0.27, text("B_pa", 8))

mse = simulate_mse(2020:2045, hcr; rng = MersenneTwister(7), r = 0.35,
                   k = 3000.0, b0 = 2400.0, obs_cv = 0.12, proc_cv = 0.06)
p7b = plot(mse.years, mse.true_biomass, lw = 2.0, color = :navy,
           label = "True B", title = "(B) Closed-loop MSE",
           xlabel = "Year", ylabel = "Biomass / catch")
plot!(p7b, mse.years, mse.observed_biomass, lw = 1.2, ls = :dash,
      color = :dodgerblue, label = "Observed B")
plot!(p7b, mse.years, mse.catches, lw = 1.4, ls = :dot,
      color = :crimson, label = "Catch")
hline!(p7b, [hcr.blim], ls = :dashdot, color = :gray40, label = "B_lim")

savefig(plot(p7a, p7b, layout = (1, 2), size = (1050, 420)),
              joinpath(OUTDIR, "fig_hcr_mse.png"))

println("Wrote TethysPop demonstration figures to ", OUTDIR)
