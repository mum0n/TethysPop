# ------------------------------------------------------------------------------------
# Baranov catch equation solver and equilibrium / MSY reference points calculations.
# ------------------------------------------------------------------------------------

"""
    solve_baranov_f(ct, m, V, na, wa; tol = 1e-10, max_iter = 100, f_lower = 1e-15, f_upper = 5.0) -> Vector{Float64}

Solves the multi-gear Baranov catch equation for instantaneous fishing mortalities `ft`
given:
- `ct`: observed catch by gear (in weight)
- `m`: instantaneous natural mortality rate
- `V`: gear-specific selectivity matrix (`ngear x nages`)
- `na`: numbers at age at the start of the year
- `wa`: mean weight-at-age
- `tol`: convergence tolerance on `norm(C_model - C_obs)`
- `max_iter`: iteration limit, passed to the shared Newton solver
- `f_lower`, `f_upper`: admissible box for each gear's fishing mortality

Newton's method is run by [`Solvers.solve_newton_vector`](@ref), the single Newton
implementation in the package, using the analytic Jacobian evaluated below. The residual
and its Jacobian are computed at the same `ft`, so there is no separate convergence loop
at this call site.
"""
function solve_baranov_f(ct::AbstractVector{<:Real}, m::Real, V::AbstractMatrix{<:Real},
                         na::AbstractVector{<:Real}, wa::AbstractVector{<:Real};
                         tol::Real = 1.0e-10, max_iter::Integer = 100,
                         f_lower::Real = 1.0e-15, f_upper::Real = 5.0)
    ng = length(ct)
    na_len = length(na)
    ba = na .* wa

    # Catch and Jacobian of the model catch with respect to the per-gear F vector.
    function catch_and_jacobian(ft::AbstractVector{<:Real})
        F_gear = [ft[i] .* V[i, :] for i in 1:ng]
        Z = fill(Float64(m), na_len)
        for i in 1:ng
            Z .+= F_gear[i]
        end
        sa = exp.(-Z)
        oa = 1.0 .- sa

        chat = zeros(Float64, ng)
        J = zeros(Float64, ng, ng)
        for i in 1:ng
            for j in 1:ng
                if i == j
                    k1 = ba .* (V[i, :] ./ Z)
                    k2 = k1 .* V[i, :]
                    k3 = k2 ./ Z
                    J[i, j] = -sum(k1 .* oa) - ft[i] * sum(k2 .* sa) + ft[i] * sum(k3 .* oa)
                    chat[i] = ft[i] * sum(k1 .* oa)
                else
                    t1 = (ft[i] .* ba .* V[i, :]) ./ Z
                    t2 = t1 .* V[j, :]
                    t3 = t2 ./ Z
                    J[i, j] = -sum(t2 .* sa) + sum(t3 .* oa)
                end
            end
        end
        return chat, J
    end

    residual(ft::AbstractVector) = ct .- first(catch_and_jacobian(ft))
    jacobian(ft::AbstractVector) = last(catch_and_jacobian(ft))

    # Initial guess: split the total catch over gears in proportion to their observed
    # catch, on vulnerable biomass.
    bt = sum(na .* exp(-0.5 * m) .* wa) + 1.0e-10
    ft0 = collect(Float64(ct[i]) / bt for i in 1:ng)
    ft0 = clamp.(ft0, f_lower, f_upper)

    return Solvers.solve_newton_vector(residual, jacobian, ft0;
                                       tol = tol, max_iter = max_iter,
                                       lower = fill(f_lower, ng),
                                       upper = fill(f_upper, ng))
end

"""
    MSYEquilibrium

Container for equilibrium and reference point quantities. All vectors are per gear.

# Fields
- `bo::Float64`: unfished (virgin) spawning biomass ``B_0``
- `bmsy::Float64`: spawning biomass expected to produce MSY
- `fmsy::Vector{Float64}`: fishing mortality resulting in MSY
- `fall::Vector{Float64}`: fishing mortality rescaled to the historical catch allocation
- `msy::Vector{Float64}`: Maximum Sustainable Yield as a fleet-wise vector
- `umsy::Float64`: exploitation rate at MSY
- `spr_msy::Float64`: spawning potential ratio at MSY
- `re::Float64`: equilibrium recruitment at MSY
- `be::Float64`: unfished spawning biomass at the MSY recruitment level, `re·φ_e`
"""
struct MSYEquilibrium
    bo::Float64
    bmsy::Float64
    fmsy::Vector{Float64}
    fall::Vector{Float64}
    msy::Vector{Float64}
    umsy::Float64
    spr_msy::Float64
    re::Float64
    be::Float64
end

function _equilibrium_primal(fe::AbstractVector{<:Real}, ro::Real, h::Real, m::Real,
                             spawn_frac::Real, wa::AbstractVector{<:Real},
                             fa::AbstractVector{<:Real}, V::AbstractMatrix{<:Real},
                             rec_type::Integer)
    T = promote_type(eltype(fe), Float64)
    nage = length(wa)
    ngear = size(V, 1)

    za = fill(T(m), nage)
    for k in 1:ngear
        za .+= fe[k] .* V[k, :]
    end
    sa = exp.(-za)
    psa = exp.(-(spawn_frac .* za))
    oa = one(T) .- sa

    lz = Vector{T}(undef, nage)
    lw = Vector{T}(undef, nage)
    lz[1] = one(T)
    lw[1] = psa[1]
    for j in 2:nage
        lz[j] = lz[j - 1] * sa[j - 1]
        if j == nage
            lz[j] /= oa[j]
        end
        lw[j] = lz[j] * psa[j]
    end

    # Unfished eggs per recruit
    lx0 = Vector{Float64}(undef, nage)
    for i in 1:nage
        lx0[i] = exp(-m * (i - 1) - spawn_frac * m)
        if i == nage
            lx0[i] /= (1.0 - exp(-m))
        end
    end
    phie = sum(lx0 .* fa)
    bo = ro * phie
    phif = sum(lw .* fa)

    kappa = recruitment_kappa(h, rec_type)
    re = if rec_type == 1
        ro * (kappa - phie / phif) / (kappa - 1.0)
    elseif rec_type == 2
        # Equilibrium of R = s0 S exp(-βS): 1 = κ·SPR·exp(-R·SPR·log κ / R0),
        # so R = R0·log(κ·SPR)/(SPR·log κ). The earlier form omitted 1/SPR.
        spr = phif / phie
        ro * log(kappa * spr) / (spr * log(kappa))
    else
        error("Unknown recruitment model $rec_type.")
    end

    phiq = Vector{T}(undef, ngear)
    for k in 1:ngear
        qa_k = (V[k, :] .* wa .* oa) ./ za
        phiq[k] = sum(lz .* qa_k)
    end
    ye = re .* (fe .* phiq)

    return (
        bo = bo, phie = phie, phif = phif, phiq = phiq,
        re = re, ye = ye, be = re * phif, bi = re * sum(lz .* fa),
        spr = phif / phie
    )
end

"""
    calc_equilibrium_point(fe, ro, h, m, spawn_frac, wa, fa, V; rec_type = 1) -> NamedTuple

Compute equilibrium recruitment, yield, spawning biomass, and exact total-yield
gradient (`dye`) and Hessian (`d2ye`) via `ForwardDiff` for fishing mortalities `fe`
across gears under Beverton–Holt (`rec_type = 1`) or Ricker (`rec_type = 2`) recruitment.
"""
function calc_equilibrium_point(fe::AbstractVector{<:Real}, ro::Real, h::Real, m::Real,
                                spawn_frac::Real, wa::AbstractVector{<:Real},
                                fa::AbstractVector{<:Real}, V::AbstractMatrix{<:Real};
                                rec_type::Integer = 1)
    f_vec = collect(Float64, fe)
    primal = _equilibrium_primal(f_vec, ro, h, m, spawn_frac, wa, fa, V, rec_type)
    tot_yield(f) = sum(_equilibrium_primal(f, ro, h, m, spawn_frac, wa, fa, V, rec_type).ye)
    dye = ForwardDiff.gradient(tot_yield, f_vec)
    d2ye = ForwardDiff.hessian(tot_yield, f_vec)

    return (
        bo = primal.bo, phie = primal.phie, re = primal.re, ye = primal.ye,
        be = primal.be, bi = primal.bi, spr = primal.spr,
        dye = dye, d2ye = d2ye, phiq = primal.phiq
    )
end

"""
    calc_reference_points(model, mort, log_sel, theta = model.x0[model.layout.theta.range]) -> MSYEquilibrium

Compute MSY-based reference points (Bo, Bmsy, Fmsy, Umsy) using Newton-Raphson
optimization over steady-state yield equilibrium equations. Evaluates
equilibrium recruitment, yield, and spawning biomass at leading parameters `theta`.
"""
function calc_reference_points(m::StockModel, mort, log_sel, theta::AbstractVector = m.x0[m.layout.theta.range])
    nfleet = length(m.ifleet)
    if nfleet == 0
        error("calc_reference_points requires at least one fishing gear with positive allocation.")
    end

    V = zeros(Float64, nfleet, m.nages)
    ak = zeros(Float64, nfleet)
    for (k, j) in enumerate(m.ifleet)
        V[k, :] .= exp.(log_sel[j][end, :])
        ak[k] = m.data.allocation[j]
    end
    ak ./= sum(ak)

    ro = exp(theta[1])
    h = theta[2]
    m_val = mort.m_bar
    spawn_frac = m.control.misc.spawn_fraction
    rec_type = m.control.misc.rec_type
    wa = m.avg_wt
    fa = m.avg_fec

    # Unconstrained Fmsy: solve the equilibrium yield gradient condition dYe = 0
    # using the shared Newton-Raphson vector solver.
    f_lower_msy = 1.0e-5
    f_upper_msy = 300.0
    # 1e-8, not 1e-9: the equilibrium yield gradient is a sum of O(1) terms with
    # cancellation, and its double-precision floor is ~1e-9. The silverhake fit
    # stalled at 1.9e-9 after 300 iterations, i.e. converged to machine precision.
    tol_msy = 1.0e-8
    max_iter_msy = 300

    function msy_residual(f::AbstractVector{<:Real})
        eq = calc_equilibrium_point(f, ro, h, m_val, spawn_frac, wa, fa, V; rec_type = rec_type)
        return eq.dye
    end

    function msy_jacobian(f::AbstractVector{<:Real})
        eq = calc_equilibrium_point(f, ro, h, m_val, spawn_frac, wa, fa, V; rec_type = rec_type)
        return eq.d2ye
    end

    fmsy0 = fill(0.6 * m_val, nfleet)
    fe = Solvers.solve_newton_vector(
        msy_residual, msy_jacobian, fmsy0;
        tol = tol_msy, max_iter = max_iter_msy,
        lower = fill(f_lower_msy, nfleet),
        upper = fill(f_upper_msy, nfleet))
    fmsy = copy(fe)
    eq_msy = calc_equilibrium_point(fmsy, ro, h, m_val, spawn_frac, wa, fa, V; rec_type = rec_type)

    # Allocated Fall (respecting gear allocation ak): solve the scalar condition
    # d(sum Ye)/dF_bar == 0 with gear allocation re-imposed at each iteration.
    fbar = 0.6 * m_val
    fall = fbar .* ak
    for _ in 1:max_iter_msy
        eq1 = calc_equilibrium_point(fbar .* ak, ro, h, m_val, spawn_frac, wa, fa, V; rec_type = rec_type)
        tot_ye = sum(eq1.ye)
        lambda = ak ./ ((tot_ye > 0 ? eq1.ye ./ tot_ye : ak) .+ 1e-15)

        fk = fbar .* lambda
        eq2 = calc_equilibrium_point(fk, ro, h, m_val, spawn_frac, wa, fa, V; rec_type = rec_type)
        dYe = sum(eq2.dye)
        d2Ye = dot(lambda, eq2.d2ye, lambda)

        if abs(dYe) < tol_msy
            fall = fk
            break
        end

        step = dYe / d2Ye
        fbar -= step
        if (f_lower_msy - fbar) * (fbar - f_upper_msy) < 0.0
            fbar += 0.98 * step
        end
        fall = fbar .* lambda
    end

    umsy = sum(eq_msy.ye) / (eq_msy.be + 1e-15)

    return MSYEquilibrium(
        eq_msy.bo, eq_msy.be, fmsy, fall, eq_msy.ye,
        # `be` is the unfished spawning biomass at the MSY recruitment level;
        # it used to receive `eq_msy.be` again, making it equal to `bmsy`.
        umsy, eq_msy.spr, eq_msy.re, eq_msy.re * eq_msy.phie
    )
end
