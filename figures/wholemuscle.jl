# Regenerates figure8.png: whole-muscle force from 100 motor units carrying the
# calcium-stimulated apoptosis cycle, in control and under OXPHOS inhibition.
#
#     julia -t auto --project=figures figures/wholemuscle.jl
#
# Unit i of 100 is one fiber (Eq. 17) whose diameter runs from 24.8 to 40.6 µm
# and innervation number from 21 to 841 fibers along the ramp of Eq. 18, driven
# by 40 Hz pulses of 150 + 2.5·(i − 1) nA from 25 ms to 2 s, with SR calcium
# starting at 2000 µM and no attached crossbridges. Runs last 2.3 s, so the
# train is followed by 300 ms of rest, and are integrated in 25 ms chunks, so
# a unit that leaves the model's domain keeps its history up to that point.
# A unit leaves the domain when its terminal matrix NADH reaches the pyridine
# pool, beyond which NAD+ is negative, or when a chunk fails to integrate at
# both tolerances. The second, tighter attempt separates the two: a trial step
# at a stimulus edge can put terminal calcium a hair below zero inside the
# calcium reversal potential, which a smaller step does not.
#
# Fiber loss follows the published procedure: the steady-state myoplasmic
# calcium of each unit — its between-stimulus minimum over the last stimulus
# period it reached — is held constant as the input to the apoptosis cycle,
# and the unit is lost if caspase settles at 1 against the unit's threshold
# BCL2_mit. Thresholds are drawn from N(0.1, 0.03), one per unit, and each set
# of 100 is reused across conditions. Fiber loss and the force without lost
# units are the mean over 1000 such sets, with the spread between sets.

include(joinpath(@__DIR__, "make.jl"))   # state, axis helpers, colors

using Random: MersenneTwister, randn
using Statistics: mean, median, quantile, std
using Printf

const N_UNITS = 100
const TEND = 2300.0
const TRAIN = 2000.0                     # the train ends here; the rest is unstimulated
const CHUNK = 25.0
const SHOWN = 1000.0                     # the window Figure 8 plots
const LEVELS = (ETC = 0.1, F1F0 = 0.25, ANT = 0.25)  # F1F0 and ANT cannot go lower: see README
const TARGETS = (ETC = :k_ETC, F1F0 = :V_F1F0, ANT = :V_ANT)

diameter(i) = motor_unit_ramp(i, 24.8, 40.6; n = N_UNITS)          # µm
innervation(i) = motor_unit_ramp(i, 21.0, 841.0; n = N_UNITS)      # fibers per unit
amplitude(i) = 150.0 + 2.5 * (i - 1)                               # nA

const N_DRAWS = 1000
const BCL2 = 0.1 .+ 0.03 .* randn(MersenneTwister(2022), N_UNITS, N_DRAWS)   # one column per set of thresholds

inhibited(target::Symbol, fraction) =
    Mitochondria(; (target => fraction * getfield(Mitochondria(), target),)...)

function run_unit(i, mito)
    p = FiberParameters(anatomy = Anatomy{Float64}(r = diameter(i) / 2 * 1e-4), mitochondria = mito)
    stimulus = Stimulus(frequency = 40.0, amplitude = amplitude(i), start = 25.0, stop = TRAIN)
    model = FiberWithApoptosis(FiberModel(p, stimulus), Apoptosis())
    x = initial_state(model)
    x[stateindex(:CaSR_t)] = 2000.0
    x[stateindex(:CaSR)] = 2000.0
    x[stateindex(:A2)] = 0.0
    t = Float64[]; A2 = Float64[]; CASP = Float64[]; Cai = Float64[]
    t0, tfail = 0.0, Inf
    while t0 < TEND
        attempt(tol) = try
            solve(ODEProblem(rhs!, x, (t0, t0 + CHUNK), model), FBDF(); reltol = tol, abstol = tol,
                  tstops = edge_times(stimulus, (t0, t0 + CHUNK)), saveat = t0:1.0:t0 + CHUNK)
        catch
            nothing
        end
        sol = attempt(1e-8)
        sol === nothing && (sol = attempt(1e-10))
        if sol === nothing
            tfail = t0
            break
        end
        if any(u -> u[stateindex(:NADHm_t)] >= mito.NADm_tot, sol.u)
            tfail = t0
            break
        end
        keep = t0 == 0 ? (1:length(sol.t)) : (2:length(sol.t))
        append!(t, sol.t[keep])
        append!(A2, state(sol, :A2)[keep])
        append!(CASP, [u[apoptosis_index(:CASP)] for u in sol.u[keep]])
        append!(Cai, state(sol, :Cai)[keep])
        x = sol.u[end]
        t0 += CHUNK
    end
    return (; t, A2, CASP, Cai, tfail)
end

function run_condition(name, mito)
    units = Vector{Any}(undef, N_UNITS)
    elapsed = @elapsed Threads.@threads for i in 1:N_UNITS
        units[i] = run_unit(i, mito)
    end
    @info "condition" name elapsed
    return units
end

conditions = (
    control = run_condition(:control, Mitochondria()),
    ETC = run_condition(:ETC, inhibited(TARGETS.ETC, LEVELS.ETC)),
    F1F0 = run_condition(:F1F0, inhibited(TARGETS.F1F0, LEVELS.F1F0)),
    ANT = run_condition(:ANT, inhibited(TARGETS.ANT, LEVELS.ANT)),
)

# --------------------------------------------------------------------------
# Summary
# --------------------------------------------------------------------------

alive_through(u, τ) = u.tfail > τ
caspase_on(u, τ) = alive_through(u, τ) && u.CASP[round(Int, τ) + 1] > 0.5

"""
Steady-state myoplasmic calcium of a unit at `τ` ms: its between-stimulus
minimum over the stimulus period ending there. If the unit stopped earlier,
the last full period it reached (`nothing` if it stopped before 1 s).
"""
function steady_calcium(u, τ)
    last_full = min(τ, CHUNK * floor((u.tfail - 1) / CHUNK))
    last_full < 1000.0 && return nothing
    k = round(Int, last_full)
    return minimum(u.Cai[k - round(Int, CHUNK) + 1:k + 1])
end

"""
The highest threshold at which a unit is lost: BH3 after the unit's
steady-state calcium has been held constant with caspase off. Caspase settles
at 1 for every threshold below it. `-Inf` if the unit has no steady state.
"""
function critical_threshold(u, τ)
    c = steady_calcium(u, τ)
    c === nothing && return -Inf
    return apoptosis_steady_state(Apoptosis(BCL2_mit = Inf), c)[8]
end

const EVAL = TRAIN                        # the last full stimulus period of the train
const READ = (1000.0, 1500.0, EVAL)
critical = Dict((name, τ) => begin
        b = Vector{Float64}(undef, N_UNITS)
        Threads.@threads for i in 1:N_UNITS
            b[i] = critical_threshold(units[i], τ)
        end
        b
    end for (name, units) in pairs(conditions), τ in READ)

# the shortcut agrees with the published test, unit by unit, on the first set of thresholds
for (name, units) in pairs(conditions)
    direct = Vector{Bool}(undef, N_UNITS)
    Threads.@threads for i in 1:N_UNITS
        c = steady_calcium(units[i], EVAL)
        direct[i] = c !== nothing && apoptosis_steady_state(Apoptosis(BCL2_mit = BCL2[i, 1]), c)[9] > 0.5
    end
    @assert direct == (critical[(name, EVAL)] .> BCL2[:, 1])
end

"""Units lost at `τ`, as a units × sets matrix."""
lost(name, τ) = critical[(name, τ)] .> BCL2
fibers_total = sum(innervation, 1:N_UNITS)
"""Percent of fibers lost at `τ`, one value per set of thresholds."""
fibers_lost(name, τ) = vec(100 .* (innervation.(1:N_UNITS)' * lost(name, τ)) ./ fibers_total)

println("\ncondition | units stopping early | steady-state Ca at end of train (µM) | fibers lost at 1.0 / 1.5 / 2.0 s, mean ± SD over sets (5th–95th percentile at 2.0 s) | caspase on at end of run (coupled)")
for (name, units) in pairs(conditions)
    fails = [u.tfail for u in units]
    ca = filter(!isnothing, [steady_calcium(u, EVAL) for u in units])
    alive_end = count(u -> alive_through(u, TEND - 1), units)
    on_end = count(u -> caspase_on(u, TEND - 1), units)
    offs = [findfirst(<(0.5), u.CASP[round(Int, TRAIN) + 1:end]) for u in units if alive_through(u, TRAIN + 50)]
    offs = [o - 1.0 for o in offs if o !== nothing]
    @printf("%-8s %3d stop early (earliest %s ms) | Ca min %.2f median %.2f max %.2f | lost %4.1f ± %.1f / %4.1f ± %.1f / %4.1f ± %.1f %% (%.0f–%.0f) | on %d of %d; off %s ms after the train (median)\n",
            name, count(isfinite, fails), count(isfinite, fails) == 0 ? "-" : string(round(Int, minimum(fails))),
            minimum(ca), median(ca), maximum(ca), (f(fibers_lost(name, τ)) for τ in READ for f in (mean, std))...,
            quantile(fibers_lost(name, EVAL), 0.05), quantile(fibers_lost(name, EVAL), 0.95),
            on_end, alive_end, isempty(offs) ? "-" : string(round(Int, median(offs))))
end
switch = let a = Apoptosis()
    cs = 0.80:0.01:1.50
    cs[findfirst(c -> apoptosis_steady_state(a, c)[9] > 0.5, cs)]
end
@printf("caspase switches on at a constant calcium of %.2f µM for the mean threshold of 0.1\n", switch)

# --------------------------------------------------------------------------
# Figure 8
# --------------------------------------------------------------------------

# whole-muscle force over the plotted window, from the units alive through it in every condition
in_window = [i for i in 1:N_UNITS if all(alive_through(units[i], SHOWN) for units in conditions)]
excluded = setdiff(1:N_UNITS, in_window)
isempty(excluded) || println("units excluded from the whole-muscle sum for failing before $(SHOWN) ms: ", excluded)
tw = 0.0:1.0:SHOWN
total(units) = sum(units[i].A2[1:length(tw)] .* innervation(i) for i in in_window)
control_max = maximum(total(conditions.control))
for (name, units) in pairs(conditions)
    @printf("%-8s peak whole-muscle force %.1f %% of control\n", name, 100 * maximum(total(units)) / control_max)
end

let fig = Figure(size = (1500, 430), fontsize = FONT)
    ax = Axis(fig[1, 1]; xlabel = "Time (ms)", ylabel = "Attached crossbridges A2 (µM)", limits = (0, SHOWN, nothing, nothing))
    for (k, i) in enumerate((1, 40, 60, 80))
        lines!(ax, tw, conditions.control[i].A2[1:length(tw)]; color = (:black, :gray35, :gray55, :gray75)[k], label = "unit $i")
    end
    axislegend(ax; position = :rb, framevisible = false, labelsize = LEGEND)
    panel_letter!(fig[1, 1], "a")

    ax = Axis(fig[1, 2]; xlabel = "Time (ms)", ylabel = "Whole-muscle force (% of control peak)", limits = (0, SHOWN, 0, 110))
    for (name, units) in pairs(conditions)
        lines!(ax, tw, 100 .* total(units) ./ control_max; STYLE[name]...,
               label = name === :control ? "control" : "$(name) at $(round(Int, 100 * LEVELS[name])) %")
    end
    axislegend(ax; position = :rb, framevisible = false, labelsize = LEGEND)
    panel_letter!(fig[1, 2], "b")

    # force without the units lost to apoptosis, judged at the end of the train:
    # the mean over the sets of thresholds, and the spread of its last stimulus period
    ax = Axis(fig[1, 3]; xlabel = "Time (ms)", ylabel = "Force without lost units (% of control peak)",
              limits = (0, SHOWN + 90, 0, 110), xticks = 0:500:SHOWN)
    for (k, (name, units)) in enumerate(pairs(conditions))
        unit_force = zeros(length(tw), N_UNITS)
        for i in in_window
            unit_force[:, i] = units[i].A2[1:length(tw)] .* innervation(i)
        end
        adjusted = 100 .* unit_force * .!lost(name, EVAL) ./ control_max      # time × sets
        loss = fibers_lost(name, EVAL)
        lines!(ax, tw, vec(mean(adjusted; dims = 2)); STYLE[name]...,
               label = @sprintf("%s, %.0f ± %.0f %% of fibers lost", name === :control ? "control" : String(name), mean(loss), std(loss)))
        final = vec(mean(adjusted[end - round(Int, CHUNK) + 1:end, :]; dims = 1))
        rangebars!(ax, [SHOWN + 15 * k], [quantile(final, 0.05)], [quantile(final, 0.95)];
                   color = STYLE[name].color, whiskerwidth = 8, linewidth = 2)
        @printf("%-8s force without lost units over the last period shown: mean %.1f, 5th–95th percentile %.1f–%.1f %% of control peak\n",
                name, mean(final), quantile(final, 0.05), quantile(final, 0.95))
    end
    text!(ax, 25, 107; text = "lines: mean of $(N_DRAWS) threshold sets\nbars: 5th–95th percentile", align = (:left, :top), fontsize = LEGEND)
    axislegend(ax; position = :rb, framevisible = false, labelsize = LEGEND)
    panel_letter!(fig[1, 3], "c")
    save(joinpath(OUT, "figure8.png"), fig; px_per_unit = 2)
end

# panel a on its own, for the README
let fig = Figure(size = (700, 430), fontsize = FONT)
    ax = Axis(fig[1, 1]; xlabel = "Time (ms)", ylabel = "Attached crossbridges A2 (µM)", limits = (0, SHOWN, nothing, nothing))
    for (k, i) in enumerate((1, 40, 60, 80))
        lines!(ax, tw, conditions.control[i].A2[1:length(tw)]; color = (:black, :gray35, :gray55, :gray75)[k], label = "unit $i")
    end
    axislegend(ax; position = :rb, framevisible = false, labelsize = LEGEND)
    save(joinpath(OUT, "figure8a.png"), fig; px_per_unit = 2)
end
