# Regenerates figure8.png: whole-muscle force from 100 motor units carrying the
# calcium-stimulated apoptosis cycle, in control and under OXPHOS inhibition.
#
#     julia -t auto --project=figures figures/wholemuscle.jl
#
# Unit i of 100 is one fiber (Eq. 17) whose diameter runs from 24.8 to 40.6 µm
# and innervation number from 21 to 841 fibers along the ramp of Eq. 18, driven
# by 40 Hz pulses of 150 + 2.5·(i − 1) nA from 25 ms, with SR calcium starting
# at 2000 µM and no attached crossbridges. Each unit's caspase threshold
# BCL2_mit is drawn once from N(0.1, 0.03) with a fixed seed and reused across
# conditions. Runs last 2.3 s and are integrated in 25 ms chunks, so a unit
# that leaves the model's domain keeps its history up to that point.

include(joinpath(@__DIR__, "make.jl"))   # state, axis helpers, colors

using Random: MersenneTwister, randn
using Statistics: mean, median
using Printf

const N_UNITS = 100
const TEND = 2300.0
const CHUNK = 25.0
const SHOWN = 1000.0                     # the window Figure 8 plots
const LEVELS = (ETC = 0.1, F1F0 = 0.25, ANT = 0.1)   # F1F0 cannot go lower: see README
const TARGETS = (ETC = :k_ETC, F1F0 = :V_F1F0, ANT = :V_ANT)
const COLORS = (control = BLACK, ETC = ORANGE, F1F0 = RED, ANT = CYAN)

diameter(i) = motor_unit_ramp(i, 24.8, 40.6; n = N_UNITS)          # µm
innervation(i) = motor_unit_ramp(i, 21.0, 841.0; n = N_UNITS)      # fibers per unit
amplitude(i) = 150.0 + 2.5 * (i - 1)                               # nA

const BCL2 = 0.1 .+ 0.03 .* randn(MersenneTwister(2022), N_UNITS)

inhibited(target::Symbol, fraction) =
    Mitochondria(; (target => fraction * getfield(Mitochondria(), target),)...)

function run_unit(i, mito)
    p = FiberParameters(anatomy = Anatomy{Float64}(r = diameter(i) / 2 * 1e-4), mitochondria = mito)
    stimulus = Stimulus(frequency = 40.0, amplitude = amplitude(i), start = 25.0)
    model = FiberWithApoptosis(FiberModel(p, stimulus), Apoptosis(BCL2_mit = BCL2[i]))
    x = initial_state(model)
    x[stateindex(:CaSR_t)] = 2000.0
    x[stateindex(:CaSR)] = 2000.0
    x[stateindex(:A2)] = 0.0
    t = Float64[]; A2 = Float64[]; CASP = Float64[]
    t0, tfail = 0.0, Inf
    while t0 < TEND
        sol = try
            solve(ODEProblem(rhs!, x, (t0, t0 + CHUNK), model), FBDF(); reltol = 1e-8, abstol = 1e-8,
                  tstops = edge_times(stimulus, (t0, t0 + CHUNK)), saveat = t0:1.0:t0 + CHUNK)
        catch
            tfail = t0
            break
        end
        keep = t0 == 0 ? (1:length(sol.t)) : (2:length(sol.t))
        append!(t, sol.t[keep])
        append!(A2, state(sol, :A2)[keep])
        append!(CASP, [u[apoptosis_index(:CASP)] for u in sol.u[keep]])
        x = sol.u[end]
        t0 += CHUNK
    end
    return (; t, A2, CASP, tfail)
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
"""Lost by the published criterion: caspase at 1 from 1 s to the end of the record, with a record of at least 2 s."""
lost(u) = alive_through(u, 2000.0) && all(>(0.5), u.CASP[1001:end])

println("\nunit | condition | fails at | caspase on 1 s / 1.5 s / 2 s / 2.3 s | lost | fibers lost")
for (name, units) in pairs(conditions)
    fails = [u.tfail for u in units]
    nfail = count(isfinite, fails)
    lostunits = findall(lost, units)
    @printf("%-8s fail %3d units (earliest %s ms) | on %3d/%3d/%3d/%3d | lost %3d units = %5.1f %% of fibers\n",
            name, nfail, nfail == 0 ? "-" : string(round(Int, minimum(fails))),
            count(u -> caspase_on(u, 1000.0), units), count(u -> caspase_on(u, 1500.0), units),
            count(u -> caspase_on(u, 2000.0), units), count(u -> caspase_on(u, 2299.0), units),
            length(lostunits), 100 * sum(innervation, lostunits; init = 0.0) / sum(innervation, 1:N_UNITS))
end
offs = [findlast(>(0.5), u.CASP) for u in conditions.control if u.tfail > 2000.0 && any(<(0.5), u.CASP[1001:end])]
isempty(offs) || @printf("control: caspase finally off at median %.0f ms (range %d–%d) in %d units\n", median(offs), extrema(offs)..., length(offs))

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

let fig = Figure(size = (1250, 420), fontsize = 13)
    ax = Axis(fig[1, 1]; xlabel = "Time (ms)", ylabel = "Attached crossbridges A2 (µM)", limits = (0, SHOWN, nothing, nothing))
    for (k, i) in enumerate((1, 40, 60, 80))
        lines!(ax, tw, conditions.control[i].A2[1:length(tw)]; color = Makie.wong_colors()[k], label = "unit $i")
    end
    axislegend(ax; position = :rb, framevisible = false, labelsize = 11)
    panel_letter!(fig[1, 1], "a")

    ax = Axis(fig[1, 2]; xlabel = "Time (ms)", ylabel = "Whole-muscle force (% of control peak)", limits = (0, SHOWN, 0, 110))
    for (name, units) in pairs(conditions)
        lines!(ax, tw, 100 .* total(units) ./ control_max; color = COLORS[name],
               label = name === :control ? "control" : "$(name) at $(round(Int, 100 * LEVELS[name])) %")
    end
    axislegend(ax; position = :rb, framevisible = false, labelsize = 11)
    panel_letter!(fig[1, 2], "b")

    # caspase switches within a stimulus period once calcium hovers near the
    # threshold, so show the share of each period it spends on, averaged over
    # the units still integrable
    ax = Axis(fig[1, 3]; xlabel = "Time (ms)", ylabel = "Caspase active (% of time, mean over units)",
              limits = (0, TEND, 0, 105))
    for (name, units) in pairs(conditions)
        starts = 0.0:CHUNK:TEND - CHUNK
        share = map(starts) do t0
            vals = [mean(u.CASP[round(Int, t0) + 1:round(Int, t0 + CHUNK) + 1] .> 0.5) for u in units if alive_through(u, t0 + CHUNK)]
            isempty(vals) ? NaN : 100 * mean(vals)
        end
        lines!(ax, starts .+ CHUNK / 2, share; color = COLORS[name])
    end
    panel_letter!(fig[1, 3], "c")
    save(joinpath(OUT, "figure8.png"), fig; px_per_unit = 2)
end
