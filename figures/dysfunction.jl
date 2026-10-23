# Regenerates figure4.png to figure7.png: OXPHOS inhibition at 40 Hz.
#
#     julia --project=figures figures/dysfunction.jl
#
# Each of ETC, F1F0 and ANT is inhibited by scaling its maximal rate to a
# fraction of the control value, in the Figure 2 fiber, over 2 s of 40 Hz
# stimulation. The sweep goes as low as the equations allow: ETC and ANT reach
# 5 %, F1F0 stops at 25 %, below which matrix NADH fills the pyridine pool and
# NAD+ goes negative inside a logarithm. Wherever a single inhibited level is
# shown it is 5 % for ETC and ANT, the paper's near-maximal case, and 25 % for
# F1F0, the lowest it reaches.

include(joinpath(@__DIR__, "make.jl"))   # simulate, state, fluxes, axis helpers

using Statistics: mean

const LEVELS = (
    ETC  = [1.0, 0.75, 0.5, 0.25, 0.1, 0.05],
    F1F0 = [1.0, 0.75, 0.5, 0.25],
    ANT  = [1.0, 0.75, 0.5, 0.25, 0.1, 0.05],
)
const TARGETS = (ETC = :k_ETC, F1F0 = :V_F1F0, ANT = :V_ANT)
const SHOWN = (ETC = 0.05, F1F0 = 0.25, ANT = 0.05)   # the level each single-level panel shows
const TEND = 2000.0
const PERIOD = 25.0                      # ms between stimuli at 40 Hz
const STEADY = 1000.0                    # a stimulus well into the force plateau

inhibited(target::Symbol, fraction) =
    Mitochondria(; (target => fraction * getfield(Mitochondria(), target),)...)

function simulate_inhibited(target, fraction)
    p = FiberParameters(mitochondria = inhibited(TARGETS[target], fraction))
    stimulus = Stimulus(frequency = 40.0)
    model = FiberModel(p, stimulus)
    prob = ODEProblem(rhs!, initial_state(model), (0.0, TEND), model)
    sol = solve(prob, FBDF(); reltol = 1e-8, abstol = 1e-8,
                tstops = edge_times(stimulus, (0.0, TEND)), saveat = 0.0:0.01:TEND)
    return model, sol
end

"""Everything derived from one run that the four figures need."""
function analyze(model, sol)
    p = model.parameters
    mito, con, r = p.mitochondria, p.contraction, p.rates
    v = model.volumes
    t = sol.t
    X = (n -> state(sol, n))
    Psi = X(:Psi)
    window(a, b) = findall(τ -> a <= τ <= b, t)
    at(τ) = argmin(abs.(t .- τ))

    # terminal-space mitochondrial fluxes per unit terminal mitochondrial volume
    MCU_t = J_MCU.(Ref(mito), X(:Cai_t), X(:Psi_t)) ./ v.Vm_t
    NCX_t = J_NCX.(Ref(mito), X(:Cai_t), X(:Cam_t), X(:Psi_t)) ./ v.Vm_t
    mPTP_t = J_mPTP.(Ref(mito), X(:Cai_t), X(:Cam_t), X(:Psi_t), mito.Cam_thresh_T) ./ v.Vm_t
    trapz(y, idx) = sum((y[idx[k]] + y[idx[k + 1]]) / 2 * (t[idx[k + 1]] - t[idx[k]]) for k in 1:length(idx) - 1)
    steady_period = window(STEADY, STEADY + PERIOD)   # response to the stimulus at STEADY

    # bulk myoplasmic hydrolysis and SERCA, as the right-hand side evaluates them
    NaK_t = I_NaK.(Ref(model.tubule), Ref(r), X(:u), X(:Ko_t), X(:ATP))
    HYD = J_HYD.(Ref(mito), Ref(con), X(:ROS), X(:Cai), X(:ATP), NaK_t)
    SERCA = J_SERCA.(Ref(con), Ref(mito), X(:ROS), X(:Cai), X(:ATP))
    o = X(:o_0) .+ X(:o_1) .+ X(:o_2) .+ X(:o_3) .+ X(:o_4)
    gate = r.ca_inactivation ? X(:f_Ca) : ones(length(t))
    RyR = J_RyR.(Ref(r), X(:ROS_t), o, gate, X(:CaSR_t), X(:Cai_t))

    return (
        t = t, Psi = Psi, retcode = sol.retcode,
        NADH_max_fraction = maximum(X(:NADHm_t)) / mito.NADm_tot,
        ROS_max = maximum(X(:ROS_t)),
        # deviation from the initial 190 mV during the last pulse of the first
        # second, and the between-stimuli value just before it
        peak_to_peak = maximum(abs.(Psi[window(STEADY - PERIOD, STEADY)] .- Psi[1])),
        post_peak = Psi[at(STEADY - PERIOD - 0.01)],
        MCU_per_stim = trapz(MCU_t, steady_period),
        NCX_per_stim = trapz(NCX_t, steady_period),
        mPTP_per_stim = -trapz(mPTP_t, steady_period),
        ADP = X(:ADP), ATP = X(:ATP), HYD = HYD, SERCA = SERCA, RyR = RyR,
        CaSR = X(:CaSR), Cai = X(:Cai), Cam = X(:Cam),
        RyR_peak_transient = maximum(RyR[window(0, 350)]),
        RyR_peak_steady = maximum(RyR[window(1000, 1500)]),
    )
end

# --------------------------------------------------------------------------
# Runs
# --------------------------------------------------------------------------

runs = Dict{Tuple{Symbol,Float64},Any}()
for target in keys(TARGETS), level in LEVELS[target]
    key = level == 1.0 ? (:control, 1.0) : (target, level)
    haskey(runs, key) && continue
    elapsed = @elapsed runs[key] = analyze(simulate_inhibited(target, level)...)
    @info "run" key elapsed runs[key].retcode runs[key].NADH_max_fraction runs[key].ROS_max
end
run(target, level = SHOWN[target]) = level == 1.0 ? runs[(:control, 1.0)] : runs[(target, level)]
shown = (control = run(:control, 1.0), ETC = run(:ETC), F1F0 = run(:F1F0), ANT = run(:ANT))
label(name) = name === :control ? "control" : "$(name) at $(round(Int, 100 * SHOWN[name])) %"

percent(target) = 100 .* LEVELS[target]
const XTICKS = ([5, 10, 25, 50, 75, 100], ["5", "10", "25", "50", "75", "100"])

# --------------------------------------------------------------------------
# Figure 4: myoplasmic ATP under inhibition
# --------------------------------------------------------------------------

let fig = Figure(size = (900, 400), fontsize = FONT)
    # hydrolysis against ADP, each averaged over one stimulus period so the
    # per-stimulus pulse does not hide the relation between the two
    ax = Axis(fig[1, 1]; xlabel = "Myoplasmic ADP, period mean (mM)", ylabel = "J_HYD, period mean (µM/ms)")
    for (name, a) in pairs(shown)
        periods = [findall(τ -> t0 <= τ < t0 + PERIOD, a.t) for t0 in 0:PERIOD:1000 - PERIOD]
        lines!(ax, [mean(a.ADP[idx]) for idx in periods] ./ 1000, [mean(a.HYD[idx]) for idx in periods];
               STYLE[name]..., label = label(name))
    end
    axislegend(ax; position = :rb, framevisible = false, labelsize = LEGEND)
    panel_letter!(fig[1, 1], "a")

    ax = Axis(fig[1, 2]; xlabel = "Time (ms)", ylabel = "Myoplasmic ATP (mM)", limits = (0, 1000, nothing, nothing))
    for (name, a) in pairs(shown)
        lines!(ax, a.t, a.ATP ./ 1000; STYLE[name]..., label = label(name))
    end
    axislegend(ax; position = :lt, framevisible = false, labelsize = LEGEND)
    panel_letter!(fig[1, 2], "b")
    save(joinpath(OUT, "figure4.png"), fig; px_per_unit = 2)
end

# --------------------------------------------------------------------------
# Figure 5: membrane potential and calcium handling against inhibition level
# --------------------------------------------------------------------------

let fig = Figure(size = (1250, 720), fontsize = FONT)
    for (j, target) in enumerate(keys(TARGETS))
        p2p = [run(target, l).peak_to_peak for l in LEVELS[target]]
        post = [run(target, l).post_peak for l in LEVELS[target]]
        ax = Axis(fig[1, j]; xlabel = "$(TARGETS[target]) (% of control)", ylabel = "Peak-to-peak ΔΨ (mV)",
                  ylabelcolor = BLACK, yticklabelcolor = BLACK, xticks = XTICKS, limits = (0, 105, nothing, nothing))
        scatterlines!(ax, percent(target), p2p; color = BLACK)
        axr = right_axis(fig[1, j], ax; ylabel = "ΔΨ between stimuli at 1 s (mV)", ylabelcolor = GREY,
                         yticklabelcolor = GREY, limits = (0, 105, nothing, nothing))
        scatterlines!(axr, percent(target), post; color = GREY)
        panel_letter!(fig[1, j], string('a' + j - 1))
        println("Figure 5 $target  levels ", LEVELS[target], "\n  peak-to-peak ", round.(p2p; digits = 1), "\n  between-stimuli ", round.(post; digits = 1))
    end
    # Uptake and NCX extrusion per stimulus. mPTP carries the remainder: within
    # one period the terminal matrix returns to where it started, so uptake and
    # total extrusion agree by construction. That balance is printed, not plotted.
    for (j, (quantity, ylabel)) in enumerate((
            (:MCU_per_stim, "Uptake by MCU per stimulus at 1 s (µM)"),
            (:NCX_per_stim, "Extrusion by NCX per stimulus at 1 s (µM)")))
        ax = Axis(fig[2, j]; xlabel = "Inhibited rate (% of control)", ylabel = ylabel, xticks = XTICKS,
                  limits = (0, 105, nothing, nothing))
        for target in keys(TARGETS)
            y = [getproperty(run(target, l), quantity) for l in LEVELS[target]]
            scatterlines!(ax, percent(target), y; STYLE[target]..., label = String(target))
            println("Figure 5 $quantity $target ", round.(y; digits = 2))
        end
        j == 1 && axislegend(ax; position = :rb, framevisible = false, labelsize = LEGEND)
        panel_letter!(fig[2, j], string('d' + j - 1))
    end
    for target in keys(TARGETS), l in LEVELS[target]
        a = run(target, l)
        println("balance $target $l: MCU − (NCX + mPTP) per stimulus = ",
                round(a.MCU_per_stim - a.NCX_per_stim - a.mPTP_per_stim; digits = 3), " µM")
    end
    save(joinpath(OUT, "figure5.png"), fig; px_per_unit = 2)
end

# --------------------------------------------------------------------------
# Figure 6: one stimulus in the transient and steady-state phases
# --------------------------------------------------------------------------

let fig = Figure(size = (900, 950), fontsize = FONT)
    phases = ((100.0, "transient phase, stimulus at 100 ms"), (1000.0, "steady state, stimulus at 1000 ms"))
    rows = ((:CaSR, "SR Ca²⁺ (µM)", (0, 1500)), (:Cai, "Myoplasmic Ca²⁺ (µM)", (0, 7)), (:Cam, "Mitochondrial Ca²⁺ (µM)", (0, 4)))
    for (j, (t0, title)) in enumerate(phases)
        Label(fig[0, j], title; font = :bold, tellwidth = false)
        for (i, (q, ylabel, ylims)) in enumerate(rows)
            ax = Axis(fig[i, j]; xlabel = "Time after stimulus (ms)", ylabel = ylabel,
                      limits = (0, PERIOD, ylims...))
            for (name, a) in pairs(shown)
                idx = findall(τ -> t0 <= τ <= t0 + PERIOD, a.t)
                lines!(ax, a.t[idx] .- t0, getproperty(a, q)[idx]; STYLE[name]..., label = label(name))
            end
            i == 1 && j == 2 && axislegend(ax; position = :rb, framevisible = false, labelsize = LEGEND)
            panel_letter!(fig[i, j], string('a' + 2 * (i - 1) + (j - 1)))
        end
    end
    save(joinpath(OUT, "figure6.png"), fig; px_per_unit = 2)
end

# --------------------------------------------------------------------------
# Figure 7: SERCA rate and peak RyR release under inhibition
# --------------------------------------------------------------------------

let fig = Figure(size = (1250, 640), fontsize = FONT)
    for (j, target) in enumerate(keys(TARGETS))
        a, c = shown[target], shown.control
        ax = Axis(fig[1, j]; xlabel = "Time (ms)", ylabel = "J_SERCA, bulk (µM/ms)", limits = (0, 1500, 0, 2.5))
        lines!(ax, c.t, c.SERCA; STYLE.control..., label = "control")
        lines!(ax, a.t, a.SERCA; STYLE[target]..., label = label(target))
        axislegend(ax; position = :rb, framevisible = false, labelsize = LEGEND)
        panel_letter!(fig[1, j], string('a' + j - 1))

        ax = Axis(fig[2, j]; ylabel = "Peak J_RyR (µM/ms)", xticks = ([1, 2], ["transient", "steady state"]),
                  limits = (nothing, nothing, 0, 100))
        heights = [c.RyR_peak_transient, a.RyR_peak_transient, c.RyR_peak_steady, a.RyR_peak_steady]
        barplot!(ax, [1, 1, 2, 2], heights; dodge = [1, 2, 1, 2],
                 color = [BLACK, GREY, BLACK, GREY])
        panel_letter!(fig[2, j], string('d' + j - 1))
        steady = (x -> x.t .>= 1000 .&& x.t .<= 1500)
        @info "Figure 7 $target" SERCA_steady_ratio = mean(a.SERCA[steady(a)]) / mean(c.SERCA[steady(c)]) heights
    end
    save(joinpath(OUT, "figure7.png"), fig; px_per_unit = 2)
end

@info "ATP at 1 s (mM)" [(name, a.ATP[argmin(abs.(a.t .- 1000))] / 1000) for (name, a) in pairs(shown)]
