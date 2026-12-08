# Regenerates figure2.png and figure3.png from the package.
#
#     julia --project=figures figures/make.jl
#
# Figure 2: 1, 40 and 125 Hz over 500 ms on the paper's panel layout and axes.
# Figure 3: calcium-activated OXPHOS over 1 s at 40 Hz.

using SkeletalECCMitoSenneff2022
using OrdinaryDiffEqBDF: FBDF
using SciMLBase: ODEProblem, solve
using CairoMakie

const OUT = @__DIR__

# --------------------------------------------------------------------------
# Simulation and derived fluxes
# --------------------------------------------------------------------------

function simulate(stimulus, tend; dt = 0.01)
    model = FiberModel(FiberParameters(), stimulus)
    prob = ODEProblem(rhs!, initial_state(model), (0.0, tend), model)
    sol = solve(prob, FBDF(); reltol = 1e-8, abstol = 1e-8,
                tstops = edge_times(stimulus, (0.0, tend)), saveat = 0.0:dt:tend)
    return model, sol
end

state(sol, name) = [u[stateindex(name)] for u in sol.u]

"""
Fluxes along a solution. `RyR`, `F1F0`, `ANT` and `ETC` are the flux laws as
the right-hand side uses them. Mitochondrial calcium uptake is given per unit
mitochondrial volume, as the paper plots it: `MCU_t` and `MCU` for the two
spaces, `MCU_total` for both together.
"""
function fluxes(model, sol)
    p = model.parameters
    r, mito = p.rates, p.mitochondria
    v = model.volumes
    X = (n -> state(sol, n))
    o = X(:o_0) .+ X(:o_1) .+ X(:o_2) .+ X(:o_3) .+ X(:o_4)
    MCU_t = J_MCU.(Ref(mito), X(:Cai_t), X(:Psi_t))
    MCU = J_MCU.(Ref(mito), X(:Cai), X(:Psi))
    ANT = J_ANT.(Ref(mito), X(:ADP), X(:ATP), X(:Psi), X(:ADPm), X(:ATPm))
    return (
        RyR   = J_RyR.(Ref(r), o, X(:f_Ca), X(:CaSR_t), X(:Cai_t)),
        MCU_t = MCU_t ./ v.Vm_t,
        MCU   = MCU ./ v.Vm,
        MCU_total = (MCU_t .+ MCU) ./ (v.Vm_t + v.Vm),
        F1F0  = J_F1F0.(Ref(mito), X(:ATPm), X(:Psi), X(:ADPm), ANT),
        ANT   = ANT,
        ETC   = J_ETC.(Ref(mito), X(:NADHm), X(:Psi)),
    )
end

# --------------------------------------------------------------------------
# Plot helpers
# --------------------------------------------------------------------------

# Monochrome throughout: black for the primary quantity, grey for a second
# quantity on a right-hand axis, line style for members of a family.
const BLACK = :black
const GREY = :gray45
const LIGHT = :gray70
const FONT = 17            # axis labels; tick labels 15, panel letters 22, legends 14
const LEGEND = 14
set_theme!(Axis = (xticklabelsize = 15, yticklabelsize = 15, xlabelsize = FONT, ylabelsize = FONT))

# the four conditions of the inhibition figures, by line style
const STYLE = (
    control = (color = BLACK, linestyle = :solid),
    ETC     = (color = BLACK, linestyle = :dash),
    F1F0    = (color = GREY, linestyle = :solid),
    ANT     = (color = GREY, linestyle = :dashdot),
)

"""A second y axis in the same grid cell, sharing x with `left`."""
function right_axis(gp, left; kwargs...)
    ax = Axis(gp; yaxisposition = :right, kwargs...)
    hidespines!(ax, :l, :t, :b)
    hidexdecorations!(ax)
    linkxaxes!(left, ax)
    return ax
end

panel_letter!(gp, letter) =
    Label(gp[1, 1, TopLeft()], uppercase(letter); font = :bold, fontsize = 22,
          padding = (0, 6, 4, 0), halign = :right)

# --------------------------------------------------------------------------
# Figure 2
# --------------------------------------------------------------------------

function figure2()
    cases = (
        (label = "1 Hz",   stimulus = twitch(),                    tV = 10,  tJ = 50,  tF = 150, yF = (-6, 10),  yJr = 80, yCa = 10),
        (label = "40 Hz",  stimulus = Stimulus(frequency = 40.0),  tV = 500, tJ = 500, tF = 500, yF = (0, 100),  yJr = 80, yCa = 5),
        (label = "125 Hz", stimulus = Stimulus(frequency = 125.0), tV = 500, tJ = 500, tF = 500, yF = (0, 100),  yJr = 60, yCa = 8),
    )
    runs = [simulate(c.stimulus, 500.0) for c in cases]
    norm = maximum(maximum(force(u) for u in run[2].u) for run in runs)   # 125 Hz peak = 100%

    fig = Figure(size = (1250, 1150), fontsize = FONT)
    letters = reshape(collect('a':'l'), 3, 4)   # column-major: a,b,c across row 1

    for (j, (c, (model, sol))) in enumerate(zip(cases, runs))
        t = sol.t
        fl = fluxes(model, sol)
        Label(fig[0, j], c.label; font = :bold, fontsize = 16, tellwidth = false)

        # a–c  membrane potential
        ax = Axis(fig[1, j]; xlabel = "Time (ms)", ylabel = "Membrane potential (mV)",
                  limits = (0, c.tV, -100, 100))
        lines!(ax, t, state(sol, :V); color = BLACK)
        panel_letter!(fig[1, j], string(letters[j, 1]))

        # d–f  SR release and mitochondrial uptake
        ax = Axis(fig[2, j]; xlabel = "Time (ms)", ylabel = "J_RyR (µM/ms)",
                  ylabelcolor = BLACK, yticklabelcolor = BLACK, limits = (0, c.tJ, 0, 80))
        lines!(ax, t, fl.RyR; color = BLACK)
        axr = right_axis(fig[2, j], ax; ylabel = "J_MCU (µM/ms)", ylabelcolor = GREY,
                         yticklabelcolor = GREY, limits = (0, c.tJ, 0, c.yJr))
        lines!(axr, t, fl.MCU_t; color = GREY, label = "terminal")
        lines!(axr, t, fl.MCU; color = GREY, linestyle = :dash, label = "bulk")
        j == 1 && axislegend(axr; position = :rt, framevisible = false, labelsize = LEGEND)
        panel_letter!(fig[2, j], string(letters[j, 2]))

        # g–i  bulk compartmental calcium
        ax = Axis(fig[3, j]; xlabel = "Time (ms)", ylabel = "Ca²⁺ (µM)",
                  limits = (0, c.tJ, 0, c.yCa))
        lines!(ax, t, state(sol, :Cai); color = BLACK, label = "myoplasm")
        lines!(ax, t, state(sol, :Cam); color = BLACK, linestyle = :dash, label = "mitochondria")
        axr = right_axis(fig[3, j], ax; ylabel = "SR Ca²⁺ (µM)", ylabelcolor = GREY,
                         yticklabelcolor = GREY, limits = (0, c.tJ, 500, 3000))
        lines!(axr, t, state(sol, :CaSR); color = GREY, label = "SR")
        j == 1 && axislegend(ax; position = :rt, framevisible = false, labelsize = LEGEND)
        panel_letter!(fig[3, j], string(letters[j, 3]))

        # j–l  force
        ax = Axis(fig[4, j]; xlabel = "Time (ms)", ylabel = "Force (% of 125 Hz peak)",
                  limits = (0, c.tF, c.yF...))
        c.yF[1] < 0 && hlines!(ax, [0.0]; color = :gray50, linestyle = :dash)
        lines!(ax, t, 100 .* [force(u; normalizer = norm) for u in sol.u]; color = BLACK)
        panel_letter!(fig[4, j], string(letters[j, 4]))

        @info c.label peakV = maximum(state(sol, :V)) peakRyR = maximum(fl.RyR) peakMCU_t = maximum(fl.MCU_t) peakCai = maximum(state(sol, :Cai)) peakCam = maximum(state(sol, :Cam)) forcepct = 100 * maximum(force(u; normalizer = norm) for u in sol.u)
    end

    save(joinpath(OUT, "figure2.png"), fig; px_per_unit = 2)
    return fig
end

# --------------------------------------------------------------------------
# Figure 3
# --------------------------------------------------------------------------

function figure3()
    model, sol = simulate(Stimulus(frequency = 40.0), 1000.0)
    t = sol.t
    fl = fluxes(model, sol)
    mito = model.parameters.mitochondria

    fig = Figure(size = (1000, 720), fontsize = FONT)

    # a  membrane potential and calcium uptake
    ax = Axis(fig[1, 1]; xlabel = "Time (ms)", ylabel = "ΔΨ, bulk mitochondria (mV)",
              limits = (0, 1000, 180, 195))
    lines!(ax, t, state(sol, :Psi); color = BLACK)
    axr = right_axis(fig[1, 1], ax; ylabel = "J_MCU, both spaces (µM/ms)",
                     ylabelcolor = GREY, yticklabelcolor = GREY, limits = (0, 1000, 0, 1))
    lines!(axr, t, fl.MCU_total; color = GREY)
    panel_letter!(fig[1, 1], "a")

    # b  ATP synthesis and translocation
    ax = Axis(fig[1, 2]; xlabel = "Time (ms)", ylabel = "J_F1F0 (µM/ms)",
              ylabelcolor = BLACK, yticklabelcolor = BLACK, limits = (0, 1000, 0, 3))
    lines!(ax, t, fl.F1F0; color = BLACK)
    axr = right_axis(fig[1, 2], ax; ylabel = "J_ANT (µM/ms)", ylabelcolor = GREY,
                     yticklabelcolor = GREY, limits = (0, 1000, 0, 6))
    lines!(axr, t, fl.ANT; color = GREY)
    panel_letter!(fig[1, 2], "b")

    # c  NADH oxidation
    ax = Axis(fig[2, 1]; xlabel = "Time (ms)", ylabel = "J_ETC (µM/ms)",
              limits = (0, 1000, 0, 0.3))
    lines!(ax, t, fl.ETC; color = BLACK)
    panel_letter!(fig[2, 1], "c")

    # d  adenine and pyridine nucleotides, mM
    ax = Axis(fig[2, 2]; xlabel = "Time (ms)", ylabel = "ATP, ADP (mM)",
              limits = (0, 1000, 0, 10))
    lines!(ax, t, state(sol, :ATPm) ./ 1000; color = BLACK, label = "ATP")
    lines!(ax, t, state(sol, :ADPm) ./ 1000; color = BLACK, linestyle = :dot, label = "ADP")
    axr = right_axis(fig[2, 2], ax; ylabel = "NADH, NAD⁺ (mM)", ylabelcolor = GREY,
                     yticklabelcolor = GREY, limits = (0, 1000, 0, 3))
    NADHm = state(sol, :NADHm)
    lines!(axr, t, NADHm ./ 1000; color = GREY, label = "NADH")
    lines!(axr, t, NADm.(Ref(mito), NADHm) ./ 1000; color = GREY, linestyle = :dot, label = "NAD⁺")
    axislegend(ax; position = :rt, framevisible = false, labelsize = LEGEND)
    axislegend(axr; position = :rb, framevisible = false, labelsize = LEGEND)
    panel_letter!(fig[2, 2], "d")

    @info "Figure 3" Psi_min = minimum(state(sol, :Psi)) MCU_total_max = maximum(fl.MCU_total) F1F0_range = extrema(fl.F1F0) ANT_range = extrema(fl.ANT) ETC_range = extrema(fl.ETC) ADPm_end = state(sol, :ADPm)[end]

    save(joinpath(OUT, "figure3.png"), fig; px_per_unit = 2)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    figure2()
    figure3()
end
