"""
Reference trajectories and the helpers that compare against them.

Three kinds:

  * `test/data/reference_20ms.mat`, committed with the package. 20 ms of the
    Figure 2 configuration at 0.01 ms resolution, covering one action potential
    and the rise of the calcium transient. The always-on end-to-end test uses
    this.
  * `test/data/reference_20ms_one_pool.mat`, also committed. 20 ms at 0.01 ms
    of a fiber whose phosphate is a single myoplasmic pool, as the model's is,
    in a different configuration: a 24.81 µm fiber, 200 nA pulses at 40 Hz,
    and SR calcium starting at 2000 µM. The only trajectory the phosphate
    chain can be compared against directly.
  * Optional 500 ms trajectories for the three Figure 2 frequencies, at 0.001 ms
    resolution. These are ~380 MB each, so they are not committed; point
    `SKELETALECCMITO_TRACE_DIR` at them to enable the Figure 2 tests.

The first and third carry 67 columns against the model's 66 states: a terminal
phosphate pool `P_t` sits at column 47, between `A2` and `P`. The model keeps
phosphate as a single myoplasmic pool, so those trace columns agree with state
indices up to `A2` and are shifted by one from `P` onwards. `colindex` handles
that by the trace's width; do not hand-write offsets.
"""

using MAT
using SciMLBase: SciMLBase, ODEProblem, solve
using OrdinaryDiffEqBDF: FBDF

# --------------------------------------------------------------------------
# Trace layout
# --------------------------------------------------------------------------

"""Column order of the reference trajectories, including the extra `P_t`."""
const TRACE_STATE_NAMES = (
    STATE_NAMES[1:stateindex(:A2)]...,
    :P_t,
    STATE_NAMES[stateindex(:P):end]...,
)

const TRACE_NSTATES = length(TRACE_STATE_NAMES)

"""Column of `name` in a reference trajectory."""
function traceindex(name::Symbol)
    i = findfirst(==(name), TRACE_STATE_NAMES)
    i === nothing && error("$name is not a column of the reference trajectories")
    return i
end

"""
    PHOSPHATE_CHAIN

The three states the model does not match in the reference trajectories. The
trajectories give the myoplasmic phosphate equation an extra exchange term,
`tATP·(P_t − P)/V_m`, fed from the terminal pool the model does not have, so
`P` runs lower here; `PSR` follows it through `kp·(P − PSR)` and `PCSR` through
`PSR`. The gap stays inside the chain: calcium and force are unaffected.
"""
const PHOSPHATE_CHAIN = (:P, :PSR, :PCSR)

function check_width(path, X, width = TRACE_NSTATES)
    size(X, 2) == width ||
        error("$path has $(size(X, 2)) columns, expected $width")
    return X
end

"""Column of model state `name` in `X`, whichever of the two layouts it has."""
colindex(X, name::Symbol) =
    size(X, 2) == NSTATES ? stateindex(name) : traceindex(name)

# --------------------------------------------------------------------------
# The committed 20 ms single-pool reference
# --------------------------------------------------------------------------

const REFERENCE_20MS_ONE_POOL = joinpath(@__DIR__, "data", "reference_20ms_one_pool.mat")

"""
    load_one_pool_reference() -> (X, dt)

The committed single-pool trajectory: rows are samples, columns are the 66
states in `STATE_NAMES` order.
"""
function load_one_pool_reference()
    d = matread(REFERENCE_20MS_ONE_POOL)
    return check_width(REFERENCE_20MS_ONE_POOL, d["X"], NSTATES), d["dt"]
end

"""
    one_pool_setup() -> (model, x0)

The configuration behind `reference_20ms_one_pool.mat`: the thinnest fiber of
a 100-member ensemble spanning 24.8–40.6 µm, at 24.81 µm, driven by 200 nA,
0.6 ms pulses at 40 Hz and starting with 2000 µM calcium in both SR spaces.
"""
function one_pool_setup()
    diameter = 24.8 + (40.6 * 100 - 24.8 * 100)^(-1 / 100) / 100
    r = (diameter / 2) * 1e-4
    p = FiberParameters(anatomy = Anatomy{Float64}(r = r))
    model = FiberModel(p, Stimulus(frequency = 40.0, amplitude = 200.0, width = 0.6))
    x0 = initial_state(model)
    x0[stateindex(:CaSR_t)] = 2000.0
    x0[stateindex(:CaSR)] = 2000.0
    return model, x0
end

# --------------------------------------------------------------------------
# The committed 20 ms reference
# --------------------------------------------------------------------------

const REFERENCE_20MS = joinpath(@__DIR__, "data", "reference_20ms.mat")

"""
    load_reference() -> (X, dt)

The committed reference trajectory: rows are samples, columns are the states
in `TRACE_STATE_NAMES` order.
"""
function load_reference()
    d = matread(REFERENCE_20MS)
    return check_width(REFERENCE_20MS, d["X"]), d["dt"]
end

# --------------------------------------------------------------------------
# The optional 500 ms Figure 2 trajectories
# --------------------------------------------------------------------------

const FIGURE2_DT = 0.001

"""Directory holding the optional 500 ms Figure 2 trajectories."""
figure2_dir() = get(
    ENV,
    "SKELETALECCMITO_TRACE_DIR",
    joinpath(homedir(), "AppData", "Local", "LoweryLab", "traces", "fig2"),
)

"""The three Figure 2 conditions: 410 nA, 0.6 ms pulses into a 20 µm-radius fiber."""
const FIGURE2_CASES = (
    (tag = "f2_1hz",   label = "1 Hz",
     stimulus = twitch(amplitude = 410.0, width = 0.6)),
    (tag = "f2_40hz",  label = "40 Hz",
     stimulus = Stimulus(frequency = 40.0, amplitude = 410.0, width = 0.6)),
    (tag = "f2_125hz", label = "125 Hz",
     stimulus = Stimulus(frequency = 125.0, amplitude = 410.0, width = 0.6)),
)

figure2_path(tag) = joinpath(figure2_dir(), "$(tag)__4s_Normal.mat")

"""Whether the optional Figure 2 trajectories are available on this machine."""
figure2_available() =
    isdir(figure2_dir()) && all(isfile(figure2_path(c.tag)) for c in FIGURE2_CASES)

"""Load one Figure 2 trajectory. Rows are samples at 0.001 ms, columns are states."""
load_figure2(tag::AbstractString) =
    check_width(figure2_path(tag), matread(figure2_path(tag))["X"])

# --------------------------------------------------------------------------
# Comparison helpers
# --------------------------------------------------------------------------

"""The trajectory of model state `name`, by its column in `X`."""
column(X, name::Symbol) = view(X, :, colindex(X, name))

"""The first sample of a trajectory, restricted to the model's states."""
first_sample(X) = [X[1, traceindex(name)] for name in STATE_NAMES]

"""
    integrate_like(X, stimulus, dt)

Integrate the model over the same window and at the same sample times as `X`,
from the resting initial condition.
"""
function integrate_like(X, stimulus, dt)
    model = FiberModel(FiberParameters(), stimulus)
    return integrate_like(X, model, initial_state(model), dt)
end

function integrate_like(X, model::FiberModel, x0, dt)
    tend = (size(X, 1) - 1) * dt
    prob = ODEProblem(rhs!, x0, (0.0, tend), model)
    return solve(prob, FBDF(); reltol = 1e-10, abstol = 1e-10,
                 tstops = edge_times(model.stimulus, (0.0, tend)),
                 saveat = 0.0:dt:tend)
end

"""
    state_error(sol, X, name)

Largest deviation from `X` in state `name`, as a fraction of that state's own
range, so a µM concentration and a dimensionless gate are held to one standard.
"""
function state_error(sol, X, name::Symbol)
    reference = column(X, name)
    scale = max(maximum(abs, reference), 1e-6)
    i = stateindex(name)
    return maximum(abs(sol.u[k][i] - reference[k]) for k in eachindex(reference)) / scale
end

"""Count of action potentials, as upward crossings of 0 mV."""
function count_aps(X)
    V = column(X, :V)
    return count(i -> V[i] < 0 <= V[i + 1], 1:length(V) - 1)
end

"""Peak bulk mitochondrial calcium as a fraction of peak bulk myoplasmic calcium."""
calcium_ratio(X) = maximum(column(X, :Cam)) / maximum(column(X, :Cai))

"""
Peak of `A2` above its 0.23 resting value. Force in Figure 2j-l is this
quantity as a percentage of the peak reached at 125 Hz.
"""
force_peak(X; rest = 0.23) = maximum(column(X, :A2)) - rest
force_peak(sol::SciMLBase.ODESolution; rest = 0.23) =
    maximum(u[stateindex(:A2)] for u in sol.u) - rest
