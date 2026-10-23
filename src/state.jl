"""
State vector layout.

66 states. The fiber has two membranes and, inside the tubular system, a
half-sarcomere split into sarcoplasmic reticulum, myoplasm and mitochondria.
Each of those three is divided again into a terminal and a bulk space
(Senneff & Lowery 2022, §2.1). Phosphate is the one myoplasmic species that is
not split: it has a single pool, `P`, exchanging with the SR.

The suffix `_t` means one of three things:

  * On gating variables (`n_t`, `hk_t`, `m_t`, `h_t`, `S_t`), *tubular* — the
    transverse-tubular membrane, driven by its own potential `u`. The
    sarcolemma carries the same five gates unsuffixed, driven by `V`.
  * On concentrations, *terminal* — the restricted junctional space holding the
    SR calcium release site, the skeletal counterpart of the cardiac dyadic
    cleft. Myoplasm, SR and mitochondria are each split terminal/bulk at 1:99,
    the unsuffixed name being the bulk share. `Cai_t` is what gates release:
    the L-type calcium current empties into it, `J_RyR` releases across it,
    `f_Ca` inactivates on it, and only then does it diffuse to bulk.
  * On `Cao_t`, `Ko_t` and `Ki_t`, the *tubular lumen*, where ions accumulate
    because the tubule is a restricted space.

The membrane split and the compartment split are independent. Two states couple
them: the tubular L-type calcium current empties into the terminal myoplasm,
and the calcium-dependent inactivation gate `f_Ca` of that current reads
terminal calcium.
"""

const STATE_NAMES = (
    # Sarcolemmal excitability
    :V, :n, :hk, :m, :h, :S,
    # Tubular excitability
    :u, :n_t, :hk_t, :m_t, :h_t, :S_t,
    # RyR / DHPR gating
    :c_0, :o_0, :c_1, :o_1, :c_2, :o_2, :c_3, :o_3, :c_4, :o_4, :f_Ca,
    # Compartmental calcium and buffers
    :Cai_t, :Cai, :CaSR_t, :CaSR, :CaCS_t, :CaCS, :CaATP_t, :CaATP,
    :MgATP_t, :MgATP, :Mg_t, :Mg,
    # Myoplasmic adenine nucleotides
    :ATP_t, :ATP, :ADP_t, :ADP,
    # Troponin and crossbridges (A2 is the force observable)
    :CaT, :CaCaT, :D0, :D1, :D2, :A1, :A2,
    # Phosphate: one myoplasmic pool, then SR and its calcium precipitate
    :P, :PSR, :PCSR,
    # Mitochondria
    :Cam_t, :Cam, :NADHm_t, :NADHm, :ADPm_t, :ADPm, :ATPm_t, :ATPm,
    :Psi_t, :Psi, :ROS_t, :ROS,
    # Extracellular and tubular ions
    :Cao_t, :Ko_t, :Ki_t, :Ko, :Ki,
)

const NSTATES = length(STATE_NAMES)

const STATE_INDEX = NamedTuple{STATE_NAMES}(ntuple(identity, NSTATES))

"""
    stateindex(name) -> Int

Index of a state in the state vector, by symbol.
"""
stateindex(name::Symbol) = getproperty(STATE_INDEX, name)

"""
    A2_INDEX

Index of the post-power-stroke filament concentration, which is the model's
force observable (Senneff & Lowery (2021)).
"""
const A2_INDEX = stateindex(:A2)

"""
    initial_state(p::FiberParameters; Vrp = -78.1) -> Vector

Resting initial condition. Gating variables are set to their steady-state
values at the resting potential `Vrp`; concentrations are the resting values of
Senneff & Lowery (2022).

Two states do not start at their own steady state. `f_Ca` starts at
`1/(1 + a_fCa/K_fCa)` rather than at `f_Ca_inf(Cai_t)`. And `ADPm` starts at
36.4 µM against `ATPm` at 9963.6 µM, far from the balance the mitochondrial
equations settle to, which is what drives the opening transient described under
"Known model behavior" in the README.
"""
function initial_state(p::FiberParameters{T}; Vrp::Real = -78.1) where {T}
    r = p.rates
    V = T(Vrp)

    αn = r.a_n * (V - r.Vn) / (1 - exp(-(V - r.Vn) / r.Van))
    βn = r.b_n * exp(-(V - r.Vn) / r.Vbn)
    αm = r.a_m * (V - r.Vm2) / (1 - exp(-(V - r.Vm2) / r.Vam))
    βm = r.b_m * exp(-(V - r.Vm2) / r.Vbm)
    αh = r.a_h * exp(-(V - r.Vh) / r.Vah)
    βh = r.b_h / (1 + exp(-(V - r.Vh) / r.Vbh))

    n0 = αn / (αn + βn)
    hk0 = 1 / (1 + exp((V - r.Vhk) / r.Ahk))
    m0 = αm / (αm + βm)
    h0 = αh / (αh + βh)
    S0 = 1 / (1 + exp((V - r.Vs) / r.As))
    fCa0 = 1 / (1 + r.a_fCa / r.K_fCa)

    u0 = T[
        V, n0, hk0, m0, h0, S0,          # sarcolemma
        V, n0, hk0, m0, h0, S0,          # tubular system, same resting potential
        1, 0, 0, 0, 0, 0, 0, 0, 0, 0,    # RyR states: all in c_0
        fCa0,
        0.1, 0.1,                        # Cai_t, Cai
        1500, 1500,                      # CaSR_t, CaSR
        16900, 16900,                    # CaCS_t, CaCS
        0.4, 0.4,                        # CaATP_t, CaATP
        7200, 7200,                      # MgATP_t, MgATP
        1000, 1000,                      # Mg_t, Mg
        799.6, 799.6,                    # ATP_t, ATP
        2.92, 2.92,                      # ADP_t, ADP
        25, 3,                           # CaT, CaCaT
        0.8, 1.2, 3.0,                   # D0, D1, D2
        0.23, 0.23,                      # A1, A2
        0.23, 0.23, 0.23,                # P, PSR, PCSR
        0.1, 0.1,                        # Cam_t, Cam
        560.4, 560.4,                    # NADHm_t, NADHm
        36.4, 36.4,                      # ADPm_t, ADPm
        9963.6, 9963.6,                  # ATPm_t, ATPm
        190.0, 190.0,                    # Psi_t, Psi
        0.055, 0.055,                    # ROS_t, ROS
        1300.0,                          # Cao_t
        4.0, 154.5, 4.0, 154.5,          # Ko_t, Ki_t, Ko, Ki
    ]

    length(u0) == NSTATES ||
        error("initial_state produced $(length(u0)) entries, expected $NSTATES")
    return u0
end
