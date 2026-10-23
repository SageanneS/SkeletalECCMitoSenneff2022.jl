"""
Flux laws.

Each flux applies to either sub-compartment; pass the terminal or bulk states as
appropriate. The one place the two arms differ in parameters rather than only in
state is the mPTP calcium threshold, which `J_mPTP` takes as an argument.
"""

"""
    J_ETC(m::Mitochondria, NADHm, Psi)

Rate of NADH oxidation by complexes I, III and IV (Eq. 11).
"""
J_ETC(m::Mitochondria, NADHm, Psi) =
    m.k_ETC * (NADHm / (m.q_3 + NADHm)) * inv(1 + exp((Psi - m.q_4) / m.q_5))

"""
    J_F1F0(m::Mitochondria, ATPm, Psi, ADPm = nothing)

Rate of mitochondrial ATP synthesis (Eq. 12).

Inhibited by matrix ATP through `q_6/(q_6 + ATPm)`, with no ADP substrate
term, so it does not slow as ADP is exhausted. That is what lets `ADPm` pass
through zero — see "Known model behavior" in the README.

Passing `ADPm` with `m.adp_km > 0` applies the substrate limitation
`ADPm/(adp_km + ADPm)`, which makes zero an equilibrium. Off by default.
"""
function J_F1F0(m::Mitochondria, ATPm, Psi, ADPm = nothing)
    J = m.V_F1F0 * (m.q_6 / (m.q_6 + ATPm)) * inv(1 + exp((m.q_7 - Psi) / m.q_8))
    if m.adp_km > 0
        ADPm === nothing &&
            throw(ArgumentError("adp_km > 0 requires ADPm to be supplied to J_F1F0"))
        J *= ADPm / (m.adp_km + ADPm)
    end
    return J
end

"""
    J_ANT(m::Mitochondria, ADP, ATP, Psi, ADPm, ATPm; T = 310.15)

Adenine nucleotide translocator, exchanging matrix ATP for cytosolic ADP
(Eq. 13). `ADP`/`ATP` are the myoplasmic concentrations of the
matching compartment.
"""
function J_ANT(m::Mitochondria, ADP, ATP, Psi, ADPm, ATPm; T = 273 + 37.0)
    RT = GAS_R * T
    forward = ADP / (ADP + ATP * exp(-(m.theta * FARADAY) * Psi / RT))
    reverse = ADPm / (ADPm + ATPm * exp(((1 - m.theta) * FARADAY) * Psi / RT))
    return m.V_ANT * (forward - reverse) * inv(1 + m.KATP / ADP)
end

"""
    J_Hleak(m::Mitochondria, Psi)

Mitochondrial proton leak (Supplementary Material A).
"""
J_Hleak(m::Mitochondria, Psi) = m.q_9 * Psi + m.q_10

"""
    dADPm_dt(m::Mitochondria, ADP, ATP, Psi, ADPm, ATPm, volume)

Rate of change of matrix ADP. `dATPm/dt` is the exact negative of this, so the
matrix adenine pool is conserved by construction.
"""
dADPm_dt(m::Mitochondria, ADP, ATP, Psi, ADPm, ATPm, volume) =
    (J_ANT(m, ADP, ATP, Psi, ADPm, ATPm) - J_F1F0(m, ATPm, Psi, ADPm)) / volume

# ---------------------------------------------------------------------------
# Conservation
# ---------------------------------------------------------------------------

"""
    NADm(m::Mitochondria, NADHm)

Oxidised pyridine nucleotide, from the conserved matrix total.
"""
NADm(m::Mitochondria, NADHm) = m.NADm_tot - NADHm

# ---------------------------------------------------------------------------
# Mitochondrial calcium exchange
# ---------------------------------------------------------------------------

"""
    J_MCU(m::Mitochondria, Cai, Psi; T = 273 + 37.0)

Calcium uptake through the mitochondrial calcium uniporter (Eq. 5).

An allosteric law that needs relatively high myoplasmic calcium to activate,
so uptake is small at rest and rises steeply during a transient. `m.psi_MCU`
is the offset membrane potential at which the driving force vanishes.
"""
function J_MCU(m::Mitochondria, Cai, Psi; T = 273 + 37.0)
    drive = 2 * FARADAY * (Psi - m.psi_MCU) / (GAS_R * T)
    a = 1 + Cai / m.K_1
    numerator = (Cai / m.K_1) * a^3 * drive
    denominator = a^4 + (m.L / (1 + Cai / m.K_2)^m.nA) * (1 - exp(-drive))
    return m.V_MCU * numerator / denominator
end

"""
    J_NCX(m::Mitochondria, Cai, Cam, Psi; Nai = 10.0, T = 273 + 37.0)

Calcium extrusion by the mitochondrial sodium-calcium exchanger, three sodium
ions in per calcium ion out (Eq. 6).

`Nai` is the myoplasmic sodium concentration in mM, which the model holds
constant at `Conductances.Nai`.

Its offset membrane potential is `q_7`, the same field the F1F0 rate law uses
as its voltage midpoint; the two are separate quantities that share a value.
"""
function J_NCX(m::Mitochondria, Cai, Cam, Psi; Nai = 10.0, T = 273 + 37.0)
    drive = exp((0.5 * FARADAY / (GAS_R * T)) * (Psi - m.q_7))
    sodium = 1 + (m.K_NCX_Na / Nai)^3
    calcium = 1 + m.K_NCX_Ca / Cam
    return m.V_NCX * drive * (Cai / Cam) / (sodium * calcium)
end

"""
    J_mPTP(m::Mitochondria, Cai, Cam, Psi, Cam_threshold)

Bidirectional calcium flux through the permeability transition pore
(Eq. 7). Positive into the matrix.

Below `Cam_threshold` the pore is in its low-conductance state; at or above it
the flux is multiplied by `m.mPTP_gain`. The threshold differs between the two
mitochondrial sub-compartments, so pass `m.Cam_thresh_T` or `m.Cam_thresh_B`
explicitly rather than letting one arm inherit the other's value.
"""
function J_mPTP(m::Mitochondria, Cai, Cam, Psi, Cam_threshold)
    J = m.k_mPTP * (Cai - Cam) * exp(m.p_3 * Psi)
    return Cam >= Cam_threshold ? m.mPTP_gain * J : J
end

# ---------------------------------------------------------------------------
# Matrix metabolism
# ---------------------------------------------------------------------------

"""
    J_PDH(m::Mitochondria, NADHm, Cam)

Pyruvate dehydrogenase flux, which generates matrix NADH. Inhibited by the
NADH/NAD+ ratio and activated by matrix calcium (Eq. 10).
"""
J_PDH(m::Mitochondria, NADHm, Cam) =
    m.k_GLY * inv(m.q_1 + NADHm / NADm(m, NADHm)) * (Cam / (m.q_2 + Cam))

"""
    J_AGC(m::Mitochondria, Cai, Cam, Psi)

Aspartate-glutamate carrier (Eq. 9). Activated by myoplasmic calcium
and by membrane potential, inhibited by matrix calcium.
"""
J_AGC(m::Mitochondria, Cai, Cam, Psi) =
    m.V_AGC * (Cai / (m.K_AGC + Cai)) * (m.q_2 / (m.q_2 + Cam)) * exp(m.p_4 * Psi)

"""
    E_NAD(m::Mitochondria, NADHm; T = 273 + 37.0)

NAD redox potential in mV — the potential for NAD+ to be reduced to NADH by
the electron transport chain.

The Nernst slope `z = 2.303·R·T/F` is recomputed from `T` here rather than
carried as a parameter, so it tracks the temperature actually used.
"""
function E_NAD(m::Mitochondria, NADHm; T = 273 + 37.0)
    z = 2.303 * GAS_R * T / FARADAY
    return m.EmN0 + (z / 2) * log(NADm(m, NADHm) / NADHm)
end

"""
    J_ROS(m::Mitochondria, NADHm, volume; T = 273 + 37.0)

Rate of reactive oxygen species accumulation in µM/ms, steeply dependent on the
NAD+/NADH ratio through [`E_NAD`](@ref) (Supplementary Material A).

The potential difference enters as `1/(1 - (E_NAD - Em/KmROS))`, a rational
function rather than the exponential sigmoid this family of expressions is
usually written with.

Either way the rate is tiny: ROS stays under 0.3 uM after 500 ms, far below the
81.5 uM threshold at which it first acts on any other flux.
"""
J_ROS(m::Mitochondria, NADHm, volume; T = 273 + 37.0) =
    m.V_ROS * inv(1 - (E_NAD(m, NADHm; T) - m.Em / m.KmROS)) / volume

# ---------------------------------------------------------------------------
# SR calcium release and uptake
# ---------------------------------------------------------------------------

"""
    J_RyR(r::ChannelRates, ROS, o, f_Ca, CaSR, Cai)

Calcium release from the SR through the ryanodine receptor (Eq. 4).

`o` is the summed open probability of the five DHPR voltage-sensor states
`o_0 … o_4`, and `f_Ca` is the calcium-dependent inactivation gate.

Pass the **terminal** SR and myoplasmic concentrations, `CaSR_t` and `Cai_t`.
Release is the gradient across the release site, in the restricted junctional
space — the skeletal counterpart of the cardiac dyadic cleft — not across bulk
concentrations. That space is 1% of myoplasmic volume, so it runs an order of
magnitude above bulk during a transient: about 49 µM against under 3 µM at
20 ms. `f_Ca` reads the same terminal calcium, so inactivation sees the local
concentration too.

The rate constant steps down at two ROS thresholds — from `r.i2` to `r.i2_low`
above `r.ROS_low`, then to `r.i2_high` above `r.ROS_high`. Both sit far above
the ROS levels the model reaches over 500 ms, so this branch is dormant there.
"""
function J_RyR(r::ChannelRates, ROS, o, f_Ca, CaSR, Cai)
    scale = ROS >= r.ROS_high ? r.i2_high : ROS >= r.ROS_low ? r.i2_low : r.i2
    return scale * o * f_Ca * (CaSR - Cai)
end

"""
    J_SERCA(c::Contraction, m::Mitochondria, ROS, Cai, ATP)

Calcium uptake into the SR by the SERCA pump (Eq. 8), cooperative in
myoplasmic calcium and dependent on myoplasmic ATP.

Above `m.KROS` the pump is inhibited by ROS through
`1/(KmROS/ROS + 1 + ROS/KROS)`. Note `m.KmROS` is negative (-9.9 µM).

The half-activation constant is not raised to the Hill coefficient:
the calcium term is `Cai^n_S / (Kcsr + Cai^n_S)`, as in Eq. 8.
"""
function J_SERCA(c::Contraction, m::Mitochondria, ROS, Cai, ATP)
    J = c.vusr * (Cai^c.n_S / (c.Kcsr + Cai^c.n_S)) * (ATP / (c.Kasr + ATP))
    return ROS >= m.KROS ? J * inv(m.KmROS / ROS + 1 + ROS / m.KROS) : J
end

"""
    J_HYD(m::Mitochondria, c::Contraction, ROS, Cai, ATP, I_NaK_t = 0)

ATP hydrolysis: the SERCA pump at half its calcium flux, plus a baseline
demand saturating in ATP, plus the sodium-potassium pump at a fifth of its
current.

`I_NaK_t` is the *tubular* pump current, and it is charged to the bulk myoplasm
only — the terminal arm is called without it. Passing a current here for the
terminal compartment would double-count the pump.
"""
J_HYD(m::Mitochondria, c::Contraction, ROS, Cai, ATP, I_NaK_t = 0) =
    I_NaK_t / 5 +
    J_SERCA(c, m, ROS, Cai, ATP) / 2 +
    m.k_HYD * (ATP / (ATP + m.K_h))

"""
    T0(c::Contraction, CaT, CaCaT, D0, D1, D2, A1, A2)

Unbound troponin, from the conserved total. Every other troponin and
crossbridge state is tracked explicitly, so this one is the remainder.
"""
T0(c::Contraction, CaT, CaCaT, D0, D1, D2, A1, A2) =
    c.Ttot - CaT - CaCaT - D0 - D1 - D2 - A1 - A2
