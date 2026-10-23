"""
Ionic currents and gating.

The sarcolemma and the transverse-tubular system carry the same five channels,
algebraically identical and differing only in their conductances. So there is
one implementation of each, and a [`Membrane`](@ref) value supplying the numbers
for whichever membrane is being integrated.

Currents are in µA/cm^2 and potentials in mV. A positive current is outward, so
it hyperpolarizes.
"""

"""
    Membrane

The conductances, reversal potentials and thermal voltage of one membrane.
Build with [`sarcolemma`](@ref) or [`tubule`](@ref) rather than directly.

`g_Ca` is zero on the sarcolemma: the L-type calcium current exists only in the
transverse-tubular system, where the DHPR voltage sensor sits. `pump_needs_ATP`
is likewise true only there: the tubular sodium-potassium pump carries an ATP
dependence that the sarcolemmal one does not.
"""
struct Membrane{T}
    g_K::T
    g_Kir::T
    g_Na::T
    g_Cl::T
    g_NaK::T
    g_Ca::T
    E_Na::T
    E_Cl::T
    Nao::T
    Nai::T
    RT_F::T                 # thermal voltage RT/F in mV
    pump_needs_ATP::Bool
end

"""
    sarcolemma(c::Conductances)

Membrane properties of the outer fiber membrane.
"""
function sarcolemma(c::Conductances{T}) where {T}
    RT_F = GAS_R * c.T_kelvin / FARADAY
    return Membrane{T}(
        c.g_K, c.g_Kir, c.g_Na, c.g_Cl, c.g_NaK, zero(T),
        RT_F * log(c.Nao / c.Nai), -RT_F * log(c.Clo / c.Cli),
        c.Nao, c.Nai, RT_F, false,
    )
end

"""
    tubule(c::Conductances)

Membrane properties of the transverse-tubular system: the same channels at
scaled conductances, plus the L-type calcium channel. Ion concentrations are
the same on both sides, so the sodium and chloride reversal potentials match
the sarcolemmal ones.
"""
function tubule(c::Conductances{T}) where {T}
    RT_F = GAS_R * c.T_kelvin / FARADAY
    return Membrane{T}(
        c.nk * c.g_K, c.nir * c.g_Kir, c.nNa * c.g_Na, c.nCl * c.g_Cl,
        c.npump * c.g_NaK, c.g_Ca_t,
        RT_F * log(c.Nao / c.Nai), -RT_F * log(c.Clo / c.Cli),
        c.Nao, c.Nai, RT_F, true,
    )
end

# ---------------------------------------------------------------------------
# Gating rates (Senneff & Lowery (2021))
# ---------------------------------------------------------------------------

"""
    alpha_n(r::ChannelRates, V), beta_n(r::ChannelRates, V)

Opening and closing rates of the delayed-rectifier potassium activation gate.
"""
alpha_n(r::ChannelRates, V) = r.a_n * (V - r.Vn) / (1 - exp(-(V - r.Vn) / r.Van))
beta_n(r::ChannelRates, V) = r.b_n * exp(-(V - r.Vn) / r.Vbn)

"""
    hk_inf(r::ChannelRates, V), tau_hk(r::ChannelRates, V)

Steady state and time constant (ms) of the delayed-rectifier inactivation gate.
The time constant is thousands of milliseconds at rest, so this gate carries
the slow, use-dependent part of potassium inactivation.
"""
hk_inf(r::ChannelRates, V) = inv(1 + exp((V - r.Vhk) / r.Ahk))
tau_hk(r::ChannelRates, V) = 1e3 * exp(-(V - r.Vhk) / 25.75)

"""
    alpha_m(r, V), beta_m(r, V), alpha_h(r, V), beta_h(r, V)

Sodium channel activation (`m`) and fast inactivation (`h`) rates.
"""
alpha_m(r::ChannelRates, V) = r.a_m * (V - r.Vm2) / (1 - exp(-(V - r.Vm2) / r.Vam))
beta_m(r::ChannelRates, V) = r.b_m * exp(-(V - r.Vm2) / r.Vbm)
alpha_h(r::ChannelRates, V) = r.a_h * exp(-(V - r.Vh) / r.Vah)
beta_h(r::ChannelRates, V) = r.b_h / (1 + exp(-(V - r.Vh) / r.Vbh))

"""
    S_inf(r::ChannelRates, V), tau_S(r::ChannelRates, V)

Steady state and time constant (ms) of the slow sodium inactivation gate.

The two numeric constants in the time constant are not tabled parameters, so
they are inline here.
"""
S_inf(r::ChannelRates, V) = inv(1 + exp((V - r.Vs) / r.As))
tau_S(r::ChannelRates, V) = 1e3 * 60 / (0.2 + 5.65 * ((V + 70) / 100)^2)

"""
    f_Ca_inf(r::ChannelRates, Cai), tau_fCa(r::ChannelRates, Cai)

Steady state and time constant (ms) of calcium-dependent inactivation of the
L-type calcium channel.

Note that the resting initial condition does not start this gate at its
steady state: it uses `1/(1 + a_fCa/K_fCa)`, which is `f_Ca_inf` with the
calcium concentration replaced by `a_fCa`.
"""
f_Ca_inf(r::ChannelRates, Cai) = inv(1 + Cai / r.K_fCa)
tau_fCa(r::ChannelRates, Cai) = inv(r.a_fCa * (1 + Cai / r.K_fCa))

"""
    kC(r::ChannelRates, u), kC_minus(r::ChannelRates, u)

Forward and reverse transition rates between adjacent closed states of the
DHPR voltage sensor (Senneff & Lowery (2021)). `u` is the tubular potential.
"""
kC(r::ChannelRates, u) = 0.5 * r.alpha * exp((u - r.Vbar) / (8 * r.K_RyR))
kC_minus(r::ChannelRates, u) = 0.5 * r.alpha * exp(-(u - r.Vbar) / (8 * r.K_RyR))

# ---------------------------------------------------------------------------
# Ionic currents (Senneff & Lowery (2021))
# ---------------------------------------------------------------------------

"""
    E_K(mem::Membrane, Ko, Ki)

Potassium reversal potential. Unlike sodium and chloride, both potassium
concentrations are model states, so this is recomputed as they drift.
"""
E_K(mem::Membrane, Ko, Ki) = mem.RT_F * log(Ko / Ki)

"""
    I_KDR(mem::Membrane, V, n, hk, Ko, Ki)

Delayed-rectifier potassium current.
"""
I_KDR(mem::Membrane, V, n, hk, Ko, Ki) =
    mem.g_K * n^4 * hk * (V - E_K(mem, Ko, Ki))

"""
    G_KIR(mem::Membrane, r::ChannelRates, V, Ko, Ki)

Inward-rectifier potassium conductance. Rectification comes from voltage- and
potassium-dependent block, so the conductance itself falls steeply on
depolarization rather than the current saturating.
"""
function G_KIR(mem::Membrane, r::ChannelRates, V, Ko, Ki)
    Kr = Ko * exp(-r.sigma * E_K(mem, Ko, Ki) / mem.RT_F)
    ks = r.Ks / (r.Si^2 * exp(2 * (1 - r.sigma) * V / mem.RT_F))
    y = 1 - inv(1 + ks * (1 + Kr^2 / r.Kk))
    return mem.g_Kir * (Kr^2 / (r.Kk + Kr^2)) * y
end

"""
    I_KIR(mem::Membrane, r::ChannelRates, V, Ko, Ki)

Inward-rectifier potassium current, the largest resting potassium current.
"""
I_KIR(mem::Membrane, r::ChannelRates, V, Ko, Ki) =
    G_KIR(mem, r, V, Ko, Ki) * (V - E_K(mem, Ko, Ki))

"""
    I_Na(mem::Membrane, V, m, h, S)

Sodium current, with fast (`h`) and slow (`S`) inactivation.
"""
I_Na(mem::Membrane, V, m, h, S) = mem.g_Na * m^3 * h * S * (V - mem.E_Na)

"""
    I_Cl(mem::Membrane, r::ChannelRates, V)

ClC-1 chloride current. The gate is a fourth power of a Boltzmann function
whose half-activation is `r.V_Cl` — see the note on that field.
"""
function I_Cl(mem::Membrane, r::ChannelRates, V)
    A = inv(1 + exp((V - r.V_Cl) / r.Aa))
    return mem.g_Cl * A^4 * (V - mem.E_Cl)
end

"""
    I_NaK(mem::Membrane, r::ChannelRates, V, Ko, ATP = nothing)

Sodium-potassium pump current. The magnitude depends on external potassium and
internal sodium only; `V` enters through the voltage-dependent factor.

`ATP` is required when `mem.pump_needs_ATP`, which is the tubular case.
"""
function I_NaK(mem::Membrane, r::ChannelRates, V, Ko, ATP = nothing)
    magnitude = (FARADAY * mem.g_NaK) /
                ((1 + r.Kmk / Ko^2) * (1 + (r.KmNa / mem.Nai)^3))
    o = (exp(mem.Nao / 67.3) - 1) / 7
    voltage = inv(1 + 0.12 * exp(-0.1 * V / mem.RT_F) + 0.04 * o * exp(-V / mem.RT_F))
    I = magnitude * voltage
    if mem.pump_needs_ATP
        ATP === nothing && throw(
            ArgumentError("the pump on this membrane is ATP-dependent; supply ATP"),
        )
        I *= ATP / (r.Kank + ATP)
    end
    return I
end

"""
    I_Ca(mem::Membrane, u, o, f_Ca, Cai, Cao)

L-type calcium current. `o` is the summed open probability of the DHPR voltage
sensor states `o_0 … o_4`. Zero on the sarcolemma, where `g_Ca` is zero.

The reversal potential is `RT/F · log(Cao/Cai)` with no factor of two for the
divalent charge: one Nernst expression is applied to potassium, sodium,
chloride and calcium alike.
"""
I_Ca(mem::Membrane, u, o, f_Ca, Cai, Cao) =
    mem.g_Ca * o * f_Ca * (u - mem.RT_F * log(Cao / Cai))

"""
    I_membrane(mem, r, V, n, hk, m, h, S, Ko, Ki; o, f_Ca, Cai, Cao, ATP)

Total ionic current across one membrane, excluding the injected stimulus and
the axial current between the two membranes.

The calcium keyword arguments are needed only for the tubular membrane; on the
sarcolemma `g_Ca` is zero and their values do not matter.
"""
function I_membrane(
    mem::Membrane, r::ChannelRates, V, n, hk, m, h, S, Ko, Ki;
    o = 0, f_Ca = 0, Cai = 1, Cao = 1, ATP = nothing,
)
    return I_KDR(mem, V, n, hk, Ko, Ki) +
           I_KIR(mem, r, V, Ko, Ki) +
           I_Na(mem, V, m, h, S) +
           I_Cl(mem, r, V) +
           I_NaK(mem, r, V, Ko, ATP) +
           I_Ca(mem, V, o, f_Ca, Cai, Cao)
end

"""
    I_trans(a::Anatomy, V, u)

Axial current from the sarcolemma into the transverse-tubular system, driven by
the potential difference across the myoplasmic resistivity `a.Ra`.
"""
I_trans(a::Anatomy, V, u) = (V - u) / a.Ra
