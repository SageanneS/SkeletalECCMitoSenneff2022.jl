"""
Model parameters, in five groups: anatomy, conductances, channel rates,
contraction, mitochondria. Values are those of the slow-twitch fiber in
Senneff & Lowery (2022); mitochondrial parameters are its Supplementary
Material B.

Units: concentrations in µM, voltages in mV, times in ms, volumes in µm^3,
rate constants in the units noted per field.
"""

const FARADAY = 96.485    # C/mmol
const GAS_R = 8.31441     # J/(mol·K)

"""
    Anatomy

Fiber geometry and compartment volumes. The myoplasm, mitochondria and SR are
each split into a *terminal* sub-compartment -- the restricted junctional space
holding the SR calcium release site -- and a *bulk* sub-compartment, in the 1:99
ratio the model uses.

This is not the same split as the one between the sarcolemma and the
transverse-tubular system, which is electrical and lives in `Conductances`.
Both are written `_t`; see `state.jl`.
"""
Base.@kwdef struct Anatomy{T}
    # Whole-fiber geometry
    dx::T = 100.0e-4          # µm segment length
    r::T = 20.0e-4            # µm fiber radius (Fig. 2 configuration)
    Vsr_ratio::T = 1.0e-6     # volume:surface ratio, tubular system
    VsrS::T = 4.1e-6          # volume:surface ratio, sarcolemma
    p::T = 0.003              # tubular volume fraction
    ot::T = 0.34              # tubular tortuosity factor
    Ra::T = 0.150             # kΩ·cm myoplasmic resistivity
    Ri::T = 0.125             # kΩ·cm tubular resistivity

    # Half-sarcomere geometry
    Lx::T = 1.1               # µm z-line to m-line
    RR::T = 0.5               # µm myofibril radius
    myo_frac::T = 0.791       # myoplasmic fraction of half-sarcomere volume
    mito_frac::T = 0.159      # mitochondrial fraction
    sr_frac::T = 0.05         # SR fraction
    terminal_frac::T = 0.01   # terminal share of each compartment
end

"""Derived compartment volumes (µm^3), in the order used by the state vector."""
function volumes(a::Anatomy)
    base = a.Lx * pi * a.RR^2
    V0, VsrM, VsrC = a.myo_frac * base, a.mito_frac * base, a.sr_frac * base
    f = a.terminal_frac
    return (
        V_t = f * V0,           # terminal myoplasm
        V_m = (1 - f) * V0,     # bulk myoplasm
        Vm_t = f * VsrM,        # terminal mitochondria
        Vm = (1 - f) * VsrM,    # bulk mitochondria
        Vsr_t = f * VsrC,       # terminal SR
        Vsr = (1 - f) * VsrC,   # bulk SR
    )
end

"""
    geometry(a::Anatomy)

Derived whole-fiber quantities.

- `Area`, `Vol` — membrane area and volume of one axial segment
- `Ait` — tubular access area per unit volume, `p·Vol/Vsr_ratio`
- `scale`, `scale_s` — the factors converting a tubular or sarcolemmal current
  into a concentration change, `1e6·F·(volume:surface ratio)`

Note `Vsr_ratio` is the tubular volume-to-surface ratio and has nothing to do
with the SR volumes returned by [`volumes`](@ref), despite the similar name.
"""
function geometry(a::Anatomy)
    Vol = pi * a.dx * a.r^2
    return (
        Area = 2 * pi * a.r * a.dx,
        Vol = Vol,
        Ait = a.p * Vol / a.Vsr_ratio,
        scale = 1e6 * FARADAY * a.Vsr_ratio,
        scale_s = 1e6 * FARADAY * a.VsrS,
    )
end

"""
    Conductances

Ionic channel conductances and fixed ion concentrations. Tubular conductances
are scaled fractions of the sarcolemmal values.
"""
Base.@kwdef struct Conductances{T}
    C_m::T = 0.58             # µF/cm^2
    T_kelvin::T = 273 + 37.0

    # Sarcolemma
    g_K::T = 21.6
    g_Kir::T = 3.7
    g_Na::T = 268.0
    g_Cl::T = 6.55
    g_NaK::T = 207.0e-6

    # Tubular scaling factors
    nk::T = 0.45
    nir::T = 1.0
    nNa::T = 0.1
    nCl::T = 0.1
    npump::T = 0.1
    g_Ca_t::T = 3.13

    # Fixed ion concentrations (mM)
    Nao::T = 140.0
    Nai::T = 10.0
    Clo::T = 128.0
    Cli::T = 5.7

    tk::T = 559.0             # ms K+ diffusion time constant
end

"""
    ChannelRates

Voltage-dependent gating rate constants for the delayed-rectifier K+, inward
rectifier K+, Na+ and Cl- channels, plus the Na+/K+ pump and DHPR/RyR gating.
"""
Base.@kwdef struct ChannelRates{T}
    # Delayed rectifier K+
    a_n::T = 0.0131
    Van::T = 7.0
    Vn::T = -40.0
    b_n::T = 0.067
    Vbn::T = 40.0
    Vhk::T = -40.0
    Ahk::T = 7.5
    Kk::T = 950.0
    Ks::T = 1.0
    Si::T = 10.0
    sigma::T = 0.4

    # Na+ activation / inactivation
    a_m::T = 0.288
    Vm2::T = -46.0
    Vam::T = 10.0
    b_m::T = 1.38
    Vbm::T = 18.0
    a_h::T = 0.0081
    Vh::T = -45.0
    Vah::T = 14.7
    b_h::T = 4.38
    Vbh::T = 9.0
    Vs::T = -68.0
    As::T = 7.1

    # Chloride channel Boltzmann gate, 1/(1 + exp((V - V_Cl)/Aa)).
    # The half-activation and the slope carry the same value. Setting
    # `ChannelRates(V_Cl = 70.0)` separates them, which cuts the resting
    # chloride current from 14.9 to 9.3 µA/cm^2.
    V_Cl::T = 150.0
    Aa::T = 150.0

    # Na+/K+ pump
    Kmk::T = 1.0
    KmNa::T = 13.0
    Kank::T = 540.0           # Hill coefficient for ATP dependence

    # DHPR / RyR gating. `ca_inactivation = false` removes the calcium-dependent
    # inactivation gate `f_Ca` from the L-type current and RyR release; the gate
    # still evolves as a state but no longer scales either flux.
    ca_inactivation::Bool = true
    K_fCa::T = 1.0
    a_fCa::T = 0.14
    alpha::T = 0.2
    K_RyR::T = 4.5
    Vbar::T = -20.0
    kL::T = 0.002
    kL_m::T = 1000.0
    fallo::T = 0.2

    # RyR release rate constant and its two ROS threshold crossings. The rate
    # falls from i2 to i2_low above ROS_low, and again to i2_high above
    # ROS_high (Eq. 4). Neither threshold is reached in the Figure 2
    # window, where ROS stays below 0.3 uM.
    i2::T = 60.0
    ROS_low::T = 100.0        # uM
    i2_low::T = 3.0
    ROS_high::T = 10000.0     # uM
    i2_high::T = 0.75
end

"""
    Contraction

SR calcium handling, buffering, phosphate accumulation and crossbridge
cycling, for a slow-twitch fiber.
"""
Base.@kwdef struct Contraction{T}
    # SR release and uptake
    Le::T = 0.00004           # µM/(ms·µm^3) SR leak
    vusr::T = 2.4375          # µM/(ms·µm^3) SERCA maximal rate
    Kcsr::T = 0.27            # µM SERCA calcium dissociation constant
    n_S::T = 1.7              # SERCA Hill coefficient
    Kasr::T = 0.02 * 799.6    # µM SERCA ATP dependence, scaled to the ATP IC

    # Calsequestrin
    kCson::T = 0.000004
    kCsoff::T = 0.005
    Cstot::T = 31000.0

    # ATP / Mg buffering
    kCatpon::T = 0.15
    kCatpoff::T = 30.0
    kMatpon::T = 0.0015
    kMatpoff::T = 0.15

    # Intercompartmental diffusion. One constant covers calcium in the
    # myoplasm and in the SR.
    tR::T = 0.75              # µm^3/ms calcium, myoplasmic and SR alike
    tATP::T = 0.375           # µm^3/ms ATP
    tMg::T = 1.5              # µm^3/ms magnesium

    # Troponin
    Ttot::T = 140.0
    kTon::T = 0.04425
    kToff::T = 0.115
    k0on::T = 0.0
    k0off::T = 0.15
    kCaon::T = 0.15
    kCaoff::T = 0.05

    # Crossbridge cycling
    f0::T = 0.5               # attachment
    fp::T = 5.0               # pre-power-stroke detachment
    h0::T = 0.08              # power stroke, forward
    hp::T = 0.06              # power stroke, reverse
    g0::T = 0.04              # post-power-stroke detachment

    # Phosphate
    bbp::T = 0.00000394       # myoplasmic phosphate degradation
    kp::T = 0.00000362        # µm^3/ms transport into SR
    Ap::T = 1.0               # mM^2/ms precipitation
    Bp::T = 0.0001            # mM/ms solubilisation
    PP::T = 6.0               # mM^2 solubility product
    Ptot::T = 1500.0          # µM total phosphate binding sites
end

"""
    Mitochondria

Calcium exchange, Krebs cycle, OXPHOS and ROS parameters (Supplementary Material B).

`V_F1F0` is the maximal ATP synthase rate. The rate law it belongs to (Eq. 12)
is inhibited by ATP but carries no ADP substrate term, which is what lets
mitochondrial ADP go negative during the opening transient — see "Known model
behavior" in the README. `adp_km` is inactive by default and enables a
substrate limitation that removes the excursion.
"""
Base.@kwdef struct Mitochondria{T}
    # General
    C_p::T = 1.8              # µM/mV inner-membrane capacitance / F
    a1::T = 120.0             # NADH consumption to voltage scaling
    a2::T = 3.43              # ATP production to voltage scaling
    f_c::T = 1.0              # free:bound calcium fraction, cytosol
    f_m::T = 0.01             # free:bound calcium fraction, mitochondria
    NADm_tot::T = 2970.0      # µM total pyridine nucleotide
    alpha_c::T = 0.111
    alpham_m::T = 0.139

    # Calcium exchange
    p_1::T = 0.1              # /mV MCU voltage dependence
    p_3::T = 0.075            # /mV leak voltage dependence
    nA::T = 2.8               # MCU cooperativity
    L::T = 130.0              # allosteric equilibrium constant
    K_1::T = 19.0             # µM calcium translocation constant
    K_2::T = 0.38             # µM MCU activation constant
    psi_MCU::T = 91.0         # mV MCU offset membrane potential
    V_MCU::T = 0.0215         # µM/ms
    V_NCX::T = 0.00035        # µM/ms
    k_mPTP::T = 0.000008      # /ms
    Cam_thresh_T::T = 1823.6  # µM mPTP threshold, terminal
    Cam_thresh_B::T = 737.2   # µM mPTP threshold, bulk

    # Metabolism
    K_AGC::T = 0.14           # µM
    p_4::T = 0.01             # /mV
    q_1::T = 1.0
    q_2::T = 0.1              # µM
    V_AGC::T = 0.025          # µM/ms
    k_GLY::T = 0.468          # µM/ms

    # OXPHOS
    q_3::T = 100.0            # µM ETC NADH constant
    q_4::T = 177.0            # mV
    q_5::T = 5.0              # mV
    q_6::T = 10000.0          # µM ATP inhibition of F1F0
    q_7::T = 190.0            # mV
    q_8::T = 8.5              # mV
    q_9::T = 0.0020           # µM/(ms·mV) proton leak, voltage dependent
    q_10::T = -0.030          # µM/ms proton leak, voltage independent
    K_h::T = 150.0            # µM ATP hydrolysis constant
    k_HYD::T = 0.0114417      # µM/ms maximal hydrolysis rate
    V_ANT::T = 8.123          # µM/ms
    V_F1F0::T = 3.6           # µM/ms
    KATP::T = 3.5             # µM
    theta::T = 0.35           # ANT asymmetry
    K_NCX_Na::T = 9.4         # mM NCX sodium constant
    K_NCX_Ca::T = 1.1         # µM NCX calcium constant
    mPTP_gain::T = 12 / 5     # conductance increase above the calcium threshold
    V_AT::T = 0.50915         # /ms
    k_ETC::T = 0.764          # µM/ms

    # ROS
    KROS::T = 81.5            # µM
    Em::T = -337.0            # mV Treberg midpoint
    EmN0::T = -320.0          # mV NAD redox potential
    KmROS::T = -9.9           # µM
    V_ROS::T = 0.0129         # µM/ms

    # Off by default: ADP substrate limitation on F1F0. Set to a positive
    # value to enable J_F1F0 *= ADPm/(adp_km + ADPm).
    adp_km::T = 0.0
end

"""
    FiberParameters

The full parameter set for one fiber.
"""
struct FiberParameters{T}
    anatomy::Anatomy{T}
    conductances::Conductances{T}
    rates::ChannelRates{T}
    contraction::Contraction{T}
    mitochondria::Mitochondria{T}
end

# Written out rather than generated by @kwdef: the defaults reference the
# element type, which @kwdef's non-parametric constructor cannot infer, and its
# generated zero-argument method would clash with the Float64 convenience one.
function FiberParameters{T}(;
    anatomy = Anatomy{T}(),
    conductances = Conductances{T}(),
    rates = ChannelRates{T}(),
    contraction = Contraction{T}(),
    mitochondria = Mitochondria{T}(),
) where {T}
    return FiberParameters{T}(anatomy, conductances, rates, contraction, mitochondria)
end

FiberParameters(; kwargs...) = FiberParameters{Float64}(; kwargs...)
