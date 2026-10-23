"""
The full right-hand side.

`FiberModel` holds the parameters together with everything derived from them
that does not change during a run — compartment volumes, segment geometry and
the two `Membrane` values. `rhs!` then evaluates all 66 derivatives.

Three places where the model departs from a symmetry a reader might assume are
marked in the source where they occur:

  * `dKo/dt` evaluates the *sarcolemmal* sodium-potassium pump at the tubular
    potential `u`, where every other use of it takes the sarcolemmal potential.
  * `dADP/dt` scales the ANT flux by a mitochondria-to-myoplasm volume ratio
    that `dATP/dt` does not, so myoplasmic ATP and ADP do not exchange one for
    one.
  * The tubular calcium equation has no decay term.
"""

"""
    FiberModel(p::FiberParameters, stimulus::Stimulus)

A fiber ready to integrate: parameters plus the quantities derived from them
once, rather than on every right-hand side evaluation.
"""
struct FiberModel{T,V,G}
    parameters::FiberParameters{T}
    stimulus::Stimulus{T}
    sarcolemma::Membrane{T}
    tubule::Membrane{T}
    volumes::V
    geometry::G
end

function FiberModel(p::FiberParameters{T}, stimulus::Stimulus{T} = Stimulus{T}()) where {T}
    return FiberModel(
        p, stimulus,
        sarcolemma(p.conductances), tubule(p.conductances),
        volumes(p.anatomy), geometry(p.anatomy),
    )
end

FiberModel(; stimulus = Stimulus(), kwargs...) =
    FiberModel(FiberParameters(; kwargs...), stimulus)

initial_state(model::FiberModel; kwargs...) =
    initial_state(model.parameters; kwargs...)

"""
    rhs!(dx, x, model::FiberModel, t)

Evaluate all 66 derivatives at state `x` and time `t` in ms, writing into `dx`.

The argument order is the one `OrdinaryDiffEq` expects, so this can be passed
straight to `ODEProblem`. The state vector is `x` rather than `u` because `u`
is the tubular membrane potential throughout the model.
"""
function rhs!(dx, x, model::FiberModel, t)
    p = model.parameters
    a, con, mito = p.anatomy, p.contraction, p.mitochondria
    r = p.rates
    C_m = p.conductances.C_m
    sarco, tub = model.sarcolemma, model.tubule
    vol, geo = model.volumes, model.geometry
    V_t, V_m = vol.V_t, vol.V_m
    Vm_t, Vm = vol.Vm_t, vol.Vm
    Vsr_t, Vsr = vol.Vsr_t, vol.Vsr

    V, n, hk, m, h, S,
    u, n_t, hk_t, m_t, h_t, S_t,
    c_0, o_0, c_1, o_1, c_2, o_2, c_3, o_3, c_4, o_4, f_Ca,
    Cai_t, Cai, CaSR_t, CaSR, CaCS_t, CaCS, CaATP_t, CaATP,
    MgATP_t, MgATP, Mg_t, Mg,
    ATP_t, ATP, ADP_t, ADP,
    CaT, CaCaT, D0, D1, D2, A1, A2,
    P, PSR, PCSR,
    Cam_t, Cam, NADHm_t, NADHm, ADPm_t, ADPm, ATPm_t, ATPm,
    Psi_t, Psi, ROS_t, ROS,
    Cao_t, Ko_t, Ki_t, Ko, Ki = x

    o = o_0 + o_1 + o_2 + o_3 + o_4
    # Calcium-dependent inactivation of the L-type current and RyR release;
    # `ChannelRates(ca_inactivation = false)` removes it from both.
    gate = r.ca_inactivation ? f_Ca : one(f_Ca)
    Ttrop = T0(con, CaT, CaCaT, D0, D1, D2, A1, A2)

    # --- Sarcolemma -------------------------------------------------------
    I_sarco = I_membrane(sarco, r, V, n, hk, m, h, S, Ko, Ki)
    dx[1] = -(I_sarco - model.stimulus(t) + I_trans(a, V, u)) / C_m
    dx[2] = alpha_n(r, V) * (1 - n) - beta_n(r, V) * n
    dx[3] = (hk_inf(r, V) - hk) / tau_hk(r, V)
    dx[4] = alpha_m(r, V) * (1 - m) - beta_m(r, V) * m
    dx[5] = alpha_h(r, V) * (1 - h) - beta_h(r, V) * h
    dx[6] = (S_inf(r, V) - S) / tau_S(r, V)

    # --- Transverse-tubular system ----------------------------------------
    # The axial coupling is asymmetric: the sarcolemma sees (V - u)/Ra, the
    # tubular system the same difference through the access area per volume.
    I_tub = I_membrane(
        tub, r, u, n_t, hk_t, m_t, h_t, S_t, Ko_t, Ki_t;
        o, f_Ca = gate, Cai = Cai_t, Cao = Cao_t, ATP,
    )
    dx[7] = ((V - u) * (geo.Area / (a.Ra * geo.Ait)) - I_tub) / C_m
    dx[8] = alpha_n(r, u) * (1 - n_t) - beta_n(r, u) * n_t
    dx[9] = (hk_inf(r, u) - hk_t) / tau_hk(r, u)
    dx[10] = alpha_m(r, u) * (1 - m_t) - beta_m(r, u) * m_t
    dx[11] = alpha_h(r, u) * (1 - h_t) - beta_h(r, u) * h_t
    dx[12] = (S_inf(r, u) - S_t) / tau_S(r, u)

    # --- DHPR voltage sensor ----------------------------------------------
    # Five closed and five open states. `fallo` is the allosteric factor by
    # which each successive activation step favours the open row.
    kc, kcm = kC(r, u), kC_minus(r, u)
    kL, kLm, fa = r.kL, r.kL_m, r.fallo
    dx[13] = -kL * c_0 + kLm * o_0 - 4 * kc * c_0 + kcm * c_1
    dx[14] = kL * c_0 - kLm * o_0 - (4 * kc / fa) * o_0 + fa * kcm * o_1
    dx[15] = 4 * kc * c_0 - kcm * c_1 - (kL / fa) * c_1 + kLm * fa * o_1 -
             3 * kc * c_1 + 2 * kcm * c_2
    dx[16] = (kL / fa) * c_1 - kLm * fa * o_1 + (4 * kc / fa) * o_0 -
             fa * kcm * o_1 - (3 * kc / fa) * o_1 + 2 * fa * kcm * o_2
    dx[17] = 3 * kc * c_1 - 2 * kcm * c_2 - (kL / fa^2) * c_2 + kLm * fa^2 * o_2 -
             2 * kc * c_2 + 3 * kcm * c_3
    dx[18] = (3 * kc / fa) * o_1 - 2 * fa * kcm * o_2 + (kL / fa^2) * c_2 -
             kLm * fa^2 * o_2 - (2 * kc / fa) * o_2 + 3 * fa * kcm * o_3
    dx[19] = 2 * kc * c_2 - 3 * kcm * c_3 - (kL / fa^3) * c_3 + kLm * fa^3 * o_3 -
             kc * c_3 + 4 * kcm * c_4
    dx[20] = (kL / fa^3) * c_3 - kLm * fa^3 * o_3 + (2 * kc / fa) * o_2 -
             3 * fa * kcm * o_3 - (kc / fa) * o_3 + 4 * fa * kcm * o_4
    dx[21] = kc * c_3 - 4 * kcm * c_4 - (kL / fa^4) * c_4 + kLm * fa^4 * o_4
    dx[22] = (kc / fa) * o_3 - 4 * fa * kcm * o_4 + (kL / fa^4) * c_4 -
             kLm * fa^4 * o_4
    dx[23] = (f_Ca_inf(r, Cai_t) - f_Ca) / tau_fCa(r, Cai_t)

    # --- Fluxes, terminal and bulk ----------------------------------------
    ICa = I_Ca(tub, u, o, gate, Cai_t, Cao_t)
    RyR = J_RyR(r, ROS_t, o, gate, CaSR_t, Cai_t)
    SERCA_t = J_SERCA(con, mito, ROS_t, Cai_t, ATP_t)
    SERCA = J_SERCA(con, mito, ROS, Cai, ATP)
    MCU_t, MCU = J_MCU(mito, Cai_t, Psi_t), J_MCU(mito, Cai, Psi)
    NCX_t, NCX = J_NCX(mito, Cai_t, Cam_t, Psi_t), J_NCX(mito, Cai, Cam, Psi)
    mPTP_t = J_mPTP(mito, Cai_t, Cam_t, Psi_t, mito.Cam_thresh_T)
    mPTP = J_mPTP(mito, Cai, Cam, Psi, mito.Cam_thresh_B)
    ANT_t = J_ANT(mito, ADP_t, ATP_t, Psi_t, ADPm_t, ATPm_t)
    ANT = J_ANT(mito, ADP, ATP, Psi, ADPm, ATPm)
    NaK_t = I_NaK(tub, r, u, Ko_t, ATP)
    HYD_t = J_HYD(mito, con, ROS_t, Cai_t, ATP_t)
    HYD = J_HYD(mito, con, ROS, Cai, ATP, NaK_t)

    # --- Myoplasmic calcium and buffers -----------------------------------
    dx[24] = mito.f_c * (-MCU_t + NCX_t - mPTP_t) / V_t +
             (ICa + RyR + con.Le * (CaSR_t - Cai_t) - SERCA_t) / V_t -
             con.kCatpon * Cai_t * ATP_t + con.kCatpoff * CaATP_t -
             con.tR * (Cai_t - Cai) / V_t
    dx[25] = mito.f_c * (-MCU + NCX - mPTP) / V_m +
             (con.Le * (CaSR - Cai) - SERCA) / V_m +
             con.tR * (Cai_t - Cai) / V_m -
             con.kCatpon * Cai * ATP + con.kCatpoff * CaATP -
             con.kTon * Cai * Ttrop + con.kToff * CaT -
             con.kTon * Cai * CaT + con.kToff * CaCaT -
             con.kTon * Cai * D0 + con.kToff * D1 -
             con.kTon * Cai * D1 + con.kToff * D2

    dx[26] = (-RyR + SERCA_t - con.Le * (CaSR_t - Cai_t)) / Vsr_t -
             con.kCson * CaSR_t * (con.Cstot - CaCS_t) + con.kCsoff * CaCS_t -
             con.tR * (CaSR_t - CaSR) / Vsr_t

    # Calcium-phosphate precipitation in the SR, above and below the
    # solubility product. The 1000 converts the mM-based precipitation rate
    # back into the model's µM calcium.
    precipitating = PSR * 0.001 * CaSR >= con.PP
    dx[27] = SERCA / Vsr - con.Le * (CaSR - Cai) / Vsr +
             con.tR * (CaSR_t - CaSR) / Vsr -
             (con.kCson * CaSR * (con.Cstot - CaCS) - con.kCsoff * CaCS) -
             1000 * (precipitating ?
                     con.Ap * (PSR * 0.001 * CaSR - con.PP) * 0.001 * PSR * CaSR :
                     -con.Bp * PCSR * (con.PP - PSR * 0.001 * CaSR))

    dx[28] = con.kCson * CaSR_t * (con.Cstot - CaCS_t) - con.kCsoff * CaCS_t
    dx[29] = con.kCson * CaSR * (con.Cstot - CaCS) - con.kCsoff * CaCS
    dx[30] = con.kCatpon * Cai_t * ATP_t - con.kCatpoff * CaATP_t -
             con.tATP * (CaATP_t - CaATP) / V_t
    dx[31] = con.kCatpon * Cai * ATP - con.kCatpoff * CaATP +
             con.tATP * (CaATP_t - CaATP) / V_m
    dx[32] = con.kMatpon * Mg_t * ATP_t - con.kMatpoff * MgATP_t -
             con.tATP * (MgATP_t - MgATP) / V_t
    dx[33] = con.kMatpon * Mg * ATP - con.kMatpoff * MgATP +
             con.tATP * (MgATP_t - MgATP) / V_m
    dx[34] = -con.kMatpon * Mg_t * ATP_t + con.kMatpoff * MgATP_t -
             con.tMg * (Mg_t - Mg) / V_t
    dx[35] = -con.kMatpon * Mg * ATP + con.kMatpoff * MgATP +
             con.tMg * (Mg_t - Mg) / V_m

    # --- Myoplasmic adenine nucleotides -----------------------------------
    dx[36] = (ANT_t - HYD_t) / V_t -
             con.kCatpon * Cai_t * ATP_t + con.kCatpoff * CaATP_t -
             con.kMatpon * Mg_t * ATP_t + con.kMatpoff * MgATP_t -
             con.tATP * (ATP_t - ATP) / V_t
    dx[37] = (ANT - HYD) / V_m -
             con.kCatpon * Cai * ATP + con.kCatpoff * CaATP -
             con.kMatpon * Mg * ATP + con.kMatpoff * MgATP +
             con.tATP * (ATP_t - ATP) / V_m
    # The ANT term carries a mitochondria-to-myoplasm volume ratio that the
    # matching ATP equation above does not (Eq. 16), so myoplasmic ATP and ADP
    # do not exchange one for one.
    dx[38] = HYD_t / V_t - (Vm_t / V_t) * ANT_t / V_t -
             con.tATP * (ADP_t - ADP) / V_t
    dx[39] = HYD / V_m - (Vm / V_m) * ANT / V_m +
             con.tATP * (ADP_t - ADP) / V_m

    # --- Troponin and crossbridge cycling ---------------------------------
    dx[40] = con.kTon * Cai * Ttrop - con.kToff * CaT -
             con.kTon * Cai * CaT + con.kToff * CaCaT -
             con.k0on * CaT + con.k0off * D1
    dx[41] = con.kTon * Cai * CaT - con.kToff * CaCaT -
             con.kCaon * CaCaT + con.kCaoff * D2
    dx[42] = -con.kTon * Cai * D0 + con.kToff * D1 +
             con.k0on * Ttrop - con.k0off * D0
    dx[43] = con.kTon * Cai * D0 - con.kToff * D1 +
             con.k0on * CaT - con.k0off * D1 -
             con.kTon * Cai * D1 + con.kToff * D2
    dx[44] = con.kTon * Cai * D1 - con.kToff * D2 +
             con.kCaon * CaCaT - con.kCaoff * D2 -
             con.f0 * D2 + con.fp * A1 + con.g0 * A2
    dx[45] = con.f0 * D2 - con.fp * A1 + con.hp * A2 - con.h0 * A1
    dx[46] = -con.hp * A2 + con.h0 * A1 - con.g0 * A2

    # --- Phosphate --------------------------------------------------------
    # One myoplasmic pool (Senneff & Lowery 2021, Eq. 17): hydrolysis in the
    # bulk space and the power stroke both release phosphate into it, and it
    # exchanges with the SR. The 0.001 factors convert those µM/ms rates into
    # the mM units this chain carries.
    dx[47] = 0.001 * HYD / V_m + 0.001 * (con.h0 * A1 - con.hp * A2) -
             con.bbp * P - con.kp * (P - PSR) / V_m
    transfer = con.kp * (P - PSR) / Vsr
    precip = precipitating ?
             con.Ap * (PSR * 0.001 * CaSR - con.PP) * (0.001 * PSR * CaSR) :
             -con.Bp * PCSR * (con.PP - PSR * 0.001 * CaSR)
    dx[48] = transfer - precip
    dx[49] = precip

    # --- Mitochondria -----------------------------------------------------
    ETC_t, ETC = J_ETC(mito, NADHm_t, Psi_t), J_ETC(mito, NADHm, Psi)
    F1F0_t = J_F1F0(mito, ATPm_t, Psi_t, ADPm_t)
    F1F0 = J_F1F0(mito, ATPm, Psi, ADPm)
    PDH_t, PDH = J_PDH(mito, NADHm_t, Cam_t), J_PDH(mito, NADHm, Cam)
    AGC_t, AGC = J_AGC(mito, Cai_t, Cam_t, Psi_t), J_AGC(mito, Cai, Cam, Psi)

    dx[50] = mito.f_m * (MCU_t - NCX_t + mPTP_t) / Vm_t
    dx[51] = mito.f_m * (MCU - NCX + mPTP) / Vm
    dx[52] = (PDH_t - ETC_t + AGC_t) / Vm_t
    dx[53] = (PDH - ETC + AGC) / Vm
    dx[54] = (ANT_t - F1F0_t) / Vm_t
    dx[55] = (ANT - F1F0) / Vm
    dx[56] = (F1F0_t - ANT_t) / Vm_t
    dx[57] = (F1F0 - ANT) / Vm
    dx[58] = (mito.a1 * ETC_t - mito.a2 * F1F0_t - ANT_t -
              J_Hleak(mito, Psi_t) - NCX_t - 2 * MCU_t - 2 * mPTP_t - AGC_t) / mito.C_p
    dx[59] = (mito.a1 * ETC - mito.a2 * F1F0 - ANT -
              J_Hleak(mito, Psi) - NCX - 2 * MCU - 2 * mPTP - AGC) / mito.C_p
    dx[60] = J_ROS(mito, NADHm_t, Vm_t)
    dx[61] = J_ROS(mito, NADHm, Vm)

    # --- Tubular and extracellular ions -----------------------------------
    # Potassium leaves through both potassium currents and is pumped back at
    # two ions per pump cycle. Internal potassium tracks the external change by
    # a fixed volume ratio rather than being conserved against it.
    # Tubular calcium has no decay term, so only the calcium current moves it.
    dx[62] = ICa / geo.scale
    dx[63] = (I_KIR(tub, r, u, Ko_t, Ki_t) +
              I_KDR(tub, u, n_t, hk_t, Ko_t, Ki_t) - 2 * NaK_t) / geo.scale -
             (Ko_t - Ko) / p.conductances.tk
    dx[64] = dx[63] * (15.5 / 25.0)
    # The sarcolemmal pump is evaluated at the tubular potential here, and at
    # the sarcolemmal potential everywhere else.
    dx[65] = (I_KIR(sarco, r, V, Ko, Ki) +
              I_KDR(sarco, V, n, hk, Ko, Ki) -
              2 * I_NaK(sarco, r, u, Ko)) / geo.scale_s -
             (Ko - Ko_t) / p.conductances.tk
    dx[66] = dx[65] * (15.5 / 25.0)

    return nothing
end
