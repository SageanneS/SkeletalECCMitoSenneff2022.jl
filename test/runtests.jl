using SkeletalECCMitoSenneff2022
using Test

include("traces.jl")
include("rhs_reference.jl")

@testset "SkeletalECCMitoSenneff2022" begin

    @testset "state layout" begin
        @test NSTATES == 66
        @test length(unique(STATE_NAMES)) == NSTATES
        @test stateindex(:V) == 1
        @test stateindex(:A2) == 46
        # Phosphate is one myoplasmic pool, not split terminal/bulk like the
        # other myoplasmic species
        @test !(:P_t in STATE_NAMES)
        @test stateindex(:P) == 47
        @test stateindex(:Ki) == NSTATES
    end

    @testset "initial state" begin
        p = FiberParameters()
        u0 = initial_state(p)
        @test length(u0) == NSTATES
        @test all(isfinite, u0)

        # resting concentrations
        @test u0[stateindex(:Cai)] == 0.1
        @test u0[stateindex(:CaSR)] == 1500
        @test u0[stateindex(:ATP)] == 799.6
        @test u0[stateindex(:ADPm)] == 36.4
        @test u0[stateindex(:ATPm)] == 9963.6
        @test u0[stateindex(:Psi)] == 190
        @test u0[stateindex(:A2)] == 0.23

        # gating variables are steady-state at rest, so within [0, 1]
        for g in (:n, :hk, :m, :h, :S, :f_Ca)
            @test 0 <= u0[stateindex(g)] <= 1
        end

        # RyR occupancy is normalized and starts entirely in the closed state
        ryr = (:c_0, :o_0, :c_1, :o_1, :c_2, :o_2, :c_3, :o_3, :c_4, :o_4)
        @test sum(u0[stateindex(s)] for s in ryr) ≈ 1
        @test u0[stateindex(:c_0)] == 1

        # the matrix adenine pool the model conserves
        @test u0[stateindex(:ADPm)] + u0[stateindex(:ATPm)] ≈ 10_000
    end

    @testset "volumes" begin
        v = volumes(Anatomy{Float64}())
        @test all(>(0), values(v))
        # terminal sub-compartments are 1% of each compartment
        @test v.V_t / (v.V_t + v.V_m) ≈ 0.01
        @test v.Vm_t / (v.Vm_t + v.Vm) ≈ 0.01
        @test v.Vsr_t / (v.Vsr_t + v.Vsr) ≈ 0.01
    end

    @testset "stimulus" begin
        s = Stimulus(frequency = 40.0, amplitude = 410.0, width = 0.6)
        @test s(0.0) == 410          # first pulse
        @test s(0.3) == 410          # inside the pulse
        @test s(0.7) == 0            # after it
        @test s(25.0) == 410         # 40 Hz -> 25 ms period
        @test s(25.7) == 0
        @test length(pulse_times(s, (0.0, 500.0))) == 21
        @test period(s) ≈ 25

        # 1 Hz delivers a single pulse inside the 500 ms Figure 2 window
        s1 = Stimulus(frequency = 1.0, amplitude = 410.0, width = 0.6)
        @test length(pulse_times(s1, (0.0, 500.0))) == 1

        tw = twitch()
        @test tw(0.0) == 410
        @test tw(1.0) == 0
        @test length(pulse_times(tw, (0.0, 500.0))) == 1

        # a train that stops mid-run delivers nothing afterwards
        s2 = Stimulus(frequency = 40.0, amplitude = 410.0, width = 0.6, stop = 100.0)
        @test s2(75.0) == 410
        @test s2(125.0) == 0

        @test edge_times(s, (0.0, 50.0)) ⊇ [0.0, 0.6, 25.0, 25.6, 50.0]
    end

    @testset "OXPHOS fluxes" begin
        # Evaluated at the resting state.
        m = Mitochondria{Float64}()
        ADP, ATP, Psi, ADPm, ATPm, NADHm = 2.92, 799.6, 190.0, 36.4, 9963.6, 560.4

        @test J_ETC(m, NADHm, Psi) ≈ 0.04482330476 rtol = 1e-9
        @test J_F1F0(m, ATPm, Psi) ≈ 0.9016409866 rtol = 1e-9
        @test J_ANT(m, ADP, ATP, Psi, ADPm, ATPm) ≈ 0.1556372535 rtol = 1e-9
        @test J_Hleak(m, Psi) ≈ 0.35 rtol = 1e-9
        @test J_ANT(m, ADP, ATP, Psi, 0.0, ATPm) ≈ 0.1557698236 rtol = 1e-9
    end

    @testset "mitochondrial calcium fluxes" begin
        # Reference values evaluated at the resting state.
        m = Mitochondria{Float64}()
        Cai, Cam, Psi = 0.1, 0.1, 190.0

        @test J_MCU(m, Cai, Psi) ≈ 1.24262346281e-5 rtol = 1e-9
        @test J_NCX(m, Cai, Cam, Psi) ≈ 1.59329845922e-5 rtol = 1e-9

        # loaded state, where the nonlinearities are actually exercised
        @test J_MCU(m, 10.0, Psi) ≈ 0.0548258096797 rtol = 1e-9
        @test J_NCX(m, 10.0, 5.0, Psi) ≈ 3.13435762469e-4 rtol = 1e-9

        # uptake and extrusion balance exactly at rest, so net flux is small,
        # and uptake dominates once myoplasmic calcium rises
        @test J_MCU(m, 10.0, Psi) > 100 * J_NCX(m, 10.0, 5.0, Psi)

        # the MCU driving force vanishes at its offset potential
        @test J_MCU(m, Cai, m.psi_MCU) ≈ 0 atol = 1e-15

        # the sodium default matches the constant the rest of the model holds
        @test J_NCX(m, Cai, Cam, Psi; Nai = Conductances{Float64}().Nai) ==
              J_NCX(m, Cai, Cam, Psi)
    end

    @testset "mPTP switches conductance at the calcium threshold" begin
        m = Mitochondria{Float64}()
        Cai, Psi = 0.1, 190.0

        # no gradient at the initial condition, so no flux
        @test J_mPTP(m, Cai, Cai, Psi, m.Cam_thresh_B) == 0

        # low-conductance state, matrix calcium above myoplasmic: efflux
        @test J_mPTP(m, Cai, 100.0, Psi, m.Cam_thresh_B) ≈ -1234.10423409 rtol = 1e-9

        # at the threshold the flux jumps by the 12/5 conductance gain
        @test J_mPTP(m, Cai, m.Cam_thresh_B + 1, Psi, m.Cam_thresh_B) ≈
              -21883.2993438 rtol = 1e-9
        @test J_mPTP(m, Cai, m.Cam_thresh_T + 1, Psi, m.Cam_thresh_T) ≈
              -54093.0492518 rtol = 1e-9

        # the two arms have different thresholds; passing the wrong one changes
        # the answer by exactly the gain, which is why it is a required argument
        below = J_mPTP(m, Cai, m.Cam_thresh_B + 1, Psi, m.Cam_thresh_T)
        @test J_mPTP(m, Cai, m.Cam_thresh_B + 1, Psi, m.Cam_thresh_B) ≈
              m.mPTP_gain * below
    end

    @testset "matrix metabolism" begin
        m = Mitochondria{Float64}()
        NADHm, Cai, Cam, Psi = 560.4, 0.1, 0.1, 190.0

        @test NADm(m, NADHm) ≈ 2409.6
        @test NADm(m, NADHm) + NADHm == m.NADm_tot

        @test J_PDH(m, NADHm, Cam) ≈ 0.189847272727 rtol = 1e-9
        @test J_PDH(m, NADHm, 5.0) ≈ 0.372249554367 rtol = 1e-9
        @test J_AGC(m, Cai, Cam, Psi) ≈ 0.0348223668869 rtol = 1e-9
        @test J_AGC(m, 10.0, 5.0, Psi) ≈ 3.23214914833e-3 rtol = 1e-9

        # matrix calcium drives PDH up and AGC down, which is the mechanism the
        # model uses to couple calcium entry to NADH supply
        @test J_PDH(m, NADHm, 5.0) > J_PDH(m, NADHm, Cam)
        @test J_AGC(m, Cai, 5.0, Psi) < J_AGC(m, Cai, Cam, Psi)

        @test E_NAD(m, NADHm) ≈ -275.133403503 rtol = 1e-9
        # the Nernst slope
        @test 2.303 * 8.31441 * (273 + 37.0) / 96.485 ≈ 61.521549788 rtol = 1e-9

        # ROS accumulates far too slowly to reach any threshold in 500 ms
        Vm = volumes(Anatomy{Float64}()).Vm
        @test 500 * J_ROS(m, NADHm, Vm) < 0.3
        @test 500 * J_ROS(m, NADHm, Vm) < m.KROS
    end

    @testset "SR release and uptake" begin
        c, m, r = Contraction{Float64}(), Mitochondria{Float64}(), ChannelRates{Float64}()
        ROS, Cai, ATP, CaSR = 0.055, 0.1, 799.6, 1500.0
        f_Ca = 1 / (1 + r.a_fCa / r.K_fCa)

        @test f_Ca ≈ 0.877192982456 rtol = 1e-9
        @test J_SERCA(c, m, ROS, Cai, ATP) ≈ 0.16444376461 rtol = 1e-9
        @test J_SERCA(c, m, ROS, 10.0, ATP) ≈ 2.37690102156 rtol = 1e-9

        # all DHPR voltage sensors start closed, so there is no resting release
        @test J_RyR(r, ROS, 0.0, f_Ca, CaSR, Cai) == 0
        @test J_RyR(r, ROS, 1.0, f_Ca, CaSR, Cai) ≈ 78942.1052632 rtol = 1e-9

        # release reverses when the myoplasm holds more calcium than the SR
        @test J_RyR(r, ROS, 1.0, f_Ca, 0.0, Cai) < 0

        # both ROS thresholds step the rate constant down
        @test J_RyR(r, ROS, 1.0, f_Ca, CaSR, Cai) ≈ 78942.1052632 rtol = 1e-9
        @test J_RyR(r, 200.0, 1.0, f_Ca, CaSR, Cai) ≈ 3947.10526316 rtol = 1e-9
        @test J_RyR(r, 20000.0, 1.0, f_Ca, CaSR, Cai) ≈ 986.776315789 rtol = 1e-9
        @test J_SERCA(c, m, 200.0, Cai, ATP) ≈ 0.0483020582385 rtol = 1e-9

        # the SERCA inhibition branch switches on exactly at KROS
        @test J_SERCA(c, m, prevfloat(m.KROS), Cai, ATP) ==
              J_SERCA(c, m, 0.0, Cai, ATP)
        @test J_SERCA(c, m, m.KROS, Cai, ATP) < J_SERCA(c, m, 0.0, Cai, ATP)
    end

    @testset "matrix ADP is unbounded below" begin
        m = Mitochondria{Float64}()
        ADP, ATP, Psi, ATPm = 2.92, 799.6, 190.0, 9963.6
        Vm_t = volumes(Anatomy{Float64}()).Vm_t

        # J_F1F0 carries no ADP term, so at zero ADP the derivative is still
        # strongly negative: zero is not a barrier and the state passes through.
        @test J_F1F0(m, ATPm, Psi) == J_F1F0(m, ATPm, Psi, 0.0)
        @test dADPm_dt(m, ADP, ATP, Psi, 0.0, ATPm, Vm_t) < 0

        # the derivative is essentially independent of ADPm near zero
        d0 = dADPm_dt(m, ADP, ATP, Psi, 0.0, ATPm, Vm_t)
        d36 = dADPm_dt(m, ADP, ATP, Psi, 36.4, ATPm, Vm_t)
        @test isapprox(d0, d36; rtol = 1e-3)

        # predicted zero crossing from the resting initial condition
        @test 36.4 / abs(d36) ≈ 0.067 atol = 0.005

        # enabling the optional substrate limitation makes zero an equilibrium
        mfix = Mitochondria{Float64}(adp_km = 10.0)
        @test J_F1F0(mfix, ATPm, Psi, 0.0) == 0
        @test dADPm_dt(mfix, ADP, ATP, Psi, 0.0, ATPm, Vm_t) > 0
    end

    @testset "gating rates" begin
        # Evaluated at the resting potential and at +20 mV, so every voltage
        # dependence is exercised rather than sampled once near rest.
        r = ChannelRates{Float64}()

        @test alpha_n(r, -78.1) ≈ 0.00216908595718 rtol = 1e-9
        @test beta_n(r, -78.1) ≈ 0.173676195376 rtol = 1e-9
        @test hk_inf(r, -78.1) ≈ 0.993818539108 rtol = 1e-9
        @test tau_hk(r, -78.1) ≈ 4391.24001382 rtol = 1e-9
        @test alpha_m(r, -78.1) ≈ 0.388778606238 rtol = 1e-9
        @test beta_m(r, -78.1) ≈ 8.21052470997 rtol = 1e-9
        @test alpha_h(r, -78.1) ≈ 0.0769814698775 rtol = 1e-9
        @test beta_h(r, -78.1) ≈ 0.107992455573 rtol = 1e-9
        @test S_inf(r, -78.1) ≈ 0.80573554992 rtol = 1e-9
        @test tau_S(r, -78.1) ≈ 253090.178351 rtol = 1e-9

        @test alpha_n(r, 20.0) ≈ 0.786148929488 rtol = 1e-9
        @test beta_n(r, 20.0) ≈ 0.0149497207299 rtol = 1e-9
        @test hk_inf(r, 20.0) ≈ 3.35350130466e-4 rtol = 1e-9
        @test tau_hk(r, 20.0) ≈ 97.286301359 rtol = 1e-9
        @test alpha_m(r, 20.0) ≈ 19.0338930998 rtol = 1e-9
        @test beta_m(r, 20.0) ≈ 0.035274915825 rtol = 1e-9
        @test alpha_h(r, 20.0) ≈ 9.73050250896e-5 rtol = 1e-9
        @test beta_h(r, 20.0) ≈ 4.37680415391 rtol = 1e-9
        @test S_inf(r, 20.0) ≈ 4.14184035366e-6 rtol = 1e-9
        @test tau_S(r, 20.0) ≈ 12561.4990055 rtol = 1e-9

        @test kC(r, -78.1) ≈ 0.0199111782892 rtol = 1e-9
        @test kC_minus(r, -78.1) ≈ 0.502230448382 rtol = 1e-9
        @test kC(r, 20.0) ≈ 0.303773177752 rtol = 1e-9
        @test kC_minus(r, 20.0) ≈ 0.0329192987808 rtol = 1e-9
        # the two rates cross where the DHPR sensor is half activated
        @test kC(r, r.Vbar) == kC_minus(r, r.Vbar)

        @test f_Ca_inf(r, 0.1) ≈ 0.909090909091 rtol = 1e-9
        @test tau_fCa(r, 0.1) ≈ 6.49350649351 rtol = 1e-9

        # depolarization opens the sodium and potassium activation gates and
        # shuts both inactivation gates
        @test alpha_n(r, 20.0) > alpha_n(r, -78.1)
        @test alpha_m(r, 20.0) > alpha_m(r, -78.1)
        @test hk_inf(r, 20.0) < hk_inf(r, -78.1)
        @test S_inf(r, 20.0) < S_inf(r, -78.1)

        # the resting initial condition does not start f_Ca at steady state
        @test initial_state(FiberParameters())[stateindex(:f_Ca)] != f_Ca_inf(r, 0.1)
    end

    @testset "ionic currents" begin
        c, r = Conductances{Float64}(), ChannelRates{Float64}()
        sarco, tub = sarcolemma(c), tubule(c)
        Ko, Ki, ATP = 4.0, 154.5, 799.6

        @test sarco.E_Na ≈ 70.4988696906 rtol = 1e-9
        @test sarco.E_Cl ≈ -83.1212527247 rtol = 1e-9
        # the two membranes see the same sodium and chloride concentrations
        @test tub.E_Na == sarco.E_Na
        @test tub.E_Cl == sarco.E_Cl

        # gates at their resting steady state, evaluated at both potentials
        n = alpha_n(r, -78.1) / (alpha_n(r, -78.1) + beta_n(r, -78.1))
        hk = hk_inf(r, -78.1)
        m = alpha_m(r, -78.1) / (alpha_m(r, -78.1) + beta_m(r, -78.1))
        h = alpha_h(r, -78.1) / (alpha_h(r, -78.1) + beta_h(r, -78.1))
        S = S_inf(r, -78.1)
        @test n ≈ 0.0123351956944 rtol = 1e-9

        @test G_KIR(sarco, r, -78.1, Ko, Ki) ≈ 0.269041811692 rtol = 1e-9
        @test I_KDR(sarco, -78.1, n, hk, Ko, Ki) ≈ 9.69572944481e-6 rtol = 1e-9
        @test I_KIR(sarco, r, -78.1, Ko, Ki) ≈ 5.24874225112 rtol = 1e-9
        @test I_Na(sarco, -78.1, m, h, S) ≈ -1.23405860319 rtol = 1e-9
        @test I_Cl(sarco, r, -78.1) ≈ 14.9161579232 rtol = 1e-9
        @test I_NaK(sarco, r, -78.1, Ko) ≈ 0.00308526173283 rtol = 1e-9

        @test I_KDR(tub, -78.1, n, hk, Ko, Ki) ≈ 4.36307825016e-6 rtol = 1e-9
        @test I_KIR(tub, r, -78.1, Ko, Ki) ≈ 5.24874225112 rtol = 1e-9
        @test I_Na(tub, -78.1, m, h, S) ≈ -0.123405860319 rtol = 1e-9
        @test I_Cl(tub, r, -78.1) ≈ 1.49161579232 rtol = 1e-9
        @test I_NaK(tub, r, -78.1, Ko, ATP) ≈ 1.84157605373e-4 rtol = 1e-9

        @test G_KIR(sarco, r, 20.0, Ko, Ki) ≈ 0.00469460535135 rtol = 1e-9
        @test I_KDR(sarco, 20.0, n, hk, Ko, Ki) ≈ 5.84501532169e-5 rtol = 1e-9
        @test I_KIR(sarco, r, 20.0, Ko, Ki) ≈ 0.552127937555 rtol = 1e-9
        @test I_Na(sarco, 20.0, m, h, S) ≈ -0.41937441868 rtol = 1e-9
        @test I_Cl(sarco, r, 20.0) ≈ 165.96155964 rtol = 1e-9
        @test I_NaK(sarco, r, 20.0, Ko) ≈ 0.00520202274223 rtol = 1e-9
        @test I_NaK(tub, r, 20.0, Ko, ATP) ≈ 3.10505925999e-4 rtol = 1e-9

        f_Ca = 1 / (1 + r.a_fCa / r.K_fCa)
        @test I_Ca(tub, -78.1, 1.0, f_Ca, 0.1, 1300.0) ≈ -909.211661313 rtol = 1e-9
        @test I_Ca(tub, 20.0, 1.0, f_Ca, 0.1, 1300.0) ≈ -639.866924471 rtol = 1e-9
        # there is no L-type calcium current on the sarcolemma
        @test I_Ca(sarco, -78.1, 1.0, f_Ca, 0.1, 1300.0) == 0

        @test I_trans(Anatomy{Float64}(), -70.0, -78.1) ≈ 54 rtol = 1e-12
        @test I_trans(Anatomy{Float64}(), -78.1, -78.1) == 0

        # the inward rectifier shuts down on depolarization, which is what
        # makes it a resting conductance rather than a repolarizing one
        @test G_KIR(sarco, r, 20.0, Ko, Ki) < G_KIR(sarco, r, -78.1, Ko, Ki) / 50

        # every current reverses at its own reversal potential
        @test I_Na(sarco, sarco.E_Na, m, h, S) ≈ 0 atol = 1e-12
        @test I_Cl(sarco, r, sarco.E_Cl) ≈ 0 atol = 1e-12
        @test I_KDR(sarco, E_K(sarco, Ko, Ki), n, hk, Ko, Ki) ≈ 0 atol = 1e-12
    end

    @testset "membrane scaling and the ATP-dependent tubular pump" begin
        c, r = Conductances{Float64}(), ChannelRates{Float64}()
        sarco, tub = sarcolemma(c), tubule(c)

        # the tubular arm is the sarcolemmal one at scaled conductances
        @test tub.g_K == c.nk * sarco.g_K
        @test tub.g_Kir == c.nir * sarco.g_Kir
        @test tub.g_Na == c.nNa * sarco.g_Na
        @test tub.g_Cl == c.nCl * sarco.g_Cl
        @test tub.g_NaK == c.npump * sarco.g_NaK
        @test sarco.g_Ca == 0
        @test tub.g_Ca == c.g_Ca_t

        # only the tubular pump has an ATP dependence, so the tubular call
        # needs ATP and the sarcolemmal one ignores it
        @test_throws ArgumentError I_NaK(tub, r, -78.1, 4.0)
        @test I_NaK(sarco, r, -78.1, 4.0, 799.6) == I_NaK(sarco, r, -78.1, 4.0)
        @test I_NaK(tub, r, -78.1, 4.0, 799.6) < I_NaK(tub, r, -78.1, 4.0, 1e9)

        # the total is the sum of its parts
        n, hk = 0.0123351956944, hk_inf(r, -78.1)
        m = alpha_m(r, -78.1) / (alpha_m(r, -78.1) + beta_m(r, -78.1))
        h = alpha_h(r, -78.1) / (alpha_h(r, -78.1) + beta_h(r, -78.1))
        S = S_inf(r, -78.1)
        @test I_membrane(sarco, r, -78.1, n, hk, m, h, S, 4.0, 154.5) ≈
              I_KDR(sarco, -78.1, n, hk, 4.0, 154.5) +
              I_KIR(sarco, r, -78.1, 4.0, 154.5) +
              I_Na(sarco, -78.1, m, h, S) +
              I_Cl(sarco, r, -78.1) +
              I_NaK(sarco, r, -78.1, 4.0)
    end

    @testset "the chloride gate half-activation is a parameter" begin
        # The half-activation defaults to the slope value; separating them
        # cuts the resting chloride current by a third.
        sarco = sarcolemma(Conductances{Float64}())
        defaults = ChannelRates{Float64}()
        separated = ChannelRates{Float64}(V_Cl = 70.0)

        @test defaults.V_Cl == defaults.Aa
        @test I_Cl(sarco, defaults, -78.1) ≈ 14.9161579232 rtol = 1e-9
        @test I_Cl(sarco, separated, -78.1) < I_Cl(sarco, defaults, -78.1)
        @test I_Cl(sarco, separated, -78.1) ≈ 9.26 rtol = 0.01
    end

    @testset "the right-hand side matches the reference derivatives" begin
        # The strongest check in the suite: all 66 derivatives at once, rather
        # than one flux at a time.
        model = FiberModel()
        x0 = initial_state(model)
        dx = similar(x0)

        rhs!(dx, x0, model, 0.0)
        for name in STATE_NAMES
            @test dx[stateindex(name)] ≈ getproperty(RHS_AT_IC_STIM, name) rtol = 1e-9 atol = 1e-14
        end

        rhs!(dx, x0, model, 5.0)
        for name in STATE_NAMES
            @test dx[stateindex(name)] ≈ getproperty(RHS_AT_IC_NOSTIM, name) rtol = 1e-9 atol = 1e-14
        end
    end

    @testset "the stimulus reaches only the sarcolemmal potential" begin
        model = FiberModel()
        x0 = initial_state(model)
        on, off = similar(x0), similar(x0)
        rhs!(on, x0, model, 0.0)      # inside the leading pulse
        rhs!(off, x0, model, 5.0)     # between pulses

        @test on[stateindex(:V)] != off[stateindex(:V)]
        @test on[stateindex(:V)] - off[stateindex(:V)] ≈
              model.stimulus.amplitude / model.parameters.conductances.C_m
        for name in STATE_NAMES
            name === :V && continue
            @test on[stateindex(name)] == off[stateindex(name)]
        end

        # a fiber given no stimulus sees the between-pulses derivative always
        quiet = FiberModel(FiberParameters(), Stimulus(amplitude = 0.0))
        dq = similar(x0)
        rhs!(dq, x0, quiet, 0.0)
        @test dq ≈ off
    end

    @testset "conserved quantities stay conserved" begin
        model = FiberModel()
        x0 = initial_state(model)
        dx = similar(x0)
        rhs!(dx, x0, model, 0.0)

        # the matrix adenine pool, in both sub-compartments
        @test dx[stateindex(:ADPm_t)] + dx[stateindex(:ATPm_t)] ≈ 0 atol = 1e-12
        @test dx[stateindex(:ADPm)] + dx[stateindex(:ATPm)] ≈ 0 atol = 1e-12

        # DHPR occupancy: ten states with no source or sink between them
        ryr = (:c_0, :o_0, :c_1, :o_1, :c_2, :o_2, :c_3, :o_3, :c_4, :o_4)
        @test sum(dx[stateindex(s)] for s in ryr) ≈ 0 atol = 1e-12

        # phosphate moving into the SR precipitate leaves the soluble pool
        @test dx[stateindex(:PSR)] + dx[stateindex(:PCSR)] ≈
              model.parameters.contraction.kp *
              (x0[stateindex(:P)] - x0[stateindex(:PSR)]) /
              model.volumes.Vsr

        # magnesium binds ATP one for one
        @test dx[stateindex(:Mg_t)] + dx[stateindex(:MgATP_t)] ≈ 0 atol = 1e-12
    end

    @testset "calcium-dependent inactivation can be switched off" begin
        on = FiberModel(FiberParameters())
        off = FiberModel(FiberParameters(rates = ChannelRates(ca_inactivation = false)))
        x = initial_state(on)
        # put the sensor in an open state with the gate partly closed, so the
        # gate has something to scale
        x[stateindex(:o_4)] = 0.5
        x[stateindex(:c_0)] = 0.5
        x[stateindex(:f_Ca)] = 0.4
        x[stateindex(:u)] = 0.0
        don, doff = similar(x), similar(x)
        rhs!(don, x, on, 5.0)
        rhs!(doff, x, off, 5.0)

        # the L-type current is exactly 1/0.4 larger without the gate, and the
        # SR loses calcium faster through the ungated release
        @test doff[stateindex(:Cao_t)] / don[stateindex(:Cao_t)] ≈ 1 / 0.4 rtol = 1e-9
        @test doff[stateindex(:CaSR_t)] < don[stateindex(:CaSR_t)]
        # the gate itself still evolves either way
        @test doff[stateindex(:f_Ca)] == don[stateindex(:f_Ca)]
        # nothing outside the calcium system sees the switch
        @test doff[stateindex(:V)] == don[stateindex(:V)]
    end

    @testset "the right-hand side allocates nothing" begin
        # It is called millions of times per run, so a boxed intermediate here
        # would dominate the cost of a simulation.
        model = FiberModel()
        x = initial_state(model)
        dx = similar(x)
        rhs!(dx, x, model, 0.0)                       # compile first
        @test (@allocated rhs!(dx, x, model, 0.0)) == 0
    end

    @testset "the model integrates from its initial condition" begin
        # A short forward Euler run, small enough to stay stable without a
        # solver dependency. This is a smoke test of the whole right-hand side,
        # not a substitute for the reference traces.
        model = FiberModel(FiberParameters(), twitch())
        x = initial_state(model)
        dx = similar(x)
        dt = 1e-5
        for step in 0:19_999
            rhs!(dx, x, model, step * dt)
            @. x += dt * dx
        end

        @test all(isfinite, x)
        # the twitch fires and repolarizes within the first 0.2 ms of pulse
        @test x[stateindex(:V)] > -78.1
        # calcium is released into the terminal myoplasm
        @test x[stateindex(:Cai_t)] > 0.1
        # matrix ADP has already been driven negative, as documented in the
        # README under "Known model behavior"
        @test x[stateindex(:ADPm_t)] < 0
    end

    @testset "an integrated 20 ms trajectory matches the reference" begin
        # A full action potential and the rise of the calcium transient,
        # compared state by state at every sample.
        X, dt = load_reference()
        @test size(X, 2) == TRACE_NSTATES == NSTATES + 1
        @test traceindex(:A2) == stateindex(:A2)      # agree before P_t
        @test traceindex(:P) == stateindex(:P) + 1    # shifted after it

        stim = Stimulus(frequency = 40.0, amplitude = 410.0, width = 0.6)
        @test first_sample(X) ≈ initial_state(FiberParameters())

        sol = integrate_like(X, stim, dt)
        @test SciMLBase.successful_retcode(sol)
        @test length(sol.t) == size(X, 1)

        for name in STATE_NAMES
            name in PHOSPHATE_CHAIN && continue
            @test state_error(sol, X, name) < 1e-5
        end

        # The phosphate chain is the one place the model and this trace
        # differ, and the gap is already visible at 20 ms: see PHOSPHATE_CHAIN.
        @test 0.05 < state_error(sol, X, :P) < 0.1
        @test state_error(sol, X, :PSR) < 1e-3
        @test state_error(sol, X, :PCSR) < 1e-6

        @test maximum(u[stateindex(:V)] for u in sol.u) ≈
              maximum(column(X, :V)) rtol = 1e-6
        @test maximum(u[stateindex(:Cai_t)] for u in sol.u) ≈
              maximum(column(X, :Cai_t)) rtol = 1e-6

        # the window does contain a spike and a release, so the agreement above
        # is not agreement about a fiber sitting still
        @test maximum(column(X, :V)) > 60
        @test maximum(column(X, :Cai_t)) > 40
    end

    @testset "a single-pool 20 ms trajectory matches on every state" begin
        # The one trajectory whose phosphate is a single myoplasmic pool, as the
        # model's is. Here the phosphate chain has to agree along with
        # everything else, which is what separates a formulation difference
        # from a mistake in the phosphate equations.
        X, dt = load_one_pool_reference()
        @test size(X, 2) == NSTATES

        model, x0 = one_pool_setup()
        @test X[1, :] ≈ x0

        sol = integrate_like(X, model, x0, dt)
        @test SciMLBase.successful_retcode(sol)
        @test length(sol.t) == size(X, 1)

        for name in STATE_NAMES
            @test state_error(sol, X, name) < 1e-6
        end
        for name in PHOSPHATE_CHAIN
            @test state_error(sol, X, name) < 1e-8
        end

        # phosphate does move over the window, so the agreement is not trivial
        @test maximum(column(X, :P)) > 1.1 * minimum(column(X, :P))
        @test maximum(column(X, :V)) > 60
        @test maximum(column(X, :Cai_t)) > 40
    end

    @testset "calcium-stimulated apoptosis" begin
        a = Apoptosis()
        y0 = apoptosis_initial_state(a)
        @test length(y0) == N_APOPTOSIS == 11
        @test apoptosis_index(:Stress) == NSTATES + 1
        @test apoptosis_index(:BECN1P) == NSTATES + 11

        dy = similar(y0)
        apoptosis_rhs!(dy, y0, a, 0.1)
        # stress builds at k_sb and is relieved in proportion to autophagy
        @test dy[1] ≈ a.k_sb - (a.k_rb + a.k_ra * 0.774) * 0.03
        # no caspase, so the beclin scaffold is untouched
        @test dy[10] == 0
        # at rest BH3 sits below the mitochondrial BCL2 threshold: caspase stays off
        @test dy[9] == 0

        # raising BH3 above the threshold switches caspase toward 1
        y = copy(y0); y[8] = a.BCL2_mit + 0.01
        apoptosis_rhs!(dy, y, a, 0.1)
        @test dy[9] ≈ a.gamma_C * (1 - 0)
        # and a fiber with a lower threshold reaches it sooner
        low = Apoptosis(BCL2_mit = 0.05)
        apoptosis_rhs!(dy, y0, low, 0.1)
        @test dy[9] ≈ low.gamma_C

        # high myoplasmic calcium drives BH3 up and mTOR down
        apoptosis_rhs!(dy, y0, a, 5.0)
        @test dy[8] > 0
        @test dy[6] < 0

        # the coupled model reproduces the fiber's derivatives exactly and
        # appends the apoptosis ones
        fiber = FiberModel()
        coupled = FiberWithApoptosis(fiber, a)
        x0 = initial_state(coupled)
        @test length(x0) == NSTATES + N_APOPTOSIS
        @test x0[1:NSTATES] == initial_state(fiber)
        dx = similar(x0)
        rhs!(dx, x0, coupled, 0.0)
        dfiber = similar(initial_state(fiber))
        rhs!(dfiber, initial_state(fiber), fiber, 0.0)
        @test dx[1:NSTATES] == dfiber
        apoptosis_rhs!(dy, y0, a, x0[stateindex(:Cai)])
        @test dx[NSTATES + 1:end] == dy
        @test (@allocated rhs!(dx, x0, coupled, 0.0)) == 0

        # at constant calcium the cycle settles; caspase is off below about
        # 1 µM and on above it, and BH3 rises monotonically with calcium
        ss = [apoptosis_steady_state(a, c; tend = 3000.0) for c in (0.5, 0.9, 1.0, 1.5)]
        @test ss[1][9] ≈ 0 atol = 1e-6
        @test ss[2][9] ≈ 0 atol = 1e-6
        @test ss[3][9] ≈ 1 atol = 1e-6
        @test ss[4][9] ≈ 1 atol = 1e-6
        @test issorted([s[8] for s in ss])
        @test ss[2][8] < a.BCL2_mit < ss[3][8]

        # Eq. 18: the ramp runs from the lower bound at unit 1 toward the upper
        # bound, in the form the paper's population uses
        @test motor_unit_ramp(1, 24.8, 40.6) ≈ 24.8 + (40.6 - 24.8)^(-0.01) * 100^(-0.01) / 100
        @test motor_unit_ramp(1, 24.8, 40.6) < motor_unit_ramp(50, 24.8, 40.6) < motor_unit_ramp(100, 24.8, 40.6) < 40.6
        @test motor_unit_ramp(1, 21.0, 841.0) ≈ 21.0 atol = 0.1
    end

    @testset "force observable" begin
        p = FiberParameters()
        u0 = initial_state(p)
        @test force(u0) ≈ 0 atol = 1e-12          # rest maps to zero force
        u = copy(u0)
        u[stateindex(:A2)] = 0.23 + 3.8472
        @test force(u; normalizer = 3.8472) ≈ 1
    end

    if figure2_available()
        @testset "Figure 2 targets" begin
            X1, X40, X125 = load_figure2("f2_1hz"),
                            load_figure2("f2_40hz"),
                            load_figure2("f2_125hz")
            @test size(X1, 2) == TRACE_NSTATES

            # action potential counts over the 500 ms window
            @test count_aps(X1) == 1
            @test count_aps(X40) == 20
            @test count_aps(X125) == 63

            # peak mitochondrial : myoplasmic calcium; the paper reports
            # 0.50 / 0.75 / 0.95
            @test calcium_ratio(X1) ≈ 0.533 atol = 0.02
            @test calcium_ratio(X40) ≈ 0.709 atol = 0.02
            @test calcium_ratio(X125) ≈ 0.971 atol = 0.02

            # force, normalized to the 125 Hz peak; the paper reports
            # ~4% / ~40% / 100%
            norm = force_peak(X125)
            @test norm ≈ 3.8472 atol = 0.01
            @test 100 * force_peak(X1) / norm ≈ 4.3 atol = 0.3
            @test 100 * force_peak(X40) / norm ≈ 33.2 atol = 1.0

            # the twitch peaks at ~19 ms, matching panel (j)
            @test argmax(column(X1, :A2)) * FIGURE2_DT ≈ 19.4 atol = 1.0

            # matrix ADP goes negative in every condition while the adenine
            # pool stays conserved
            for X in (X1, X40, X125)
                @test minimum(column(X, :ADPm_t)) < 0
                pool = column(X, :ADPm_t) .+ column(X, :ATPm_t)
                @test all(p -> isapprox(p, 10_000; rtol = 1e-6), pool)
            end
        end

        @testset "Figure 2 integrated over the full 500 ms" begin
            # Each trajectory is ~380 MB, so handle one condition at a time and
            # keep only the scalar needed afterwards.
            peaks = map(FIGURE2_CASES) do case
                X = load_figure2(case.tag)
                sol = integrate_like(X, case.stimulus, FIGURE2_DT)
                @test SciMLBase.successful_retcode(sol)
                @test length(sol.t) == size(X, 1)

                # Every state outside the phosphate chain, over the full 500 ms.
                for name in STATE_NAMES
                    name in PHOSPHATE_CHAIN && continue
                    @test state_error(sol, X, name) < 1e-4
                end

                # The phosphate chain cannot match a trace that feeds `P` from
                # a terminal pool, and the gap falls off down the chain.
                @test 0.3 < state_error(sol, X, :P) < 0.5
                @test state_error(sol, X, :PSR) < 0.1
                @test state_error(sol, X, :PCSR) < 1e-3

                # It does not reach calcium or force, which is what the figure
                # is actually about.
                ratio = maximum(u[stateindex(:Cam)] for u in sol.u) /
                        maximum(u[stateindex(:Cai)] for u in sol.u)
                @test ratio ≈ calcium_ratio(X) rtol = 1e-4

                force_peak(sol)
            end

            # Force percentages, normalized to the 125 Hz peak as in Figure 2j-l
            @test peaks[3] ≈ 3.8472 atol = 0.01
            percent = 100 .* peaks ./ peaks[3]
            @test percent[1] ≈ 4.30 atol = 0.05
            @test percent[2] ≈ 33.22 atol = 0.05
            @test percent[3] ≈ 100.0 atol = 1e-9
        end
    else
        @info "500 ms trajectories not found; skipping the Figure 2 tests. " *
              "Point SKELETALECCMITO_TRACE_DIR at them to enable."
    end
end
