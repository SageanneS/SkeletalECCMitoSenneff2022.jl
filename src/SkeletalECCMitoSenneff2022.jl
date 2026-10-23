"""
    SkeletalECCMitoSenneff2022

Julia port of the skeletal muscle excitation-contraction coupling model with
mitochondrial calcium handling and calcium-activated OXPHOS from:

  Senneff S, Lowery MM (2022). Computational Model of the Effect of
  Mitochondrial Dysfunction on Excitation-Contraction Coupling in Skeletal
  Muscle. Bulletin of Mathematical Biology 84:123.
  https://doi.org/10.1007/s11538-022-01079-3

`FiberModel` holds a fiber's parameters and `rhs!` evaluates all 66
derivatives, in the argument order `ODEProblem` expects.

Equation numbers in the docstrings are those of the paper. The ionic currents
and the excitation-contraction machinery they drive are set out in the earlier
model this one builds on:

  Senneff S, Lowery MM (2021). Effects of extracellular potassium on calcium
  handling and force generation in a model of excitation-contraction coupling
  in skeletal muscle. Journal of Theoretical Biology 519:110656.
  https://doi.org/10.1016/j.jtbi.2021.110656
"""
module SkeletalECCMitoSenneff2022

export Anatomy, Conductances, ChannelRates, Contraction, Mitochondria,
       FiberParameters, volumes, geometry,
       STATE_NAMES, NSTATES, stateindex, initial_state,
       Stimulus, twitch, period, pulse_times, edge_times,
       J_ETC, J_F1F0, J_ANT, J_Hleak, dADPm_dt,
       NADm, J_MCU, J_NCX, J_mPTP, J_PDH, J_AGC, E_NAD, J_ROS,
       J_RyR, J_SERCA, J_HYD, T0,
       Membrane, sarcolemma, tubule,
       alpha_n, beta_n, hk_inf, tau_hk, alpha_m, beta_m, alpha_h, beta_h,
       S_inf, tau_S, f_Ca_inf, tau_fCa, kC, kC_minus,
       E_K, I_KDR, G_KIR, I_KIR, I_Na, I_Cl, I_NaK, I_Ca, I_membrane, I_trans,
       FiberModel, rhs!,
       force,
       Apoptosis, FiberWithApoptosis, APOPTOSIS_STATE_NAMES, N_APOPTOSIS,
       apoptosis_index, apoptosis_initial_state, apoptosis_rhs!, apoptosis_steady_state,
       motor_unit_ramp

include("parameters.jl")
include("state.jl")
include("stimulus.jl")
include("fluxes.jl")
include("currents.jl")
include("rhs.jl")
include("apoptosis.jl")

"""
    force(u; rest = 0.23, normalizer = 1.0)

Force observable, as plotted in Figure 2j-l: the post-power-stroke filament
concentration `A2` with its resting value removed, optionally normalized.

`u` may be a state vector or a matrix of states with time along the first
dimension. For the percentages plotted in Figure 2j-l, pass the peak value
reached at 125 Hz over the same window as `normalizer` and multiply by 100.
"""
force(u::AbstractVector; rest = 0.23, normalizer = 1.0) =
    (u[A2_INDEX] - rest) / normalizer

force(u::AbstractMatrix; rest = 0.23, normalizer = 1.0) =
    (view(u, :, A2_INDEX) .- rest) ./ normalizer

end # module
