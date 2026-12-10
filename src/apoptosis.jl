"""
Calcium-stimulated apoptosis (§2.6, Eqs. 19–20).

An autophagy–apoptosis cycle (Tavassoly et al. 2015) coupled to one fiber
through its bulk myoplasmic calcium. Internal stress `Stress` builds at a
constant rate and is relieved by autophagy `Atphg`. Calcium and stress drive
the pro-apoptotic protein `BH3`; once it exceeds the fiber's mitochondrial
BCL2 level, caspase `CASP` switches on and degrades the autophagy scaffold
`BECN1T`. Caspase at 1 is apoptosis, at 0 autophagy.

Eleven states, appended after the fiber's 64 when a `FiberWithApoptosis` is
integrated. Rates are per millisecond, on the fiber's clock.
"""

"""
    Apoptosis

Parameters of the autophagy–apoptosis cycle. `BCL2_mit` is the caspase
threshold; the paper draws it per fiber from a normal distribution with mean
0.1 and standard deviation 0.03. Myoplasmic calcium enters the BH3 and mTOR
inputs divided by `Ca_scale` (µM). Tavassoly et al. 2015 give cytoplasmic
calcium in arbitrary units, 0.40 at rest and at most 2; `Ca_scale` converts µM
to those units so that the peak calcium of a control fiber in the whole-muscle
protocol is 1. At the mean threshold caspase switches on at a constant calcium
of 1.15 µM.
"""
Base.@kwdef struct Apoptosis{T}
    # stress and autophagy
    k_sb::T = 0.1
    k_rb::T = 1.0
    k_ra::T = 10.0
    k_a::T = 2.0
    k_da::T = 0.3
    # kinases
    gamma_J::T = 1.0
    sigma_J::T = 5.0
    w_JNK0::T = -0.5
    w_JNKS::T = 0.3
    gamma_D::T = 1.0
    sigma_D::T = 10.0
    w_DAPK0::T = -0.3
    w_DAPKS::T = 0.1
    # BCL2 phosphorylation
    gamma_B::T = 0.5
    sigma_B::T = 2.0
    w_BCL2P0::T = -0.8
    w_BCL2PJNK::T = 1.0
    BCL2T::T = 3.0
    # mTOR and ATG13
    gamma_T::T = 1.0
    sigma_T::T = 10.0
    w_MTOR0::T = 2.0
    w_MTORCa::T = -10.0
    gamma_G::T = 1.0
    sigma_G::T = 4.0
    w_ATG130::T = 0.0
    w_ATG13MTOR::T = -1.0
    # BH3 and caspase
    gamma_H::T = 0.2
    sigma_H::T = 1.0
    w_BH30::T = -5.0
    w_BH3S::T = 0.1
    w_BH3Ca::T = 11.0
    gamma_C::T = 1.0
    BCL2_mit::T = 0.1
    # Beclin-1
    gamma_L::T = 10.0
    sigma_L::T = 1.0
    w_BECN1P0::T = -0.3
    w_BECN1PDAPK::T = 0.2
    k_casp::T = 2.5
    IP3RT::T = 1.0
    Ca_scale::T = 4.5         # µM
end

const APOPTOSIS_STATE_NAMES = (
    :Stress, :Atphg, :JNK, :DAPK, :BCL2P, :MTOR, :ATG13, :BH3, :CASP, :BECN1T, :BECN1P,
)

const N_APOPTOSIS = length(APOPTOSIS_STATE_NAMES)

"""
    apoptosis_index(name) -> Int

Index of an apoptosis state within the coupled state vector of a
`FiberWithApoptosis`, after the fiber's `NSTATES`.
"""
function apoptosis_index(name::Symbol)
    i = findfirst(==(name), APOPTOSIS_STATE_NAMES)
    i === nothing && error("$name is not an apoptosis state")
    return NSTATES + i
end

"""Resting values of the eleven apoptosis states, in `APOPTOSIS_STATE_NAMES` order."""
apoptosis_initial_state(::Apoptosis{T}) where {T} =
    T[0.03, 0.774, 0.079, 0.046, 0.573, 0.592, 0.085, 0.055, 0.0, 3.0, 0.898]

sigmoid(x) = inv(1 + exp(-x))

"""
    apoptosis_rhs!(dy, y, a::Apoptosis, Cai)

Derivatives of the eleven apoptosis states `y` given bulk myoplasmic calcium
`Cai` in µM.
"""
function apoptosis_rhs!(dy, y, a::Apoptosis, Cai)
    Stress, Atphg, JNK, DAPK, BCL2P, MTOR, ATG13, BH3, CASP, BECN1T, BECN1P = y
    ca = Cai / a.Ca_scale

    BCL2U = a.BCL2T - BCL2P
    BECN1U = BECN1T - BECN1P
    LIGT = a.IP3RT + BECN1U
    LIGF = max(zero(LIGT), LIGT - BCL2U)
    BECN1F = BECN1U * (LIGF / LIGT)

    dy[1] = a.k_sb - (a.k_rb + a.k_ra * Atphg) * Stress
    dy[2] = a.k_a * (BECN1F + BECN1P) * ATG13 - a.k_da * Atphg
    dy[3] = a.gamma_J * (sigmoid(a.sigma_J * (a.w_JNK0 + a.w_JNKS * Stress)) - JNK)
    dy[4] = a.gamma_D * (sigmoid(a.sigma_D * (a.w_DAPK0 + a.w_DAPKS * Stress)) - DAPK)
    dy[5] = a.gamma_B * (a.BCL2T * sigmoid(a.sigma_B * (a.w_BCL2P0 + a.w_BCL2PJNK * JNK)) - BCL2P)
    dy[6] = a.gamma_T * (sigmoid(a.sigma_T * (a.w_MTOR0 + a.w_MTORCa * ca)) - MTOR)
    dy[7] = a.gamma_G * (sigmoid(a.sigma_G * (a.w_ATG130 + a.w_ATG13MTOR * MTOR)) - ATG13)
    dy[8] = a.gamma_H * (sigmoid(a.sigma_H * (a.w_BH30 + a.w_BH3Ca * ca + a.w_BH3S * Stress)) - BH3)
    # caspase switches toward 1 while BH3 exceeds mitochondrial BCL2, else toward 0 (Eq. 20)
    dy[9] = a.gamma_C * ((BH3 > a.BCL2_mit ? one(CASP) : zero(CASP)) - CASP)
    dy[10] = -a.k_casp * CASP * BECN1T
    dy[11] = a.gamma_L * (BECN1U * sigmoid(a.sigma_L * (a.w_BECN1P0 + a.w_BECN1PDAPK * DAPK)) - BECN1P)
    return nothing
end

"""
    FiberWithApoptosis(fiber::FiberModel, apoptosis::Apoptosis)

One fiber carrying the apoptosis cycle: 75 states, the fiber's 64 followed by
`APOPTOSIS_STATE_NAMES`. Integrate it with `rhs!` and `initial_state` exactly
as a `FiberModel`.
"""
struct FiberWithApoptosis{F<:FiberModel,A<:Apoptosis}
    fiber::F
    apoptosis::A
end

initial_state(m::FiberWithApoptosis; kwargs...) =
    vcat(initial_state(m.fiber; kwargs...), apoptosis_initial_state(m.apoptosis))

function rhs!(dx, x, m::FiberWithApoptosis, t)
    fiber = 1:NSTATES
    rest = NSTATES + 1:NSTATES + N_APOPTOSIS
    rhs!(view(dx, fiber), view(x, fiber), m.fiber, t)
    apoptosis_rhs!(view(dx, rest), view(x, rest), m.apoptosis, x[stateindex(:Cai)])
    return nothing
end

"""
    apoptosis_steady_state(a::Apoptosis, Cai; tend = 5000.0, dt = 0.01) -> Vector

The eleven apoptosis states after `tend` ms at a constant bulk myoplasmic
calcium `Cai` (µM), from the resting values. This is how the paper decides
whether a fiber is lost: the steady-state calcium of a unit after its train
is held fixed, and the fiber is lost if caspase (`apoptosis_index(:CASP)`
minus `NSTATES`, i.e. entry 9) settles at 1 rather than returning to 0.

Forward Euler at `dt`; the fastest rate in the cycle is `gamma_L = 10` per ms,
so the default step is well inside its stability limit.
"""
function apoptosis_steady_state(a::Apoptosis{T}, Cai; tend = 5000.0, dt = 0.01) where {T}
    y = apoptosis_initial_state(a)
    dy = similar(y)
    for _ in 1:round(Int, tend / dt)
        apoptosis_rhs!(dy, y, a, Cai)
        @. y += dt * dy
    end
    return y
end

"""
    motor_unit_ramp(i, lb, ub; n = 100)

Value of a motor-unit property for unit `i` of `n`, interpolated exponentially
between `lb` and `ub` (Eq. 18). The paper ramps fiber diameter from 24.8 to
40.6 µm and innervation number from 21 to 841 fibers this way.
"""
motor_unit_ramp(i, lb, ub; n = 100) = lb + exp(log((ub - lb) * n) / n * (i - 2)) / n
