# SkeletalECCMitoSenneff2022.jl

A skeletal muscle fiber model coupling excitation, calcium handling, mitochondrial calcium uptake, calcium-activated oxidative phosphorylation and crossbridge cycling — 66 states in one ODE system.

> Senneff S, Lowery MM (2022). Computational Model of the Effect of Mitochondrial Dysfunction on Excitation–Contraction Coupling in Skeletal Muscle. *Bulletin of Mathematical Biology* **84**:123. [doi:10.1007/s11538-022-01079-3](https://doi.org/10.1007/s11538-022-01079-3)

## Use

```julia
using Pkg
Pkg.add(url = "https://github.com/SageanneS/SkeletalECCMitoSenneff2022.jl")
```

```julia
using SkeletalECCMitoSenneff2022, OrdinaryDiffEqBDF

model = FiberModel(FiberParameters(), Stimulus(frequency = 40.0))
x0 = initial_state(model)
tspan = (0.0, 500.0)

prob = ODEProblem(rhs!, x0, tspan, model)
sol = solve(prob, FBDF(); tstops = edge_times(model.stimulus, tspan))

force(sol.u[end])          # A2 above its resting value
```

The package has no runtime dependencies. `rhs!` takes the argument order `ODEProblem` expects, so bring whichever solver you want; `FBDF` suits the stiffness. Pass `edge_times` as `tstops` so the solver lands on both edges of every stimulus pulse rather than stepping across one. `rhs!` allocates nothing and runs in about 0.7 µs.

## Model

A fiber segment carries two membranes: the sarcolemma, at potential `V`, and the transverse-tubular system, at potential `u`. Both have delayed-rectifier and inward-rectifier potassium channels, a sodium channel, a chloride channel and a sodium–potassium pump; the tubular membrane adds the L-type calcium channel and an ATP-dependent pump.

Inside the tubular system sits a half-sarcomere divided into sarcoplasmic reticulum, myoplasm and mitochondria. Each of those is split again into a **terminal** space — the restricted junction holding the SR calcium release site — and a **bulk** space, at 1:99 by volume. Calcium enters the terminal myoplasm through the L-type current and the ryanodine receptor, drives mitochondrial uptake and troponin binding there, and only then diffuses to bulk.

Phosphate is the one myoplasmic species with a single pool. Its equation (Senneff & Lowery 2021, Eq. 17) adds hydrolysis in the bulk space and the power stroke to one myoplasmic `P`, which exchanges with the SR and precipitates with calcium there above the solubility product.

Nine mitochondrial fluxes close the loop from calcium to ATP: uniporter, sodium–calcium exchanger, permeability transition pore, aspartate–glutamate carrier, pyruvate dehydrogenase, electron transport chain, F₁F₀ ATP synthase, adenine nucleotide translocator and proton leak.

### What the model includes

Sixty-six states. "×2" marks a terminal and a bulk copy.

| Process | Representation | States |
|---|---|---|
| Excitation | Sarcolemma and transverse-tubular membranes, each with delayed-rectifier and inward-rectifier K⁺, Na⁺ (fast and slow inactivation), Cl⁻ and a Na⁺/K⁺ pump; axial coupling between them; K⁺ accumulating in the tubular lumen and diffusing out | `V`, `u`, 10 gates, `Ko_t`, `Ki_t`, `Ko`, `Ki` |
| Voltage sensing and release | Ten-state DHPR voltage sensor (five closed, five open), L-type Ca²⁺ current from the tubular lumen into the terminal myoplasm with Ca²⁺-dependent inactivation, RyR release gated by DHPR open probability and ROS | `c_0`–`o_4`, `f_Ca`, `Cao_t` |
| SR calcium | Terminal and bulk SR with calsequestrin buffering, ATP-dependent SERCA inhibited by ROS, leak, terminal–bulk diffusion | `CaSR`, `CaCS` (×2) |
| Myoplasmic calcium | Terminal and bulk pools buffered by ATP and Mg²⁺, diffusing between them | `Cai`, `CaATP`, `MgATP`, `Mg` (×2) |
| Mitochondrial calcium | Uniporter, Na⁺/Ca²⁺ exchanger, permeability transition pore with a low- and high-conductance state, aspartate–glutamate carrier | `Cam` (×2) |
| Respiration | One Ca²⁺-activated, NADH-inhibited dehydrogenase flux supplying matrix NADH; electron transport oxidizing it; proton leak; inner-membrane potential | `NADHm`, `Psi` (×2) |
| ATP | F₁F₀ synthase and adenine nucleotide translocator over a conserved matrix pool; myoplasmic ATP and ADP consumed by SERCA, the Na⁺/K⁺ pump and a baseline demand | `ATPm`, `ADPm`, `ATP`, `ADP` (×2) |
| ROS | Accumulates with the NAD⁺/NADH redox potential; gates RyR release and inhibits SERCA | `ROS` (×2) |
| Force | Two-site troponin binding and a five-state crossbridge cycle; `A2` is the force observable | `CaT`, `CaCaT`, `D0`–`D2`, `A1`, `A2` |
| Phosphate | One myoplasmic pool fed by hydrolysis and the power stroke, transported into the SR, precipitating with Ca²⁺ above the solubility product | `P`, `PSR`, `PCSR` |

`STATE_NAMES` gives the layout. The suffix `_t` means the tubular membrane on gating variables, the terminal space on concentrations, and the tubular lumen on `Cao_t`, `Ko_t` and `Ki_t`; `src/state.jl` spells this out.

Two structural notes worth knowing before reading the code:

- **One implementation per channel, not two.** The two membranes differ only in their conductances, so `Membrane` carries those and `sarcolemma()` / `tubule()` build the pair. The asymmetries — no calcium current and no ATP-dependent pump on the sarcolemma — live in the struct rather than in duplicated code.
- **`J_mPTP` takes its calcium threshold as an argument.** The terminal and bulk arms differ there, 1823.6 against 737.2 µM, and using the wrong one changes the flux by the full 12/5 conductance gain.

## Reproducing Figure 2

Stimulus frequency is the only variable: 410 nA, 0.6 ms pulses into a 20 µm-radius fiber over 500 ms.

| | Action potentials | Peak Ca²⁺ₘ / Ca²⁺ᵢ | Force (% of 125 Hz peak) |
|---|---|---|---|
| 1 Hz | 1 | 0.533 (paper: 0.50) | 4.30% (paper: ~4%) |
| 40 Hz | 20 | 0.709 (paper: 0.75) | 33.22% (paper: ~40%) |
| 125 Hz | 63 | 0.971 (paper: 0.95) | 100% (by definition) |

Force is `A2`, the post-power-stroke filament concentration, with its 0.23 resting value removed and normalized to the 125 Hz peak over the same window. The twitch peaks at 19 ms, matching panel (j).

The paper (§2.7) does not state the stimulus amplitude, fiber radius or time window. The values here are the ones the paper's figures were generated with.

![Figure 2: membrane potential, SR release and mitochondrial uptake, bulk calcium, and force at 1, 40 and 125 Hz](figures/figure2.png)

- Peak mitochondrial calcium rises from half the myoplasmic peak at 1 Hz to nearly equal to it at 125 Hz.
- At 125 Hz the bulk SR empties to under 1000 µM within 100 ms, and release and uptake per stimulus fall with it.
- The twitch peaks at 19 ms; 40 Hz tetanizes at a third of the 125 Hz force, with the fusion ripple still visible.

Mitochondrial uptake is plotted per unit mitochondrial volume, which is the scale the paper uses for it; the other fluxes are the rate laws as written.

### Figure 3: calcium-activated OXPHOS at 40 Hz

![Figure 3: inner-membrane potential and uptake, ATP synthesis and translocation, NADH oxidation, and matrix nucleotides over 1 s at 40 Hz](figures/figure3.png)

- Every action potential costs the inner membrane several mV, and uptake pulses with it.
- Matrix ATP is gone by 400 ms: the ADP/ATP partition inverts near 250 ms, and translocator flux collapses once there is no ATP left to export.
- NADH climbs throughout, as calcium-activated dehydrogenase supply outruns oxidation by the electron transport chain.

Both figures regenerate from the package:

```
julia --project=figures figures/make.jl
```

## Known model behavior

**Matrix ADP goes negative during the opening transient**, reaching −412.30 µM at 2.343 ms after crossing zero at 0.069 ms. It is a property of the equations, not the integrator: unchanged across tolerances from 1e-6 to 1e-10, and identical at 1, 40 and 125 Hz, so the excursion is set by the initial condition rather than by stimulation.

The cause is a floor. At Ψ = 190 mV the voltage factor of Eq. 12 is exactly ½, and matrix ATP cannot exceed the 10 000 µM adenine pool, so `J_F1F0` cannot fall below **0.900 µM/ms** anywhere the model can reach. `J_ANT` starts at 0.156, so the matrix drains at ~543 µM/ms against 36.4 µM of ADP and empties in 0.067 ms. Balance itself is not far away — `J_ANT` matches `J_F1F0` once cytosolic ADP reaches 11.20 µM, four times its resting 2.92 µM — so this is a timescale mismatch rather than an unreachable state.

`Mitochondria(adp_km = 1.0)` adds an ADP substrate term that removes the excursion (minimum +0.25 µM) while moving every Figure 2 observable by under 0.01%.

Two related limits, both properties of the equations:

- **The matrix adenine pool inverts.** After the excursion `ADPm_t` rises to 7595–9936 µM of the 10 000 µM pool across the three Figure 2 conditions, so the matrix finishes almost entirely ADP. `ADPm + ATPm` stays exactly conserved throughout; only the partition moves.
- **The excursion is not self-limiting.** Run unstimulated, `ADPm_t` reaches −2216 µM at 9 ms, swings to +7763 µM at 2 s and back to −4466 µM at 5 s — matrix ATP then exceeding the whole pool at 14 466 µM — and the integration fails at 10 s. That is well outside the stimulated, sub-4 s window the model is posed for.

Smaller things that surprise readers:

- **The crossbridge states do not start at rest.** `A1` and `A2` begin at 0.23 and relax to about 0.02 once the twitch is over, so force measured from the starting value goes below zero after 45 ms (Figure 2j). At 40 and 125 Hz the stimulus keeps them above it.

- **The ROS machinery is dormant over 500 ms.** `ROS` gates the RyR release rate at 100 µM and 10 mM, and inhibits SERCA above 81.5 µM, but the model reaches under 0.3 µM in the Figure 2 window, so none of those branches fire.
- **The chloride gate's half-activation equals its slope.** Both are 150 mV. `ChannelRates(V_Cl = 70.0)` separates them, cutting the resting chloride current from 14.9 to 9.3 µA/cm².
- **`dKo/dt` evaluates the sarcolemmal sodium–potassium pump at the tubular potential**, where every other use of it takes the sarcolemmal potential.
- **Myoplasmic ATP and ADP do not exchange one for one.** Eq. 16 scales the translocator flux by a mitochondria-to-myoplasm volume ratio that the matching ATP equation does not.

## Tests

```julia
julia --project -e 'using Pkg; Pkg.test()'
```

533 assertions run out of the box, covering every flux, current and gating rate, all 66 derivatives in both stimulus conditions, and two 20 ms end-to-end integrations through a full action potential and calcium transient. One is the Figure 2 configuration, matched on every state outside the phosphate chain; the other is a single-pool trajectory in a different configuration, matched on every state including it.

The Figure 2 tests integrate the full 500 ms at all three frequencies and compare every state sample by sample. They need 500 ms reference trajectories, ~380 MB each and so not committed; point `SKELETALECCMITO_TRACE_DIR` at a directory holding them to enable those, taking the total to 761. Those trajectories were generated with an additional terminal phosphate pool, so the three phosphate states are held to a documented gap there; the single-pool fixture checks them exactly.

## Citing

Cite the paper above for the model. For the implementation, cite the package by name and repository: SkeletalECCMitoSenneff2022.jl, https://github.com/SageanneS/SkeletalECCMitoSenneff2022.jl.
