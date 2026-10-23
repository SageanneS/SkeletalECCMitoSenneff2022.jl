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
| Apoptosis (optional) | An autophagy–apoptosis cycle driven by bulk myoplasmic Ca²⁺: stress, autophagy, two kinases, BCL2, mTOR, ATG13, BH3, caspase and Beclin-1. `FiberWithApoptosis` appends it to a fiber as eleven further states | `Stress` … `BECN1P` |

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

## OXPHOS inhibition (Figures 4–7)

Each of the electron transport chain, the F₁F₀ synthase and the adenine nucleotide translocator is inhibited by scaling its maximal rate (`k_ETC`, `V_F1F0`, `V_ANT`) to a fraction of control, in the Figure 2 fiber, over 2 s at 40 Hz. `Mitochondria(k_ETC = …)` and the other two fields are all it takes. Where a single inhibited level is shown it is 25% of control.

**The sweep stops where the equations do.** ETC and ANT reach 5% of control. F₁F₀ cannot go below 25%: matrix NADH then fills the pyridine pool during the train, NAD⁺ passes through zero inside the redox-potential logarithm, and the integration stops. Any unstimulated tail after the train does the same for all three at their lowest levels, so the "post-stimulus" potential is read between the last two stimuli of the train instead. The published runs behind these figures also differ from one another in fiber radius, run length and whether the calcium-dependent inactivation gate was on, so the panels are one consistent protocol rather than a per-panel match. `ChannelRates(ca_inactivation = false)` removes the gate for anyone who wants that variant; in this fiber at 40 Hz the ungated model fills the terminal pyridine pool within 300 ms, so it is a short-run option only.

### Figure 4: myoplasmic ATP under inhibition

![Figure 4: hydrolysis against ADP, and myoplasmic ATP over 1 s, in control and with each flux at 25%](figures/figure4.png)

- Hydrolysis saturates in ADP: it climbs steeply below 0.3 mM and is flat above 0.5 mM, under every condition.
- The control fiber accumulates myoplasmic ATP to 3.5 mM by 1 s. Every inhibition holds it lower, and only F₁F₀ inhibition makes it fall, from 1.7 mM at 300 ms to 1.1 mM at 1 s.
- With the translocator inhibited the transient-phase rise is gone; ATP climbs slowly and steadily instead.

### Figure 5: inner-membrane potential and calcium handling against inhibition level

![Figure 5: peak-to-peak and between-stimuli potential against each flux's level, and per-stimulus uptake and NCX extrusion](figures/figure5.png)

- ETC inhibition depolarizes: the between-stimuli potential falls from 189 to 178 mV at 5%, and the swing during the last pulse of the first second grows from 9 to 30 mV.
- F₁F₀ and ANT inhibition hyperpolarize, to 197 and 194 mV, with the swing almost unchanged.
- Uptake per stimulus rises under all three, most under ANT inhibition (199 to 298 µM at 5%); the sodium–calcium exchanger carries about 1% of the return flux and the rest leaves through the pore.

### Figure 6: one stimulus, early and late in the train

![Figure 6: SR, myoplasmic and mitochondrial calcium over one stimulus period, at 100 ms and at 1 s](figures/figure6.png)

- Early in the train only ETC inhibition changes the transient: myoplasmic calcium peaks higher and mitochondrial uptake is slower and lower.
- At 1 s all three raise the myoplasmic peak, and F₁F₀ and ANT inhibition raise the mitochondrial peak, while the SR empties less far.

### Figure 7: SERCA rate and peak release under inhibition

![Figure 7: bulk SERCA rate over 1.5 s and peak RyR release in the transient and steady state, control against each flux at 25%](figures/figure7.png)

- SERCA is unmoved at 25% inhibition, within 2% of control throughout: myoplasmic ATP stays far above the pump's 16 µM half-saturation.
- Peak release at steady state falls, by 20% under F₁F₀, 11% under ETC and 7% under ANT inhibition; early in the train it does not.

```
julia --project=figures figures/dysfunction.jl
```

## Whole-muscle force with calcium-stimulated apoptosis (Figure 8)

A muscle is 100 motor units, each one fiber (Eq. 17). Along the ramp of Eq. 18 the fiber diameter runs from 24.8 to 40.6 µm and the innervation number from 21 to 841 fibers; unit `i` is driven by 40 Hz pulses of 150 + 2.5(i − 1) nA from 25 ms to 2 s, then rests for 300 ms, with SR calcium starting at 2000 µM and no attached crossbridges. Whole-muscle force is the sum of each unit's attached crossbridges `A2` times its innervation number.

`FiberWithApoptosis` couples a fiber to the autophagy–apoptosis cycle of Eqs. 19–20 through its bulk myoplasmic calcium. Fiber loss is judged the way the paper describes: each unit's steady-state myoplasmic calcium after the train, taken here as its between-stimulus minimum over the train's last stimulus period, is held constant as the input to the cycle (`apoptosis_steady_state`), and the unit is lost if caspase settles at 1 against its threshold `BCL2_mit`. Thresholds are drawn once from a normal distribution with mean 0.1 and standard deviation 0.03, with a fixed seed, and reused across conditions. ETC and ANT are inhibited to 10% of control, the level the published ANT run used; F₁F₀ to 25%, since at 10% every unit leaves the model's domain on the first stimulus.

**Where the units leave the model's domain.** The runs are integrated in 25 ms chunks so each unit keeps its history up to the point where a logarithm fails, and a unit that stops early is judged on the last full period it reached. Two units stop during the train, one in control at 725 ms and one under F₁F₀ inhibition at 475 ms, and are left out of the whole-muscle sum in every condition. Under F₁F₀ inhibition every unit stops within 50 ms of the train's end, as matrix NADH fills the pyridine pool. Had the train continued past 2 s, most control units would have stopped between 2.0 and 2.3 s: myoplasmic ATP climbs to several mM, binds the free terminal calcium down to zero, and the calcium reversal potential fails.

![Figure 8: force of four motor units, whole-muscle force in control and under inhibition, and force without the units lost to apoptosis](figures/figure8.png)

- Read from the coupled run itself, caspase is on in every unit throughout the train, under every condition including control, and off again within 15 ms of the train's end. By the paper's words no unit would be lost, in any condition.
- Held constant at each unit's end-of-train calcium, the cycle gives the paper's structure instead: control loses no fibers (0.38–0.58 µM, below the 0.97 µM at which caspase switches on for the mean threshold), every inhibition loses a fraction, and the losses fall on the larger units, whose calcium is highest.
- Those fractions come out well above the paper's 19, 24 and 25%, because the inhibited units' end-of-train calcium sits at or above the switch: ETC 0.98–1.03 µM, F₁F₀ 1.00–1.06 µM, ANT 1.09–1.24 µM. Read earlier in the train the fractions are higher still.
- Unadjusted whole-muscle force rises a few percent with inhibition. The thesis figure also puts ETC inhibition above control, but F₁F₀ and ANT below it; here the higher myoplasmic calcium of Figure 6 reaches the crossbridges in all three.

**The port matches the script that produced the published figure.** Running that script for units 1, 50 and 100, in control and with ANT at 10%, gives the same calcium and force as this package, and the same caspase behavior: on throughout the train, off within 25 ms of its end, in every unit of both conditions. The published loss fractions are not a property of the equations that can be recovered from the script and the paper's description; the choices that produced them, which calcium level was read, when, and at which inhibition levels for ETC and F₁F₀, are recorded nowhere.

The switch-off times differ by a few milliseconds because the two runs drew different thresholds (0.100, 0.056 and 0.071 in the script's draw; 0.142, 0.063 and 0.114 here); calcium 300 ms after the train agrees to 1% (0.157, 0.142 and 0.148 µM against 0.158, 0.143 and 0.149).

| Unit, condition | Ca²⁺ trough at 1 s, script / here (µM) | at 2 s | Peak `A2` | Caspase off after the train, script / here |
|---|---|---|---|---|
| 1, control | 1.088 / 1.100 | 0.577 / 0.582 | 1.596 / 1.592 | 0 ms / 0 ms |
| 50, control | 1.125 / 1.131 | 0.440 / 0.448 | 1.707 / 1.701 | 0 / 0 |
| 100, control | 1.154 / 1.160 | 0.512 / 0.520 | 1.683 / 1.677 | 0 / 0 |
| 1, ANT 10% | 1.114 / 1.125 | 1.082 / 1.093 | 1.636 / 1.632 | 12 ms / 7 ms |
| 50, ANT 10% | 1.234 / 1.242 | 1.151 / 1.158 | 1.810 / 1.806 | 21 ms / 20 ms |
| 100, ANT 10% | 1.218 / 1.224 | 1.175 / 1.182 | 1.791 / 1.787 | 19 ms / 12 ms |

| Condition | Units stopping early | End-of-train Ca²⁺ (µM) | Fibers lost, constant-Ca test, read at 1.0 s | at 1.5 s | at end of train | Caspase on at end of run, coupled | Paper |
|---|---|---|---|---|---|---|---|
| control | 1, at 725 ms | 0.38–0.58 | 98% | 24% | 0% | 0 of 99 | 0% |
| ETC 10% | 0 | 0.98–1.03 | 100% | 96% | 74% | 0 of 100 | 19% |
| F₁F₀ 25% | all, after the train | 1.00–1.06 | 99% | 97% | 80% | — | 24% |
| ANT 10% | 1, at 1700 ms | 1.09–1.24 | 100% | 100% | 99% | 0 of 99 | 25% |

Under F₁F₀ inhibition every unit leaves the model's domain once the train stops, so its end-of-run column is empty; its end-of-train calcium is on record.

```
julia -t auto --project=figures figures/wholemuscle.jl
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

561 assertions run out of the box, covering every flux, current and gating rate, all 66 derivatives in both stimulus conditions, and two 20 ms end-to-end integrations through a full action potential and calcium transient. One is the Figure 2 configuration, matched on every state outside the phosphate chain; the other is a single-pool trajectory in a different configuration, matched on every state including it.

The Figure 2 tests integrate the full 500 ms at all three frequencies and compare every state sample by sample. They need 500 ms reference trajectories, ~380 MB each and so not committed; point `SKELETALECCMITO_TRACE_DIR` at a directory holding them to enable those, taking the total to 789. Those trajectories were generated with an additional terminal phosphate pool, so the three phosphate states are held to a documented gap there; the single-pool fixture checks them exactly.

## Citing

Cite the paper above for the model. For the implementation, cite the package by name and repository: SkeletalECCMitoSenneff2022.jl, https://github.com/SageanneS/SkeletalECCMitoSenneff2022.jl.
