# SkeletalECCMitoSenneff2022.jl

A skeletal muscle fiber model coupling excitation, calcium handling, mitochondrial calcium uptake, calcium-activated oxidative phosphorylation and crossbridge cycling — 64 states in one ODE system.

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

64 states in one ODE system. "×2" marks a terminal and a bulk copy; the terminal space is the junction holding the SR release site, 1% of each compartment by volume.

| Process | Representation | States |
|---|---|---|
| Excitation | Sarcolemma (`V`) and transverse-tubular membrane (`u`), each with delayed-rectifier and inward-rectifier K⁺, Na⁺, Cl⁻ and a Na⁺/K⁺ pump; K⁺ accumulating in the tubular lumen | `V`, `u`, 10 gates, `Ko_t`, `Ki_t`, `Ko`, `Ki` |
| Voltage sensing and release | Ten-state DHPR voltage sensor, L-type Ca²⁺ current with Ca²⁺-dependent inactivation, RyR release gated by DHPR open probability | `c_0`–`o_4`, `f_Ca`, `Cao_t` |
| SR calcium | Calsequestrin buffering, ATP-dependent SERCA, leak | `CaSR`, `CaCS` (×2) |
| Myoplasmic calcium | Buffered by ATP and Mg²⁺ | `Cai`, `CaATP`, `MgATP`, `Mg` (×2) |
| Mitochondrial calcium | Uniporter, Na⁺/Ca²⁺ exchanger, permeability transition pore, aspartate–glutamate carrier | `Cam` (×2) |
| Respiration | Ca²⁺-activated dehydrogenase flux, electron transport, proton leak, inner-membrane potential | `NADHm`, `Psi` (×2) |
| ATP | F₁F₀ synthase and adenine nucleotide translocator over a conserved matrix pool; myoplasmic ATP consumed by SERCA, the Na⁺/K⁺ pump and a baseline demand | `ATPm`, `ADPm`, `ATP`, `ADP` (×2) |
| Force | Two-site troponin binding and a crossbridge cycle; `A2` is the force observable | `CaT`, `CaCaT`, `D0`–`D2`, `A1`, `A2` |
| Phosphate | One myoplasmic pool (Senneff & Lowery 2021, Eq. 17), transported into the SR, precipitating with Ca²⁺ | `P`, `PSR`, `PCSR` |
| Apoptosis (optional) | Autophagy–apoptosis cycle driven by bulk myoplasmic Ca²⁺; `FiberWithApoptosis` appends eleven states | `Stress` … `BECN1P` |

`STATE_NAMES` gives the layout; `src/state.jl` explains the `_t` suffix.

## What reproduces and what does not

| Figure | Status | This package | Paper |
|---|---|---|---|
| 2: 1, 40, 125 Hz | Reproduced, except 40 Hz force | Ca²⁺ₘ/Ca²⁺ᵢ peak ratio 0.53, 0.71, 0.97; force 4.3%, 33.2%, 100% | 0.50, 0.75, 0.95; ~4%, ~40%, 100% |
| 3: OXPHOS at 40 Hz | Reproduced | — | — |
| 4: myoplasmic ATP | Reproduced, ANT at 25% only | ATP at 1 s: control 3.5, ETC 0.92, F₁F₀ 1.08, ANT 1.97 mM | — |
| 5: inhibition sweep | **Not reproduced** | Uptake per stimulus rises under all three inhibitions | Uptake falls under ETC inhibition |
| 6: one stimulus | Reproduced | — | — |
| 7: SERCA and release | **Not reproduced** | SERCA within 3% of control under every inhibition | SERCA falls, most under ANT inhibition |
| 8a: motor-unit force | Reproduced | — | — |
| 8b: whole-muscle force | **Not reproduced** | Force rises 3–6% under inhibition | Force falls |
| 8c: fiber loss | Reproduced for ETC and F₁F₀; ANT **not reproduced** | 18% (ETC), 24% (F₁F₀), 2% (ANT) of fibers lost, mean over 1000 sets of thresholds | 19%, 24%, 25% |

## Open issues

| # | Issue | Evidence |
|---|---|---|
| 1 | **40 Hz force is 33% of the 125 Hz peak, not ~40%** | Figure 2 table |
| 2 | **SERCA does not respond to inhibition** | Myoplasmic ATP stays far above the pump's 16 µM half-saturation (lowest at 1 s: 0.92 mM, ETC at 5%) |
| 3 | **Force rises under inhibition instead of falling** | Inhibition raises myoplasmic Ca²⁺ (Figure 6), and the crossbridge cycle has no ATP dependence to offset it |
| 4 | **Fiber loss under ANT inhibition is 2%, not 25%** | End-of-train Ca²⁺ under ANT inhibition (0.66–0.78 µM) is below that under ETC and F₁F₀ inhibition (0.98–1.06 µM), so no caspase threshold puts ANT loss above theirs |
| 5 | **Caspase read from the coupled run never stays on** | On in every unit during the train, in control too, and off within 15 ms of its end |
| 6 | **The paper does not state several protocol values** | Stimulus amplitude, fiber radius and window for Figure 2; inhibition levels, the Ca²⁺ level read and the time it is read for Figure 8 |
| 7 | **Myoplasmic ATP and ADP do not exchange one for one** | Eq. 16 scales the translocator flux by a mitochondria-to-myoplasm volume ratio that the ATP equation does not |
| 8 | **`dKo/dt` evaluates the sarcolemmal Na⁺/K⁺ pump at the tubular potential** | Every other use takes the sarcolemmal potential |
| 9 | **The matrix adenine pool inverts** | Terminal matrix ADP ends at 7595–9936 µM of the 10 000 µM pool across the Figure 2 conditions |
| 10 | **The crossbridge states do not start at rest** | `A1` and `A2` begin at 0.23 and relax to 0.02, so twitch force goes below zero after 45 ms |
| 11 | **The chloride gate's half-activation equals its slope** | Both 150 mV; `ChannelRates(V_Cl = 70.0)` separates them and cuts the resting chloride current from 14.9 to 9.3 µA/cm² |
| 12 | **Tubular calcium has no decay term** | Only the calcium current moves `Cao_t` |

## Figure 2: stimulus frequency

410 nA, 0.6 ms pulses into a 20 µm-radius fiber over 500 ms.

| | Action potentials | Peak Ca²⁺ₘ / Ca²⁺ᵢ | Force (% of 125 Hz peak) |
|---|---|---|---|
| 1 Hz | 1 | 0.533 (paper: 0.50) | 4.30% (paper: ~4%) |
| 40 Hz | 20 | 0.709 (paper: 0.75) | 33.22% (paper: ~40%) |
| 125 Hz | 63 | 0.971 (paper: 0.95) | 100% (by definition) |

![Figure 2: membrane potential, SR release and mitochondrial uptake, bulk calcium, and force at 1, 40 and 125 Hz](figures/figure2.png)

- Peak mitochondrial calcium rises from half the myoplasmic peak at 1 Hz to nearly equal to it at 125 Hz.
- The twitch peaks at 19 ms; 40 Hz tetanizes at a third of the 125 Hz force.
- Force is `A2` above its 0.23 resting value. Mitochondrial uptake is plotted per unit mitochondrial volume.

## Figure 3: calcium-activated OXPHOS at 40 Hz

![Figure 3: inner-membrane potential and uptake, ATP synthesis and translocation, NADH oxidation, and matrix nucleotides over 1 s at 40 Hz](figures/figure3.png)

- Every action potential costs the inner membrane several mV, and uptake pulses with it.
- Matrix ATP is gone by 400 ms, and translocator flux falls from 5 to under 2 µM/ms once there is none left to export.
- NADH climbs throughout.

```
julia --project=figures figures/make.jl
```

## Figures 4–7: OXPHOS inhibition

`k_ETC`, `V_F1F0` or `V_ANT` scaled to a fraction of control, in the Figure 2 fiber, over 2 s at 40 Hz. Single-level panels show the lowest level each target reaches: ETC 5%, F₁F₀ 25%, ANT 25%.

### Figure 4: myoplasmic ATP

![Figure 4: hydrolysis against ADP, and myoplasmic ATP over 1 s, in control and with each flux inhibited](figures/figure4.png)

- Hydrolysis saturates in ADP under every condition: steep below 0.3 mM, flat above 0.6 mM.
- Control ATP reaches 3.5 mM by 1 s. Under ETC and F₁F₀ inhibition it peaks at 1.5–1.7 mM near 350 ms and then falls.
- Under ANT inhibition ATP rises slowly throughout, to 1.97 mM at 1 s.

### Figure 5: inner-membrane potential and calcium handling (`figures/figure5.png`, not reproduced)

| | Control | ETC 5% | F₁F₀ 25% | ANT 25% |
|---|---|---|---|---|
| Potential between stimuli at 1 s (mV) | 189.3 | 177.8 | 197.0 | 190.7 |
| Swing during one stimulus (mV) | 8.8 | 29.7 | 13.0 | 9.5 |
| Uptake by the uniporter per stimulus (µM) | 199 | 214 | 260 | 231 |

- ETC inhibition depolarizes; F₁F₀ and ANT inhibition hyperpolarize.
- Uptake per stimulus rises under all three; the paper has it falling under ETC inhibition.

### Figure 6: one stimulus, early and late in the train

![Figure 6: SR, myoplasmic and mitochondrial calcium over one stimulus period, at 100 ms and at 1 s](figures/figure6.png)

- At 100 ms only ETC inhibition changes the transient: myoplasmic calcium peaks at 6 µM against 4 µM in control.
- At 1 s all three raise the myoplasmic peak, F₁F₀ and ANT inhibition raise the mitochondrial peak, and the SR empties less far.

### Figure 7: SERCA rate and peak release (`figures/figure7.png`, not reproduced)

| | ETC 5% | F₁F₀ 25% | ANT 25% |
|---|---|---|---|
| SERCA rate at steady state (% of control) | 102 | 102 | 102 |
| Peak release at steady state (% of control) | 76 | 80 | 93 |

```
julia --project=figures figures/dysfunction.jl
```

## Figure 8: whole-muscle force with calcium-stimulated apoptosis

- **Muscle:** 100 motor units, one fiber each (Eq. 17); diameter 24.8–40.6 µm and innervation 21–841 fibers along the ramp of Eq. 18.
- **Protocol:** unit `i` driven at 40 Hz by 150 + 2.5(i − 1) nA from 25 ms to 2 s, then 300 ms of rest; SR calcium starting at 2000 µM.
- **Inhibition levels:** ETC 10%, F₁F₀ 25%, ANT 25% of control.
- **Loss test:** each unit's between-stimulus calcium over the last period of the train is held constant as input to the apoptosis cycle (`apoptosis_steady_state`); the unit is lost if caspase settles at 1 against its threshold `BCL2_mit`.
- **Fiber loss and the force without lost units are averages over 1000 muscles, not one.** Each muscle is a set of 100 thresholds drawn from N(0.1, 0.03), one per unit and the same in every condition. A single set moves fiber loss by 7–8 percentage points (1 SD), so one set alone does not fix the result.
- **Calcium scale:** calcium enters the apoptosis cycle divided by `Ca_scale` = 4.5 µM, the peak calcium of a control unit in this protocol (4.5–4.8 µM). The paper does not state this value.

![Figure 8a: force of four motor units of increasing size](figures/figure8a.png)

Panels b and c are `figures/figure8.png`. Panel b is not reproduced; panel c is reproduced except under ANT inhibition. Fiber loss is the mean ± SD over the 1000 sets of thresholds.

| Condition | End-of-train Ca²⁺ (µM) | Fibers lost, read at 1.0 s | at 1.5 s | at end of train | 5th–95th percentile of sets | Paper | Peak whole-muscle force (% of control) | Force at 1 s without lost units (% of control peak) |
|---|---|---|---|---|---|---|---|---|
| control | 0.38–0.58 | 51 ± 9% | 5 ± 5% | 0.4 ± 1.2% | 0–2% | 0% | 100 | 88 (87–89) |
| ETC 10% | 0.98–1.03 | 70 ± 9% | 46 ± 9% | 18 ± 7% | 7–31% | 19% | 105.6 | 82 (70–93) |
| F₁F₀ 25% | 1.00–1.06 | 68 ± 9% | 48 ± 9% | 24 ± 8% | 11–38% | 24% | 103.3 | 75 (61–87) |
| ANT 25% | 0.66–0.78 | 70 ± 9% | 23 ± 8% | 1.8 ± 2.6% | 0–8% | 25% | 103.1 | 96 (90–98) |

- Caspase switches on at a constant calcium of 1.15 µM for the mean threshold.
- Under F₁F₀ inhibition every unit's terminal NADH passes the pyridine pool within 50 ms of the train's end, so those units are judged at the end of the train and have no rest period.
- Force without lost units is its mean over the last stimulus period shown, with the 5th–95th percentile of sets in parentheses.
- Control loses a fiber in a minority of sets: a unit that draws a threshold far below the mean is lost at control calcium.

```
julia -t auto --project=figures figures/wholemuscle.jl
```

## Tests

```julia
julia --project -e 'using Pkg; Pkg.test()'
```

- **543 assertions** run out of the box: every flux, current and gating rate, all 64 derivatives at the resting state in both stimulus conditions, and two 20 ms integrations compared against reference trajectories.
- **765 with the 500 ms Figure 2 trajectories** (~380 MB each, not committed); point `SKELETALECCMITO_TRACE_DIR` at them.
- **Trajectory comparison is to 0.5% of each state's range**, 6% for terminal matrix ADP and ATP. The 500 ms trajectories carry a terminal phosphate pool the model does not have, so the three phosphate states are held to a documented gap there; the single-pool 20 ms trajectory checks them directly.

## Citing

Cite the paper above for the model. For the implementation, cite the package by name and repository: SkeletalECCMitoSenneff2022.jl, https://github.com/SageanneS/SkeletalECCMitoSenneff2022.jl.
