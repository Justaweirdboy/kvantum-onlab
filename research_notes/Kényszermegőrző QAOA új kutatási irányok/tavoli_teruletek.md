# Distant-field bridges for constraint-preserving (one-hot, XY-mixer) QAOA on D2D channel allocation

Scope: non-obvious connections from other fields that could give the project a more interesting direction. Every bridge is tied to an observation the project has already made. Each one is sized for one MSc student over weeks, using local simulation, at most tens of seconds of IBM time, and possibly IonQ credits.

**Conventions**
- Citations: every arXiv ID below was checked against the arXiv API (title and authors) on 2026-11-25.
- `[unverified]` marks a reference or claim taken from memory or from a search snippet only.
- Project facts are cited to local files:
  - `d2d_qaoa/ALLAPOT.md`: status and results;
  - `d2d_qaoa/d2d_v2.py`: instance generator and cost.

**The cost, as implemented** (`d2d_v2.py`, `all_costs`):

c(x) = Σ_k γ_k·[x_k = reject] + Σ_{k≠l} β_{k,l,c}·[x_k = x_l = c ≠ reject]

- The weights β are quantized to integer levels ≥ 1 for every off-diagonal pair, so the interaction graph is complete.
- The β values are independent per channel.
- γ_k is drawn from a range set by `GAMMA_MULT`.

**Already explored in the project, so not presented as new** (`d2d_qaoa/ideas_science/`):

| Script | What it covers |
|---|---|
| exp2 | m = 3, 4 and a binary encoding |
| exp3 | QAOA samples from the hardware → random fill → 1-opt |
| exp4 | 3-parameter leakage model |
| exp5 | coefficient precision, domain-wall encoding |
| exp6 | QAOA vs LS hardness correlation |

**Ranking by expected insight per effort**

The effort figures are my estimates.

| # | Bridge (field) | Effort | QPU needed | Why it ranks here |
|---|---|---|---|---|
| 1 | Pseudo-Boltzmann output and Kibble–Zurek defect scaling (stat. mech. of QAOA) | ~1 week | none (existing sims) | Directly explains "fixed depth degrades with size faster than LS" and may dissolve the stated tension with the LR-QAOA paper |
| 2 | Symmetry-respecting twirling and gauge-protection tricks (lattice gauge theory simulation, noise tailoring) | 1–2 weeks | optional, ~10–20 s | Two competing, testable mechanisms for the twirling anomaly, one zero-QPU discriminator, and zero-CZ-cost fixes (virtual Z) |
| 3 | One-hot register as an erasure-detecting code (QEC, erasure conversion) | ~1 week | none (existing counts) | Could recover a large share of the ~2/3 discarded shots; clean control design |
| 4 | Mixer = quantum walk on the Hamming graph; Grover yardstick (quantum walks/search) | ~1 week | none | Exact identity: for 3-option registers ring = complete = per-register Grover mixer. Grover with a known-optimum oracle gives a sharp, but not cost-equal, yardstick |
| 5 | Spin-1 Blume–Emery–Griffiths mapping, phase transitions (spin glasses) | 2–3 weeks | none | Principled hard-instance generator using the existing `GAMMA_MULT` knob |
| 6 | Classical Ising/Potts machines as a classical control (physics-inspired hardware) | 1–2 weeks | none | Tests whether "penalty vs constraint-preserving" is a quantum effect or an encoding effect |
| 7 | 1-opt = best-response dynamics in a potential game (game theory/wireless) | ~1 week | none | Explains why LS is strong: equilibrium/basin structure |
| 8 | Quantum-enhanced MCMC on the feasible space (Layden et al.) | 2–4 weeks | optional, ~30–60 s | New honest use-case where invalid samples become rejected moves |
| 9 | Qutrit/qudit encodings (qudit QAOA, trapped-ion/transmon qudits) | 1–2 weeks | none realistic | Answers "would qutrits remove the feasibility problem?"; quantifies the value of detection |
| 10 | Overlap-gap property, locality, message passing (spin-glass theory, BP) | 1–2 weeks | none | Mostly shows which theory does not apply (complete graph); BP/AMP as native-simplex baselines |
| 11 | Rydberg blockade / weighted MIS (neutral atoms) | 2–4 weeks | none (simulation) | Leakage-free native "at most one"; mapping overhead is the experiment |
| 12 | Decoded quantum interferometry (coding theory) | 2–3 days | none | Expected clean "no"; useful for the related-work section |
| 13 | ML samplers, GNN parameter prediction, GFlowNets (ML) | 1–2 weeks | none | Low marginal insight; useful mainly as framing |

---

## 1. Statistical mechanics of the QAOA output: pseudo-Boltzmann states and Kibble–Zurek defect density

### Takeaway
This bridge has the highest insight per effort: about one week, using existing ideal-simulation data.

Two stat-mech results predict the observed size degradation at fixed depth:
- QAOA outputs are approximately Boltzmann at an effective temperature T_eff. At fixed T_eff, P(opt) falls exponentially with the number of registers, purely through entropy.
- Finite-rate ramps leave a finite defect density per register.

The tension with the Linear-Ramp QAOA paper may then simply reflect that the LS exponent is close to 0 on this instance class.

### Cited Findings
- **Single-layer QAOA** produces pure states whose probabilities fluctuate around a Boltzmann distribution. The effective temperature depends on the angles and on the problem type and size; the circuit acts as an "interferometer in energy space" — [Díez-Valle, Porras, García-Ripoll, PRL 130, 050601 (2023), arXiv:2201.03358](https://arxiv.org/abs/2201.03358).
- **MaxCut outputs** are approximately Boltzmann distributed. This lets approximate output distributions be generated for circuits too large to simulate — [Lotshaw et al., arXiv:2212.01857](https://arxiv.org/abs/2212.01857).
  - Search-snippet level `[unverified]`: about 7200 instances on 14–23 qubits, with T_eff ∼ C_min/(n√p) — [OSTI record](https://www.osti.gov/pages/biblio/2203825-approximate-boltzmann-distributions-quantum-approximate-optimization).
- **Linear-ramp QAOA** (the protocol the project uses) states the scaling form P(x*) ≈ 2^(−η(p)·N_q + C), with η decreasing in depth p. It claims a scaling advantage over SA, Tabu search and branch-and-bound — [Montanez-Barrera & Michielsen, npj QI 11, 131 (2025), arXiv:2405.09169](https://arxiv.org/abs/2405.09169).
- **Kibble–Zurek mechanism:** crossing a quantum phase transition at finite rate leaves a defect density that scales as a power of the ramp time — [Zurek, Dorner, Zoller, PRL 95, 105701 (2005), arXiv:cond-mat/0503511](https://arxiv.org/abs/cond-mat/0503511).
- **Digitized annealing and QAOA:** the review linking digitized quantum annealing to QAOA — [Mbeng, Fazio, Santoro, arXiv:1906.08948](https://arxiv.org/abs/1906.08948).
  - Optimized QAOA parameters resemble adiabatic paths, and QAOA can use diabatic mechanisms — [Zhou et al., PRX 10, 021067 (2020), arXiv:1812.01041](https://arxiv.org/abs/1812.01041) (content claim from memory `[unverified]`; title and venue verified).
- **Project data** — [`d2d_qaoa/ALLAPOT.md`]:
  - 1-opt restart success: 35.8 / 33.7 / 32.9% at 12 / 15 / 18 qubits.
  - Ideal QAOA at r = 12: 33.9 / 26.7 / 22.9%.
  - Break-even depth against one LS restart: r* ≥ 13 at 12 qubits (p = 4) and ≥ 37 at 36 qubits (p = 12).

### Inferences
**Shared structure (derived).**
- If P(x) ∝ exp(−C(x)/T_eff) on the feasible set, then P(opt) = g₀·e^(−E₀/T)/Z(T).
- ln Z grows roughly linearly in the number of registers p (up to p·ln 3 at high T).
- So at fixed depth (fixed T_eff), P(opt) decays like e^(−p·f(T)). This is the same functional form as LR-QAOA's 2^(−η·N_q).
- On this instance class, LS success is nearly flat in p, so any η > 0 loses. The LR-QAOA "scaling advantage" was measured against other solvers on other instance classes, so there is no contradiction to resolve, only a different baseline.

**Kibble–Zurek view (derived).**
- Write P(opt) ≈ Π_j (1 − ε_j), with ε_j the per-register "defect" probability.
- If ε is intensive and ε(r) ∝ r^(−α), then matching a constant LS success needs r ∝ p^(1/α).
- The project's r* ≈ 3p + 1 (13 at p = 4, 37 at p = 12) would correspond to α ≈ 1. This is directly checkable.

**Experiment (existing `exp1_scaling` / `exp1b` data plus a few new ideal runs; no QPU).**
1. Fit log P(x) against C(x) over all feasible x for each (instance, r). Record R², T_eff and the residual structure: is the optimum over- or under-weighted relative to the Boltzmann fit?
2. Predict P(opt) for larger p from T_eff(r) and the exact density of states, then compare with the 36-qubit ideal runs.
3. Compute per-register marginal errors ε_j. Test the product form, and fit ε against r on a log–log plot.
4. Apply the same fit to post-selected hardware counts to get T_eff(noise). Compare with a Gibbs sampler at the same T_eff: this is a fair, very cheap classical sampler baseline that is stronger than "uniform" or "6.25% trivial".

**Interesting either way.**
- **If pseudo-Boltzmann holds with a p-independent T_eff:** the size degradation is entropic and predictable. QAOA here behaves as a thermal sampler, which reframes the thesis claim crisply.
- **If the optimum is systematically enhanced above the Boltzmann prediction** (the "hidden correlation in energy space" of Díez-Valle et al.): the instances where this happens are where coherent interference helps. That is a positive direction to pursue.
- **On α:** α ≈ 1 versus α ≈ 1/2 discriminates between "Trotter/diabatic" and "adiabatic KZ" pictures.

### Gaps
- I did not find a pseudo-Boltzmann study for constraint-preserving (XY-mixer) QAOA or for 3-state registers; all the cited studies are MaxCut or transverse-field.
- I did not verify the specific Kibble–Zurek exponents for QAOA ramps on frustrated dense models; none should be assumed.
- A search summary mentioned that noise raises T_eff and that multilayer QAOA acts as a cooling protocol with a bimodal Boltzmann distribution (possibly arXiv:2506.03241). I did not open those papers, so these claims are `[unverified]`.

---

## 2. Symmetry-respecting noise tailoring: lattice-gauge-theory tricks and the twirling anomaly

### Takeaway
The per-register excitation number N_j is a local conserved charge, exactly like Gauss's law at a lattice site.

The LGT-simulation and noise-tailoring communities have tools for keeping noisy circuits in the physical sector:
- random gauge transformations;
- single-body energy-penalty protection;
- Gauss-law oracles;
- twirling restricted to symmetry-compatible groups.

Two candidate mechanisms could explain why Pauli twirling costs about 11 points of valid fraction:
- **(a)** twirling turns number-conserving coherent errors into two-qubit XX/YY flips;
- **(b)** twirling symmetrizes T1-type decay into single bit flips, which also hit the two 0-qubits of each register.

The project's observation that twirling gives fewer weight-0 and more weight-2 registers is a single-flip signature, so it favors (b). Mechanism (a) would show up as a weight-3 excess.

The two are discriminated at zero QPU cost from the existing per-register weight histograms.
- If (b) holds, the fix is a Z-only twirl, which leaves decay asymmetric and erasure-like (Bridge 3).
- The virtual-Z gauge tools target only the coherent part (a).

### Cited Findings
- **Random gauge transformations against coherent drift** — [Lamm, Lawrence, Yamauchi, arXiv:2005.12688](https://arxiv.org/abs/2005.12688) (claims from abstract-level search summary):
  - Inserting random gauge transformations after each Trotter step suppresses coherent gauge drift. Physical states are unaffected, while unphysical components get random phases.
  - Drift then grows like a random walk, O(ε√(t/δ)) for discrete groups.
  - The method is useful when the dominant errors violate gauge symmetry.
- **Gauge transformations combined with Zeno projections;** reusing a small fixed set of transformations to cut cost — [Ball, arXiv:2409.04395](https://arxiv.org/abs/2409.04395).
- **Single-body energy-penalty terms** protect gauge invariance against coherent errors, keeping undesired sectors inaccessible for exponentially long times. In numerical benchmarks, protection holds to t > 10¹⁰/J — [Halimeh, Lang, Mildenberger, Jiang, Hauke, PRX Quantum 2, 040311 (2021), arXiv:2007.00668](https://arxiv.org/abs/2007.00668).
- **Symmetry protection demonstrated on trapped ions** (Schwinger model) — [Nguyen et al., PRX Quantum 3, 020324 (2022), arXiv:2112.14262](https://arxiv.org/abs/2112.14262).
- **Circuits ("oracles") that check Gauss's law** on digital quantum computers — [Stryker, PRA 99, 042301 (2019), arXiv:1812.01617](https://arxiv.org/abs/1812.01617).
- **Randomized compiling (Pauli twirling)** tailors arbitrary noise into stochastic Pauli noise — [Wallman & Emerson, PRA 94, 052325 (2016), arXiv:1512.01098](https://arxiv.org/abs/1512.01098).
- **Symmetric Clifford twirling:** twirling only with Clifford operators that commute with a chosen Pauli subgroup, so the twirl respects a symmetry — [Tsubouchi et al., npj QI 11, 104 (2025), arXiv:2405.07720](https://arxiv.org/abs/2405.07720).
- **Virtual Z gates** are implemented as frame changes on IBM-style transmons, so Rz rotations cost no pulse time — [McKay et al., PRA 96, 022330 (2017), arXiv:1612.00858](https://arxiv.org/abs/1612.00858).
- **Project anomalies** — [`d2d_qaoa/ALLAPOT.md`]:
  - Twirling lowers the valid fraction by 11.3 points (5/5 instances).
  - A twice-stretched KM r = 3 circuit drops from 38.6% to 17.4% valid, and the excess error looks like symmetric bit flips rather than T1.
  - Under twirling, weight-0 registers decrease and weight-2 registers increase. ALLAPOT notes the cause is interpretation, not measurement.
  - XpXm dynamical decoupling hurt; XY4 was neutral.

### Inferences
**Two competing mechanisms for the twirling penalty (derived, testable).**

**(a) Coherent hopping error → XX/YY two-qubit flips.**
- Take a coherent, number-conserving error U = exp(−iε(XX+YY)).
  - It annihilates the |00⟩ and |11⟩ components, since (XX+YY)|00⟩ = 0. Checked numerically: (XX+YY)|00⟩ = 0, while XX|00⟩ = |11⟩.
  - So it cannot change Hamming weight, and inside a register it only degrades P(opt | valid).
- After Pauli twirling it becomes stochastic XX and YY errors, each with probability ~ε².
  - On a (0, 1) qubit pair of a register these map 10 → 01, which stays valid.
  - On the (0, 0) pair they map to 11, giving weight 3.
- **Prediction:** a weight-3 excess, with register parity (odd weight) preserved.

**(b) Symmetrization of decay into single bit flips.**
- Amplitude damping with probability γ flips only 1-qubits, so it gives weight 0 with probability ≈ γ per register.
- Its Pauli twirl is a symmetric channel with X and Y flips of total probability ≈ γ/2 on every qubit, 0-qubits included.
- A one-hot register has two 0-qubits and one 1-qubit, so this gives weight 0 with probability ≈ γ/2 and weight 2 with ≈ γ.
- **Prediction:** total leakage up by ~1.5×, with weight shifted from 0 to 2. This matches the observed direction.
- Mid-decomposition coherent X/Y-type errors twirled into stochastic single flips act the same way.

**Step 0 (zero QPU, existing counts).**
- Compare per-register weight histograms (0, 2, 3), twirled against untwirled.
- (a) predicts a weight-3 / parity-preserving excess; (b) predicts weight 2 up and weight 0 down, with a weight-2 : weight-0 increment ratio near 2 : 1.
- The noisy simulation of step 1 should reproduce whichever pattern the data show.

**Fix for (b): Z-only twirl.**
- Twirl only with Z-type Paulis. These commute with N_j, and amplitude damping is invariant under Z conjugation (Z K₁ Z = −K₁).
- Decay therefore stays asymmetric: it produces detectable, erasure-like weight-0 registers that Bridge 3 can repair.
- Number-conserving coherent hopping still becomes stochastic hopping, so it stays number-conserving.
- This is the Tsubouchi "symmetric twirling" idea, specialized to a U(1) charge.

**Tools for (a) or any coherent leakage.**

**Tool A, gauge randomization (zero CZ).**
- Between full layers, apply Rz(φ_j) to all three qubits of register j, with fresh random φ_j per circuit instance.
- Since Σ_i Z_i = 3 − 2N_j, this equals a global phase times e^(iφ_j N_j). On the one-hot sector that is a global phase, so the ideal circuit is unchanged (the mixer conserves N_j and the cost layer is diagonal).
- Coherently accumulating leakage amplitudes, which carry relative phases e^(iφ(N−1)), are dephased: a direct port of Lamm et al.

**Tool B, single-body protection (zero CZ).**
- Add Σ_j c_j·N_j with incommensurate c_j to every cost layer. These are again just Rz gates.
- This is Halimeh et al.'s single-body protection: it is a constant on the feasible sector and energetically detunes leakage pathways.

**Experiment.**
0. **Step 0 above:** weight-histogram discriminator on existing counts.
1. **Local Aer noisy simulation** (about 1 week). Model:
   - coherent over-rotation of each XY block plus ZZ crosstalk during idles;
   - T1/T2 and readout error.

   Compare five variants: none, Pauli twirl, Z-only twirl, Tool A, Tool B. Metrics: valid fraction, register weight histogram, P(opt | valid), raw P(opt).
2. **QPU:** KM r = 3 on 1–2 instances, ~4k shots per variant (my estimate: ~10–20 s total, from the project's ~23–42 s per previous batch). Variant order follows step 0:
   - **if (b):** untwirled, Pauli twirl, Z-only twirl;
   - **if (a):** untwirled, Tool A, Tool B.

**Interesting either way.**
- **If the Z-only twirl recovers the untwirled valid fraction while keeping the twirl's benefit on P(opt | valid):** mechanism (b) is confirmed. The project gets a symmetry-adapted twirling recipe for any one-hot or excitation-preserving circuit, which I did not find published for QAOA. It also makes errors erasure-like for Bridge 3.
- **If Tool A or B raises the valid fraction:** a coherent leakage channel exists, and the project gets a free (virtual-Z) mitigation.
- **If neither helps:** the twirling penalty comes from added duration or removed coherent cancellations. Simulation can separate these, which closes the anomaly.
- **Speculative:** the XpXm versus XY4 dynamical-decoupling difference may also be a symmetry effect: X-type pulses transiently leave the N_j sector, while XY4 averages differently. `[speculation]`

### Gaps
- I found no paper applying gauge randomization or single-body protection to constraint-preserving QAOA; the search was limited.
- I did not verify how IBM's current twirling implementation (Qiskit Runtime) chooses twirl groups, so the mechanism must be checked in simulation before it is asserted.

---

## 3. The one-hot register as an erasure-detecting code (QEC, erasure conversion)

### Takeaway
A 3-qubit one-hot register is a "three-rail" generalization of the dual-rail erasure qubit:
- **T1 decay** of the single excitation gives |000⟩, an erasure with a known location;
- **0 → 1 flips** give weight-2 patterns with two candidate values.

The erasure literature says not to discard erased shots but to decode them. With register-level repair by classical best response, a large share of the ~62% of shots that are currently discarded may become usable.

All of this works on existing hardware counts, so this is the cheapest bridge with a direct hardware payoff.

### Cited Findings
- **Erasure conversion** turns dominant errors into erasures, i.e. errors at known locations, in alkaline-earth Rydberg qubits — [Wu, Kolkowitz, Puri, Thompson, Nat. Commun. 13, 4657 (2022), arXiv:2201.03540](https://arxiv.org/abs/2201.03540).
- **Erasure qubits** in superconducting circuits overcome the T1 limit by converting decay into detectable erasures — [Kubica et al., PRX 13, 041022 (2023), arXiv:2208.05461](https://arxiv.org/abs/2208.05461).
- **Dual-rail transmon qubit** — [Levine et al., PRX 14, 011051 (2024), arXiv:2307.08737](https://arxiv.org/abs/2307.08737) (details from search summary):
  - the qubit is encoded in the single-excitation space of two transmons;
  - relaxation shows up as leakage to |00⟩, detectable as an erasure;
  - millisecond-scale in-subspace coherence;
  - erasure-dominated single-qubit gate errors of ~2×10⁻³;
  - mid-circuit erasure checks through an ancilla.
- **Symmetry verification** discards shots that violate a conserved quantity — [Bonet-Monroig et al., PRA 98, 062339 (2018), arXiv:1807.10050](https://arxiv.org/abs/1807.10050).
  - **Symmetry expansion** generalizes this to estimators beyond plain post-selection — [Cai, Quantum 5, 548 (2021), arXiv:2101.03151](https://arxiv.org/abs/2101.03151).
- **Symmetry verification in QAOA** is characterized in [Kakkar et al., QCE 2022, arXiv:2204.05852](https://arxiv.org/abs/2204.05852) and in [Shaydulin & Galda, QCE 2021, arXiv:2106.04410](https://arxiv.org/abs/2106.04410).
  - Search snippet `[unverified]`: up to 19.2% objective improvement on IonQ.
- **Iceberg code** [[k+2, k, 2]] — [Self, Benedetti, Amaro, Nat. Phys. 20, 219 (2024), arXiv:2211.06703](https://arxiv.org/abs/2211.06703).
  - With QAOA on Quantinuum H2, it beats the unencoded circuit up to 20 logical qubits — [He, Amaro, Shaydulin, Pistoia, Commun. Phys. 8, 217 (2025), arXiv:2409.12104](https://arxiv.org/abs/2409.12104).
  - Co-compilation raises success at 22 algorithmic qubits from 44% to 65%, post-selection rate from 4% to 33%, and gives an advantage up to 34 qubits — [Jin et al., arXiv:2504.21172](https://arxiv.org/abs/2504.21172).
- **Quantum Zeno dynamics:** repeated projective measurements confine evolution to the feasible subspace with few ancillas and no post-selection; demonstrated on Quantinuum H1-2 — [Herman et al., Commun. Phys. 6, 219 (2023), arXiv:2209.15024](https://arxiv.org/abs/2209.15024).
- **Project data** — [`d2d_qaoa/ALLAPOT.md`]:
  - KM r = 3 valid fraction is ~37–39% on p = 4 (12 qubits);
  - errors appear to accumulate per sample;
  - `exp3_hw_ls.py` already pushes hardware samples through "random fill for invalid registers + 1-opt".

### Inferences
**Shared structure (derived).**
- The register is a constant-weight code of distance 2 for bit flips: it detects any single flip and corrects none.
- At the register level, however, other registers are intact. Classically, one erased register can be filled by a conditional argmin over its 3 options given the other registers: a one-step best response, or "erasure decoding".

**Yield arithmetic.** This assumes independent registers, which the project's "errors accumulate per sample" note says is optimistic.
- 0.38 valid on 4 registers gives about 0.785 per register.
- P(exactly one bad register) = 4·0.785³·0.215 ≈ 0.42.
- Single-erasure repair could therefore raise usable shots from 38% to as much as ~80%.

**Experiment (existing kingston counts; no QPU; about 1 week).**
1. Classify each register syndrome: 000, weight 2, or 111.
2. Repair rules:
   - **R0:** post-select (current baseline).
   - **R1:** random fill (≈ exp3 without the 1-opt step).
   - **R2:** best-response fill of single erasures only.
   - **R3:** maximum-likelihood decoding of weight-2 registers, using asymmetric 0→1 / 1→0 rates measured from the W-only control circuits.
3. Report P(opt) per shot and per CZ.
4. **Key controls:**
   - (a) apply the same repair to uniformly random feasible samples with the same erasure pattern;
   - (b) apply it to W-only circuit samples.

   Only the excess over these controls is QAOA information.
5. Optional, in noisy simulation only: a mid-circuit parity flag per register (Zeno / erasure-check style), costed in CZs on heavy-hex.

**Interesting either way.**
- **If R2/R3 on QAOA samples clearly beat R2/R3 on the controls:** QAOA correlations survive in partially corrupted shots, and post-selection wastes real information. That is a quantified, reusable result for any one-hot QAOA.
- **If the excess vanishes:** the gain is purely classical. That sets the fair baseline any one-hot QAOA hardware claim must clear, and complements exp3 by isolating repair from full 1-opt.

### Gaps
- I did not find a published analysis of register-level erasure repair for one-hot QAOA specifically.
- The independence of register errors is unverified; the yield estimate is an upper bound under that assumption.
- Wu et al. and Kubica et al. are cited at title/abstract level; their numerical thresholds are not used here.

---

## 4. Quantum walks and search: the mixer is a walk on the Hamming graph, and Grover is the yardstick

### Takeaway
For 3-option registers there is an exact identity in the one-excitation sector:
- ring-XY = complete-XY = a per-register Grover (selective-phase) mixer;
- the full mixer is a continuous-time quantum walk on the Hamming graph H(p,3).

Consequences:
- The ring-vs-complete mixer literature does not apply to m = 2, only to m ≥ 3.
- Unstructured Grover search over the 3^p feasible states is a sharp, cheap yardstick at these sizes. At p = 4 it reaches ~50% in 3 rounds, whereas the linear-ramp QAOA needs 13 layers to match one LS restart (~33%).
- **Caveat:** this Grover figure assumes an oracle that already marks the optimum, and Grover rounds are not cost-equal to QAOA layers (multi-controlled gates). The fair comparisons are Grover-mixer and threshold QAOA with the cost phase, and CZ-per-round after transpilation.

### Cited Findings
- **XY mixers:** the complete-graph XY mixer outperforms the ring XY mixer at finite depth; the ring version can be implemented in logarithmic depth. Applied to one-hot graph coloring — [Wang, Rubin, Dominy, Rieffel, PRA 101, 012320 (2020), arXiv:1904.09314](https://arxiv.org/abs/1904.09314).
- **Grover-mixer QAOA:** "Solutions with the same objective value are always sampled with the same amplitude." The operators can be implemented exactly, without Trotter error — [Bärtschi & Eidenbenz, QCE'20, arXiv:2006.00354](https://arxiv.org/abs/2006.00354).
- **Threshold-based QAOA** (Grover mixer plus threshold oracle) — [Golden et al., QCE'21, arXiv:2106.13860](https://arxiv.org/abs/2106.13860).
- **Lower bound for Grover-type mixers:** such QAOA "requires at least a polynomial number of rounds to guarantee any constant approximation ratios for most problems". The framework also recovers the Grover lower bound — [Benchasattabuse et al., PRA 111, 062411 (2025), arXiv:2308.15442](https://arxiv.org/abs/2308.15442).
- **Quantum walk optimization:** efficient circuits for continuous-time quantum walks over efficiently indexable combinatorial sets; such walks form the mixing operator of a generalized QAOA (QWOA) — [Marsh & Wang, PRR 2, 023302 (2020), arXiv:1912.07353](https://arxiv.org/abs/1912.07353).
- **Fermionic QAOA:** free-fermion mixers for problems with particle-number constraints — [Yoshioka et al., PRR 5, 023071 (2023), arXiv:2301.10756](https://arxiv.org/abs/2301.10756) (content claim from memory `[unverified]`; title and venue verified).
- **Project data** — [`d2d_qaoa/ALLAPOT.md`]:
  - KM mixer H_M = −Σ_ring (XX+YY) per 3-qubit register;
  - the "exact" line implementation equals the ring exponential only in the one-excitation sector;
  - break-even r* ≈ 13 at p = 4.

### Inferences
**Exact identity (derived).**
- A 3-qubit ring is the triangle K₃.
- In the one-excitation sector, Σ_edges (XX+YY)/2 acts as the adjacency matrix A = J − I = 3|W⟩⟨W| − I.
- Hence e^(iβA) = e^(−iβ)·[I + (e^(3iβ) − 1)·|W⟩⟨W|]: a Grover-type selective phase about the register's W state.
- The product over registers is e^(iβ·Σ_j A_j), the quantum walk on the Cartesian product K₃□…□K₃ = H(p,3). Its eigenbasis is the qutrit Fourier basis on each register.

Consequences:
- For m = 2 there is no ring-vs-complete choice to make.
- For m ≥ 3 (k ≥ 4 options, as in exp2) the Wang et al. comparison becomes relevant.
- In leaked sectors, a weight-2 register is the particle–hole mirror of weight 1. The ideal mixer moves the hole but never returns the register to weight 1, so leaked population is never "healed" by mixing.

**Grover yardstick (derived arithmetic, unique optimum assumed; degeneracy only helps).**
P(r) = sin²((2r+1)·asin(1/√N)).

| p | N = 3^p | P(opt) after r rounds | Rounds to ~33% | Rounds to ~100% |
|---|---|---|---|---|
| 4 | 81 | r = 2: 0.28; r = 3: 0.50; r = 7: 0.99 | ~2–3 | 7 |
| 6 | 729 | – | ~8 | ~21 |

Grover rounds are not cost-equal to QAOA layers: the diffusion and oracle need multi-controlled gates.

**Experiment (ideal simulation in the 3^p space; days).** For p = 4–8, compare P(opt) per round for:
1. product-Grover QAOA (the current mixer, with cost phase);
2. global Grover-mixer QAOA;
3. threshold QAOA with an exact threshold;
4. textbook Grover with a known-optimum oracle.

Then transpile one round of each to heavy-hex to get CZ-per-round.

**Interesting either way.**
- **If the structured product mixer does worse per round than unstructured Grover:** at these sizes the project's QAOA is not exploiting structure, a crisp, citable statement. The size at which the product mixer overtakes Grover marks where structure starts to matter.
- **If it does better:** that is direct evidence that the Hamming-graph walk plus cost phase uses problem structure.

### Gaps
- I did not find a paper stating the ring = complete = per-register Grover identity for 3-option one-hot registers.
  - It is elementary, and I checked it numerically on 2026-11-25 with numpy/scipy in the project venv:
    - the ring-XY Hamiltonian restricted to {100, 010, 001} equals A_K₃;
    - it conserves Hamming weight;
    - e^(iβA) equals the selective-phase form above.
  - The Grover table values were computed the same way.
  - The project's own self-test should still confirm it against `d2d_v3.py`'s compiled mixer.
- I did not verify the Yoshioka et al. content beyond title and venue.

---

## 5. Spin glasses: the D2D register is a spin-1 Blume–Emery–Griffiths spin, and phase transitions tell where the hard instances are

### Takeaway
With s ∈ {+1, −1, 0} for (channel 1, channel 2, reject), the D2D cost is exactly a spin-1 model: bilinear + biquadratic + a channel-asymmetry term, with a crystal field set by γ.

Spin-1 glasses and Blume–Capel models have first-order transitions and tricritical points as the crystal field varies. First-order transitions are the generic bottleneck for annealing-like protocols, and LR-QAOA is a Trotterized anneal.

The project already has the knob: `GAMMA_MULT`. A 2–3 week sweep yields a principled hard-instance generator and a "phase diagram" figure.

### Cited Findings
- **Ghatak–Sherrington model** (spin-1 SK spin glass with crystal field) — [Crisanti & Leuzzi, PRL 95, 087201 (2005), arXiv:cond-mat/0504677](https://arxiv.org/abs/cond-mat/0504677) (search-summary level):
  - the crystal-field/temperature phase diagram has a continuous line meeting a first-order line at a tricritical point;
  - there is reentrance ("inverse freezing");
  - transition lines are computed with full replica-symmetry breaking.
  - Follow-up: [Leuzzi, arXiv:cond-mat/0605376](https://arxiv.org/abs/cond-mat/0605376).
- **Random constraint satisfaction:** clustering and condensation transitions in the solution space (including coloring) locate where local algorithms start to fail — [Krzakala et al., PNAS 104, 10318 (2007), arXiv:cond-mat/0612365](https://arxiv.org/abs/cond-mat/0612365).
- **Random graph coloring:** critical connectivity thresholds, and a message-passing algorithm for the hard-but-colorable regime — [Braunstein et al., PRE 68, 036702 (2003), arXiv:cond-mat/0304558](https://arxiv.org/abs/cond-mat/0304558).
- **Flat landscapes:** optimized adiabatic algorithms get a quadratic speedup over a wide class of MCMC methods on hard instances with flat low-energy landscapes, with counter-examples showing slowdown — [Cain et al., arXiv:2306.13123](https://arxiv.org/abs/2306.13123).
- **Project:** γ_k is drawn from a range proportional to `GAMMA_MULT·Q`, and β levels are ≥ 1 for all off-diagonal pairs — [`d2d_qaoa/d2d_v2.py`, `make_instance_v2`].

### Inferences
**Exact mapping (derived).**
- Use [s = +1] = (s² + s)/2 and [s = −1] = (s² − s)/2, and write B^c_kl = β_klc + β_lkc.
- Then c = Σ_k γ_k(1 − s_k²) + Σ_{k<l} [J_kl·s_k·s_l + K_kl·s_k²·s_l² + L_kl·(s_k²·s_l + s_k·s_l²)], with J = K = (B⁰ + B¹)/4 and L = (B⁰ − B¹)/4.
- With channel-symmetric gains (L = 0), this is a pure BEG model with J = K > 0: antiferromagnetic bilinear plus repulsive biquadratic coupling, and a crystal field from γ.
- The graph is complete, so it is frustrated: any triangle with 2 channels must contain a same-channel pair. Rejection (s = 0) relieves frustration at cost γ.
- **Numerical check** (2026-11-25, project venv, against `all_costs` on (p, seed) = (4, 1013), (5, 1010), (6, 1005)): max |c − E_spin-1| = 0.0 over all 3^p assignments, with the L term included. The minimum off-diagonal β level is 1 on all three, so the graph is complete.

**Prediction.**
- As γ/β varies, instances move from an "admit-all, frustrated" regime to a "reject-many" regime.
- Hardness for annealing-like QAOA should peak near the coexistence/first-order region.
- Local search may or may not peak there, which is the interesting comparison.

**Experiment (2–3 weeks).** Sweep `GAMMA_MULT`, and a channel-asymmetry scale for L. At each point use 20 instances with p = 4–8 and record:
- the fraction of rejected registers in the optimum;
- the number of 1-opt local minima;
- the minimum spectral gap along the linear-ramp path, restricted to the feasible subspace (exact diagonalization up to 3^7 = 2187 states is trivial);
- P(opt) for LS, SA and LR-QAOA.

**Interesting either way.**
- **If a hardness peak exists:** the project gains a physically motivated instance generator and can test whether the QAOA-vs-LS gap narrows or widens there.
- **If there is no peak at these sizes:** the current instances sit in an easy phase. This justifies, or forces a change of, the instance class with a citable reason.

### Gaps
- The phase diagram of an antiferromagnetic (positive-weight), geometric, complete-graph BEG model with random channel asymmetry is not in the sources I found. The Ghatak–Sherrington results are for random-sign couplings, so the analogy is structural, not quantitative.
- The finite-size signatures at p ≤ 12 may be weak; the gap minimum is the most sensitive probe.
- Two references I know but did not fetch (`[unverified]`):
  - the original BEG model: Blume, Emery, Griffiths, PRA 4, 1071 (1971), DOI 10.1103/PhysRevA.4.1071;
  - first-order (mean-field-like) transitions giving exponentially small annealing gaps: Jörg et al., PRL 104, 207206 (2010).

  The "first-order → hard for annealing" step of the prediction rests on the second one, so verify it before using it.

---

## 6. Physics-inspired classical machines: Ising/Potts machines as a classical control for "penalty vs native constraint"

### Takeaway
Analog Ising machines face the same split as the project:
- one-hot penalty QUBOs, which need λ tuning and have rough landscapes;
- native q-state "Potts" encodings or higher-order formulations.

Their literature has measured this gap classically. Reproducing the project's pattern (big raw difference, small post-selected difference) with a 50-line numpy simulated-bifurcation / oscillator model would show whether the pattern is quantum or an encoding effect.

### Cited Findings
- **Review** of Ising machines as hardware solvers — [Mohseni, McMahon, Byrnes, arXiv:2204.00276](https://arxiv.org/abs/2204.00276) (journal reference not checked).
- **Potts models in QUBO form:** written with one-hot binaries plus a penalty whose strength λ controls the constraint — [Okada, Ohzeki, Tanaka, arXiv:1904.01522](https://arxiv.org/abs/1904.01522) (search level).
  - Tuning λ "is a tedious task" — [Sci. Rep. s41598-019-49539-6](https://www.nature.com/articles/s41598-019-49539-6) (snippet level).
- **Max-3-Cut on an analog Ising machine:** a higher-order formulation gives smoother landscapes than one-hot, and solves faster; a rescaling heuristic comes close — [De Prins et al., arXiv:2508.00565](https://arxiv.org/abs/2508.00565).
  - A Phys. Rev. Applied paper reports higher success rates and faster time-to-solution for higher-order versus one-hot formulations — [DOI 10.1103/vqsv-jzk4](https://journals.aps.org/prapplied/abstract/10.1103/vqsv-jzk4) (title and authors `[unverified]`).
- **Native Potts hardware:** coupled CMOS ring oscillators with N-th sub-harmonic injection locking hold multivalued Potts spins; benchmarked on 3-coloring — [Gonul & Taskin, arXiv:2504.04223](https://arxiv.org/abs/2504.04223).
  - Oscillators under N-th sub-harmonic injection locking have a Lyapunov function analogous to the vector Potts Hamiltonian — [Berkeley EECS-2022-198](https://www2.eecs.berkeley.edu/Pubs/TechRpts/2022/EECS-2022-198.html) (snippet level).

### Inferences
**Experiment (1–2 weeks, numpy).** On the same instances, compare:
- (a) ballistic simulated bifurcation on the one-hot penalty QUBO, with a λ sweep and λ chosen as in the project's `results_lambda` protocol;
- (b) a native 3-phase clock/Potts oscillator model (phase dynamics with 3rd-harmonic locking);
- (c) the domain-wall or binary encodings from exp5/exp2.

Metrics: raw feasible fraction, P(opt | feasible), raw P(opt).

**Interesting either way.**
- **If the classical analog reproduces "large raw gap, small post-selected gap":** the penalty-vs-constraint-preserving pattern is a landscape/encoding property. The thesis should say so explicitly and stop attributing it to quantum mixing.
- **If it does not:** the QAOA pattern is specific to coherent mixing, which is a stronger and more interesting claim.

### Gaps
- I found no paper combining simulated bifurcation with a native Potts encoding directly. The 3-phase oscillator model would be the student's own construction.
- The simulated-bifurcation reference (Goto et al., Sci. Adv. 5, eaav2372 (2019)) is from memory and was not fetched `[unverified]`.

---

## 7. Game theory and wireless resource allocation: 1-opt local search is best-response dynamics in a potential game

### Takeaway
With "cooperative" utilities (each D2D pair pays the interference it receives plus the interference it causes), the allocation is an exact potential game whose potential is the project's cost. Then:
- 1-opt moves are best responses;
- 1-opt local minima are pure Nash equilibria;
- log-linear learning is Gibbs sampling, i.e. simulated annealing at fixed temperature (a standard result; its source is listed under Gaps as unverified).

The game-theory and wireless literature therefore explains why LS is strong: few equilibria and a dominant optimal basin. It also gives metrics (price of anarchy, basin mass) that sharpen QAOA comparisons.

### Cited Findings
- **Potential games:** definition; at most one potential up to a constant; exact potential games are congestion games — [Monderer & Shapley, Games Econ. Behav. 14, 124 (1996), DOI 10.1006/game.1996.0044](https://tildesites.bowdoin.edu/~mirfan/files/3210/Monderer_Shapley_1996_Potential%20Games.pdf).
- **Channel allocation as a potential game** — [Nie & Comaniciu, arXiv:cs/0602019](https://arxiv.org/abs/cs/0602019) (search level):
  - it converges to a deterministic Nash equilibrium;
  - the utility is designed for cooperative users;
  - the exact potential holds under sequential best response.
- **Physical (SINR) interference with local information:** Nash-equilibrium existence cannot be assured, though best response reached one in most experiments — [Gállego et al., arXiv:2501.16890](https://arxiv.org/abs/2501.16890) (search level).
- **Project:** β_{k,l,c} uses the power of transmitter k, so interference is asymmetric — [`d2d_qaoa/d2d_v2.py`].

### Inferences
**Shared structure (derived).**
- Under the cooperative utility, the change in a player's cost under a unilateral switch equals the change in total cost. So the game has an exact potential, and 1-opt = best response.
- Under the selfish (received-only) utility with asymmetric β, the game is generally not a potential game. Best response can cycle, which gives a quantifiable "price of selfishness" for distributed D2D.

**Experiment (about 1 week, brute force up to 3^12).**
1. Enumerate all pure Nash equilibria (1-opt minima).
2. Measure basin sizes under random-order best response.
3. Compute price of anarchy and price of stability.
4. Compute the QAOA output's basin mass: the probability that a QAOA sample lies in the optimum's basin. This is the natural success metric for the QAOA + best-response hybrid of exp3.
5. Correlate these with QAOA P(opt), extending exp6.

**Interesting either way.**
- **If there are very few equilibria with a dominant optimal basin:** this explains the flat ~33–36% 1-opt success and why fixed-depth QAOA cannot compete. Many-equilibrium instances (Bridge 5 knob) are then the discriminating benchmark.
- **If there are many equilibria yet LS still succeeds:** basin geometry, not equilibrium count, is the key quantity, which redirects the hardness analysis.

### Gaps
- I did not find a game-theoretic analysis of this exact D2D model; the wireless potential-game papers use different utilities and interference models.
- Two standard results used in the Takeaway, cited from memory and not fetched (`[unverified]`):
  - log-linear learning samples a Gibbs distribution over the potential (Blume, 1993);
  - the marginal-contribution utility design for cooperative control (Marden, Arslan, Shamma, IEEE T-SMC-B, 2009).

---

## 8. Quantum-enhanced MCMC on the feasible space (Layden et al.): QAOA circuits as proposal generators

### Takeaway
Layden et al. use a short quantum evolution as a Metropolis–Hastings proposal. Correctness then comes from the classical accept/reject step, not from circuit quality.

On the one-hot feasible space, a palindromic constraint-preserving circuit gives symmetric proposals, and an infeasible measurement simply becomes a rejected move. The ~1/3 valid fraction turns from "discarded samples" into "acceptance rate".

This is a genuinely different, honest use case, in which "beat 1-opt" is not the metric. It costs 2–4 weeks of simulation plus an optional ~30–60 s of QPU time.

### Cited Findings
- **Layden et al.** — [Nature 619, 282 (2023), arXiv:2203.12497](https://arxiv.org/abs/2203.12497):
  - **Proposal:** Q(s′|s) = |⟨s′|U|s⟩|². Symmetric Hamiltonians give U = Uᵀ, so the proposal ratio is 1 and acceptance reduces to the Boltzmann ratio.
  - **Robustness:** errors "merely slow the convergence at low T"; full depolarization reduces the method to a uniform proposal.
  - **Gap scaling:** ⟨δ⟩ ∝ 2^(−kn), with k ≈ 0.264 (quantum) versus 0.94 (local) and 0.948 (uniform).
  - **Sizes and hardware:** n = 3–10, 500 instances per n; a hardware run at n = 10 on 27-qubit ibmq_mumbai.
  - **Regime:** the advantage appears for T ≲ 1.
- **Orfi & Sels** — [arXiv:2408.07881](https://arxiv.org/abs/2408.07881): the speedup requires fine-tuned quenches; the long-time gap is tied to the inverse participation ratio of classical states in the eigenbasis.
- **Bottleneck bound** — [Orfi & Sels, arXiv:2403.03087](https://arxiv.org/abs/2403.03087): in a worst-case rank-1 Gibbs setting, the low-T gap is O(2^(−N)) for any unitary proposal.
- **Coarse-grained variant** using ~√n qubits — [Ferguson & Wallden, PRR 7, 013231 (2025)](https://journals.aps.org/prresearch/pdf/10.1103/PhysRevResearch.7.013231) (title `[unverified]`).

### Inferences
**Shared structure (derived).**
- U = KM-QAOA with palindromic layer order, for example cost(γ/2)·mixer(β)·cost(γ/2) repeated, has real symmetric generators in the computational basis. Hence U = Uᵀ and Q is symmetric on the feasible set.
- MH then guarantees the exact Gibbs distribution of the D2D cost, regardless of how good the angles are.

**Experiment.**
1. **Ideal simulation, p = 4–7:**
   - build Q for a few quench settings (r = 1–3);
   - compute the MH spectral gap at low T;
   - compare with a local proposal (heat-bath resampling of one register) and a uniform proposal;
   - fit the gap exponent in 3^p, as in Layden et al.
2. **Noise:** add an amplitude-damping/readout model. Treat infeasible outcomes as rejections, and measure the bias of the stationary distribution against exact Gibbs, since T1 breaks proposal symmetry.
3. **Optional QPU, p = 4:** ~20 start states × ~200 shots, for an empirical proposal matrix.

**Interesting either way.**
- **If the quantum proposal's gap exponent beats local proposals at low T:** constraint-preserving circuits are useful samplers even where they are poor optimizers. That is a positive, publishable reframing.
- **If not:** the result is consistent with Orfi & Sels' bounds and still documents a constrained (one-hot) variant with hardware-relevant noise analysis.

### Gaps
- I did not find a quantum-enhanced MCMC study on one-hot or constraint-preserving feasible spaces; the search was limited.
- The effect of asymmetric (T1) noise on detailed balance is not quantified in the sources fetched.

---

## 9. Qudits and qutrits: does a native 3-level encoding remove the feasibility problem?

### Takeaway
Yes by construction, since every qutrit basis state is a feasible choice. But it removes error detection with it:
- the one-hot qubit register is a distance-2 code;
- a qutrit has no redundancy, so decays and flips become undetectable wrong choices rather than flagged leakage.

Whether that trade pays off is a break-even calculation the student can do in 1–2 weeks. Realistic qutrit hardware access within a semester is doubtful.

### Cited Findings
- **Qudit QAOA** — [Deller et al., PRA 107, 062410 (2023), arXiv:2204.00340](https://arxiv.org/abs/2204.00340) (search summary):
  - integer costs encoded via angular-momentum and generalized Pauli operators;
  - three ways to include constraints: penalties, ancilla-conditional gates, and a dynamical-decoupling strategy;
  - a charging problem mapped to max-k graph coloring;
  - a cold-atom realization proposed.
- **Universal trapped-ion qudit processor** — [Ringbauer et al., Nat. Phys. 18, 1053 (2022), arXiv:2109.06903](https://arxiv.org/abs/2109.06903).
- **Qutrit QAOA for graph 3-coloring,** compared with qubits in noiseless simulation — [Bottrill, Pandey, Di Matteo, arXiv:2308.08050](https://arxiv.org/abs/2308.08050).
  - The related UBC thesis concludes from noisy simulation that current transmon qutrit entangling gates are too slow and infidelity-prone to realize the resource advantage — [UBC thesis record](https://open.library.ubc.ca/collections/24/items/1.0450016) (search summary).
- **Review of superconducting qudit processors** (transmons, RF cavities) for optimization and other applications — [Venturelli et al., arXiv:2506.05608](https://arxiv.org/abs/2506.05608).
  - Search snippet `[unverified]`: graph coloring is a natural fit because the one-hot constraint is built in.

### Inferences
**Design insight (derived).**
- On a transmon, T1 decay moves |2⟩ → |1⟩ → |0⟩.
- Assigning reject = |0⟩ makes the dominant error a "safe" failure: it costs γ_k but creates no interference.
- In the one-hot qubit encoding the analogous decay produces a detectable 000. The level ordering is therefore a free design parameter worth reporting.

**Experiment (numpy density matrices: 3⁴ = 81-dimensional for p = 4).**
1. Simulate qutrit QAOA with per-gate depolarizing noise plus amplitude damping, for several two-qutrit error rates.
2. Compare raw P(opt) per shot with the qubit one-hot encoding's post-selected and repaired yield per shot (Bridge 3), at matched "error per two-body interaction".
3. Find the break-even qutrit gate error, and compare with the fidelities reported in the qudit literature.

**Interesting either way.**
- **If the break-even is above current qutrit errors:** qudits are a concrete hardware direction.
- **If below:** the one-hot redundancy is worth its extra qubits. This supports the "one-hot register is a code" viewpoint of Bridge 3.

### Gaps
- I did not verify current public access to pulse-level or qutrit control on IBM, or to qudit modes on IonQ; I believe neither is generally available (`[unverified]`).
- I did not retrieve specific two-qutrit gate fidelities.
- My single search found no hardware qutrit-QAOA graph-coloring experiment, which is a limited-search negative, not a proof of absence.

---

## 10. Overlap-gap property, locality and message passing: mostly a "this theory does not apply here" result, plus native-simplex classical baselines

### Takeaway
The OGP and locality obstructions for QAOA are proved for sparse graphs (light-cone arguments) or for dense even-q ≥ 4 spin glasses.

The D2D instance graph is complete: every off-diagonal β is ≥ 1 by construction. So at depth 1 QAOA already sees the whole graph, and the locality bounds are vacuous.

The actionable parts are:
- a finite-size overlap-structure analysis (an OGP proxy);
- belief propagation / approximate message passing (BP/AMP) baselines that live natively on the 3-state simplex.

The insight per effort is medium-low.

### Cited Findings
- **Locality:** at depth below a degree-dependent constant times log n, QAOA cannot beat a certain independent-set size, because of locality plus the OGP — [Farhi, Gamarnik, Gutmann, arXiv:2004.09002](https://arxiv.org/abs/2004.09002).
- **Constant-level QAOA on spin glasses** is "bounded away from optimality" for pure q-spin models with even q ≥ 4, via a dense-from-sparse reduction — [Basso, Gamarnik, Mei, Zhou, FOCS 2022, arXiv:2204.10306](https://arxiv.org/abs/2204.10306).
- **Coupled OGP and local algorithms on random Max-k-XOR** — [Chou, Love, Sandhu, Shi, arXiv:2108.06049](https://arxiv.org/abs/2108.06049).
- **Survey** of the OGP — [Gamarnik, arXiv:2109.14409](https://arxiv.org/abs/2109.14409).
- **High-depth QAOA** on the SK model and large-girth MaxCut — [Basso et al., TQC 2022, arXiv:2110.14206](https://arxiv.org/abs/2110.14206).
  - **Montanari's message-passing algorithm** reaches near-optimal SK energies in quadratic time with high probability — [Montanari, arXiv:1812.10897](https://arxiv.org/abs/1812.10897).
- **Local classical algorithms** match or beat low-depth QAOA — [Hastings, arXiv:1905.07047](https://arxiv.org/abs/1905.07047); [Marwaha, Quantum 5, 437 (2021), arXiv:2101.05513](https://arxiv.org/abs/2101.05513).
- **BP / survey-propagation** algorithms for coloring — [Braunstein et al., arXiv:cond-mat/0304558](https://arxiv.org/abs/cond-mat/0304558).
- **Project:** β levels are rint(1 + (Q−1)·…) ≥ 1 for every k ≠ l, so the interaction graph is complete — [`d2d_qaoa/d2d_v2.py`]. Numerically confirmed: the minimum off-diagonal β is 1 on three test instances; see Bridge 5.

### Inferences
**Experiment (1–2 weeks).**
1. For p = 6–12, enumerate all configurations within δ of the optimum. Plot the histogram of their pairwise register-level Hamming distances, and look for a forbidden band (an OGP proxy).
2. Implement min-sum loopy BP and a simple AMP-style iteration on 3-state variables. These need no one-hot penalty and are natural classical "constraint-preserving" baselines.

**Interesting either way.**
- **If an overlap gap emerges** (especially near the Bridge 5 transition): it links instance hardness to solution geometry.
- **If none emerges:** OGP theory gives no obstruction here for local or classical methods, consistent with LS success.

### Gaps
- No OGP results exist for positive-weight dense spin-1 models in the sources I found.
- For SK the absence of an OGP is the assumption behind Montanari's result, so analogies to this model are heuristic.

---

## 11. Rydberg atom arrays: native "at most one" via blockade, and weighted MIS

### Takeaway
On Rydberg arrays, "at most one channel per pair" is physical: two atoms within the blockade radius, with reject = both in the ground state. That gives no third qubit and no leakage in the one-hot sense.

But D2D interference is a soft quadratic penalty, whereas MWIS natively encodes only hard conflicts. Soft terms need QUBO → MWIS gadgets with about quadratic overhead.

The experiment is the mapping itself: thresholded hard-interference instances map to MWIS on G□K₂ with 8–16 atoms, which can be simulated exactly.

### Cited Findings
- **Rydberg MIS experiment:** MIS on Rydberg arrays with up to 289 qubits, with a reported superlinear speedup over SA on hard instances — [Ebadi et al., Science 376, 1209 (2022), arXiv:2202.09372](https://arxiv.org/abs/2202.09372).
- **General mappings** to MWIS on unit-disk graphs "with at most a quadratic overhead in the number of qubits", covering arbitrary-connectivity MIS, QUBO and factoring — [Nguyen et al., PRX Quantum 4, 010316 (2023), arXiv:2209.03965](https://arxiv.org/abs/2209.03965).
- **3D arrays with auxiliary atoms** realize non-planar and high-degree graphs — [Kim et al., Nat. Phys. 19, 755 (journal ref as listed on arXiv), arXiv:2109.03517](https://arxiv.org/abs/2109.03517).
- **Classical hardness check:** Union-Jack-like instances "can be solved to optimality for up to thousands of nodes within minutes"; higher connectivity is harder; the authors propose ways to tune hardness — [Andrist et al., PRR 5, 043277 (2023), arXiv:2307.09442](https://arxiv.org/abs/2307.09442).
- **When a speedup can appear:** a quadratic speedup of optimized adiabatic evolution only on flat low-energy landscapes — [Cain et al., arXiv:2306.13123](https://arxiv.org/abs/2306.13123).

### Inferences
**Mapping (derived).**
- **Atoms:** each D2D pair gets two atoms, one per channel, blockaded with each other.
- **Vertex weights:** the admission utility γ_k becomes the vertex weight.
- **Hard interference:** if β exceeds a threshold τ, add a blockade edge between the same-channel atoms of the two pairs.
- **Resulting problem:** the thresholded problem is a maximum-weight 2-colorable induced subgraph, i.e. MWIS on G□K₂.
- **Soft interference:** soft terms need the Nguyen et al. gadgets.

**Experiment (2–4 weeks, simulation only).**
1. Sweep τ and measure how much of the true optimum's cost the hard-threshold version retains.
2. Test whether G□K₂ is a unit-disk graph for typical geometric layouts, with a small brute-force embedding search. Otherwise count gadget atoms.
3. Run exact adiabatic-sweep simulations for 8–16 atoms, in numpy/QuTiP or a vendor simulator (Bloqade/Pulser availability `[unverified]`).

**Interesting either way.**
- **If the problem is natively unit-disk:** D2D allocation has a leakage-free native platform, a strong "distant field" result.
- **If not:** the overhead quantifies the price. Combined with Andrist et al., this argues against expecting advantage at these sizes.

### Gaps
- QuEra/Pasqal hardware access is paid, and free-tier availability is unverified.
- I did not verify whether geometric D2D conflict graphs (pairs are transmitter–receiver segments, not points) are close to unit-disk.

---

## 12. Decoded quantum interferometry: a fast structural check that should give a clean "no"

### Takeaway
Decoded quantum interferometry (DQI) needs objectives that are sums of functions of linear forms over a finite field, and a dual code with large minimum distance.

The D2D pair term decomposes into functions of 4 linear forms over F₃. But the dense complete graph makes the code distance at most about 3, so the decodable ℓ is at most 1. The 2025–26 follow-ups show that even MaxCut needs a large girth to be nontrivial, and is then classically easy.

This takes 2–3 days and gives a solid paragraph for the related-work section.

### Cited Findings
- **DQI** — [Jordan et al., Nature 646, 831 (2025), arXiv:2408.08292](https://arxiv.org/abs/2408.08292) (latest v5, Oct 2025):
  - **max-LINSAT:** maximize the number of satisfied constraints f_i(b_i·x) with B ∈ F_p^(m×n), f_i: F_p → {±1}, and |f_i⁻¹(+1)| = r.
  - **Semicircle law (Eq. 6):** ⟨s⟩/m = (√((ℓ/m)(1 − r/p)) + √((r/p)(1 − ℓ/m)))² for r/p ≤ 1 − ℓ/m.
  - **ℓ** is the number of errors correctable in the code C^⊥ with parity-check matrix Bᵀ. Recovery is unique if ℓ is below half the minimum distance.
  - General binary objectives become weighted max-k-XORSAT.
- **MaxCut:** instances on which DQI gets a nontrivial asymptotic guarantee are exactly solvable classically in polynomial time; a (½ + ε) cut fraction requires girth linear in m — [Parekh, arXiv:2509.19966](https://arxiv.org/abs/2509.19966) (TQC 2026 per [LIPIcs](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.TQC.2026.6)).
- **Cycle codes and Max-k-Cut** — [Apte, Chakrabarti, Gu, Jordan, arXiv:2609.40036](https://arxiv.org/abs/2609.40036):
  - DQI guarantees under imperfect decoding;
  - minimum-weight decoding of cycle codes over larger fields is NP-hard;
  - quantum advantage is ruled out in the regimes analyzed, although some regular Max-k-Cut instances get nontrivial guarantees.
- **Inapproximability:** unless P = NP, no polynomial-time algorithm beats the random ratio r/q by a constant for max-LINSAT, matching a limit of the semicircle law — [Kramer, Schubert, Eisert, arXiv:2603.04540](https://arxiv.org/abs/2603.04540).

### Inferences
**Structure check (derived).**
- Any function on F₃² is a sum of functions of the 4 lines' linear forms: x_k, x_l, x_k + x_l, x_k − x_l. So the D2D cost is a weighted max-LINSAT over F₃, with ≤ 4 rows per pair plus p unary rows.
- The rows e_k, e_l and e_k + e_l are linearly dependent, so d ≤ 3 and ℓ ≤ 1.
- The objective is also weighted and multi-valued, outside the semicircle law's ±1 setting.

**Experiment (2–3 days).**
1. Build B for an instance and compute d by brute force.
2. Plug ℓ into the semicircle law for the unweighted max-3-cut skeleton.
3. Compare with random assignment and with QAOA r = 3.

**Interesting either way.** The expected outcome is a quantified "no". If a reformulation (for example dropping unary rows by absorbing γ) gives d > 3, that would be surprising and worth reporting.

### Gaps
- The semicircle formula above is my transcription of Eq. (6) from a fetched HTML summary; check it against the paper before quoting.

---

## 13. Machine learning: generative samplers, GNN parameter prediction, GFlowNets

### Takeaway
Low marginal insight here, for three reasons:
- the project's fixed linear ramp already transfers across sizes without training, so GNN parameter prediction solves a non-problem;
- 3^p ≤ 10⁶ is tiny for ML samplers;
- the main lesson the ML community has already learned is the same one the project found: learned solvers must beat greedy/local search, and often do not.

It is useful as framing, plus one optional sampler comparison.

### Cited Findings
- **GNN warm-start for QAOA** (MaxCut), which transfers to larger graphs — [Jain, Coyle, Kashefi, Kumar, Quantum 6, 861 (2022), arXiv:2111.03016](https://arxiv.org/abs/2111.03016).
- **Physics-inspired GNN solvers** for MaxCut and MIS — [Schuetz, Brubaker, Katzgraber, Nat. Mach. Intell. 4, 367 (2022), arXiv:2107.01188](https://arxiv.org/abs/2107.01188).
  - Rebuttal: a simple greedy algorithm finds much better MIS solutions and runs ~10⁴× faster on million-variable problems — [Angelini & Ricci-Tersenghi, arXiv:2206.13211](https://arxiv.org/abs/2206.13211).
- **GFlowNets** for graph combinatorial optimization — [Zhang et al., arXiv:2305.17010](https://arxiv.org/abs/2305.17010).
- **Generator-enhanced optimization:** generative models, mainly tensor-network Born machines, propose candidates as a black-box alternative to QAOA — [Alcazar et al., Nat. Commun. (2024)](https://www.nature.com/articles/s41467-024-46959-5).
  - Autoregressive masking guarantees every sample is a valid tour — [arXiv:2602.20175](https://www.arxiv.org/pdf/2602.20175) (search level).
- **Born machines** as benchmarks for shallow circuits — ["A generative modeling approach for benchmarking and training shallow quantum circuits", arXiv:1801.07686](https://arxiv.org/abs/1801.07686) (search level; author list not checked against the API).

### Inferences
**Shared structure.** Autoregressive masking is the classical analog of a constraint-preserving mixer: feasibility by construction.

**Optional experiment.** Train an exact autoregressive (3-way softmax per register) model to a Gibbs target at the T_eff from Bridge 1. Compare samples-to-optimum with QAOA as a sampler.

**Interesting either way.** It is mainly a sanity baseline. The Angelini–Ricci-Tersenghi episode is the citable precedent for the project's "QAOA vs 1-opt" framing.

### Gaps
- I did not find a GFlowNet or autoregressive study on one-hot channel allocation; none is likely to exist at these sizes.
