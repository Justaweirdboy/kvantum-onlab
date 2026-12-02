# Noise, error mitigation and benchmarking methodology for excitation-number-conserving QAOA (IBM Heron r2 / IonQ Forte)

Confidence tags used below:
- **(fetched)**: I read the primary page (abstract page or docs page) in this session.
- **(snippet)**: known only from a search-result summary. Treat it as likely but unverified.
- **[UNVERIFIED-ID]**: a reference I know from prior knowledge but did not check in this session. It is listed in Gaps, never in Cited Findings.

Project numbers used in the arithmetic below:
- Feasible subspace |S| = 3^4 = 81 of 2^12 = 4096 bitstrings, so the random-sampling floor is 81/4096 = 1.98%.
- "Survival exponent" means −ln[(F − 0.0198)/0.9802], where F is the measured feasible fraction.

---

## 1. Symmetry-based mitigation beyond plain post-selection: which methods help sampling (P(opt)) rather than expectation values?

### Takeaway
Only methods that act on individual shots or on the bitstring distribution can raise a sampled P(opt):
- shot level: post-selection, mid-circuit checks, flag/parity checks, error-detecting codes, IonQ sharpening;
- distribution level: M3 readout mitigation restricted to the feasible subspace.

Symmetry expansion, virtual distillation, TREX, ZNE, PEA and PEC return expectation values only. P(opt) can be written as the expectation value of a diagonal projector and estimated that way, but no corrected samples come out.

For this circuit, mid-circuit symmetry checks add little over final post-selection. Every gate layer conserves Hamming weight per register, so a weight-changing error stays visible until the final measurement. Meanwhile the checks add mid-circuit idle time, which the project found to be the most damaging noise source.

The most useful cheap addition is M3 readout mitigation, applied in this order: first to the full observed distribution, then the corrected quasi-distribution is projected onto the feasible set.

In-subspace error detection (flag/parity checks, error-detecting codes) is the only class that improves P(opt | feasible), but it is not cheap. It is out of budget on IBM at about 400 CZ, and realistic at best in Aer or as a small demonstration on all-to-all hardware.

### Cited Findings
- Streif, Leib, Wudarski, Rieffel, Wang, "Quantum algorithms with local particle-number conservation: Noise effects and error correction", PRA 103, 042412 (2021), arXiv:2011.06873 **(fetched, abstract only)**:
  - gives "an exact formula for local depolarizing noise" for the probability of staying in the symmetry-preserved subspace;
  - benchmarks the symmetry robustness of XY-QAOA under depolarizing noise and studies how the choice of problem encoding affects robustness;
  - proposes "a simple adaption of the bit flip code to correct for symmetry-breaking errors with reduced resources".
  — [arXiv abs](https://arxiv.org/abs/2011.06873); [FAU CRIS record](https://cris.fau.de/publications/256887809)
- Botelho, Glos, Kundu, Miszczak, Salehi, Zimborás, "Error mitigation for variational quantum algorithms through mid-circuit measurements", PRA 105, 022441 (2022), arXiv:2108.10927 **(snippet)**:
  - injects gates and mid-circuit measurements to discard states that break the valid-state pattern, covering one-hot, binary, Gray and domain-wall encodings;
  - for one-hot encodings it compresses to a smaller subspace and projects without ancillas;
  - demonstrated on QAOA+ for TSP;
  - pitched as suitable for hardware with measure and reset but without classical feed-forward.
  — [arXiv](https://arxiv.org/abs/2108.10927)
- Kakkar, Larson, Galda, Shaydulin, "Characterizing Error Mitigation by Symmetry Verification in QAOA", arXiv:2204.05852 (venue believed to be IEEE QCE 2022 [venue from memory, unverified]) **(snippet)**: parity checks for Hamiltonian (Z2 bit-flip) symmetries plus post-selection gave QAOA objective improvements of up to 19.2% on IonQ trapped-ion hardware (MaxCut). — [arXiv](https://arxiv.org/abs/2204.05852)
- Shaydulin & Galda, arXiv:2106.04410 **(snippet)**: extends symmetry-based mitigation to the variable-index permutation symmetries of the objective, verified on up to 5 qubits of a 7-qubit superconducting device. — [arXiv](https://arxiv.org/abs/2106.04410)
- A 2026 review, "Practical Error Suppression and Mitigation for Reliable Quantum Computing", arXiv:2608.20453 **(snippet)**: repeated or mid-circuit post-selection is "most practical for fixed-Hamming-weight and similar encodings", provided mid-circuit measurement and reset have low overhead. — [arXiv](https://arxiv.org/pdf/2608.20453)
- A Quantinuum chemistry paper (arXiv:2210.14834) used mid-circuit electron-number symmetry verification and reports that it "carries a two-qubit gate penalty" **(snippet)**. — [arXiv](https://arxiv.org/pdf/2210.14834)
- Niroula et al., "Constrained quantum optimization for extractive summarization on a trapped-ion quantum computer", Sci. Rep. (2022; volume 12 from memory), arXiv:2206.06290 **(snippet)**:
  - XY-QAOA on Quantinuum H1-1 reached an in-constraint probability of up to 91.4% and an approximation ratio of up to 92.1%;
  - unconstrained (penalty) QAOA gave a "very low in-constraint probability";
  - hardware noise during Dicke-state preparation already injects out-of-constraint states;
  - XY mixers add O(N) entangling gates per layer.
  — [arXiv](https://arxiv.org/abs/2206.06290); [PMC full text](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9563071/)
- Quantum error mitigation review, Cai et al., Rev. Mod. Phys. 95, 045005 (DOI 10.1103/RevModPhys.95.045005), arXiv:2210.00921 **(fetched, abstract only; technical content not extracted)**. It covers symmetry verification, symmetry expansion and purification/virtual distillation, and argues for choosing a method according to the dominant noise type. — [arXiv](https://arxiv.org/abs/2210.00921)
- IBM Qiskit Runtime docs **(fetched)**:
  - TREX, ZNE, PEA and PEC are listed for the Estimator only;
  - the Sampler supports dynamical decoupling and Pauli twirling;
  - for sampling results the docs point to M3 as a separate package (qiskit-addon-mthree) rather than a built-in Sampler option;
  - TREX is described in terms of Pauli-observable expectation values.
  — [IBM docs: error mitigation and suppression techniques](https://quantum.cloud.ibm.com/docs/en/guides/error-mitigation-and-suppression-techniques)
- IonQ "debiasing" (symmetrization), Maksymov, Nguyen, Nam, Markov, arXiv:2301.07233 **(snippet)**:
  - the compiler generates equivalent circuit variants (different qubit assignments and gate decompositions) and aggregates over them;
  - "sharpening" is an opt-in post-processing step that compares variants and favors the most likely outcome;
  - IonQ docs say debiasing is on by default at ≥500 shots, while AWS Braket lists a 2500-shot minimum on on-demand (500 for reservations). The two sources conflict.
  — [IonQ docs](https://docs.ionq.com/guides/error-mitigation-debiasing); [AWS Braket docs](https://docs.aws.amazon.com/braket/latest/developerguide/error-mitigation-aria.html); [IonQ blog](https://ionq.com/blog/how-we-achieved-a-significant-breakthrough-in-the-performance-of-quantum)

### Inferences

**Classification for P(opt)-type sampling.** Each item lists what the technique acts on, then gain, cost and a concrete experiment. QPU buckets are Z (zero QPU), F (fits in about 250 s), D (does not fit).

1. **Final post-selection on the one-hot subspace** (shots; already in use).
   - Baseline. It cannot correct errors that stay in the subspace (phase errors, wrong-but-valid states), so it raises P(opt) only through P(opt) = P(feas)·P(opt|feas).

2. **M3 readout mitigation** (distribution / quasi-probabilities).
   - Order matters:
     1. Apply M3 to the full observed bitstring distribution, infeasible strings included.
     2. Then project the corrected quasi-distribution onto the 81 feasible strings.
     If M3 is applied only to the already post-selected counts, it cannot recover feasible shots that readout pushed out. It then corrects P(opt|feas) but not P(feas).
   - Mechanism: a readout flip moves a feasible shot to infeasible (counted as "gate leakage") or an infeasible shot to feasible (contamination).
   - Illustrative size, not measured: with ~1.5% per-qubit readout error, P(at least one of 12 bits flipped) = 1 − 0.985^12 ≈ 17%. Readout alone could therefore account for several points of "infeasibility".
   - Gain: corrects both P(feas) and P(opt|feas) when applied in the order above. Medium-high value for the paper's credibility, because it separates readout error from gate and idle error.
   - Cost: F. The number of M3 calibration circuits and shots is not sourced in this session; check the qiskit-addon-mthree docs. About 1 day of effort.
   - Experiment: calibrate M3 on the 12 physical qubits in the same job as the QAOA circuits, then report raw, post-selected, and full-M3-then-post-selected values side by side.

3. **Mid-circuit symmetry checks** (shots).
   - Every gate layer of this circuit conserves weight per register (W-state start, XY mixer and diagonal phase separator). Once an error changes a register's weight, it stays wrong until another error happens. Mid-circuit checks therefore mainly catch second-order "leave and re-enter" events.
   - Each check adds mid-circuit measurement plus idle, and the project's own data show mid-circuit idle is the costliest error source. The expected net effect on IBM is negative or zero.
   - Cost: F for a test, high effort (dynamic circuits on heavy-hex need ancilla routing).
   - Recommendation: skip, or run only an Aer feasibility estimate (Z).

4. **Flag / parity-check gadgets and error-detecting codes** (shots).
   - These are the only family that detects in-subspace errors and so raises P(opt|feas). Examples: Pauli check sandwiching, coherent Pauli checks, Iceberg [[k+2,k,2]].
   - With about 400 CZ on heavy-hex, the overhead is prohibitive (D on IBM).
   - On all-to-all trapped ions a reduced version (k = 12 → 14 qubits) is conceptually possible. Still D for an MSc budget unless done in Aer only.

5. **Symmetry expansion and virtual distillation** (expectation values only).
   - Symmetry expansion: weighted combinations of symmetry-projected estimators.
   - Virtual distillation: needs two copies (24 qubits) plus inter-copy entangling gates (D).
   - Neither yields samples, so neither is relevant to P(opt) sampling. They could be cited as related work only.

6. **TREX, ZNE, PEA, PEC** (Estimator, expectation values only).
   - Usable only if the paper reframes P(feas) or P(opt) as an observable estimate (a projector expanded in Z-strings).
   - The project's "2× stretched" run is effectively a noise-amplified ZNE point. However, stretching by idle insertion amplifies dephasing far more than gate noise, so the uniform-noise-scaling assumption behind ZNE fails.
   - Do not present it as ZNE.

7. **IonQ debiasing + sharpening** (shots / distribution).
   - Debiasing spreads one bad qubit's errors over all qubit assignments. This helps the aggregate number but destroys the per-qubit diagnostic.
   - Sharpening (plurality across variants) can raise P(opt) when x* is already the mode, and can hurt otherwise.
   - Check what the Open Quantum broker passed for debiasing.

**Most valuable cheap contribution.** Report P(feas), P(opt|feas) and their product separately, each with readout correction. Only the product is the time-to-solution-relevant quantity (see Q5).

### Gaps
- The Streif et al. survival formula and code overhead were later extracted from the ar5iv HTML; see Q4. Their bit-flip-code variant costs 9 qubits per 3-qubit one-hot register, i.e. 36 qubits for this problem, so it is D.
- No paper was found showing virtual distillation or symmetry expansion producing corrected samples (1 search).
- Candidate references not verified in this session (check before citing):
  - Bonet-Monroig et al. 2018, PRA 98, 062339 (symmetry verification);
  - McArdle, Yuan, Benjamin 2019, PRL 122, 180501;
  - Cai 2021, Quantum 5, 548, arXiv:2101.03151 (symmetry expansion);
  - Huggins et al. 2021, PRX 11, 041036, arXiv:2011.07064 and Koczor 2021, PRX 11, 031057, arXiv:2011.05942 (virtual distillation);
  - Nation et al. 2021, PRX Quantum 2, 040326, arXiv:2108.12518 (M3);
  - van den Berg et al. 2022, PRA 105, 032620, arXiv:2012.09738 (TREX);
  - Gonzales et al. 2023, arXiv:2206.00215 (Pauli check sandwiching);
  - van den Berg et al. 2023, arXiv:2212.03937 (coherent Pauli checks);
  - Self et al. 2024, Nat. Phys. (Iceberg code, arXiv:2211.06703);
  - He et al. 2024, arXiv:2409.12104 (QAOA with Iceberg QED on Quantinuum);
  - Barron et al. 2024, arXiv:2312.00733 (bounds on noise-free expectation values from noisy samples / CVaR);
  - Weidinger et al. 2023, PRA 108, 032408, arXiv:2301.05042 (error mitigation for QAOA).
  All are [UNVERIFIED-ID].
- Whether Open Quantum exposes IonQ's debiasing/sharpening flags and explicit qubit mapping: not found.

---

## 2. Pauli twirling / randomized compiling and conserved quantities: does twirling push number-conserving circuits out of the subspace? Is there symmetry-adapted twirling?

### Takeaway
Pauli twirling deletes the non-unital part of amplitude damping. T1 relaxation, which in an untwirled circuit acts only on excited qubits (1→0), becomes symmetric X/Y flips on every qubit (0↔1). This raises subspace leakage (×≈1.5 per register for the T1 part) and creates weight-2 strings, which qualitatively matches the observed direction.

**Caveat:** quantitatively, this mechanism alone would require about 81% of the untwirled leakage to be T1-type. That is in tension with the idle-stretch evidence that symmetric flips dominate. So it probably does not explain the full 11-point drop. Measurement twirling, loss of coherent-error cancellation, and drift between jobs are competing contributors (see Inferences).

I found no paper that studies this specifically for U(1)/excitation-number-conserving circuits (3 targeted searches). A paper titled "Zero- versus infinite-temperature damping in variational quantum circuits ... frame gauge" (arXiv:2610.01466) looks directly on point but was not read.

The only Pauli subgroup that commutes with the excitation number is the Z-string group. Twirling only by Z (or by random RZ phases) is therefore a natural "symmetry-adapted twirl":
- it leaves amplitude damping untouched, because damping is phase-covariant;
- it still converts X/Y-type coherent errors into stochastic ones;
- it is free on IBM, because Z is a virtual frame change.

This is my own derivation, not a literature finding. No paper proposing it was found in 3 searches, but none of those searches used the terms "Z-twirl", "phase-covariant twirl", "dephasing twirl" or "partial twirling". Prior work may well exist under those names, so do not claim novelty without a further search.

### Cited Findings
- Twirling amplitude damping removes its non-unital part and keeps its contraction. Twirling combined T1 + T2 noise gives a Pauli channel with p_X = p_Y = (1 − e^(−t/T1))/4 and a T1/T2-dependent p_Z; for t ≪ T1 the Z/X asymmetry is α ≈ 2T1/T2 − 1 **(snippet)**. The search summary did not say which paper holds these formulas. Attributing them to Ghosh, Fowler, Geller (arXiv:1210.5799) is my unchecked guess among the returned results. — [arXiv:1210.5799](https://arxiv.org/abs/1210.5799); other returned results: [arXiv:1701.03708](https://arxiv.org/abs/1701.03708), [arXiv:1309.4717](https://arxiv.org/abs/1309.4717)
- Randomized compiling on a superconducting processor (Hashim et al., arXiv:2010.00215; journal believed to be PRX 11, 041039 (2021) [venue from memory, unverified]): RC tailors coherent errors into a stochastic channel by averaging logically equivalent circuits **(snippet)**. — [arXiv](https://arxiv.org/abs/2010.00215)
- Group twirling for multi-qubit controlled-phase gates (arXiv:2309.15651) **(snippet)**:
  - chooses a twirling group whose action preserves the gate's symmetry;
  - notes that under randomized compiling the required group can be simpler than the one needed for randomized benchmarking.
  — [arXiv](https://arxiv.org/abs/2309.15651)
- The 2026 review arXiv:2608.20453 **(snippet)**:
  - "symmetric Clifford twirling restricts the randomization to Clifford operations compatible with selected symmetries";
  - twirling is better viewed as a family of symmetry-based noise-tailoring methods;
  - full Clifford twirling is often unnecessary and adds implementation overhead.
  — [arXiv](https://arxiv.org/pdf/2608.20453)
- Possibly relevant 2024–2026 items seen only as titles, content unverified:
  - "Non-Markovianity induced by Pauli twirling", npj QI (2026) — [Nature](https://www.nature.com/articles/s41534-026-01345-5)
  - "Noise Correlations as a Resource in Pauli-Twirled Circuits", arXiv:2603.12054 — [arXiv](https://arxiv.org/abs/2603.12054)
  - "Over-rotation coherent error in quantum gates subjected to pseudo twirling", arXiv:2407.06055 — [arXiv](https://arxiv.org/abs/2407.06055)
  - "Zero- Versus Infinite-Temperature Damping in Variational Quantum Circuits: Feature Scale, Sampling Cost, and Frame Gauge", arXiv:2610.01466 — [arXiv](https://arxiv.org/abs/2610.01466). **High priority to read.** The title suggests it addresses exactly the twirling-turns-T1-into-infinite-temperature-noise mechanism.
- A Fermi-Hubbard utility-scale study on IBM (arXiv:2509.14196) twirls CZ gates in a number-conserving simulation, but the snippet does not say whether it assessed particle-number leakage **(snippet)**. — [arXiv](https://arxiv.org/pdf/2509.14196)
- IBM Runtime: Pauli twirling is available for both Sampler and Estimator. The docs page I fetched did not list Z-only or symmetry-restricted twirling groups **(fetched)**. — [IBM docs](https://quantum.cloud.ibm.com/docs/en/guides/error-mitigation-and-suppression-techniques)

### Inferences

**Leakage rate under amplitude damping, per one-hot register (3 qubits, mean excitation 1/3 per qubit).**
- Untwirled: leak probability per step ≈ γ (only the excited qubit decays), and the result is a weight-0 register.
- Twirled: each qubit flips with p_X + p_Y = γ/2 regardless of its state, so the register leaks with ≈ 3γ/2 = 1.5γ, producing both weight-0 and weight-2 registers.
- So twirling multiplies T1-driven leakage by about 1.5 and adds the weight-2 signature.

**Consistency check against the data.**
- Survival exponents: 1.001 untwirled (F = 38%) vs 1.406 twirled (F = 26%), a ratio of 1.40.
- If only the T1 part were twirl-sensitive (×1.5), about 81% of untwirled leakage would have to be amplitude-damping-type (1 + 0.5f = 1.40 ⇒ f ≈ 0.81).
- That is in tension with the idle-stretch result, where symmetric flips dominate idle-induced loss.
- So T1 un-biasing probably does not explain the whole 11-point drop.

**Competing explanations to test.**
- (a) **Measurement twirling, if enabled.** It symmetrizes asymmetric readout error. Illustrative values e1 = 2% (1→0) and e0 = 0.5% (0→1) give a per-register break probability of e1 + 2e0 = 3.0% untwirled vs 3(e0 + e1)/2 = 3.75% twirled, about 1 point of F over 4 registers. Small, but it should be ruled out.
- (b) **Loss of coherent-error cancellation.** Coherent errors can partly echo out across r = 3 layers and the mirror-like XY structure; twirling makes them add incoherently.
- (c) **Calibration drift between the twirled and untwirled jobs.** See Q5.
- (d) **Fewer shots per randomization.** This increases variance but should not bias the mean.

**Error types that twirling cannot convert into leakage.** The CZ gates' coherent errors are mostly diagonal (ZZ and single-qubit Z phases). Twirling keeps them diagonal, and diagonal errors at points where the qubit frame equals the computational frame conserve number. Twirling therefore should not convert CZ coherent phase errors into leakage. The non-conserving content comes from errors located where qubits sit in rotated frames, inside the compiled XY mixer (see Q3).

**Symmetry-adapted twirl (proposal).**
- Pauli strings that commute with N = Σ(1 − Z_i)/2 are exactly the Z-strings.
- Twirl group: {I, Z}^⊗n, or continuous per-qubit random RZ(φ_i). Both commute with CZ, so compensation is trivial and the cost is zero pulses (virtual RZ).
- The resulting noise channel is phase-covariant. It keeps the amplitude-damping asymmetry that favors weight-0 errors, does not create the 0→1 flips that full twirling adds, and still turns X/Y coherent errors (such as SX over-rotations) into stochastic ones.
- It does not tame coherent ZZ.
- Implementation: client-side, for example generate K = 16–32 randomized copies with random RZ(0 or π) before and after each CZ layer, merge them into existing RZ gates, and run them as separate circuits with shots split.

**Experiment T (F).** One job, conditions interleaved:
1. No twirl.
2. Runtime Pauli gate twirl with measurement twirl off.
3. Runtime gate twirl with measurement twirl on.
4. Z-only twirl, client-side.

Equal total shots per arm. Measure F, the register-weight histogram (0/1/2/3 per register) and P(opt|feas).

Pre-registered predictions:
- the Z-twirl arm ≈ the no-twirl arm in F;
- full twirl has a higher weight-2 fraction;
- measurement twirl alone costs ≲ 2 points.

**Aer version (Z).** A 12-qubit density-matrix simulation with separate channels (T1 only, T2 only, coherent ZZ, coherent SX over-rotation), each with none, full and Z-only twirl, predicts the signatures before spending QPU time.

### Gaps
- No paper found (3 searches) on U(1)/excitation-number-restricted twirling or randomized compiling, or on twirling-induced leakage from conserved subspaces. Record this as "not found in 3 searches", not as "does not exist". The search terms did not include "Z-twirl", "phase-covariant", "dephasing twirl" or "partial twirling". The 2026 titles above may cover it.
- Symmetric Clifford twirling original paper: probably Tsubouchi, Mitarai, Yoshioka et al. 2024, arXiv:2405.07720 [UNVERIFIED-ID].
- Qiskit Runtime twirling option names (`enable_gates`, `enable_measure`, `num_randomizations`, `shots_per_randomization`, `strategy`) were not confirmed on the fetched page. Check the SamplerV2 options reference.

---

## 3. Dynamical decoupling and ZZ-crosstalk suppression on IBM heavy-hex; idle placement; "mid-circuit idle in a rotated basis"

### Takeaway
On IBM devices, robust higher-order DD sequences (UR, QDD) beat simple ones. XY4 and CPMG can come close only when the pulse interval is tuned, and the best interval is well above the minimum (Ezzell et al. 2023).

ZZ crosstalk accumulates only while coupled qubits are idle at the same time (syncopated-DD paper). Staggered, syncopated and context-aware (graph-coloured) DD schemes target exactly this crosstalk and report gains over standard DD (Seif et al. 2024; Niu et al. 2024; syncopated DD 2024; Q-CTRL GraphDD 2024).

My own derivation, not taken from these papers: identical, simultaneous X pulses on both neighbours do not refocus their mutual ZZ, because (X⊗X)(Z⊗Z)(X⊗X) = Z⊗Z. One snippet instead states that crosstalk "can also be refocused using X-gates applied to both qubits", which may refer to pulses at different times. This apparent conflict must be checked in the syncopated-DD paper before it is used.

No paper was found on "idle in a rotated basis" by that name. The project's observation has a simple explanation: Z-type noise (T2, ZZ) conserves number only where qubits are in the computational frame. Inside the CZ-compiled XY mixer, qubits sit in rotated frames, where the same Z noise becomes X/Y flips. That yields symmetric bit flips, which is what was seen.

### Cited Findings
- Ezzell, Pokharel, Tewala, Quiroz, Lidar, "Dynamical decoupling for superconducting qubits: a performance survey", PR Applied 20, 064027 (2023), arXiv:2207.03670 **(fetched, abstract)**:
  - 60 DD sequences from 10 families tested on three IBMQ devices (state preservation);
  - high-order universally robust (UR) and quadratic DD (QDD) generally outperform the rest;
  - simple CPMG and XY4 "can nearly match" them when the pulse interval is optimized, and the optimal interval is "substantially larger than the minimum".
  — [arXiv](https://arxiv.org/abs/2207.03670)
- Tripathi et al., "Suppression of crosstalk in superconducting qubits using dynamical decoupling", PR Applied 18, 024068 (2022), arXiv:2108.04530 **(snippet)**:
  - DD suppresses ZZ crosstalk together with system-bath decoherence;
  - applying XY4 to spectators removes ZZ-induced effects, "leaving only a common fidelity decay";
  - XY4 loses universality if the drive is not much stronger than the bath coupling (quote unverified).
  — [arXiv](https://arxiv.org/abs/2108.04530); [APS accepted](https://link.aps.org/accepted/10.1103/PhysRevApplied.18.024068)
- Niu, Todri-Sanial, Bronn, "Multi-qubit Dynamical Decoupling for Enhanced Crosstalk Suppression", arXiv:2403.05391 **(snippet)**:
  - a staggered DD protocol that targets decoherence plus static (always-on ZZ) and driven crosstalk;
  - higher circuit fidelity than standard DD with X2 pulses on IBM hardware;
  - extendable to XY4.
  — [arXiv](https://arxiv.org/abs/2403.05391)
- "Syncopated Dynamical Decoupling for Suppressing Crosstalk in Quantum Circuits", arXiv:2403.07836 **(snippet)**:
  - the major idle errors are single-qubit dephasing (T2) and parasitic pairwise crosstalk;
  - ZZ phase accumulates at rate J "only when qubits j and k are mutually idle over the same temporal interval";
  - a single gate on one qubit at a time inverts the crosstalk, which is the basis of staggering;
  - for qubits in superposition, ZZ shows up as Ramsey beating, with fidelity loss "far exceeding the simple dephasing rate".
  - The same search summary also says crosstalk "can also be refocused using X-gates applied to both qubits". This conflicts on its face with the X⊗X-commutes-with-Z⊗Z argument unless the pulses are offset in time. Unresolved.
  — [arXiv](https://arxiv.org/abs/2403.07836)
- Seif, …, Javadi-Abhari et al. (IBM), "Suppressing Correlated Noise in Quantum Computers via Context-Aware Compiling", arXiv:2403.06852 (venue believed to be ISCA 2024 [venue from memory, unverified]) **(snippet)**:
  - Context-Aware DD (CA-DD) colours each layer's qubit-interaction graph using the layer's gates and known crosstalk;
  - CA-EC folds coherent errors into existing gates at zero overhead;
  - reports an 18.5% increase in layer fidelity for a candidate 10-qubit layer vs context-unaware suppression.
  — [arXiv](https://arxiv.org/abs/2403.06852)
- Coote et al. (Q-CTRL), "Resource-efficient context-aware dynamical decoupling embedding for arbitrary large-scale quantum algorithms" (GraphDD), arXiv:2409.05962 **(snippet)**: circuit-specific DD embedding with reported gains on 127-qubit IBM devices vs standard Qiskit DD embedding. — [arXiv](https://arxiv.org/abs/2409.05962)
- APS March Meeting 2024 talk, "Scheduling Protocols for Context Aware Dynamical Decoupling", on neighbour-aware DD scheduling validated on IBM **(snippet)**. — [APS](https://meetings-archive.aps.org/mar/2024/f51/9)
- IBM docs: DD mainly helps circuits with idle qubits and may not help densely packed circuits **(fetched)**. — [IBM docs](https://quantum.cloud.ibm.com/docs/en/guides/error-mitigation-and-suppression-techniques)
- Gate duration matters strongly: on an Eagle r3 chain, EPLG rose 95% when some gate durations were extended by 65% (Lozano Palacio, Nayfeh, Ware, McKay 2025, arXiv:2510.16915) **(snippet)**. — [arXiv](https://arxiv.org/abs/2510.16915)

### Inferences

**Mechanism for "mid-circuit idle ≫ end idle" with symmetric flips.**
- In the logical frame, T2 dephasing and ZZ are diagonal and commute with the excitation number, so they cannot cause leakage at layer boundaries or at the end of the circuit.
- At the end, only T1 acts. It is asymmetric and slow on the timescale of a short idle.
- Inside the CZ decomposition of each XY term, qubits are conjugated by basis-changing single-qubit gates (H/√X-type).
  - A Z error there maps to an X/Y error in the logical frame, i.e. a symmetric ±1 weight change.
  - ZZ crosstalk there maps to XX/YY/XY-type correlated flips, changing weight by 0 or ±2. That explains the weight-2 excess.

**Falsifiable 3-arm prediction (experiment I, F).** Insert the same idle Δt in three places:
- (a) at an XY-layer boundary, in the computational frame;
- (b) inside the XY decomposition, between the basis change and the CZ;
- (c) at the end.

Predictions:
- ΔF(b) ≫ ΔF(a) ≈ ΔF(c) ≈ 0;
- arm (a) instead lowers P(opt|feas), because phase errors stay in the subspace;
- the leaked strings in (b) have a symmetric 0/2 weight histogram.

Run the Aer analogue first with T1 = ∞ and finite T2 (Z). If (a) does reduce F on hardware, that points to non-Markovian or TLS noise or to DD side effects instead.

**Why XpXm hurt and XY4 was neutral: candidate explanations.**
- [UNVERIFIED] If Qiskit Runtime's DD padding places the same sequence on every idle qubit, aligned in time, then (by the X⊗X derivation above, itself unconfirmed) DD would not refocus ZZ between two mutually idle neighbours.
  - Neither premise has a source in this session.
  - Before writing a custom pass, check whether qiskit-ibm-runtime's DD options or Qiskit's `PadDynamicalDecoupling` already offer a staggered or coupling-map-aware mode, and whether the pulses are in fact time-aligned (for example by inspecting the scheduled circuit's timeline).
- XpXm is less robust to pulse-amplitude and detuning errors than XY4 (consistent with Ezzell's robustness ranking).
- Extra pulses during neighbours' CZ gates can add driven crosstalk (Niu et al.).
- Competing explanation: with only one XpXm vs XY4 comparison, calibration drift between runs could explain a few points (Q5).

**Experiment D (F).** Compare in one interleaved job:
1. No DD.
2. XY4, synchronous (the Runtime option).
3. XY4 staggered by 2-colouring of the coupling subgraph of the 12 used qubits. Heavy-hex is bipartite, so offset the pulses by half the interval on one colour class.
4. Optionally UR-type robust DD via a custom PadDynamicalDecoupling sequence.

**Compiling to shorten idles (F, also Z for transpile statistics).** IBM fractional gates on Heron make RZZ(θ) native (Cited in Q6).
- Each ZZ term of the phase separator drops from 2 CZ to 1 RZZ.
- The XY term exp(−iβ(XX+YY)/2) = RXX(β)·RYY(β) still needs 2 two-qubit gates (2 RZZ plus basis changes), so the mixer gains nothing in gate count.
- The duration and error of RZZ(θ) relative to CZ on ibm_kingston were not sourced in this session. Whether total circuit duration falls must be checked by transpiling both versions and comparing scheduled durations (Z) before spending QPU time.
- Size of the gain: unknown. It is plausible only if the phase-separator share of the 2q gates is large and RZZ is no slower or noisier than CZ.
- Caveat: Pauli twirling of RZZ(θ) by Paulis that anticommute with ZZ flips the angle sign, which is not native in the 0 < θ ≤ π/2 range. That is consistent with IBM's note that fractional gates are incompatible with some mitigation features (Q6).

**Arithmetic on the stretch result.** Survival exponent goes from 0.985 (F = 38.6%) to 1.850 (F = 17.4%). The added idle alone costs about as much as the whole original circuit. That suggests duration-driven decoherence is a major part of the error budget, consistent with the +95% EPLG for +65% gate duration reported by Lozano Palacio et al. It argues for testing duration-reducing measures (staggered DD, and fractional gates if transpiled durations confirm a saving) before gate-count-based models or mitigations.

### Gaps
- No paper found (1 targeted search plus 3 DD searches) that names or quantifies "idle in a rotated basis" or frame-dependent idle errors inside compiled number-conserving gates. Record as "not found", not as novelty.
- Heron r2 (ibm_kingston) residual ZZ and TLS characteristics: not found in this session. My prior knowledge that Heron's tunable couplers strongly suppress static ZZ compared with Eagle is [UNVERIFIED]. If true, residual idle loss may be dominated by T2/TLS dephasing rather than ZZ. The staggered-vs-synchronous DD arm discriminates between the two.
- Exact Qiskit Runtime DD options (`sequence_type` ∈ {XX, XpXm, XY4}, `extra_slack_distribution`, `scheduling_method`, `skip_reset_qubits`) were not confirmed on the fetched page [UNVERIFIED].

---

## 4. Leakage and noise models that predict subspace-survival probability

### Takeaway
Available tools:
- an exact closed-form subspace-survival formula for local particle-number registers under layer-wise local depolarizing noise (Streif et al. 2021). It covers exactly this geometry: κ = 3 qubits per register, N = 1, n = 4 registers. It includes two-flip re-entry, and it reproduces the 81/4096 random floor at full depolarization;
- IBM's layer fidelity / EPLG, a scalable per-layer error benchmark (McKay et al. 2023);
- learned Pauli-Lindblad models, which feed the Estimator's PEA and PEC.

The project's count-based exponential model probably failed for four reasons:
1. It treated every CZ error as equally symmetry-breaking, when the fraction depends on the qubit's frame at the error location.
2. It ignored duration and idle. Gate duration alone can almost double EPLG.
3. It had no SPAM prefactor.
4. It had no random-sampling floor (81/4096 = 1.98%).

A frame-aware, error-location-resolved linear-response model built in Aer from backend calibration data is an MSc-feasible, pre-registrable replacement.

### Cited Findings
- Streif et al., PRA 103, 042412 (2021) **(fetched, ar5iv full text via fetch-tool summary)**. Survival formula:
  - p_feas = (c_N^(d))^n
  - c_N^(d) = Σ_{j=0}^{min(N,κ−N)} C(N,j)·C(κ−N,j)·p(d)^(κ−2j)·(1−p(d))^(2j)
  - p(d) = Σ_{k=0}^{⌊d/2⌋} C(d,d−2k)·η̃^(d−2k)·(1−η̃)^(2k), with η̃ = 1 − 2η/3
  - Variables: η is the per-qubit per-layer depolarizing error probability; d is the number of layers (noise after each layer); n is the number of registers; κ is qubits per register; N is particles per register.

  Further points from the paper:
  - σx and σy break the symmetry; σz is neglected because it commutes with the particle-number projectors.
  - The result depends only on d, η, n, κ and N, not on the specific unitaries. It decays exponentially in n.
  - XY-QAOA example: Max-3-Colorable-Subgraph, one-hot κ = 3, 7 layers per QAOA block (d_XY = 3, d_P = 4).
  - Routing on a 10×10 grid "drastically worsens" survival versus all-to-all.
  - For η = 10⁻²–10⁻³ (at their sizes), survival falls below what 10⁴–10⁶ shots require.
  - Encoding: an N = 2 encoding's larger subspace is cancelled by higher-order cost terms in the useful regime.
  - Modified bit-flip code: corrects single bit flips using the constraint; 9 qubits per 3-qubit register (3 data, 3 copies, 3 ancillas); depth-4 syndrome on all-to-all hardware; applied every 3 blocks; can hurt at low noise; 0.5–1% readout error reduces but does not remove its benefit.
  - Amplitude damping and post-selection are not discussed. The noise model is symmetric depolarizing.
  — [ar5iv full text](https://ar5iv.labs.arxiv.org/html/2011.06873); [arXiv abs](https://arxiv.org/abs/2011.06873)
- McKay, Hincks, Pritchett, Carroll, Govia, Merkel, "Benchmarking quantum processor performance at scale" (layer fidelity, EPLG) **(snippet)**:
  - per-gate errors are extracted from simultaneous direct RB on disjoint layers;
  - reported EPLG is 1.7×10⁻² on 127-qubit Eagle ibm_sherbrooke and 6.2×10⁻³ on 133-qubit Heron ibm_montecarlo.
  — [IBM Research](https://research.ibm.com/publications/benchmarking-quantum-processor-performance-at-scale); [abstract mirror with numbers](https://www.bohrium.com/paper-details/benchmarking-quantum-processor-performance-at-scale/930886150686507103-108526)
- EPLG definition: Qiskit Experiments gives EPLG = 1 − LF^(1/N_2Q), while the IBM blog writes the exponent as 1/(N−1). The sources differ; check the paper. — [Qiskit Experiments LayerFidelity](https://qiskit-community.github.io/qiskit-experiments/stubs/qiskit_experiments.library.randomized_benchmarking.LayerFidelity); [IBM blog](https://www.ibm.com/quantum/blog/quantum-metric-layer-fidelity)
- EPLG is a lower bound on 2q error and depends heavily on the qubit-chain selection heuristic. — [Quantum Benchmark Zoo](https://quantumbenchmarkzoo.org/content/system-level-benchmark/randomized-benchmarking/eplg)
- Lozano Palacio et al. 2025, arXiv:2510.16915 **(snippet)**: EPLG +95% when gate durations were extended by 65%; EPLG on selected chains was 40–70% lower than on random chains. — [arXiv](https://arxiv.org/abs/2510.16915)
- Context-aware compiling paper: correlated (ZZ) errors characterized on IBM hardware and used to raise layer fidelity by 18.5% on a 10-qubit layer **(snippet)**. — [arXiv:2403.06852](https://arxiv.org/abs/2403.06852)
- Niroula et al. 2022: noise in initial-state (Dicke) preparation injects out-of-constraint population before any mixer layer **(snippet)**. — [arXiv:2206.06290](https://arxiv.org/abs/2206.06290)
- IBM Runtime PEA/PEC require a separate noise-learning job for the client-side Estimator in qiskit-ibm-runtime v0.50.0+ (Estimator only) **(fetched)**. — [IBM docs](https://quantum.cloud.ibm.com/docs/en/guides/error-mitigation-and-suppression-techniques)

### Inferences

**Streif model applied to this project (Z; my arithmetic).**
- For κ = 3, N = 1: c = p³ + 2p(1−p)². The second term is the "excited qubit flips AND one empty qubit flips" re-entry. Then F = c⁴.
- Consistency check: at full depolarization p = 1/2, c = 3/8 and c⁴ = 81/4096 = 1.98%. The formula reproduces the random floor automatically.
- Inverting the measured F for the effective cumulative per-qubit flip probability q = 1 − p (i.e. treating the whole circuit as a homogeneous symmetric bit-flip channel):

  | Run | F | q |
  |---|---|---|
  | Base IBM | 38.6–38.7% | ≈ 8.1% |
  | Twirled IBM | 26% | ≈ 11.6% (×1.43) |
  | 2× stretched IBM | 17.4% | ≈ 15.4% (×1.9) |
  | IonQ, homogeneous fit | 24.7% | ≈ 12.1% |

- **Recommendation:** replace the failed exp(−λ·N_CZ) model with this layer-based formula, using q per qubit as the fitted parameter.
  - It already contains the floor and re-entry.
  - Then pre-register extensions: per-qubit heterogeneous q_i (product over registers of register-specific c values), a T1 asymmetry (unequal 1→0 and 0→1 rates, the untwirled case), and a frame-dependent Z→X conversion term.
  - The homogeneous IonQ fit is inappropriate if one qubit dominates; fit per-register q.

**Minimal corrected phenomenological model** (Z, refit on existing data; an alternative to the Streif form when locations matter):
- F = A · exp(−Σ_k κ_k ε_k) · (1 − 0.0198) + 0.0198
- A: SPAM survival, including readout (Q1) and W-state preparation.
- ε_k: per-location error, either a 2q gate error or an idle error rate × duration.
- κ_k ∈ [0, 1]: the frame-dependent probability that an error at location k breaks the one-hot symmetry. For a 2q depolarizing error κ = 12/15 = 0.8; for a Z error in the computational frame κ = 0; for a Z error in a rotated frame κ ≈ 1.
- Pre-register this model before new runs. The old pure exp(−λ·N_CZ) has no A, no floor and no duration term.

**Sanity anchors.**
- With N_CZ = 400 and a per-CZ layered error of 3–6×10⁻³, the expected circuit fidelity is e^(−1.2) ≈ 30% to e^(−2.5) ≈ 8%.
- F ≈ 38% > fidelity is expected, because Z-type errors in the logical frame stay in the subspace.
- κ_eff ≈ survival exponent / (Σε) = 1.0 / (400 × 4×10⁻³) ≈ 0.63, i.e. somewhat below the depolarizing 0.8 (illustrative, using ε = 4×10⁻³).
- The kingston EPLG and 2q errors should be taken from the backend's reported values at run time [not found in this session].

**Frame-resolved susceptibility model (experiment M, Z).**
1. Transpile the actual circuit to the actual qubits.
2. For each error location and Pauli P, compute in an Aer statevector simulation the probability χ_{k,P} that a single inserted P leaves the subspace. This is 400 CZ × 15 Paulis plus idle locations: a few thousand 12-qubit statevector runs, trivial on a laptop.
3. Predict survival ≈ Π_k (1 − Σ_P p_{k,P} χ_{k,P}) using backend T1, T2, gate errors and readout. Note: Aer's NoiseModel.from_backend has no crosstalk [UNVERIFIED].
4. Compare to the measured F for the base, stretched, twirled and IonQ runs.

Its strength: it predicts register- and qubit-resolved leakage, so it can localize bad qubits (as in the IonQ result) and rotated-frame idles.

**Learned-noise option (D for full PEA/PEC; F for a reduced version).**
- Run a sparse Pauli-Lindblad noise-learning job on the 1–2 distinct CZ layers of the circuit (Estimator noise learner).
- Plug the learned Pauli rates into model M instead of calibration-derived rates.
- The cost depends on the number of distinct layers. Budget it only after the zero-QPU steps.

**Layer-fidelity measurement on the 12 used qubits (likely D within 250 s; a reduced version may fit).** Use backend-reported EPLG/2q error instead when budget is tight.

**Competing explanations for the failed count-based predictions.**
- Calibration drift between the calibration snapshot and the run (Q5).
- Qubit heterogeneity: one bad qubit dominates (IonQ).
- Two-error re-entry into the subspace: a flip and a later counter-flip restore weight, flattening the decay at large N.

### Gaps
- Streif's formula assumes symmetric depolarizing noise applied identically after every layer, with Z errors ignored. It has no T1 asymmetry, no frame dependence and no per-qubit heterogeneity, so the extensions above are the student's own and untested.
- The Streif formula was read through the fetch tool's summary of the ar5iv HTML. Check the equation against the PRA version before quoting it.
- Peer-reviewed analytic models for feasible-fraction decay in constrained QAOA under non-depolarizing (T1/T2/ZZ) noise: not found in this session (2 searches touched it).
- Candidate references [UNVERIFIED-ID]:
  - van den Berg, Minev, Kandala, Temme, "Probabilistic error cancellation with sparse Pauli-Lindblad models on noisy quantum processors", Nat. Phys. 2023, arXiv:2201.09866;
  - McKay et al. layer-fidelity paper arXiv ID, believed to be arXiv:2311.05933;
  - Georgopoulos et al. 2021, PRA 104, 062432 (calibration-based noise modelling).

---

## 5. Benchmarking and statistics methodology for small quantum-optimization experiments

### Takeaway
Relevant benchmarks:
- QED-C's optimization benchmarks: QAOA/annealing on MaxCut, with "time-to-target" and "gap-at-time" metrics; gap-at-time is the OR standard.
- QOBLIB (2025): 10 hard problem classes with a shared results repository.
- LR-QAOA (2024–2025): a fixed-schedule, optimizer-free QAOA benchmark run on 24 QPUs with an explicit "indistinguishable from random sampling" test.

Hardware drifts significantly between days even with daily recalibration, so results from different days cannot simply be pooled.

There is no established community standard for pre-registration in quantum computing (1 search). Only a few recent unreviewed preprints use it, plus a proposed blind protocol for the Google supremacy experiment. The student's pre-registration of predictions is therefore best framed as borrowed good practice, not claimed as unique.

For this project, the time-to-solution-relevant quantity is the per-shot P(opt) = P(feas) · P(opt | feas). Report it with interval estimates at each level of the hierarchy: shot, randomization/job, calibration day, instance.

### Cited Findings
- Lubinski et al. (QED-C), "Optimization Applications as Quantum Performance Benchmarks", ACM Trans. Quantum Comput. (2024), arXiv:2302.02278 **(snippet)**:
  - QAOA and quantum annealing on MaxCut;
  - tracks the optimality gap over execution time, giving "time-to-target" and "gap-at-time", where gap-at-time is described as the de facto standard in Operations Research;
  - performance profiles shift with problem size;
  - an add-on to the open-source QED-C Application-Oriented Benchmark suite.
  — [arXiv](https://arxiv.org/abs/2302.02278)
- QOBLIB, "Quantum Optimization Benchmarking Library – The Intractable Decathlon", Koch et al. (27 authors), arXiv:2504.03832 **(snippet)**:
  - 10 problem classes, chosen to be hard for classical solvers at moderate sizes;
  - an open repository for submitting and comparing results;
  - "1,264 instances" and "2,600 submissions from 24 institutions" come from secondary sources only (unverified);
  - the GitHub bibtex lists Nature Computational Science, but the journal page was not seen (unverified).
  — [arXiv](https://arxiv.org/abs/2504.03832); [GitHub ZIB-AOPT/QOBLIB](https://github.com/ZIB-AOPT/QOBLIB); [IBM blog](https://ibm.com/quantum/blog/quantum-optimization-benchmarking); [secondary: QCR](https://quantumcomputingreport.com/global-consortium-launches-quantum-optimization-benchmarking-library-qoblib-to-track-path-to-quantum-advantage/)
- Montañez-Barrera, Michielsen, Bernal Neira, "Evaluating the performance of quantum processing units at large width and depth", arXiv:2502.06471 **(snippet)**:
  - LR-QAOA (fixed linear-ramp parameters, no classical optimization loop);
  - 24 processors from 6 vendors (IBM, IQM, IonQ, Quantinuum, Rigetti, OriginQ), up to 156 qubits and 10,000 layers, on 1D-chain, native-layout and fully connected graphs;
  - tests when the output becomes indistinguishable from random sampling;
  - ibm_fez was best on sparse graphs, keeping a coherent signal at p = 200;
  - Quantinuum H2-1 was best on fully connected graphs, passing at 56 qubits and p = 3.
  — [arXiv](https://arxiv.org/abs/2502.06471)
- Earlier LR-QAOA paper: IonQ, Quantinuum and IBM up to 109 qubits. — [arXiv:2405.09169](https://arxiv.org/abs/2405.09169)
- Drift. arXiv:2201.02899 (journal version: Quantum Inf. Process. 22, 96 (2023)) **(snippet)**:
  - substantial inter-day drift on ibmq_boeblingen "despite daily IBM re-calibrations", plus morning-to-night variation;
  - the authors advise that results from the same qubits on different days "cannot necessarily" be combined.
  — [arXiv](https://arxiv.org/abs/2201.02899)
- arXiv:2005.12820 **(snippet)**: IBM Q qubits are not stable between calibrations. Just-in-time transpilation using fresh error measurements improved circuit accuracy by 3–304% on average. — [arXiv](https://arxiv.org/abs/2005.12820)
- Lozano Palacio et al. 2025: benchmark results depend strongly on qubit-chain selection, with EPLG on selected chains 40–70% lower than on random chains. This is a cherry-picking risk for any "best qubits" reporting. — [arXiv:2510.16915](https://arxiv.org/abs/2510.16915)
- Pre-registration and blind protocols **(snippet, 1 search)**:
  - A 2022 paper on Google's supremacy claim (arXiv:2210.12753) proposed a blind protocol in which independent scientists prepare circuits; per the summary, the Google team agreed to it for future experiments. — [arXiv:2210.12753](https://arxiv.org/abs/2210.12753)
  - A follow-up statistical re-analysis of NISQ experiments (arXiv:2512.10722) could not confirm reported values. — [arXiv:2512.10722](https://arxiv.org/abs/2512.10722)
  - A 2026 quantum resource-estimation preprint registered its design on OSF before confirmatory analyses and labelled further analyses as exploratory. — [arXiv:2610.10490](https://arxiv.org/abs/2610.10490)
  - The search summary also mentions 2026 single-group, unreviewed quantum-computing preprints in which each hardware run's prediction, pass/fail condition and analysis were committed before the job. The summary did not say which of the returned URLs these are (candidates: [arXiv:2611.01314](https://arxiv.org/abs/2611.01314), [arXiv:2609.14424](https://arxiv.org/abs/2609.14424)), so treat this as unverified.
  - General pre-registration rationale (predictions vs postdictions, hindsight bias) and a lightweight template for predictive modelling. — [arXiv:2311.18807](https://arxiv.org/abs/2311.18807)

### Inferences

**Metrics to report for each condition.**
- P(feas), P(opt|feas), P(opt) = product, and approximation ratio conditioned on feasibility.
- Random baselines: 81/4096 = 1.98% for feasibility and 1/4096 for P(opt).
- Time to solution: TTS_99 = t_shot · ln(0.01)/ln(1 − P(opt)), the standard annealing-benchmark definition [UNVERIFIED-ID: Rønnow et al., Science 345, 420 (2014)]. It can be expressed as Lubinski's time-to-target. Include the post-selection overhead: discarded shots still cost time.
- Use Wilson or Clopper-Pearson intervals at the shot level.

**Hierarchical design under 250 s.**
1. Block on calibration: put all arms of an experiment in one job, with interleaved or randomized circuit order.
2. Treat twirl randomizations as a random effect. Bootstrap over randomizations, not shots.
3. If budget allows, repeat one key contrast on a second calibration day to estimate the day-level variance component.
4. Report the contrast, not absolute levels, as the primary outcome.
5. With 4 registers, also report register-level statistics. Registers are correlated, so use a cluster bootstrap over shots.

**Pre-registration practice.** Commit predictions, the analysis script and decision thresholds to git (or OSF) with a timestamp before submitting jobs. State "falsified" outcomes as results, as the student already did. That is publishable methodology even when the prediction fails.

**Positioning against QOBLIB and LR-QAOA.**
- A 12-qubit constrained problem is far below QOBLIB scale. Use QOBLIB only for framing, or pick a small instance of a QOBLIB class if one fits.
- LR-QAOA's "indistinguishable from random" test maps directly onto P(feas) vs 1.98% and P(opt) vs 1/4096 as a function of depth r. An r-scan (r = 1…5) with fixed linear-ramp angles costs only a few circuits (F) and gives a curve comparable to that literature.

### Gaps
- Pre-registration in quantum-computing experiments: 1 search. No community standard and no peer-reviewed pre-registered quantum hardware study found. The authors and contents of the 2026 preprints were not verified.
- Hierarchical or mixed-effects statistics for quantum benchmarking (shot vs randomization vs day vs instance): no dedicated source found (1 search on drift only).
- Q-score (Martiel et al., IEEE TQE 2021, arXiv:2102.12973) and the QED-C application-oriented benchmarks (Lubinski et al., IEEE TQE 2023, arXiv:2110.03137): [UNVERIFIED-ID], not fetched.
- Abbas et al., "Challenges and opportunities in quantum optimization", Nat. Rev. Phys. 2024, arXiv:2312.02279, with benchmarking guidelines: [UNVERIFIED-ID].
- Per-shot QPU time on ibm_kingston was not found. Convert circuits × shots to seconds using the `usage` reported for the student's own previous jobs.

---

## 6. Cross-platform comparison practice (IBM vs IonQ vs Quantinuum vs IQM)

### Takeaway
The most systematic recent cross-vendor optimization benchmark (LR-QAOA, 24 QPUs) makes comparisons fair in four ways:
1. It fixes the algorithm completely: fixed parameters, no optimizer.
2. It reports separate results for native-layout and fully connected problem graphs, so topology is an explicit axis rather than a hidden confounder.
3. It uses a common pass/fail criterion against random sampling.
4. It scans depth.

Vendor-side defaults can silently change the comparison:
- IonQ applies debiasing by default above a shot threshold;
- IBM fractional gates change the native gate set;
- IBM Runtime options differ by primitive.

These must be recorded and either held equal or reported as separate arms.

### Cited Findings
- LR-QAOA cross-vendor benchmark: fixed linear-ramp schedule, three graph classes (1D chain, native layout, fully connected), random-sampling indistinguishability test, IBM/IQM/IonQ/Quantinuum/Rigetti/OriginQ. The best device depended on graph class (ibm_fez sparse, H2-1 fully connected) **(snippet)**. — [arXiv:2502.06471](https://arxiv.org/abs/2502.06471); [arXiv:2405.09169](https://arxiv.org/abs/2405.09169)
- IonQ debiasing changes qubit assignment and gate decompositions across circuit variants by default (≥500 shots per IonQ; 2500 on Braket on-demand), and sharpening is opt-in. IonQ notes it "doesn't address all sources of error" and is unavailable on simulators **(snippet)**. — [IonQ docs](https://docs.ionq.com/guides/error-mitigation-debiasing); [AWS Braket](https://docs.aws.amazon.com/braket/latest/developerguide/error-mitigation-aria.html); [arXiv:2301.07233 via IonQ blog](https://ionq.com/blog/how-we-achieved-a-significant-breakthrough-in-the-performance-of-quantum)
- Quantinuum H1-1 XY-QAOA reached 91.4% in-constraint probability (Niroula et al. 2022) **(snippet)**. This is a reference point for trapped-ion feasibility in constraint-preserving QAOA, though circuit sizes differ. — [arXiv:2206.06290](https://arxiv.org/abs/2206.06290)
- Symmetry-verified QAOA on IonQ, up to +19.2% objective (Kakkar et al. 2022) **(snippet)**. — [arXiv:2204.05852](https://arxiv.org/abs/2204.05852)
- IBM fractional gates on Heron **(snippet)**:
  - RZZ(θ) for 0 < θ ≤ π/2 and RX(θ) for any angle, enabled with `use_fractional_gates=True`;
  - the transpiler pass FoldRzzAngle maps angles into range;
  - the 2024 announcement says they are "not compatible with some of the existing technology for error mitigation and dynamic circuits";
  - Qiskit transpiler optimization support for rzz is "limited";
  - the version numbers given in the docs (v0.47/v0.48, Qiskit 2.4.1) are unverified.
  — [IBM guide](https://quantum.cloud.ibm.com/docs/en/guides/fractional-gates); [announcement](https://quantum.cloud.ibm.com/announcements/en/product-updates/2024-11-07-fractional-gates); [IBM blog](https://www.ibm.com/quantum/blog/fractional-gates)
- Qubit-selection heuristics move EPLG by 40–70% (Lozano Palacio et al. 2025), so "best-qubits" layouts must be disclosed. — [arXiv:2510.16915](https://arxiv.org/abs/2510.16915)

### Inferences

**Fair IBM vs IonQ comparison protocol for this project.**
- (i) Same logical circuit, same angles, same shots, same post-selection and readout-correction pipeline.
- (ii) Two compilation arms per platform:
  - "vendor default";
  - "best effort native": IBM fractional RZZ, and IonQ's native partially entangling gate [IonQ native-gate details UNVERIFIED].
- (iii) Record the calibration snapshot (2q error / EPLG, readout, T1/T2) at submission time.
- (iv) Normalize by a device-level predictor: compare measured F against model M (Q4) fed by each device's calibration, and report residuals. This turns "IonQ is worse" into "IonQ matches or deviates from its calibration-predicted survival".
- (v) Report debiasing on/off explicitly on IonQ. The "one bad qubit" diagnosis requires debiasing off or a fixed mapping. Otherwise debiasing would smear that qubit's error across all positions.

**Arithmetic on the IonQ result.** Survival exponent 1.462 (F = 24.7%) vs 0.982 (F = 38.7%) on IBM.
- If one bad qubit is the whole cause, excluding its register (or remapping) should bring IonQ's exponent close to the other three registers' share.
- Test zero-QPU first, with register-resolved re-analysis of the existing IonQ counts.
- Competing explanation: all-to-all routing changes the gate count and the native-gate decomposition of XY terms, so a per-gate comparison is needed before attributing the gap to one qubit.

**Cross-cutting prioritized experiment plan (all questions).** Zero-QPU (Z) items first.

Each F bucket means "this experiment alone is plausibly within about 250 s". **F1–F6 together have not been shown to fit** in the remaining budget. Shot counts below are my suggested design values, chosen so that the binomial 95% CI on F ≈ 0.38 is about ±1.5 points at 4k shots: SE = √(0.38·0.62/4000) ≈ 0.0077.

| # | Experiment | Bucket | Circuits × shots (suggested) | Effort | Expected value |
|---|---|---|---|---|---|
| Z1 | Register-resolved weight histograms (0/1/2/3 per register) and per-qubit marginals for all existing runs (base, twirl, stretch, XpXm, XY4, IonQ) | Z | 0 | 0.5 day | Separates T1-type (weight-0) from symmetric (weight-2) leakage; localizes bad qubits |
| Z2 | Refit with the Streif layer formula (per-register q), then with SPAM prefactor and duration term; pre-register | Z | 0 | 1 day | Replaces the falsified model with a published, principled baseline plus extensions |
| Z3 | Aer 12-qubit density-matrix ablation: T1-only, T2-only, coherent ZZ, SX over-rotation × {no, Pauli, Z-only twirl} × idle position {boundary, rotated, end} | Z | 0 | 2–4 days | Produces the predictions for F1–F3; may by itself explain the twirl and idle effects |
| Z4 | Frame-resolved susceptibility model M from backend calibration | Z | 0 | 3–5 days | Analytic or semi-analytic predictor for subspace survival; candidate thesis contribution |
| Z5 | Hierarchical bootstrap re-analysis (over randomizations and jobs) of existing data | Z | 0 | 1 day | Honest error bars on the 11-pt and 21-pt effects |
| Z6 | Transpile CZ vs fractional-RZZ versions and compare 2q count and scheduled duration | Z | 0 | 0.5 day | Decides whether F4 is worth QPU time |
| F1 | Idle-placement 3 arms (boundary / rotated / end) + control, one job | F | 4 × 4k = 16k | 1 day | Direct test of the rotated-frame mechanism |
| F2 | Twirl 4 arms (none / gate twirl / gate+meas twirl / Z-only twirl), equal shots | F | 1×8k + 3×(32 rand × 250) = 97 circuits, 32k | 2 days | Tests T1 un-biasing and the symmetry-adapted twirl |
| F3 | DD 3–4 arms (none / XY4 sync / XY4 staggered / UR) | F | 4 × 4k = 16k (the no-DD arm can share F1's control) | 2 days | Tests the ZZ-refocusing explanation for XpXm |
| F4 | Fractional-RZZ vs CZ compilation at r = 3 (only if Z6 shows a duration saving) | F | 2 × 4k = 8k (CZ arm can share control) | 1–2 days | Gain unknown; depends on Z6 |
| F5 | M3 calibration in the same job as F1–F4 | F | unknown; check the mthree docs | 0.5 day | Readout-corrected P(feas) and P(opt|feas) |
| F6 | Fixed-angle r-scan (r = 1…5), LR-QAOA-style "distinguishable from random" curve | F | 5 × 4k = 20k | 1 day | Ties results to current cross-platform benchmark practice |
| D1 | Layer fidelity on all used qubits; PEA/PEC; virtual distillation; Iceberg/QED codes; Streif bit-flip code; multi-day replication | D | — | — | Out of budget; mention as future work |

**Total F1–F6**: 112 circuits and 92k shots without sharing; about 108 circuits and 84k shots with shared controls; plus M3 calibration.

Cost conversion: multiply by the seconds-per-shot and per-circuit overhead seen in the student's own previous job usage reports. This session found no per-shot figure for Heron.

If the total exceeds 250 s, prioritize F1 → F2 → F3, and halve shots to 2k (CI ≈ ±2.1 points), which still resolves the 11–21-point effects. Batch the arms of each experiment into one job with shared M3 calibration; this blocks against calibration drift.

### Gaps
- No paper found that does a calibration-normalized ("predicted vs measured") cross-platform comparison for constrained/XY-QAOA specifically (searches touched this only through LR-QAOA).
- Quantinuum and IQM practice for symmetry-preserving circuits beyond Niroula et al. 2022: not searched.
- Q-CTRL Fire Opal results on IBM optimization circuits (Sachdeva et al. 2024, arXiv:2406.01743; Mundada et al. 2023, PR Applied 20, 024034, arXiv:2209.06864): [UNVERIFIED-ID].
- Qedma QESEM papers: not searched.
- IonQ Forte native-gate set and qubit count, and whether Open Quantum allows explicit qubit mapping or debiasing control: not verified.
