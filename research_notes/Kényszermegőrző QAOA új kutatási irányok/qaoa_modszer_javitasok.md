# Method improvements for constraint-preserving QAOA on one-hot assignment QUBOs (2022–2026 literature, with project-specific tests)

Scope note for the report writer: I checked every arXiv ID below against the arXiv API (title, authors, date, journal_ref) during this session, unless it is tagged **[not verified]**. Quantitative claims come from abstracts or search excerpts, not full-text reads. A claim marked "(abstract)" means the abstract says it. Test-cost tags used under Inferences:
- **[FREE]**: re-analysis of the existing hardware shots and simulation results.
- **[SIM]**: new local simulation only.
- **[QPU]**: needs new IBM time (about 250 s left in the current window).

---

## Q1. State of the art in mixers and encodings for one-hot / k-of-n constraints, and which reduce depth or two-qubit gates on heavy-hex

### Takeaway
At the project's register size (3 one-hot qubits per pair), the "ring vs complete-graph XY" question goes away. A 3-qubit ring is the complete graph K3, and inside the one-hot subspace, exact exponentiation of it is the same as a per-register Grover mixer. The real levers are:
1. How the 3-qubit mixer is compiled on bipartite heavy-hex, which has no triangles. Options are an open-path XY mixer, an exact local Grover mixer built from Givens rotations, or the current Trotterized ring. Only the exact version keeps the W start aligned with the mixer.
2. The layout and routing of the cost layer. By my estimate the mixer is only about 72 of the 393 CZ, so this is probably the larger share.
3. A 2-qubit-per-pair encoding. Domain-wall is the most promising because, by my derivation, it keeps the D2D cost 2-local.
4. A warm-started XY mixer whose ground state is a biased state (Bucher et al. 2026). Among the papers found, it is the constraint-preserving method with the largest IBM-hardware validation (144 qubits).

Global Grover mixers have proven "at most quadratic over brute force" limits, so a global GM-QAOA is not worth implementing.

### Cited Findings

**Foundations**
- The Quantum Alternating Operator Ansatz generalizes QAOA to alternating parametrized unitaries. This allows feasible-subspace-preserving mixers, and the paper gives mappings for eight problems (abstract). Hadfield et al., Algorithms 12(2):34 (2019), DOI 10.3390/a12020034 — [arXiv:1709.03489](https://arxiv.org/abs/1709.03489)
- For one-hot-encoded problems, certain XY-mixer classes can be implemented without Trotter error in depth O(κ), where κ is the number of colors. The paper also outlines strategies for all-to-all and linearly connected hardware graphs. Wang, Rubin, Dominy, Rieffel, PRA 101, 012320 (2020), DOI 10.1103/PhysRevA.101.012320 — [arXiv:1904.09314](https://arxiv.org/abs/1904.09314)
- Fuchs et al. give a general framework for constraint-preserving mixers and valid Trotterizations of the XY mixer with fewer CX gates than previously known (abstract, no number given). Algorithms 15, 202 (2022), DOI 10.3390/a15060202 — [arXiv:2203.06095](https://arxiv.org/abs/2203.06095)
- A comprehensive review comparing QAOA variants, with no new benchmark in the abstract. Blekos, …, Summer, Physics Reports (2024), DOI 10.1016/j.physrep.2024.03.002 — [arXiv:2306.09198](https://arxiv.org/abs/2306.09198)

**Initial-state and mixer alignment** (directly relevant to the W-state start)
- QAOA performs best when the initial state is the ground state of the mixer. He et al. tested this on portfolio optimization at p ≤ 3 and p = 100, with a 32-qubit XY-mixer run on a trapped-ion processor. npj Quantum Inf 9, 121 (2023), DOI 10.1038/s41534-023-00787-5 — [arXiv:2305.03857](https://arxiv.org/abs/2305.03857)

**Ring vs all-to-all XY: trainability**
- Ring XY mixers with arbitrary RZ gates produce dynamical Lie algebras (DLAs) of polynomial size. All-to-all XY mixers, or adding RZZ gates, produce exponentially large DLAs. Warm-starting by pre-training on the smaller DLA improves approximation ratio and sampling. Kordonowy, …, Leipold, npj Quantum Information 12, 61 (2026), DOI 10.1038/s41534-026-01192-4 — [arXiv:2505.18396](https://arxiv.org/abs/2505.18396)

**Same ansatz as this project, in another application**
- A W-state start plus cyclic XY-ring mixer enforces one-hot validity without penalties, with two-qubit gate count linear in the number of rotamers. The authors define an "asymptotic shot-scaling metric" and report that its fitted growth stays below exhaustive search at moderate flexibility. Stewart, Chancellor, Hance, Puthoor (2026) — [arXiv:2609.31077](https://arxiv.org/abs/2609.31077)
- Generalized TSP with quantum solvers was competitive on small graphs. Runtimes rose and feasibility fell as size grew. Zorn, …, Stein (2026) — [arXiv:2604.25531](https://arxiv.org/abs/2604.25531)

**Grover mixers and Dicke/W preparation**
- The Grover mixer (GM-QAOA) reflects about the uniform superposition of feasible states. It shifts the complexity into preparing that state, and it outperformed existing QAOA on k-Vertex-Cover and portfolio rebalancing. Bärtschi & Eidenbenz, IEEE QCE 2020, pp. 72–82, DOI 10.1109/QCE49297.2020.00020 — [arXiv:2006.00354](https://arxiv.org/abs/2006.00354)
- GM-QAOA depends only on the distribution of objective values, not on problem structure. An asymptotic lower bound shows that Grover-mixer QAOA, including the threshold variant, gives at most a quadratic Grover-type speedup over brute force. Bridi & Marquezino, PRA 110, 052409 (2024), DOI 10.1103/PhysRevA.110.052409 — [arXiv:2401.11056](https://arxiv.org/abs/2401.11056)
- An upper bound on basis-state probability for GM-QAOA implies circuit depth must grow exponentially with problem size to keep performance consistent, while giving a quadratic enhancement in sampling probability. Xie et al. (2024) — [arXiv:2405.03173](https://arxiv.org/abs/2405.03173)
- QAOA with Grover-style mixers needs at least polynomially many rounds to guarantee any constant approximation ratio for most problems. The bound depends only on statistics of the objective. Benchasattabuse, Bärtschi, García-Pintos, Golden, Lemons, Eidenbenz, PRA 111, 062411 (2025), DOI 10.1103/PhysRevA.111.062411 — [arXiv:2308.15442](https://arxiv.org/abs/2308.15442)
- Locally acting Grover mixers fit initial states that are products over disjoint qubit subsystems, which is exactly the per-pair register structure here. They replace the global multi-controlled phase with local operations. On exact cover and TSP they converged comparably to global GM-QAOA with shallower circuits and fewer gates. Encoding only part of the constraints in the initial state gave much more compact circuits (abstract, no numbers). Choi, Lee, Ryu (June 2026) — [arXiv:2606.11530](https://arxiv.org/abs/2606.11530)

**Threshold QAOA and Grover-mixer threshold methods**
- Th-QAOA replaces the phase separator with a threshold oracle. GM-Th-QAOA beat objective-value GM-QAOA on every problem and parameter tested. Optimal parameters are found in O(log p × log M) outer-loop iterations, and it can be classically simulated up to about 100 qubits. Golden, Bärtschi, O'Malley, Eidenbenz, IEEE QCE'21, pp. 137–147, DOI 10.1109/QCE52317.2021.00030 — [arXiv:2106.13860](https://arxiv.org/abs/2106.13860)
- Numerical evidence shows an exponential speedup of "Clique-Objective-QAOA" over Grover-Threshold QAOA, whose scaling matches unstructured search. Golden et al., IEEE QCE 2023, pp. 496–505, DOI 10.1109/QCE57702.2023.00063 — [arXiv:2202.00648](https://arxiv.org/abs/2202.00648). That the "Clique" mixer is a complete-graph XY-type mixer is from prior knowledge and was not checked this session.

**Warm-start XY mixers**
- Iterative Warm-Start XY-mixers (IWS-QAOA) by Bucher, Janetschek, Poppel, Stein, Linnhoff-Popien, Feld, New J. Phys. 28, 084501 (2026), DOI 10.1088/1367-2630/ae8ea2 — [arXiv:2604.02083](https://arxiv.org/abs/2604.02083):
  - The paper defines a warm-started XY-mixer Hamiltonian for one-hot constraints whose ground state is the biased warm-start state, and proves its ground-state properties.
  - Earlier work paired a biased initial state with a standard mixer, so the initial state was no longer the mixer's ground state.
  - It gives a shallow NISQ circuit and an iterative classical update of the bias from previous samples.
  - On Max-k-Cut and TSP, the probability of sampling optimal solutions rose by orders of magnitude over standard XY-QAOA.
  - On the IBM QPU ibm_boston with hardware-tailored 144-qubit instances, greedy steepest-descent post-processing repaired infeasible, noise-induced samples and optimal solutions were found.
- Warm-start plus XY mixer for 5-city TSP beat XY-QAOA and warm-start-only baselines on the percentage and rank of optimal solutions. do Carmo, …, Papa (2025) — [arXiv:2504.19934](https://arxiv.org/abs/2504.19934)

**Domain-wall encoding**
- Domain-wall encoding uses k−1 qubits per k-valued variable (k−1 is from search excerpts) and needs only two-body Ising terms. It supports two-body mixers that stay in the logical subspace. On annealer graphs (Chimera and Pegasus) its performance was similar to or better than one-hot, depending on the problem. Chancellor, Quantum Sci. Technol. 4, 045004 (2019), DOI 10.1088/2058-9565/ab33c2 — [arXiv:1903.05068](https://arxiv.org/abs/1903.05068)
- An annealing follow-up found dynamics freeze later under domain-wall than under one-hot. It argues that, with only quadratic interactions, no more qubit-efficient general encoding is possible — [arXiv:2108.12004](https://arxiv.org/abs/2108.12004) **[seen only in a search snippet, not API-verified; authors per snippet: Berwald, Chancellor, Dridi]**. I found no gate-model QAOA noise comparison of domain-wall vs one-hot.

**Binary/log encodings**
- A binary encoding of weighted Max-k-Cut needs |V|·⌈log₂k⌉ qubits. The paper analyzes qubit and CX counts, and treats k = 2^L separately from other k (search excerpt). Fuchs et al., DOI 10.1007/s42979-020-00437-z (the journal name, SN Computer Science, is from prior knowledge) — [arXiv:2009.01095](https://arxiv.org/abs/2009.01095)
- When k is not a power of 2, the "balanced" assignment of spare bitstrings to colors matters in the full-Hilbert-space encoding. The same paper proposes constrained-subspace encodings with LX and Grover mixers. Fuchs, Bassa, Lien, Front. Quantum Sci. Technol. (2025), DOI 10.3389/frqst.2025.1636042 — [arXiv:2411.08594](https://arxiv.org/abs/2411.08594). This is the published treatment of mapping the spare 4th state of a 2-qubit register to an existing option.
- Graph-derived partial mixers for quantum variables up to 16 levels. The authors argue compact binary/Gray encodings suit QAOA better than previously understood. Sawaya, …, Hadfield, Quantum 7, 1111 (2023), DOI 10.22331/q-2023-09-14-1111 — [arXiv:2203.14432](https://arxiv.org/abs/2203.14432)
- Space-efficient binary encodings cut qubits for TSP at the price of deeper circuits, with interpolating schemes in between. Glos, Krawiec, Zimborás — [arXiv:2009.07309](https://arxiv.org/abs/2009.07309)
- Zaborniak, …, Stege (2026) — [arXiv:2604.21123](https://arxiv.org/abs/2604.21123). Note that the evidence is from an annealer, not gate-model QAOA:
  - Log encoding for graph partitioning needs Θ(|E||k|⌈log₂|k|⌉) two-qubit gates per QAOA layer, compared with Θ(|V||k|² + |E||k|) for one-hot (search excerpt).
  - On a quantum annealer, log encoding beat one-hot for minimum graph coloring, with the gap growing with size.

**Hardware-friendly constraint handling (heavy-hex / IBM relevant)**
- Botelho, …, Zimborás, PRA 105, 022441 (2022), DOI 10.1103/PhysRevA.105.022441 — [arXiv:2108.10927](https://arxiv.org/abs/2108.10927):
  - The paper gives mid-circuit post-selection schemes for one-hot, binary, Gray and domain-wall encodings.
  - One-hot subspace projection works without ancilla qubits and was demonstrated on QAOA.
- Constraint enforcement via quantum Zeno dynamics uses a few auxiliary qubits and needs no post-selection. It showed higher in-constraint probability on portfolio problems, with a proof of concept on Quantinuum H1-2. Herman, …, Pistoia, Commun. Phys. 6, 219 (2023), DOI 10.1038/s42005-023-01331-9 — [arXiv:2209.15024](https://arxiv.org/abs/2209.15024)
- Search found no paper that gives heavy-hex-specific XY-mixer CZ counts. The protein-packing paper ([arXiv:2609.31077](https://arxiv.org/abs/2609.31077)) and the GTSP paper ([arXiv:2604.25531](https://arxiv.org/abs/2604.25531)) only argue that ring topologies need nearest-neighbor couplings.

### Inferences

**Ring = complete = local Grover mixer at register size 3**

These are my derivations, not sourced claims.
- In the Hamming-weight-1 subspace, Σ_{(i,j)∈G} (XᵢXⱼ+YᵢYⱼ)/2 equals the adjacency matrix of the graph G.
- For 3 qubits, the ring is K3, with adjacency J − I = 3|W⟩⟨W| − I.
- So the *exact* exponential exp(−iβ H_ring), restricted to the register, is (up to global phase) exactly the per-register Grover mixer exp(−i3β|W⟩⟨W|). W is its extremal eigenstate (eigenvalue +2).
- **The Trotterized ring is not aligned.** It is implemented as 3 sequential pairwise XY gates. Each pairwise gate puts a relative phase between that pair's symmetric component and the third basis state, so W is *not* stationary under the Trotterized ring.
  - So if the project applies the ring as 3 sequential gates, it does *not* strictly meet He et al.'s alignment condition.
  - Among the variants below, only the exact local Grover mixer (option c) keeps W stationary.
- Consequences:
  - The project's mixer is a one-step Trotterization of the "locally acting Grover mixer" of Choi et al. 2026.
  - Comparing ring with complete graph is meaningless at m = 2. It only matters if the student scales to m ≥ 3 channels (register size ≥ 4).
  - The structure-agnostic GM-QAOA bounds (2401.11056, 2405.03173, 2308.15442) apply to a *global* Grover mixer. A product of local ones is not obviously covered by them, because the product sees Hamming-distance structure between registers. This is my reasoning, not a sourced claim.

**Heavy-hex CZ cost of the 3-qubit mixer**

These are my estimates, to be checked with the transpiler.
- Heavy-hex is a subdivided hexagonal lattice, which is bipartite, so it has no triangles. A 3-qubit ring therefore always needs routing: at least one SWAP, or SWAP-merged XY gates, per register per layer.
- Each XX+YY rotation costs 2 CZ in general.
- Three options per register per layer:

  | Option | Gates | CZ cost | Connectivity |
  |---|---|---|---|
  | (a) Trotterized ring | 3 XY | ≥ 6 CZ, plus routing | needs a triangle |
  | (b) Open-path XY mixer | 2 XY | 4 CZ | native on a line |
  | (c) Exact local Grover mixer | U_W · RZ₁ · U_W†, U_W = 2 Givens rotations on a path | about 8 CZ | path, no routing |

- Option (b) is still irreducible inside the one-hot subspace (the path is a connected graph). Wang et al. 2020 discuss linear-connectivity variants.
  - The extremal eigenstate of the *exact* path Hamiltonian is (|100⟩ + √2|010⟩ + |001⟩)/2, not W. So (b) should start from that state.
  - Its 2-gate implementation is itself a one-step Trotterization, so alignment is again only approximate.
- In option (c), within the subspace, |100⟩⟨100| = (I − Z₁)/2.
- Option (b) is the cheapest. Option (c) is the only exact, aligned one, but it costs more CZ than the ring's logical 6.

**Where the 393 CZ go** (my estimate)
- If r counts QAOA layers and each XY gate costs 2 CZ, the logical ring-mixer share at r = 3 is 4 registers × 3 gates × 2 CZ × 3 layers ≈ 72 CZ.
- The remaining ≈ 320 CZ are the cost layer plus routing SWAPs plus W preparation.
- So swapping the mixer alone can only remove a small fraction (for path-XY, about 24 logical CZ plus the triangle-routing SWAPs). Cost-layer layout and routing is very likely the bigger lever.

**Method changes from Q1**

**M0 [FREE/SIM, do first]. CZ budget diagnostic.**
- Transpile the existing r = 3 circuit for the ibm_kingston target and attribute every CZ to one of: W preparation, cost layer (logical ZZ), mixer (logical XY), or routing SWAPs.
- Then try qubit-layout choices that place same-channel qubits of interfering pairs on adjacent physical qubits (initial_layout, SABRE seeds, a hand-made layout), and see how far the 393 CZ can drop.
- Cost: low. This tells you which of M1–M4 is worth doing.

**M1. Path-XY or exact-local-Grover mixer instead of the Trotterized ring.**
- Expected effect: path-XY saves about one third of the logical mixer CZ and removes in-register routing. The exact local Grover mixer costs more CZ but restores exact alignment with W.
- Because the mixer is only roughly 20% of the CZ budget (see above), the hardware feasibility gain may be modest. Measure it rather than assume it.
- Cost: low; a few lines of code.
- Test:
  - [SIM]: transpile all three variants with the ibm_kingston target (a local fake backend or the saved target). Report CZ count and depth per layer.
  - [SIM]: ideal P(opt) vs r for all three on 12–36 qubits, each with its matched start state. This also tests empirically whether the misalignment of the Trotterized ring matters.
  - [QPU, optional]: one r = 3 run of the best variant, compared with the existing 393-CZ data.

**M2. Warm-start XY mixer (Bucher et al. IWS-QAOA).**
- Method: bias each register's start state toward the 1-opt/SA solution, and use the matching warm-started mixer so that the biased state is the mixer's ground state. Iterate the bias from samples.
- Expected effect: per the paper, orders-of-magnitude higher P(opt) than standard XY-QAOA at the same depth. This directly attacks the "13 layers at 12 qubits, 37 at 36" scaling.
- Cost: medium. The paper gives the mixer circuit, which needs full-text reading.
- Test:
  - [SIM]: P(opt) vs depth and vs the number of IWS iterations at N = 12, 24, 36.
  - The comparison must charge the classical warm-start cost (one 1-opt run) to the quantum method.
  - [QPU]: replicate the ibm_boston recipe of greedy repair of infeasible shots on 12 qubits.
- Caveat: if the warm start is already optimal, P(opt) is trivially high. Report results from deliberately sub-optimal warm starts too, for example the first 1-opt local optimum, not the best.

**M3. Domain-wall encoding: 2 qubits per pair, 8 qubits for 4 pairs, 24 for 12.**
- My mapping: the values {reject, ch1, ch2} map to DW strings 00/10/11, and 01 is the single invalid string per register.
- The indicators are linear in the DW bits: x₀ = 1 − s₁, x₁ = s₁ − s₂, x₂ = s₂. So the D2D interference terms x_{i,c}·x_{j,c} stay quadratic, consistent with Chancellor's two-body claim.
- Mixer: either a penalty plus X mixer, or Chancellor's subspace-preserving two-body mixer.
- Expected effect: 33% fewer qubits, a shorter cost layer, and nearest-neighbor-friendly register structure (a 2-qubit register is one coupler).
- Cost: medium. The QUBO must be re-derived, and the subspace mixer construction must be checked against Chancellor's paper.
- Test:
  - [SIM]: ideal P(opt) and transpiled CZ count vs the one-hot XY version at equal N.
  - [SIM]: noisy simulation with a Heron-like noise model.
  - Mid-circuit DW checks exist (Botelho et al.) if needed.

**M4. Binary encoding with the spare state mapped to "reject" (2 qubits per pair, no infeasible strings).**
- The reject indicator 1 − b₁ − b₂ + 2b₁b₂ is quadratic, so same-channel interference becomes up to 4-local across two registers. That means a more expensive phase separator.
- Expected effect: no feasibility problem at all, but likely more CZ per layer than domain-wall. Fuchs et al. 2025 indicate that the "balance" of the spare-state assignment affects performance; here "reject" gets 2 of 4 strings.
- Test: [SIM] only. Probably lower priority than M3.

**M5. Not recommended: global GM-QAOA or Grover-threshold QAOA.**
- They carry proven at-most-quadratic limits, need multi-controlled phases (deep on heavy-hex), and lose numerically to structured mixers (2202.00648).
- A "threshold" cost (Th-QAOA) on top of the local mixers is cheap to try in [SIM] as a curiosity. No evidence suggests it scales better.

### Gaps
- No paper found with measured CZ counts for 3-qubit XY rings versus paths on IBM heavy-hex. The estimates above are mine and need transpiler confirmation.
- No gate-model QAOA noise comparison of domain-wall vs one-hot was found; the evidence is annealer-only.
- I did not read the exact warm-started XY-mixer formula or circuit cost in Bucher et al. 2026; the abstract gives none.
- Whether IBM Heron r2 (ibm_kingston) is heavy-hex, and whether dynamic circuits (mid-circuit measurement) are available on the Open Plan, was not verified this session.
- Not verified this session, cited from prior knowledge only:
  - Deterministic Dicke-state preparation (Bärtschi & Eidenbenz 2019, arXiv:1904.07358). It is irrelevant at register size 3 anyway.
  - Classic warm-start QAOA (Egger, Mareček, Woerner, Quantum 5, 479 (2021), arXiv:2009.10095).
  - Tate et al. warm-start custom mixers (arXiv:2112.11354).
  - SWAP-network routing for QAOA on heavy-hex (Weidenfeller et al., Quantum 6, 870 (2022), arXiv:2202.03459), which is relevant to M0.

---

## Q2. Parameter strategies beyond a linear ramp, and evidence of better depth scaling than local search on constrained problems

### Takeaway
Fixed or transferred schedules (LR-QAOA, extrapolated LR, INTERP) are the cheapest strategies and have the best published scaling evidence. Almost all of that evidence is for unconstrained problems: weighted MaxCut, LABS, random k-SAT. The one constrained case (portfolio, emulator, ≤ 28 qubits) is weak.

For constrained assignment, the strongest positive evidence found is for *recursive* QAOA on coloring (Bravyi et al.), not for deeper fixed-depth QAOA. Bravyi et al. found that fixed-depth QAOA barely beats random coloring.

Counterdiabatic (DC/BF-DCQO) claims exist, but the runtime-advantage claim has a published critique.

### Cited Findings

**Linear-Ramp QAOA**
- LR-QAOA (Montañez-Barrera & Michielsen, npj Quantum Inf 11, 131 (2025), DOI 10.1038/s41534-025-01082-1 — [arXiv:2405.09169](https://arxiv.org/abs/2405.09169); earlier versions were titled "Towards a universal QAOA protocol"):
  - Success probability scales as P(x*) ≈ 2^(−η(p)·N_q + C), with η(10) = 0.22 and η(100) = 0.05 for weighted MaxCut.
  - Simulations reached 42 qubits and p = 400; QPU runs reached 109 qubits, p = 100 and 21,200 CNOTs on IonQ, Quantinuum and IBM.
  - Per the abstract and search excerpt, the paper reports a time-to-solution scaling improvement over SA, Tabu and branch-and-bound for random weighted MaxCut, which is unconstrained.
- Extrapolating the two LR parameters from smaller to larger sizes was assessed on portfolio optimization, feature selection, clustering and weighted MaxCut with a noiseless emulator. "Superior scaling compared with the classical runtime" was reported only for portfolio optimization, up to 28 qubits, with no general advantage claimed. Dehn, Zaefferer, Hellstern, Jayadevan, Reiter, Wellens, PRA 113, 032413 (2026), DOI 10.1103/l5r4-zcqv — [APS](https://journals.aps.org/pra/abstract/10.1103/l5r4-zcqv). This DOI is *not* the LR-QAOA paper itself.
- LR-QAOA used as a QPU benchmark: 24 processors from 6 vendors, up to 156 qubits, 10,000 layers and about 10⁶ two-qubit gates. Montañez-Barrera, …, Bernal Neira (2025) — [arXiv:2502.06471](https://arxiv.org/abs/2502.06471)

**Parameter transfer and concentration**
- Heuristic initialization strategies (named INTERP/FOURIER in the paper, per prior knowledge) find quasi-optimal level-p parameters in time polynomial in p, versus 2^O(p) random restarts. Zhou, …, Lukin, PRX 10, 021067 (2020), DOI 10.1103/PhysRevX.10.021067 — [arXiv:1812.01041](https://arxiv.org/abs/1812.01041)
- Parameters optimized on a 6-node random graph transfer to 64-node graphs with under 1% loss in approximation ratio, explained by local graph properties. Galda, …, Safro — [arXiv:2106.07531](https://arxiv.org/abs/2106.07531)
- RQAOA is reported to be robust to transferred, fixed-angle parameters on binary paint shop, even after recursion breaks graph regularity. PRR, DOI 10.1103/xv79-w3rs — [APS](https://journals.aps.org/prresearch/pdf/10.1103/xv79-w3rs) **[title and authors not verified; claim from search excerpt]**
- A machine-learning donor-selection study transfers parameters from MaxCut to the constrained Maximum Independent Set problem — [arXiv:2504.10733](https://arxiv.org/abs/2504.10733) **[only title and search excerpt seen]**

**Counterdiabatic / digitized-counterdiabatic QAOA**
- DC-QAOA adds counterdiabatic-inspired terms to each layer. It beat standard QAOA on all cases studied (Ising models, classical optimization problems, the p-spin model). Chandarana, …, Chen, PRR 4, 013141 (2022), DOI 10.1103/PhysRevResearch.4.013141 — [arXiv:2107.02789](https://arxiv.org/abs/2107.02789)
- Higher-order counterdiabatic corrections converge faster on 1D MaxCut, and the number of free parameters needed is independent of the QAOA variant. Vizzuso, …, Lucignano, New J. Phys. 26, 013002 (2024), DOI 10.1088/1367-2630/ad1536 — [arXiv:2307.14079](https://arxiv.org/abs/2307.14079)
- Bias-field DCQO (Gomez Cadavid, …, Hegade, PRR 7, L022010 (2025), DOI 10.1103/PhysRevResearch.7.L022010 — [arXiv:2405.13898](https://arxiv.org/abs/2405.13898)):
  - It claims a polynomial scaling gain in ground-state success probability, up to two orders of magnitude, and a 1.3× better average approximation ratio than QAOA.
  - Experiments used 36 qubits on trapped ions and 100 qubits on heavy-hex hardware.
- BF-DCQO on IBM 156-qubit devices claimed time-to-approximate-solution in seconds, versus minutes for SA and CPLEX, on selected higher-order (HUBO) problems. Chandarana, …, Hegade (2025) — [arXiv:2505.08663](https://arxiv.org/abs/2505.08663). The critique "Recent quantum runtime (dis)advantages" (Tuziemski, …, Gardas; published as "Limits of quantum run-time advantage", Phys. Rev. Applied 25, 044084 (2026), DOI 10.1103/gpsf-pn1x — [arXiv:2510.06337](https://arxiv.org/abs/2510.06337)) argues:
  - The classical runtime was estimated from a single SA pass rather than measured.
  - The quantum runtime assumed 10⁴ circuit executions per second and ignored transpilation and programming overheads.
  - Under operationally grounded metrics, no runtime advantage is observed.

**ADAPT-QAOA**
- A problem-tailored adaptive ansatz built from an operator pool converged much faster than standard QAOA on MaxCut simulations, with fewer CNOTs and parameters (abstract, no factors given). Zhu, …, Economou — [arXiv:2005.10258](https://arxiv.org/abs/2005.10258). The journal version was not shown in the arXiv record. I found no ADAPT-QAOA study on one-hot/XY-constrained problems.

**Recursive QAOA (RQAOA)**
- Bravyi, Kliesch, Koenig, Tang:
  - Goemans–Williamson beats QAOA at any constant level on some MaxCut instances. Numerically, a non-local QAOA variant beat standard QAOA on frustrated Ising models on random 3-regular graphs (abstract). That this non-local variant is the one named RQAOA is from prior knowledge. PRL 125, 260505 (2020), DOI 10.1103/PhysRevLett.125.260505 — [arXiv:1910.08980](https://arxiv.org/abs/1910.08980)
  - For approximate graph coloring (Max-k-Cut with qutrits), standard QAOA at constant level p barely beats random coloring on most regular bipartite graphs. Simulated level-1 RQAOA on up to 300 qutrits often beat the best known SDP-rounding baseline on 3-colorable graphs. Quantum 6, 678 (2022), DOI 10.22331/q-2022-03-30-678 — [arXiv:2011.13420](https://arxiv.org/abs/2011.13420)
- RQAOA for interference-aware wireless channel allocation (Chen, …, Yamashiro (2026) — [arXiv:2602.07483](https://arxiv.org/abs/2602.07483)):
  - This is closest to the project's D2D setting.
  - On a simulated 4-user, 4-channel instance it returned feasible assignments and reached the global optimum.
  - No scaling was given, and the comparison was against coloring heuristics.

**Objectives: CVaR, Gibbs**
- Using CVaR_α instead of the mean as the training objective gave faster convergence to better solutions in simulation and on hardware. Barkoutsos, …, Woerner, Quantum 4, 256 (2020), DOI 10.22331/q-2020-04-20-256 — [arXiv:1907.04769](https://arxiv.org/abs/1907.04769)
- CVaR of *noisy* samples gives provable bounds on noise-free expectation values. The sampling overhead is tied to layer fidelity, with α = 1/√γ, and the method was checked on up to 127 qubits. Barron, …, Woerner, Nature Comput. Sci. (2024), DOI 10.1038/s43588-024-00709-1 — [arXiv:2312.00733](https://arxiv.org/abs/2312.00733). The extension with virtual channel purification is [arXiv:2501.18513](https://arxiv.org/abs/2501.18513) (only the search excerpt was seen).

**Depth scaling vs classical local search (the evidence that exists)**
- For random 8-SAT at threshold, QAOA's scaling matches WalkSATlm at about 14 layers and beats it at higher depth (abstract). Boulebnane & Montanaro — [arXiv:2208.06909](https://arxiv.org/abs/2208.06909). The problem is unconstrained (no hard constraints).
- On LABS, fixed-parameter QAOA scaled better than branch-and-bound in noiseless simulation up to 40 qubits. Combined with quantum minimum finding, it gave the best empirical scaling reported for LABS. Shaydulin, …, Pistoia, Sci. Adv. 10, eadm6761 (2024), DOI 10.1126/sciadv.adm6761 — [arXiv:2308.02342](https://arxiv.org/abs/2308.02342). LABS is also unconstrained.
- For 3-regular MaxCut, QAOA needs depth p > 11 to match classical solution quality at large N. At p ≤ 11 the required sample count grows exponentially with N. Lykov, …, Alexeev, npj Quantum Inf 9, 73 (2023), DOI 10.1038/s41534-023-00718-4 — [arXiv:2206.03579](https://arxiv.org/abs/2206.03579)

### Inferences
- **The published depth thresholds contrast with the project's numbers; they do not confirm them.**
  - Lykov et al. (p > 11, MaxCut quality) and Boulebnane & Montanaro (about 14 layers, 8-SAT scaling) report roughly *fixed* crossover depths on unconstrained problems. They measure different things.
  - The project's "layers to equal one 1-opt restart" grows from about 13 at 12 qubits to about 37 at 36 qubits, roughly one extra layer per qubit. That is a depth requirement that *grows* with N, not a fixed crossover.
  - Whether this growth is intrinsic to the constrained problem, or due to the schedule being tuned only at 12 qubits, is exactly what M6 and M7 test.
- Bravyi et al.'s coloring result (fixed-depth QAOA barely beats random) is the closest constrained-problem reference point. It concerns approximation ratio on regular graphs, not P(opt).
- No paper I found shows fixed-depth QAOA beating local search in scaling on a *constrained* assignment problem. The positive scaling claims are all unconstrained (MaxCut, LABS, k-SAT) or emulator-only portfolio up to 28 qubits.

**Method changes from Q2**

**M6. Fit the LR-QAOA scaling law to the project's own data.**
- Fit P(opt) ≈ 2^(−η(p)N + C) for N = 12…36 at several p. Fit the same form to 1-opt's per-restart success probability and to SA's.
- Expected effect: a single, comparable "exponent vs depth" plot. It is the cleanest way to state the "stuck" result honestly, and it is publishable as a negative or positive result.
- Cost: low. Test: [FREE]/[SIM].

**M7. Re-tune the LR schedule per size by extrapolation (Dehn et al. 2026) or INTERP (Zhou et al.).**
- Replace "chosen once on 12 qubits" with per-size LR parameters, extrapolated from N = 12, 16, 20 to 36.
- Expected effect: removes the confound that the schedule is mis-tuned at 36 qubits. It may reduce the layers needed at 36 qubits.
- Cost: low to medium. Test: [SIM].

**M8. Constraint-preserving RQAOA on one-hot registers.**
- Method: at each step, estimate ⟨n_{i,c}⟩ and the correlations between registers from QAOA at r = 1–2. Fix the most polarized pair to its channel (or fix the most correlated pair relation), remove that 3-qubit register, and recurse.
- Expected effect: the strongest published evidence for constrained coloring (Bravyi 2022). Each recursion step shrinks the circuit, which suits noisy hardware.
- Cost: medium. It needs many expectation-value estimates (r = 1–2, small circuits).
- Test: [SIM]: compare approximation ratio and P(opt) vs N with plain QAOA, 1-opt and SA. [QPU] only for the first recursion step, if at all.

**M9. CVaR_α training objective.**
- Expected effect: for sampling the optimum, CVaR training shifts probability mass toward low-energy tails. This usually raises P(opt) at fixed depth (Barkoutsos 2020).
- Cost: low. Test: [SIM]: retrain at α ∈ {0.05, 0.1, 0.25} and compare P(opt) with energy-trained parameters. [FREE]: compute CVaR of the existing hardware samples.

**M10. Counterdiabatic-style extra generator per layer.**
- Method: add one extra parameterized, Hamming-weight-preserving generator per layer, for example Givens/(XY−YX) rotations inside each register or a register-local "bias field" à la BF-DCQO.
- Expected effect: unknown for XY-constrained ansätze. I found no paper on DC terms that preserve one-hot constraints.
- Cost: medium. Test: [SIM]. This is speculative and novel; it suits a short exploratory section only.

**M11. ADAPT-QAOA with a constraint-preserving operator pool.**
- Operator pool: per-register XY on each edge, Givens rotations, and inter-register XY between same-channel qubits.
- Expected effect: shorter circuits for the same P(opt) (Zhu et al., MaxCut evidence only).
- Cost: high (gradient evaluations per pool element). Test: [SIM] only. It is lower priority within one semester.

### Gaps
- No paper found that tests LR-QAOA or its extrapolation with XY/one-hot mixers. All LR-QAOA evidence is with X mixers on unconstrained or penalty QUBOs.
- No ADAPT-QAOA or DC-QAOA study on one-hot-constrained problems was found.
- No independent reproduction of the LR-QAOA TTS scaling advantage was found. Dehn et al. 2026 is a related follow-up, not a reproduction.
- The Gibbs objective (Li et al., PRR 2, 023074 (2020), arXiv:1909.07621) was not verified this session. It is cited from prior knowledge only.

---

## Q3. QAOA vs classical local search / time-to-solution on constrained assignment problems, and how to make a fair comparison

### Takeaway
Among the papers found, none shows QAOA beating well-tuned local search or SA on constrained assignment (coloring, Max-k-Cut, scheduling, cardinality-constrained portfolio) at accessible sizes. The best constrained results found are RQAOA on coloring (simulated) and QeMCMC on MIS (IBM hardware). In the MIS case CPLEX still solves the instances easily.

There is a recognised set of fair-benchmarking rules, published in 2024–2026:
- end-to-end wall-clock time-to-solution, or time-to-target, at a fixed success probability;
- tuning effort included or equalized;
- the same instances and best-known solutions for all solvers;
- distributions rather than single numbers;
- state-of-the-art classical baselines.

### Cited Findings
- **Constrained coloring:** constant-depth QAOA barely beats random coloring on most regular bipartite graphs, while level-1 RQAOA with up to 300 qutrits often beats SDP-rounding. Bravyi et al., Quantum 6, 678 (2022) — [arXiv:2011.13420](https://arxiv.org/abs/2011.13420)
- **Constrained MIS on IBM hardware:** QeMCMC with warm starts and parallel tempering recovered global optima for MIS instances with up to 117 variables on 117 IBM qubits. Scaling looked more favorable than the classical MCMC methods tested, but CPLEX solves these instances efficiently. Marshall, Egger, Garn, Schiavello, Brandhofer, Zoufal, Woerner (2026) — [arXiv:2602.06171](https://arxiv.org/abs/2602.06171)
- **GTSP:** quantum solvers were competitive only on small graphs, with rising runtimes and falling feasibility as size grew — [arXiv:2604.25531](https://arxiv.org/abs/2604.25531)
- **Portfolio (constrained):**
  - Alignment of initial state and mixer helps with XY mixers on 32 trapped-ion qubits, but the paper made no classical-advantage claim — [arXiv:2305.03857](https://arxiv.org/abs/2305.03857)
  - The extrapolated-LR emulator study claims superior scaling only up to 28 qubits — [PRA 113, 032413](https://journals.aps.org/pra/abstract/10.1103/l5r4-zcqv)
- **Wireless channel allocation:** RQAOA solved a 4-user, 4-channel simulated instance, with no scaling study — [arXiv:2602.07483](https://arxiv.org/abs/2602.07483)
- **Unconstrained reference points for depth-scaling claims:** 8-SAT (about 14 layers to match WalkSATlm, [arXiv:2208.06909](https://arxiv.org/abs/2208.06909)); LABS ([arXiv:2308.02342](https://arxiv.org/abs/2308.02342)); MaxCut needing p > 11 ([arXiv:2206.03579](https://arxiv.org/abs/2206.03579)); weighted MaxCut LR-QAOA TTS ([arXiv:2405.09169](https://arxiv.org/abs/2405.09169))
- **Runtime-advantage claims are fragile to accounting:** the BF-DCQO advantage disappears under operationally grounded runtime definitions — [arXiv:2510.06337](https://arxiv.org/abs/2510.06337), vs [arXiv:2505.08663](https://arxiv.org/abs/2505.08663)

**Fair-comparison methodology**
- Four guideline steps for robust quantum-vs-classical optimization benchmarks, demonstrated on Max-Cut and TSP. Compare against state-of-the-art classical methods, both exact (branch-and-cut) and heuristic. Use a figure of merit that captures the runtime/quality trade-off, such as time-to-solution or best solution within a time limit. Bucher, …, Linnhoff-Popien (2024) — [arXiv:2405.07624](https://arxiv.org/abs/2405.07624)
- Call for community-agreed, problem-centric benchmarks with direct runtime and solution-quality comparison. Abbas, …, Zoufal, Nat. Rev. Phys. (2024), DOI 10.1038/s42254-024-00770-9 — [arXiv:2312.02279](https://arxiv.org/abs/2312.02279)
- The Quantum Optimization Benchmarking Library offers ten problem classes, from fewer than 100 to about 100,000 variables, with public best-known solutions. Koch, …, Zoufal, Nat. Comput. Sci. 6, 653–671 (2026), DOI 10.1038/s43588-026-00991-1 — [arXiv:2504.03832](https://arxiv.org/abs/2504.03832)
- Four guidelines against misleading quantum performance claims. Per the search excerpt, papers often omit parameter-finding time, which can dominate total circuit time. McGeoch (2024) — [arXiv:2411.08860](https://arxiv.org/abs/2411.08860)
- Benchmarking principles, per the search excerpt: measure end-to-end wall-clock time; include or equalize tuning effort; report time-vs-quality curves and solution distributions — [arXiv:2512.07915](https://arxiv.org/abs/2512.07915) **[title and authors not verified; Maastricht University affiliation seen in search]**

### Inferences

**M12. Adopt TTS₉₉ with an explicit cost model for every solver.**
- Definition: TTS₉₉ = t_run · ln(0.01)/ln(1 − p_succ). This is the standard form; the cited guideline papers recommend TTS as a figure of merit.
  - For QAOA, t_run is the per-shot time. Report it two ways: as an *idealized* per-shot cost, and with measured end-to-end time including transpilation, queue-free execution and parameter setting.
  - For 1-opt local search, t_run is the time per restart; for SA, the time per run.
  - For each solver, use p_succ = P(optimum) per shot or restart.
- Also report the "layers per equivalent 1-opt restart" metric the project already has, because it is hardware-independent.
- Equalize tuning: the time spent choosing the LR schedule counts against QAOA, as does SA temperature tuning against SA.
- Cost: low. Test: [FREE].

**M13. Report scaling exponents, not single-size ratios.**
- Plot log₂ TTS (or −log₂ P(opt)) against N for 12…36 qubits for QAOA at several fixed p, LR-QAOA with re-tuned schedules, 1-opt, SA, and uniform sampling over the feasible set.
- This is the form used in LR-QAOA, LABS and SAT papers, so the project's results become directly comparable to them.
- Cost: low. Test: [FREE]/[SIM].

**M14. Add the right baselines.**
- (i) Uniform sampling over the one-hot-feasible set, a "random feasible" baseline that is the natural reference for the constraint-preserving method.
- (ii) Uniform random bitstrings followed by the same greedy repair and 1-opt descent used on QAOA samples. This is the Q-CTRL "local solver" baseline, see Q4.
- (iii) Exact enumeration or a MILP solver, for ground truth and wall-clock reference.
- Worked arithmetic from the stated hardware numbers: P(opt) ≈ 4–5% with 36–38% feasible gives P(opt | feasible) ≈ 11–14%. If all 3⁴ = 81 one-hot strings are feasible and the optimum is unique, uniform feasible sampling gives 1.2%. Which baseline the 6.25% figure refers to should be stated explicitly in the write-up.
- Cost: low. Test: [FREE].

**Framing**
- The realistic, defensible thesis claim is "conditions under which QAOA samples reduce the classical work of local search", not "QAOA beats SA". At 12–36 qubits SA solves everything, so no advantage claim can be fair at these sizes.

### Gaps
- I found no paper with a TTS-scaling comparison of QAOA vs local search on graph coloring, scheduling or cardinality-constrained portfolio problems on hardware.
- No benchmark specific to D2D or wireless channel assignment was found beyond the 4×4 RQAOA simulation.
- The classic TTS / quantum-speedup definition paper (Rønnow et al. 2014, "Defining and detecting quantum speedup", Science, arXiv:1401.2910) was not verified this session. It is cited from prior knowledge only.

---

## Q4. Hybrid ideas that use QAOA as a component (MCMC proposal, warm start for local search, sampler plus post-processing), and which could make a small noisy device measurably useful

### Takeaway
The 100+-qubit hardware demonstrations found here (2023–2026) all rely on classical post-processing of QAOA-like samples: greedy bit-flip descent, repair of infeasible samples, or MCMC acceptance. The honest test is always "quantum samples + post-processing" against "random samples + the same post-processing". Q-CTRL report (per search excerpt) that without their integrated error suppression, large-scale hardware output is indistinguishable from random.

For this project, the cheapest high-value experiments use the *existing* hardware shots:
- feasibility repair plus 1-opt descent vs a random-start baseline;
- CVaR of the noisy samples;
- using the hardware samples as an MCMC proposal or warm start.

Quantum-enhanced MCMC is the most principled "small device as a component" idea and has an IBM-hardware constrained-problem precedent (MIS, 2026). Its advantage at small sizes can, however, be reproduced classically.

### Cited Findings

**Sampler plus post-processing**
- Q-CTRL's error-suppressed pipeline (Sachdeva, …, Baum, New J. Phys., DOI 10.1088/1367-2630/ae7150 — [arXiv:2406.01743](https://arxiv.org/abs/2406.01743)):
  - Hardware samples get an O(n) greedy bit-flip post-processing pass to the nearest local minimum.
  - The "local solver" baseline applies the same greedy pass to uniformly random bitstrings.
  - Per the search excerpt, the authors state that without their integrated error suppression, standard circuit execution at scale produces output indistinguishable from random sampling.
  - Reported results on IBM: 100% approximation ratio for 3-regular MaxCut up to 156 nodes, and at least 99.5% on 127- and 156-qubit spin glasses.
- IWS-QAOA on ibm_boston used greedy steepest-descent post-processing to repair noise-induced infeasible samples for one-hot constraints, and found optimal solutions at 144 qubits — [arXiv:2604.02083](https://arxiv.org/abs/2604.02083)
- An iterative quantum-enhanced greedy solver, run on up to 72 qubits for Sherrington–Kirkpatrick spin glasses, consistently beat its classical greedy counterpart (abstract). The mechanism, QAOA-derived information steering the greedy choices, is from prior knowledge and was not checked. Dupont, …, Reagor, Sci. Adv. 9 (2023), DOI 10.1126/sciadv.adi0487 — [arXiv:2303.05509](https://arxiv.org/abs/2303.05509)
- CVaR of noisy samples bounds noise-free expectation values. The sampling overhead is tied to layer fidelity, which makes noisy-sample CVaR a principled hardware metric. Checked on up to 127 qubits — [arXiv:2312.00733](https://arxiv.org/abs/2312.00733)
- Mid-circuit one-hot projection without ancillas, demonstrated on QAOA, mitigates errors by discarding leakage out of the subspace during the circuit rather than only at the end — [arXiv:2108.10927](https://arxiv.org/abs/2108.10927)

**QAOA as an MCMC proposal**
- In quantum-enhanced MCMC (Layden, …, Sheldon, Nature 619, 282–287 (2023), DOI 10.1038/s41586-023-06095-4 — [arXiv:2203.12497](https://arxiv.org/abs/2203.12497)), a quantum processor proposes moves and a classical Metropolis–Hastings step accepts them. Sampling Ising Boltzmann distributions converged in fewer iterations than common classical MCMC alternatives, in simulation and on hardware. The commonly quoted "cubic to quartic" empirical gap speedup is **[not verified this session]**; the abstract retrieved gave no exponent.
- QAOA-MC (Nakano, Hakoshima, Mitarai, Fujii, PRR 6, 033105 (2024), DOI 10.1103/PhysRevResearch.6.033105 — [arXiv:2305.08789](https://arxiv.org/abs/2305.08789)) uses fixed-depth QAOA-type circuits as QeMCMC proposals, with parameter tuning. The authors claim a quadratic speedup in convergence.
- "From quantum-enhanced to quantum-inspired Monte Carlo" (Christmann, …, Mazzola, PRA 111, 042615 (2025), DOI 10.1103/PhysRevA.111.042615 — [arXiv:2411.17821](https://arxiv.org/abs/2411.17821)) studies the optimal mixing strength and how total evolution time scales with size. Classical tensor-network simulations of the proposal, even unconverged, may keep a scaling advantage over standard classical samplers. Implication: a small-size QeMCMC advantage need not require a quantum device.
- QeMCMC combined with warm-starting and parallel tempering for combinatorial optimization recovered MIS global optima up to 117 variables on 117 IBM qubits, with an indication of better scaling than the classical MCMC tested. CPLEX solves these instances efficiently — [arXiv:2602.06171](https://arxiv.org/abs/2602.06171)

**Related hybrids**
- RQAOA uses QAOA only to decide which variable or correlation to fix next, followed by classical reduction ([arXiv:2011.13420](https://arxiv.org/abs/2011.13420); wireless: [arXiv:2602.07483](https://arxiv.org/abs/2602.07483)).

### Inferences

**Prioritized semester plan.** The order is by value per effort under about 250 s of QPU time.

**M15 [FREE, do first]. "QAOA samples + repair + 1-opt" vs "random samples + repair + 1-opt" on the existing ibm_kingston shots.**
- Repair: map each infeasible register to the nearest one-hot string by the cheapest cost increase (Bucher IWS-style greedy repair).
- Then run 1-opt descent per sample. Measure P(opt after descent), mean descent steps, and the distribution of local minima reached.
- Run the identical pipeline on the same number of uniform random strings, and on uniform-feasible strings.
- Also apply it to the penalty-QAOA samples.
- Expected: if hardware samples land in better basins than random ones, this is the first *measurable* usefulness of the device. If not, the project gets a clean negative result matching Q-CTRL's warning.

**M16 [FREE]. CVaR_α of the hardware samples vs α, against ideal-simulation CVaR.**
- Use Barron et al.'s layer-fidelity link to estimate how many shots would be needed to recover ideal-level information. This converts "below the 6.25% baseline" into a noise-budget statement.

**M17 [SIM, then optionally QPU]. QAOA as a QeMCMC proposal (QAOA-MC / Layden) for the D2D cost at low temperature, or with parallel tempering for optimization (Marshall et al. 2026).**
- The proposal is a short constraint-preserving circuit (r = 1–2) started from the current state, which is a computational basis state.
- In *ideal* simulation the proposal stays in the one-hot subspace. On hardware, noise leaks out of it, so infeasible proposals must simply be rejected (or repaired, which changes the proposal kernel).
- Plain Metropolis acceptance, min(1, e^{−βΔE}), is correct only for a *symmetric* proposal, q(x→y) = q(y→x).
  - A generic QAOA layer sequence is not symmetric by default. Christmann et al. test a "symmetric QAOA circuit" (search excerpt). That Layden et al. rely on a symmetric (Uᵀ = U) evolution is from prior knowledge.
  - Construct the circuit so that U is symmetric (Uᵀ = U), or use full Metropolis–Hastings with estimated q, which is impractical. My own suggestion for the first option is a palindromic layer order with real-symmetric generators; check it numerically.
  - Device noise breaks the symmetry anyway. On hardware the chain is therefore only approximately correct for sampling. For *optimization* this does not matter: judge it by hitting time of the optimum, not by stationarity.
- In simulation, compare hitting time of the optimum (or spectral gap for N ≤ 12, 3^4–3^6 states) against:
  - local single-register moves;
  - uniform-feasible proposals;
  - the classical "quantum-inspired" proposal of Christmann et al.
- Expected: noise mainly degrades proposal quality, while the accept/reject step still filters bad moves. This makes it among the more noise-tolerant uses of the device, but only for the optimization use case.
- Cost: medium. QPU use is about one short circuit per MCMC step, so only a few dozen steps fit the budget. Use the device for a proof-of-concept chain, not for scaling.

**M18 [SIM]. QAOA warm start for local search, or local search warm start for QAOA.**
- Two routes: the IWS-QAOA loop of M2 (classical solution, biased XY mixer, samples, re-bias), or the reverse, QAOA samples seeding SA or Tabu.
- Measure total TTS including both parts (M12).

**M19 [QPU, the single best use of the remaining ~250 s].**
- One batch at 12 qubits with:
  - (a) the cheapest mixer from M1 at r = 1, 2, 3;
  - (b) optionally a warm-start (M2) circuit at r = 1;
  - each followed by M15 post-processing and compared with the old 393-CZ data.
- Turning on dynamical decoupling or twirling is a separate knob. I found no source in this session quantifying its effect on P(opt) for sampling tasks.
- Rough QPU time per job should be checked in the IBM dashboard before submitting. I could not verify per-shot timings.

**M20 [SIM, optional]. Mid-circuit one-hot post-selection (Botelho et al.).**
- Only if Open Plan dynamic circuits are available; not verified. Otherwise, end-of-circuit post-selection is already being done.

**Which hybrid could make the small device measurably useful?**
- **M15 and M17 have the clearest measurable criterion:** fewer local-search steps per optimum found than with random starts, and fewer MCMC steps to hit the optimum than with classical proposals. Both use acceptance or descent steps that tolerate noise.
- **Pure sampling (raw P(opt)) is unlikely to beat trivial baselines** at 393 CZ on current hardware.

### Gaps
- No paper found applying QeMCMC with *XY/one-hot-constrained* proposals; Marshall et al. 2026 use MIS, and I did not read how they handle independence constraints.
- No published "QAOA samples + local search vs random + local search" result exists for one-hot assignment problems.
- The Layden et al. speedup exponent and the Q-CTRL "indistinguishable from random" wording were not checked in full text.
- Per-shot QPU timing on ibm_kingston under the Open Plan was not verified.
