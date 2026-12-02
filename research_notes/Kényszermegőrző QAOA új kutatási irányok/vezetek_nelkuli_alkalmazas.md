# Wireless resource allocation and quantum / quantum-inspired optimization: application-side map for a small D2D QAOA project

Tags used on every finding: **[F]** = fetched this session from the primary page (full text, or the arXiv/publisher abstract page where noted); **[S]** = only seen in a search-result snippet, so details are unverified. Dates are relative to late 2026; many 26xx arXiv IDs are 2026 preprints and not yet peer reviewed.

## 1. Recent (2022–2026) quantum / quantum-inspired work on wireless problems: sizes, formulations, baselines, claims, credibility

### Takeaway
Almost all wireless QUBO/QAOA papers use toy instances (QAOA: 16–24 qubits, simulated) or QA instances of a few hundred variables, with weak or default-tuned classical baselines. The anchor D2D paper itself found that plain tabu beat the D-Wave QPU. The most mature and credible line is MIMO detection (Kim/Venturelli/Jamieson: QuAMax, IoT-ResQ, X-ResQ). Even there, the authors' own classical implementation of the same reverse-annealing algorithm also wins, so the gain is algorithmic and not evidence of a quantum advantage. Closest to the student's project are two 2026 papers on constraint-preserving QAOA for channel allocation (Dicke/XY mixer, and RQAOA). Both are tiny and simulation-only.

### Cited Findings

**Anchor paper (Budapest group): read in full [F]**
- Title "Experiments with QUBO on D-Wave", by V. Nemkin, Q. Alghazali, T. Cinkler, K. Friedl and L. Kabódi (BME). The PDF prints no venue or DOI. Its references were accessed 17 Feb 2025, so it dates to about 2025. Venue and DOI are unverified. — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
- A search-engine summary claimed the D-Wave solver was as competitive as the classical tools. The actual abstract says the opposite: with default settings, the freely available quantum solver was less competitive than D-Wave's classical tools on the test instances. — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
- **Model.** The full ILP has n regular users, m channels and p D2D pairs, with variables x_{i,j}, y_{k,j} and refusal variables z_k. The constraint z_k + Σ_j y_{k,j} = 1 lets a pair be refused, at cost γ_k. Constraints enter as squared penalties weighted λ1 and λ2. The experiments drop the regular users and keep only y, z, β and γ, which gives p·(m+1) binary variables. — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
- **Generator.** Each pair is placed at one random point in a 500 m × 500 m square. Transmit power is uniform in 1–10 W. Rayleigh fading uses scale 1, clipped to [0, 1000], and the path-loss exponent is α = 3.5. The interference cost is β_{k,ℓ,j} = P_k (f_k)² / d_{k,ℓ}^α, where f_k is the fading of pair k, so β does **not** actually depend on the channel j. The refusal cost γ_k is fixed at 2× the upper bound on β. — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
- **Coefficient ranges.** β spans 10⁻⁹ to 10⁻⁵, γ_k ≈ 0.002127 for every pair, and λ2 = 16. There is one instance for each (p, m) with p, m ∈ {1,…,19}. — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
- **Solvers.** The paper compares dimod ExactSolver, TabuSampler and DWaveSampler on Advantage system4.1 (5760 qubits, Pegasus P16), all with default settings. Tabu ran 100 times at the default 20 ms timeout, about 2.1 s in total. The QPU used 20 µs anneals and about 15.76 ms of programming time. Minor embedding with minorminer took far longer than QPU time, which the authors single out as a major weakness of the annealing approach. — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
- **Results.**
  - m = 1: Tabu is optimal up to p = 16. At p = 17 and 18 (about 34–36 variables) default tabu is **not** optimal, refusing exactly one pair, and at p = 19 it is optimal again. The QPU is optimal only up to p = 6, and from p = 7 it refuses pairs unnecessarily. Neither solver violated constraints at m = 1.
  - m = 19: the optimum is the trivial value 0. Tabu finds it, while the QPU violates one-hot constraints on larger instances.
  - m = 10: Tabu spreads pairs evenly up to p = 17. At p = 18–19 its allocations are uneven, and the authors note they could be distributed better, so these are likely suboptimal. The QPU violates constraints and leaves some channels unused and others overused.
  - Default timings gave Tabu about 10× more time than the QPU. — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
- **Quantization experiment.** β was mapped to the integers 1–5 and γ set to 15, with λ2 = 16, because the QPU has about 4-bit precision. Tabu still won on the larger cases, and the QPU still violated constraints at m = 10 and m = 19. The authors conclude that with the limited resolution of current annealers, penalty weights cannot be made large enough to rule out infeasible solutions. They also note that D-Wave discontinued free access and their Quantum LaunchPad application was rejected. — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
- The paper's realistic-model reference is Alghazali, (Al-Amaireh), Cinkler, "Graph Coloring and User Clustering-Based Resource Allocation for Device-to-Device Communication in 5G Networks", IEEE ICECET 2025, DOI 10.1109/ICECET63943.2025.11472411. Only the Crossref record was seen, not the content. — [Crossref](https://api.crossref.org/works/10.1109%2FICECET63943.2025.11472411) [S]

**Channel assignment, D2D and link scheduling**
- Chen, Matsuyama, Huang, Yamashiro, "Recursive QAOA for Interference-Aware Resource Allocation in Wireless Networks", arXiv:2602.07483 (Feb 2026).
  - Formulation: channel assignment as a QUBO/Ising model. One-hot constraints are enforced by quadratic penalties, with constraint-preserving mixers mentioned as an option.
  - Scale: simulated instances of modest size. The only named example is 4 users × 4 channels, about 16 binary variables.
  - Claims: feasible assignments, and the global optimum on the 4×4 case. The abstract names no classical baseline. — [arXiv abs](https://arxiv.org/abs/2602.07483) [F, abstract]
- Min, Seo, Heo, "Subspace-Confined QAOA with Generalized Dicke States for Multi-Channel Allocation in 5G CBRS Networks", arXiv:2601.16396, Scientific Reports (2026).
  - Method: each node's channel register starts in a generalized Dicke state and evolves under an intra-register XY mixer, which confines the state to Hamming-weight (k-hot) subspaces (a Johnson-graph structure).
  - Scale: an 8-node interference graph with 24 qubits, for which 2,916 of the 2²⁴ configurations are feasible. Simulation only, with depolarizing noise.
  - Baselines and claims: penalty QAOA and a greedy heuristic. The method is claimed to beat both on feasibility and to reach near-optimal conflict levels. No numbers in the abstract. — [arXiv abs](https://arxiv.org/abs/2601.16396) [F, abstract]
- Sano, Norimoto, Ishikawa, "Qubit Reduction and Quantum Speedup for Wireless Channel Assignment Problem", IEEE TQE 2023, DOI 10.1109/TQE.2023.3293452, arXiv:2208.05181. The method replaces one-hot (quadratic) encoding of the channel index with ascending or descending **binary** encoding. This turns the problem into a **HUBO**, solved with Grover adaptive search. It cuts qubits and query complexity at the cost of more gates, and the descending encoding reduces the gate count. — [arXiv abs](https://arxiv.org/abs/2208.05181) [F, abstract]
- Wang, Chen, Jonckheere, "Quantum versus simulated annealing in wireless interference network optimization", Sci. Rep. 6:25797 (2016), DOI 10.1038/srep25797. Seminal, pre-2022.
  - Formulation: link scheduling under a K-hop interference model, mapped to weighted maximum independent set (WMIS) on the conflict graph and then to a QUBO.
  - Hardware and scale: D-Wave Two (Chimera). Instances of 15 nodes (31 QUBO variables, 164 physical qubits) and 20 nodes (57 variables, 405 physical qubits).
  - "Gap expansion" (scaling up the penalty) cut violations by 89% for QA and 67.5% for SA.
  - Afterwards QA had 13 of 120 slots violating and 0.8129 mean optimality, against 31 violating slots and 0.9935 optimality for SA.
  - The authors say their data are too limited to claim a general, sizeable QA advantage, and that the SA comparison may be unfair. — [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC4867427/) [F]
- Kwok & Pudenz, "Graph Coloring with Quantum Annealing", arXiv:2012.04470. A D-Wave 2X served as the independent-set sampler inside a hybrid coloring heuristic on small, hard random graphs, with limited quantum advantage. — [arXiv](https://arxiv.org/abs/2012.04470) [S]
- Jeong, Do, Pham, Hwang et al., "Quantum-Annealing-Based Sum Rate Maximization for Multi-UAV-Aided Wireless Networks", arXiv:2502.17916, IEEE IoT-J 2025, DOI 10.1109/JIOT.2025.3546645. The paper jointly optimizes clustering, sub-channel and power, with the clustering step cast as a QUBO. A third-party review reports comparisons against steepest descent and SA. — [arXiv](https://arxiv.org/abs/2502.17916) [S]
- "Open RAN Slicing with Quantum Optimization", arXiv:2502.00142. Seen by title only. — [arXiv](https://arxiv.org/html/2502.00142v1) [S]
- A quantum GNN (a variational circuit, not QAOA) for D2D power control, arXiv:2511.15246 (Nov 2025). It claims to match classical performance with fewer parameters. — [arXiv](https://arxiv.org/abs/2511.15246v2) [S]

**Cell-free massive MIMO (association, power, pilots)**
- Tung, Giang, Cong, Duc, Viet, Trinh Van Chien, Hanzo, "Quantum Annealing for Resource Allocation in Next-Generation Wireless Communication Networks: A QUBO Modeling Guide", arXiv:2610.14126 (Oct 2026), accepted to OJ-COMS.
  - Coverage: toy fractional-SINR allocation, scheduling in space-air-ground integrated networks (SAGIN), and a case study of cell-free max-min uplink power control.
  - Contribution: a QUBO Compatibility Index, which the authors present as a readiness diagnostic and explicitly not as a predictor of runtime or solution quality.
  - It stresses formulation, encoding, embedding and fair benchmarking. The abstract names neither the hardware nor the baselines. — [arXiv abs](https://arxiv.org/abs/2610.14126) [F, abstract]
- An Aalto MSc thesis (2025), "QUBO-based uplink power control in CF-mMIMO". It discretizes power levels, targets max-min SINR, and compares against brute force and greedy, claiming near-optimal fairness. — [Aalto](https://aaltodoc.aalto.fi/items/d9c571b7-c5f3-4879-b38a-f6d056feec68) [S]
- "QAOA-Based Pilot Assignment for Cell-Free Massive MIMO Systems", arXiv:2609.23657. A constraint-aware QAOA with a weighted pilot-sharing cost. — [arXiv](https://arxiv.org/pdf/2609.23657) [S]
- No QA or QAOA paper on cell-free *user association* was found. Classical association uses the Hungarian algorithm (D'Andrea & Larsson, arXiv:2103.05321). — [arXiv](https://arxiv.org/pdf/2103.05321) [S]

**NOMA**
- Otsuka, Li, Takesue, Inaba, Aihara, Hasegawa, "High-Speed Resource Allocation Algorithm Using a Coherent Ising Machine for NOMA Systems", arXiv:2212.01578.
  - Method: channel allocation on a *simulated* CIM.
  - Baselines: SA, a conventional NOMA pairing scheme, deep Q-learning, and exhaustive search.
  - Claims millisecond-scale run times and better solutions. The abstract gives no sizes. — [arXiv abs](https://arxiv.org/abs/2212.01578) [F, abstract]
- No QUBO for NOMA *user pairing* run on a quantum annealer was found. Related work:
  - QUBO for NOMA maximum-likelihood decoding (Gabdulsattarov et al., arXiv:2301.03872) — [arXiv](https://arxiv.org/pdf/2301.03872) [S]
  - Ising/MAP active-user detection with a custom anneal schedule (Piron & Goursaud, arXiv:2407.21547) — [arXiv](https://www.arxiv.org/abs/2407.21547) [S]
  - A quantum-inspired evolutionary algorithm for pairing (ICT Express 2022) — [DOAJ](https://doaj.org/article/abe649e3f7364894b478c40d1c252872) [S]

**MIMO detection (most mature line)**
- QuAMax: Kim, Venturelli, Jamieson, SIGCOMM 2019, DOI 10.1145/3341302.3342072, arXiv:2001.04014. D-Wave 2000Q (2,031 qubits). 48×48 BPSK at 20 dB SNR in about 10 µs of compute, with BER 10⁻⁶ and FER 10⁻⁴ (1,500-byte frames), on real and synthetic traces. — [arXiv abs](https://arxiv.org/abs/2001.04014) [F, abstract]
- IoT-ResQ: Kim, Venturelli, Kaewell, Jamieson, "Warm-started quantum sphere decoding via reverse annealing for massive IoT connectivity", MobiCom 2022, DOI 10.1145/3495243.3560516.
  - Reverse annealing starts from a classical candidate state.
  - Scale: 48 active devices with QPSK, about 140 µs of compute.
  - Claims 2–3 orders of magnitude lower BER at 9 dB and more than 2× packet success. The abstract does not name the baselines. — [Princeton](https://collaborate.princeton.edu/en/publications/warm-started-quantum-sphere-decoding-via-reverse-annealing-for-ma/) [F, abstract]
- X-ResQ: Kim, Singh, Venturelli, Kaewell, Jamieson, arXiv:2402.18778 (2024, no venue listed).
  - Method: multi-seed parallel reverse annealing.
  - Scale: 4×6 16-QAM, 240 qubits, 220 µs, reaching over 10 bits/s/Hz with 2.5–5× gains.
  - The authors' **non-quantum digital implementation** of X-ResQ also clearly outperforms the other detectors, including a classically implemented reverse-annealing detector. They suggest it could scale to 1024×1024. — [arXiv abs](https://arxiv.org/abs/2402.18778) [F, abstract]
- Kim, Kasi, Lott, Venturelli, Kaewell, Jamieson, "Heuristic Quantum Optimization for 6G Wireless Communications", IEEE Network 35(4):8–15 (2021), DOI 10.1109/MNET.012.2000770. A NISQ-era position paper. — [Princeton](https://collaborate.princeton.edu/en/publications/heuristic-quantum-optimization-for-6g-wireless-communications/) [F, abstract]
- Kasi, Warburton, Kaewell, Jamieson, "A Cost and Power Feasibility Analysis of Quantum Annealing for NextG Cellular Wireless Networks", IEEE TQE 2023, arXiv:2109.01465.
  - The journal version projects that 2.68 M qubits at 82.32 µs latency would match CMOS spectral efficiency while saving 41 kW (45%).
  - The figures differ between versions.
  - The authors acknowledge that practical deployment is decades away. — [arXiv](https://arxiv.org/abs/2109.01465) [S]
- Simulated bifurcation for ML-MIMO detection:
  - Zhang & Zheng (Huawei), arXiv:2210.14660: SB beats the CIM approach and MMSE — [arXiv](https://arxiv.org/pdf/2210.14660) [S]
  - Takabe, deep-unfolded SB, arXiv:2306.16264: plain SB shows an error floor at high SNR — [arXiv](https://arxiv.org/abs/2306.16264v1) [S]
  - Ising machines for extremely-large MIMO (p-bit and oscillator machines against MMSE), arXiv:2605.07884 — [arXiv](https://arxiv.org/pdf/2605.07884v2) [S]
- QAOA for MIMO:
  - Cui, Xiong, Ng, Hanzo (2021), theory and simulation, arXiv:2107.05020 — [arXiv](https://arxiv.org/pdf/2107.05020) [S]
  - Gulbahar, recursive/majority-vote QAOA on IBM hardware: 127-qubit Eagle (n = 17–64) and 156-qubit Heron runs in 2025–26 — [IEEE DataPort](https://ieee-dataport.org/documents/large-scale-mimo-detection-experiments-recursive-repetitive-mitigation-qaoa-noisy-quantum) [S]
  - Warm-start QAOA for QAM detection on IBM Fez, arXiv:2604.18479 — [arXiv](https://arxiv.org/pdf/2604.18479) [S]
  - Block-QAOA with parameter transfer, simulator only, arXiv:2603.14042 — [arXiv](https://arxiv.org/abs/2603.14042) [S]
- HUBO MIMO formulations:
  - Real-valued HUBO with Grover search, arXiv:2205.15478 — [arXiv](https://arxiv.org/pdf/2205.15478) [S]
  - HOPbit (Gray-coded HUBO solved with p-bits, avoiding auxiliary variables), arXiv:2502.17241 — [arXiv](https://arxiv.org/html/2502.17241v1) [S]

**Satellite**
- Dinh et al., "Efficient Hamiltonian Reduction for Quantum Annealing on SatCom Beam Placement Problem", arXiv:2210.06042 (ICC 2023, IEEE IoT-J 2024). Beam placement is formulated as clique cover. The authors claim D-Wave Advantage beats a classical counterpart with their reduced Hamiltonians. — [arXiv](https://arxiv.org/pdf/2210.06042) [S]
- Yan, Stenger, Gunlycke, multi-beam time-frequency slot assignment (MB-TFSA) as a QUBO, with a per-slot RF power budget, arXiv:2603.00701 (2026). — [arXiv](https://arxiv.org/abs/2603.00701) [S]
- A satellite constellation (observation) scheduling QUBO on D-Wave, claiming gains over SA and tabu (Springer, DOI 10.1007/s42979-025-04252-2; the journal name is inferred from the DOI prefix and not verified). — [Springer](https://link.springer.com/article/10.1007/s42979-025-04252-2) [S]

**Surveys and tutorials**
- Botsinis, Alanis, Babar, Nguyen, Chandra, Ng, Hanzo, "Quantum Search Algorithms for Wireless Communications", IEEE COMST 21(2):1209–1242 (2019), DOI 10.1109/COMST.2018.2882385. Grover-type, fault-tolerant algorithms. — [Southampton](https://eprints.soton.ac.uk/426321) [S]
- Zhao, Weng, Ruan, Liu, Wu, Zheng, Kato, "Quantum Computing in Wireless Communications and Networking: A Tutorial-cum-Survey", arXiv:2406.02240 (2024). A search snippet says it tabulates QAOA channel-assignment work, including a capacitated Max-k-Cut sub-channel formulation; only the abstract was seen. — [arXiv abs](https://arxiv.org/abs/2406.02240) [F, abstract]
- Krikidis & Gilbert, "Quantum Optimization in Wireless Communication Systems: Principles and Applications", arXiv:2512.02468 — [arXiv](https://arxiv.org/html/2512.02468v1) [S]
- "Quantum Technologies for Beyond 5G and 6G Networks", arXiv:2504.17133 — [arXiv](https://arxiv.org/pdf/2504.17133) [S]
- "Quantum Computing for Large-scale Network Optimization", arXiv:2509.07773. It states that no general quantitative performance claims exist for quantum approaches to combinatorial optimization. — [arXiv](https://arxiv.org/pdf/2509.07773) [S]

### Inferences
- **Formulation landscape.**
  - One-hot with penalties dominates: Nemkin, RQAOA, Wang 2016, and most QA papers.
  - Constraint-preserving encodings are the 2026 QAOA trend: XY/Dicke subspaces (Min et al.), and RQAOA's optional mixers.
  - Binary or index encodings lead to HUBO (Sano et al.; HOPbit for MIMO).
  - Domain-wall encoding is evaluated generically (see Q3) but no wireless paper using it was found.
  - The student's constraint-preserving QAOA therefore sits directly in the Min et al. / RQAOA niche. The publishable gap is a fair, well-baselined comparison, not yet another toy demonstration.
- **Credibility ranking (my judgement).**
  1. MIMO detection: real hardware, real traces and µs-level timing. But the X-ResQ classical-twin result shows the gain is algorithmic, and Kasi et al. need millions of qubits.
  2. Annealing allocation papers (Wang 2016, UAV, satellite): a few hundred variables, compared against SA or steepest descent, often with default parameters and with embedding time excluded.
  3. 2026 QAOA allocation preprints: at most 24 qubits, simulated, compared only against penalty QAOA or greedy. They show feasibility, not usefulness.
- **Anchor-paper weaknesses.** These show where the problem side can be improved, and all follow from the fetched text.
  - Because β = P_k f_k² / d^α ignores j, all channels are statistically identical. The problem is a weighted anti-ferromagnetic Potts / Max-m-Cut model with m! permutation-degenerate optima. The student's channel-dependent fading removes this symmetry.
  - Because γ = 2·max β, refusal is essentially never optimal. The paper notes that for m = 1 the optimum admits every pair, so the rejection option is vacuous in the original instances.
  - The cells with m ≥ p have a trivial optimum of 0.
  - The coefficient dynamic range (β ≈ 10⁻⁹–10⁻⁵ against λ = 16) is roughly 10⁶–10¹⁰, which is very likely a major contributor to the QPU's failures. It is not the whole story: after 4-bit quantization the QPU still violated constraints at m = 10 and 19, so size and embedding (chain length, density) also matter.
  - The anchor instances are not trivially easy for default tabu either: it missed the optimum at p = 17–18 with m = 1, at only 34–36 variables. Default settings (100 restarts × 20 ms) are a weak baseline, and a tuned SA or tabu would likely close this.
  - Each D2D pair is modelled as one point, so d_{k,ℓ} is not a transmitter-to-receiver distance and no SINR or rate is computed.

### Gaps
- No D2D-specific QA or QAOA paper from 2022–2026 other than the anchor was found. Searches for "D2D underlay QUBO" returned nothing. The 2021 ICRC paper "A Quantum Method for Subchannel allocation in Device-to-Device Communication" (Saravanan & Sircar) surfaced only as a reference list ([OUCI](https://ouci.dntb.gov.ua/works/45qLNME4) [S]), so its method is unknown.
- The Nawaz et al. survey (quantum ML for 6G) did not surface in searches. Its DOI is not verified here.
- Full-text numbers (feasibility ratios, baseline tables) for 2602.07483, 2601.16396, 2212.01578, 2610.14126 and 2406.02240 were not retrieved, since only abstracts were read.
- The anchor paper's venue and DOI could not be found.
- No Fujitsu Digital Annealer or Toshiba SQBM+ paper on *wireless* allocation was found. The nearest is optical wavelength assignment benchmarked against D-Wave hybrid, SBM, DA and SA (Frontiers in Physics 2022, DOI 10.3389/fphy.2022.1092065) — [Frontiers](https://frontiersin.org/articles/10.3389/fphy.2022.1092065/full) [S].

## 2. Strongest classical baselines, and which ones a reviewer would expect

### Takeaway
A reviewer would expect four things:
1. **Exact optima** for every instance where they are obtainable: brute force for 3⁶ = 729 states, or MILP/MIQP with Gurobi or CPLEX on the ILP the anchor paper already gives.
2. **Tuned** SA, tabu and parallel tempering run under **equal time or shot budgets**, reported as time-to-solution or time-to-target.
3. A **domain heuristic**: greedy or graph-coloring allocation for D2D, WMMSE/FPLinQ for power and scheduling, and GNNs only as a learned-allocator reference.
4. Quantum-inspired hardware (DA, SBM, CIM) is a bonus. The decisive extra baseline for a feasible-subspace QAOA is **uniform random sampling of feasible assignments** at the same shot count.

### Cited Findings
- The anchor paper used only default TabuSampler and ExactSolver settings, which left the timing unequal: tabu got about 10× more time than the QPU, and embedding time was excluded. — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
- Oshiyama & Ohzeki, "Benchmark of quantum-inspired heuristic solvers for quadratic unconstrained binary optimization", Sci. Rep. 2022, DOI 10.1038/s41598-022-06070-5, arXiv:2104.14096. It compares D-Wave Hybrid Solver Service, Toshiba SBM, Fujitsu DA and SA on a PC, on spin glasses and NAE 3-SAT among others. — [Nature](https://www.nature.com/articles/s41598-022-06070-5) [S]
- arXiv:2203.02325 ("Benchmarking Quantum(-inspired) Annealing Hardware on Practical Use Cases") ran Gurobi on the QUBO itself. It acknowledges this handicaps Gurobi but argues it makes comparison with the annealers fairer. It also tracked Gurobi's best-so-far solution to compute time-to-solution. — [arXiv](https://arxiv.org/pdf/2203.02325) [S]
- QIS3 (arXiv:2506.04596) benchmarks against GA, CIM, SB, parallel tempering, SA, Neal and Gurobi. A Digital Annealer Max-Cut benchmark is arXiv:2507.22117. — [arXiv](https://arxiv.org/html/2506.04596v1) [S]; [arXiv](https://arxiv.org/html/2507.22117v1) [S]
- Wireless power control:
  - WMMSE is the standard baseline.
  - IGCNet (Shen et al., arXiv:1907.08487) is a GNN power controller with large speed-ups over WMMSE — [arXiv](https://arxiv.org/pdf/1907.08487) [S]
  - A GNN called WCGCN, trained on 50 links, reportedly stays within about 4% of WMMSE up to 400 links, at 16 ms against more than 10 s for WMMSE. These figures come from a survey snippet. The attribution of WCGCN to arXiv:2007.07632 ("Graph Neural Networks for Scalable Radio Resource Management", Shen et al.) is my unverified matching — [arXiv](https://arxiv.org/pdf/2007.07632) [S, unverified]
- D2D link scheduling: Cui, Shen, Yu, "Spatial Deep Learning for Wireless Scheduling", IEEE JSAC 37 (2019), DOI 10.1109/JSAC.2019.2904352. It schedules from geographic locations alone, under full frequency reuse — [arXiv abs](https://arxiv.org/abs/1808.01486) [F, abstract]. Its benchmark is FPLinQ (fractional programming), and the learned scheduler reaches more than 92% of FPLinQ's sum rate — [ar5iv](https://ar5iv.labs.arxiv.org/html/1808.01486) [S].
- The GNN-baseline caveat: Angelini & Ricci-Tersenghi (arXiv:2206.13211, a comment on a 2022 Nature Machine Intelligence GNN paper; the comment's own venue is not verified here; the authors' reply appeared in Nat. Mach. Intell. 2023 [S]) showed that degree-greedy finds MIS solutions about 6% larger than a physics-inspired GNN and runs about 10⁴× faster at 10⁶ variables. A 2026 follow-up (arXiv:2602.18419) finds classical algorithms still beat GNNs on hard random K-SAT and q-coloring. — [arXiv](https://arxiv.org/abs/2206.13211v2) [S]; [arXiv](https://arxiv.org/html/2602.18419v1) [S]
- The fairness of SA comparisons is disputed even in the seminal wireless QA paper: SA could run on specialized hardware, and QA overhead was excluded. — [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC4867427/) [F]
- X-ResQ's classical implementation of the same algorithm beat the other detectors, so a classical twin of the quantum algorithm is itself a necessary baseline. — [arXiv abs](https://arxiv.org/abs/2402.18778) [F, abstract]

### Inferences
- **Recommended baseline ladder** for the D2D project, ordered by what a reviewer checks first:
  1. Exact optimum: brute force while 3^p ≲ 10⁷; beyond that, Gurobi or HiGHS/CP-SAT on the linear ILP, or Gurobi on the MIQP.
  2. Uniform sampling over feasible assignments.
  3. Greedy and 1-opt local search.
  4. SA and tabu (dwave-samplers) and parallel tempering, tuned, with equal wall-clock or equal shots.
  5. A domain heuristic: graph-coloring assignment in the style of Alghazali et al., or largest-interference-first refusal.
  6. Optionally a classical "twin" of the quantum method, such as the same constraint-preserving moves run as Metropolis.
  - Report the optimality gap, P(optimum) per shot, and time-to-target at 99%.
- **Uniform-sampling arithmetic.** For p = 6 and m = 2 with rejection there are 729 feasible states, so uniform sampling with s = 1000 shots hits a unique optimum with probability 1 − (728/729)¹⁰⁰⁰ ≈ 0.75. A feasibility-preserving QAOA that samples 1000 shots therefore has a very high bar. The fair metric is the *amplification ratio* of P(optimum) or of the expected gap over the uniform-feasible distribution, not "QAOA found the optimum".
- Quantum-inspired hardware is unlikely to be accessible in a semester; no free route was found. Open-source SA, tabu and PT, plus Gurobi's academic licence, are the realistic baselines. A GNN baseline is only worth adding if the project moves to a WMMSE/FPLinQ-style power or scheduling problem, where those are the community norm.

### Gaps
- No head-to-head QA vs tabu vs SA vs Gurobi study on a *wireless* QUBO was found.
- Toshiba SQBM+ and Fujitsu DA availability and pricing for academics was not checked.
- Exact FPLinQ citation (Shen & Yu) and its layout parameters were not fetched. The 50 links in a 500 m × 500 m area comes from slides only — [slides](https://www.comm.utoronto.ca/~weiyu/2018_GC_spatial_learning.pdf) [S]. Other FPLinQ papers use 1 km × 1 km.

## 3. Problem-structure angles that change the quantum picture: online re-optimization, robustness, multi-objective, HUBO, hard instances

### Takeaway
Two angles are both under-explored and natural for QAOA or annealing: warm-started re-optimization across frames, and higher-order or rate-based objectives. Warm starts are proven for MIMO detection through reverse annealing and warm-start QAOA, but no allocation paper using them was found. Robust or stochastic QUBO allocation under CSI error has essentially no literature. Hardness is controllable with planted or statistical-physics ensembles, but those are precision-sensitive, which is exactly the anchor paper's failure mode.

### Cited Findings
- **Warm starts and reverse annealing.**
  - IoT-ResQ starts reverse annealing from a classical candidate state, so the quantum search stays local around that start — [Princeton](https://collaborate.princeton.edu/en/publications/warm-started-quantum-sphere-decoding-via-reverse-annealing-for-ma/) [F]
  - X-ResQ runs multi-seed reverse annealing in parallel — [arXiv](https://arxiv.org/abs/2402.18778) [F]
  - The earliest wireless reverse-annealing design is greedy search followed by reverse annealing on a D-Wave 2000Q (arXiv:2010.00682) — [arXiv](https://arxiv.org/pdf/2010.00682) [S]
- **Warm starts and parameter transfer for QAOA.**
  - Warm-start QAOA for QAM MIMO detection (arXiv:2604.18479) is near-ML at low SNR on IBM Fez, with the gap widening at high SNR — [arXiv](https://arxiv.org/pdf/2604.18479) [S]
  - Block-QAOA with parameter transfer is arXiv:2603.14042 — [arXiv](https://arxiv.org/abs/2603.14042) [S]
- **Classical warm starts in time-varying channels.** The previous frame's optimum is a good initializer when the channel varies slowly (arXiv:2603.06893). Dynamic user arrivals in cell-free association are treated in arXiv:2412.15475. — [arXiv](https://arxiv.org/pdf/2603.06893) [S]; [arXiv](https://arxiv.org/pdf/2412.15475v1) [S]
- **Robust and stochastic.**
  - No QUBO or QA formulation of imperfect-CSI robust allocation was found.
  - The nearest are a robust QUBO for microservice scheduling with online rescheduling (Q-GARS, arXiv:2601.19724) and a stochastic program for satellite-aerial-terrestrial networks with QA, where the uncertainty is mobility (likely arXiv:2312.15808, ID unverified).
  - The QUBO guide flags robustness as an open concern. — [arXiv](https://arxiv.org/pdf/2601.19724v2) [S]; [arXiv](https://arxiv.org/html/2312.15808v2) [S]; [arXiv](https://arxiv.org/pdf/2610.14126) [S]
- **Multi-objective and fairness.**
  - Cui/Shen/Yu obtain proportional fairness by applying sum-rate-optimal scheduling to selected subsets of links — [arXiv abs](https://arxiv.org/abs/1808.01486) [F]
  - Max-min SINR power control as a QUBO appears in the Aalto thesis and as the case study of the QUBO guide — [Aalto](https://aaltodoc.aalto.fi/items/d9c571b7-c5f3-4879-b38a-f6d056feec68) [S]; [arXiv abs](https://arxiv.org/abs/2610.14126) [F]
  - The anchor objective has no fairness term. Tabu's even spreading of pairs is a by-product of the objective — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
- **HUBO.**
  - Binary channel-index encoding turns channel assignment into a HUBO, with fewer qubits but more gates — [arXiv abs](https://arxiv.org/abs/2208.05181) [F]
  - HOPbit notes that QA and physics-inspired solvers usually reduce a HUBO to a QUBO with auxiliary variables, inflating the bit count — [arXiv](https://arxiv.org/html/2502.17241v1) [S]
- **Encodings.**
  - Domain-wall encoding beats one-hot on D-Wave across three problems. A 2000Q with domain-wall can beat an Advantage with one-hot (Chen, Stollenwerk, Chancellor, IEEE TQE 2021, arXiv:2102.12224).
  - Dynamics freeze later with domain-wall (Berwald, Chancellor, Dridi, arXiv:2108.12004). — [arXiv](https://arxiv.org/abs/2102.12224) [S]; [arXiv](https://arxiv.org/pdf/2108.12004v2) [S]
- **Hard instances.**
  - The Wishart planted ensemble (Hamze, Raymond, Pattison, Biswas, Katzgraber, arXiv:1906.00275; a Phys. Rev. E accepted-manuscript link appeared in results, but the year was not verified) has a known ground state and tunable hardness through α = M/N, with an easy-hard-easy profile. Its hardness depends on coupling precision, which makes it a poor fit for low-precision hardware — [arXiv](https://arxiv.org/abs/1906.00275) [S]
  - Related generators: tile-planted spin glasses (arXiv:1907.10809) and the Chook planted-solution suite (arXiv:2005.14344) — [arXiv](https://arxiv.org/pdf/2005.14344) [S]
  - Random q-coloring and K-SAT ensembles near their condensation and satisfiability thresholds are proposed as hard benchmarks (arXiv:2602.18419) — [arXiv](https://arxiv.org/html/2602.18419v1) [S]
  - Simulated quantum annealing on random k-coloring needs careful parameter tuning (Titiloye & Crispin, PLoS ONE 2012) — [PMC](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3498173/) [S]
  - Quantum phase transitions or level crossings in QA for q-coloring are flagged in a thesis — [CORE](https://core.ac.uk/download/41799305.pdf) [S]

### Inferences
- **Online / frame-to-frame** is the most natural *QAOA-specific* angle.
  - Reusing the previous frame's angles plus a warm-start initial state should be cheap, because optimal QAOA angles are widely reported to concentrate across similar instances. That parameter-concentration literature was not searched or verified this session; the block-QAOA parameter-transfer paper above is the only related item seen. The comparison is against SA or tabu restarted from the previous solution, the classical analogue of reverse annealing.
  - Under correlated fading with correlation ρ, the metric is shots or iterations to reach a target gap in frame t+1, as a function of ρ.
  - Nobody has published this for allocation; it is cited only for detection.
- **Robust / stochastic is cheap to formulate.** Expected pairwise interference over K fading scenarios is still quadratic: average the β's. So a "stochastic" QUBO has the same structure, and the scientific content is in the out-of-sample outage evaluation.
  - A risk-averse objective is a *sampling-level* change in QAOA. CVaR-QAOA (Barkoutsos et al. 2020) uses the tail of sampled energies, but this was not verified this session.
  - Chance constraints (P(SINR < threshold) ≤ ε) lead to higher-order or indicator terms.
- **Rate- and SINR-based objectives are where HUBO enters.** The pairwise-β cost is a quadratic surrogate. The true sum-rate Σ log(1 + S_k / (N + Σ_ℓ I_{ℓk})) or per-pair SINR thresholds couple all co-channel interferers.
  - Options: a cubic or quartic truncation as a HUBO; an iterated QUBO in the fractional-programming style; or an interference-threshold constraint with slack variables.
  - Gate-based QAOA handles diagonal HUBO phase separators natively with multi-qubit ZZ…Z terms, whereas annealers need quadratization. This is a genuine structural argument for QAOA, though it has no speed implication.
- **Encoding choice interacts with the problem.**
  - With m = 2 channels plus rejection, each pair has 3 states: one-hot needs 3 qubits, while domain-wall or binary need 2, with one invalid binary state.
  - At equal qubit count, domain-wall allows p ≈ 1.5× more pairs, so p = 10 fits in 20 qubits in statevector simulation, with 3¹⁰ = 59,049 feasible states.
- **Hardness requires several ingredients.**
  - Frustration: an interference graph whose strong-interference subgraph is near the m-colourability threshold.
  - Non-trivial rejection: γ comparable to a pair's typical aggregate interference, so refusal genuinely competes with sharing.
  - Channel-dependent, non-degenerate couplings.
  - Size: hundreds to thousands of variables.
  - In the anchor instances only size was present. Default tabu was optimal for most cells but already slipped at p = 17–18 (m = 1) and p = 18–19 (m = 10), which suggests the anchor's weak default baseline, not intrinsic hardness.

### Gaps
- No QA or QAOA paper on time-varying *resource allocation* using warm starts was found (only detection).
- No robust or chance-constrained CSI QUBO paper was found.
- No paper was found that maps wireless instance parameters (density, γ/β ratio, p/m) to an easy-hard-easy profile for SA or tabu.
- A CVaR-QAOA citation was not verified this session.

## 4. Public benchmark instance sets for wireless QUBOs, standard generators, and QOBLIB

### Takeaway
There is no public wireless-QUBO benchmark set and no standard D2D-QUBO generator. QOBLIB (2025, Nature Computational Science 2026) has ten classes and none of them is wireless. Its Maximum Independent Set class is, however, the core of link scheduling, and Network Design covers telecom planning. The de facto generators come from wireless machine learning: random D2D layouts in a square area with path loss and Rayleigh fading, plus WMMSE/FPLinQ labels. The anchor generator is a variant of these.

### Cited Findings
- QOBLIB, "Quantum Optimization Benchmarking Library – The Intractable Decathlon", by Koch et al. (27 authors including Bernal Neira and Woerner), arXiv:2504.03832 (v1 Apr 2025, v2 Aug 2025), *Nat Comput Sci* 6, 653–671 (2026). It proposes a standardized reporting format for benchmark results, for comparability and reproducibility. — [arXiv abs](https://arxiv.org/abs/2504.03832) [F, abstract]
- The ten classes:
  1. Market Split
  2. LABS
  3. Minimum Birkhoff Decomposition
  4. Steiner Tree Packing
  5. Sports Tournament Scheduling
  6. Portfolio Optimization
  7. Maximum Independent Set
  8. Network Design (telecommunications network planning)
  9. Vehicle Routing
  10. Topology Design (graph golf)
  - None is wireless, channel assignment or graph coloring. Submission rules are in CONTRIBUTING.md, which was not read. — [GitHub](https://github.com/ZIB-AOPT/QOBLIB) [F]
- QOBLIB's classes were chosen because they contain instances that are hard for state-of-the-art classical solvers at only about 10² to 10⁵ variables. The landing page lists 989 instances and 26 submission sets. — [QOBLIB site](https://bernalde.github.io/QOBLIB/) [S]
- Link scheduling maps to weighted MIS on a conflict graph (Wang et al. 2016). — [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC4867427/) [F]
- Generators used in practice:
  - The anchor's: 500 m × 500 m area, P ∈ [1, 10] W, Rayleigh(1), α = 3.5 — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
  - Spatial-learning / FPLinQ D2D layouts, for example 50 links in a 500 m × 500 m area according to slides — [slides](https://www.comm.utoronto.ca/~weiyu/2018_GC_spatial_learning.pdf) [S]
  - The K-user Rayleigh interference channel with WMMSE labels used by the GNN power-control papers — [arXiv](https://arxiv.org/pdf/1907.08487) [S]
- Planted-solution generators that could be adapted:
  - Chook (arXiv:2005.14344) — [arXiv](https://arxiv.org/pdf/2005.14344) [S]
  - The Wishart planted ensemble (arXiv:1906.00275) — [arXiv](https://arxiv.org/abs/1906.00275) [S]

### Inferences
- Releasing a documented **D2D-QUBO instance generator plus fixed instance sets with certified optima or best-known solutions, in a QOBLIB-like format**, would fill a real gap. It is semester-sized. It would also make the student's work citable independently of whether QAOA "wins".
- Parameters worth exposing:
  - p and m
  - separate Tx/Rx positions
  - per-channel fading h_{kℓ,j}
  - a distance cutoff, which controls sparsity
  - the γ/β ratio, which controls how strongly rejection competes
  - the dB quantization bit-depth
  - the seed

### Gaps
- QOBLIB's exact reporting metrics and rules (CONTRIBUTING.md) and the content of the Network Design class were not read.
- No ns-3, Sionna or DeepMIMO-based QUBO instance set was found. That was not searched exhaustively.

## 5. What size and structure would make a D2D instance hard for tabu/SA, and would it still be in reach of near-term or quantum-inspired hardware?

### Takeaway
This is an inference, not a measured result. No paper calibrates D2D QUBO hardness. Well-tuned tabu or SA probably struggles with anchor-type D2D instances only at hundreds to thousands of variables, and only with frustrated, non-degenerate couplings and a non-trivial rejection trade-off. Default tabu in the anchor paper already slipped at 34–36 variables, but that reflects weak default settings rather than intrinsic hardness. Such sizes are far beyond gate-based QAOA simulation, which tops out around 20–30 qubits. A sparse, distance-truncated version could still embed on D-Wave Advantage2 (more than 4,400 qubits, Zephyr) or run on quantum-inspired solvers.

For one semester, the meaningful QAOA contribution is a careful small-scale study plus a hardness-calibrated generator, not a claim of advantage.

### Cited Findings
- In the anchor paper, tabu with default settings (100 × 20 ms) was optimal up to p = 16 with m = 1. It missed the optimum at p = 17–18, refusing one pair, and was optimal again at p = 19. It found the trivial optimum for m = 19, and gave likely suboptimal, uneven allocations at m = 10 for p = 18–19. The QPU failed from p = 7 (m = 1) and on the larger m = 10 and m = 19 instances, with p(m+1) variables up to about 250. — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
- The QPU had about 4-bit effective coefficient precision, and minor-embedding time dominated QPU time. — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
- D-Wave Advantage2 became generally available on 20 May 2025.
  - More than 4,400 qubits on the Zephyr topology, with 20 couplers per qubit (up from 15).
  - D-Wave claims a 40% higher energy scale, 75% lower noise and 2× coherence; no independent verification was found.
  - Available in Leap. — [D-Wave support](https://support.dwavesys.com/hc/en-us/articles/32105885880087-D-Wave-s-Advantage2-Quantum-Computer-Now-Generally-Available) [S]; [SiliconANGLE](https://siliconangle.com/2025/05/20/d-wave-launches-advantage2-quantum-computer-4400-qubits/) [S]
- The anchor authors report that D-Wave ended free access. — [PDF](https://cs.bme.hu/~nemkin/pub/nacfk-dwave.pdf) [F]
- Scale references from the literature:
  - Wang 2016: 57 logical variables, 405 physical qubits on D-Wave Two — [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC4867427/) [F]
  - QuAMax: 48×48 BPSK — [arXiv](https://arxiv.org/abs/2001.04014) [F]
  - X-ResQ: 240 qubits — [arXiv](https://arxiv.org/abs/2402.18778) [F]
  - QAOA allocation: 24 qubits simulated — [arXiv](https://arxiv.org/abs/2601.16396) [F]
  - QAOA MIMO on IBM hardware: n = 17–64 — [IEEE DataPort](https://ieee-dataport.org/documents/large-scale-mimo-detection-experiments-recursive-repetitive-mitigation-qaoa-noisy-quantum) [S]
- QOBLIB argues that 100–100,000 variables suffice for classically hard instances *in its chosen classes*. — [QOBLIB site](https://bernalde.github.io/QOBLIB/) [S]
- The Wishart planted ensemble shows easy-hard-easy behaviour in α, and its hardness falls with coupling precision. — [arXiv](https://arxiv.org/abs/1906.00275) [S]
- Quantum-inspired hardware (D-Wave HSS, Toshiba SBM, Fujitsu DA) has been benchmarked against SA on general QUBOs (Oshiyama & Ohzeki 2022), but not on wireless allocation. — [Nature](https://www.nature.com/articles/s41598-022-06070-5) [S]
- The Kasi et al. projection for base-station-scale MIMO is 2.68 M qubits, which the authors place decades in the future. — [arXiv](https://arxiv.org/abs/2109.01465) [S]

### Inferences
- **Why current project instances are easy.** With p = 4–6 and m = 2 the feasible space is 81–729 assignments. Brute force, 1-opt and SA are effectively exact, and uniform feasible sampling already succeeds often (see Q2). Hardness cannot appear at this scale; what can be studied is QAOA's *amplification* over uniform-feasible sampling, as a function of depth, encoding and instance features.
- **What would make D2D hard for tabu/SA.** This is a recipe to test, not a result.
  1. Size: n = p(m+1) in the hundreds to thousands, for example p = 50–200 and m = 4–10.
  2. Frustration: tune the distance cutoff or density so the strong-interference graph's mean degree sits near the m-colourability threshold. Zero- or low-conflict assignments should barely exist.
  3. Channel-dependent fading, to break the m! symmetry and make the landscape rugged.
  4. γ_k set relative to the pair's aggregate interference (for example a quantile of Σ_ℓ β_{kℓ}), so that 10–50% of pairs are refused at the optimum.
  5. A planted optimum, or Gurobi certification, so time-to-solution can be measured at sizes where brute force is impossible.
- **Hardware reach of such instances.**
  - A distance-truncated interference graph is sparse, since d^-3.5 decays fast. Each y_{k,j} then couples to about the degree of the local neighbourhood plus m one-hot partners, which keeps embeddings on Zephyr manageable.
  - Dense, full-interference instances embed poorly, as the anchor's embedding times show.
  - Precision remains the binding constraint: dB-quantized couplings at 3–5 bits are both hardware-friendly and a design knob.
  - Gate-based QAOA cannot reach these sizes in simulation. Hardware QAOA at n = 50–150 on IBM Heron-class devices is possible in principle, given the MIMO precedents, but noisy and access-limited.
- **Candidate semester directions** (each with a next step and a success criterion):

| # | Idea | Next step | Counts as success |
|---|------|-----------|-------------------|
| 1 | **Make rejection meaningful** (fix the anchor's vacuous γ) | Set γ_k from a quantile of each pair's aggregate interference or rate loss. Sweep γ/β. | 20–80% of instances have at least one refused pair at the exact optimum, and the optimum differs from "assign all, then greedy". |
| 2 | **Hardness map of the generator** | Sweep p/m, distance cutoff and γ/β at fixed n of about 100–400. Measure SA/tabu/PT time-to-target at 99% against the Gurobi optimum. | An identifiable easy-hard-easy peak where time-to-solution rises by at least 10× over neighbouring parameters. |
| 3 | **Planted-optimum D2D instances** | Adapt Wishart or Chook planting to a Potts/one-hot structure with rejection. Check against Gurobi on mid sizes. | Known optima at n ≥ 500 with tunable hardness. Classical solvers' success probability drops as hardness is turned up. |
| 4 | **Fair small-scale QAOA study** | For p ≤ 8–10 (domain-wall or XY encoding, at most 20 qubits), measure P(optimum) and the expected gap against depth, compared with uniform-feasible sampling and SA at equal shots. | QAOA amplification over uniform-feasible sampling is at least 5–10× at modest depth, and correlates with an instance feature (frustration, γ/β). Otherwise a clear negative result. |
| 5 | **Encoding comparison** | One-hot with λ = 16, domain-wall, binary/HUBO, and XY/Dicke mixer, on identical instances. Add noise if possible. | A feasibility-rate and gap table. Check whether domain-wall's QA advantage (Chen et al.) carries over to QAOA. |
| 6 | **Online / multi-frame** | Gauss–Markov fading with correlation ρ. Reuse the previous frame's angles and warm-start state. Compare with SA warm-started from the previous solution. | Shots or iterations to reach the target gap fall by at least 2× against cold start for ρ ≥ 0.9, with an honest comparison to warm-started SA. |
| 7 | **Rate / SINR objective (HUBO)** | Exact sum-rate or SINR-threshold objective for p ≤ 8. Compare the quadratic surrogate's optimum with the true-rate optimum. Build QAOA with higher-order phase terms. | Quantified surrogate error (rate lost by optimizing β instead of the rate). HUBO-QAOA closes the gap at equal qubits. |
| 8 | **Robust / stochastic** | Scenario-averaged β over K fading draws, plus a CVaR-style objective. Evaluate out-of-sample outage. | Lower outage or interference tail than the nominal-CSI solution, at a small mean cost. |
| 9 | **Open generator and instances** | Release the code with fixed seeds, certified optima and QOBLIB-style reporting. | Others can reproduce every number. The set is usable for classical solvers too. |

### Gaps
- No published calibration of D2D or channel-assignment QUBO hardness against SA or tabu at large n was found, so the "hundreds to thousands of variables" threshold is an inference from generic QUBO and QOBLIB evidence plus the anchor's tabu results.
- Clique and embedding limits on Advantage2/Zephyr for p·m-variable one-hot problems were not checked.
- Current D-Wave Leap academic or free access terms in late 2026 were not checked.
- Access routes to Fujitsu DA and Toshiba SQBM+ (trials, academic programmes) were not checked.
- No open-source SB implementation was verified this session.
