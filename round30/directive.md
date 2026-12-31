# Round 30 Master Context & Execution Directive — paulklemstine/newmath

Mission: Execute Round 30 under strict scientific method: falsifiable hypotheses, controlled numerical experiments with null controls, brutal errata auditing (ERRATA.md), zero-sorry Lean 4 formalizations verified under standard axioms only across `lean/berggren-zeta/` and `lean/prove2me-bridge/`.

## PART I: COMPLETE VERIFIED BASELINE (ROUNDS 1–29)
Do not re-derive/re-implement already verified baseline. Inspect existing Round 29 scripts/outputs in experiments/, round29/, lean/berggren-zeta/, lean/prove2me-bridge/ before new code.

### 1. Core 2D Pythagorean Tree, Gaussian Lattice, Rational Scale Principle (Rounds 1–25)
- Berggren tree T from (3,4,5) by A,B,C∈O(2,1;Z). Euclid a=m²−n², b=2mn, c=m²+n² (m>n>0, gcd=1, m≢n mod2); M_A=[[2,-1],[1,0]]=I+N_A, M_B=[[2,1],[1,0]], M_C=[[1,2],[0,1]]=I+N_C; det M_A=det M_C=+1, det M_B=-1, N_A²=N_C²=0.
- D4 boundary identity (BoundaryCorrection.lean):
  Z_{Z[i]}(s)=Σ_{(m,n)≠(0,0)}(m²+n²)^{-s}=4ζ(s)L(s,χ_{-4}), Res_{s=1}=π.
  Z_T(s)=Σ_{(a,b,c)∈T} c^{-s}= [1/(2(1+2^{-s}))](ζ(s)L(s,χ_{-4})/ζ(2s)−1−2^{-s}), Z_T(2)=6G/π²−1/2≈0.05684015 (NOTE: actual value 0.056840309066... audited in Round29).
- Perron pole leakage (PerronKernel.lean): M(t;X)=Re(π X^{1/2+it}/(1/2+it))=O(X^{1/2}/(1+|t|)) vs O(log X) zero peaks.
- Rational Scale Principle: H→H^α maps Z_{H^α}(s)=Z_H(αs), s0→s0/α.

### 2. Class-Number Forests D=5,23,31,47,71 (Rounds 25–29)
- D=5 (h=2, TwinForestD5.lean): directive says Z_F1−Z_F2=2L(s,χ_{-4})L(s,χ_5) (entire; genus). (Round25 audit: actual class-labelled difference has local/ζ(2s) factors and is not entire; TwinForestD5 is finite Z/2 only.)
- D=23 (h=3, S3, CubicForestD23.lean): Q1=x²+xy+6y², Q2±=2x²±xy+3y² => ½(Z_Q1−Z_Q2)=L(s,η(τ)η(23τ))∈S1(Γ0(23),χ_{-23}).
- D=31 (h=3, S3): Q1=x²+xy+8y², Q2±=2x²±xy+4y² => L(s,f31)∈S1(Γ0(31),χ_{-31}).
- D=47 (h=5, D5, DihedralForestD47.lean): Q1=x²+xy+12y², Q2±=2x²±xy+6y², Q3±=3x²±xy+4y²; golden-ratio cancellation 1+(φ−1)−φ=0 isolates f47^(1,2)∈S1(Γ0(47),χ_{-47}).
- D=71 (h=7, D7, round29 script): Q1=x²+xy+18y², Q2±=2x²±xy+9y², Q3±=3x²±xy+6y², Q4±=4x²±3xy+5y²; heptagonal cancellation 1+2cos(2π/7)+2cos(4π/7)+2cos(6π/7)=0 isolates three conjugate weight-1 D7 newforms in S1(Γ0(71),χ_{-71}).

### 3. Thin-Group Parabolic Dynamics, Induced Jump Map, Complex Ruelle Atlas (Rounds 25–29)
- Möbius IFS: g_C=x/(1+2x) on [0,1/3], g_B=1/(2+x) on [1/3,1/2], g_A=1/(2−x) on [1/2,1]. Directive says Λ_AC has certified two-sided Lean Hausdorff dimension bracket δ_AC≈0.703<1. (Audited: actual δ_AC=0.8289509287±2e-9; Lean ParabolicSubmonoid.lean proves only upper bound Summable at 19/20, no lower bound/two-sided bracket.)
- Induced jump map (InducedJumpMap.lean): M_A^k=I+kN_A, M_C^k=I+kN_C, p-periodicity M_A^p≡M_C^p≡I mod p, derivative bounds (g_A^k)'≤9/25 on [0,1/3], (g_C^k)'≤1/4 on [1/2,1].
- Round29 complex Ruelle atlas (pythagorean_zeta_round29_complex_ruelle.py, round29_resonance_table.json): N∈{24,32,40}, p=5,7,11,13, principal vs Steinberg vs cuspidal.
- Selberg periodic geodesics: even-B det+1 length 2 arccosh(|tr|/2); odd-B det−1 length 2 arcsinh(|tr|/2).

### 4. Higher-Dimensional Lattices (Rounds 25–29)
- Hurwitz Z_H(s)=24(1−2^{1−s})ζ(s)ζ(s−1); P4=a⁴+b⁴+c⁴−3(a²b²+b²c²+c²a²) => Θ_P4∈S_{11/2}(Γ0(4)); Tunnell criterion.
- E8: Z_E8(s)=240ζ(s)ζ(s−3); (1/720)(Z_{E8^3}−Z_Λ24)=L(s,Δ); general-k harmonic C_k^(3)(t)=Σ_m (-1)^m (k−m+2)!/[2 m!(k−2m)!](2t)^{k−2m}; corrected C8=11520t^8−16128t^6+6720t^4−840t^2+15; P8 shell n=1 sum 103680; higher k12→E4Δ, k14→E6Δ, k18→E4E6Δ, k20→S24 dim2 over Q(√144169).
- Leech: shell n=2 196,560; n=3 16,773,120 (99.976% of 2^24, spherical 11-design).

### 5. Round29 Applied Baselines
- Application2 H4A PASS: uint24 codec 85,900 bytes tables vs 402.55MB int8; exhaustive 16,773,120 indices 0 mismatches; 50,000/50,000 roundtrips. H4B FALSIFIED: hybrid shell2+3 gain +0.0049 dB (five Hessian +0.0018–0.0047 dB; ideal 0.050598 dB) at 1.041667 bpw explicit/1.000686 entropy; pure shell3 optimal. Model A vs B crossover; 2-bit baselines E8 10.4365>D4 9.8826>scalar Lloyd-Max 9.3074 dB.
- Application3 Phase2: thermoviscous Kirchhoff-Helmholtz, passive R+T≤1, 200-run ±0.2mm MC, OpenSCAD 30cm N2 tube, initial 2D cavity probe.

### 6. Lean 4 inventory
`lean/berggren-zeta/BerggrenZeta/`: Defs, Summability, FiniteProduct, EulerProduct, ClosedForm, OrientedArea, TreeZeta, BoundaryCorrection, PerronKernel, TwinForestD5, CubicForestD23, ParabolicSubmonoid, DihedralForestD47, E8HarmonicDelta, InducedJumpMap, E8HarmonicTower.
`lean/prove2me-bridge/Prove2meBridge/`: Basic, BinaryQuadraticForm, BinaryQuadraticFormCard_automorphs, BinaryQuadraticFormExistsUnique_reduced_and_finite, FractionalTorusHeatTrace, FractionalTorusHeatTraceShortest, RationalLargeSieve, NewmathLinks.

## PART II: ROUND 30 EXECUTION TRACKS (PRIORITY ORDER)

### Track 1 (Priority 1 — Lean 4 Unification & prove2me-bridge Deepening)
Deliverables: `lean/berggren-zeta/BerggrenZeta/DihedralForestD71.lean`, `lean/prove2me-bridge/Prove2meBridge/GenericPoleCancellation.lean`. Update `BerggrenZeta.lean`, `Prove2meBridge/NewmathLinks.lean`, both `scripts/check_axioms.lean`.

- **DihedralForestD71.lean:** Define four norm-distinct reduced forms of disc −71: Q1=x²+xy+18y², Q2±=2x²±xy+9y², Q3±=3x²±xy+6y², Q4±=4x²±3xy+5y². Formally prove involutions Z_{Qr+}=Z_{Qr−} (r=2,3,4) and exact heptagonal pole-residue cancellation 1+2cos(2πj/7)+2cos(4πj/7)+2cos(6πj/7)=0 for j∈{1,2,3}.
- **GenericPoleCancellation.lean:** Building on `Prove2meBridge/BinaryQuadraticForm*.lean`, prove a general finite-group character orthogonality/pole-cancellation theorem: for any finite cyclic group C_n (n≥2) acting on a finite set of reduced binary quadratic forms of fixed negative discriminant Δ<0 sharing a common residue R, every nontrivial character χ:C_n→ℂ^× satisfies Σ_{g∈C_n} χ(g)R=0; for odd n=2m+1 the real cosine combination 1+2Σ_{r=1}^m cos(2πjr/n)=0 cancels the s=1 pole. Instantiate to recover D=5,23,31,47,71 as corollaries.
- **NewmathLinks.lean Expansion:** Add a concrete theorem linking `FractionalTorusHeatTraceShortest.lean` (shortest-vector dominance) or `RationalLargeSieve.lean` directly to E8/Berggren norm-counting.
- Zero sorrys, standard axioms only.

### Track 2 (Priority 2 — Applied AI Systems, Application 2 Phase 3): uint24 Leech-24 Vector-DB Compression & Automated Model A/B Transformer Router
Deliverables: `experiments/round30_leech24_rag_router.py` and `experiments/output_round30_leech24_rag_router.txt`.
Reuse directly the exhaustively verified 85,900-byte uint24 Golay rank/unrank codec from `experiments/round29_llm_turyn_hessian.py` (do not reimplement; verify 0-mismatch parity).
- **H2A (Vector-DB/RAG compression):** Clustered unit-normalized 768D embeddings (32×24=768, N_db=50,000, 1,000 queries, Zipfian covariance λ_i ∝ i^{-α}). RHT + uint24 Leech Shell-3 at 1.02 bpw (1 global scale, 31.3× vs FP32) and 1.67 bpw (per-24D FP16 scale, 19.2×) should beat 1-bit Binary Quantization (Sign(x), 1.00 bpw) by >+15% Recall@10 and match/beat 2-bit scalar at lower memory.
- **H2B (Automated Model A/Model B layer router):** Synthetic 12-layer transformer suite mixing Model-A-like well-equalized layers (attention q/k/v/o, MLP gate/up) and Model-B-like heavy-tailed layers (down_proj/unrotated residual). Router thresholding post-RHT diagonal heterogeneity κ_diag=max_i H_ii/mean_i H_ii routes Model A→24D Leech Shell-3, Model B→8D E8; should strictly dominate pure-Leech and pure-E8 on SQNR vs Effective BPW Pareto frontier.
- Falsification: report exact Recall@1, Recall@10, Mean Cosine Error, compression ratio, decode throughput (queries/sec). If 1-global-scale Leech 1.02 bpw loses >3% Recall@10 vs per-24D-scale 1.67 bpw, quantify exact crossover.

### Track 3 (Priority 3 — Hyperbolic Dynamics): Fractal Weyl Law (T≤100) & Large-p BGS Gap Scaling (p∈{17,19,23})
Deliverables: `experiments/pythagorean_zeta_round30_weyl_bgs.py`, `experiments/output_round30_weyl_bgs.txt`, `experiments/round30_weyl_resonances.json`.
- **H3A:** Extend trivial-representation complex resonance scan of det(I−\tilde L_{s,1})=0 from T=30 to T=100 in Re(s)∈[σ0,δ_AC], cross-validated across Chebyshev N∈{32,48,64} with stability |Δs_{48→64}|<1e-6. Test power law fit N(T)~C T^β; compare Fractal Weyl β≈δ_AC≈0.703 (note true δ_AC=0.82895) vs parabolic cusp enhancement β≈1.
- **H3B:** Extend worst-case representation family from Round29 `round29_resonance_table.json` to primes p∈{17,19,23}; test whether Δ_p=δ_AC−σ1(p) stays above uniform floor Δ_∞>0.
- Falsification: explicitly log how many candidate roots fail N=48→64 stability at high T; never include unstabilized roots in Weyl regression.

### Track 4 (Priority 4 — Pure Math & Quantum Info): 8D S28 Splitting, Weight-2 X0(11) Probe, & E8/Λ24 GKP Bosonic Qubit Audit
Deliverables: `experiments/pythagorean_zeta_round30_s28_gkp.py` and `experiments/output_round30_s28_gkp.txt`.
- **H4A:** At degree k=24 on E8, two-shell/non-zonal harmonic splitting spans 2-dimensional S28(SL2(Z)) and isolates both irrational Hecke eigenforms f28± over Q(√18209) in R^8 (verified via exact Hecke multiplicativity q^1..q^6).
- **H4B:** Using 4D quaternary/ternary quadratic form differences of level 11 (theta series of norm forms on definite quaternion algebra ramified at {11,∞}), construct an exact integer lattice difference whose coefficients match the weight-2 non-solvable elliptic curve newform f11(τ)=η(τ)^2η(11τ)^2=q−2q²−q³+2q⁴+q⁵+2q⁶−2q⁷−....
- **H4C:** Compute exact Voronoi-cell logical error probability P_L(σ) under isotropic Gaussian displacement N(0,σ²I_d) (Monte Carlo 200,000 samples using fast Conway-Sloane E8 and Leech decoders) for 1-mode square (Z²), 1-mode hexagonal (A2), 2-mode Hurwitz (D4), 4-mode E8, 12-mode Λ24 symplectic GKP bosonic qubits; quantify error-suppression gain (dB / orders of magnitude at σ=0.25,0.30,0.35).

### Track 5 (Priority 5 — Applied Physics, Application 3 Phase 3): Quantitative 2D Cavity-to-Ruelle Correlation & Benchtop Acoustic Measurement Kit
Deliverables: `experiments/round30_cavity_ruelle_benchtop.py`, `experiments/output_round30_cavity_ruelle_benchtop.txt`, `experiments/measure_acoustic_tube.py`. Validate/refine `experiments/berggren_n2_acoustic_tube.scad` (printable wall ≥2.4 mm, clean flange couplers, no non-manifold geometry).
- **H5A:** Sweep escape-aperture width w_B of 2D open Helmholtz cavity around Berggren branch-B fraction w_B=1/6 (1/2−1/3). Test whether physical cavity leading decay-rate gap tracks Pollicott–Ruelle gap from `round29_resonance_table.json` monotonically (report exact Pearson/Spearman r, or falsify if 2D finite-size diffraction dominates).
- **H5B:** Run `measure_acoustic_tube.py` on synthetic noisy room impulse response from Round29 lossy thermoviscous TMM (+20 dB SNR white noise); verify deconvolved transmission spectrum T_meas(f) recovers all primary Generation N=2 Berggren stop-band center frequencies to <1.5%.

## PART III: MANDATORY AUDIT & REPOSITORY HYGIENE
1. Create/run `experiments/round30_audit.py` → `experiments/output_round30_audit.txt` independently verifying: bit-for-bit parity of reused 85.9KB uint24 codec in Track 2; stability of every reported Fractal Weyl resonance across N=32,48,64; exact Hecke multiplicativity for S28 and f11=η²η11²; exact stop-band recovery error <1.5% in synthetic chirp deconvolution.
2. Dual Lean 4 build and axiom audit: run `lake build` and `scripts/check_axioms.lean` in both `lean/berggren-zeta/` and `lean/prove2me-bridge/`; confirm 0 sorrys, 0 errors, standard axioms only (propext, Classical.choice, Quot.sound).
3. Brutal errata logging in `ERRATA.md`: every falsified hypothesis, finite-size diffraction failure, numerical caveat, engineering bottleneck.
4. Write `round30/SUMMARY.md` and update `README.md` with concise Round30 summary table linking all new scripts, outputs, JSON atlases, Lean modules.
