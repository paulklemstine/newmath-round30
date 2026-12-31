# Round 30 baseline audit — PART I claims vs actual repository state

**Date:** 2026-12-31. **Scope:** check every PART I baseline claim in `round30/directive.md`
against Rounds 1–29 artifacts, with mathematical re-checks of the Round-30 track statements.
`/home/raver1975/lean` was never modified (read-only; `~/lean` git status empty).
**Script/output:** `experiments/round30_baseline_audit.py` → `experiments/output_round30_baseline_audit.txt`
(**217 passed, 3 failed**; the 3 FAILs are the directive's known text errors: printed `Z_T(2)`,
the D=5 `(entire; genus)` sentence, and `δ_AC≈0.703`).
**Lean checked (2026-12-31 snapshot):** HEAD `scripts/check_axioms.lean` from git at
`lean/berggren-zeta/` → exit 0, 79 declarations, standard axioms only; HEAD
`lean/prove2me-bridge/scripts/check_axioms.lean` → exit 0, 13 declarations, standard axioms only.
**Snapshot caveat:** parallel Track-1/2/5 agents were writing during the audit
(15:12–16:0x): `BerggrenZeta/DihedralForestD71.lean`, `Prove2meBridge/GenericPoleCancellation.lean`,
modified `BerggrenZeta.lean`/`NewmathLinks.lean`/both `check_axioms.lean`/`berggren_n2_acoustic_tube.scad`,
and `round30/`+`experiments/round30_*` deliverables appeared. The 16 PART I Lean modules and
8 Prove2meBridge modules themselves were unchanged (`git diff --stat`). Current full
`lake build` in `berggren-zeta` exited 0 at **8044 jobs** (8043 base + D71); current
`check_axioms` has 108 declarations, all standard; current `prove2me-bridge` build is
**8728 jobs** with 40 declarations, all standard (`ERRATA.md` §10).

## 0. Verdict box

1. **`Z_T(2)`** (directive line 12) prints `0.05684015`; exact `6G/π²−1/2 = 0.056840309066158…`,
   difference `1.59e-7`. The directive's own NOTE gives the right value, but the printed
   approximation is wrong.
2. **`δ_AC`** (line 24) still says "certified two-sided Lean Hausdorff dimension bracket
   `δ_AC≈0.703<1`". Actual `0.8289509286538317` (`0.8289509287±2e-9`); Lean proves only
   `Summable height^{-(19/20)}` (upper bound `δ_AC ≤ 19/20`), no lower bound/bracket. The
   parenthetical note is correct; the claim is false.
3. **D=5** (line 17) still asserts `Z_F1−Z_F2=2L(s,χ_{-4})L(s,χ_5)` "(entire; genus)".
   Actual: `2L(s,χ_{-4})L(s,χ_5)/[(1−2^{−s})(1+5^{−s})ζ(2s)]`, finite at `s=1` with value
   `0.6850171051`, **not entire** (pole at `s=2πi/log2`); `TwinForestD5.lean` is finite `ZMod 2`
   only. The directive's parenthetical already says this, so the item is self-contradictory.
4. **D=71** (line 21): all seven forms are reduced, primitive, discriminant `−71`, and
   `Cl(−71)=C_7` (independently recomputed by ideal-lattice composition; generator
   `[2,1,9]`). "Three conjugate weight-1 D7 newforms" is loose: there is **one** LMFDB orbit
   `71.1.b.a` of dimension 3 over the cubic field `3.3.49.1` (disc 49), CM by `Q(√−71)`;
   `Gal(H/Q)=C_7⋊C_2=D_7` of order 14 is the Hilbert-class-field Galois group, not the class
   group. The directive's Q3/Q4 order is swapped relative to class-group powers (see caution 2).
5. **E8 / shell sums / Leech** (lines 31–32) are all **TRUE**: directive `C_k^{(3)}` formula
   equals `Gegenbauer(k,3,t)` for k=8,12,14,18,20,24; `C8(1)=1287`, `C8(1/2)=18`, `C8(0)=15`;
   `P8` zonal shell sum `=16(2·1287+112·18+126·15)=103680`; higher-k shell-sum ratios are
   `216, −528, −288, 14136/41`; Leech shell counts `196560`, `16773120` (`99.975586%` of `2^24`).
6. **`S28`** (Track 4 H4A) is feasible and numerically verified here: `dim S28=2`, `T2` matrix
   on `(E4^4Δ, E4E6^2Δ)` is `[[108936,116424],[−108000,−117216]]`, `T2` eigenvalues
   `−4140±108√18209`, `T3` eigenvalues `−643140±20736√18209`; `18209=131·139`. Two-shell k=24
   coefficient matrix determinant is `3032440064803570723061760000 ≠ 0`.
7. **Track 4 H4B** is feasible with quaternary quaternion norm forms: for `B=(−1,−11)` the
   maximal order `O=Z+Zi+Z(1+j)/2+Z(i+k)/2` (disc 121) and the norm-3 left ideal
   `I=O·3+O·(1+i+(1+j)/2)` give `θ_O−θ_I = 4·f11` exactly for `n≤12` (`f11=η²η(11τ)²`).
   "Ternary" is wrong for weight 2 (ternary theta has weight 3/2); the norm form is quaternary.
8. **Round 29 applied numbers** (lines 35–36) are accurately transcribed: 85,900 B tables vs
   402.55 MB int8 (`402554880/85900=4686.32`, "4686×" correct); exhaustive 16,773,120 indices
   0 mismatches; 50,000/50,000 roundtrips; decode/encode `0.0538/0.0799 µs/vec` (16 threads);
   hybrid +0.0049 dB unweighted and +0.0018…+0.0047 dB on five Hessians; ideal bound
   `0.050598 dB`; `1.041667/1.000686 bpw`; 2-bit `10.4365>9.8826>9.3074 dB`; MC 200 runs/band
   with 0% >5% shift. Nuances: "pure shell3 optimal" holds at equal bit budget (hybrid SQNR
   gain is positive but <0.005 dB), and vanilla `scalar2_LM` gets 9.5964 dB with an oracle scale.

## A. Verified TRUE claims

| Directive claim | Verified actual | Evidence | Status |
|---|---|---|---|
| §1 matrices `M_A=[[2,-1],[1,0]]`, `M_B=[[2,1],[1,0]]`, `M_C=[[1,2],[0,1]]`, det `+1,-1,+1`, `N_A²=N_C²=0` | Exact; `M_A(2,1)=(3,2)→(5,12,13)`, `M_B(2,1)=(5,2)→(21,20,29)`, `M_C(2,1)=(4,1)→(15,8,17)` | audit §B | TRUE |
| §1 `Z_T(s)` formula and `Z_T(2)=6G/π²−1/2`; `Res_{s=1} 4ζ(s)L(s,χ_-4)=π` | Exact; formula at s=2 reproduces `0.056840309066158244431` to 1e-35; `4·(π/4)=π` | audit §B; `ClosedForm.lean` | TRUE (identity); printed value false |
| §1 Perron leakage `O(X^{1/2}/(1+\|t\|))` | Kernel bound `\|(½cos tθ − t sin tθ)/(¼+t²)\|≤4/(1+\|t\|)` (grid max 2.0); Lean `perron_kernel_abs_le` | `PerronKernel.lean`; audit §B | TRUE (algebraic bound) |
| §1 Rational Scale `Z_{H^α}(s)=Z_H(αs)` | Tautology under repo definition `H^α(x)=H(x)^α` | audit §B | TRUE by definition; analytic functoriality not formalized |
| §2 D=23 forms `[1,1,6],[2,±1,3]`, h=3; `½(Z_Q1−Z_Q2)=L(s,ηη23)` | Disc −23, exactly 3 reduced forms; coefficient identity verified to n≤1e6 in Round27, n≤200 in Round29; primitive `/ζ(2s)` | `round27/investigation1-d23-47.md`; `output_round29_baseline_audit.txt` | TRUE |
| §2 D=31 forms `[1,1,8],[2,±1,4]`, h=3; `L(s,f31)` | Disc −31, 3 reduced forms; newform is `31.1.b.a` (dim 1), not `ηη31` | `round27/investigation1-d23-47.md`; `ERRATA.md` §9 | TRUE |
| §2 D=47 forms `[1,1,12],[2,±1,6],[3,±1,4]`, h=5; golden-ratio weights | Disc −47, 5 reduced forms; `1+2cos(2π/5)+2cos(4π/5)=0` numerically 0 (`2.3e-41`); `47.1.b.a` | audit §C; `round27/investigation1-d23-47.md` | TRUE |
| §2 D=71 forms `Q1=[1,1,18], Q2±=[2,±1,9], Q3±=[3,±1,6], Q4±=[4,±3,5]` | All 7 have disc −71, are primitive and reduced (`\|b\|≤a≤c`); 7 reduced forms exist; `Cl(−71)=C_7` with `g=[2,1,9]` powers `[1,1,18]→[2,1,9]→[4,-3,5]→[3,1,6]→[3,-1,6]→[4,3,5]→[2,-1,9]→[1,1,18]` | audit §C; `output_round29_e8_s24_d71.txt:79-126` | TRUE for forms; label caveat below |
| §2 heptagonal weights `1+2cos(2πj/7)+2cos(4πj/7)+2cos(6πj/7)=0`, j=1,2,3 | Exact (numerically <5e-41) | audit §C | TRUE |
| §3 IFS maps `g_C,g_B,g_A` with images `[0,1/3],[1/3,1/2],[1/2,1]` | Images exact; matrices `[[0,1],[-1,2]]`, `[[0,1],[1,2]]`, `[[1,0],[2,1]]` have det `+1,−1,+1` | audit §D | TRUE (domain wording caveat) |
| §3 induced maps `M_A^k=I+kN_A`, `M_C^k=I+kN_C`, `M_A^p≡M_C^p≡I mod p`, derivatives `≤9/25`, `≤1/4` | Verified k=1,2,5,10; `InducedJumpMap.lean` has `MA_pow`, `MC_pow`, `MA_pow_modEq`, `MC_pow_modEq`, `deriv_gA_le`, `deriv_gC_le` | audit §A/D; `InducedJumpMap.lean:78,88,125,132,237,255` | TRUE (Lean proved) |
| §3 Round29 Ruelle atlas `N∈{24,32,40}`, p=5,7,11,13 | JSON has 24 in-window roots, `δ_AC` N=24/32/40 agree to `2.2e-16`, `Δ_p` for p=5,7,11,13 = `0.202106887, 0.234314870, 0.235746694, 0.223647665`, principal family dominates | `round29_resonance_table.json`; audit §D | TRUE |
| §3 Selberg parity: even-B det+1 `2 arccosh(\|tr\|/2)`; odd-B det−1 `2 arcsinh(\|tr\|/2)` | Parity = `det = (−1)^{#B}`; `AB` (det −1, tr 4) `=2 asinh 2=2.88727095`; `AC` (det +1, tr 4) `=2 arccosh 2=2.63391579`; `B` det −1 tr 2 gives `1.76274717=` half length of `B²` | audit §D | TRUE but incomplete (see B) |
| §4 Hurwitz `Z_H=24(1−2^{1−s})ζ(s)ζ(s−1)`; `P4=…⇒Θ_P4∈S_{11/2}(Γ0(4))`; Tunnell | Hurwitz norm theta coefficients `24,24,96,24..` = formula; `θ_P4=6f_{11/2}`; Tunnell criterion is weight 3/2 ternary | `round25/hurwitz-waldspurger-audit.md`; `round29/baseline-audit.md` §A; audit §G note | TRUE; Tunnell parity not stated in Round30 directive |
| §4 `Z_E8=240ζ(s)ζ(s−3)`; `(1/720)(Z_{E8^3}−Z_Λ24)=L(s,Δ)` | `θ_E8=E4` (240 roots, 2160 at q²); `θ_Λ24=E4³−720Δ` (q²=196560, q³=16773120) | audit §E | TRUE (q-height `n=½‖v‖²` convention) |
| §4 `C_k^{(3)}(t)=Σ_m (−1)^m (k−m+2)!/[2 m!(k−2m)!](2t)^{k−2m}` | Exact equality with `Gegenbauer(k,3,t)` for k=8,12,14,18,20,24; ODE `(1−t²)y''−7ty'+112y=0` | audit §E | TRUE |
| §4 `C8=11520t^8−16128t^6+6720t^4−840t^2+15`; values 1287, 18, 15 | Exact | audit §E; `E8HarmonicDelta.lean:297-298` | TRUE |
| §4 `P8` shell n=1 sum 103680 | `16·(2·1287+112·18+126·15)=16·6480=103680`; root inner-product histogram `{2:1,1:56,0:126,-1:56,-2:1}`; `P8RootSum=144` | audit §E; `E8HarmonicDelta.lean:312,373,392` | TRUE |
| §4 higher k: k12→E4Δ, k14→E6Δ, k18→E4E6Δ, k20→S24 dim2 over Q(√144169) | Shell-sum ratios `216, −528, −288, 14136/41`; S24 `T2=[[696,1],[20736000,384]]`, disc `24²·144169`, `a2=540±12√144169` | audit §E; `output_round29_e8_s24_d71.txt:27-70` | TRUE (P20 non-unique: dim H20^W=2) |
| §4 Leech shell n=2 196,560; n=3 16,773,120 (99.976% of 2^24, 11-design) | Exact from `E4³−720Δ`; `16773120/2^24=99.975586%`; 11-design per Round28 | audit §E; `round28/track4-llm-quant.md` | TRUE |
| §5 codec 85,900 B vs 402.55 MB int8; exhaustive 16,773,120; 50k roundtrips | Table bytes sum `16384+3036+10304+16384+12144+27648=85900`; `402554880/85900=4686.32`; exhaustive 0 mismatches; 50000/50000 both directions | `output_round29_llm_turyn_hessian.txt:25-33`; audit §F | TRUE |
| §5 latency/rates | decode `0.0538 µs/vec` (18,587,834/s), encode `0.0799 µs/vec` (12,523,413/s), 16 threads, 1M vectors; single-thread 0.2559/0.2597 | `output_round29_llm_turyn_hessian.txt:33-34` | TRUE |
| §5 hybrid gain +0.0049 / Hessian +0.0018–0.0047 / ideal 0.050598 dB; 1.041667 vs 1.000686 bpw; 2-bit baselines | Parsed gains `[0.0049,0.0039,0.0043,0.0018,0.0047,0.0021]`; ideal `10 log10(16969680/16773120)=0.050598`; baselines `10.4365, 9.8826, 9.3074`; Model A α=2 Leech 13.3836 > E8 12.9374, Model B α=2 E8 13.1936 > Leech 12.5996 | `output_round29_llm_turyn_hessian.txt:20-25,67-75,166-170,224-228`; audit §F | TRUE with nuance in B |
| §5 Application3 Phase2: thermoviscous KH, passive, 200-run ±0.2mm MC, OpenSCAD 30cm N2, 2D cavity probe | Output: lossless `1.776e-15` (N2)/`1.510e-14` (N3), lossy `max(R+T−1)=−7.107e-3/−7.141e-3`, 200 runs per band, 0% >5% shift, 19 cavity resonances, max consecutive gap 0.06847 | `output_round29_acoustic_lossy_2d.txt`; audit §F | TRUE (device/interpretation caveats from Round28/29 remain) |
| §6 BerggrenZeta 16 modules; Prove2meBridge 8 modules | All 16 + 8 exist, no `sorry/admit/native_decide`; 16 imported by `BerggrenZeta.lean`; `Prove2meBridge.Basic` imports `NewmathLinks`; 12 `Definitions/*.lean`; HEAD check_axioms 79/13 declarations standard | audit §A; `BerggrenZeta.lean`; `Prove2meBridge.lean` | TRUE |

## B. FALSE, contradictory, or needing correction

| Directive claim | Actual verified fact | Evidence | Correction/status |
|---|---|---|---|
| §1 line 12: `Z_T(2)=6G/π²−1/2≈0.05684015` | `0.05684030906615824443…` (`\|diff\|=1.59066e-7`) | audit §B; `round29/baseline-audit.md:19-20`; `ERRATA.md` §9 | **FALSE as printed**; NOTE with correct value is right; use `0.056840309066…` |
| §2 line 17: `Z_F1−Z_F2=2L(s,χ−4)L(s,χ5)` "(entire; genus)" | `2L(s,χ−4)L(s,χ5)/[(1−2^{−s})(1+5^{−s})ζ(2s)]`; finite at s=1: `A(1)=0.3425085525…`, `2A(1)=0.6850171051`; `1−2^{−s}=0` at `s=2πi/log2` (other factors nonzero: `\|1+5^{-s}\|=1.06141`, `\|ζ(2s)\|=3.12124`) | audit §C; `round25/forest-d5-audit.md:11-18,113-136`; `TwinForestD5.lean` | **FALSE as written**; replace by finite Hecke difference with denominator; Lean only finite `ZMod 2` |
| §3 line 24: "certified two-sided Lean Hausdorff dimension bracket `δ_AC≈0.703<1`" | `δ_AC=0.8289509286538317` (`0.8289509287±2e-9`); `ParabolicSubmonoid.lean:2721` proves only `Summable (fun w => height w ^ (-(19/20:ℝ)))`, i.e. upper bound `δ_AC≤19/20`; 49/50 retained; no lower bound, no bracket | audit §D; `output_round29_complex_ruelle.txt:12-20`; `ERRATA.md` §9 | **FALSE**; use `0.8289509287±2e-9`; say "numerical δ_AC, Lean upper bound 19/20 only" |
| §2 line 21: "three conjugate weight-1 D7 newforms" | One orbit `71.1.b.a`, dim 3, coefficient field `3.3.49.1` (`y³−y²−2y+1`, disc 49), CM by `Q(√−71)`; `Cl(−71)=C_7`; `Gal(H/Q)=D_7` (order 14) | `round29/track3-e8-s24-d71.md:22-23,104,155`; audit §C | **MISLEADING label**; say "three embeddings of the single newform orbit 71.1.b.a (dim 3 over 3.3.49.1)" |
| §2 line 21 + Track 1 line 47: Q3±=`[3,±1,6]`, Q4±=`[4,±3,5]` order | Class-group powers are `g^2=[4,−3,5]`, `g^3=[3,1,6]`; correct cos weights on `(Z_{g^1},Z_{g^2},Z_{g^3})` are `2cos(2πj/7), 2cos(4πj/7), 2cos(6πj/7)`. Ascending weights in the directive's listed order gives 9 Hecke violations for p≤19, although the LMFDB trace still matches (trace is permutation-symmetric) | audit §C; `output_round29_e8_s24_d71.txt:130-135` | **ORDER CAUTION**; follow class-group order `[1,1,18],[2,±1,9],[4,±3,5],[3,±1,6]` |
| §3 line 27 Selberg rule | Rule is right for hyperbolic words (`\|tr\|>2`), but `A,C` are parabolic (`tr=2, det=+1`), where `2 arccosh(1)=0`; no v1 geodesic; `B` is det −1 (odd B) | audit §D | **INCOMPLETE**; add `\|tr\|>2` condition and parabolic exception |
| §3 line 24 IFS "g_C=… on [0,1/3], g_B=… on [1/3,1/2], g_A=… on [1/2,1]" | Maps are defined on `[0,1]`, with images `[0,1/3]`, `[1/3,1/2]`, `[1/2,1]`; e.g. `g_C([0,1/3])=[0,1/5]` | `round29/baseline-audit.md:79`; audit §D | **DOMAIN WORDING**; rewrite "on `[0,1]`, images …" |
| Track 3 line 61: "Fractal Weyl `β≈δ_AC≈0.703` (note true δ_AC=0.82895) vs parabolic cusp enhancement `β≈1`" | Stale `0.703`; `ERRATA.md` §8 says "2D fractal Weyl exponent would be `1+δ/2` or `1+δ`, not `δ`"; no derivation of `β=δ_AC` or `β=1` in the directive | audit §G; `ERRATA.md:134-135` | **STALE/UNSUPPORTED**; replace `0.703` by `0.8289509287`; justify exponent (or compare against `1+δ`, `1+δ/2`, `1`) |
| Track 4 line 68: "4D quaternary/ternary quadratic form differences of level 11" | Weight-2 theta series need an even number of variables: quaternary gives weight 2; ternary gives weight 3/2. The quaternion norm form is quaternary; explicit maximal order + ideal of norm 3 gives `θ_O−θ_I=4f11` (n≤12) | audit §G; `Definitions/`; this audit's §G | **"ternary" is wrong** for weight 2; quaternary part is feasible and verified |
| Track 4 line 68: `f11=q−2q²−q³+2q⁴+q⁵+2q⁶−2q⁷−…` | Exact first terms; note `a(8)=0`, `a(9)=−2` (the trailing "−…" is ambiguous) | audit §G | Minor notation clarification |
| Track 4 line 69: "Compute exact Voronoi-cell logical error probability P_L(σ) … (Monte Carlo 200,000 samples)" | "exact … Monte Carlo" is contradictory (MC is an estimate); nearest-point Voronoi failure probability is not the logical error probability on the quotient unless logical cosets/decision regions and a symplectic basis are specified; 200k samples cannot resolve probabilities ≪1e-5 (orders-of-magnitude at σ=0.25 will hit 0 counts) | directive line 69 | **CAUTION**; define `P_L`, use importance sampling / exact tail bounds for small σ |
| Track 2 line 55: "1.02 bpw (1 global scale, 31.3× vs FP32)" | 24-bit shape per 24D = 1 bpw; a single global FP16 scale in 768D gives `1+16/768=1.020833 bpw` (32/1.020833=31.35×); an FP32 global scale gives `1+32/768=1.041667 bpw` (30.7×). `per-24D FP16` gives `1+16/24=1.66667 bpw` (19.2×) | audit §G | **SPECIFY scale precision**; 1.02 bpw implies FP16 global scale |
| Track 2 line 56: Model A/Model B router via `κ_diag=max H_ii/mean H_ii` | Round29 found Model A post-RHT Hessian diagonal is exactly 1 (uniform), anisotropy is off-diagonal (max offdiag 0.2551/0.5504/0.9156 for α=0.5/1/2); Model B has diagonal anisotropy. So a diagonal router distinguishes A vs B, but does not measure Model A's anisotropy. Also Zipfian exponent α is not given | `round29/track4-turyn-hessian.md:150-154`; directive line 55-56 | **CAUTION**; document routing threshold, α, and matched-bpw baselines |
| Track 5 line 73: "tracks Pollicott–Ruelle gap from `round29_resonance_table.json` monotonically" | JSON has several gaps: `Δ_ess=0.355511067` (window Im≤30), `Δ_p∈[0.202107,0.235747]` (p=5..13), `δ_AC−1/2=0.3289509`; Round29 acoustic output cites `Δ_AB≈0.28093`, `Δ_AC≈0.45666`. Round29 H5B found **no** spectral gap: 19 resonances, max consecutive gap 0.06847 | `round29_resonance_table.json`; `output_round29_acoustic_lossy_2d.txt:226-238` | **SPECIFY WHICH GAP**; H5B negative prior result must be reported |
| Track 5 line 72: validate scad "wall ≥2.4 mm, clean flange couplers, no non-manifold geometry" | At audit start Round29 file had wall 2.0 mm; during audit a parallel agent modified it to `min_wall_thickness = 2.4` with assertions. No `openscad` binary exists, so STL/manifoldness cannot be verified here | audit §G; `berggren_n2_acoustic_tube.scad:41-84` | **CONCURRENT CHANGE**; record that rendering/geometry check is unverified without openscad |
| §5 line 35: "pure shell3 best" | Hybrid gain is positive (+0.0018 to +0.0049 dB) but far below +0.1 dB; it costs +0.041667 bpw explicit (+0.000686 entropy), so pure shell-3 is optimal at equal bit budget. Vanilla scalar Lloyd–Max is 9.3074 dB; with an oracle Q-optimal block scale it is 9.5964 dB | `output_round29_llm_turyn_hessian.txt:67-75,243`; `round29/track4-turyn-hessian.md:15,157-175` | **NUANCE**; not a pure-SQNR optimum |

## C. Conditional / scope-limited items (do not overclaim)

| Item | Verified scope / gap | Evidence |
|---|---|---|
| Lean `TwinForestD5`, `CubicForestD23`, `DihedralForestD47` | Finite `ZMod n`/character/reflection algebra only; no analytic Epstein convergence, residue `2π/√D`, primitive `/ζ(2s)`, newform identification, or pole-free analytic difference | `ERRATA.md` §7, §9; `round29/baseline-audit.md` §C |
| Lean `DihedralForestD71` (new) | Finite reflection/count/formal-Z equalities, exact cosine cancellation, finite `C_7` algebra; analytic gap remains | `round30/lean-track1.md`; `ERRATA.md` §10 |
| Lean `GenericPoleCancellation` (new) | The general statement `Σ_{g∈C_n} χ(g)R=0` is just character orthogonality; it holds for every `R` independent of the forms/action. The odd-n real cosine identity is correct; for n=2 (D=5) the combination is `1+(-1)^j` | directive line 48; audit §G; `ERRATA.md` §10 |
| Lean `ParabolicSubmonoid` | Only `Summable` at `19/20` (and `49/50`); no lower bound, sharp abscissa, continuation or spectral gap | `ParabolicSubmonoid.lean:2721,2761` |
| Lean `E8HarmonicDelta` | `zonal8_harmonic` genuine; shell results conditional on abstract `E8RootShell R v` with counts `(126,56,56,1,1)`; explicit 240-root set, distribution, modularity and `34560Δ` not formalized | `E8HarmonicDelta.lean:238,312,373,392`; `ERRATA.md` §7 |
| Lean `BoundaryCorrection`, `PerronKernel` | Coefficient-level partition / algebraic kernel bound only; no analytic Perron formula or zero detection | `round29/baseline-audit.md` §C |
| `δ_AC` numerical | Collocation values `N=8: 0.828950923861`, `N=10,M=30: 0.828950928850`, `N=24/32/40: 0.8289509286538317/…315`; not a Lean certificate | audit §D; `output_round29_complex_ruelle.txt:14-19` |
| `Δ_p` | Numerically `[0.202107, 0.235747]` for p=5,7,11,13 (principal family); no uniform `inf_p Δ_p>0` theorem; all irreps only for p≤17 (Round28) and p=5..13 (Round29) | `round29/SUMMARY.md:61-69`; audit §D |
| `S28` field | Verified via exact `T2`/`T3` matrices and squarefree `18209=131·139`; Hecke multiplicativity q^1..q^6 not run here | audit §E |
| H4B quaternion theta | Verified for n≤12 (`θ_O−θ_I=4f11`); exact ideal-class theta series of higher length not computed here; "non-solvable" mod-ℓ image not checked | audit §G |
| Round30 deliverables | At final snapshot `round30/` had `directive.md`, `lean-track1.md`, `track2-leech24-rag.md`, `track5-cavity-benchtop.md`, Track-1 build outputs; `experiments/` had `round30_leech24_rag_router.py`, `round30_cavity_ruelle_benchtop.py`, `pythagorean_zeta_round30_s28_gkp.py`, `pythagorean_zeta_round30_weyl_bgs.py`, `measure_acoustic_tube.py`, their outputs/JSON. PART III `round30_audit.py`/`round30/SUMMARY.md` not present at snapshot | audit §H |

## D. Cautions for all Track agents

1. **Use the audited constants:** `Z_T(2)=0.056840309066…` (never `0.05684015`);
   `δ_AC=0.8289509287±2e-9` (never `0.703`); `ParabolicSubmonoid` gives only the upper bound
   `δ_AC≤19/20` (plus `49/50`). Never call the Lean result a two-sided bracket.
2. **D=71 ordering and labels:** the class-group powers are `[1,1,18]→[2,±1,9]→[4,±3,5]→[3,±1,6]`
   (`g=[2,1,9]`), so weights are `1, 2cos(2πj/7), 2cos(4πj/7), 2cos(6πj/7)` on that order.
   Ascending weights in the directive's `Q3=[3,±1,6], Q4=[4,±3,5]` order still match the LMFDB
   **trace** (permutation-symmetric) but fail Hecke multiplicativity (9 violations for p≤19).
   Use `71.1.b.a` (dim 3 over `3.3.49.1`, CM by `Q(√−71)`), `Cl=C_7`, `Gal(H/Q)=D_7`; use
   primitive series `/ζ(2s)` and note no local corrections (h odd, 2 splits).
3. **Selberg:** state the hyperbolic condition `|tr|>2`; `A,C` are parabolic (`tr=2`) and have
   no geodesic length; `B` has det −1.
4. **IFS domains:** the maps are defined on `[0,1]`; `[0,1/3]`, `[1/3,1/2]`, `[1/2,1]` are their
   images. Derivative bounds `9/25`, `1/4` are sharp at k=1 (x=1/3, y=1/2).
5. **Track 1:** `GenericPoleCancellation` is finite-group character orthogonality; proving it
   adds no analytic pole cancellation. The odd-n cosine identity is correct; handle n=2
   (D=5) separately as `1+(-1)^j=0`. Keep the finite/algebraic scope labels in the README/ERRATA.
6. **Track 2:** state that 1.02 bpw uses an FP16 global scale (`1+16/768`); an FP32 global scale
   is 1.041667 bpw (30.7×). Use fair baselines (BQ with an optimal scale, 2-bit scalar with and
   without oracle scale), report Recall@1/10 and matched-bpw comparisons, and note that Model A's
   post-RHT diagonal is exactly 1 (router sees Model B only via diagonal heterogeneity). The
   Round30 Track-4 "H4A/H4B" names collide with Round29 Track-4 H4A/H4B (codec/hybrid); label
   reports explicitly. Verify codec parity by importing `build_codec_tables`, `encode_shell3`,
   `decode_shell3`, `check_all_indices` from `round29_llm_turyn_hessian.py` (all present).
7. **Track 3:** replace `0.703`; reconcile `β≈δ_AC` with `ERRATA.md` §8 (`1+δ/2` or `1+δ`,
   not `δ`); state that zeros with `Re s<1/2` are roots of the meromorphic continuation
   (Round29 output: operator compact and series absolutely convergent only for `Re s>1/2`; zeta
   renormalization needed). `Δ_ess=0.355511067` is window-limited to Im≤30 and `Δ_p` is finite
   p=5..13; BGS is not applicable (`<A,C>=Γ_θ` is an index-3 lattice). Log N=32/48/64 stability
   failures explicitly.
8. **Track 4 H4A:** `S28` dim 2 is exact; `T2` gives `a2=−4140±108√18209` and `T3` gives
   `a3=−643140±20736√18209`; the two-shell k=24 determinant
   `3032440064803570723061760000≠0`, so splitting is feasible. Remember the theta weight is
   `4+k=28` (k=24 on E8). H4B: use quaternary forms; a concrete maximal order and norm-3 ideal
   are in audit §G; `f11(8)=0`, `f11(9)=−2`. H4C: "exact Monte Carlo" is contradictory; define
   `P_L` precisely (Voronoi failure vs logical coset error), specify lattice covolume/symplectic
   basis, and use importance sampling / exact bounds for probabilities below MC resolution; the
   Round29 script already provides E8/Leech decoders.
9. **Track 5:** define which Ruelle gap is compared (`Δ_ess=0.355511067` vs `Δ_p` vs boundary
   `0.3289509` vs Round26 `Δ_AB=0.28093`); carry forward the Round29 H5B negative result (no
   gap; max consecutive gap 0.06847). `w_B=1/2−1/3=1/6` is correct. N=2 stop-band centers are
   `2640.76 Hz` and `4326.67 Hz`; +20 dB SNR deconvolution must define center (midpoint vs
   min-T) and report the <1.5% error. The scad wall was raised from 2.0 to 2.4 mm during the
   audit; no `openscad` binary is installed, so manifoldness/STL cannot be rendered.
10. **Lean hygiene:** baseline 16 BerggrenZeta modules and 8 Prove2meBridge modules are clean
    (79+13 declarations, standard axioms only at HEAD); current concurrent Round-30 additions
    build (8044 jobs; 8728 bridge jobs) and use standard axioms only. `~/lean` stayed clean.
    Re-run both `lake build` and both `scripts/check_axioms.lean` at the end and record exit codes;
    any new declaration must depend on a subset of `{propext, Classical.choice, Quot.sound}`
    (subsets are fine, e.g. `[propext, Quot.sound]`).
11. **Repo hygiene:** keep all writes under `~/newmath`; use `round30/` and `experiments/*round30*`
    prefixes; do not modify `/home/raver1975/lean`. Concurrent agents were still creating files at
    the snapshot; check `git status --short` before finalizing.

## E. Reproduction

```bash
cd ~/newmath
python3 experiments/round30_baseline_audit.py > experiments/output_round30_baseline_audit.txt
cd ~/newmath/lean/berggren-zeta && lake build && lake env lean scripts/check_axioms.lean
cd ~/newmath/lean/prove2me-bridge && lake build && lake env lean scripts/check_axioms.lean
git -C ~/lean status --short   # expected empty
```

Audit script summary: **217 passed, 3 failed** (`elapsed 412.8s`); the three FAILs are exactly:
`Directive §1 printed Z_T(2) ~ 0.05684015`; `Directive §2 does not assert the D=5 class-labelled
difference is 'entire; genus'`; `Directive §3 printed delta_AC ~ 0.703 matches actual`.
