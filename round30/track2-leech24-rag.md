# Round 30 Track 2 — uint24 Leech-24 Vector-DB / RAG Compression (H2A) and Automated Model A/B Transformer Layer Router (H2B)

**Date:** 2026-12-31 (Round 30, Track 2, Application 2 Phase 3).
**Script:** `../experiments/round30_leech24_rag_router.py`
**Output:** `../experiments/output_round30_leech24_rag_router.txt` (exit 0, 221 lines, 962.15 s wall clock on a shared 16-thread CPU).
**Environment:** Python 3.12.3, numpy 2.5.2, numba 0.68.0, numba threads = 16. Shared machine load average was 50–94 during the run, so all wall-clock timings below are conservative and noisy.
**Seeds:** `codec_parity=3001`, `rag_data=3002`, `rag_rht=3003`, `h2b_data=3004`, `h2b_rht=3005`, `h2b_val=3006`.
**Scope:** all experiments use synthetic data with exact, seeded generators. No real embedding model, vector database, LLM perplexity or downstream task accuracy is claimed. `~/lean` was never read or modified; all new files are under `~/newmath`.

## 0. Verdict in one box

1. **Codec parity with Round 29: PASS, 0 mismatches.** The imported Round-29 `build_codec_tables`, `encode_many`, `decode_many`, `check_all_indices` produce exactly **85,900 bytes** of tables with combined SHA-256 `e7d3820defd865c667a3d1dd82c341e22980e5a3ca0984e74b9f872f7258558b` (matches the hard-coded Round-29-derived expected hash). 1,000 random shell-3 vectors: **1000/1000** encode→decode, **1000/1000** decode→encode, **0** mismatches. Exhaustive decode→encode over all **16,773,120** indices: **0** index mismatches and **0** norm²≠48 failures.
2. **H2A-1 (Leech beats 1-bit BQ by >+15% Recall@10): FAIL at 1.02 bpw; MIXED at 1.67 bpw.** With one FP16 scale per 768D vector (1.020833 bpw), Leech Recall@10 = **0.1040** vs BQ sign **0.2358** (Δ = **−0.1318** absolute, **−55.89%** relative). Even decoding the same 24-bit indices with a single fixed/unit-normalized scale (1.0000 bpw) gives Recall@10 = **0.2581** vs **0.2358** (Δ = **+0.0223**, **+9.46%** relative), still below +15%. Per-24D FP16 scale (1.666667 bpw) gives Recall@10 = **0.3638** vs **0.2358** (Δ = **+0.1280** absolute, **+54.28%** relative): it passes a relative +15% criterion but **fails** an absolute +0.15 Recall@10 criterion.
3. **H2A-2 (one global scale loses >3% Recall@10 vs per-24D scale): CONFIRMED.** Leech per-24D 0.3638 → single global scale 0.1040 = **71.41% relative loss** (0.2598 absolute). Sharing one FP16 scale across just **G=2** blocks (1.333333 bpw) already drops Recall@10 to 0.3027 (**16.79%** relative loss). The 3% crossover is therefore between G=1 and G=2 on the tested grid. A single global scale is **not realistic** for these block-anisotropic embeddings.
4. **H2A-3 (Leech matches/beats 2-bit scalar at lower memory): MIXED.** Leech per-24D (1.666667 bpw, 19.2×) beats 2-bit scalar with one global scale (2.000000 bpw, 16×): Recall@10 **0.3638 vs 0.2664** (Δ **+0.0974**). It **loses** to 2-bit scalar with per-24D FP16 scale (2.666667 bpw, 12×): **0.3638 vs 0.4468** (Δ **−0.0830**). The 1.02 bpw global Leech also loses to both scalar-2-bit variants (0.1040 vs 0.2664 / 0.4468).
5. **H2B (automatic κ_diag router strictly dominates pure Leech / pure E8 on the SQNR–BPW Pareto frontier): PASS for the designed router threshold, but only in the κ ∈ (1, 2.8438) band.** At threshold τ=2 (all 6 Model-A layers → Leech, all 6 Model-B layers → E8), effective BPW = **1.833333**, aggregate Hessian-weighted SQNR = **12.7245 dB** vs the pure-Leetch/pure-E8 chord error **4784.6480** (SQNR **11.7643 dB**, derived) at the same BPW → **+0.9601 dB dominance**. Pure Leech = 11.0368 dB at 1.666667 bpw; pure E8 = 12.6387 dB at 2.000000 bpw. Other thresholds fail: τ ∈ [6.356, 10.8679] gives **−0.3359 dB**, τ ∈ [10.8679, 14.9614] gives **−0.4231 dB**, τ=25 (all Leech) gives **0.0000 dB** (not strict). Two caveats quantified below: (a) at Model A α=1.0 (κ_diag=1, same κ as α=2), E8 beats Leech by **+3.5408 dB**, so κ_diag alone cannot detect whether a κ=1 layer is Leech-favorable; (b) at Model B α≥2.5, Leech beats E8 (by +1.2104 and +2.7539 dB) even though κ_diag is largest, so the monotone κ→E8 rule misroutes those layers.

## 1. Codec parity with Round 29

The script imports `round29_llm_turyn_hessian as r29` and calls `r29.build_codec_tables()`, `r29.encode_many`, `r29.decode_many`, `r29.check_all_indices`; no codec code is reimplemented. Verified (output lines 10–27):

| check | result |
|---|---|
| table bytes | 85,900 bytes = 83.89 KB (exact expected `85900`) |
| combined table SHA-256 | `e7d3820defd865c667a3d1dd82c341e22980e5a3ca0984e74b9f872f7258558b` = expected |
| table components | `words` uint32 (4096,), `octad_m` int32 (759,), `dodecad_m` int32 (2576,), `msg_to_oct` int16 (4096,), `msg_to_dod` int16 (4096,), `triples` int16 (2024,3), `triple_rank` int16 (13824,) |
| constants | `N_SHELL3=16773120`, `OFF_B=3108864`, `OFF_C=8384512`, `OFF_D=8482816`; classes A=3108864, B=5275648, C=98304, D=8290304; sum=16773120 |
| Golay weight enumerator | `{0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}` |
| 1000 random shell-3 vectors (seed 3001) | encode→decode 1000/1000, decode→encode 1000/1000, index in range 1000/1000, norm²=48 1000/1000; **0 mismatches** |
| exhaustive all-index check | 16,773,120 indices: index mismatches=0, norm²≠48=0, 10.076 s |
| H2B selected shell-3 directions | 0 codec mismatches over all selected directions (8 settings × 256 blocks) |

The individual component SHA-256 prefixes logged are `words 4742e1d6d0a3d744`, `octad_m 6b34bc3ad22297eb`, `dodecad_m ce460f35cf31c39d`, `msg_to_oct 4c18251dea342056`, `msg_to_dod 953e0a514a1aa76e`, `triples 8c2ab5662914ce2c`, `triple_rank 555e7fb5736986f3`.

## 2. H2A — Vector-DB / RAG compression

### 2.1 Exact synthetic data generation

Seed `SEED_RAG_DATA=3002`, `d=768 = 32 blocks × 24`, `N_db=50,000`, `N_queries=1,000`:

- Zipfian covariance eigenvalues: `λ_i = i^(−α) / mean_j(j^(−α))`, `i=1..768`, `α=1.0` (so `mean λ = 1`, `Σ λ = 768`).
  Exact values logged: `λ_1=106.346795`, `λ_768=0.138472`, `λ_1/λ_768=768.0`, effective dimension `(Σλ)²/Σλ² = 31.7299`.
  Per-24D-block eigenvalue sums: block 0 = 401.561, block 16 = 6.439, block 31 = 3.374, max/min = **119.01**.
- Cluster centers: `N_clusters=128` i.i.d. draws `c_k ~ N(0, diag(λ))` with scale 1.0.
- Each database/query vector: pick `cid` uniformly, `x = c_cid + N(0, diag(λ))` (noise scale 1.0), then L2-normalize `x ← x / ||x||`.
  Max `| ||x|| − 1 |` = `1.192e-07` for both DB and queries (float32).
- RHT: fixed shared per-block Rademacher signs `s ∈ {±1}^{32×24}` (seed `SEED_RAG_RHT=3003`) and the normalized 24×24 Paley Hadamard `H24` (`max|H H^T − I| = 3.331e-16`), applied per 24D block: `x_rot = (x * s) @ H24^T`; inverse `x = (x_rot @ H24) * s` (float32 roundtrip max error `1.389e-08`).
- Exact ground truth: float64 dot product on the pre-RHT unit embeddings, top-10 per query; agreement with the post-RHT float32 ground-truth top-10 sets on 100 queries is **1.000000**. Random-chance Recall@10 = `10/50000 = 0.000200`.

This is a deliberately realistic stress case for block codecs: per-24D RHT averages within each block but leaves a **119×** energy ratio between blocks, so per-block amplitude adaptation matters enormously.

### 2.2 Quantizers, bit accounting, and metrics

Retrieval protocol: database vectors are quantized; queries are float32 (asymmetric distance `⟨q_float, x̂_db⟩`), exact scan over all 50,000 database vectors, top-10. Query Leech encoding cost is timed separately.

Metrics: `Recall@k = mean_q |Top_k(retrieved) ∩ Top_k(exact)| / k`; `Recall@1` = top-1 agreement; `hit@10` = ground-truth top-1 inside retrieved top-10; Mean Cosine Error = `mean_db (1 − cos(x_db, x̂_db))` (evaluated in the post-RHT frame; the block RHT is orthogonal so cosine equals the original-frame cosine); MSE = `mean_db ||x_db − x̂_db||²`; compression ratio = `32 / bpw` vs FP32.

Exact schemes and bit costs (output lines 56–73):

| scheme | reconstruction | bits per 768D vector | bpw | compression vs FP32 |
|---|---|---:|---:|---:|
| `BQ_sign_1bit` | `sign(x)/√768` (fixed global scale) | 768 | 1.000000 | 32.00× |
| `BQ_sign_global_fp16` | `fp16(g)·sign(x)`, `g=(x·sign)/768` | 768 + 16 | 1.020833 | 31.35× |
| `Scalar2_global` | `s* · LEVELS2[digitize(x, s*·THRESH2)]`, `s*=0.04690971` (1.3× `1/√768`) | 1536 | 2.000000 | 16.00× |
| `Scalar2_per24_fp16` | per-24D FP16 optimal scale on Lloyd–Max levels | 1536 + 32×16 | 2.666667 | 12.00× |
| `Leech3_fixed_global` | `g0 · a`, `g0 = 1/√1536` | 768 | 1.000000 | 32.00× |
| `Leech3_per24_fp16` | `fp16(α_b) · a_b`, `α_b=(x_b·a_b)/48` | 768 + 32×16 | 1.666667 | 19.20× |
| `Leech3_global_fp16` | `fp16(g)·a_all`, `g=(x·a_all)/1536` | 768 + 16 | 1.020833 | 31.35× |

`a` denotes the decoded Round-29 int8 Golay-coordinate shell-3 vector (`||a||²=48`); the lattice vector is `a/√8` (`||a/√8||=√6`). Leech nearest directions are found with the imported Round-29 exact structured decoder `r29.decode_lee_ch3`; uint24 indices are produced with `r29.encode_many` and verified with `r29.decode_many` (1,632,000/1,632,000 identical int8 vectors, mismatches=0). Hence shell-3 is a **shape-only** code (fixed radius √6); scale bits are essential. The "1.02 bpw" accounting is exactly 1 global FP16 scale per 768D vector: `(768+16)/768 = 1.020833`, i.e. `16/768 = 0.020833` bpw of scale. Per-24D FP16 scale is `(768+512)/768 = 1.666667` bpw. Codec tables (85,900 bytes) are shared once and are not per-vector.

### 2.3 Results (50,000 DB vectors, 1,000 queries; output lines 56–64)

| scheme | bpw | comp. | Recall@1 | Recall@10 | hit@10 | Mean Cosine Err | top-1 retr. cosine err | MSE | search time (s) | queries/s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `BQ_sign_1bit` | 1.000000 | 32.00× | 0.0710 | 0.2358 | 0.3880 | 0.40012 | 0.62592 | 0.80023 | 5.922 | 169 |
| `BQ_sign_global_fp16` | 1.020833 | 31.35× | 0.0220 | 0.0992 | 0.1240 | 0.40012 | 0.63969 | 0.63826 | 6.679 | 150 |
| `Scalar2_global` | 2.000000 | 16.00× | 0.0910 | 0.2664 | 0.4250 | 0.19281 | 0.48896 | 0.34745 | 5.461 | 183 |
| `Scalar2_per24_fp16` | 2.666667 | 12.00× | 0.2260 | 0.4468 | 0.7170 | 0.10314 | 0.36057 | 0.19542 | 8.228 | 122 |
| `Leech3_fixed_global` | 1.000000 | 32.00× | 0.0990 | 0.2581 | 0.4220 | 0.36652 | 0.61052 | 0.73304 | 6.240 | 160 |
| `Leech3_per24_fp16` | 1.666667 | 19.20× | 0.1520 | 0.3638 | 0.5700 | 0.14653 | 0.37139 | 0.27152 | 3.137 | 319 |
| `Leech3_global_fp16` | 1.020833 | 31.35× | 0.0200 | 0.1040 | 0.1340 | 0.36652 | 0.62502 | 0.59650 | 1.884 | 531 |

Measured codec / encoder throughput (output lines 43–46):
- Round-29 structured Leech NN on 50,000 DB vectors = 1,600,000 24D blocks: **367.02 s = 229.389 µs/block = 4,359.4 blocks/s**.
- Query Leech NN encode-only on 1,000 queries = 32,000 blocks: **9.493 s = 105.3 queries/s** (includes no search).
- uint24 encode 1,632,000 blocks: **0.269 s = 6,074,828 blocks/s**; uint24 decode 1,632,000 blocks: **0.184 s = 0.1128 µs/vec = 8,868,760 vec/s** (codec index range min=6, max=16,773,116 < 16,773,120).
- Search throughput in the table is 122–531 queries/s under shared-machine load average 50–94; treat these as lower-bound wall-clock numbers, not optimized production latency.

### 2.4 Scale-sharing crossover (G consecutive 24D blocks share one FP16 scale)

`bpw(G) = 1 + 16/(24G)`. G=1 is per-24D (1.6667 bpw); G=32 is one global FP16 scale per 768D vector (1.020833 bpw). Output lines 75–84:

| G blocks per scale | bpw | Recall@1 | Recall@10 | hit@10 | relative R@10 loss vs G=1 |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.666667 | 0.1520 | 0.3638 | 0.5700 | 0.00% |
| 2 | 1.333333 | 0.1150 | 0.3027 | 0.4650 | 16.79% |
| 4 | 1.166667 | 0.0740 | 0.2317 | 0.3520 | 36.31% |
| 8 | 1.083333 | 0.0520 | 0.1769 | 0.2650 | 51.38% |
| 16 | 1.041667 | 0.0300 | 0.1358 | 0.1850 | 62.67% |
| 32 | 1.020833 | 0.0200 | 0.1040 | 0.1340 | 71.41% |

Global(G=32) minus per-24D(G=1): **−0.2598** Recall@10 absolute (**71.41%** relative loss). **3% loss is already exceeded at G=2 (16.79%)**, so on this grid the crossover is between G=1 (1.6667 bpw) and G=2 (1.3333 bpw). One global scale is therefore **not realistic** for these embeddings: per-block RHT leaves a 119× block energy ratio, and a single gain cannot represent both high- and low-energy 24D blocks. (For the fixed-scale 1.0000 bpw variant, the mean cosine error 0.36652 is the same as the global-FP16 variant's 0.36652 because cosine is scale-invariant, but Recall@10 is 0.2581 vs 0.1040 because the per-vector MSE-optimal gain reweights database vectors during inner-product search.)

### 2.5 H2A falsification verdicts

- **H2A-1 — "uint24 Leech shell-3 at 1.02 bpw beats 1-bit BQ by >+15% Recall@10": FAIL.** `Leech3_global_fp16` R@10 = 0.1040 vs `BQ_sign_1bit` 0.2358: Δ = **−0.1318** absolute, **−55.89%** relative. Even with unit-normalized decoding (equivalent ranking to `Leech3_fixed_global`, 1.0000 bpw): 0.2581 vs 0.2358 = **+0.0223** absolute, **+9.46%** relative, still below +15%.
- **H2A-1b — "Leech at 1.67 bpw beats 1-bit BQ by >+15% Recall@10": relative PASS, absolute FAIL.** `Leech3_per24_fp16` R@10 = 0.3638 vs BQ 0.2358: Δ = **+0.1280** absolute, **+54.28%** relative. The +15% relative criterion passes; an absolute +0.15 Recall@10 criterion fails (`0.1280 < 0.15`). (Output line 90's boolean `H2A-1 ... absolute=False; relative=False` is evaluated on the 1.02-bpw global variant; the per-24D numbers are printed on lines 89 and 92.)
- **H2A-2 — "1-global-scale Leech loses >3% Recall@10 vs per-24D-scale": CONFIRMED.** R@10 0.3638 → 0.1040 = **+71.41% relative loss** (0.2598 absolute); >3% occurs already at G=2 (1.3333 bpw) with **16.79%** loss.
- **H2A-3 — "Leech matches/beats 2-bit scalar at lower memory": PARTIAL.** Leech per-24D (1.666667 bpw, 19.2×) beats `Scalar2_global` (2.000000 bpw, 16×) by **+0.0974** R@10 (0.3638 vs 0.2664). It **loses** to `Scalar2_per24_fp16` (2.666667 bpw, 12×) by **−0.0830** R@10 (0.3638 vs 0.4468) and also has higher Mean Cosine Error than both 2-bit scalar schemes (0.14653 vs 0.19281 / 0.10314). Leech at 1.0208 bpw loses to both scalar-2-bit variants.

## 3. H2B — Automated Model A / Model B transformer layer router

### 3.1 Setup, Hessians, and exact SQNR definition

- 12 synthetic layers in a 24D block frame: six Model-A-like layers `layer0.self_attn.q_proj`, `layer1.self_attn.k_proj`, `layer2.self_attn.v_proj`, `layer3.self_attn.o_proj`, `layer4.mlp.gate_proj`, `layer5.mlp.up_proj`, and six Model-B-like layers `layer6.mlp.down_proj`, `layer7.residual`, `layer8.mlp.down_proj`, `layer9.residual`, `layer10.mlp.down_proj`, `layer11.residual`.
- Channel Hessian diagonal `h_i = i^(−α) / mean_j(j^(−α))`, `i=1..24`, with `tr(Q)=24` for every layer.
- **Model A:** original-frame channel Hessian `H_ch = diag(h)`; post-RHT effective Hessian `Q = H24 diag(h) H24^T`. Exactly `diag(Q)=1`, so `κ_diag = max_i Q_ii / mean_i Q_ii = 1.000000`. In the original weight frame `H_W = R^T Q R = diag(h)` (R = H24 diag(signs)). All six Model-A layers use `α=2.0` (the Round-29 Model-A α=2 regime where Leech beats E8); `h_max/h_min=576.00`, eigenvalues `[0.0260, 14.9614]`, max off-diagonal 0.9156.
- **Model B:** post-RHT effective Hessian `Q = diag(h)` (heavy-tailed diagonal in the quantization frame). `κ_diag = max(h) = 24/Σ_{i=1}^{24} i^(−α)`; the six Model-B layers use `α ∈ {0.5, 1.0, 1.5, 2.0, 2.5, 3.0}` giving `κ_diag = {2.843834, 6.356003, 10.867915, 14.961442, 17.964189, 19.979616}` and `h_max/h_min = {4.90, 24.00, 117.58, 576.00, 2821.81, 13824.00}`.
- **Sensitivity probe (not one of the 12 layers):** Model A with `α=1.0` (`κ_diag=1.000000`, `h_max/h_min=24.00`), to test whether `κ_diag=1` implies Leech-friendliness.
- **Quantizers:**
  - `Leech_fp16`: exact Hessian-weighted nearest neighbour over all 8,386,560 shell-3 directions via imported `r29.leech_weighted_gain_shape`, per-block FP16 projection gain = **1.666667 bpw** (24 bits/24D + 16/24).
  - `Leech_idx`: same exact index with continuous oracle projection gain, no gain bits = **1.000000 bpw**.
  - `E8_2bit`: imported Round-29 `gen_E8(6)` + `make_e8_codebook` 65,536-point E8 codebook (shells 0..5 = 56,881 plus 8,655 balanced shell-6 points, seed 2804), 16 bits/8D = **2.000000 bpw**; per-layer global scale optimized on 128 validation blocks over `[0.80, 0.85, 0.90, 0.95, 1.00, 1.05, 1.10]` via `r29.optimize_scale`; selection via `r29.quant_codebook_blocks` using the marginal 8D sub-block Hessian.
- **Exact SQNR:** for layer ℓ, `err_ℓ = Σ_n (X_n − X̂_n)^T Q_ℓ (X_n − X̂_n)`, `sig_ℓ = Σ_n X_n^T Q_ℓ X_n`, `SQNR_ℓ = 10 log10(sig_ℓ/err_ℓ)`; aggregate `SQNR = 10 log10(Σ_ℓ sig_ℓ / Σ_ℓ err_ℓ)`. The weighted proxy error is `||Q^(1/2)(X−X̂)||_F² = ||H_W^(1/2)(W−Ŵ)||_F²` with `H_W = R^T Q R`; the two forms agree to max relative difference **4.076e-14** across the checked blocks (output line 157). E8 global scales chosen per setting: A1 1.0000, A2 0.8500, B0.5 1.0000, B1 1.0000, B1.5 0.9500, B2 0.9500, B2.5 0.9500, B3 0.9000.
- Sample sizes: `N_H2B=256` evaluation blocks per distinct Hessian setting (one shared block set `X ~ N(0,I_24)`, seed 3004, paired across settings), `N_H2B_VAL=128` validation blocks (seed 3006), RHT signs seed 3005; RHT roundtrip max error `1.776e-15`.

### 3.2 Per-setting Hessian-weighted results (output lines 116–154)

| model | α | κ_diag | h_max/h_min | SQNR Leech fp16 (dB) | SQNR E8 (dB) | E8 − Leech (dB) | unweighted SQNR_F Leech / E8 (dB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 1.0 (probe) | 1.000000 | 24.00 | 7.4347 | 10.9755 | **+3.5408** | 4.6698 / 10.1046 |
| A | 2.0 | 1.000000 | 576.00 | 13.2006 | 13.0098 | **−0.1908** | 3.1301 / 8.4928 |
| B | 0.5 | 2.843834 | 4.90 | 5.9688 | 10.5770 | **+4.6082** | 5.3109 / 10.4956 |
| B | 1.0 | 6.356003 | 24.00 | 7.3211 | 10.9385 | **+3.6173** | 4.6911 / 10.3389 |
| B | 1.5 | 10.867915 | 117.58 | 9.5806 | 11.8766 | **+2.2960** | 3.9655 / 10.1805 |
| B | 2.0 | 14.961442 | 576.00 | 12.3982 | 13.0114 | **+0.6132** | 3.3200 / 10.0227 |
| B | 2.5 | 17.964189 | 2821.81 | 15.2792 | 14.0687 | **−1.2104** | 2.8703 / 9.9211 |
| B | 3.0 | 19.979616 | 13824.00 | 17.9367 | 15.1828 | **−2.7539** | 2.4289 / 9.5485 |

All selected shell-3 directions passed codec encode→decode with **0 mismatches**.

### 3.3 12-layer table (output lines 159–174)

| layer | model | α | κ_diag | SQNR Leech idx (dB) | SQNR Leech fp16 (dB) | SQNR E8 (dB) | E8 − Leech16 (dB) | route at τ=2 |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| layer0.self_attn.q_proj | A | 2.00 | 1.0000 | 13.2006 | 13.2006 | 13.0098 | −0.1908 | Leech |
| layer1.self_attn.k_proj | A | 2.00 | 1.0000 | 13.2006 | 13.2006 | 13.0098 | −0.1908 | Leech |
| layer2.self_attn.v_proj | A | 2.00 | 1.0000 | 13.2006 | 13.2006 | 13.0098 | −0.1908 | Leech |
| layer3.self_attn.o_proj | A | 2.00 | 1.0000 | 13.2006 | 13.2006 | 13.0098 | −0.1908 | Leech |
| layer4.mlp.gate_proj | A | 2.00 | 1.0000 | 13.2006 | 13.2006 | 13.0098 | −0.1908 | Leech |
| layer5.mlp.up_proj | A | 2.00 | 1.0000 | 13.2006 | 13.2006 | 13.0098 | −0.1908 | Leech |
| layer6.mlp.down_proj | B | 0.50 | 2.8438 | 5.9688 | 5.9688 | 10.5770 | +4.6082 | E8 |
| layer7.residual | B | 1.00 | 6.3560 | 7.3211 | 7.3211 | 10.9385 | +3.6173 | E8 |
| layer8.mlp.down_proj | B | 1.50 | 10.8679 | 9.5806 | 9.5806 | 11.8766 | +2.2960 | E8 |
| layer9.residual | B | 2.00 | 14.9614 | 12.3982 | 12.3982 | 13.0114 | +0.6132 | E8 |
| layer10.mlp.down_proj | B | 2.50 | 17.9642 | 15.2792 | 15.2791 | 14.0687 | −1.2104 | E8 |
| layer11.residual | B | 3.00 | 19.9796 | 17.9367 | 17.9367 | 15.1828 | −2.7539 | E8 |

Notable: the router wrongly sends `layer10` and `layer11` to E8 (κ is largest there, yet Leech wins by up to 2.75 dB), and it sends all Model-A layers to Leech even though Leech only beats E8 because α=2.0 provides strong off-diagonal anisotropy.

### 3.4 Aggregate Pareto results (output lines 176–207)

- `pure Leech_fp16`: BPW 1.666667, SQNR **11.0368 dB**, weighted error 5657.1867.
- `pure E8_2bit`: BPW 2.000000, SQNR **12.6387 dB**, weighted error 3912.1093.
- `oracle per-layer (min error)`: error 3692.1809, SQNR **12.8900 dB** (oracle − router = +0.1655 dB).
- **Router at τ=2.0** (6/12 Leech): BPW **1.833333**, weighted error **3835.6506**, SQNR **12.7245 dB**. Chord between pure Leech and pure E8 at BPW 1.833333: error **4784.6480** (SQNR **11.7643 dB**, derived from the printed endpoints); dominance **+0.9601 dB** → **STRICTLY DOMINATES**.

Threshold sweep (`route to Leech iff κ_diag <= τ`; output lines 182–199):

| τ | # Leech | BPW_eff | error_eff | SQNR (dB) | chord error | dominance (dB) | strictly dominates |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.5 | 0 | 2.000000 | 3912.1093 | 12.6387 | 3912.1093 | +0.0000 | False |
| **1 / 2** | **6** | **1.833333** | **3835.6506** | **12.7245** | **4784.6480** | **+0.9601** | **True** |
| 2.843834 / 4 / 6 | 7 | 1.805556 | 4849.9848 | 11.7055 | 4930.0711 | +0.0711 | True |
| 6.356003 / 8 / 10 | 8 | 1.777778 | 5483.6706 | 11.1721 | 5075.4942 | −0.3359 | False |
| 10.867915 / 12 / 14.961442 | 9 | 1.750000 | 5755.1764 | 10.9623 | 5220.9174 | −0.4231 | False |
| 17 / 17.964189 | 10 | 1.722222 | 5800.6564 | 10.9281 | 5366.3405 | −0.3380 | False |
| 19 / 19.979616 | 11 | 1.694444 | 5743.2734 | 10.9713 | 5511.7636 | −0.1787 | False |
| 25 | 12 | 1.666667 | 5657.1867 | 11.0368 | 5657.1867 | −0.0000 | False |

Secondary accounting (Leech index-only 1.000000 bpw with oracle continuous gain): pure Leech 11.0369 dB at 1.0 bpw; router τ=2 at **1.5 bpw** has error 3835.6490, SQNR 12.7245 dB, chord error 4784.6465 → dominance **+0.9601 dB**, strictly dominates.

### 3.5 H2B verdicts and exact failure modes

- **PASS** for the specific router `κ_diag <= 2` on this suite: BPW_eff=1.833333, SQNR 12.7245 dB, dominance **+0.9601 dB** over the pure-Leech/pure-E8 chord (and router also has higher SQNR than pure E8 12.6387 dB at lower BPW). It is **not** a universal router: most other thresholds are dominated by the chord.
- **PASS** for the router's selected shell-3 codec parity (0 mismatches) and original-frame Hessian equivalence (4.076e-14 relative).
- **FAIL / caveat 1 (κ=1 ambiguity):** the sensitivity probe Model A α=1.0 has the same `κ_diag=1.000000` as Model A α=2.0 but E8 beats Leech by **+3.5408 dB** (7.4347 vs 10.9755 dB). A κ_diag-only rule routes it to Leech. Replacing the six α=2 Model-A layers by α=1 layers (derived from the printed probe and Model-B rows) gives router error 727.5505 vs chord 650.1946 → **−0.4882 dB dominance**, i.e. the router fails in that regime.
- **FAIL / caveat 2 (non-monotone κ):** at Model B α=2.5 and 3.0, Leech beats E8 by **+1.2104** and **+2.7539 dB** despite having the largest κ_diag; the monotone κ threshold sends those layers to E8 and gives up 0.1655 dB relative to the per-layer oracle (12.8900 vs 12.7245 dB).

## 4. Overall falsification summary

| hypothesis | criterion | measured | verdict |
|---|---|---|---|
| Codec parity with Round 29 | 85,900-byte tables, hash match, 1000 random shell-3 encode/decode, 0 mismatches | 85,900 B; SHA-256 match; 1000/1000 both ways; exhaustive 0/16,773,120 | **PASS** |
| H2A-1a Leech 1.02 bpw > BQ +15% R@10 | >+15% (relative and/or absolute) | R@10 0.1040 vs 0.2358: −0.1318 abs, −55.89% rel | **FAIL** |
| H2A-1b Leech 1.67 bpw > BQ +15% R@10 | relative +15% | 0.3638 vs 0.2358: +0.1280 abs, +54.28% rel | **PASS relative; FAIL absolute (+0.15)** |
| H2A-2 global scale loses >3% R@10 vs per-24D | >3% relative | 0.1040 vs 0.3638: 71.41% loss; >3% already at G=2 (16.79%) | **CONFIRMED** |
| H2A-3 Leech ≥ 2-bit scalar at lower memory | R@10 compare | beats Scalar2_global (0.3638 vs 0.2664); loses to Scalar2_per24 (0.3638 vs 0.4468) | **PARTIAL** |
| H2B router strictly dominates pure Leech/E8 Pareto frontier | router above chord at same BPW | router 12.7245 dB @1.8333 vs chord 11.7643 dB @1.8333: +0.9601 dB; fails at τ≥6.356 and at Model A α=1.0 | **PASS at τ≈1–2.84; qualified** |

## 5. Caveats, limitations, and reproducibility

1. **Synthetic embeddings only.** The 768D database is generated exactly as specified in §2.1 (clustered, unit-normalized, Zipfian λ_i ∝ i^(−1), 128 clusters, seed 3002). No real embedding model, real RAG corpus, or downstream answer quality is measured. Recall@10 is over the synthetic exact top-10.
2. **Per-block RHT, not global 768D RHT.** Each 24D block uses the same fixed random signs and the normalized Paley H24; this matches the 24D block codec and preserves the 119× block-energy heterogeneity of the anisotropic data. A global 768D Hadamard would redistribute energy across blocks and reduce the global-scale penalty; our per-block RHT is the conservative block-codec setting and is the one that exposes the fixed-radius shell-3 shape-only limitation.
3. **Per-vector scale vs per-block scale.** Shell-3 has fixed radius √6, so every 24D block needs an amplitude. "1 global scale" is literally 1 FP16 scale per 768D vector = 16/768 = 0.020833 bpw (1.020833 bpw total, 31.35× vs FP32). It loses 71.41% Recall@10 relative to per-24D FP16 scale because block energies vary by 119×. A fixed global scale (no per-vector bits, 1.000000 bpw) achieves R@10 0.2581 / Mean Cosine Error 0.36652; the per-vector MSE-optimal gain has the same cosine error but a worse retrieval ranking (R@10 0.1040) unless reconstructions are renormalized (which reduces it to the fixed-scale ranking).
4. **Asymmetric retrieval.** Queries remain float32 in all recall numbers; query Leech NN encoding is timed separately (105.3 queries/s under load) and is not included in search qps. Symmetric quantized-query search would lower recall further for every scheme.
5. **Timing noise.** The machine was heavily shared (load average 50–94, 16 threads). Codec decode measured 0.1128 µs/vec (8.87M vec/s) vs Round-29's 0.0538 µs/vec on a quieter machine; search query rates 122–531 q/s are likewise load-dependent. The stable throughput conclusions are: Round-29 codec decode is ~10⁷ vec/s; Round-29 structured Leech NN is ~230 µs/block (4,359 blocks/s) here; exact weighted Leech scan is ~130–226 ms/block under load.
6. **H2B symmetric Hessian details.** Model A is post-RHT diagonal-flat (κ_diag=1) with strong off-diagonal anisotropy; Model B is post-RHT diagonal heavy-tailed. E8's weighted NN uses only the marginal 8×8 sub-block Hessian per 8D sub-block (Round-29 convention), while Leech uses the full 24×24 Q. E8's global scale is re-optimized per layer on a separate 128-block validation set; Leech uses an exact 8,386,560-direction weighted scan per setting. `N_H2B=256` blocks per setting means the Leech/E8 SQNR values have finite-sample noise of order 0.1–0.2 dB (e.g., Model A α=2 Leech advantage is +0.1908 dB here vs +0.4463 dB in Round-29 at N=1024). Paired comparisons use the same blocks.
7. **H2B router family.** The router only sees `κ_diag` and has a single threshold. As §3.5 documents, it is not sufficient to distinguish Model A α=1 from α=2 (both κ=1) nor to detect that very heavy-tailed Model B layers (α≥2.5) favor Leech; the Pareto PASS is for the designed τ∈[1, 2.8438) threshold and this suite.
8. **Codec scope.** The codec is the exact 85,900-byte Round-29 uint24 Golay rank/unrank bijection on all 16,773,120 shell-3 vectors; no materialized 16.77M-vector table is used. `~/lean` was read-only and untouched.

## 6. Output map and reproduce command

Output `experiments/output_round30_leech24_rag_router.txt`:
- lines 1–8: header, environment, seeds, quick-mode flag.
- lines 10–27 `[1]`: codec parity (table hashes, 1000-vector roundtrip, exhaustive check).
- lines 29–40 `[2]`: H2A data generation and ground-truth check.
- lines 42–46 `[3]`: Leech NN encoding, uint24 encode/decode throughput, parity.
- lines 48–73 `[4]`: H2A metrics for all 7 schemes and exact bit accounting.
- lines 75–84 `[5]`: scale-sharing crossover G=1..32.
- lines 86–94 `[6]`: H2A falsification verdicts.
- lines 96–107 `[7]`: H2B setup and formulas.
- lines 109–112 `[8]`: Round-29 codebook construction.
- lines 114–157 `[9]`: H2B per-setting evaluation (8 settings, 256 blocks each) and codec/frame checks.
- lines 159–207 `[10]`: H2B 12-layer table, aggregate endpoints, threshold/Pareto sweep, secondary accounting.
- lines 209–221 `[11]`: final summary and runtime.

```bash
cd ~/newmath
python3 experiments/round30_leech24_rag_router.py \
  > experiments/output_round30_leech24_rag_router.txt
```

Exit code 0; total runtime **962.15 s** on this shared 16-thread CPU. `~/lean` was never modified.
