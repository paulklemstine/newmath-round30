#!/usr/bin/env python3
"""
Round 30 / Track 2 (Application 2 Phase 3):
  H2A: uint24 Leech-24 vector-DB / RAG compression on clustered anisotropic 768D embeddings
  H2B: Automated Model A / Model B transformer layer router (24D Leech shell-3 vs 8D E8)

Reuses the exhaustively verified 85,900-byte uint24 Golay rank/unrank codec from
experiments/round29_llm_turyn_hessian.py (imported, not reimplemented).
All new files are written under ~/newmath; ~/lean is never touched.
"""

import hashlib
import math
import os
import sys
import time
from collections import Counter

import numpy as np
from numba import njit, prange

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import round29_llm_turyn_hessian as r29

try:
    import numba
    NUMBA_VERSION = numba.__version__
    NUMBA_THREADS = numba.get_num_threads()
except Exception:  # pragma: no cover
    numba = None
    NUMBA_VERSION = "unavailable"
    NUMBA_THREADS = -1


# ---------------------------------------------------------------------------
# Seeded constants (Round 30 Track 2)
# ---------------------------------------------------------------------------
SEED_CODEC_PARITY = 3001
SEED_RAG_DATA = 3002
SEED_RAG_RHT = 3003
SEED_H2B_DATA = 3004
SEED_H2B_RHT = 3005
SEED_H2B_VAL = 3006

# H2A
D_EMB = 768
D_BLK = 24
N_BLK = D_EMB // D_BLK            # 32
N_DB = 50000
N_QUERY = 1000
ALPHA_ZIPF = 1.0                  # lambda_i proportional to i^(-alpha)
N_CLUSTERS = 128
CLUSTER_SCALE = 1.0
NOISE_SCALE = 1.0
TOP_K = 10

# H2B
D_LAYER = 24
N_H2B = 256                       # evaluation blocks per distinct Hessian setting
N_H2B_VAL = 128                   # validation blocks for E8 global-scale search
E8_GRID = np.linspace(0.80, 1.10, 7)

if os.environ.get("ROUND30_QUICK") == "1":
    N_DB = int(os.environ.get("ROUND30_Q_N_DB", 2000))
    N_QUERY = int(os.environ.get("ROUND30_Q_N_Q", 100))
    N_H2B = int(os.environ.get("ROUND30_Q_N_H2B", 32))
    N_H2B_VAL = int(os.environ.get("ROUND30_Q_N_H2B_VAL", 32))

EXPECTED_CODEC_BYTES = 85900
EXPECTED_TABLE_SHA256 = (
    "e7d3820defd865c667a3d1dd82c341e22980e5a3ca0984e74b9f872f7258558b"
)


def log(*args):
    print(*args, flush=True)


# ---------------------------------------------------------------------------
# Small utilities
# ---------------------------------------------------------------------------
def topk_sorted(S, k):
    """Return indices of the k largest entries per row, sorted descending."""
    part = np.argpartition(-S, k - 1, axis=1)[:, :k]
    rows = np.arange(S.shape[0])[:, None]
    vals = S[rows, part]
    order = np.argsort(-vals, axis=1)
    return part[rows, order]


def recall_stats(ret, gt):
    """ret, gt: (nq, k) integer index arrays, columns sorted descending."""
    nq, k = ret.shape
    r1 = float(np.mean(ret[:, 0] == gt[:, 0]))
    match = (ret[:, :, None] == gt[:, None, :])   # (nq, k, k)
    rk = float(match.any(axis=2).sum() / (nq * k))
    hit10 = float(np.mean(match[:, :, 0].any(axis=1)))
    return r1, rk, hit10


def mean_cos_error(X, Xh):
    Xd = X.astype(np.float64)
    Xhd = Xh.astype(np.float64)
    dot = np.sum(Xd * Xhd, axis=1)
    nx = np.linalg.norm(Xd, axis=1)
    nh = np.linalg.norm(Xhd, axis=1)
    cos = dot / np.maximum(nx * nh, 1e-30)
    return float(np.mean(1.0 - cos)), float(np.mean(cos))


def mse_per_vector(X, Xh):
    d = X.astype(np.float64) - Xh.astype(np.float64)
    return float(np.mean(np.sum(d * d, axis=1)))


def rht_blocks_forward(X, signs, H):
    """X: (N, D) -> blockwise RHT: per 24D block ((x * s) @ H^T)."""
    N = X.shape[0]
    Xr = X.reshape(N, N_BLK, D_BLK).astype(np.float64)
    Xr = Xr * signs[None, :, :]
    return (Xr @ H.T).reshape(N, D_EMB)


def rht_blocks_inverse(X, signs, H):
    N = X.shape[0]
    Xr = X.reshape(N, N_BLK, D_BLK).astype(np.float64)
    Xr = (Xr @ H) * signs[None, :, :]
    return Xr.reshape(N, D_EMB)


def score_queries(Q32, Xhat32, k=TOP_K, chunk=100):
    """Exact max-inner-product search of float queries against dequantized DB."""
    nq = Q32.shape[0]
    out = np.empty((nq, k), dtype=np.int64)
    for st in range(0, nq, chunk):
        en = min(nq, st + chunk)
        S = Q32[st:en] @ Xhat32.T
        out[st:en] = topk_sorted(S, k)
    return out


# ---------------------------------------------------------------------------
# H2A synthetic clustered anisotropic RAG embeddings
# ---------------------------------------------------------------------------
def make_rag_dataset(seed, n_db, n_query, d=D_EMB, alpha=ALPHA_ZIPF,
                      n_clusters=N_CLUSTERS, cluster_scale=CLUSTER_SCALE,
                      noise_scale=NOISE_SCALE):
    rng = np.random.default_rng(seed)
    lam = np.arange(1, d + 1, dtype=np.float64) ** (-alpha)
    lam = lam / lam.mean()          # mean(lambda) = 1, sum = d
    sqrt_lam = np.sqrt(lam)
    centers = rng.normal(size=(n_clusters, d)) * sqrt_lam * cluster_scale

    def sample(n):
        cid = rng.integers(0, n_clusters, size=n)
        X = centers[cid] + rng.normal(size=(n, d)) * sqrt_lam * noise_scale
        X /= np.linalg.norm(X, axis=1, keepdims=True)
        return X.astype(np.float32)

    DB = sample(n_db)
    Q = sample(n_query)
    eff_dim = float((lam.sum() ** 2) / np.sum(lam ** 2))
    return DB, Q, lam, eff_dim


# ---------------------------------------------------------------------------
# H2B layer definitions
# ---------------------------------------------------------------------------
def make_layer_q(model, alpha, H):
    """Hessian Q in the post-RHT quantization frame.
    Model A: channel Hessian diag(h) in original frame, rotated Q = H diag(h) H^T
             (diagonal exactly 1 -> kappa_diag = 1).
    Model B: post-RHT effective Hessian Q = diag(h) (heavy-tailed diagonal,
             kappa_diag = max(h)/mean(h) = max(h)).
    h_i = i^(-alpha) / mean_j(j^(-alpha)), so trace(Q) = 24."""
    h = np.arange(1, D_LAYER + 1, dtype=np.float64) ** (-alpha)
    h = h / h.mean()
    if model == "A":
        Q = H @ np.diag(h) @ H.T
    elif model == "B":
        Q = np.diag(h)
    else:
        raise ValueError(model)
    Q = 0.5 * (Q + Q.T)
    return Q, h


def kappa_diag(Q):
    dg = np.diag(Q)
    return float(dg.max() / dg.mean())


# 12-layer synthetic transformer suite: 6 Model-A-like (attention q/k/v/o, MLP gate/up)
# and 6 Model-B-like (down_proj / residual).
# Model A layers are post-RHT diagonal-equalized (kappa_diag = 1) with strong
# off-diagonal anisotropy alpha_A = 2.0 (the Round-29 Model A alpha=2.0 regime
# where Leech beats E8).  The Model A alpha=1.0 "well-equalized spectrum" probe
# below is evaluated as a sensitivity setting but is not one of the 12 layers.
LAYER_SPECS = [
    ("layer0.self_attn.q_proj", "A", 2.0),
    ("layer1.self_attn.k_proj", "A", 2.0),
    ("layer2.self_attn.v_proj", "A", 2.0),
    ("layer3.self_attn.o_proj", "A", 2.0),
    ("layer4.mlp.gate_proj", "A", 2.0),
    ("layer5.mlp.up_proj", "A", 2.0),
    ("layer6.mlp.down_proj", "B", 0.5),
    ("layer7.residual", "B", 1.0),
    ("layer8.mlp.down_proj", "B", 1.5),
    ("layer9.residual", "B", 2.0),
    ("layer10.mlp.down_proj", "B", 2.5),
    ("layer11.residual", "B", 3.0),
]

EXTRA_PROBE_SPECS = [
    ("layer.self_attn.q_proj (A sensitivity)", "A", 1.0),
]

BPW_LEECH_INDEX = 24.0 / 24.0                    # 1.000000
BPW_LEECH_FP16 = 1.0 + 16.0 / 24.0               # 1.666667
BPW_E8 = 16.0 / 8.0                              # 2.000000


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    t_start = time.time()
    log("=" * 78)
    log("ROUND 30 TRACK 2: uint24 LEECH-24 VECTOR-DB / RAG COMPRESSION (H2A) AND")
    log("AUTOMATED MODEL A / MODEL B TRANSFORMER LAYER ROUTER (H2B)")
    log("=" * 78)
    log(f"Python {sys.version.split()[0]}  numpy {np.__version__}  numba {NUMBA_VERSION}")
    log(f"numba threads = {NUMBA_THREADS}")
    log(f"seeds: codec_parity={SEED_CODEC_PARITY}, rag_data={SEED_RAG_DATA}, "
        f"rag_rht={SEED_RAG_RHT}, h2b_data={SEED_H2B_DATA}, "
        f"h2b_rht={SEED_H2B_RHT}, h2b_val={SEED_H2B_VAL}")
    log(f"quick mode = {os.environ.get('ROUND30_QUICK') == '1'}")

    # ==================================================================
    # [1] CODEC PARITY WITH ROUND 29 (imported codec)
    # ==================================================================
    log("\n[1] CODEC PARITY CHECK vs Round 29 uint24 Leech shell-3 codec")
    tab = r29.build_codec_tables()
    nbytes = r29.codec_table_bytes(tab)
    hsh = hashlib.sha256()
    for key in ("words", "octad_m", "dodecad_m", "msg_to_oct", "msg_to_dod",
                "triples", "triple_rank"):
        a = np.ascontiguousarray(tab[key])
        log(f"  table {key:12s} dtype={str(a.dtype):7s} shape={str(a.shape):14s} "
            f"bytes={a.nbytes:6d} sha256={hashlib.sha256(a.tobytes()).hexdigest()[:16]}")
        hsh.update(a.tobytes())
    table_hash = hsh.hexdigest()
    log(f"  codec tables total = {nbytes} bytes = {nbytes/1024.0:.2f} KB "
        f"(expected {EXPECTED_CODEC_BYTES})")
    log(f"  combined table SHA-256 = {table_hash}")
    log(f"  expected SHA-256       = {EXPECTED_TABLE_SHA256}")
    log(f"  table bytes exact match = {nbytes == EXPECTED_CODEC_BYTES}; "
        f"table SHA-256 exact match = {table_hash == EXPECTED_TABLE_SHA256}")
    log(f"  constants: N_SHELL3={r29.N_SHELL3}, OFF_B={r29.OFF_B}, "
        f"OFF_C={r29.OFF_C}, OFF_D={r29.OFF_D}; class sizes "
        f"A={r29.N_A}, B={r29.N_B}, C={r29.N_C}, D={r29.N_D}; "
        f"sum={r29.N_A + r29.N_B + r29.N_C + r29.N_D}")
    wc = Counter(int(w).bit_count() for w in tab["words"])
    log(f"  Golay weight enumerator = {dict(sorted(wc.items()))}")

    # 1000 random shell-3 vectors, independent class sampler -> encode -> decode
    rng_p = np.random.default_rng(SEED_CODEC_PARITY)
    N_PAR = 1000
    Vp = r29.sample_random_shell3(tab, N_PAR, rng_p)
    idx_p = r29.encode_many(Vp, tab["words"], tab["octad_m"],
                             tab["dodecad_m"], tab["msg_to_oct"],
                             tab["msg_to_dod"], tab["triples"],
                             tab["triple_rank"], r29.OFF_B, r29.OFF_C,
                             r29.OFF_D)
    Vp_dec = r29.decode_many(idx_p, tab["words"], tab["octad_m"],
                              tab["dodecad_m"], tab["triples"],
                              r29.OFF_B, r29.OFF_C, r29.OFF_D)
    idx_p2 = r29.encode_many(Vp_dec, tab["words"], tab["octad_m"],
                              tab["dodecad_m"], tab["msg_to_oct"],
                              tab["msg_to_dod"], tab["triples"],
                              tab["triple_rank"], r29.OFF_B, r29.OFF_C,
                              r29.OFF_D)
    ok_vec = int(np.sum(np.all(Vp_dec == Vp, axis=1)))
    ok_idx = int(np.sum(idx_p2 == idx_p))
    in_range = int(np.sum((idx_p >= 0) & (idx_p < r29.N_SHELL3)))
    norm_ok = int(np.sum(np.sum(Vp_dec.astype(np.int32) ** 2, axis=1) == 48))
    log(f"  1000 random shell-3 vectors: encode->decode exact = {ok_vec}/{N_PAR}, "
        f"decode->encode exact = {ok_idx}/{N_PAR}, idx in range = {in_range}/{N_PAR}, "
        f"norm^2==48 = {norm_ok}/{N_PAR}")
    log(f"  1000-vector roundtrip mismatches = "
        f"{(N_PAR - ok_vec) + (N_PAR - ok_idx)}")
    # exhaustive all-index check (cheap, 2.85 s in Round 29)
    t0 = time.time()
    bad, badnorm, cA, cB, cC, cD = r29.check_all_indices(
        tab["words"], tab["octad_m"], tab["dodecad_m"], tab["msg_to_oct"],
        tab["msg_to_dod"], tab["triples"], tab["triple_rank"],
        r29.OFF_B, r29.OFF_C, r29.OFF_D, r29.N_SHELL3)
    log(f"  exhaustive decode->encode over all {r29.N_SHELL3} indices: "
        f"index mismatches={bad}, norm^2!=48={badnorm}, time={time.time()-t0:.3f} s")
    codec_parity_pass = (
        nbytes == EXPECTED_CODEC_BYTES
        and table_hash == EXPECTED_TABLE_SHA256
        and ok_vec == N_PAR and ok_idx == N_PAR and in_range == N_PAR
        and norm_ok == N_PAR and bad == 0 and badnorm == 0
    )
    log(f"  CODEC PARITY PASS = {codec_parity_pass}")

    # ==================================================================
    # [2] H2A DATASET
    # ==================================================================
    log("\n[2] H2A SYNTHETIC CLUSTERED ANISOTROPIC 768D EMBEDDINGS")
    log(f"  generation: lam_i = i^(-{ALPHA_ZIPF}) / mean_j(j^(-{ALPHA_ZIPF})), "
        f"i=1..{D_EMB} (mean lam = 1, sum = {D_EMB})")
    log(f"  centers: {N_CLUSTERS} i.i.d. N(0, diag(lam)) * {CLUSTER_SCALE}; "
        f"point = center[cid] + N(0, diag(lam)) * {NOISE_SCALE}; then L2-normalized")
    log(f"  N_db={N_DB}, N_queries={N_QUERY}, d={D_EMB} = {N_BLK} blocks x {D_BLK}, "
        f"seed={SEED_RAG_DATA}")
    t0 = time.time()
    DB, QRY, lam, eff_dim = make_rag_dataset(
        SEED_RAG_DATA, N_DB, N_QUERY, D_EMB, ALPHA_ZIPF, N_CLUSTERS,
        CLUSTER_SCALE, NOISE_SCALE)
    dt_data = time.time() - t0
    norm_err_db = float(np.max(np.abs(np.linalg.norm(DB, axis=1) - 1.0)))
    norm_err_q = float(np.max(np.abs(np.linalg.norm(QRY, axis=1) - 1.0)))
    log(f"  dataset built in {dt_data:.2f} s; max | ||x|| - 1 |: "
        f"DB={norm_err_db:.3e}, QRY={norm_err_q:.3e}")
    log(f"  lambda_1={lam[0]:.6f}, lambda_{D_EMB}={lam[-1]:.6f}, "
        f"lambda_1/lambda_768={lam[0]/lam[-1]:.1f}, "
        f"effective dim (sum lam)^2/sum lam^2 = {eff_dim:.4f}")
    # block energy profile (sum of lambda in each 24D block)
    blk_lam = lam.reshape(N_BLK, D_BLK).sum(axis=1)
    log(f"  block eigenvalue sums: block0={blk_lam[0]:.3f}, "
        f"block16={blk_lam[16]:.3f}, block31={blk_lam[31]:.3f}, "
        f"max/min={blk_lam.max()/blk_lam.min():.2f}")

    H24 = r29.make_hadamard24()
    log(f"  H24 Paley(q=23) orthogonality max|H H^T - I| = "
        f"{np.max(np.abs(H24 @ H24.T - np.eye(24))):.3e}")
    rng_r = np.random.default_rng(SEED_RAG_RHT)
    signs_blk = (rng_r.integers(0, 2, size=(N_BLK, D_BLK)) * 2 - 1).astype(np.float64)
    log(f"  fixed shared per-block Rademacher signs (seed={SEED_RAG_RHT}), "
        f"shape={signs_blk.shape}; RHT: x_rot = (x * s) H24^T per 24D block")
    t0 = time.time()
    DB_rot = rht_blocks_forward(DB, signs_blk, H24).astype(np.float32)
    Q_rot = rht_blocks_forward(QRY, signs_blk, H24).astype(np.float32)
    rt = rht_blocks_inverse(DB_rot[:64], signs_blk, H24)
    log(f"  stored RHT hidden: {time.time()-t0:.2f} s; inverse roundtrip max err "
        f"(float32) = {np.max(np.abs(rt - DB[:64])):.3e}")

    # exact ground truth on the float (pre-RHT) embeddings, float64 matmul
    t0 = time.time()
    gt = np.empty((N_QUERY, TOP_K), dtype=np.int64)
    DB64 = DB.astype(np.float64)
    Q64 = QRY.astype(np.float64)
    for st in range(0, N_QUERY, 100):
        en = min(N_QUERY, st + 100)
        S = Q64[st:en] @ DB64.T
        gt[st:en] = topk_sorted(S, TOP_K)
    dt_gt = time.time() - t0
    log(f"  exact ground truth (float64 dot product, top-{TOP_K}) in "
        f"{dt_gt:.2f} s; random-chance Recall@10 = {TOP_K}/{N_DB} = "
        f"{TOP_K/N_DB:.6f}")
    # orthogonal-transform check: top-k in rotated float32 frame matches pre-RHT float64 gt
    n_chk = min(100, N_QUERY)
    gt_rot = topk_sorted(
        Q_rot[:n_chk].astype(np.float64) @ DB_rot.astype(np.float64).T, TOP_K)
    gt_match = sum(len(set(gt_rot[i].tolist()) & set(gt[i].tolist()))
                    for i in range(n_chk)) / (n_chk * TOP_K)
    log(f"  RHT-frame ground truth agreement with pre-RHT ground truth "
        f"({n_chk} queries): {gt_match:.6f} (overlap of top-{TOP_K} sets)")

    # ==================================================================
    # [3] H2A LEECH ENCODING via Round-29 structured decoder + uint24 codec
    # ==================================================================
    log("\n[3] H2A LEECH SHELL-3 ENCODING (Round-29 structured NN + uint24 codec)")
    bits24 = np.array([[(int(w) >> i) & 1 for i in range(24)] for w in tab["words"]],
                       dtype=np.int8)
    S_mat = (2 * bits24 - 1).astype(np.int8)
    dodecs = np.array([np.where(bits24[m])[0] for m in tab["dodecad_m"]],
                       dtype=np.int32)
    octads = np.array([np.where(bits24[m])[0] for m in tab["octad_m"]],
                       dtype=np.int32)
    oct_comp = np.array([np.where(bits24[m] == 0)[0] for m in tab["octad_m"]],
                         dtype=np.int32)
    del bits24

    # warm up JIT
    _ = r29.decode_lee_ch3(
        np.zeros((32, 24), dtype=np.float32), S_mat, dodecs, octads, oct_comp)

    n_total_blk = N_DB * N_BLK
    n_tot_all = (N_DB + N_QUERY) * N_BLK
    A_all = np.empty((n_tot_all, 24), dtype=np.int8)
    best_all = np.empty(n_tot_all, dtype=np.float64)
    t0 = time.time()
    chunk_vecs = 2000
    for st in range(0, N_DB, chunk_vecs):
        en = min(N_DB, st + chunk_vecs)
        Xc = np.ascontiguousarray(DB_rot[st:en].reshape(-1, 24), dtype=np.float32)
        A, best = r29.decode_lee_ch3(Xc, S_mat, dodecs, octads, oct_comp)
        A_all[st * N_BLK:en * N_BLK] = A
        best_all[st * N_BLK:en * N_BLK] = best
    dt_enc_db = time.time() - t0
    log(f"  Leech NN on {N_DB} DB vectors = {n_total_blk:,} 24D blocks: "
        f"{dt_enc_db:.2f} s = {dt_enc_db/n_total_blk*1e6:.3f} us/block = "
        f"{n_total_blk/dt_enc_db:,.1f} blocks/s")
    t0 = time.time()
    for st in range(0, N_QUERY, chunk_vecs):
        en = min(N_QUERY, st + chunk_vecs)
        Xc = np.ascontiguousarray(Q_rot[st:en].reshape(-1, 24), dtype=np.float32)
        A, best = r29.decode_lee_ch3(Xc, S_mat, dodecs, octads, oct_comp)
        off = n_total_blk + st * N_BLK
        A_all[off:off + (en - st) * N_BLK] = A
        best_all[off:off + (en - st) * N_BLK] = best
    dt_enc_q = time.time() - t0
    log(f"  Leech NN on {N_QUERY} query vectors = {N_QUERY*N_BLK:,} blocks: "
        f"{dt_enc_q:.3f} s = {N_QUERY/dt_enc_q:,.1f} queries/s "
        f"(encode-only, includes no search)")

    # uint24 encode / decode of all blocks via Round-29 codec
    t0 = time.time()
    idx_all = r29.encode_many(A_all, tab["words"], tab["octad_m"],
                               tab["dodecad_m"], tab["msg_to_oct"],
                               tab["msg_to_dod"], tab["triples"],
                               tab["triple_rank"], r29.OFF_B, r29.OFF_C,
                               r29.OFF_D)
    dt_codec_enc = time.time() - t0
    t0 = time.time()
    A_dec = r29.decode_many(idx_all, tab["words"], tab["octad_m"],
                             tab["dodecad_m"], tab["triples"],
                             r29.OFF_B, r29.OFF_C, r29.OFF_D)
    dt_codec_dec = time.time() - t0
    mism = int(np.sum(np.any(A_dec != A_all, axis=1)))
    log(f"  uint24 encode {n_tot_all:,} blocks: {dt_codec_enc:.3f} s "
        f"({n_tot_all/dt_codec_enc:,.0f} blocks/s)")
    log(f"  uint24 decode {n_tot_all:,} blocks: {dt_codec_dec:.3f} s = "
        f"{dt_codec_dec/n_tot_all*1e6:.4f} us/vec "
        f"({n_tot_all/dt_codec_dec:,.0f} vec/s)")
    log(f"  decoded int8 vectors identical to encoder output: "
        f"{n_tot_all - mism:,}/{n_tot_all:,} (mismatches={mism})")
    log(f"  codec index range check: min={int(idx_all.min())}, "
        f"max={int(idx_all.max())} (valid [0,{r29.N_SHELL3}))")

    A_db = A_dec[:n_total_blk].reshape(N_DB, N_BLK, 24).astype(np.float64)
    best_db = best_all[:n_total_blk].reshape(N_DB, N_BLK)
    A_db_flat = A_dec[:n_total_blk].reshape(N_DB, D_EMB).astype(np.float64)
    Q_rot64 = Q_rot.astype(np.float64)

    # ==================================================================
    # [4] H2A QUANTIZERS AND METRICS
    # ==================================================================
    log(f"\n[4] H2A COMPRESSION SCHEMES: metrics on the {N_DB:,}-vector DB")
    log("  Retrieval protocol: asymmetric distance <q_float, xhat_db> with float32 query")
    log("  (query is NOT quantized for search; query Leech encode cost reported separately).")
    log("  Recall@k = mean_q |Top_k(retrieved) cap Top_k(exact)| / k; "
        f"Recall@1 = argmax match; chance R@10 = {TOP_K/N_DB:.6f}.")
    log("  Mean Cosine Error = mean over all DB vectors of "
        "(1 - cos(x_db, xhat_db)), evaluated in the post-RHT frame")
    log("  (the block RHT is orthogonal, so cosine is identical to the original frame).")
    log("  Compression ratio = 32 / bpw (vs FP32).")

    results = {}

    def eval_scheme(name, Xhat_db, bpw, extra=None):
        Xh32 = np.ascontiguousarray(Xhat_db, dtype=np.float32)
        t0 = time.perf_counter()
        ret = score_queries(Q_rot, Xh32, TOP_K)
        dt_search = time.perf_counter() - t0
        r1, r10, hit10 = recall_stats(ret, gt)
        # cosine/MSE in the common post-RHT frame (orthogonal transform preserves cosine)
        mce, mcos = mean_cos_error(DB_rot, Xh32)
        mse = mse_per_vector(DB_rot, Xh32)
        # retrieval-side cosine of retrieved top-1 (quantized DB vector) vs query
        ret_top1 = Xh32[ret[:, 0]].astype(np.float64)
        cos_ret = np.sum(Q_rot64 * ret_top1, axis=1) / np.maximum(
            np.linalg.norm(ret_top1, axis=1), 1e-30)
        rec_top1_cos_err = float(np.mean(1.0 - cos_ret))
        qps = N_QUERY / dt_search
        rec = dict(name=name, bpw=bpw, compression=32.0 / bpw,
                    recall1=r1, recall10=r10, hit10=hit10,
                    mean_cos_err=mce, mean_cos=mcos,
                    rec_top1_cos_err=rec_top1_cos_err,
                    mse=mse, search_s=dt_search, qps=qps,
                    ms_per_query=1000.0 * dt_search / N_QUERY)
        if extra:
            rec.update(extra)
        results[name] = rec
        log(f"  {name:26s} bpw={bpw:8.6f} comp={32.0/bpw:7.2f}x "
            f"R@1={r1:.4f} R@10={r10:.4f} hit@10={hit10:.4f} "
            f"cosErr={mce:.5f} recCosErr={rec_top1_cos_err:.5f} "
            f"MSE={mse:.5f} search={dt_search:.3f}s ({qps:,.0f} q/s)")
        return rec

    # --- 1-bit Binary Quantization (sign), fixed global scale 1/sqrt(768)
    Xhat_bq = np.where(DB_rot >= 0, 1.0, -1.0).astype(np.float32) / math.sqrt(D_EMB)
    eval_scheme("BQ_sign_1bit", Xhat_bq, 1.0)

    # --- 1-bit BQ + per-vector FP16 global scale (1.020833 bpw control)
    sgn_db = np.where(DB_rot >= 0, 1.0, -1.0)
    g_bq = np.sum(DB_rot.astype(np.float64) * sgn_db, axis=1) / D_EMB
    g_bq_fp16 = g_bq.astype(np.float16).astype(np.float64)
    Xhat_bq_fp16 = (g_bq_fp16[:, None] * sgn_db).astype(np.float32)
    eval_scheme("BQ_sign_global_fp16", Xhat_bq_fp16, 1.0 + 16.0 / D_EMB)

    # --- 2-bit scalar Lloyd-Max, global scale (optimized on 2000 validation vectors)
    sigma0 = 1.0 / math.sqrt(D_EMB)
    val = DB_rot[:min(2000, N_DB)]
    best_s2, best_e2 = sigma0, float("inf")
    for s in sigma0 * np.linspace(0.5, 4.0, 36):
        idxv = np.digitize(val, r29.THRESH2 * s)
        Xv = r29.LEVELS2[idxv] * s
        e = float(np.mean(np.sum((val - Xv) ** 2, axis=1)))
        if e < best_e2:
            best_e2, best_s2 = e, float(s)
    log(f"  2-bit Lloyd-Max global scale search on {val.shape[0]} vectors: "
        f"s*={best_s2:.8f} (theoretical 1/sqrt(768)={sigma0:.8f}, "
        f"ratio={best_s2/sigma0:.5f})")
    idx2 = np.digitize(DB_rot, r29.THRESH2 * best_s2)
    Xhat_s2 = (r29.LEVELS2[idx2] * best_s2).astype(np.float32)
    eval_scheme("Scalar2_global", Xhat_s2, 2.0)

    # --- 2-bit scalar with per-24D FP16 scale (2.6667 bpw)
    L_db = r29.LEVELS2[idx2].reshape(N_DB, N_BLK, D_BLK)
    Xr3 = DB_rot.reshape(N_DB, N_BLK, D_BLK).astype(np.float64)
    den = np.sum(L_db * L_db, axis=2)
    s2_blk = np.sum(Xr3 * L_db, axis=2) / np.maximum(den, 1e-30)
    s2_blk_fp16 = s2_blk.astype(np.float16).astype(np.float64)
    Xhat_s2p = (L_db * s2_blk_fp16[:, :, None]).reshape(N_DB, D_EMB).astype(np.float32)
    eval_scheme("Scalar2_per24_fp16", Xhat_s2p, 2.0 + 16.0 / 24.0)

    # --- Leech shell-3, fixed single global scale (1.000000 bpw)
    g0 = 1.0 / math.sqrt(N_BLK * 48.0)     # ||a_all|| = sqrt(32*48) = sqrt(1536)
    Xhat_lfix = (g0 * A_db_flat).astype(np.float32)
    eval_scheme("Leech3_fixed_global", Xhat_lfix, 1.0,
                 {"global_scale": g0})

    # --- Leech shell-3, per-24D FP16 projection gain (1.666667 bpw)
    alpha_blk = best_db / 48.0            # x_b . a_b / (a_b . a_b)
    s_blk = alpha_blk                      # x_hat = s_blk * a (int8), since ||a||^2=48
    s_blk_fp16 = s_blk.astype(np.float16).astype(np.float64)
    Xhat_l24 = (A_db * s_blk_fp16[:, :, None]).reshape(N_DB, D_EMB).astype(np.float32)
    eval_scheme("Leech3_per24_fp16", Xhat_l24, 1.0 + 16.0 / 24.0)

    # --- Leech shell-3, ONE global FP16 scale per 768D vector (1.020833 bpw)
    sum_best = best_db.sum(axis=1)
    g_vec = sum_best / (N_BLK * 48.0)     # optimal g for x_hat = g * a_all
    g_vec_fp16 = g_vec.astype(np.float16).astype(np.float64)
    Xhat_lg = (A_db_flat * g_vec_fp16[:, None]).astype(np.float32)
    eval_scheme("Leech3_global_fp16", Xhat_lg, 1.0 + 16.0 / D_EMB,
                 {"global_scale_mean": float(g_vec.mean()),
                  "global_scale_max": float(g_vec.max()),
                  "global_scale_min": float(g_vec.min())})

    # exact bit accounting lines
    log("\n  exact bit accounting:")
    log(f"    1-bit BQ sign: 768 bits / 768 dims = 1.000000 bpw "
        f"({32/1.0:.2f}x vs FP32)")
    log(f"    2-bit scalar global: 1536 bits / 768 = 2.000000 bpw "
        f"({32/2.0:.2f}x)")
    log(f"    2-bit scalar per-24D FP16 scale: (1536+32*16)/768 = "
        f"{(1536+32*16)/768:.6f} bpw ({32/((1536+32*16)/768):.2f}x)")
    log(f"    Leech3 index-only + 1 global FP16 scale per 768D vector: "
        f"(768+16)/768 = {(768+16)/768:.6f} bpw ({32/((768+16)/768):.2f}x vs FP32, "
        f"{32/((768+16)/768):.2f}x vs int8)")
    log(f"    Leech3 index-only + per-24D FP16 scale: "
        f"(768+32*16)/768 = {(768+32*16)/768:.6f} bpw "
        f"({32/((768+32*16)/768):.2f}x vs FP32)")
    log(f"    Leech3 fixed single global scale (no per-vector bits): "
        f"768/768 = 1.000000 bpw (32.00x)")
    log(f"    codec tables: {nbytes} bytes = {nbytes/1024:.2f} KB shared once, "
        f"not per vector")

    # ==================================================================
    # [5] H2A SCALE-SHARING CROSSOVER (G blocks share one FP16 scale)
    # ==================================================================
    log("\n[5] H2A SCALE-SHARING CROSSOVER: G consecutive 24D blocks share 1 FP16 scale")
    log("  bpw(G) = 1 + 16/(24 G); G=1 is per-24D (1.6667), G=32 is one global "
        "scale/vector (1.0208)")
    cross_rows = []
    for G in [1, 2, 4, 8, 16, 32]:
        ng = N_BLK // G
        Xh = np.empty((N_DB, D_EMB), dtype=np.float32)
        for v0 in range(0, N_DB, 2000):
            v1 = min(N_DB, v0 + 2000)
            best_g = best_db[v0:v1].reshape(v1 - v0, ng, G).sum(axis=2)
            g_g = best_g / (G * 48.0)
            g_g = g_g.astype(np.float16).astype(np.float64)
            A_g = A_db[v0:v1].reshape(v1 - v0, ng, G, 24)
            Xh[v0:v1] = (A_g * g_g[:, :, None, None]).reshape(v1 - v0, D_EMB)
        ret = score_queries(Q_rot, Xh, TOP_K)
        r1, r10, hit10 = recall_stats(ret, gt)
        bpw = 1.0 + 16.0 / (24.0 * G)
        cross_rows.append((G, bpw, r1, r10, hit10))
        log(f"  G={G:2d} blocks/scale  bpw={bpw:.6f}  R@1={r1:.4f}  "
            f"R@10={r10:.4f}  hit@10={hit10:.4f}")
    rec_G1 = [r for r in cross_rows if r[0] == 1][0]
    rec_G32 = [r for r in cross_rows if r[0] == 32][0]
    loss_abs = rec_G1[3] - rec_G32[3]
    loss_rel = loss_abs / max(rec_G1[3], 1e-12)
    log(f"  global(G=32) versus per-24D(G=1): R@10 drop = {loss_abs:+.4f} absolute "
        f"= {100.0*loss_rel:+.2f}% relative")
    # exact crossover: first G where relative drop exceeds 3%
    cross3 = None
    for (G, bpw, r1, r10, h10) in cross_rows:
        rel = (rec_G1[3] - r10) / max(rec_G1[3], 1e-12)
        if rel > 0.03 and cross3 is None:
            cross3 = (G, bpw, r10, rel)
    if cross3 is not None:
        log(f"  >3% relative R@10 loss first occurs at G={cross3[0]} "
            f"(bpw={cross3[1]:.6f}), R@10={cross3[2]:.4f}, "
            f"loss={100.0*cross3[3]:.2f}%")
    else:
        log("  >3% relative R@10 loss not reached for any G in {1,2,4,8,16,32}")

    # ==================================================================
    # [6] H2A FALSIFICATION VERDICTS
    # ==================================================================
    log("\n[6] H2A FALSIFICATION VERDICTS")
    r_bq = results["BQ_sign_1bit"]
    r_lg = results["Leech3_global_fp16"]
    r_l24 = results["Leech3_per24_fp16"]
    r_s2 = results["Scalar2_global"]
    r_s2p = results["Scalar2_per24_fp16"]
    d_abs_g = r_lg["recall10"] - r_bq["recall10"]
    d_rel_g = d_abs_g / max(r_bq["recall10"], 1e-12)
    d_abs_24 = r_l24["recall10"] - r_bq["recall10"]
    d_rel_24 = d_abs_24 / max(r_bq["recall10"], 1e-12)
    log(f"  BQ_sign R@10 = {r_bq['recall10']:.4f}")
    log(f"  Leech3_global_fp16 (1.0208 bpw) R@10 = {r_lg['recall10']:.4f}; "
        f"delta vs BQ = {d_abs_g:+.4f} absolute = {100.0*d_rel_g:+.2f}% relative")
    log(f"  Leech3_per24_fp16  (1.6667 bpw) R@10 = {r_l24['recall10']:.4f}; "
        f"delta vs BQ = {d_abs_24:+.4f} absolute = {100.0*d_rel_24:+.2f}% relative")
    log(f"  H2A-1 Leech > BQ +15% Recall@10: absolute (+0.15) = "
        f"{d_abs_g >= 0.15}; relative (+15%) = {d_rel_g >= 0.15}")
    log(f"  Leech3_global vs Leech3_per24 R@10: global - per24 = "
        f"{r_lg['recall10'] - r_l24['recall10']:+.4f}; "
        f"relative loss of global vs per24 = "
        f"{100.0*(r_l24['recall10']-r_lg['recall10'])/max(r_l24['recall10'],1e-12):+.2f}%")
    log(f"  H2A-2 global loses >3% R@10 vs per-24D: "
        f"{(r_l24['recall10'] - r_lg['recall10'])/max(r_l24['recall10'],1e-12) > 0.03}")
    log(f"  H2A-3 Leech3_per24 (1.6667 bpw) >= Scalar2_global (2.0 bpw) R@10: "
        f"{r_l24['recall10'] >= r_s2['recall10']} "
        f"(Leech={r_l24['recall10']:.4f}, Scalar2={r_s2['recall10']:.4f}, "
        f"delta={r_l24['recall10']-r_s2['recall10']:+.4f})")
    log(f"  H2A-4 Leech3_per24 (1.6667 bpw) >= Scalar2_per24 (2.6667 bpw) R@10: "
        f"{r_l24['recall10'] >= r_s2p['recall10']} "
        f"(Leech={r_l24['recall10']:.4f}, Scalar2_per24={r_s2p['recall10']:.4f})")

    # ==================================================================
    # [7] H2B SETUP
    # ==================================================================
    log("\n[7] H2B AUTOMATED MODEL A / MODEL B LAYER ROUTER: SETUP")
    log("  Synthetic 12-layer transformer suite; 24D weight blocks, block RHT H24 with")
    log("  per-block Rademacher signs. Layer Hessian Q in the post-RHT frame; "
        "kappa_diag = max_i Q_ii / mean_i Q_ii.")
    log("  Model A: original channel Hessian H_ch=diag(h), h_i=i^(-alpha)/mean; "
        "Q = H24 diag(h) H24^T; diag(Q)=1 -> kappa_diag=1 exactly.")
    log("  Model B: post-RHT effective Hessian Q = diag(h), h_i=i^(-alpha)/mean; "
        "kappa_diag = max(h) = 24/sum_i i^(-alpha).")
    log("  Quantizers:")
    log("    Leech_fp16: 24D shell-3 exact Hessian-weighted NN (Round-29 scan), "
        "per-block FP16 gain = 1.666667 bpw")
    log("    Leech_idx : same index with continuous oracle projection gain, "
        "no gain bits = 1.000000 bpw")
    log("    E8_2bit   : Round-29 65,536-point E8 codebook (shells 0..5 + 8,655 "
        "balanced shell-6), 16 bits/8D = 2.000000 bpw")
    log("  Weighted error = ||Q^{1/2}(X-Xhat)||_F^2 = ||H_W^{1/2}(W-What)||_F^2 "
        "with H_W = R^T Q R, R = H24 diag(signs).")
    log(f"  N_H2B = {N_H2B} blocks per distinct Hessian setting; "
        f"N_H2B_VAL = {N_H2B_VAL} validation blocks for E8 global scale; "
        f"E8 grid = {E8_GRID.tolist()}")

    # validation / evaluation blocks in the rotated frame
    rng_b = np.random.default_rng(SEED_H2B_DATA)
    X_h2b = rng_b.normal(size=(N_H2B, D_LAYER))
    signs_h2b = (rng_b.integers(0, 2, size=(N_H2B, D_LAYER)) * 2 - 1).astype(np.float64)
    W_h2b = r29.rht_inverse(X_h2b, signs_h2b, H24)
    X_check = r29.rht_forward(W_h2b, signs_h2b, H24)
    log(f"  H2B RHT roundtrip max err = "
        f"{np.max(np.abs(X_check - X_h2b)):.3e}")
    rng_v = np.random.default_rng(SEED_H2B_VAL)
    X_val = rng_v.normal(size=(N_H2B_VAL, D_LAYER))

    # Build Round-29 shell-3 half codebook and shell-2 half codebook
    log("\n[8] H2B CODEBOOK CONSTRUCTION (Round-29 functions)")
    t0 = time.time()
    C3h = r29.build_shell3_half_f32(tab)
    log(f"  shell-3 half codebook: {C3h.shape} float32, "
        f"{C3h.nbytes/1e6:.1f} MB, {time.time()-t0:.2f} s")
    C2full = r29.build_shell2_full_int8(tab)
    C2h = r29.half_by_first_nonzero(C2full)
    del C2full
    log(f"  shell-2 half codebook: {C2h.shape}")
    t0 = time.time()
    E8 = r29.gen_E8(6)
    CE = r29.make_e8_codebook(E8)
    log(f"  E8 codebook: {CE.shape} float32, shells 0..5 + 8,655 balanced shell-6, "
        f"build {time.time()-t0:.2f} s")

    # ==================================================================
    # [9] H2B PER-SETTING EVALUATION
    # ==================================================================
    log("\n[9] H2B PER-LAYER EVALUATION (exact Hessian-weighted NN)")
    single_settings = {}
    for name, model, alpha in LAYER_SPECS:
        single_settings[(model, alpha)] = None
    for name, model, alpha in EXTRA_PROBE_SPECS:
        single_settings[(model, alpha)] = None
    setting_results = {}
    codec_mismatch_h2b = 0
    orig_frame_max_rel = 0.0

    for si, (model, alpha) in enumerate(sorted(single_settings.keys(),
                                                key=lambda t: (t[0], t[1]))):
        Q, h = make_layer_q(model, alpha, H24)
        kd = kappa_diag(Q)
        eig = np.linalg.eigvalsh(Q)
        off = Q - np.diag(np.diag(Q))
        log(f"\n  --- Model {model}, alpha={alpha}: kappa_diag={kd:.6f}, "
            f"h_max/h_min={h.max()/h.min():.2f}, "
            f"eig=[{eig.min():.4f},{eig.max():.4f}], "
            f"max|offdiag|={np.max(np.abs(off)):.4f}")
        # exact weighted Leech scan via Round-29
        t0 = time.time()
        Xh3_cont, Xh2, sc3, sc2, use2, idx3, idx2, r3, r2 = \
            r29.leech_weighted_gain_shape(X_h2b, Q, C3h, C2h, want_xhat=True)
        dt_leech = time.time() - t0
        c3 = C3h[idx3].astype(np.float64)
        # recover continuous gain alpha_cont from Xh3_cont = alpha * c3 (c3.c3=48)
        alpha_cont = np.sum(Xh3_cont * c3, axis=1) / 48.0
        alpha_fp16 = alpha_cont.astype(np.float16).astype(np.float64)
        Xh3_fp16 = alpha_fp16[:, None] * c3
        # codec parity on chosen shell-3 directions
        c3_i8 = C3h[idx3].astype(np.int8)
        idx24 = r29.encode_many(c3_i8, tab["words"], tab["octad_m"],
                                 tab["dodecad_m"], tab["msg_to_oct"],
                                 tab["msg_to_dod"], tab["triples"],
                                 tab["triple_rank"], r29.OFF_B, r29.OFF_C,
                                 r29.OFF_D)
        c3_dec = r29.decode_many(idx24, tab["words"], tab["octad_m"],
                                  tab["dodecad_m"], tab["triples"],
                                  r29.OFF_B, r29.OFF_C, r29.OFF_D)
        cm = int(np.sum(np.any(c3_dec != c3_i8, axis=1)))
        codec_mismatch_h2b += cm
        # E8 global scale optimization on validation blocks (Round-29 optimize_scale)
        t0 = time.time()
        s_e8, _ = r29.optimize_scale(X_val, Q, CE, 8, E8_GRID)
        dt_scale = time.time() - t0
        Xh_e8, idx_e8 = r29.quant_codebook_blocks(X_h2b, Q, CE, s_e8, 8)

        # metrics
        sig = float(np.sum(np.sum((X_h2b @ Q) * X_h2b, axis=1)))
        err_l_cont = r29.weighted_err_sum(X_h2b, Xh3_cont, Q)
        err_l_fp16 = r29.weighted_err_sum(X_h2b, Xh3_fp16, Q)
        err_e8 = r29.weighted_err_sum(X_h2b, Xh_e8, Q)
        err_f_l_cont = float(np.sum((X_h2b - Xh3_cont) ** 2))
        err_f_l_fp16 = float(np.sum((X_h2b - Xh3_fp16) ** 2))
        err_f_e8 = float(np.sum((X_h2b - Xh_e8) ** 2))
        sqnr_l_cont = 10.0 * math.log10(sig / err_l_cont)
        sqnr_l_fp16 = 10.0 * math.log10(sig / err_l_fp16)
        sqnr_e8 = 10.0 * math.log10(sig / err_e8)
        sqnr_f_l_fp16 = 10.0 * math.log10(
            float(np.sum(X_h2b ** 2)) / err_f_l_fp16)
        sqnr_f_e8 = 10.0 * math.log10(
            float(np.sum(X_h2b ** 2)) / err_f_e8)

        # original-frame equivalence check for first 8 blocks: H_W = R^T Q R
        nchk = min(8, N_H2B)
        for b in range(nchk):
            Rmat = H24 @ np.diag(signs_h2b[b])
            H_W = Rmat.T @ Q @ Rmat
            for Xh_ref in (Xh3_fp16, Xh_e8):
                dw = W_h2b[b] - r29.rht_inverse(Xh_ref[b:b + 1],
                                                 signs_h2b[b:b + 1], H24)[0]
                e_orig = float(dw @ H_W @ dw)
                e_rot = float((X_h2b[b] - Xh_ref[b]) @ Q @
                               (X_h2b[b] - Xh_ref[b]))
                orig_frame_max_rel = max(
                    orig_frame_max_rel,
                    abs(e_orig - e_rot) / max(abs(e_rot), 1e-30))

        log(f"      Leech scan {dt_leech:.2f} s = "
            f"{dt_leech/N_H2B*1e6:.1f} us/block (includes JIT/precompute on "
            f"first call); E8 scale s={s_e8:.4f} "
            f"({dt_scale:.2f} s); codec mismatches={cm}/{N_H2B}")
        log(f"      sig={sig:.4f} err_L(fp16)={err_l_fp16:.4f} "
            f"err_E8={err_e8:.4f} -> SQNR_L_fp16={sqnr_l_fp16:.4f} dB, "
            f"SQNR_L_cont={sqnr_l_cont:.4f} dB, SQNR_E8={sqnr_e8:.4f} dB, "
            f"delta(E8-L_fp16)={sqnr_e8-sqnr_l_fp16:+.4f} dB")
        log(f"      unweighted SQNR_F: Leech_fp16={sqnr_f_l_fp16:.4f} dB, "
            f"E8={sqnr_f_e8:.4f} dB")
        setting_results[(model, alpha)] = dict(
            model=model, alpha=alpha, Q=Q, h=h, kappa=kd,
            sig=sig, err_l_cont=err_l_cont, err_l_fp16=err_l_fp16,
            err_e8=err_e8, sqnr_l_cont=sqnr_l_cont, sqnr_l_fp16=sqnr_l_fp16,
            sqnr_e8=sqnr_e8, sqnr_f_l_fp16=sqnr_f_l_fp16,
            sqnr_f_e8=sqnr_f_e8, s_e8=s_e8, dt_leech=dt_leech)

    log(f"\n  H2B codec parity over all selected shell-3 directions: "
        f"mismatches={codec_mismatch_h2b}")
    log(f"  original-frame check max relative diff between "
        f"||H_W^(1/2)(W-What)||^2 and ||Q^(1/2)(X-Xhat)||^2: "
        f"{orig_frame_max_rel:.3e}")

    # ==================================================================
    # [10] H2B 12-LAYER TABLE AND ROUTER / PARETO FRONTIER
    # ==================================================================
    log("\n[10] H2B 12-LAYER TABLE (Model A = attention q/k/v/o + MLP gate/up; "
        "Model B = down_proj/residual)")
    tau_router = 2.0
    log(f"  {'layer':28s} {'M':>2s} {'alpha':>5s} {'kappa':>8s} "
        f"{'SQNR_L_idx':>11s} {'SQNR_L_16':>10s} {'SQNR_E8':>10s} "
        f"{'E8-L16':>8s} {'route':>6s}")
    layer_rows = []
    for name, model, alpha in LAYER_SPECS:
        sr = setting_results[(model, alpha)]
        route = "Leech" if sr["kappa"] <= tau_router else "E8"
        layer_rows.append((name, model, alpha, sr, route))
        log(f"  {name:28s} {model:>2s} {alpha:5.2f} {sr['kappa']:8.4f} "
            f"{sr['sqnr_l_cont']:11.4f} {sr['sqnr_l_fp16']:10.4f} "
            f"{sr['sqnr_e8']:10.4f} {sr['sqnr_e8']-sr['sqnr_l_fp16']:+8.4f} "
            f"{route:>6s}")

    def aggregate_router(rows, tau):
        sigsum = 0.0
        errsum = 0.0
        bpwsum = 0.0
        nleech = 0
        n = len(rows)
        for name, model, alpha, sr, _ in rows:
            if sr["kappa"] <= tau:
                errsum += sr["err_l_fp16"]
                bpwsum += BPW_LEECH_FP16
                nleech += 1
            else:
                errsum += sr["err_e8"]
                bpwsum += BPW_E8
            sigsum += sr["sig"]
        return sigsum, errsum, bpwsum / n, nleech

    pr = setting_results[("A", 1.0)]
    log(f"\n  SENSITIVITY PROBE (not a layer): Model A alpha=1.0 -> "
        f"kappa={pr['kappa']:.4f}, SQNR_L_fp16={pr['sqnr_l_fp16']:.4f} dB, "
        f"SQNR_E8={pr['sqnr_e8']:.4f} dB, "
        f"delta(E8-L_fp16)={pr['sqnr_e8']-pr['sqnr_l_fp16']:+.4f} dB")

    # Pure endpoints: all Leech / all E8
    sig_all = sum(sr["sig"] for _, _, _, sr, _ in layer_rows)
    err_all_l = sum(sr["err_l_fp16"] for _, _, _, sr, _ in layer_rows)
    err_all_e = sum(sr["err_e8"] for _, _, _, sr, _ in layer_rows)
    bpw_pure_l = BPW_LEECH_FP16
    bpw_pure_e = BPW_E8
    sqnr_pure_l = 10.0 * math.log10(sig_all / err_all_l)
    sqnr_pure_e = 10.0 * math.log10(sig_all / err_all_e)
    log("\n  AGGREGATE SQNR (sum err / sum sig over 12 layers; equal per-layer signal "
        "because trace(Q)=24)")
    log(f"  pure Leech_fp16: bpw={bpw_pure_l:.6f}, "
        f"SQNR={sqnr_pure_l:.4f} dB, err={err_all_l:.4f}")
    log(f"  pure E8_2bit   : bpw={bpw_pure_e:.6f}, "
        f"SQNR={sqnr_pure_e:.4f} dB, err={err_all_e:.4f}")
    # oracle per-layer best
    err_oracle = sum(min(sr["err_l_fp16"], sr["err_e8"])
                      for _, _, _, sr, _ in layer_rows)
    sqnr_oracle = 10.0 * math.log10(sig_all / err_oracle)
    log(f"  oracle per-layer (min error) err={err_oracle:.4f}, "
        f"SQNR={sqnr_oracle:.4f} dB")

    log("\n  THRESHOLD SWEEP: route to Leech iff kappa_diag <= tau else E8")
    log(f"  {'tau':>9s} {'#Leech':>7s} {'bpw_eff':>9s} {'err_eff':>10s} "
        f"{'SQNR_dB':>9s} {'chord_err':>10s} {'dominance_dB':>13s} {'dominates':>9s}")
    tau_list = [0.5, 1.0, 2.0, 2.843834, 4.0, 6.0, 6.356003, 8.0, 10.0,
                 10.867915, 12.0, 14.961442, 17.0, 17.964189, 19.0,
                 19.979616, 25.0]
    tau_rows = []
    for tau in tau_list:
        ssum, esum, bpw, nleech = aggregate_router(layer_rows, tau)
        sq = 10.0 * math.log10(ssum / esum)
        # chord between pure Leech and pure E8 at same effective bpw (linear in error)
        frac = (bpw - bpw_pure_l) / (bpw_pure_e - bpw_pure_l)
        chord_err = (1.0 - frac) * err_all_l + frac * err_all_e
        dom_db = 10.0 * math.log10(chord_err / esum)
        dom = dom_db > 0.0
        tau_rows.append((tau, nleech, bpw, esum, sq, chord_err, dom_db, dom))
        log(f"  {tau:9.6g} {nleech:7d} {bpw:9.6f} {esum:10.4f} "
            f"{sq:9.4f} {chord_err:10.4f} {dom_db:+13.4f} {str(dom):>9s}")
    # router at tau=2 (A->Leech, B->E8) explicitly
    ssum, esum, bpw_r, nleech_r = aggregate_router(layer_rows, tau_router)
    sqnr_r = 10.0 * math.log10(ssum / esum)
    frac_r = (bpw_r - bpw_pure_l) / (bpw_pure_e - bpw_pure_l)
    chord_r = (1.0 - frac_r) * err_all_l + frac_r * err_all_e
    dom_r = 10.0 * math.log10(chord_r / esum)
    log(f"\n  Router at tau={tau_router} (kappa<=tau -> Leech): "
        f"#Leech layers={nleech_r}/12, bpw_eff={bpw_r:.6f}, "
        f"err_eff={esum:.4f}, SQNR={sqnr_r:.4f} dB")
    log(f"  chord at bpw {bpw_r:.6f}: err={chord_r:.4f}, "
        f"dominance={dom_r:+.4f} dB -> "
        f"{'STRICTLY DOMINATES' if dom_r > 0 else 'FAILS TO DOMINATE'}")
    log(f"  H2B router strictly dominates pure Leech/pure E8 chord: {dom_r > 0}")

    # secondary accounting: Leech index-only (1.0 bpw)
    log("\n  SECONDARY ACCOUNTING: Leech index-only (1.0000 bpw, oracle continuous "
        "gain) vs E8 2.0 bpw")
    err_all_l_idx = sum(sr["err_l_cont"] for _, _, _, sr, _ in layer_rows)
    sqnr_pure_l_idx = 10.0 * math.log10(sig_all / err_all_l_idx)
    err_r_idx = sum(
        (sr["err_l_cont"] if sr["kappa"] <= tau_router else sr["err_e8"])
        for _, _, _, sr, _ in layer_rows)
    bpw_r_idx = (nleech_r * 1.0 + (12 - nleech_r) * 2.0) / 12.0
    sqnr_r_idx = 10.0 * math.log10(sig_all / err_r_idx)
    frac_i = (bpw_r_idx - 1.0) / (2.0 - 1.0)
    chord_i = (1.0 - frac_i) * err_all_l_idx + frac_i * err_all_e
    dom_i = 10.0 * math.log10(chord_i / err_r_idx)
    log(f"  pure Leech_idx: bpw=1.000000, SQNR={sqnr_pure_l_idx:.4f} dB, "
        f"err={err_all_l_idx:.4f}")
    log(f"  router tau={tau_router}: bpw={bpw_r_idx:.6f}, "
        f"SQNR={sqnr_r_idx:.4f} dB, err={err_r_idx:.4f}, "
        f"chord_err={chord_i:.4f}, dominance={dom_i:+.4f} dB -> "
        f"{'STRICTLY DOMINATES' if dom_i > 0 else 'FAILS TO DOMINATE'}")

    # ==================================================================
    # [11] FINAL SUMMARY
    # ==================================================================
    log("\n[11] FINAL SUMMARY")
    log(f"  Codec parity: {codec_parity_pass} (85900 B, sha256 match, "
        f"1000/1000 encode<->decode, exhaustive 0 mismatches)")
    log(f"  H2A BQ_sign_1bit       : R@1={r_bq['recall1']:.4f} "
        f"R@10={r_bq['recall10']:.4f} cosErr={r_bq['mean_cos_err']:.5f} "
        f"bpw=1.000000")
    log(f"  H2A Leech3_global_fp16 : R@1={r_lg['recall1']:.4f} "
        f"R@10={r_lg['recall10']:.4f} cosErr={r_lg['mean_cos_err']:.5f} "
        f"bpw=1.020833")
    log(f"  H2A Leech3_per24_fp16  : R@1={r_l24['recall1']:.4f} "
        f"R@10={r_l24['recall10']:.4f} cosErr={r_l24['mean_cos_err']:.5f} "
        f"bpw=1.666667")
    log(f"  H2A Scalar2_global     : R@1={r_s2['recall1']:.4f} "
        f"R@10={r_s2['recall10']:.4f} cosErr={r_s2['mean_cos_err']:.5f} "
        f"bpw=2.000000")
    log(f"  H2A Scalar2_per24_fp16 : R@1={r_s2p['recall1']:.4f} "
        f"R@10={r_s2p['recall10']:.4f} cosErr={r_s2p['mean_cos_err']:.5f} "
        f"bpw=2.666667")
    log(f"  H2A Leech(fixed global) : R@1={results['Leech3_fixed_global']['recall1']:.4f} "
        f"R@10={results['Leech3_fixed_global']['recall10']:.4f} "
        f"cosErr={results['Leech3_fixed_global']['mean_cos_err']:.5f} bpw=1.000000")
    log(f"  H2A Leech(global) > BQ+15% R@10: "
        f"abs={d_abs_g >= 0.15}, rel={d_rel_g >= 0.15}")
    log(f"  H2A global-scale >3% loss vs per-24D: "
        f"{(r_l24['recall10']-r_lg['recall10'])/max(r_l24['recall10'],1e-12) > 0.03}"
        f" (relative loss={100.0*(r_l24['recall10']-r_lg['recall10'])/max(r_l24['recall10'],1e-12):+.2f}%)")
    log(f"  H2B router tau={tau_router}: bpw_eff={bpw_r:.6f}, "
        f"SQNR={sqnr_r:.4f} dB, dominance={dom_r:+.4f} dB, "
        f"strictly_dominates={dom_r > 0}")
    log(f"\nTotal runtime: {time.time() - t_start:.2f} s")


if __name__ == "__main__":
    main()
