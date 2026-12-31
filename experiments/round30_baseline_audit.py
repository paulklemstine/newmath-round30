#!/usr/bin/env python3
"""
Round 30 baseline audit: independent checks of every PART I baseline claim in
round30/directive.md against the actual repository state (Rounds 1-29 artifacts),
plus mathematical feasibility checks of the Round-30 track statements.

Writes only under ~/newmath; never touches /home/raver1975/lean.
Run:  python3 experiments/round30_baseline_audit.py > experiments/output_round30_baseline_audit.txt
"""
import itertools
import json
import math
import os
import re
import subprocess
import time
from collections import defaultdict
from fractions import Fraction as F

import mpmath as mp
import numpy as np
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

T0 = time.time()
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXP = os.path.join(ROOT, "experiments")
LEAN = os.path.join(ROOT, "lean", "berggren-zeta")
BRIDGE = os.path.join(ROOT, "lean", "prove2me-bridge")
mp.mp.dps = 40
OUT = []
FAILS = []
PASSES = []


def P(*args):
    line = " ".join(str(a) for a in args)
    OUT.append(line)
    print(line)


def check(cond, name, detail=""):
    status = "PASS" if cond else "FAIL"
    if cond:
        PASSES.append(name)
    else:
        FAILS.append(name)
    P(f"  [{status}] {name}" + (f" :: {detail}" if detail else ""))
    return bool(cond)


def info(name, detail=""):
    P(f"  [INFO] {name}" + (f" :: {detail}" if detail else ""))


def section(title):
    P()
    P("=" * 78)
    P(title)
    P("=" * 78)


def readtxt(path):
    with open(path, "r", errors="replace") as fh:
        return fh.read()


# ===========================================================================
section("A. SNAPSHOT, LEAN INVENTORY AND HYGIENE")
# ===========================================================================
directive = readtxt(os.path.join(ROOT, "round30", "directive.md"))
errata = readtxt(os.path.join(ROOT, "ERRATA.md"))
info("directive lines", len(directive.splitlines()))
info("ERRATA lines", len(errata.splitlines()))

BZ_MODULES = [
    "Defs", "Summability", "FiniteProduct", "EulerProduct", "ClosedForm",
    "OrientedArea", "TreeZeta", "BoundaryCorrection", "PerronKernel",
    "TwinForestD5", "CubicForestD23", "ParabolicSubmonoid",
    "DihedralForestD47", "E8HarmonicDelta", "InducedJumpMap",
    "E8HarmonicTower",
]
missing = [m for m in BZ_MODULES if not os.path.exists(
    os.path.join(LEAN, "BerggrenZeta", m + ".lean"))]
check(not missing, "PART I §6: all 16 BerggrenZeta modules exist", f"missing={missing}")
present = sorted(f[:-5] for f in os.listdir(os.path.join(LEAN, "BerggrenZeta"))
                  if f.endswith(".lean"))
info("BerggrenZeta/*.lean currently on disk", present)
extra = [m for m in present if m not in BZ_MODULES]
info("modules not in the PART I list (concurrent Round-30 work)", extra)

P2M_MODULES = [
    "Basic", "BinaryQuadraticForm", "BinaryQuadraticFormCard_automorphs",
    "BinaryQuadraticFormExistsUnique_reduced_and_finite",
    "FractionalTorusHeatTrace", "FractionalTorusHeatTraceShortest",
    "RationalLargeSieve", "NewmathLinks",
]
missing = [m for m in P2M_MODULES if not os.path.exists(
    os.path.join(BRIDGE, "Prove2meBridge", m + ".lean"))]
check(not missing, "PART I §6: all 8 Prove2meBridge modules exist", f"missing={missing}")
defs = sorted(os.listdir(os.path.join(BRIDGE, "Definitions")))
info("Definitions/*.lean count", len(defs))
check(len(defs) == 12, "Definitions/ has 12 copied platform definition files", f"{len(defs)} files")

banned = ["sorry", "admit", "native_decide"]
hits = []
for m in BZ_MODULES:
    txt = readtxt(os.path.join(LEAN, "BerggrenZeta", m + ".lean"))
    for b in banned:
        for mm in re.finditer(r"\b" + b + r"\b", txt):
            hits.append((m, b, txt[:mm.start()].count("\n") + 1))
check(not hits, "No sorry/admit/native_decide token in the 16 BerggrenZeta modules",
      f"hits={hits[:5]}")
hits = []
for m in P2M_MODULES:
    txt = readtxt(os.path.join(BRIDGE, "Prove2meBridge", m + ".lean"))
    for b in banned:
        if re.search(r"\b" + b + r"\b", txt):
            hits.append((m, b))
check(not hits, "No sorry/admit/native_decide token in the 8 Prove2meBridge modules",
      f"hits={hits}")
root_imports = readtxt(os.path.join(LEAN, "BerggrenZeta.lean"))
miss_imp = [m for m in BZ_MODULES if f"import BerggrenZeta.{m}" not in root_imports]
check(not miss_imp, "BerggrenZeta.lean imports the 16 listed modules",
      f"missing imports={miss_imp}")
bridge_basic = readtxt(os.path.join(BRIDGE, "Prove2meBridge", "Basic.lean"))
info("Prove2meBridge.lean", readtxt(os.path.join(BRIDGE, "Prove2meBridge.lean")).strip())
info("Prove2meBridge/Basic.lean", bridge_basic.strip())
check("import Prove2meBridge.NewmathLinks" in bridge_basic,
      "Prove2meBridge.Basic imports NewmathLinks (root builds all 8 modules)")

par = readtxt(os.path.join(LEAN, "BerggrenZeta", "ParabolicSubmonoid.lean"))
check("Summable (fun w : List Bool => (height w) ^ (-(19/20 : \u211d)))" in par,
      "ParabolicSubmonoid proves only Summable at 19/20")
check("Summable (fun w : List Bool => (height w) ^ (-(49/50 : \u211d)))" in par,
      "ParabolicSubmonoid retains 49/50 bound")
lower_bound = re.findall(r"theorem\s+\w*(?:lower|ge_|hdim|hausdorff)\w*", par, flags=re.I)
check(not lower_bound, "No lower-bound / Hausdorff-dimension theorem in ParabolicSubmonoid",
      f"matches={lower_bound}")

e8d = readtxt(os.path.join(LEAN, "BerggrenZeta", "E8HarmonicDelta.lean"))
check("11520 * t ^ 8 - 16128 * t ^ 6 + 6720 * t ^ 4 - 840 * t ^ 2 + 15" in e8d,
      "E8HarmonicDelta C8 is 11520t^8-16128t^6+6720t^4-840t^2+15")
check("theorem P8ZonalShell_eq_103680" in e8d,
      "E8HarmonicDelta proves P8ZonalShell_eq_103680")
e8t = readtxt(os.path.join(LEAN, "BerggrenZeta", "E8HarmonicTower.lean"))
check("theorem shellSum12_eq" in e8t and "1053696" in e8t,
      "E8HarmonicTower proves shellSum12_eq (1053696)")
ijm = readtxt(os.path.join(LEAN, "BerggrenZeta", "InducedJumpMap.lean"))
for th in ["MA_pow", "MC_pow", "MA_pow_modEq", "MC_pow_modEq", "deriv_gA_le", "deriv_gC_le"]:
    check(f"theorem {th}" in ijm, f"InducedJumpMap has theorem {th}")

info("Running lake build / check_axioms (snapshot may change if parallel agents edit lean/) ...")
bz_base = subprocess.run(["lake", "env", "lean", "BerggrenZeta.lean"], cwd=LEAN,
                          capture_output=True, text=True, timeout=1800)
check(bz_base.returncode == 0,
      "berggren-zeta: 16 PART I modules elaborate (lake env lean BerggrenZeta.lean) exit 0",
      f"tail={(bz_base.stdout + bz_base.stderr).strip().splitlines()[-2:]}")
bz_build = subprocess.run(["lake", "build"], cwd=LEAN, capture_output=True, text=True, timeout=1800)
bz_out = bz_build.stdout + bz_build.stderr
bz_jobs = re.findall(r"Build completed successfully \((\d+) jobs\)", bz_out)
errs = [ln for ln in bz_out.splitlines() if ln.startswith("error")]
info("full `lake build` in berggren-zeta (includes concurrent Track-1 files)",
     f"exit={bz_build.returncode}, jobs={bz_jobs[-1] if bz_jobs else '?'}, error_lines={errs[:3]}")
# Baseline (HEAD) check_axioms lists are run from a temp file so that concurrent
# Round-30 edits to the repo's scripts/check_axioms.lean do not disturb the baseline audit.
TMP = "/tmp/opencode"
os.makedirs(TMP, exist_ok=True)
STD_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def axiom_lines(txt):
    norm = re.sub(r"\s+", " ", txt)
    return [a.strip() for a in re.findall(r"depends on axioms: \[([^\]]*)\]", norm)]


def parse_axioms(lines):
    nonstd = []
    for ln in lines:
        ax = set(x.strip() for x in ln.split(",") if x.strip())
        if not ax <= STD_AXIOMS:
            nonstd.append(sorted(ax - STD_AXIOMS))
    return nonstd


for proj, rel, tag in [(LEAN, "lean/berggren-zeta/scripts/check_axioms.lean", "bz"),
                         (BRIDGE, "lean/prove2me-bridge/scripts/check_axioms.lean", "p2m")]:
    head_txt = subprocess.run(["git", "-C", ROOT, "show", "HEAD:" + rel],
                               capture_output=True, text=True).stdout
    tmpfile = os.path.join(TMP, f"round30_baseline_axioms_{tag}.lean")
    with open(tmpfile, "w") as fh:
        fh.write(head_txt)
    res = subprocess.run(["lake", "env", "lean", tmpfile], cwd=proj, capture_output=True,
                          text=True, timeout=1800)
    out = res.stdout + res.stderr
    lines = axiom_lines(out)
    nonstd = parse_axioms(lines)
    want = 79 if tag == "bz" else 13
    check(res.returncode == 0 and len(lines) == want and not nonstd,
          f"{tag}: HEAD scripts/check_axioms.lean exit 0, {want} declarations, standard axioms only",
          f"exit={res.returncode}, declarations={len(lines)}, nonstandard={nonstd[:3]}")
    check("sorryAx" not in out and "trustCompiler" not in out,
          f"{tag}: no sorryAx/trustCompiler in baseline axiom output")

# Current repo check_axioms (may include concurrent Round-30 modules)
bz_ax = subprocess.run(["lake", "env", "lean", "scripts/check_axioms.lean"], cwd=LEAN,
                        capture_output=True, text=True, timeout=1800)
bz_axout = bz_ax.stdout + bz_ax.stderr
bz_lines = axiom_lines(bz_axout)
bz_nonstd = parse_axioms(bz_lines)
check(bz_ax.returncode == 0 and not bz_nonstd,
      "berggren-zeta: current scripts/check_axioms.lean (incl. concurrent Round-30 modules) "
      "exit 0, standard axioms only",
      f"exit={bz_ax.returncode}, declarations={len(bz_lines)}, nonstandard={bz_nonstd[:3]}, "
      f"tail={bz_axout.strip().splitlines()[-1:]}")

p2m_build = subprocess.run(["lake", "build"], cwd=BRIDGE, capture_output=True, text=True,
                            timeout=1800)
p2m_out = p2m_build.stdout + p2m_build.stderr
p2m_jobs = re.findall(r"Build completed successfully \((\d+) jobs\)", p2m_out)
check(p2m_build.returncode == 0, "prove2me-bridge: lake build exit 0",
      f"jobs={p2m_jobs[-1] if p2m_jobs else '?'}")
p2m_build_after = subprocess.run(["lake", "build"], cwd=BRIDGE, capture_output=True, text=True,
                                   timeout=1800)
p2m_out2 = p2m_build_after.stdout + p2m_build_after.stderr
p2m_jobs2 = re.findall(r"Build completed successfully \((\d+) jobs\)", p2m_out2)
info("second prove2me-bridge `lake build` (after concurrent edits)",
     f"exit={p2m_build_after.returncode}, jobs={p2m_jobs2[-1] if p2m_jobs2 else '?'}")
p2m_ax = subprocess.run(["lake", "env", "lean", "scripts/check_axioms.lean"], cwd=BRIDGE,
                         capture_output=True, text=True, timeout=1800)
p2m_axout = p2m_ax.stdout + p2m_ax.stderr
p2m_axlines = axiom_lines(p2m_axout)
p2m_nonstd = parse_axioms(p2m_axlines)
check(p2m_ax.returncode == 0 and not p2m_nonstd,
      "prove2me-bridge: current scripts/check_axioms.lean exit 0, standard axioms only",
      f"declarations={len(p2m_axlines)}, nonstandard={p2m_nonstd[:3]}")
check("sorryAx" not in p2m_axout and "trustCompiler" not in p2m_axout,
      "prove2me-bridge: no sorryAx/trustCompiler in axiom output")

lean_git = subprocess.run(["git", "-C", os.path.expanduser("~/lean"), "status", "--short"],
                           capture_output=True, text=True)
check(lean_git.stdout.strip() == "", "~/lean untouched (git status empty)",
      repr(lean_git.stdout.strip()[:200]))

r30_files = sorted(f for f in os.listdir(EXP) if "round30" in f)
info("experiments/*round30* at audit time", r30_files)
info("round30/ at audit time", sorted(os.listdir(os.path.join(ROOT, "round30"))))
new_lean = subprocess.run(["git", "-C", ROOT, "status", "--short"], capture_output=True,
                           text=True).stdout
info("git status --short (~/newmath)", new_lean.strip().replace("\n", " | ")[:800])

# ===========================================================================
section("B. CORE TREE, Z_T(2), PERRON, RATIONAL SCALE")
# ===========================================================================
MA = sp.Matrix([[2, -1], [1, 0]])
MB = sp.Matrix([[2, 1], [1, 0]])
MC = sp.Matrix([[1, 2], [0, 1]])
NA = MA - sp.eye(2)
NC = MC - sp.eye(2)
check(MA.det() == 1 and MB.det() == -1 and MC.det() == 1,
      "det M_A=+1, det M_B=-1, det M_C=+1", f"{MA.det()},{MB.det()},{MC.det()}")
check(NA * NA == sp.zeros(2) and NC * NC == sp.zeros(2), "N_A^2 = N_C^2 = 0")
for A, name, exp_pair, exp_triple in [
        (MA, "M_A", (3, 2), (5, 12, 13)), (MB, "M_B", (5, 2), (21, 20, 29)),
        (MC, "M_C", (4, 1), (15, 8, 17))]:
    v = A * sp.Matrix([2, 1])
    m, n = int(v[0]), int(v[1])
    trip = (m * m - n * n, 2 * m * n, m * m + n * n)
    check((m, n) == exp_pair and trip == exp_triple,
          f"{name}(2,1) = {exp_pair} -> triple {exp_triple}", f"pair=({m},{n}), triple={trip}")

G = mp.catalan
ZT2 = 6 * G / mp.pi ** 2 - mp.mpf(1) / 2
info("Z_T(2) = 6G/pi^2 - 1/2", mp.nstr(ZT2, 25))
check(abs(ZT2 - mp.mpf("0.056840309066")) < mp.mpf("1e-12"),
      "Z_T(2) = 0.056840309066...", mp.nstr(ZT2, 15))
check(abs(ZT2 - mp.mpf("0.05684015")) < mp.mpf("1e-8"),
      "Directive §1 printed Z_T(2) ~ 0.05684015",
      "FAILS: actual 0.056840309066..., |diff|=" +
      mp.nstr(abs(ZT2 - mp.mpf("0.05684015")), 6))
s = mp.mpf(2)
L2 = mp.catalan
formula = (1 / (2 * (1 + 2 ** (-s)))) * (mp.zeta(s) * L2 / mp.zeta(2 * s) - 1 - 2 ** (-s))
check(abs(formula - ZT2) < mp.mpf("1e-35"),
      "Z_T(s) formula at s=2 equals 6G/pi^2-1/2", mp.nstr(formula, 20))
L1m4 = mp.pi / 4
check(abs(4 * L1m4 - mp.pi) < mp.mpf("1e-35"),
      "Res_{s=1} 4 zeta(s) L(s,chi_-4) = 4*(pi/4) = pi", mp.nstr(4 * L1m4, 15))
mx = 0.0
for t in [0, 0.1, 0.25, 0.5, 1, 2, 5, 10, 100]:
    for th in np.linspace(0, 2 * np.pi, 721):
        val = abs((0.5 * math.cos(th) - t * math.sin(th)) / (0.25 + t * t))
        mx = max(mx, val)
        assert val <= 4 / (1 + t) + 1e-12, (t, th, val, 4 / (1 + t))
check(True, "Perron kernel |(1/2 cos - t sin)/(1/4+t^2)| <= 4/(1+|t|) on grid",
      f"max grid value={mx:.6f}")
H = [1, 2, 3, 5, 7, 11]
alpha = mp.mpf("0.7")
lhs = sum(mp.mpf(h) ** (-alpha * 2) for h in H)
rhs = sum((mp.mpf(h) ** alpha) ** (-2) for h in H)
check(abs(lhs - rhs) < mp.mpf("1e-35"),
      "Z_{H^alpha}(s)=Z_H(alpha s) holds by definition")

# ===========================================================================
section("C. CLASS-NUMBER FORMS D=5,23,31,47,71")
# ===========================================================================
def reduced_forms(D):
    res = []
    amax = int(math.isqrt((-D) // 3)) + 2
    for a in range(1, amax + 1):
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a:
                continue
            if c == a and b < 0:
                continue
            if abs(b) == a and b < 0:
                continue
            if math.gcd(math.gcd(abs(a), abs(b)), abs(c)) != 1:
                continue
            res.append((a, b, c))
    return sorted(res)


def reduce_form(f):
    a, b, c = f
    D = b * b - 4 * a * c
    while True:
        if abs(b) > a:
            q = round(b / (2 * a))
            b2 = b - 2 * a * q
            c2 = (b2 * b2 - D) // (4 * a)
            b, c = b2, c2
            continue
        if a > c or (a == c and b < 0):
            a, b, c = c, -b, a
            continue
        if abs(b) == a and b < 0:
            b = -b
            c = (b * b - D) // (4 * a)
            continue
        break
    return (a, b, c)


def compose(f1, f2):
    """Gauss composition for D = 1 mod 4 via ideal lattices in Z[omega]."""
    a, b, c = f1
    a2, b2, c2 = f2
    D = b * b - 4 * a * c
    assert D % 4 == 1 and b2 * b2 - 4 * a2 * c2 == D
    gens = []
    for (u, v) in [(a, 0), ((-b - 1) // 2, 1)]:
        for (u2, v2) in [(a2, 0), ((-b2 - 1) // 2, 1)]:
            gens.append((u * u2 + v * v2 * ((D - 1) // 4), u * v2 + u2 * v + v * v2))
    Hm = hermite_normal_form(sp.Matrix(gens).T)
    A = int(Hm[0, 0])
    B = int(Hm[0, 1])
    C = int(Hm[1, 0])
    Dd = int(Hm[1, 1])
    assert C == 0
    d = math.gcd(A, math.gcd(abs(B), Dd))
    A //= d
    B //= d
    Dd //= d
    assert Dd == 1
    bb = (-(2 * B + 1)) % (2 * A)
    if bb > A:
        bb -= 2 * A
    assert (bb * bb - D) % (4 * A) == 0
    return reduce_form((A, bb, (bb * bb - D) // (4 * A)))


for D, h, forms in [
    (-20, 2, [(1, 0, 5), (2, 2, 3)]),
    (-23, 3, [(1, 1, 6), (2, -1, 3), (2, 1, 3)]),
    (-31, 3, [(1, 1, 8), (2, -1, 4), (2, 1, 4)]),
    (-47, 5, [(1, 1, 12), (2, -1, 6), (2, 1, 6), (3, -1, 4), (3, 1, 4)]),
    (-71, 7, [(1, 1, 18), (2, -1, 9), (2, 1, 9), (3, -1, 6), (3, 1, 6),
               (4, -3, 5), (4, 3, 5)]),
]:
    rf = reduced_forms(D)
    check(len(rf) == h and rf == sorted(forms),
          f"disc {D}: {h} reduced primitive forms = directive list", f"{rf}")

D71 = [(1, 1, 18), (2, 1, 9), (2, -1, 9), (3, 1, 6), (3, -1, 6), (4, 3, 5), (4, -3, 5)]
check(all(b * b - 4 * a * c == -71 for a, b, c in D71),
      "D=71: all seven forms have discriminant -71",
      str([b * b - 4 * a * c for a, b, c in D71]))
check(all(abs(b) <= a <= c and (b >= 0 if (abs(b) == a or a == c) else True)
          for a, b, c in D71),
      "D=71: all seven forms are reduced (|b|<=a<=c, sign convention)")
check(all(math.gcd(math.gcd(a, abs(b)), c) == 1 for a, b, c in D71),
      "D=71: all seven forms are primitive")
cur = (1, 1, 18)
seq = []
for k in range(8):
    seq.append(cur)
    cur = compose(cur, (2, 1, 9))
check(set(seq[:7]) == set(D71) and seq[7] == (1, 1, 18) and len(set(seq[:7])) == 7,
      "D=71: class group Cl(-71) = C7 generated by [2,1,9] (order 7)",
      "powers=" + str(seq))
check(seq[2] == (4, -3, 5) and seq[3] == (3, 1, 6),
      "D=71: g^2=[4,-3,5], g^3=[3,1,6] (directive lists Q3=[3,1,6], Q4=[4,3,5])")
for j in (1, 2, 3):
    val = (1 + 2 * mp.cos(2 * mp.pi * j / 7) + 2 * mp.cos(4 * mp.pi * j / 7)
           + 2 * mp.cos(6 * mp.pi * j / 7))
    check(abs(val) < mp.mpf("1e-35"),
          f"Heptagonal cancellation j={j}: 1+2cos(2pi*j/7)+2cos(4pi*j/7)+2cos(6pi*j/7) = 0",
          mp.nstr(val, 6))


def rep(a, b, c, N):
    r = [0] * (N + 1)
    K = int(math.sqrt(N / min(a, c))) + 3
    for x in range(-K, K + 1):
        for y in range(-K, K + 1):
            v = a * x * x + b * x * y + c * y * y
            if 0 <= v <= N:
                r[v] += 1
    return r


Nrep = 200
Q01 = [(1, 1, 18), (2, 1, 9), (4, -3, 5), (3, 1, 6)]
R = [rep(*q, Nrep) for q in Q01]
lmfdb_traces = [3, -1, -1, 2, -1, -2, 0, -2, 2, -2]
chi71 = lambda p: 0 if p == 71 else (1 if pow(-71 % p, (p - 1) // 2, p) == 1 else -1)


def d71_series(perm):
    traces = []
    bad = 0
    for j in (1, 2, 3):
        w = [2 * mp.cos(2 * mp.pi * perm[k] * j / 7) for k in range(3)]
        a = [mp.mpf(0)] * (Nrep + 1)
        for n in range(1, Nrep + 1):
            a[n] = (R[0][n] + w[0] * R[1][n] + w[1] * R[2][n] + w[2] * R[3][n]) / 2
        traces.append(a)
        for p in [2, 3, 5, 7, 11, 13, 17, 19]:
            if p * p <= Nrep and abs(a[p * p] - (a[p] ** 2 - chi71(p))) > mp.mpf("1e-20"):
                bad += 1
    tr = [round(sum(t[n] for t in traces)) for n in range(1, 11)]
    return tr, bad


tr_ok, bad_ok = d71_series([1, 2, 3])
tr_sw, bad_sw = d71_series([1, 3, 2])
check(tr_ok == lmfdb_traces and bad_ok == 0,
      "D=71 class-order [Q2,Q4,Q3] weights: LMFDB traces match, 0 Hecke violations (p<=19)",
      f"traces={tr_ok}, violations={bad_ok}")
check(tr_sw == lmfdb_traces and bad_sw > 0,
      "D=71 directive list order [Q2,Q3,Q4] with ascending cos weights: trace matches but Hecke FAILS",
      f"traces={tr_sw}, violations={bad_sw}")
t3 = readtxt(os.path.join(ROOT, "round29", "track3-e8-s24-d71.md"))
check("71.1.b.a" in t3 and "3.3.49.1" in t3 and "C_7" in t3 and "D_7" in t3,
      "Round29 Track3: Cl(-71)=C7, Gal(H/Q)=D7, one LMFDB orbit 71.1.b.a dim 3, field 3.3.49.1")
check("Naming (matching the directive's Q1, Q2+- , Q3+- , Q4+- up to ordering of the last two pairs)"
      in readtxt(os.path.join(EXP, "output_round29_e8_s24_d71.txt")),
      "Round29 output explicitly flags Q3/Q4 ordering vs directive")

L1m4 = mp.pi / 4
L1chi5 = 2 * mp.log((1 + mp.sqrt(5)) / 2) / mp.sqrt(5)
A1 = L1m4 * L1chi5 / ((1 - mp.mpf(1) / 2) * (1 + mp.mpf(1) / 5) * mp.zeta(2))
check(abs(A1 - mp.mpf("0.3425085525")) < mp.mpf("1e-10"),
      "D=5: A_{chi_g}(1) = L(1,chi_-4)L(1,chi_5)/[(1-2^-1)(1+5^-1)zeta(2)] = 0.3425085525",
      mp.nstr(A1, 12))
check(abs(2 * A1 - mp.mpf("0.6850171051")) < mp.mpf("1e-10"),
      "D=5: 2 A_{chi_g}(1) = 0.6850171051", mp.nstr(2 * A1, 12))
s0 = 2j * mp.pi / mp.log(2)
check(abs(1 - 2 ** (-s0)) < mp.mpf("1e-35") and abs(1 + 5 ** (-s0)) > mp.mpf("1e-8")
      and abs(mp.zeta(2 * s0)) > mp.mpf("1e-8"),
      "D=5: denominator 1-2^{-s} vanishes at s=2*pi*i/log2, other factors nonzero -> NOT entire",
      f"1-2^-s={mp.nstr(abs(1-2**(-s0)), 3)}, 1+5^-s={mp.nstr(abs(1+5**(-s0)), 6)}, "
      f"zeta(2s)={mp.nstr(abs(mp.zeta(2*s0)), 6)}")
for h, D in [(3, -23), (3, -31), (5, -47)]:
    tot = 1 + sum(2 * mp.cos(2 * mp.pi * j / h) for j in range(1, (h - 1) // 2 + 1))
    check(abs(tot) < mp.mpf("1e-30"),
          f"disc {D}: class weights 1+2*sum cos(2pi*j/h) = 0", mp.nstr(tot, 5))
check("(entire; genus)" not in directive,
      "Directive §2 does not assert the D=5 class-labelled difference is 'entire; genus'",
      "FAILS: directive line 17 literally says '(entire; genus)'")
check("D=5 (h=2, TwinForestD5.lean)" in directive and
      "Round25 audit: actual class-labelled difference has local/\u03b6(2s) factors and is not entire"
      in directive,
      "Directive §2 also adds the correct Round25 audit note for D=5")

# ===========================================================================
section("D. DYNAMICS, DELTA_AC, SELBERG, RUELLE ATLAS JSON")
# ===========================================================================
def mapmat(name):
    return {"A": sp.Matrix([[0, 1], [-1, 2]]), "B": sp.Matrix([[0, 1], [1, 2]]),
            "C": sp.Matrix([[1, 0], [2, 1]])}[name]


for nm in "ABC":
    M = mapmat(nm)
    check(abs(float(M.det())) == 1.0, f"IFS matrix {nm} has |det|=1",
          f"det={M.det()}, tr={M.trace()}")
for nm, low, high in [("C", 0.0, 1 / 3), ("B", 1 / 3, 1 / 2), ("A", 1 / 2, 1.0)]:
    M = mapmat(nm)
    f = lambda x: (M[0, 0] * x + M[0, 1]) / (M[1, 0] * x + M[1, 1])
    vals = [f(0), f(1)]
    check(abs(min(vals) - low) < 1e-12 and abs(max(vals) - high) < 1e-12,
          f"g_{nm}([0,1]) = [{low:.6f},{high:.6f}]", f"endpoints={[round(v, 6) for v in vals]}")
for k in [1, 2, 5, 10]:
    mxA = max(1 / (1 + k * (1 - x)) ** 2 for x in np.linspace(0, 1 / 3, 2001))
    mxC = max(1 / (1 + 2 * k * x) ** 2 for x in np.linspace(1 / 2, 1, 2001))
    check(mxA <= 9 / 25 + 1e-15 and mxC <= 1 / 4 + 1e-15,
          f"k={k}: max (g_A^k)' on [0,1/3] <= 9/25 and max (g_C^k)' on [1/2,1] <= 1/4",
          f"{mxA:.6f}, {mxC:.6f}")

js = json.load(open(os.path.join(EXP, "round29_resonance_table.json")))
dAC = js["delta_AC_fixed"]
info("round29_resonance_table delta_AC_fixed", repr(dAC))
info("delta_AC_by_N", json.dumps(js["delta_AC_by_N"]))
check(abs(dAC - 0.8289509287) < 2e-9, "delta_AC = 0.8289509287 +/- 2e-9 (from JSON)", repr(dAC))
check(js["delta_AC_by_N"]["24"] == js["delta_AC_by_N"]["32"] and
      abs(js["delta_AC_by_N"]["32"] - js["delta_AC_by_N"]["40"]) < 1e-15,
      "delta_AC agree across N=24,32,40 to <1e-15", str(list(js["delta_AC_by_N"].values())))
check(abs(dAC - 0.703) < 1e-3, "Directive §3 printed delta_AC ~ 0.703 matches actual",
      "FAILS: actual " + repr(dAC) + " (+/-2e-9)")
check(abs(0.703 - dAC) > 0.1, "Directive delta_AC ~ 0.703 is FALSE",
      "confirmed: 0.703 vs " + repr(dAC))
check("certified two-sided Lean Hausdorff dimension bracket" in directive,
      "Directive §3 says 'certified two-sided Lean Hausdorff dimension bracket delta_AC~0.703<1'")
ru_out = readtxt(os.path.join(EXP, "output_round29_complex_ruelle.txt"))
check("delta_AC <= 19/20" in ru_out and "neither a lower bound" in ru_out,
      "Round29 Ruelle output: only upper bound delta_AC <= 19/20, neither lower bound nor 0.703")
check(len(js["H2A_p1_roots"]) == 29,
      "JSON H2A_p1_roots has 29 entries (24 window roots + 5 near/beyond boundary)",
      str(len(js["H2A_p1_roots"])))
info("H2A_essential_gap", repr(js["H2A_essential_gap"]))
check(abs(js["H2A_essential_gap"] - 0.355511067) < 1e-9,
      "Round29 H2A window-limited essential gap = 0.355511067")
root_ok = [r for r in js["H2A_p1_roots"] if r.get("inside_rect")]
check(len(root_ok) == 24, "24 roots inside Re in [0.25,0.72], Im in [0,30]",
      str(len(root_ok)))
check(all(r["N40"][0] < 0.5 for r in root_ok),
      "All 24 nonleading roots have Re < 1/2 (meromorphic continuation region)")
check(js["conclusions"]["H2A_all_s32_s40_lt_1e6"] is True and
      js["conclusions"]["H2A_strict_1e8_all_N_all_roots"] is False,
      "JSON: all |s32-s40|<1e-6, strict <1e-8 across N=24,32,40 false")
check(js["conclusions"]["H2B_principal_family_dominates"] is True and
      js["conclusions"]["BGS_applicable"] is False,
      "JSON: principal family dominates; BGS not applicable")
fam = js["H2B_family_roots"]
info("H2B_family_roots", type(fam).__name__ + f" len={len(fam)}; first={str(fam[0])[:160]}")
famd = [r for r in fam if isinstance(r, dict) and "family" in r and r.get("family") == "principal"]
# extract per-prime max Delta_p if present in JSON entries
prin = {r["p"]: r.get("Delta_p") for r in fam if isinstance(r, dict)
        and r.get("family") == "principal"}
info("H2B principal Delta_p by p", str(prin))
check(all(isinstance(prin.get(pp), float) and abs(prin[pp] - exp) < 1e-9
          for pp, exp in [(5, 0.202106887), (7, 0.234314870), (11, 0.235746694),
                           (13, 0.223647665)]),
      "JSON principal Delta_p = [0.202106887, 0.234314870, 0.235746694, 0.223647665]",
      str(prin))
check(min(prin.values()) > 0.2,
      "JSON Delta_p stays above 0.2 for p=5,7,11,13 (finite-p numerical evidence only)",
      f"min={min(prin.values()):.9f}")

Bmat = mapmat("B")
Amat = mapmat("A")
Cmat = mapmat("C")
check(Amat.trace() == 2 and Amat.det() == 1 and Cmat.trace() == 2 and Cmat.det() == 1,
      "A, C are parabolic: det +1, tr 2 -> arccosh formula gives length 0")
lenB = 2 * mp.asinh(1)
check(abs(lenB - mp.mpf("1.7627471740")) < mp.mpf("1e-9"),
      "B (det -1, tr 2): length 2 asinh(1) = 1.7627471740", mp.nstr(lenB, 12))
B2 = Bmat * Bmat
check(abs(mp.acosh(abs(B2.trace()) / 2) - lenB) < mp.mpf("1e-35"),
      "half the det+1 geodesic length of B^2 (tr 6) equals 2 asinh(|tr B|/2)",
      f"tr(B^2)={B2.trace()}, acosh(3)={mp.nstr(mp.acosh(3), 12)}")
AB = Amat * Bmat
check(AB.det() == -1 and AB.trace() == 4 and
      abs(2 * mp.asinh(2) - mp.mpf("2.8872709504")) < mp.mpf("1e-9"),
      "AB (det -1 = odd #B, tr 4): 2 asinh(2) = 2.8872709504", mp.nstr(2 * mp.asinh(2), 12))
AC = Amat * Cmat
check(AC.det() == 1 and AC.trace() == 4 and
      abs(2 * mp.acosh(2) - mp.mpf("2.6339157938")) < mp.mpf("1e-9"),
      "AC (det +1 = even #B, tr 4): 2 arccosh(2) = 2.6339157938", mp.nstr(2 * mp.acosh(2), 12))
check(abs(2 * mp.acosh(abs(Amat.trace()) / 2)) == 0,
      "Naive det+1 formula on A (tr=2) gives 0; directive omits the |tr|>2 condition")
check("even-B det+1 length 2 arccosh(|tr|/2); odd-B det""-1 length 2 arcsinh(|tr|/2)" in
      directive.replace("\u2212", "-"),
      "Directive states the Selberg parity rule verbatim (correct, omits hyperbolic exception)")

# ===========================================================================
section("E. E8 HARMONIC, SHELL SUMS, S24, S28, LEECH")
# ===========================================================================
t = sp.symbols("t")


def Cform(k):
    return sp.expand(sum((-1) ** m * sp.Rational(math.factorial(k - m + 2),
                    2 * math.factorial(m) * math.factorial(k - 2 * m)) * (2 * t) ** (k - 2 * m)
                          for m in range(k // 2 + 1)))


for k in [8, 12, 14, 18, 20, 24]:
    check(sp.expand(Cform(k) - sp.gegenbauer(k, 3, t)) == 0,
          f"C_k^(3) directive formula equals Gegenbauer(k,3,t) at k={k}")
C8 = Cform(8)
check(C8 == 11520 * t ** 8 - 16128 * t ** 6 + 6720 * t ** 4 - 840 * t ** 2 + 15,
      "C8^(3) = 11520t^8-16128t^6+6720t^4-840t^2+15", str(C8))
check(C8.subs(t, 1) == 1287 and C8.subs(t, sp.Rational(1, 2)) == 18 and
      C8.subs(t, 0) == 15, "C8(1)=1287, C8(1/2)=18, C8(0)=15")
check(sp.simplify((1 - t ** 2) * sp.diff(C8, t, 2) - 7 * t * sp.diff(C8, t)
                    + 112 * C8) == 0,
      "C8 satisfies the Gegenbauer ODE (1-t^2)y'' - 7t y' + 112 y = 0 (lambda=3, k=8)")

roots = []
for i in range(8):
    for j in range(i + 1, 8):
        for si in (1, -1):
            for sj in (1, -1):
                v = [0] * 8
                v[i] = si
                v[j] = sj
                roots.append(tuple(F(x) for x in v))
for signs in itertools.product((1, -1), repeat=8):
    if sum(1 for s in signs if s == -1) % 2 == 0:
        roots.append(tuple(F(s, 2) for s in signs))
check(len(roots) == 240 and all(sum(x * x for x in r) == 2 for r in roots),
      "E8 root system: 240 roots of norm^2 = 2")
shell2 = []
for v in itertools.product(range(-2, 3), repeat=8):
    if sum(x * x for x in v) != 4:
        continue
    if sum(v) % 2 == 0:
        shell2.append(tuple(F(x) for x in v))
for x in itertools.product(range(-2, 3), repeat=8):
    vals = tuple(F(2 * a + 1, 2) for a in x)
    if sum(v * v for v in vals) != 4:
        continue
    if sum(2 * a + 1 for a in x) % 4 == 0:
        shell2.append(vals)
check(len(shell2) == 2160 and all(sum(x * x for x in r) == 4 for r in shell2),
      "E8 shell n=2: 2160 vectors of norm^2 = 4")
r0 = (F(1), F(1)) + (F(0),) * 6
hist = defaultdict(int)
for r in roots:
    hist[int(sum(a * b for a, b in zip(r, r0)))] += 1
check(dict(hist) == {2: 1, 1: 56, 0: 126, -1: 56, -2: 1},
      "E8 root inner products with a root: (126,56,56,1,1) at (0,1,-1,2,-2)", str(dict(hist)))
P8sum = 16 * (2 * 1287 + 112 * 18 + 126 * 15)
check(P8sum == 103680,
      "P8 zonal shell n=1 sum = 16*(2*1287+112*18+126*15) = 103680", str(P8sum))
check(Cform(8).subs(t, 1) * 2 + 112 * Cform(8).subs(t, sp.Rational(1, 2))
      + 126 * Cform(8).subs(t, 0) == 6480,
      "zonal bracket 2*C8(1)+112*C8(1/2)+126*C8(0) = 6480")


def shell_sum_round29(k, shell, v):
    """Round29 convention P_k(v) = ||v||^k sum_{r in shell} C_k(r.v/(sqrt(2n)||v||))."""
    vv = sum(x * x for x in v)
    dots = defaultdict(int)
    for r in shell:
        dots[int(sum(a * b for a, b in zip(r, v)))] += 1
    tot = sp.Integer(0)
    for dot, cnt in dots.items():
        tt = sp.Rational(int(dot), 1) / sp.sqrt(sp.Rational(int(vv * (2 if shell is roots else 4)), 1))
        tot += cnt * sp.simplify(Cform(k).subs(t, tt))
    return sp.simplify(sp.Integer(int(vv)) ** (k // 2) * tot)


v1 = (F(1), F(1)) + (F(0),) * 6
v2 = (F(2),) + (F(0),) * 7
# Round29 output values at n=1,2 (c1(1), c1(2), c2(1), c2(2))
expect = {
    8: (24883200, -597196800, None, None),
    12: (252887040, 54623600640, None, None),
    14: (729907200, -385391001600, None, None),
    18: (7514357760, -2164135034880, None, None),
    20: (30470307840, 10505567600640, 10259343360, 620151074242560),
}
for k, (c11e, c12e, c21e, c22e) in expect.items():
    P1v1 = shell_sum_round29(k, roots, v1)
    P2v1 = shell_sum_round29(k, shell2, v1)
    P1v2 = shell_sum_round29(k, roots, v2)
    P2v2 = shell_sum_round29(k, shell2, v2)
    c11 = int(240 * P1v1)
    c12 = int(2160 * P1v2)
    c21 = int(240 * P2v1)
    c22 = int(2160 * P2v2)
    check((c11, c12) == (c11e, c12e),
          f"E8 shell sums k={k}: c1(1),c1(2) match Round29 output",
          f"{c11}, {c12}")
    if k != 8 and k != 12 and k != 14 and k != 18:
        check((c21, c22) == (c21e, c22e),
              f"E8 shell sums k={k}: c2(1),c2(2) match Round29 output",
              f"{c21}, {c22}")
    if k in (8, 12, 14, 18):
        check(c22 * c11 == c12 * c21,
              f"E8 shell sums k={k}: c2 proportional to c1 (S_{k+4} is 1-dimensional)",
              f"c2(2)/c2(1)={sp.Rational(c22, c21)} vs c1(2)/c1(1)={sp.Rational(c12, c11)}")

P1v1 = shell_sum_round29(24, roots, v1)
P2v1 = shell_sum_round29(24, shell2, v1)
P1v2 = shell_sum_round29(24, roots, v2)
P2v2 = shell_sum_round29(24, shell2, v2)
c11 = int(240 * P1v1)
c12 = int(2160 * P1v2)
c21 = int(240 * P2v1)
c22 = int(2160 * P2v2)
det24 = c11 * c22 - c12 * c21
info("k=24 shell sums c1(1),c1(2),c2(1),c2(2) =", f"{c11}, {c12}, {c21}, {c22}")
check(det24 != 0,
      "E8 k=24: two-shell coefficient matrix is nonsingular (spans a 2D space)",
      f"det={det24}")


def mul(a, b, N):
    c = [0] * (N + 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y and i + j <= N:
                    c[i + j] += x * y
    return c


def powp(a, e, N):
    r = [1] + [0] * N
    for _ in range(e):
        r = mul(r, a, N)
    return r


def sigma(n, k):
    return sum(d ** k for d in range(1, n + 1) if n % d == 0)


Nm = 12
E4s = [1] + [240 * sigma(n, 3) for n in range(1, Nm + 1)]
E6s = [1] + [-504 * sigma(n, 5) for n in range(1, Nm + 1)]
ds = [1] + [0] * Nm
for n in range(1, Nm + 1):
    f = [0] * (Nm + 1)
    f[0] = 1
    for kk in range(0, Nm // n + 1):
        if n * kk <= Nm:
            f[n * kk] = (-1) ** kk * math.comb(24, kk)
    ds = mul(ds, f, Nm)
Delta = [0] + ds[:Nm]
thetaLeech = [a - 720 * b for a, b in zip(powp(E4s, 3, Nm), Delta)]
check(thetaLeech[2] == 196560 and thetaLeech[3] == 16773120,
      "Leech theta = E4^3 - 720 Delta: shell n=2 = 196560, n=3 = 16773120",
      f"{thetaLeech[2]}, {thetaLeech[3]}")
check(abs(thetaLeech[3] / 2 ** 24 * 100 - 99.976) < 0.001,
      "Leech shell n=3 is 99.976% of 2^24", f"{thetaLeech[3]/2**24*100:.6f}%")
check(thetaLeech[1] == 0 and thetaLeech[0] == 1, "Leech theta has no q^1 term")
check(E4s[1] == 240 and E4s[2] == 2160,
      "theta_E8 = E4: 240 roots, 2160 vectors of q-height 2")


def dim_M(k):
    return k // 12 + (1 if k % 12 != 2 else 0)


def dim_S(k):
    return dim_M(k) - 1


check(dim_S(12) == 1 and dim_S(16) == 1 and dim_S(18) == 1 and dim_S(22) == 1 and
      dim_S(24) == 2 and dim_S(28) == 2,
      "dim S_k = 1,1,1,1,2,2 for k=12,16,18,22,24,28")


def Tk_matrix(f1, f2, p, weight, N):
    def act(f):
        out = [0] * (N // p + 1)
        for n in range(1, len(out)):
            v = f[p * n]
            if n % p == 0:
                v += p ** (weight - 1) * f[n // p]
            out[n] = v
        return out
    t1 = act(f1)
    t2 = act(f2)
    det = f1[1] * f2[2] - f2[1] * f1[2]
    a1 = F(t1[1] * f2[2] - f2[1] * t1[2], det)
    b1 = F(f1[1] * t1[2] - t1[1] * f1[2], det)
    a2 = F(t2[1] * f2[2] - f2[1] * t2[2], det)
    b2 = F(f1[1] * t2[2] - t2[1] * f1[2], det)
    return sp.Matrix([[a1, a2], [b1, b2]])


B1_24 = mul(powp(E4s, 3, Nm), Delta, Nm)
Delta2 = mul(Delta, Delta, Nm)
M24 = Tk_matrix(B1_24, Delta2, 2, 24, Nm)
check(M24 == sp.Matrix([[696, 1], [20736000, 384]]),
      "S24 T2 matrix on (E4^3 Delta, Delta^2) = [[696,1],[20736000,384]]", str(M24.tolist()))
check(M24.trace() ** 2 - 4 * M24.det() == 24 ** 2 * 144169,
      "S24 T2 discriminant = 24^2 * 144169; a2 = 540 +/- 12 sqrt(144169)",
      f"tr={M24.trace()}, det={M24.det()}")

B1_28 = mul(powp(E4s, 4, Nm), Delta, Nm)
B2_28 = mul(mul(E4s, powp(E6s, 2, Nm), Nm), Delta, Nm)
M28_2 = Tk_matrix(B1_28, B2_28, 2, 28, Nm)
M28_3 = Tk_matrix(B1_28, B2_28, 3, 28, Nm)
disc2 = M28_2.trace() ** 2 - 4 * M28_2.det()
disc3 = M28_3.trace() ** 2 - 4 * M28_3.det()
check(M28_2 == sp.Matrix([[108936, 116424], [-108000, -117216]]),
      "S28 T2 matrix on (E4^4 Delta, E4 E6^2 Delta) = [[108936,116424],[-108000,-117216]]",
      str(M28_2.tolist()))
check(disc2 == 216 ** 2 * 18209 and disc3 == 41472 ** 2 * 18209 and
      sp.isprime(131) and sp.isprime(139) and 131 * 139 == 18209,
      "S28 T2/T3 discriminants = square * 18209 (18209=131*139) -> Hecke field Q(sqrt(18209))",
      f"disc2={disc2}, disc3={disc3}")
check(sp.simplify((M28_2.trace() + sp.sqrt(disc2)) / 2 - (-4140 + 108 * sp.sqrt(18209))) == 0
      and sp.simplify((M28_2.trace() - sp.sqrt(disc2)) / 2 - (-4140 - 108 * sp.sqrt(18209))) == 0,
      "S28 T2 eigenvalues = -4140 +/- 108 sqrt(18209)")
check(int(sp.sqrt(18209)) ** 2 != 18209,
      "sqrt(18209) is irrational -> two conjugate irrational eigenforms")

# ===========================================================================
section("F. ROUND29 APPLIED NUMBERS (CODEC, LATENCY, HYBRID, TMM)")
# ===========================================================================
llm = readtxt(os.path.join(EXP, "output_round29_llm_turyn_hessian.txt"))
for needle, label in [
    ("85900 bytes", "85,900-byte codec tables"),
    ("402.55 MB", "402.55 MB int8 codebook"),
    ("4686x smaller", "4,686x smaller than int8"),
    ("index mismatches=0", "0 index mismatches over all indices"),
    ("50000/50000", "50,000/50,000 exact roundtrips"),
    ("decode 0.0538 us/vec", "decode 0.0538 us/vec"),
    ("encode 0.0799 us/vec", "encode 0.0799 us/vec"),
    ("0.050598 dB", "ideal codebook-size bound 0.050598 dB"),
    ("1.041667 bpw", "1.041667 bpw explicit radial bit"),
    ("1.000686 bpw", "1.000686 bpw entropy-coded"),
    ("10.4365", "E8 2-bit 10.4365 dB"),
    ("9.8826", "D4 2-bit 9.8826 dB"),
    ("9.3074", "scalar Lloyd-Max 9.3074 dB"),
]:
    check(needle in llm,
          f"Track4 output contains: {label}", needle)
ratio = 402554880 / 85900
check(abs(ratio - 4686) < 1,
      "402,554,880 / 85,900 = 4686.32 -> '4,686x' arithmetic is correct", f"{ratio:.3f}")
check(4096 * 4 + 759 * 4 + 2576 * 4 + 8192 * 2 + 12144 + 27648 == 85900,
      "codec table bytes sum exactly to 85,900 "
      "(16384+3036+10304+16384+12144+27648)")
check(abs(1e6 / 0.0538 - 18587834) / 18587834 < 0.01 and
      abs(1e6 / 0.0799 - 12523413) / 12523413 < 0.01,
      "latency/rate consistency: 0.0538 us -> 18.59M/s, 0.0799 us -> 12.52M/s (16 threads, 1M vectors)")
gains = re.findall(r"Leech_hybrid23 - Leech3_pure =\s*\+([0-9.]+)", llm)
gvals = [float(x) for x in gains]
check(len(gvals) == 6 and abs(gvals[0] - 0.0049) < 1e-9 and
      abs(min(gvals[1:]) - 0.0018) < 1e-9 and abs(max(gvals[1:]) - 0.0047) < 1e-9,
      "hybrid gains: unweighted +0.0049; five Hessian +0.0018..+0.0047 dB", str(gvals))
check(all(g < 0.1 for g in gvals),
      "all hybrid gains < +0.1 dB threshold -> H4B falsified", str(gvals))
llm_lines = llm.splitlines()
def has_line(sub1, sub2):
    return any(sub1 in ln and sub2 in ln for ln in llm_lines)
check(has_line("Leech3_pure", "13.3836") and has_line("E8_2bit", "12.9374"),
      "Model A alpha=2: Leech3_pure 13.3836 > E8_2bit 12.9374 dB")
check(has_line("E8_2bit", "13.1936") and has_line("Leech3_pure", "12.5996"),
      "Model B alpha=2: E8_2bit 13.1936 > Leech3_pure 12.5996 dB (ranking crosses over)")
r29_audit = readtxt(os.path.join(EXP, "output_round29_audit.txt"))
check("SUMMARY: 58 passed, 0 failed" in r29_audit, "Round29 mandatory audit: 58/58 pass")
r29_ba = readtxt(os.path.join(EXP, "output_round29_baseline_audit.txt"))
check("SUMMARY: 148 passed, 1 failed" in r29_ba,
      "Round29 baseline audit: 148 passed, 1 failed (the Z_T(2)=0.05684015 value)")
ac = readtxt(os.path.join(EXP, "output_round29_acoustic_lossy_2d.txt"))
for needle, label in [
    ("lossless max|R+T-1| = 1.776e-15", "lossless N=2 max|R+T-1| = 1.776e-15"),
    ("lossless max|R+T-1| = 1.510e-14", "lossless N=3 max|R+T-1| = 1.510e-14"),
    ("MONTE CARLO FABRICATION TOLERANCE (200 runs, +/-0.2 mm)", "200-run +/-0.2 mm MC"),
    ("max consecutive gap = 0.06847", "2D cavity max decay gap 0.06847"),
    ("FALSIFICATION CHECK (H5B): no decay-rate gap equals",
     "H5B no spectral gap at 0.281/0.457"),
]:
    check(needle in ac, f"Track5 output contains: {label}")
check(re.search(r"lossy max\(R\+T-1\)\s*=\s*-7\.107e-03", ac) is not None and
      re.search(r"lossy max\(R\+T-1\)\s*=\s*-7\.141e-03", ac) is not None,
      "Track5 lossy passivity: max(R+T-1) = -7.107e-03 (N=2), -7.141e-03 (N=3)")
e8out = readtxt(os.path.join(EXP, "output_round29_e8_s24_d71.txt"))
check("det(M) (sum normalization) = 18788413914270840913920000" in e8out,
      "Round29 S24 determinant = 18788413914270840913920000")
check("qfbclassno(-71) = 7" in e8out and "71.1.b.a" in e8out,
      "Round29 output: PARI qfbclassno(-71)=7 and LMFDB 71.1.b.a")
check("mismatches=0" in e8out or "zero mismatches" in e8out,
      "Round29 output records 0 mismatches with PARI/LMFDB for D=71")

# ===========================================================================
section("G. ROUND30 TRACK MATHEMATICAL FEASIBILITY CHECKS")
# ===========================================================================
tbl = {
    (0, 0): (1, 0, 0, 0), (0, 1): (0, 1, 0, 0), (0, 2): (0, 0, 1, 0), (0, 3): (0, 0, 0, 1),
    (1, 0): (0, 1, 0, 0), (1, 1): (-1, 0, 0, 0), (1, 2): (0, 0, 0, 1), (1, 3): (0, 0, -1, 0),
    (2, 0): (0, 0, 1, 0), (2, 1): (0, 0, 0, -1), (2, 2): (-11, 0, 0, 0), (2, 3): (0, 11, 0, 0),
    (3, 0): (0, 0, 0, 1), (3, 1): (0, 0, 1, 0), (3, 2): (0, -11, 0, 0), (3, 3): (-11, 0, 0, 0),
}


def quat_mul(a, b):
    res = [F(0)] * 4
    for u in range(4):
        if a[u] == 0:
            continue
        for v in range(4):
            if b[v] == 0:
                continue
            tt = tbl[(u, v)]
            for w in range(4):
                res[w] += a[u] * b[v] * tt[w]
    return tuple(res)


OB = [(F(1), F(0), F(0), F(0)), (F(0), F(1), F(0), F(0)),
      (F(1, 2), F(0), F(1, 2), F(0)), (F(0), F(1, 2), F(0), F(1, 2))]
MBq = sp.Matrix(OB).T


def quat_coords(v):
    sol = MBq.LUsolve(sp.Matrix(v))
    assert all(x.is_integer for x in sol)
    return tuple(int(x) for x in sol)


qM = [[quat_coords(quat_mul(OB[a], OB[b])) for b in range(4)] for a in range(4)]
check(all(len(qM[a][b]) == 4 for a in range(4) for b in range(4)),
      "Maximal order O = Z + Zi + Z(1+j)/2 + Z(i+k)/2 of B=(-1,-11) is closed")
Gq = sp.zeros(4, 4)


def qnorm(v):
    e = [sum(v[c] * OB[c][u] for c in range(4)) for u in range(4)]
    return e[0] ** 2 + e[1] ** 2 + 11 * e[2] ** 2 + 11 * e[3] ** 2


for a in range(4):
    for b in range(4):
        va = [1 if i == a else 0 for i in range(4)]
        vb = [1 if i == b else 0 for i in range(4)]
        vab = [va[i] + vb[i] for i in range(4)]
        Gq[a, b] = sp.Rational(qnorm(vab) - qnorm(va) - qnorm(vb), 2)
check(abs(2 ** 4 * Gq.det()) == 11 ** 2,
      "Maximal order discriminant = det(trace form) = 2^4 * det(Gram) = 11^2 = 121",
      f"Gram det={Gq.det()}, trace-form det={2**4 * Gq.det()}")
check(list(Gq[0, :]) == [1, 0, sp.Rational(1, 2), 0] and Gq[2, 2] == 3 and Gq[3, 3] == 3,
      "Norm form on O is x^2+xz+3z^2 + y^2+yw+3w^2 (sum of two disc -11 binary forms)",
      f"G={Gq.tolist()}")
h11 = sp.Rational(11 - 1, 12) + sp.Rational(1, 3) * (1 - sp.kronecker_symbol(-3, 11)) + \
      sp.Rational(1, 4) * (1 - sp.kronecker_symbol(-4, 11))
check(h11 == 2,
      "Brandt module dimension h(B_{11,infty}) = 2 -> ideal-class theta series span M2(Gamma0(11))",
      str(h11))
alpha = (1, 1, 1, 0)
check(qnorm(alpha) == 6, "alpha = o1+o2+o3 has norm 6")
cols = []
for k in range(4):
    cols.append([3 if i == k else 0 for i in range(4)])
    prod = [0] * 4
    for c in range(4):
        if alpha[c] == 0:
            continue
        for w in range(4):
            prod[w] += alpha[c] * qM[c][k][w]
    cols.append(prod)
Hq = hermite_normal_form(sp.Matrix(cols).T)
check(int(Hq.det()) == 9,
      "left ideal I = O*3 + O*alpha has lattice index 9 = 3^2 (ideal norm 3)",
      str(Hq.det()))
GqI = Hq.T * Gq * Hq
Gn = np.array(GqI.tolist(), dtype=float)
GO = np.array(Gq.tolist(), dtype=float)


def theta_quat(Gm, lim=45):
    ev = np.linalg.eigvalsh(Gm)
    Rq = int(math.sqrt(lim / ev.min())) + 2
    cnt = defaultdict(int)
    rng = range(-Rq, Rq + 1)
    for x0 in rng:
        for x1 in rng:
            for x2 in rng:
                for x3 in rng:
                    xv = np.array([x0, x1, x2, x3])
                    nv = xv @ Gm @ xv
                    if nv <= lim + 1e-9:
                        cnt[round(nv)] += 1
    return cnt


tO = theta_quat(GO, 30)
tI = theta_quat(Gn, 60)
f11_prod = [1] + [0] * Nm
for step in (1, 11):
    for n in range(1, Nm // step + 1):
        f = [0] * (Nm + 1)
        for kk in range(0, min(2, Nm // (step * n)) + 1):
            f[step * n * kk] = (-1) ** kk * math.comb(2, kk)
        f11_prod = mul(f11_prod, f, Nm)
f11_series = [0] + f11_prod[:Nm]
check(f11_series[1:8] == [1, -2, -1, 2, 1, 2, -2],
      "f11 = eta^2 eta(11tau)^2 has q - 2q^2 - q^3 + 2q^4 + q^5 + 2q^6 - 2q^7",
      str(f11_series[1:8]))
check(f11_series[8] == 0 and f11_series[9] == -2,
      "f11 q^8 coefficient is 0, q^9 is -2 (directive writes '-2q^7-...')")
diff = [tO[n] - tI[3 * n] for n in range(1, 13)]
check(diff == [4 * f11_series[n] for n in range(1, 13)],
      "theta_O - theta_I (q^{N/3}) = 4*f11 for n<=12", str(diff[:8]))
check("4D quaternary/ternary quadratic form differences of level 11" in directive,
      "Directive Track4 H4B says '4D quaternary/ternary quadratic form differences of level 11'")
info("Weight check: a ternary (3-variable) theta series has weight 3/2; weight 2 requires a "
     "quaternary (4-variable) form. The quaternion norm form is quaternary.")

check(abs(32 / 1.02 - 31.37) < 0.05 and abs(32 / 1.67 - 19.16) < 0.05,
      "Track2 H2A: 32/1.02 = 31.37x vs FP32 and 32/1.67 = 19.16x -> 31.3x / 19.2x",
      f"{32/1.02:.2f}, {32/1.67:.2f}")
check(abs(1 + 16 / 768 - 1.020833) < 1e-6 and abs(1 + 16 / 24 - 1.66667) < 1e-5,
      "Track2 H2A: 24-bit shape per 24D = 1 bpw; 1 global FP16 scale in 768D -> "
      "1+16/768 = 1.020833 bpw; per-24D FP16 scale -> 1+16/24 = 1.66667 bpw")
check(abs(1 + 32 / 768 - 1.041667) < 1e-6,
      "Track2 H2A alternative: a global FP32 scale would be 1.041667 bpw (30.7x), not 1.02 bpw")

check(abs((1 / 2 - 1 / 3) - 1 / 6) < 1e-15,
      "Track5 H5A: branch-B interval [1/3,1/2] has width w_B = 1/6")
scad = readtxt(os.path.join(EXP, "berggren_n2_acoustic_tube.scad"))
check("min_wall_thickness = 2.4" in scad and "min_wall_thickness >= 2.4" in scad,
      "Track5: berggren_n2_acoustic_tube.scad has min_wall_thickness = 2.4 "
      "(Round29 version on disk at audit start had 2.0; modified concurrently)")
check(subprocess.run(["which", "openscad"], capture_output=True).returncode != 0,
      "Track5: no openscad binary available (manifoldness/STL cannot be verified by rendering)")

check(abs(0.703 - dAC) > 0.1 and "0.703" in directive,
      "Track3 H3A still writes 'Fractal Weyl beta ~ delta_AC ~ 0.703' although true delta_AC=0.82895")
check("2D fractal Weyl exponent would be 1+\u03b4/2 or 1+\u03b4, not \u03b4" in errata,
      "ERRATA §8 says 2D fractal Weyl exponent would be 1+delta/2 or 1+delta, not delta "
      "(reconcile with Track3 beta~delta_AC)")

codec_src = readtxt(os.path.join(EXP, "round29_llm_turyn_hessian.py"))
for fn in ["def build_codec_tables", "def encode_shell3", "def decode_shell3",
           "def check_all_indices", "def encode_many", "def decode_many"]:
    check(fn in codec_src, f"Round29 codec function present: {fn}")
check("def gen_E8" in codec_src and "def make_e8_codebook" in codec_src and
      "def decode_lee_ch3" in codec_src,
      "Round29 script also has E8 codebook and Leech decoder (reusable for Track4 H4C)")

for n in [3, 5, 7, 9]:
    check(all(abs(complex(sum(sp.exp(2 * sp.pi * sp.I * j * k / n) for k in range(n)))) < 1e-12
              for j in range(1, n)),
          f"C_{n}: sum of every nontrivial character over the group = 0 "
          f"(so sum chi(g)*R = 0 for any R, independent of forms)")
check("for odd n=2m+1 the real cosine combination 1+2" in directive,
      "Track1 GenericPoleCancellation: real cosine combination stated for odd n only "
      "(n=2, D=5, is 1+(-1)^j = 0)")
check("Σ_{g∈C_n} χ(g)R=0" in directive,
      "Track1 GenericPoleCancellation: stated conclusion is pure character orthogonality "
      "(no form action enters)")

info("Round29 use of H4A/H4B = codec / hybrid shell2+3; Round30 Track4 reuses H4A/H4B for "
     "S28 / X0(11) -> naming collision in reports")

# ===========================================================================
section("H. ROUND29 ARTIFACTS AND DIRECTIVE TEXT CROSS-CHECKS")
# ===========================================================================
for path in ["round29/SUMMARY.md", "round29/baseline-audit.md", "round29/track2-complex-ruelle.md",
              "round29/track3-e8-s24-d71.md", "round29/track4-turyn-hessian.md",
              "round29/track5-acoustic-2d.md", "round29/prove2me-mining.md",
              "round29/prove2me-lean-integration.md", "round29/prove2me-opportunities.md",
              "round28/SUMMARY.md", "round27/SUMMARY.md"]:
    check(os.path.exists(os.path.join(ROOT, path)), f"required reading exists: {path}")
for needle, label in [
    ("0.056840309066", "Z_T(2)=0.056840309066"),
    ("0.6850171051", "D=5 finite value 0.6850171051"),
    ("0.8289509287", "delta_AC 0.8289509287"),
    ("19/20", "Lean upper bound 19/20"),
    ("2A=B", "Tunnell 2A=B"),
    ("2C=D", "Tunnell 2C=D"),
    ("11520t^8-16128t^6+6720t^4-840t^2+15", "corrected C8"),
    ("31.1.b.a", "D=31 newform 31.1.b.a"),
    ("71.1.b.a", "D=71 LMFDB 71.1.b.a"),
    ("0.355511067", "Delta_ess 0.355511067"),
    ("85,900", "codec 85,900 bytes"),
    ("+0.0049", "hybrid +0.0049 dB"),
    ("## 9. Round 29", "section 9 Round 29"),
]:
    check(needle in errata, f"ERRATA contains: {label}")
check("Tunnell" in directive and "2A=B" not in directive,
      "Round30 directive mentions 'Tunnell criterion' without parity; "
      "ERRATA correction (2A=B odd / 2C=D even) still applies")
check("D7 newforms" in directive,
      "Directive §2 D=71 says 'three conjugate weight-1 D7 newforms'; correct is 3 embeddings "
      "of one orbit 71.1.b.a, Cl=C7, Gal(H/Q)=D7")

for path in ["experiments/pythagorean_zeta_round30_weyl_bgs.py",
              "experiments/pythagorean_zeta_round30_s28_gkp.py",
              "experiments/round30_leech24_rag_router.py",
              "experiments/round30_cavity_ruelle_benchtop.py",
              "experiments/measure_acoustic_tube.py"]:
    info(f"Round30 deliverable {path}",
         "present" if os.path.exists(os.path.join(ROOT, path))
         else "not yet present (snapshot)")

P()
P("=" * 78)
P(f"SUMMARY: {len(PASSES)} passed, {len(FAILS)} failed; elapsed {time.time() - T0:.1f}s")
if FAILS:
    P("FAILED: " + "; ".join(FAILS))
P("=" * 78)
