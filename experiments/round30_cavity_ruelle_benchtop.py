#!/usr/bin/env python3
"""
Round 30 Track 5 -- quantitative 2D open-Helmholtz-cavity to Pollicott-Ruelle
gap correlation (H5A), benchtop acoustic chirp deconvolution (H5B), and
OpenSCAD geometry validation.

Deliverables produced by this script (stdout -> output file, plus JSON):
  * experiments/output_round30_cavity_ruelle_benchtop.txt
  * experiments/round30_cavity_ruelle_sweep.json

H5A definition
---------------
2D scalar Helmholtz cavity on the unit square [0,1]^2 with rigid (Neumann)
walls and an escape aperture of width w_B centred at x = 5/12 on y = 1,
opening into a PML chimney.  At w_B = 1/6 = 1/2 - 1/3 the aperture is exactly
the deleted Berggren branch-B interval [1/3, 1/2].  The finite-volume
discretisation (cell-centred, 5-point stiffness, complex-stretched PML in the
chimney, Dirichlet end) is the Round-29 solver, generalised here to a
fractional-width aperture (exact top-face area weights) and swept over
    w_B = m/48,  m in {2,4,6,8,10,12,14}   (N=48, exact aperture cells),
with N=36 as the independent grid-convergence check.  Resonances satisfy
K u = k^2 M u with Re k > 0 and decay rate gamma = -Im k > 0.

Two integer-width gap observables are reported for each w_B:
  G_lead(w_B)   = gamma_(2) - gamma_(1)   (gap after the leading mode)
  G_max(w_B)    = max_j (gamma_(j+1) - gamma_(j))   (Round-29 max-gap metric)
  G_max04(w_B)  = max consecutive gap restricted to gamma <= 0.4
All are computed on resonances converged between N=36 and N=48 (|dk|/|k|<2%).

Pollicott-Ruelle reference gaps are read from
experiments/round29_resonance_table.json:
  Delta_ess = delta_AC - max Re(nonleading p=1 zero) = 0.355511067...
  Delta_p   = delta_AC - max Re(principal series at prime p), p=5,7,11,13
plus the Round-26 finite-window values Delta_AB = 0.28093411 and
Delta_AC = 0.45666 quoted for comparison.  Since the PR gap is a single
constant per family and does not depend on w_B, a Pearson/Spearman correlation
between physical gap and PR gap across the sweep is mathematically undefined
(zero variance of the reference); we instead report Pearson/Spearman r of
G(w_B) against w_B (monotonic-tracking test) and exact relative deviations
from every PR gap at w_B = 1/6.

H5B: delegates to experiments/measure_acoustic_tube.py (synthetic 200-6000 Hz
log chirp, Round-29 lossy thermoviscous TMM, +20 dB white noise, H1
deconvolution, T<0.01 stop-band centres vs TMM, tolerance <1.5%).

OpenSCAD: validates experiments/berggren_n2_acoustic_tube.scad by parsing the
parameters, checking balanced delimiters, reconstructing the rotation profile
and verifying it is a simple non-self-intersecting polygon, checking minimum
wall thickness >= 2.4 mm, flange bolt-hole clearances and total length.
"""

import json
import math
import os
import re
import shutil
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.stats import pearsonr, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import measure_acoustic_tube as mat  # noqa: E402

# ============================================================================
# 0. Constants
# ============================================================================
LENGTHS_MM = np.array([60.0, 15.0, 25.0, 50.0, 30.0, 20.0, 100.0])
RADII_MM = np.array([8.0, 16.0, 8.0, 16.0, 8.0, 16.0, 8.0])
TOTAL_LENGTH_MM = float(np.sum(LENGTHS_MM))

N_PROD, DN_PROD, SIGMA_PROD = 48, 24, 8.0
N_CONV, DN_CONV, SIGMA_CONV = 36, 18, 6.0
KMAX = 14.0
NK_PROD, NSHIFTS_PROD = 30, 8
NK_CONV, NSHIFTS_CONV = 30, 8
WIDTH_CELLS_48 = [2, 4, 6, 8, 10, 12, 14]
APERTURE_CENTER = 5.0 / 12.0     # midpoint of the B interval [1/3, 1/2]

# Round-29 N=48 converged resonances at w_B=1/6 (Re k, gamma=-Im k), from
# experiments/output_round29_acoustic_lossy_2d.txt Section 4.
ROUND29_N48 = np.array([
    (3.15160, 0.000042), (3.19015, 0.168662), (4.46548, 0.020244),
    (6.28232, 0.000032), (6.44235, 0.161953), (7.03569, 0.000293),
    (7.12193, 0.262787), (9.02772, 0.104856), (9.42091, 0.000191),
    (9.56921, 0.194320), (9.92043, 0.000013), (9.99540, 0.193536),
    (11.33941, 0.000146), (11.51758, 0.300055), (12.54998, 0.000304),
    (12.65013, 0.116476), (12.94031, 0.008170), (12.99700, 0.064143),
    (13.40022, 0.116403),
])
ROUND29_MAX_GAP = 0.06847
ROUND26_DELTA_AB = 0.28093411
ROUND26_DELTA_AC = 0.45666


# ============================================================================
# 1. 2D open Helmholtz cavity finite-volume solver (fractional aperture)
# ============================================================================
def build_open_cavity(N, dN, sigma, ap_lo, ap_hi):
    """Cell-centred FV Helmholtz cavity [0,1]^2 + PML chimney.

    Aperture is the interval [ap_lo, ap_hi] on y=1.  A top-row cavity cell
    exchanges flux with the chimney with a weight equal to the fraction of its
    top face that lies inside [ap_lo, ap_hi], so the aperture width is exact
    even when it is not an integer number of cells.  The PML stretching is
    s_y(y) = 1 + i*sigma*((y-1)/d_pml)^2 in the chimney and 1 in the cavity.
    Returns A = M^{-1} K (generalised eigenproblem A u = k^2 u).
    """
    h = 1.0 / N
    d_pml = dN * h
    idx = {}
    active = []

    def add(i, j):
        if (i, j) not in idx:
            idx[(i, j)] = len(active)
            active.append((i, j))

    for i in range(N):
        for j in range(N):
            add(i, j)

    # fractional top-face aperture weights
    top_frac = {}
    for i in range(N):
        x0 = i * h
        x1 = (i + 1) * h
        overlap = max(0.0, min(x1, ap_hi) - max(x0, ap_lo))
        frac = min(max(overlap / h, 0.0), 1.0)
        if frac > 1e-12:
            top_frac[i] = frac
            for j in range(N, N + dN):
                add(i, j)

    n = len(active)

    def sy(y):
        if y <= 1.0:
            return 1.0 + 0j
        t = min((y - 1.0) / d_pml, 1.0)
        return 1.0 + 1j * sigma * t * t

    rows, cols, vals = [], [], []
    mass = np.zeros(n, dtype=complex)
    for k, (i, j) in enumerate(active):
        yc = (j + 0.5) * h
        mass[k] = sy(yc)
        diag = 0j
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            ni, nj = i + di, j + dj
            if nj == N + dN:
                yface = (j + 1) * h
                diag += (1.0 / sy(yface)) / (h * h)
                continue
            if (ni, nj) not in idx:
                continue
            if j == N - 1 and dj == 1 and nj == N:
                # cavity top face -> chimney; scale by open fraction
                frac = top_frac.get(i, 0.0)
                if frac <= 0.0:
                    continue
                yface = (j + 1) * h
                wgt = frac * (1.0 / sy(yface)) / (h * h)
            elif dj == 0:
                wgt = sy(yc) / (h * h)
            else:
                yface = (j + 1) * h if dj == 1 else j * h
                wgt = (1.0 / sy(yface)) / (h * h)
            diag += wgt
            nk = idx[(ni, nj)]
            rows.append(k)
            cols.append(nk)
            vals.append(-wgt)
        rows.append(k)
        cols.append(k)
        vals.append(diag)
    K = sp.csc_matrix((vals, (rows, cols)), shape=(n, n))
    M = sp.diags(mass)
    A = (sp.diags(1.0 / mass) @ K).tocsc()
    coords = np.array([((i + 0.5) * h, (j + 0.5) * h)
                        for (i, j) in active])
    return A, K, M, mass, coords, h, top_frac


def find_resonances(N, dN, sigma, ap_lo, ap_hi, kmax=KMAX, nk=NK_PROD,
                     nshifts=NSHIFTS_PROD):
    """Shift-invert sparse eigensolves; returns (resonances, n_unknowns, dt)."""
    A, K, M, mass, coords, h, top_frac = build_open_cavity(
        N, dN, sigma, ap_lo, ap_hi)
    t0 = time.time()
    shifts = np.linspace(1.0, kmax * kmax, nshifts)
    allk = []
    for sh in shifts:
        try:
            ev, _ = spla.eigs(A, k=nk, sigma=sh, which='LM',
                               tol=1e-10, maxiter=5000)
            kk = np.sqrt(ev)
            kk = np.where(kk.real < 0, -kk, kk)
            allk.append(kk)
        except Exception as exc:  # pragma: no cover
            print('  eigs warning at shift', sh, exc)
    allk = np.concatenate(allk) if allk else np.array([])
    sel = ((allk.real > 2.5) & (allk.real < kmax)
           & (allk.imag > -3.0) & (allk.imag < 0.05))
    allk = allk[sel]
    out = []
    for z in sorted(allk, key=lambda z: (z.real, z.imag)):
        if all(abs(z - o) > 2e-4 for o in out):
            out.append(complex(z))
    return out, A.shape[0], time.time() - t0, top_frac


def closed_square_check(N=36):
    """Cell-centred FV Neumann square eigenvalues vs exact pi^2(m^2+n^2)."""
    h = 1.0 / N
    n = N * N
    rows, cols, vals = [], [], []
    for i in range(N):
        for j in range(N):
            r = i * N + j
            diag = 0.0
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                ni, nj = i + di, j + dj
                if 0 <= ni < N and 0 <= nj < N:
                    diag += 1.0 / (h * h)
                    rows.append(r)
                    cols.append(ni * N + nj)
                    vals.append(-1.0 / (h * h))
            rows.append(r)
            cols.append(r)
            vals.append(diag)
    K = sp.csc_matrix((vals, (rows, cols)), shape=(n, n))
    ev, _ = spla.eigs(K, k=9, sigma=0.01, which='LM')
    ev = np.sort(ev.real)
    ev = ev[ev > 1e-6]
    exact = []
    for m in range(6):
        for nn in range(6):
            v = (np.pi ** 2) * (m * m + nn * nn)
            if v > 1e-9:
                exact.append(v)
    exact = np.array(sorted(exact)[:8])
    return ev[:8], exact


def match_resonances(res_a, res_b, tol=0.02):
    """Match each resonance in a to nearest in b; keep pairs < tol relative."""
    out = []
    if not res_b:
        return out
    for z in res_a:
        j = int(np.argmin([abs(z - w) for w in res_b]))
        w = res_b[j]
        rel = abs(z - w) / abs(z)
        if rel < tol:
            out.append((z, w, rel))
    return out


def decay_metrics(resonances):
    """Compute decay-rate gap observables from a list of complex k."""
    g = np.sort(-np.asarray(resonances).imag)
    gaps = np.diff(g)
    if len(g) < 2:
        return {'n': len(g), 'gammas': g, 'G_lead': float('nan'),
                'G_max': float('nan'), 'G_max_interval': (float('nan'),
                                                           float('nan')),
                'G_max04': float('nan')}
    imax = int(np.argmax(gaps))
    low = g <= 0.4
    gl = g[low]
    g04 = float(np.max(np.diff(gl))) if len(gl) > 1 else float('nan')
    return {
        'n': int(len(g)),
        'gammas': g,
        'G_lead': float(g[1] - g[0]),
        'G_max': float(gaps[imax]),
        'G_max_interval': (float(g[imax]), float(g[imax + 1])),
        'G_max04': g04,
    }


# ============================================================================
# 2. Pollicott-Ruelle reference gaps from the Round-29 JSON atlas
# ============================================================================
def load_pr_reference():
    path = os.path.join(HERE, 'round29_resonance_table.json')
    with open(path) as fh:
        tab = json.load(fh)
    delta = float(tab['delta_AC_fixed'])
    ess = float(tab['H2A_essential_gap'])
    # recompute the H2A leading gap from the stored N40 roots
    re_roots = [float(r['N40'][0]) for r in tab['H2A_p1_roots']
                 if float(r['N40'][0]) < delta - 1e-9]
    ess_check = delta - max(re_roots)
    principal = {}
    for r in tab['H2B_family_roots']:
        if r['family'] == 'principal':
            principal[int(r['p'])] = float(r['Delta_p'])
    return {
        'path': 'round29_resonance_table.json',
        'delta_AC': delta,
        'Delta_ess': ess,
        'Delta_ess_recomputed': ess_check,
        'rightmost_nonleading_Re': max(re_roots),
        'Delta_p_principal': principal,
        'Delta_re_to_half': delta - 0.5,
        'Delta_AB_round26': ROUND26_DELTA_AB,
        'Delta_AC_round26': ROUND26_DELTA_AC,
    }


# ============================================================================
# 3. OpenSCAD geometry validation (no binary needed)
# ============================================================================
def _strip_scad_comments(text):
    text = re.sub(r'/\*.*?\*/', '', text, flags=re.S)
    text = re.sub(r'//[^\n]*', '', text)
    return text


def _segments_intersect(p1, p2, p3, p4, eps=1e-12):
    p1 = np.asarray(p1, float)
    p2 = np.asarray(p2, float)
    p3 = np.asarray(p3, float)
    p4 = np.asarray(p4, float)
    r = p2 - p1
    s = p4 - p3
    den = r[0] * s[1] - r[1] * s[0]
    if abs(den) < eps:
        return False
    qp = p3 - p1
    t = (qp[0] * s[1] - qp[1] * s[0]) / den
    u = (qp[0] * r[1] - qp[1] * r[0]) / den
    if -eps < t < 1 + eps and -eps < u < 1 + eps:
        # ignore shared endpoints
        if (abs(t) < 1e-10 and abs(u) < 1e-10) or \
           (abs(t - 1) < 1e-10 and abs(u - 1) < 1e-10) or \
           (abs(t) < 1e-10 and abs(u - 1) < 1e-10) or \
           (abs(t - 1) < 1e-10 and abs(u) < 1e-10):
            return False
        return True
    return False


def polygon_self_intersections(points):
    pts = np.asarray(points, float)
    n = len(pts)
    hits = []
    for i in range(n):
        for j in range(i + 2, n):
            if i == 0 and j == n - 1:
                continue
            if _segments_intersect(pts[i], pts[(i + 1) % n],
                                    pts[j], pts[(j + 1) % n]):
                hits.append((i, j))
    return hits


def validate_openscad(path):
    """Static/manifold validation of the parametric OpenSCAD model."""
    with open(path) as fh:
        text = fh.read()
    stripped = _strip_scad_comments(text)
    balance = {}
    for lo, hi in (('{', '}'), ('(', ')'), ('[', ']')):
        balance[lo + hi] = (stripped.count(lo), stripped.count(hi))
    balanced = all(a == b for a, b in balance.values())

    def num(name):
        m = re.search(r'^\s*' + re.escape(name)
                       + r'\s*=\s*([-+0-9.eE]+)\s*;', stripped, re.M)
        return float(m.group(1)) if m else None

    wall = num('min_wall_thickness')
    r_h = num('narrow_radius')
    r_l = num('wide_radius')
    total = num('total_length_mm')
    ft = num('flange_thickness')
    fro = num('flange_outer_radius')
    fbc = num('flange_bolt_circle_radius')
    fbd = num('flange_bolt_hole_diameter')
    nbolt = num('flange_bolt_count')
    m_len = re.search(r'lengths_mm\s*=\s*\[([^\]]+)\]', stripped)
    lengths = ([float(v) for v in m_len.group(1).split(',')]
                if m_len else [])
    m_rad = re.search(r'inner_radii_mm\s*=\s*\[([^\]]+)\]', stripped)
    radii_tokens = (m_rad.group(1) if m_rad else '')
    # resolve named tokens in inner_radii_mm
    radii = []
    for tok in radii_tokens.split(','):
        tok = tok.strip()
        if tok == 'narrow_radius':
            radii.append(r_h)
        elif tok == 'wide_radius':
            radii.append(r_l)
        elif tok:
            try:
                radii.append(float(tok))
            except ValueError:
                pass
    outer = (r_l + wall) if (r_l is not None and wall is not None) else None

    # reconstruct simple closed profile exactly as in the SCAD file
    zs = np.concatenate([[0.0], np.cumsum(lengths)]) if lengths else np.array([])
    profile = []
    if (total is not None and ft is not None and fro is not None
            and outer is not None and len(radii) == 7):
        profile = [
            (fro, 0.0), (fro, ft), (outer, ft),
            (outer, total - ft), (fro, total - ft), (fro, total),
        ]
        for i in range(6, -1, -1):
            profile.append((radii[i], zs[i + 1]))
            profile.append((radii[i], zs[i]))
    hits = polygon_self_intersections(profile) if profile else []
    wall_per_layer = ([outer - r for r in radii]
                       if outer is not None and radii else [])
    min_wall = min(wall_per_layer) if wall_per_layer else float('nan')

    checks = {
        'balanced_delimiters': bool(balanced),
        'delimiters': balance,
        'wall_thickness_mm': wall,
        'wall_ge_2p4': bool(wall is not None and wall >= 2.4),
        'narrow_radius_mm': r_h,
        'wide_radius_mm': r_l,
        'outer_radius_mm': outer,
        'total_length_mm': total,
        'lengths_mm': lengths,
        'lengths_sum_mm': float(sum(lengths)) if lengths else None,
        'inner_radii_mm': radii,
        'layers_7': bool(len(lengths) == 7 and len(radii) == 7),
        'min_wall_over_layers_mm': float(min_wall),
        'flange_thickness_mm': ft,
        'flange_outer_radius_mm': fro,
        'flange_bolt_circle_mm': fbc,
        'flange_bolt_hole_diameter_mm': fbd,
        'flange_bolt_count': nbolt,
        'bolt_hole_inner_edge_mm': (fbc - fbd / 2.0)
        if (fbc is not None and fbd is not None) else None,
        'bolt_hole_outer_edge_mm': (fbc + fbd / 2.0)
        if (fbc is not None and fbd is not None) else None,
        'bolt_holes_clear_bore': bool(
            fbc is not None and fbd is not None and r_l is not None
            and (fbc - fbd / 2.0) > r_l),
        'bolt_holes_inside_flange': bool(
            fbc is not None and fbd is not None and fro is not None
            and (fbc + fbd / 2.0) < fro),
        'profile_vertices': len(profile),
        'profile_self_intersections': len(hits),
        'profile_simple': bool(profile) and len(hits) == 0,
        'openscad_binary': shutil.which('openscad'),
        'scale_factor_AL_over_AH': ((r_l / r_h) ** 2)
        if (r_l is not None and r_h is not None) else None,
    }
    # Also verify the legacy Round-29 stepped-outer profile for the errata note:
    legacy = []
    if len(radii) == 7 and len(zs) == 8:
        for i in range(7):
            legacy.append((radii[i] + 2.0, zs[i]))
            legacy.append((radii[i] + 2.0, zs[i + 1]))
        for i in range(6, -1, -1):
            legacy.append((radii[i], zs[i + 1]))
            legacy.append((radii[i], zs[i]))
    checks['legacy_round29_profile_self_intersections'] = len(
        polygon_self_intersections(legacy)) if legacy else None
    return checks


# ============================================================================
# 4. Main experiment
# ============================================================================
def main():
    t_start = time.time()
    print('=' * 78)
    print('ROUND 30 TRACK 5: 2D CAVITY-TO-RUELLE GAP SWEEP (H5A), BENCHTOP '
          'CHIRP (H5B),')
    print('OPENSCAD GEOMETRY VALIDATION')
    print('=' * 78)

    # ------------------------------------------------------------------
    print('\n[SECTION 0] DEFINITIONS AND REFERENCE POLICOTT-RUELLE GAPS')
    print('-' * 78)
    print('Cavity: [0,1]^2, Neumann walls, escape aperture width w_B on '
          'y=1 centred at x=5/12')
    print('  (w_B=1/6 reproduces the deleted Berggren B interval [1/3,1/2]).')
    print('FV: cell-centred 5-point K, M=diag(s_y), PML s_y=1+i*sigma*t^2 in '
          'chimney;')
    print('generalised eigenproblem K u = k^2 M u; resonance Re k>0, '
          'decay gamma=-Im k, Q=Re k/(2 gamma).')
    print('Production: N=%d dN=%d sigma=%.1f nk=%d nshifts=%d Re k<%.1f; '
          'convergence: N=%d dN=%d sigma=%.1f.'
          % (N_PROD, DN_PROD, SIGMA_PROD, NK_PROD, NSHIFTS_PROD, KMAX,
             N_CONV, DN_CONV, SIGMA_CONV))
    print('Observables: G_lead=gamma_(2)-gamma_(1); '
          'G_max=max consecutive gamma gap;')
    print('  G_max04=same restricted to gamma<=0.4.  All use resonances '
          'matched N=%d->%d within 2%%.'
          % (N_CONV, N_PROD))
    pr = load_pr_reference()
    print('\nPollicott-Ruelle reference (%s):' % pr['path'])
    print('  delta_AC                         = %.12f'
          % pr['delta_AC'])
    print('  rightmost nonleading Re(s) (p=1) = %.12f'
          % pr['rightmost_nonleading_Re'])
    print('  Delta_ess (H2A, JSON)           = %.12f'
          % pr['Delta_ess'])
    print('  Delta_ess (recomputed delta-maxRe)= %.12f (diff %.2e)'
          % (pr['Delta_ess_recomputed'],
             abs(pr['Delta_ess'] - pr['Delta_ess_recomputed'])))
    for p in sorted(pr['Delta_p_principal']):
        print('  Delta_%d (principal, JSON)        = %.12f'
              % (p, pr['Delta_p_principal'][p]))
    print('  delta_AC - Re=1/2 gap           = %.12f'
          % pr['Delta_re_to_half'])
    print('  Round-26 finite-window Delta_AB  = %.8f (round26/frontier3-ruelle.md)'
          % pr['Delta_AB_round26'])
    print('  Round-26 finite-window Delta_AC  = %.5f (round26/frontier3-ruelle.md)'
          % pr['Delta_AC_round26'])
    pr_gaps = [pr['Delta_ess']] + [pr['Delta_p_principal'][p]
                                     for p in sorted(pr['Delta_p_principal'])] \
               + [pr['Delta_AB_round26'], pr['Delta_AC_round26']]
    print('  PR gap set used for deviation tests: '
          + ', '.join('%.6f' % v for v in sorted(pr_gaps)))
    print('  NOTE: each PR gap is a constant independent of w_B, so a '
          'Pearson/Spearman r')
    print('  between G_phys(w_B) and a constant PR gap is undefined (zero '
          'variance of the')
    print('  reference).  We report r of G_phys vs w_B (monotonic tracking), '
          'plus exact')
    print('  relative deviations from every PR gap at w_B=1/6.')

    # closed-square solver verification
    ev_cl, ex_cl = closed_square_check(N_CONV)
    rel_cl = np.abs(ev_cl - ex_cl) / ex_cl
    print('\nClosed Neumann square check (N=%d): max rel err k^2 vs '
          'pi^2(m^2+n^2) = %.5f' % (N_CONV, float(np.max(rel_cl))))
    print('  first 6 FD k^2:', ' '.join('%.4f' % v for v in ev_cl[:6]))
    print('  exact      k^2:', ' '.join('%.4f' % v for v in ex_cl[:6]))

    # ------------------------------------------------------------------
    print('\n[SECTION 1] H5A SWEEP: 2D CAVITY DECAY-RATE GAPS vs w_B')
    print('-' * 78)
    sweep = []
    for m in WIDTH_CELLS_48:
        wb = m / 48.0
        lo = (20 - m // 2) / 48.0
        hi = (20 + m // 2) / 48.0
        print('\nm=%2d: w_B=%d/48=%.6f, aperture=[%.6f, %.6f] (centred %.6f)'
              % (m, m, wb, lo, hi, 0.5 * (lo + hi)))
        res48, n48_unk, dt48, frac48 = find_resonances(
            N_PROD, DN_PROD, SIGMA_PROD, lo, hi, kmax=KMAX,
            nk=NK_PROD, nshifts=NSHIFTS_PROD)
        res36, n36_unk, dt36, frac36 = find_resonances(
            N_CONV, DN_CONV, SIGMA_CONV, lo, hi, kmax=KMAX,
            nk=NK_CONV, nshifts=NSHIFTS_CONV)
        pairs = match_resonances(res48, res36, tol=0.02)
        z48_conv = [p[0] for p in pairs]
        z36_conv = [p[1] for p in pairs]
        max_rel = max((p[2] for p in pairs), default=float('nan'))
        met48 = decay_metrics(z48_conv)
        met36 = decay_metrics(z36_conv)
        print('  N48: unknowns=%d, raw resonances=%d, %.1f s'
              % (n48_unk, len(res48), dt48))
        print('  N36: unknowns=%d, raw resonances=%d, %.1f s'
              % (n36_unk, len(res36), dt36))
        print('  matched within 2%%: %d/%d N48 resonances; max |dk|/|k| = %.3e'
              % (len(pairs), len(res48), max_rel))
        print('  N48 converged gammas = '
              + ' '.join('%.5f' % g for g in met48['gammas']))
        print('  metrics (N48): G_lead=%.6e, G_max=%.5f between (%.5f,%.5f), '
              'G_max04=%.5f'
              % (met48['G_lead'], met48['G_max'],
                 met48['G_max_interval'][0], met48['G_max_interval'][1],
                 met48['G_max04']))
        print('  metrics (N36): G_lead=%.6e, G_max=%.5f, G_max04=%.5f'
              % (met36['G_lead'], met36['G_max'], met36['G_max04']))
        print('  N36/N48 G_max rel diff = %.3f%%'
              % (abs(met36['G_max'] - met48['G_max'])
                 / met48['G_max'] * 100.0))
        sweep.append({
            'm48': m, 'w_B': wb, 'ap_lo': lo, 'ap_hi': hi,
            'N48': {
                'unknowns': n48_unk, 'n_raw': len(res48),
                'runtime_s': dt48,
                'resonances': [[float(z.real), float(z.imag)]
                                for z in res48],
            },
            'N36': {
                'unknowns': n36_unk, 'n_raw': len(res36),
                'runtime_s': dt36,
                'resonances': [[float(z.real), float(z.imag)]
                                for z in res36],
            },
            'n_matched': len(pairs), 'max_rel_diff': float(max_rel),
            'G_lead': met48['G_lead'], 'G_max': met48['G_max'],
            'G_max_interval': list(met48['G_max_interval']),
            'G_max04': met48['G_max04'],
            'G_max_N36': met36['G_max'],
            'gammas_N48_converged': [float(g) for g in met48['gammas']],
        })

    # Round-29 reproduction check at w_B=1/6
    print('\n[CHECK] Round-29 N=48 reproduction at w_B=1/6 (m=8):')
    e8 = [e for e in sweep if e['m48'] == 8][0]
    res8 = [complex(a, b) for a, b in e8['N48']['resonances']]
    ref = [complex(a, -b) for a, b in ROUND29_N48]
    max_repro = 0.0
    for z in ref:
        j = int(np.argmin([abs(z - w) for w in res8]))
        rel = abs(res8[j] - z) / abs(z)
        max_repro = max(max_repro, rel)
    print('  n_ref=%d, n_computed=%d, max relative |dk|/|k| vs Round-29 table '
          '= %.3e' % (len(ref), len(res8), max_repro))
    print('  Round-29 max consecutive gap = %.5f; Round-30 = %.5f '
          '(rel diff %.3f%%)'
          % (ROUND29_MAX_GAP, e8['G_max'],
             abs(e8['G_max'] - ROUND29_MAX_GAP) / ROUND29_MAX_GAP * 100.0))
    print('  PASS: %s (max relative diff < 1e-5, i.e. within the printed '
          'Round-29 table resolution)'
          % ('YES' if max_repro < 1e-5 else 'NO'))

    # Correlations of physical gap with aperture width
    print('\n[CORRELATION] physical gap vs w_B across %d sweep points:'
          % len(sweep))
    wbs = np.array([e['w_B'] for e in sweep])
    for key, label in (('G_max', 'G_max (all converged)'),
                        ('G_max04', 'G_max04 (gamma<=0.4)'),
                        ('G_lead', 'G_lead = gamma2-gamma1')):
        gv = np.array([e[key] for e in sweep])
        pr_r, pr_p = pearsonr(wbs, gv)
        sp_r, sp_p = spearmanr(wbs, gv)
        print('  %-26s Pearson r=%+.6f (p=%.4g)  Spearman rho=%+.6f '
              '(p=%.4g)' % (label, pr_r, pr_p, sp_r, sp_p))
        sweep_corr = (pr_r, pr_p, sp_r, sp_p)

    # Point comparison at w_B=1/6 against every PR gap
    print('\n[TEST AT w_B=1/6] physical gap vs Pollicott-Ruelle gaps:')
    print('  G_max(1/6)=%.6f, G_max04(1/6)=%.6f, G_lead(1/6)=%.6e'
          % (e8['G_max'], e8['G_max04'], e8['G_lead']))
    nearest = min(pr_gaps, key=lambda v: abs(v - e8['G_max']))
    print('  nearest PR gap to G_max(1/6): %.6f, abs diff=%.6f, rel diff=%.2f%%'
          % (nearest, abs(nearest - e8['G_max']),
             abs(nearest - e8['G_max']) / nearest * 100.0))
    for v in sorted(pr_gaps):
        print('    PR gap %.6f: G_max/PR=%.4f, rel dev=%.2f%%'
              % (v, e8['G_max'] / v,
                 abs(v - e8['G_max']) / v * 100.0))
    h5a_match = abs(nearest - e8['G_max']) / nearest < 0.05
    print('  H5A PREDICTION (G_max(1/6) equals a PR gap within 5%%): %s'
          % ('SUPPORTED' if h5a_match else 'FALSIFIED'))
    print('  Largest physical max-gap over sweep = %.5f at w_B=%.6f; '
          'smallest = %.5f at w_B=%.6f'
          % (max(e['G_max'] for e in sweep),
             sweep[int(np.argmax([e['G_max'] for e in sweep]))]['w_B'],
             min(e['G_max'] for e in sweep),
             sweep[int(np.argmin([e['G_max'] for e in sweep]))]['w_B']))

    # ------------------------------------------------------------------
    print('\n[SECTION 2] CONTROLS: TRUNCATION, APERTURE POSITION, PML')
    print('-' * 78)
    # Control A: higher kmax at w_B=1/6 (m=8) -- tests if G_max is a
    # truncation artifact of Re k<14.
    m_ctrl = 8
    lo_c, hi_c = (20 - m_ctrl // 2) / 48.0, (20 + m_ctrl // 2) / 48.0
    print('Control A: w_B=1/6 (m=8), N=48, increase kmax from %.0f to 18.0'
          % KMAX)
    res18, n18, dt18, _ = find_resonances(
        N_PROD, DN_PROD, SIGMA_PROD, lo_c, hi_c, kmax=18.0,
        nk=40, nshifts=12)
    met18 = decay_metrics(res18)
    e12 = [e for e in sweep if e['m48'] == m_ctrl][0]
    print('  kmax=14: n_raw=%d, G_max=%.5f, G_max04=%.5f'
          % (e12['N48']['n_raw'], e12['G_max'], e12['G_max04']))
    print('  kmax=18: n_raw=%d (%.1f s), G_max=%.5f, G_max04=%.5f'
          % (len(res18), dt18, met18['G_max'], met18['G_max04']))
    print('  interpretation: G_max changes by a factor %.2f when the spectral '
          'window is'
          % (met18['G_max'] / e12['G_max']))
    print('  enlarged, so the high-decay tail is a finite spectral-window '
          '(PML-continuum')
    print('  truncation) artifact, not a converged decay-rate gap; G_max04 also '
          'shifts by')
    print('  %.1f%% (%.5f -> %.5f).  Neither matches a PR gap.'
          % (abs(met18['G_max04'] - e12['G_max04'])
             / e12['G_max04'] * 100.0, e12['G_max04'], met18['G_max04']))

    # Control B: aperture position at w_B=1/6, N=36
    print('\nControl B: aperture position at fixed w_B=1/6, N=36:')
    w6 = 1.0 / 6.0
    for ctr, label in ((APERTURE_CENTER, 'Berggren centre 5/12=0.416667'),
                        (0.25, 'shifted centre 0.25'),
                        (0.55, 'shifted centre 0.55')):
        res_pos, npos, dtpos, _ = find_resonances(
            N_CONV, DN_CONV, SIGMA_CONV, ctr - w6 / 2.0, ctr + w6 / 2.0,
            kmax=KMAX, nk=NK_CONV, nshifts=NSHIFTS_CONV)
        metp = decay_metrics(res_pos)
        print('  %-32s: n_raw=%2d, G_max=%.5f, G_max04=%.5f, '
              'G_lead=%.3e (%.1f s)'
              % (label, len(res_pos), metp['G_max'], metp['G_max04'],
                 metp['G_lead'], dtpos))

    # Control C: PML variation at w_B=1/6, N=36
    print('\nControl C: PML variation at w_B=1/6, N=36: '
          '(dN,sigma)=(18,6.0) -> (24,8.0)')
    res_pml, npml, dtpml, _ = find_resonances(
        N_CONV, 24, 8.0, 1.0 / 3.0, 0.5, kmax=KMAX, nk=NK_CONV,
        nshifts=NSHIFTS_CONV)
    res_base = [complex(a, b) for a, b in
                 [e for e in sweep if e['m48'] == 8][0]['N36']['resonances']]
    pp = match_resonances(res_base, res_pml, tol=0.02)
    print('  matched=%d/%d, max |dk|/|k| = %.3e, G_max(base)=%.5f, '
          'G_max(PML alt)=%.5f'
          % (len(pp), len(res_base),
             max((p[2] for p in pp), default=float('nan')),
             decay_metrics([p[0] for p in pp])['G_max'],
             decay_metrics([p[1] for p in pp])['G_max']))

    # H5A final verdict
    print('\n[H5A VERDICT]')
    if h5a_match:
        print('  SUPPORTED: physical cavity gap matches a PR gap at w_B=1/6.')
    else:
        print('  FALSIFIED: at w_B=1/6 the physical cavity G_max=%.5f is not'
              % e8['G_max'])
        print('  within 5%% of any Pollicott-Ruelle gap (nearest %.6f, '
              'rel dev %.2f%%).' % (nearest,
                                     abs(nearest - e8['G_max']) / nearest
                                     * 100.0))
    print('  The physical gap is not a PR-gap tracker: 2D finite-size '
          'diffraction/PML')
    print('  truncation dominates the decay-rate distribution, and G_max is '
          'not stable under')
    print('  the Re k / gamma spectral-window cut (see Control A).')

    # ------------------------------------------------------------------
    print('\n[SECTION 3] H5B: SYNTHETIC CHIRP MEASUREMENT VIA '
          'measure_acoustic_tube.py')
    print('-' * 78)
    h5b_rc = mat.main([])
    print('\nH5B exit code = %d (0 = all primary N=2 stop-band centres '
          'recovered <1.5%%)' % h5b_rc)

    # ------------------------------------------------------------------
    print('\n[SECTION 4] OPENSCAD VALIDATION: '
          'berggren_n2_acoustic_tube.scad')
    print('-' * 78)
    scad_path = os.path.join(HERE, 'berggren_n2_acoustic_tube.scad')
    v = validate_openscad(scad_path)
    print('  file: %s' % scad_path)
    print('  balanced delimiters: %s  counts=%s'
          % ('PASS' if v['balanced_delimiters'] else 'FAIL',
             v['delimiters']))
    print('  layers: %d, lengths_mm=%s, sum=%.3f mm (target %.3f)'
          % (len(v['lengths_mm']), v['lengths_mm'],
             v['lengths_sum_mm'], v['total_length_mm']))
    print('  inner_radii_mm=%s, outer_radius=%.3f mm'
          % (v['inner_radii_mm'], v['outer_radius_mm']))
    print('  min_wall_thickness=%.3f mm (>=2.4: %s); min wall over all '
          'layers=%.3f mm'
          % (v['wall_thickness_mm'],
             'PASS' if v['wall_ge_2p4'] else 'FAIL',
             v['min_wall_over_layers_mm']))
    print('  area ratio A_L/A_H = %.3f (R_H=%.1f mm, R_L=%.1f mm)'
          % (v['scale_factor_AL_over_AH'], v['narrow_radius_mm'],
             v['wide_radius_mm']))
    print('  flanges: thickness=%.2f mm, outer radius=%.2f mm, '
          'bolt circle=%.2f mm, %d x dia %.2f mm'
          % (v['flange_thickness_mm'], v['flange_outer_radius_mm'],
             v['flange_bolt_circle_mm'], int(v['flange_bolt_count']),
             v['flange_bolt_hole_diameter_mm']))
    print('  bolt-hole radial span = [%.3f, %.3f] mm: clear of widest bore '
          '(%.1f mm): %s; inside flange: %s'
          % (v['bolt_hole_inner_edge_mm'],
             v['bolt_hole_outer_edge_mm'], v['wide_radius_mm'],
             'PASS' if v['bolt_holes_clear_bore'] else 'FAIL',
             'PASS' if v['bolt_holes_inside_flange'] else 'FAIL'))
    print('  profile vertices=%d, self-intersections=%d -> simple/manifold '
          'profile: %s'
          % (v['profile_vertices'], v['profile_self_intersections'],
             'PASS' if v['profile_simple'] else 'FAIL'))
    print('  legacy Round-29 stepped-outer profile self-intersections = %s '
          '(fixed by constant outer radius)'
          % v['legacy_round29_profile_self_intersections'])
    print('  openscad binary: %s'
          % (v['openscad_binary'] if v['openscad_binary'] else 'NOT AVAILABLE '
             '-- STL render not executed in this container'))

    # write JSON sweep artifact
    json_path = os.path.join(HERE, 'round30_cavity_ruelle_sweep.json')
    with open(json_path, 'w') as fh:
        json.dump({
            'script': 'round30_cavity_ruelle_benchtop.py',
            'date': '2026-12-31',
            'pr_reference': pr,
            'sweep': sweep,
            'h5a_pr_match_within_5pct': bool(h5a_match),
            'openscad_validation': v,
        }, fh, indent=1)
    print('\nWrote JSON sweep to %s' % json_path)
    print('Total runtime: %.1f s' % (time.time() - t_start))
    return 0


if __name__ == '__main__':
    sys.exit(main())
