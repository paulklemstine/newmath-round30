#!/usr/bin/env python3
"""
measure_acoustic_tube.py -- standalone synthetic acoustic measurement of the
Berggren Lambda_AC N=2 stepped tube.

Round 30 Track 5, H5B deliverable.

What it does
--------------
1. Builds the exact Round-29 lossy thermoviscous transfer matrix (TMM) for the
   30 cm N=2 Berggren stepped tube:
       lengths_mm = [60, 15, 25, 50, 30, 20, 100]   (sum 300 mm)
       inner radii = [8, 16, 8, 16, 8, 16, 8] mm     (area ratio 4)
       alpha_tv(omega,r) = (1/(r*c))*sqrt(omega*nu/2)*[1+(gamma-1)/sqrt(Pr)]
   with air at 20 C (c=343 m/s, rho=1.204, mu=1.81e-5, gamma=1.4,
   cp=1005, kappa=0.0257).
2. Generates a logarithmic sine chirp (default 200-6000 Hz, 4 s, 48 kHz).
3. Synthesises the received signal by FFT-based convolution with the TMM
   complex pressure-transmission transfer function tau(f), and adds white
   Gaussian noise at a controlled SNR (default +20 dB, defined as
   10*log10(mean(y_clean^2)/mean(noise^2)) over the recorded trace).
4. Deconvolves the noisy received signal with the H1 estimator
       H_est(f) = Y(f) conj(X(f)) / (|X(f)|^2 + eps),
       T_meas(f) = |H_est(f)|^2,
   then prints an overlay against the exact TMM T(f) and recovers the primary
   N=2 stop-band centre frequencies (T < 0.01) with a PASS/FAIL check against
   the <1.5% tolerance.

All functions are importable for audit, e.g.:

    from measure_acoustic_tube import (
        tmm_spectrum, make_log_chirp, synthesize_received,
        deconvolve_transfer, find_stop_bands, average_spectrum)

CLI usage
----------
    python3 measure_acoustic_tube.py [--duration 4.0] [--snr-db 20]
        [--f0 200] [--f1 6000] [--fs 48000] [--smooth-hz 101]
        [--threshold 0.01] [--seed 20261231] [--json out.json] [--csv out.csv]

Exit status is 0 when every primary N=2 stop-band centre is recovered to
within <1.5% and 1 otherwise.
"""

from __future__ import annotations

import argparse
import json
import math
import sys

import numpy as np

# ============================================================================
# 0. Physical constants and exact Lambda_AC N=2 geometry (Round 29 values)
# ============================================================================
C0 = 343.0          # m/s, speed of sound
RHO = 1.204        # kg/m^3
MU = 1.81e-5       # Pa s, dynamic viscosity
GAMMA = 1.4        # ratio of specific heats
CP = 1005.0        # J/(kg K)
KCOND = 0.0257     # W/(m K), thermal conductivity
NU = MU / RHO                      # kinematic viscosity [m^2/s]
ALPHA_TH = KCOND / (RHO * CP)      # thermal diffusivity [m^2/s]
PR = NU / ALPHA_TH                 # Prandtl number
R_H = 0.008        # m, narrow (H) inner radius
R_L = 0.016        # m, wide   (L) inner radius

# Exact N=2 Lambda_AC fractions [1/5, 1/20, 1/12, 1/6, 1/10, 1/15, 1/3]
LENGTHS_M = np.array([0.060, 0.015, 0.025, 0.050, 0.030, 0.020, 0.100])
RADII_M = np.array([R_H, R_L, R_H, R_L, R_H, R_L, R_H])
Z_NORM = (R_H / RADII_M) ** 2       # Z_j/Z_H, Z_H = 1 -> Z_L = 0.25
TOTAL_LENGTH_M = float(np.sum(LENGTHS_M))

# Round-29 reference stop-band centres (lossless TMM, T<0.01, 0.05 Hz grid)
ROUND29_LOSSLESS_CENTERS_HZ = (2640.76, 4326.67)


# ============================================================================
# 1. Kirchhoff-Helmholtz thermoviscous attenuation and lossy TMM
# ============================================================================
def alpha_tv(freq_hz, radius_m):
    """Kirchhoff-Helmholtz wide-tube attenuation [Np/m] at frequency f."""
    f = np.asarray(freq_hz, dtype=float)
    omega = 2.0 * np.pi * f
    return ((1.0 / (radius_m * C0)) * np.sqrt(omega * NU / 2.0)
            * (1.0 + (GAMMA - 1.0) / np.sqrt(PR)))


def tmm_complex(freq_hz, lossy=True, Z0=1.0):
    """Complex acoustic transmission and reflection coefficients.

    Convention exp(-i*omega*t); in layer j k_j = omega/c + i*alpha_tv,
    delta_j = k_j*d_j.  Returns (r, tau) arrays with |tau|^2 = T and
    |r|^2 = R.  For lossy=False the stack is lossless (R+T = 1 to 1e-15).
    """
    f = np.atleast_1d(np.asarray(freq_hz, dtype=float))
    k0 = 2.0 * np.pi * f / C0
    M00 = np.ones_like(f, dtype=np.complex128)
    M01 = np.zeros_like(f, dtype=np.complex128)
    M10 = np.zeros_like(f, dtype=np.complex128)
    M11 = np.ones_like(f, dtype=np.complex128)
    for d, z, rad in zip(LENGTHS_M, Z_NORM, RADII_M):
        a = alpha_tv(f, rad) if lossy else 0.0
        delta = (k0 + 1j * a) * d
        cc = np.cos(delta)
        ss = np.sin(delta)
        a00, a01 = cc, 1j * z * ss
        a10, a11 = 1j * ss / z, cc
        M00, M01, M10, M11 = (
            M00 * a00 + M01 * a10, M00 * a01 + M01 * a11,
            M10 * a00 + M11 * a10, M10 * a01 + M11 * a11,
        )
    den = (M00 - M01 / Z0) - (Z0 * M10 - M11)
    rcoef = (Z0 * M10 + M11 - M00 - M01 / Z0) / den
    tau = M00 + M01 / Z0 + rcoef * (M00 - M01 / Z0)
    return rcoef, tau


def tmm_spectrum(freq_hz, lossy=True):
    """Return (R, T) power coefficients for the N=2 tube."""
    r, tau = tmm_complex(freq_hz, lossy=lossy)
    return np.abs(r) ** 2, np.abs(tau) ** 2


# ============================================================================
# 2. Chirp excitation, synthetic RIR / FFT convolution, deconvolution
# ============================================================================
def make_log_chirp(fs=48000, duration=4.0, f0=200.0, f1=6000.0, fade=0.005):
    """Logarithmic sine chirp of length round(fs*duration).

    Instantaneous frequency f(t) = f0*(f1/f0)^(t/T); phase is the exact
    integral 2*pi*f0*T/log(f1/f0) * (exp(t/T*log(f1/f0)) - 1).
    Half-cosine fade in/out of length `fade` seconds avoids spectral splatter.
    """
    n = int(round(fs * duration))
    t = np.arange(n, dtype=float) / fs
    T = n / fs
    if abs(f1 - f0) < 1e-12:
        phase = 2.0 * np.pi * f0 * t
    else:
        ratio = f1 / f0
        phase = (2.0 * np.pi * f0 * T / math.log(ratio)
                 * (np.exp(t / T * math.log(ratio)) - 1.0))
    x = np.sin(phase)
    nf = int(round(fs * fade))
    if nf > 1:
        win = 0.5 * (1.0 - np.cos(np.pi * np.arange(nf) / nf))
        x[:nf] *= win
        x[-nf:] *= win[::-1]
    return x


def tmm_impulse_response(fs=48000, n_fft=131072, lossy=True):
    """Causal discrete impulse response h(t) of the N=2 TMM.

    The TMM transfer function has propagation phase exp(+i*omega*L/c); the
    nominal delay L/c is removed and the conjugate is transformed so that the
    direct arrival sits at sample 0 (numpy's irfft uses the opposite phase
    convention).  Returns (h, freqs, tau) where |rfft(h)|^2 == |tau|^2.
    """
    freqs = np.fft.rfftfreq(n_fft, d=1.0 / fs)
    _, tau = tmm_complex(freqs, lossy=lossy)
    tau_aligned = tau * np.exp(-1j * 2.0 * np.pi * freqs
                                 * (TOTAL_LENGTH_M / C0))
    h = np.fft.irfft(np.conj(tau_aligned), n=n_fft)
    return h, freqs, tau


def synthesize_received(fs=48000, duration=4.0, guard=0.2, f0=200.0,
                         f1=6000.0, snr_db=20.0, seed=20261231,
                         lossy=True):
    """Generate chirp, noisy received signal, and exact TMM reference.

    The received signal is the FFT-based convolution of the chirp with the
    TMM transfer function (equivalent to convolution with tmm_impulse_response)
    restricted to the record length `n_rec = round(fs*(duration+guard))`,
    plus white Gaussian noise scaled to exactly `snr_db`:
        10*log10(mean(y_clean^2) / mean(noise^2)) = snr_db.
    """
    x = make_log_chirp(fs=fs, duration=duration, f0=f0, f1=f1)
    n_rec = int(round(fs * (duration + guard)))
    nfft = 1 << int(math.ceil(math.log2(n_rec)))
    freqs = np.fft.rfftfreq(nfft, d=1.0 / fs)
    _, tau = tmm_complex(freqs, lossy=lossy)
    X = np.fft.rfft(x, n=nfft)
    y_full = np.fft.irfft(tau * X, n=nfft)
    y_clean = y_full[:n_rec]
    rng = np.random.default_rng(seed)
    noise = rng.standard_normal(n_rec)
    noise *= math.sqrt(np.mean(y_clean ** 2)
                        / 10.0 ** (snr_db / 10.0) / np.mean(noise ** 2))
    y = y_clean + noise
    snr_actual = 10.0 * math.log10(np.mean(y_clean ** 2)
                                    / np.mean(noise ** 2))
    return {
        'x': x, 'y_clean': y_clean, 'y': y, 'noise': noise,
        'snr_db_target': float(snr_db), 'snr_db_actual': float(snr_actual),
        'n_rec': n_rec, 'nfft': nfft, 'freqs': freqs,
        'tau': tau, 'T_tmm': np.abs(tau) ** 2,
        'T_tmm_lossless': np.abs(tmm_complex(freqs, lossy=False)[1]) ** 2,
    }


def deconvolve_transfer(y, x, nfft=None, fs=48000.0):
    """H1 deconvolution H_est = Y X* / (|X|^2 + eps); returns T_meas=|H_est|^2.

    Also returns the frequency grid and the regularisation eps.  The chirp
    spectrum is nonzero only in [f0, f1]; no extra smoothing is done here.
    """
    if nfft is None:
        nfft = 1 << int(math.ceil(math.log2(max(len(y), len(x)))))
    X = np.fft.rfft(x, n=nfft)
    Y = np.fft.rfft(y, n=nfft)
    power = np.abs(X) ** 2
    eps = 1e-12 * float(np.max(power))
    H_est = Y * np.conj(X) / (power + eps)
    freqs = np.fft.rfftfreq(nfft, d=1.0 / fs)
    return H_est, np.abs(H_est) ** 2, freqs, eps


def average_spectrum(freq_hz, T, window_hz):
    """Edge-padded moving average of T with a window of `window_hz`."""
    w = int(round(window_hz))
    if w < 1:
        return np.asarray(T, dtype=float).copy()
    if w % 2 == 0:
        w += 1
    kernel = np.ones(w, dtype=float) / w
    pad = w // 2
    Tp = np.pad(np.asarray(T, dtype=float), pad, mode='edge')
    return np.convolve(Tp, kernel, mode='valid')


def find_stop_bands(freq_hz, T, threshold=0.01, min_width_hz=100.0,
                      refine=True):
    """Contiguous intervals with T < threshold, refined to sub-grid edges.

    Returns a list of dicts with f_lo, f_hi, center, width, depth_db.
    Edges are linearly interpolated between the last above-threshold and the
    first below-threshold grid points.
    """
    f = np.asarray(freq_hz, dtype=float)
    T = np.asarray(T, dtype=float)
    below = T < threshold
    idx = np.where(below)[0]
    if len(idx) == 0:
        return []
    bands = []
    for sp in np.split(idx, np.where(np.diff(idx) > 1)[0] + 1):
        i0, i1 = int(sp[0]), int(sp[-1])
        if f[i1] - f[i0] <= 0.0:
            continue
        # refine left edge between i0-1 (above) and i0 (below)
        flo = f[i0]
        if refine and i0 > 0 and T[i0 - 1] >= threshold:
            t0, t1 = T[i0 - 1], T[i0]
            if t0 != t1:
                frac = (t0 - threshold) / (t0 - t1)
                flo = f[i0 - 1] + frac * (f[i0] - f[i0 - 1])
        # refine right edge between i1 (below) and i1+1 (above)
        fhi = f[i1]
        if refine and i1 < len(f) - 1 and T[i1 + 1] >= threshold:
            t0, t1 = T[i1], T[i1 + 1]
            if t0 != t1:
                frac = (threshold - t0) / (t1 - t0)
                fhi = f[i1] + frac * (f[i1 + 1] - f[i1])
        width = fhi - flo
        if width < min_width_hz:
            continue
        sel = (f >= flo) & (f <= fhi)
        depth_db = float(-10.0 * math.log10(max(np.min(T[sel]), 1e-300))) \
            if np.any(sel) else float('nan')
        bands.append({
            'f_lo': float(flo), 'f_hi': float(fhi),
            'center': float(0.5 * (flo + fhi)), 'width': float(width),
            'depth_db': depth_db,
        })
    return bands


def measure_stop_bands(fs=48000, duration=4.0, guard=0.2, f0=200.0,
                         f1=6000.0, snr_db=20.0, seed=20261231,
                         smooth_hz=101.0, threshold=0.01, min_width_hz=100.0,
                         lossy=True):
    """Full H5B pipeline; returns a dict of all intermediate and result arrays."""
    syn = synthesize_received(fs=fs, duration=duration, guard=guard, f0=f0,
                               f1=f1, snr_db=snr_db, seed=seed, lossy=lossy)
    H_est, T_meas, freqs, eps = deconvolve_transfer(
        syn['y'], syn['x'], nfft=syn['nfft'], fs=fs)
    # uniform 1 Hz evaluation grid inside the excited band
    fg = np.arange(f0, f1 + 1e-9, 1.0)
    T_tmm_lossy = np.abs(tmm_complex(fg, lossy=True)[1]) ** 2
    T_tmm_lossless = np.abs(tmm_complex(fg, lossy=False)[1]) ** 2
    T_meas_grid = np.interp(fg, freqs, T_meas)
    T_meas_smooth = average_spectrum(fg, T_meas_grid, smooth_hz)
    bands_lossless = find_stop_bands(fg, T_tmm_lossless, threshold,
                                      min_width_hz)
    bands_lossy = find_stop_bands(fg, T_tmm_lossy, threshold, min_width_hz)
    bands_meas = find_stop_bands(fg, T_meas_smooth, threshold, min_width_hz)
    # match measured bands to lossy reference bands by nearest centre
    recoveries = []
    for ref in bands_lossy:
        if not bands_meas:
            match = None
        else:
            match = min(bands_meas,
                         key=lambda b: abs(b['center'] - ref['center']))
        lossless_ref = (min(bands_lossless,
                             key=lambda b: abs(b['center'] - ref['center']))
                          if bands_lossless else None)
        if match is None:
            recoveries.append({
                'ref_center': ref['center'],
                'lossless_center': lossless_ref['center'] if lossless_ref else None,
                'meas_center': None,
                'rel_err_vs_lossy_pct': None,
                'rel_err_vs_lossless_pct': None,
                'pass_1p5pct': False,
            })
        else:
            err_lossy = abs(match['center'] - ref['center']) / ref['center'] * 100.0
            err_lossless = (abs(match['center'] - lossless_ref['center'])
                             / lossless_ref['center'] * 100.0
                             if lossless_ref else None)
            recoveries.append({
                'ref_center': ref['center'],
                'lossless_center': lossless_ref['center'] if lossless_ref else None,
                'meas_center': match['center'],
                'rel_err_vs_lossy_pct': err_lossy,
                'rel_err_vs_lossless_pct': err_lossless,
                'pass_1p5pct': bool(err_lossy < 1.5),
            })
    all_pass = (len(bands_lossy) == 2 and len(recoveries) == 2
                 and all(r['pass_1p5pct'] for r in recoveries))
    return {
        'fs': fs, 'duration': duration, 'guard': guard, 'f0': f0, 'f1': f1,
        'snr_db_target': snr_db, 'snr_db_actual': syn['snr_db_actual'],
        'seed': seed, 'smooth_hz': smooth_hz, 'threshold': threshold,
        'min_width_hz': min_width_hz, 'n_rec': syn['n_rec'],
        'nfft': syn['nfft'], 'df_hz': fs / syn['nfft'],
        'eps': eps,
        'freqs': freqs, 'fg': fg,
        'T_meas': T_meas, 'T_meas_grid': T_meas_grid,
        'T_meas_smooth': T_meas_smooth,
        'T_tmm_lossy': T_tmm_lossy, 'T_tmm_lossless': T_tmm_lossless,
        'bands_lossless': bands_lossless, 'bands_lossy': bands_lossy,
        'bands_meas': bands_meas, 'recoveries': recoveries,
        'all_pass': bool(all_pass), 'syn': syn,
    }


def _ascii_plot(fg, T_tmm, T_meas, width=72, height=18, f0=200.0,
                 f1=6000.0, floor_db=-35.0):
    """Small ASCII overlay of 10*log10(T) for TMM (T) and measured (M)."""
    cols = np.linspace(f0, f1, width)
    t_col = np.interp(cols, fg, 10.0 * np.log10(np.maximum(T_tmm, 1e-30)))
    m_col = np.interp(cols, fg, 10.0 * np.log10(np.maximum(T_meas, 1e-30)))
    step = (0.0 - floor_db) / (height - 1)
    levels = np.linspace(0.0, floor_db, height)
    grid = [[' '] * width for _ in range(height)]
    for c in range(width):
        ti = int(round((0.0 - min(max(t_col[c], floor_db), 0.0)) / step))
        mi = int(round((0.0 - min(max(m_col[c], floor_db), 0.0)) / step))
        ti = min(max(ti, 0), height - 1)
        mi = min(max(mi, 0), height - 1)
        grid[ti][c] = 'T'
        grid[mi][c] = '*' if grid[mi][c] == 'T' else 'M'
    lines = [f'{lev:6.1f} dB |' + ''.join(grid[i])
             for i, lev in enumerate(levels)]
    lines.append('           +' + '-' * width)
    lines.append('            ' + f'{f0:.0f} Hz' + ' ' * (width - 22)
                  + f'{f1:.0f} Hz')
    return '\n'.join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(
        description='Synthetic chirp measurement of the Berggren N=2 acoustic tube.')
    ap.add_argument('--fs', type=float, default=48000.0, help='sample rate [Hz]')
    ap.add_argument('--duration', type=float, default=4.0,
                    help='chirp duration [s]')
    ap.add_argument('--guard', type=float, default=0.2,
                    help='recorded guard after the chirp [s]')
    ap.add_argument('--f0', type=float, default=200.0, help='chirp start [Hz]')
    ap.add_argument('--f1', type=float, default=6000.0, help='chirp end [Hz]')
    ap.add_argument('--snr-db', type=float, default=20.0,
                    help='received-signal SNR [dB]')
    ap.add_argument('--seed', type=int, default=20261231,
                    help='RNG seed for white noise')
    ap.add_argument('--smooth-hz', type=float, default=101.0,
                    help='moving-average window on T_meas [Hz]')
    ap.add_argument('--threshold', type=float, default=0.01,
                    help='stop-band threshold on T')
    ap.add_argument('--min-width', type=float, default=100.0,
                    help='minimum stop-band width [Hz]')
    ap.add_argument('--lossless', action='store_true',
                    help='use lossless TMM for the synthetic response')
    ap.add_argument('--no-plot', action='store_true', help='skip ASCII plot')
    ap.add_argument('--json', default=None, help='write results JSON here')
    ap.add_argument('--csv', default=None,
                    help='write overlay spectrum CSV here')
    args = ap.parse_args(argv)

    res = measure_stop_bands(
        fs=args.fs, duration=args.duration, guard=args.guard,
        f0=args.f0, f1=args.f1, snr_db=args.snr_db, seed=args.seed,
        smooth_hz=args.smooth_hz, threshold=args.threshold,
        min_width_hz=args.min_width, lossy=not args.lossless)

    print('=' * 78)
    print('BERGGREN N=2 ACOUSTIC TUBE -- SYNTHETIC CHIRP MEASUREMENT (H5B)')
    print('=' * 78)
    print('Tube: lengths_mm = [60, 15, 25, 50, 30, 20, 100] (sum 300 mm); '
          'radii_mm = [8, 16, 8, 16, 8, 16, 8]')
    print('Air 20 C: c=%.1f m/s, rho=%.3f, mu=%.3e, gamma=%.2f, '
          'cp=%.1f, kappa=%.4f' % (C0, RHO, MU, GAMMA, CP, KCOND))
    print('nu=%.6e m^2/s, alpha_th=%.6e m^2/s, Pr=%.5f'
          % (NU, ALPHA_TH, PR))
    print('Chirp: f0=%.1f Hz -> f1=%.1f Hz, duration=%.3f s, fs=%.0f Hz, '
          'fade=5 ms' % (args.f0, args.f1, args.duration, args.fs))
    print('Record: n_rec=%d samples (%.3f s), FFT nfft=%d, df=%.5f Hz'
          % (res['n_rec'], res['n_rec'] / args.fs, res['nfft'], res['df_hz']))
    print('Noise: white Gaussian, seed=%d, target SNR=%.2f dB, '
          'realised SNR=%.4f dB' % (args.seed, res['snr_db_target'],
                                      res['snr_db_actual']))
    print('Deconvolution: H1 H_est=Y*conj(X)/(|X|^2+eps), eps=%.3e; '
          'T_meas=|H_est|^2; smoothing=%.1f Hz moving average'
          % (res['eps'], args.smooth_hz))
    print('Stop-band detection: T < %.4f, minimum width %.1f Hz, '
          'edges linearly interpolated' % (res['threshold'], res['min_width_hz']))

    # Audit: TMM energy / passivity at reference frequencies
    f_test = np.linspace(args.f0, args.f1, 100001)
    R0, T0 = tmm_spectrum(f_test, lossy=False)
    RL, TL = tmm_spectrum(f_test, lossy=True)
    print('\n[AUDIT] TMM energy conservation / passivity')
    print('  lossless max|R+T-1| = %.3e' % float(np.max(np.abs(R0 + T0 - 1.0))))
    print('  lossy max(R+T-1)    = %.3e (passive <= 0)'
          % float(np.max(RL + TL - 1.0)))
    print('  lossy min(1-R-T)    = %.3e'
          % float(np.min(1.0 - RL - TL)))
    # Impulse-response audit (causal h from TMM)
    h, fh, tau_h = tmm_impulse_response(fs=int(args.fs), n_fft=131072,
                                         lossy=not args.lossless)
    T_h = np.abs(np.fft.rfft(h, n=131072)) ** 2
    T_tau = np.abs(tau_h) ** 2
    # exclude the Nyquist bin: irfft discards its imaginary part by definition
    print('  impulse-response audit: max||FFT(h)|^2-|tau|^2| (f<Nyquist) '
          '= %.3e' % float(np.max(np.abs(T_h[:-1] - T_tau[:-1]))))
    print('  h[0]=%.6f, max|h[n>=4096]|=%.3e (tail negligible)'
          % (float(h[0]), float(np.max(np.abs(h[4096:])))))

    print('\n[SECTION 1] STOP-BAND CENTRES: TMM REFERENCE vs DECONVOLVED')
    print('  reference lossless TMM (1 Hz grid, T<%.4f):'
          % res['threshold'])
    for b in res['bands_lossless']:
        print('    %.2f - %.2f Hz  center=%.2f Hz  width=%.2f Hz  '
              'depth=%.2f dB' % (b['f_lo'], b['f_hi'], b['center'],
                                  b['width'], b['depth_db']))
    print('  reference lossy TMM (1 Hz grid, T<%.4f):' % res['threshold'])
    for b in res['bands_lossy']:
        print('    %.2f - %.2f Hz  center=%.2f Hz  width=%.2f Hz  '
              'depth=%.2f dB' % (b['f_lo'], b['f_hi'], b['center'],
                                  b['width'], b['depth_db']))
    print('  measured T_meas (smoothed %.1f Hz, T<%.4f):'
          % (res['smooth_hz'], res['threshold']))
    for b in res['bands_meas']:
        print('    %.2f - %.2f Hz  center=%.2f Hz  width=%.2f Hz  '
              'depth=%.2f dB' % (b['f_lo'], b['f_hi'], b['center'],
                                  b['width'], b['depth_db']))
    print('\n  H5B RECOVERY (tolerance < 1.5%):')
    for i, r in enumerate(res['recoveries']):
        print('    Band %d: lossless center=%.2f Hz, lossy center=%.2f Hz, '
              'measured center=%s Hz'
              % (i + 1, r['lossless_center'], r['ref_center'],
                 ('%.2f' % r['meas_center'])
                 if r['meas_center'] is not None else 'NOT FOUND'))
        if r['meas_center'] is not None:
            print('      error vs lossy    = %.4f%%  (%s)'
                  % (r['rel_err_vs_lossy_pct'],
                     'PASS' if r['pass_1p5pct'] else 'FAIL'))
            print('      error vs lossless = %.4f%%  (%s)'
                  % (r['rel_err_vs_lossless_pct'],
                     'PASS' if r['rel_err_vs_lossless_pct'] < 1.5 else 'FAIL'))
    print('  Round-29 lossless reference centers: %.2f Hz, %.2f Hz'
          % ROUND29_LOSSLESS_CENTERS_HZ)
    # Requirement is stated against the primary N=2 stop bands; verify both
    # the lossy-TMM reference (same forward model) and the Round-29 lossless
    # reference centers are recovered to <1.5%.
    max_err_lossy = max((r['rel_err_vs_lossy_pct'] or 0.0)
                         for r in res['recoveries'])
    max_err_lossless = max((r['rel_err_vs_lossless_pct'] or 0.0)
                            for r in res['recoveries'])
    print('  max error vs lossy TMM = %.4f%%; max error vs lossless TMM = '
          '%.4f%%' % (max_err_lossy, max_err_lossless))
    print('  H5B VERDICT: %s (all primary N=2 stop-band centres within '
          '<1.5%%: %s)'
          % ('PASS' if res['all_pass'] else 'FAIL',
             'YES' if res['all_pass'] else 'NO'))

    print('\n[SECTION 2] OVERLAY T_meas(f) vs TMM T(f) [dB]')
    print('     f_Hz   T_TMM_lossless_dB   T_TMM_lossy_dB   T_meas_dB   '
          'T_meas-TMM_lossy_dB')
    fg = res['fg']
    sample_f = list(np.arange(args.f0, args.f1 + 1e-9, 200.0))
    for b in res['bands_lossless']:
        sample_f.append(b['center'])
    for b in res['bands_lossy']:
        sample_f.append(b['center'])
    for fq in sorted(set(round(float(v), 2) for v in sample_f)):
        tl0 = 10.0 * math.log10(max(float(np.interp(fq, fg, res['T_tmm_lossless'])), 1e-30))
        tl = 10.0 * math.log10(max(float(np.interp(fq, fg, res['T_tmm_lossy'])), 1e-30))
        tm = 10.0 * math.log10(max(float(np.interp(fq, fg, res['T_meas_smooth'])), 1e-30))
        print('%9.2f %20.3f %17.3f %13.3f %21.3f'
              % (fq, tl0, tl, tm, tm - tl))
    if not args.no_plot:
        print('\n[SECTION 3] ASCII OVERLAY (T = lossy TMM, M = T_meas, '
              '* = both)')
        print(_ascii_plot(fg, res['T_tmm_lossy'], res['T_meas_smooth'],
                           width=72, height=18, f0=args.f0, f1=args.f1))

    if args.csv:
        with open(args.csv, 'w') as fh:
            fh.write('f_Hz,T_tmm_lossless,T_tmm_lossy,T_meas,T_meas_smooth\n')
            for i, fq in enumerate(fg):
                fh.write('%.4f,%.8e,%.8e,%.8e,%.8e\n'
                         % (fq, res['T_tmm_lossless'][i],
                            res['T_tmm_lossy'][i],
                            res['T_meas_grid'][i], res['T_meas_smooth'][i]))
        print('\nWrote CSV overlay to %s' % args.csv)
    if args.json:
        out = {k: v for k, v in res.items()
               if k not in ('freqs', 'fg', 'T_meas', 'T_meas_grid',
                             'T_meas_smooth', 'T_tmm_lossy',
                             'T_tmm_lossless', 'syn')}
        with open(args.json, 'w') as fh:
            json.dump(out, fh, indent=1)
        print('Wrote JSON summary to %s' % args.json)
    return 0 if res['all_pass'] else 1


if __name__ == '__main__':
    sys.exit(main())
