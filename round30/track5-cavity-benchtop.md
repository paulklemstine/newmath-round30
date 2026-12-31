# Round 30 Track 5 — 2D cavity-to-Ruelle correlation, benchtop acoustic chirp kit, OpenSCAD refinement

**Date:** 2026-12-31.
**Scripts:** `experiments/round30_cavity_ruelle_benchtop.py` (exit 0, 714.2 s), `experiments/measure_acoustic_tube.py` (exit 0, 6 s).
**Outputs:** `experiments/output_round30_cavity_ruelle_benchtop.txt` (271 lines), `experiments/round30_cavity_ruelle_sweep.json`.
**OpenSCAD:** `experiments/berggren_n2_acoustic_tube.scad` (refined; `openscad` binary unavailable, static/manifold validation only).
**Files read first:** `round30/directive.md` (Track 5), `round29/track5-acoustic-2d.md`, `experiments/round29_acoustic_lossy_2d.py`, `experiments/output_round29_acoustic_lossy_2d.txt`, `experiments/berggren_n2_acoustic_tube.scad`, `round28/track5-fractal-filter.md`, `experiments/round28_photonic_tmm.py`, `round29/track2-complex-ruelle.md`, `experiments/round29_resonance_table.json`, `round26/frontier3-ruelle.md`.
`/home/raver1975/lean` was never modified (`git -C /home/raver1975/lean status --short` is empty).

## 0. Verdict box

1. **H5A — FALSIFIED.** At the Berggren branch-B width `w_B = 1/6 = 8/48`, the converged 2D open-cavity leading/max decay-rate gaps are `G_max = 0.06847` and `G_lead = 1.845e-05`. The nearest Pollicott–Ruelle gap is `Delta_5 = 0.202107` (66.12% away); `Delta_AB = 0.280934` is 75.63% away and `Delta_ess = 0.355511` is 80.74% away. No PR gap is within 5%.
2. **No PR-gap tracking.** The physical max gap grows monotonically-ish with aperture width (`G_max`: 0.02548 → 0.11561; Pearson `r = +0.959671`, Spearman `rho = +0.964286` over 7 widths), but it stays ≤ 0.116, far below the PR range 0.202–0.457. The growth is not evidence for PR tracking: `G_max` changes by a factor 9.73 (0.06847 → 0.66598) when the spectral window is enlarged from `k_max=14` to `18`, proving that the high-decay tail is a finite-window/PML-truncation artifact.
3. **Round-29 reproduction exact.** At `w_B = 1/6`, the N=48 solver reproduces all 19 Round-29 resonances with max relative `|Δk|/|k| = 8.20e-7` (printed-table resolution) and the same `G_max = 0.06847`.
4. **H5B — PASS.** On a synthetic 200–6000 Hz logarithmic chirp, 4 s, 48 kHz, passed through the Round-29 lossy thermoviscous TMM and corrupted by white noise at exactly +20.0000 dB SNR (seed 20261231), H1 deconvolution recovers both primary N=2 stop-band centres within 0.21% of lossy TMM and within 0.13% of the Round-29 lossless centres, both well under the 1.5% limit.
5. **OpenSCAD refined and validated statically.** Minimum wall is now 2.4 mm (was 2.0), outer radius is constant 18.4 mm, and both ends have 6-bolt flange couplers (6 mm thick, 26 mm outer radius, bolt circle 21 mm, 3.4 mm through-holes). The revolved cross-section is a simple 20-vertex polygon with **0 self-intersections**; the Round-29 stepped-outer profile had **12 self-intersections** (non-manifold in the r–z section).
6. **`openscad` binary is not installed**, so no STL/CSG render was executed; the script performs a parameter, delimiter, profile-simplicity, wall and bolt-clearance audit instead.

## 1. Exact definitions, formulas and units

### 1.1 H5A: 2D open Helmholtz cavity and decay-rate gaps

Domain: unit square cavity `[0,1]^2` with rigid (Neumann) walls; escape aperture of width `w_B` centred at `x = 5/12` on `y = 1`, opening into a PML chimney `[x_lo,x_hi] × [1,1+d]`. At `w_B = 1/6` the aperture is exactly the deleted Berggren B interval `[1/3,1/2]`.

- Sweep: `w_B = m/48`, `m ∈ {2,4,6,8,10,12,14}` → `{0.041667, 0.083333, 0.125, 0.166667, 0.208333, 0.25, 0.291667}`.
- Discretisation: cell-centred finite volumes, `h = 1/N`, 5-point positive stiffness `K` for `−Δ`, mass `M = diag(s_y)`, complex PML stretching `s_y(y) = 1 + iσ((y−1)/d)^2` in the chimney (`σ=8, d=24/N` at N=48; `σ=6, d=18/N` at N=36), Dirichlet at the far chimney end. Top-row aperture flux is weighted by the exact open fraction of each top cell face, so `w_B` is exact even when non-integer in cells.
- Generalised eigenproblem: `K u = k^2 M u`. Retained resonances: `Re k > 0`, `Im k < 0`, `2.5 < Re k < k_max = 14.0`, `−3.0 < Im k < 0.05`. Decay rate `γ = −Im k > 0`; `Q = Re k / (2γ)`.
- Convergence protocol: production `N=48` (`unknowns = 2352–2640`), check `N=36` (`unknowns = 1332–1512`); a N=48 resonance is accepted only if the nearest N=36 resonance has `|k_48 − k_36|/|k_48| < 0.02`.
- Gap observables (on accepted N=48 resonances, sorted `γ_(1) ≤ … ≤ γ_(n)`):
  - `G_lead(w_B) = γ_(2) − γ_(1)` (gap after the leading mode),
  - `G_max(w_B) = max_j (γ_(j+1) − γ_(j))` (Round-29 max-consecutive-gap metric),
  - `G_max04(w_B) = max` consecutive gap restricted to `γ ≤ 0.4`.

### 1.2 Pollicott–Ruelle reference values (from `round29_resonance_table.json`)

| quantity | value | source |
|---|---:|---|
| `δ_AC` | 0.828950928654 | JSON `delta_AC_fixed` |
| rightmost nonleading `Re s` (p=1) | 0.473439861640 | JSON `H2A_p1_roots` N=40 |
| `Δ_ess = δ_AC − 0.473439862` | 0.355511067013 | JSON `H2A_essential_gap` (recomputed identical) |
| `Δ_5` (principal) | 0.202106887404 | JSON `H2B_family_roots`, p=5 |
| `Δ_7` (principal) | 0.234314870454 | JSON, p=7 |
| `Δ_11` (principal) | 0.235746694044 | JSON, p=11 |
| `Δ_13` (principal) | 0.223647665128 | JSON, p=13 |
| `δ_AC − 1/2` | 0.328950928654 | derived |
| Round-26 finite-window `Δ_AB` | 0.28093411 | `round26/frontier3-ruelle.md` |
| Round-26 finite-window `Δ_AC` | 0.45666 | `round26/frontier3-ruelle.md` |

Each PR gap is a constant independent of `w_B`, so a Pearson/Spearman correlation between `G_phys(w_B)` and a constant PR gap is mathematically undefined (zero variance in the reference). We therefore report (i) Pearson/Spearman `r` of `G_phys(w_B)` against `w_B` (monotonic-tracking test) and (ii) exact relative deviations from every PR gap at `w_B = 1/6`.

### 1.3 H5B: chirp, lossy TMM and deconvolution

Lossy 2×2 TMM (Round-29 constants: `c=343 m/s`, `ρ=1.204`, `μ=1.81e-5`, `γ=1.4`, `c_p=1005`, `κ=0.0257`):

```
α_tv(ω,r) = (1/(r c)) sqrt(ω ν/2) [1 + (γ−1)/sqrt(Pr)]     [Np/m]
k_j = ω/c + i α_tv(ω,r_j),   δ_j = k_j d_j,   Z_j = (r_H/r_j)^2
M_j = [[cos δ_j, i Z_j sin δ_j], [i sin δ_j / Z_j, cos δ_j]]
r = (Z0 C + D − A − B/Z0) / ((A − B/Z0) − (Z0 C − D)),   τ = A + B/Z0 + r(A − B/Z0)
```

- Chirp: `x(t) = sin(2π f0 T / ln(f1/f0) · (exp(t/T · ln(f1/f0)) − 1))`, `f0=200 Hz`, `f1=6000 Hz`, `T=4 s`, `fs=48 kHz`, 5 ms half-cosine fade; record length 4.2 s (`n_rec=201600`, FFT `nfft=262144`, `Δf=0.18311 Hz`).
- Received signal: FFT-based convolution `Y_sig(f)=τ(f)X(f)` with the exact TMM `τ(f)`, plus white Gaussian noise scaled so `10 log10(mean(y_clean²)/mean(noise²)) = 20.0000 dB` (seed 20261231). `tmm_impulse_response()` independently builds `h = irfft(conj(τ e^{−iωL/c}))`; `max||FFT(h)|² − |τ|²| = 1.332e-15` for `f < Nyquist`, `h[0]=0.240723`, `max|h[n≥4096]|=4.244e-3`.
- Deconvolution (H1): `H_est(f) = Y(f) conj(X(f)) / (|X(f)|² + ε)`, `ε = 1e-12 max|X|² = 4.409e-06`, `T_meas(f) = |H_est(f)|²`, followed by a 101 Hz edge-padded moving average. Stop bands: contiguous `T < 0.01` intervals wider than 100 Hz; edges linearly interpolated to the threshold. Reference TMM stop bands use the same 1 Hz grid and criterion.

### 1.4 OpenSCAD geometry

Layer lengths `[60,15,25,50,30,20,100]` mm (sum 300), bore radii `[8,16,8,16,8,16,8]` mm (area ratio 4), `wall_thickness = min_wall_thickness = 2.4` mm, constant body `outer_radius = 16 + 2.4 = 18.4` mm, flanges `6` mm thick, `26` mm outer radius, bolt circle `21` mm, `6` holes of diameter `3.4` mm.

## 2. H5A results

**Solver validation.** Closed Neumann square N=36: first 6 FD `k²` = `[9.8633, 9.8633, 19.7267, 39.3783, 39.3783, 49.2416]` vs exact `π²(m²+n²)` = `[9.8696, 9.8696, 19.7392, 39.4784, 39.4784, 49.3480]`, max relative error 0.00254. Round-29 N=48 table reproduced at `w_B=1/6`: all 19 resonances, max relative `|Δk|/|k| = 8.200e-7`, `G_max = 0.06847` vs Round-29 `0.06847` (0.004% difference).

**Aperture-width sweep (production N=48, convergence check N=36):**

| `w_B` | cells N48 | N48 raw | matched N48/N36 | max `|Δk|/|k|` | `G_lead` | `G_max` | `G_max04` | N36 `G_max` | N36/N48 diff |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.041667 | 2 | 19 | 19/19 | 2.241e-3 | 4.883e-09 | 0.02548 | 0.02548 | 0.02528 | 0.782% |
| 0.083333 | 4 | 19 | 19/19 | 2.623e-3 | 9.300e-07 | 0.03675 | 0.03675 | 0.03795 | 3.258% |
| 0.125000 | 6 | 19 | 19/19 | 4.066e-3 | 1.433e-06 | 0.04227 | 0.04227 | 0.04393 | 3.927% |
| 0.166667 | 8 | 19 | 19/19 | 2.275e-3 | 1.845e-05 | 0.06847 | 0.06847 | 0.06727 | 1.748% |
| 0.208333 | 10 | 21 | 19/21 | 3.241e-3 | 6.147e-05 | 0.08008 | 0.08008 | 0.08348 | 4.238% |
| 0.250000 | 12 | 23 | 20/23 | 1.174e-02 | 1.111e-04 | 0.07555 | 0.07555 | 0.08302 | 9.885% |
| 0.291667 | 14 | 23 | 19/23 | 1.094e-02 | 2.224e-05 | 0.11561 | 0.08343 | 0.11724 | 1.406% |

At N=48 all resonances are matched within 2% except 2, 3 and 4 rejected high-decay states at `m=10, 12, 14` respectively; the `G_max` values quoted are on the matched sets. Raw (unmatched) N=48 gammas extend to 2.54 at `w_B=0.2917` and produce raw max gaps of 0.94–1.28, which is why the convergence filter matters.

**Monotonic-tracking correlation across the 7 widths:**

| observable | Pearson `r` | `p` | Spearman `ρ` | `p` |
|---|---:|---:|---:|---:|
| `G_max` (accepted) | +0.959671 | 0.000614 | +0.964286 | 0.000454 |
| `G_max04` (`γ≤0.4`) | +0.951128 | 0.000988 | +0.964286 | 0.000454 |
| `G_lead = γ₂−γ₁` | +0.645664 | 0.1173 | +0.892857 | 0.006807 |

**Point test at the Berggren width `w_B = 1/6`:** measured `G_max = G_max04 = 0.068467`, `G_lead = 1.845e-05`.

| PR gap | value | `G_max(1/6)/PR` | relative deviation |
|---|---:|---:|---:|
| `Δ_5` | 0.202107 | 0.3388 | 66.12% |
| `Δ_13` | 0.223648 | 0.3061 | 69.39% |
| `Δ_7` | 0.234315 | 0.2922 | 70.78% |
| `Δ_11` | 0.235747 | 0.2904 | 70.96% |
| `Δ_AB` (R26) | 0.280934 | 0.2437 | 75.63% |
| `Δ_ess` (R29) | 0.355511 | 0.1926 | 80.74% |
| `Δ_AC` (R26) | 0.456660 | 0.1499 | 85.01% |

**Falsification verdict:** H5A predicts the physical cavity gap at `w_B=1/6` matches a PR gap (we require within 5%). All seven candidate PR gaps are 66–85% away, so **H5A is falsified**. The positive correlation with `w_B` only reflects aperture-induced damping of the low-γ modes; it saturates near `G_max04 ≈ 0.08–0.12`, never reaching the PR scale 0.20–0.46.

**Controls:**

| control | result |
|---|---|
| A: `w_B=1/6`, N=48, `k_max 14 → 18` | raw resonances 19 → 34; `G_max 0.06847 → 0.66598` (×9.73); `G_max04 0.06847 → 0.06158` (−10.1%) |
| B: N=36, `w_B=1/6`, aperture centre `5/12` | 19 raw, `G_max=0.06727`, `G_max04=0.06727`, `G_lead=1.516e-05` |
| B: N=36, centre `0.25` | 19 raw, `G_max=0.06904`, `G_max04=0.06904`, `G_lead=1.604e-05` |
| B: N=36, centre `0.55` | 20 raw, `G_max=0.06707`, `G_max04=0.06707`, `G_lead=1.445e-04` |
| C: N=36 PML `(18,6) → (24,8)` | 19/19 matched, max `|Δk|/|k|=1.339e-04`, `G_max` unchanged 0.06727 |

Control A shows the decisive finite-size/window issue: at the Berggren width, enlarging the spectral window adds 15 resonances with `0.4 < γ < 3` and increases `G_max` almost 10-fold, while the low-decay measure `G_max04` changes by only 10%. The physical decay-rate distribution is a dense, aperture-limited sequence, not a PR gap of ~0.2–0.36.

## 3. H5B results

**Configuration and audits.** Chirp 200–6000 Hz, 4 s, 48 kHz, 5 ms fade; record 4.2 s, `nfft=262144`, `Δf=0.18311 Hz`; noise seed 20261231, target SNR 20.00 dB, realised SNR 20.0000 dB; smoothing 101 Hz; threshold `T<0.01`, minimum width 100 Hz. TMM audits: lossless `max|R+T−1| = 1.776e-15`; lossy `max(R+T−1) = −2.944e-02` (passive); impulse-response check `1.332e-15` (f<Nyquist).

| band | reference | f_lo–f_hi (Hz) | centre (Hz) | width (Hz) | depth (dB) |
|---:|---|---:|---:|---:|---:|
| 1 | lossless TMM | 2276.75–3004.77 | 2640.76 | 728.02 | 22.12 |
| 2 | lossless TMM | 3746.39–4906.95 | 4326.67 | 1160.56 | 25.44 |
| 1 | lossy TMM | 2251.25–3026.11 | 2638.68 | 774.86 | 22.41 |
| 2 | lossy TMM | 3732.00–4926.95 | 4329.47 | 1194.94 | 25.80 |
| 1 | measured `T_meas` | 2365.26–2923.12 | 2644.19 | 557.86 | 21.81 |
| 2 | measured `T_meas` | 3801.40–4849.11 | 4325.26 | 1047.71 | 22.98 |

**Recovery against `<1.5%`:**

| band | measured centre (Hz) | lossy TMM centre (Hz) | error vs lossy | lossless TMM centre (Hz) | error vs lossless | verdict |
|---:|---:|---:|---:|---:|---:|---|
| 1 | 2644.19 | 2638.68 | 0.2088% | 2640.76 | 0.1300% | **PASS** |
| 2 | 4325.26 | 4329.47 | 0.0974% | 4326.67 | 0.0326% | **PASS** |

Maximum error vs lossy TMM = **0.2088%**; maximum error vs lossless TMM = **0.1300%**; both `< 1.5%`. H5B **PASS**.

**Caveat (honest):** the H1 estimator has a positive noise floor in deep stop bands, so `T_meas` narrows the bands and slightly reduces measured depth (e.g. band 2 depth 22.98 dB vs 25.80 dB TMM at 20 dB SNR). The band centres remain accurate because the bias is largely symmetric; the overlay table and ASCII plot are in the output file. Increasing chirp duration or averaging would lower the depth bias further.

## 4. OpenSCAD validation (`berggren_n2_acoustic_tube.scad`)

| check | result |
|---|---|
| delimiters balanced | PASS `{}` 4/4, `()` 63/63, `[]` 30/30 |
| layers / lengths / sum | 7 / `[60,15,25,50,30,20,100]` mm / 300.000 mm |
| inner radii | `[8,16,8,16,8,16,8]` mm, area ratio `A_L/A_H = 4.000` |
| wall thickness | `min_wall_thickness = wall_thickness = 2.4` mm (`≥2.4` PASS); min over all layers 2.4 mm at wide sections |
| body outer radius | 18.4 mm constant (narrow walls 10.4 mm, wide walls 2.4 mm) |
| flanges | 2 × (6 mm thick, 26 mm radius), 6 × dia 3.4 mm on bolt circle 21 mm |
| bolt-hole radial span | [19.300, 22.700] mm → clears 16 mm widest bore (PASS), inside 26 mm flange (PASS) |
| profile | 20 vertices, **0 self-intersections** → simple closed polygon; `rotate_extrude` gives a connected manifold solid |
| legacy Round-29 profile | **12 self-intersections** (stepped outer radius coincided with bore steps; fixed by constant outer radius) |
| `openscad` binary | NOT AVAILABLE — STL render not executed in this container |

The model is constructed as one `rotate_extrude` of a simple cross-section, followed by subtracting through-cylinders that overrun the flange faces by 1 mm and are radially clear of both the bore and the flange rim; there are no coplanar/tangent boolean faces. With `openscad` installed, export with:
`openscad -o berggren_n2_acoustic_tube.stl experiments/berggren_n2_acoustic_tube.scad`.

## 5. Proved / numerical / failed ledger

**Exact/numerical facts established.**
- The N=2 TMM lossless identity `|R+T−1| ≤ 1.78e-15` and lossy passivity `R+T ≤ 1`; impulse response and frequency response agree to `1.33e-15` below Nyquist.
- The 2D FV solver reproduces the closed Neumann square eigenvalues (max relative 0.00254 at N=36) and the complete Round-29 N=48 resonance table at `w_B=1/6` (max relative 8.20e-7).
- The refined OpenSCAD profile is a simple 20-vertex polygon with zero self-intersections; all geometric constraints (wall ≥2.4, bolt clearance, total length, layer radii) pass.

**Numerical evidence.**
- H5A sweep at N=48 with N=36 convergence: `G_max = 0.02548 … 0.11561`; at `w_B=1/6`, `G_max=0.06847`, `G_lead=1.845e-05`; PR nearest deviation 66.12%; `G_max` vs `w_B` Pearson 0.9597 / Spearman 0.9643; spectral-window control changes `G_max` by ×9.73.
- H5B: measured centers 2644.19 and 4325.26 Hz; errors 0.2088% and 0.0974% vs lossy TMM, 0.1300% and 0.0326% vs lossless TMM.

**Failed / falsified / caveats.**
- **H5A falsified:** no physical decay-rate gap matches any PR gap at `w_B=1/6`; the 2D finite-size/finite-window spectrum does not reproduce a Pollicott–Ruelle gap.
- `G_max` is not converged with respect to spectral window (`k_max=14→18` changes it by ×9.73 at `w_B=1/6`); high-decay resonances near the PML continuum are truncation-dependent. Only the low-decay region (`γ≤0.4`) is reasonably stable, and it remains ≤ 0.083 even at `w_B=0.29`.
- H5B depth estimates are biased upward by the H1 noise floor in deep stop bands (20 dB SNR); centre estimates pass but depth should be interpreted with that bias.
- OpenSCAD cannot be rendered here; STL/CSG manifoldness is established by construction and static profile validation, not by running CGAL.

## 6. Reproduction and artifacts

```bash
cd ~/newmath
python3 experiments/round30_cavity_ruelle_benchtop.py > experiments/output_round30_cavity_ruelle_benchtop.txt
python3 experiments/measure_acoustic_tube.py              # standalone H5B, exit 0 on PASS
python3 experiments/measure_acoustic_tube.py --json /tmp/h5b.json --csv /tmp/h5b.csv
```
The benchtop run is deterministic apart from wall-clock timings; it uses fixed seeds, `N=48` production / `N=36` convergence grids, and writes `experiments/round30_cavity_ruelle_sweep.json`.

Artifacts:
- `experiments/round30_cavity_ruelle_benchtop.py` — H5A sweep, controls, H5B driver, OpenSCAD validation.
- `experiments/output_round30_cavity_ruelle_benchtop.txt` — full numerical output (271 lines).
- `experiments/round30_cavity_ruelle_sweep.json` — machine-readable sweep, PR reference, controls/validation.
- `experiments/measure_acoustic_tube.py` — standalone chirp synthesis, TMM, H1 deconvolution, CLI.
- `experiments/berggren_n2_acoustic_tube.scad` — refined manifold N=2 tube with flange couplers.
- `round30/track5-cavity-benchtop.md` — this report.

## 7. Directive checklist

- [x] `experiments/round30_cavity_ruelle_benchtop.py` and `output_round30_cavity_ruelle_benchtop.txt` delivered.
- [x] 2D open-cavity aperture sweep around `w_B=1/6`, exact definitions/units, N=36/N=48 convergence, Pearson/Spearman `r` reported, honest falsification of H5A.
- [x] `experiments/measure_acoustic_tube.py` standalone with CLI, importable functions, 200–6000 Hz logarithmic chirp, Round-29 lossy TMM, +20 dB white noise, H1 deconvolution, TMM overlay print/plot, <1.5% centre recovery with exact estimates.
- [x] OpenSCAD refined: wall ≥2.4 mm, flange couplers, static/manifold validation; binary availability reported.
- [x] `~/lean` untouched.
