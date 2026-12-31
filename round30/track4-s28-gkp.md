# Round 30 Track 4 — S28 splitting (H4A), weight-2 X0(11) form (H4B), E8/Λ24 GKP Monte Carlo (H4C)

**Date:** 2026-12-31 (Round 30). **Script:** `../experiments/pythagorean_zeta_round30_s28_gkp.py`.
**Output:** `../experiments/output_round30_s28_gkp.txt` (exit 0, 315 lines, 279.06 s wall clock).
**Environment:** Python 3.12.3, numpy 2.5.2, numba 0.68.0, fpylll, cypari2 (PARI/GP); seed base `20261231`.
**Scope:** H4A/H4B exact int/Fraction arithmetic; H4C exact decoders + float64 Monte Carlo. `/home/raver1975/lean` was read-only and never modified.

## 0. Verdict in one box

1. **H4A CONFIRMED.** The shell-1 and shell-2 degree-24 zonal harmonics \(P_{24}^{(1)},P_{24}^{(2)}\) on \(E_8\) have theta series in \(S_{28}(\mathrm{SL}_2(\mathbb Z))\) (\(\dim S_{28}=2\)). Their \(2\times2\) coefficient matrix at \((q^1,q^2)\) has \(\det M=3{,}032{,}440{,}064{,}803{,}570{,}723{,}061{,}760{,}000\ne0\), so they span \(S_{28}\). Both Hecke eigenforms \(f_{28}^{\pm}\) over \(\mathbb Q(\sqrt{18209})\) are isolated, with \(a_2=-4140\pm108\sqrt{18209}\), \(a_3=-643140\pm20736\sqrt{18209}\). Exact Hecke multiplicativity had 0 violations for all coprime \(m,n\le6\) (23 pairs) and \(a(p^2)=a(p)^2-p^{27}\) had 0 violations for \(p=2,3,5\). PARI gives `mffields=[y^2-y-4552]` and 0 mismatches through \(n=60\). No collinearity occurred; the non-zonal fallback was not needed.
2. **H4B CONFIRMED.** For \(B=(-1,-11)\), ramified exactly at \(\{11,\infty\}\) (Hilbert symbols \(-1,+1,-1\) at \(11,2,\infty\)), a maximal order \(\mathcal O\) has class number 2. Among the 35 two-dimensional \(\mathbb F_2\)-subspaces of \(\mathcal O/2\mathcal O\) exactly 3 are integral right ideals of reduced norm 2: 1 principal, 2 non-principal with equal theta series. For explicit integer quaternary forms
   \(Q_0=x_1^2+x_2^2+3x_3^2+3x_4^2+x_1x_3+x_2x_4\) and
   \(Q_1=2x_1^2+4x_2^2+3x_3^2+2x_4^2+4x_1x_2+2x_1x_3+x_1x_4+5x_2x_3+3x_2x_4+2x_3x_4\),
   one has \(\Theta_{Q_0}-\Theta_{Q_1}=4\,\eta(\tau)^2\eta(11\tau)^2=4f_{11}\) exactly for every \(1\le n\le200\) (0 mismatches; ratio set \(\{4\}\)). PARI confirms \(\dim S_2(\Gamma_0(11))=1\) and 0 mismatches through \(n=200\); Hecke multiplicativity (601 coprime pairs, \(mn\le200\)) and the prime-square relation have 0 violations. Every lattice theta series has even coefficients for \(n\ge1\) (pairing \(x\leftrightarrow-x\)), so no difference of two can equal \(f_{11}\) itself (odd coefficients).
3. **H4C exact decoders validated; uniform suppression FALSIFIED, but standard GKP normalization shows strong suppression at \(\sigma=0.25\).** Decoders were checked against independent facet descriptions on 200,000 samples per \(\sigma\) (0 mismatches for \(\mathbb Z^2,A_2,D_4,E_8\)); the Leech basis has determinant \(2^{36}\), shell counts 196,560 and 16,773,120, shell-2 facet scan 0/300 mismatches, midpoint tests 50/50. Under **equal unit covolume (U)**, only \(A_2\) suppresses errors at \(\sigma=0.25\) (+0.49 dB); \(D_4,E_8,\Lambda_{24}\) are worse. Under the **standard square GKP logical lattice \(\sqrt\pi\,\mathbb Z^2\) (G)**, all four higher-dimensional shapes suppress at \(\sigma=0.25\): \(A_2\) +3.04 dB, \(D_4\) +4.37 dB, \(E_8\) +12.89 dB, Leech \(>+16.59\) dB direct / **+38.51 dB (3.85 orders)** by importance sampling (\(P_L(\Lambda_{24})\approx1.11\times10^{-7}\) vs \(7.85\times10^{-4}\) for \(\mathbb Z^2\)). At \(\sigma=0.35\) the ordering crosses: \(D_4,E_8\) become slightly worse than \(\mathbb Z^2\) under G (\(-0.38,-0.56\) dB), while \(A_2\) (+1.16 dB) and Leech (+2.31 dB) remain better.

## 1. H4A — exact degree-24 E8 zonal harmonics and S28 splitting

### 1.1 Gegenbauer kernel and exact certificates
Standard E8 roots \(R=\{\pm e_i\pm e_j\}\cup\{\tfrac12(\pm1,\dots,\pm1):\#(-)\text{ even}\}\), \(|R|=240\), \(\|r\|^2=2\). The degree-\(k\) zonal kernel \(C_k^{(3)}(t)\) comes from \((1-2tz+z^2)^{-3}=\sum_{k\ge0}C_k^{(3)}(t)z^k\). For \(k=24\):
- `gamma_m` (descending \(m\)): `t^24:5452595200, t^22:-28940697600, t^20:66853011456, t^18:-88208834560, t^16:73347563520, t^14:-40007761920, t^12:14447247360, t^10:-3405422592, t^8:504092160, t^6:-43563520, t^4:1921920, t^2:-32760, t^0:91`; \(C_{24}^{(3)}(1)=\binom{29}{5}=118755\).
- Exact symbolic Laplacian in \((s=u\cdot v,\rho=v\cdot v)\): \(\Delta f=f_{ss}+4s f_{s\rho}+4\rho f_{\rho\rho}+16 f_\rho\equiv0\) for \(f=\rho^{12}C_{24}^{(3)}(s/\sqrt\rho)\) (verified coefficientwise).
- Two shell sums (Rounds 28/29 normalization): \(P_{24}^{(n)}(v)=\sum_{r\in\text{shell }n}\|v\|^{24}C_{24}^{(3)}(r\cdot v/(\sqrt{2n}\|v\|))\), \(n=1,2\). Both shells are \(W(E_8)\)-stable; orbit sizes under the eight simple reflections are 240 (root) and 2160 (\(2e_1\)), so \(W(E_8)\) is transitive on shells 1 and 2. Exact \(W\)-invariance at \(v=(1/3,\dots,8/3)\) under all 8 simple reflections: `P_24^(1)=True, P_24^(2)=True`.
- Expanded coefficients \(c_{k,j}^{(n)}=\gamma_{k,j}/(2n)^{k/2-j}\) are all integers:
  - shell 1: `1331200, -14131200, 65286144, -172282880, 286513920, -312560640, 225738240, -106419456, 31505760, -5445440, 480480, -16380, 91`
  - shell 2: `325, -6900, 63756, -336490, 1119195, -2441880, 3527160, -3325608, 1969110, -680680, 120120, -8190, 91`

### 1.2 Exact shell sums (all \(c_i(n)\) are integers)
Enumerating all E8 vectors with \(1\le n\le10\) gives counts matching \(240\sigma_3(n)\): `240, 2160, 6720, 17520, 30240, 60480, 82560, 140400, 181680, 272160`.

| n | \(c_1(n)=\sum_{\text{shell }n}P_{24}^{(1)}\) | \(c_2(n)=\sum_{\text{shell }n}P_{24}^{(2)}\) |
|---:|---:|---:|
| 1 | 245744271360 | -92937922560 |
| 2 | -380673730805760 | 12483786798120960 |
| 3 | -35800120578539520 | 2382784664869969920 |
| 4 | 18150352954148782080 | -109037983614312775680 |
| 5 | 762588622781153280000 | 1528018427822584320000 |
| 6 | 9759885987307396792320 | -21435995072921462046720 |
| 7 | -16780918533285646172160 | 98789586796434483855360 |
| 8 | -395526417626192412672000 | 92489103241161080832000 |
| 9 | -5481098366346256711680 | -3045440120420098908702720 |
| 10 | 6258763480361305374720000 | 23699463182672406958080000 |

Direct exact zonal-sum cross-checks all `True` for \(v_1=e_1+e_2\), \(v_2=2e_1\): \(P_{24}^{(1)}(v_1)=c_1(1)/240\), \(P_{24}^{(2)}(v_1)=c_2(1)/240\), \(P_{24}^{(1)}(v_2)=c_1(2)/2160\), \(P_{24}^{(2)}(v_2)=c_2(2)/2160\).

### 1.3 Matrix, eigenforms, Hecke checks
\[
M=\begin{pmatrix}245744271360 & -380673730805760\\ -92937922560 & 12483786798120960\end{pmatrix},\qquad \det M=3032440064803570723061760000.
\]
Literal mean normalization (divide by 240 and 2160): \(\det M/518400=5849614322537752166400\).
Dimension formula: \(\dim M_{28}=\lfloor28/12\rfloor+1=3\), \(\dim S_{28}=2\). Basis \(B_1=E_4^4\Delta\), \(B_2=E_4E_6^2\Delta\):
\(B_1=(1,936,331452,53282368,3468981150,36142047072,\dots)\), \(B_2=(1,-792,-324,67590208,3214619550,38626945632,\dots)\).
\(T_2\) in basis \((B_1,B_2)\) is \(\begin{pmatrix}108936&116424\\-108000&-117216\end{pmatrix}\) (verified \(n\le30\)); trace \(-8280\), det \(-195250176\), discriminant \(849559104=216^2\cdot18209\). Here \(18209=131\cdot139\) (squarefree, \(18209\equiv1\pmod4\)). Eigenvalues \(\lambda_\pm=-4140\pm108\sqrt{18209}\).
Unnormalised eigenforms \(f_{28}^{\pm}=B_1+\frac{-1047\pm\sqrt{18209}}{1078}B_2\) (q\(^1\) coefficient \((31\pm\sqrt{18209})/1078\)); normalised to q\(^1=1\): \(g_{28}^{\pm}=\frac{1078B_1+(-1047\pm\sqrt{18209})B_2}{31\pm\sqrt{18209}}\), with \(a_1=1\), \(a_2=-4140\pm108\sqrt{18209}\), \(a_3=-643140\pm20736\sqrt{18209}\), \(a_4=95311648\mp894240\sqrt{18209}\).
Exact checks: \(T_2g^{\pm}=\lambda_\pm g^{\pm}\) for \(n\le30\), \(T_3g^{\pm}=a_3g^{\pm}\) for \(n\le20\); coprime multiplicativity \(1\le m,n\le6\): 23 pairs, 0 violations for both signs; \(a(p^2)=a(p)^2-p^{27}\) for \(p=2,3,5\): 0 violations.
Exact theta decomposition \(\theta_i=\alpha_i g_{28}^++\beta_i g_{28}^-\) with \(\theta_i(n)=2(\alpha_i\Re g^++\beta_i\sqrt{18209}\,\Im g^+)\):
- \(P_{24}^{(1)}\): \(\alpha_1=122872135680\), \(\beta_1=2947720151040/18209\) (exact \(n\le10\));
- \(P_{24}^{(2)}\): \(\alpha_2=-46468961280\), \(\beta_2=56013999068160/18209\) (exact \(n\le10\));
- change-of-basis factor \(\beta_1\alpha_2-\alpha_1\beta_2=-7019537187045302599680000/18209\ne0\), so both eigenforms are isolated.

### 1.4 PARI cross-check and honest novelty
PARI: `mfinit([1,28],1)` has dimension 2, `mffields=[y^2-y-4552]` (discriminant \(1+4\cdot4552=18209\), so \(\mathbb Q(\sqrt{18209})\)), `mfparams=[1, 28, 1, y^2-y-4552, t-1]`. Our normalized \(g_{28}^+\) matches PARI's eigenbasis through \(n=60\): **0 mismatches** (the conjugate differs from \(g_{28}^+\) at 59 of 60 terms, as expected).
Classical ingredients: zonal Gegenbauer harmonics, harmonic-theta modularity of even unimodular E8, level-one cusp dimensions, Hecke eigenforms of \(S_{28}\). New here: the explicit shell-1/shell-2 packaging, exact shell sums, and exact certificate.

## 2. H4B — quaternion order of discriminant 11 and \(f_{11}=\eta^2\eta(11)^2\)

### 2.1 Algebra and maximal order
\(B=(-1,-11)\): \(i^2=-1\), \(j^2=-11\), \(k=ij\), \(ji=-ij\), \(k^2=-11\). PARI `hilbert`: `(11)=-1`, `(2)=+1`, `(0)=-1` (product 1); direct Legendre check \((-1/11)=-1\). Hence \(B\) is definite and ramified exactly at \(\{11,\infty\}\), discriminant 11.
Maximal order \(\mathcal O=\langle 1, i, (1+j)/2, (i+k)/2\rangle_{\mathbb Z}\). Trace form \(\mathrm{Tr}(e_ie_j)=\begin{pmatrix}2&0&1&0\\0&-2&0&-1\\1&0&-5&0\\0&-1&0&-6\end{pmatrix}\), \(\det=-121\), reduced discriminant \(\sqrt{|\det|}=11=\operatorname{disc}(B)\); index 4 over the Lipschitz order. Norm-form Gram matrix \(G_{\mathcal O}=\begin{pmatrix}1&0&1/2&0\\0&1&0&1/2\\1/2&0&3&0\\0&1/2&0&3\end{pmatrix}\), \(\det G_{\mathcal O}=121/16\), i.e. \(Q_0(x)=x_1^2+x_2^2+3x_3^2+3x_4^2+x_1x_3+x_2x_4\).
\(\Theta_{Q_0}(q)=1+4q+4q^2+8q^3+20q^4+16q^5+32q^6+\dots\) (n=0..15: `[1,4,4,8,20,16,32,16,36,28,40,4,64,40,64,56]`).

### 2.2 Right ideals of norm 2 and exact theta difference
In \(\mathcal O/2\mathcal O\cong M_2(\mathbb F_2)\), the 35 two-dimensional subspaces were tested for right-ideal closure and parity of \(Q_{\mathcal O}\). Exactly 3 pass:
- \(S_0=\{0000,0011,1100,1111\}\): principal (\((1+i)\mathcal O\)); theta equals \(\Theta_{Q_0}\);
- \(S_1=\{0000,0110,1011,1101\}\): nonprincipal;
- \(S_2=\{0000,0111,1001,1110\}\): nonprincipal, theta equal to that of \(S_1\).
Thus \(\mathcal O\) has class number 2. For the chosen integer basis of \(S_1\) the nonprincipal norm form is \(Q_1=2x_1^2+4x_2^2+3x_3^2+2x_4^2+4x_1x_2+2x_1x_3+x_1x_4+5x_2x_3+3x_2x_4+2x_3x_4\), with
\(A_I=\begin{pmatrix}2&2&1&1/2\\2&4&5/2&3/2\\1&5/2&3&1\\1/2&3/2&1&2\end{pmatrix}\). Its theta begins \(12q^2+12q^3+12q^4+12q^5+24q^6+24q^7+36q^8+36q^9+48q^{10}+0q^{11}+72q^{12}+\dots\) (no norm-1 vectors).
Exact identity through \(n=200\): \(\Theta_{Q_0}-\Theta_{Q_1}=4f_{11}\), with \(f_{11}=q-2q^2-q^3+2q^4+q^5+2q^6-2q^7-2q^9-2q^{10}+\cdots\). Ratios \((\Theta_{Q_0}(n)-\Theta_{Q_1}(n))/f_{11}(n)\) for all \(1\le n\le200\) with \(f_{11}(n)\ne0\): single value `4`. First difference terms: `[4,-8,-4,8,4,8,-8,0,-8,-8,4,-8,16,16,-4]`.

### 2.3 Modularity, Eisenstein decomposition, PARI and Hecke checks
Weight-2 level-11 Eisenstein series \(E_2^{(11)}=(11E_2(11z)-E_2(z))/10=1+\frac{12}{5}\sum_{n\ge1}(\sigma_1(n)-11\sigma_1(n/11))q^n\) (with \(\sigma_1(n/11)=0\) if \(11\nmid n\)). Exact through \(n=200\): \(\Theta_{Q_0}=E_2^{(11)}+\frac85 f_{11}\), \(\Theta_{Q_1}=E_2^{(11)}-\frac{12}{5} f_{11}\). Both theta series lie in \(M_2(\Gamma_0(11))\), the difference is a cusp form, \(\dim S_2(\Gamma_0(11))=1\) (PARI `mfinit([11,2],1)` dimension 1, `mfparams=[11,2,1,y,t-1]`), and the q\(^1\) coefficient fixes the multiple 4. PARI `mfcoefs` agrees with our eta product for all \(n\le200\): **0 mismatches**.
Hecke checks on \(f_{11}\): 601 coprime pairs with \(mn\le200\), **0 violations**; prime-square relation \(a(p^2)=a(p)^2-p\) for \(p\ne11\), and \(a(11^2)=a(11)^2\) with \(a(11)=a(121)=1\): **0 violations**. Directive check q\(^1\)..q\(^7\) `[1,-2,-1,2,1,2,-2]`: `True`.

## 3. H4C — GKP Voronoi-cell logical error Monte Carlo

### 3.1 Definitions, normalizations, exact decoders
\(P_L(\sigma)=\Pr[\text{nearest lattice point to }x\ne0]\), \(x\sim N(0,\sigma^2I_d)\). Unit-covolume shapes \(L_{\rm unit}\) (\(\det\) Gram \(=1\)): `Z2` (\(d=2\), min² 1, kissing 4), `A2` (\(d=2\), min² \(2/\sqrt3=1.154701\), kissing 6, basis \(a(1,0),a(1/2,\sqrt3/2)\), \(a=\sqrt{2/\sqrt3}\)), `D4_unit` (\(d=4\), min² \(\sqrt2\), kissing 24, \(=2^{-1/4}D_{4,\rm root}\)), `E8` (\(d=8\), min² 2, kissing 240), `Leech` (\(d=24\), min² 4, kissing 196560). Hurwitz \(H=D_4^*\) has covolume \(1/2\), min² 1, kissing 24, and is isometric to \(2^{-1/2}D_4\) (exact Gram witness found; `max|O O^T-I|=4.44e-16`).
Exact decoders: \(\mathbb Z^2\) rounding; \(A_2\) exact nearest of the four floor/ceil corners in the oblique basis; \(D_4\) parity-fixed rounding; \(E_8=D_8\cup(D_8+h)\) exact two-coset nearest; Leech exact Fincke–Pohst/Schnorr–Euchner enumeration on an LLL-reduced integer basis of \(\sqrt8\,\Lambda_{24}\) (all 24 basis vectors norm² 32; determinant \(2^{36}\)), with exact Babai pre-check for \(r^2>16\).
Two normalizations are reported:
- **U (unit covolume / equal-rate):** decode \(L_{\rm unit}\) against \(N(0,\sigma^2I_d)\).
- **G (standard GKP logical lattice, square cell \(\sqrt\pi\mathbb Z^2\)):** decode \(\sqrt\pi L_{\rm unit}\); equivalent to U with \(\sigma_{\rm eff}=\sigma/\sqrt\pi\). For D4 the exact symplectic-dual one-qubit logical lattice is Hurwitz \(H\) scaled by \(\sqrt{2\pi}\), which is \(2^{1/4}\) times the G-convention \(D_4\) lattice (\(\sqrt\pi D_{4,\rm root}\)); it is reported separately as `D4_H`.

### 3.2 Exact validation results
- Leech basis: `det = 68719476736 = 2^36` (`True`); all row norms² = 32.
- Exact enumeration to norm²=48: shell 2 count **196560** (expected 196560, `True`); shell 3 count **16773120** (expected 16773120, `True`); pass time 35.67 s.
- Leech decoder vs shell-2 facet scan for \(||y||^2\in[8.5,11.8]\), \(N=300\): **0 mismatches**; midpoint tests: **50/50** (outside → error, inside → 0); numba batch vs pure-Python exhaustive reference (\(N=60\)): **0 mismatches**.
- Facet decoder mismatches, \(N=200{,}000\) per \(\sigma\): \(\sigma=0.25\): `Z2=0, A2=0, D4=0, E8=0; Hurwitz-vs-D4_scaled=0`; \(\sigma=0.30\): same all 0; \(\sigma=0.35\): same all 0.
- Exact \(\mathbb Z^2\) closed form \(P_L=1-\operatorname{erf}(1/(2\sigma_{\rm eff}\sqrt2))^2\): U \(\sigma=0.25/0.30/0.35\): \(8.893025\times10^{-2}, 1.820257\times10^{-1}, 2.828069\times10^{-1}\); G (\(\sigma/\sqrt\pi\)): \(7.853469\times10^{-4}, 6.262022\times10^{-3}, 2.254925\times10^{-2}\).

### 3.3 Direct Monte Carlo, \(N=200{,}000\) samples per cell
Convention U (unit covolume), cells are `events / P_L`:

| σ | \(Z^2\) | \(A_2\) | \(D_4\) | \(E_8\) | Leech |
|---:|---|---|---|---|---|
| 0.25 | 18005 / 9.0025e-2 | 16079 / 8.0395e-2 | 26521 / 1.32605e-1 | 39617 / 1.98085e-1 | 66206 / 3.31030e-1 |
| 0.30 | 36311 / 1.81555e-1 | 34565 / 1.72825e-1 | 59067 / 2.95335e-1 | 92312 / 4.61560e-1 | 155951 / 7.79755e-1 |
| 0.35 | 56635 / 2.83175e-1 | 54709 / 2.73545e-1 | 91616 / 4.58080e-1 | 136537 / 6.82685e-1 | 191043 / 9.55215e-1 |

Binomial SEs are \(4.62\times10^{-4}\)–\(1.11\times10^{-3}\) in these U rows; all 4-batch (4×50k) deviations are within 0.55–3.05 batch SEs (Leech σ=0.30 is 3.05, the expected spread of a maximum over 4 batches). Gains vs \(\mathbb Z^2\) (10 log10 ratio; positive = suppression):

| σ | \(A_2\) | \(D_4\) | \(E_8\) | Leech |
|---:|---:|---:|---:|---:|
| 0.25 | +0.49 dB / +0.05 ord | -1.68 dB / -0.17 | -3.42 dB / -0.34 | -5.66 dB / -0.57 |
| 0.30 | +0.21 dB / +0.02 | -2.11 dB / -0.21 | -4.05 dB / -0.41 | -6.33 dB / -0.63 |
| 0.35 | +0.15 dB / +0.02 | -2.09 dB / -0.21 | -3.82 dB / -0.38 | -5.28 dB / -0.53 |

Convention G (standard GKP logical lattice \(\sqrt\pi L_{\rm unit}\), \(\sigma_{\rm eff}=\sigma/\sqrt\pi\)):

| σ | \(Z^2\) | \(A_2\) | \(D_4\) | \(E_8\) | Leech |
|---:|---|---|---|---|---|
| 0.25 | 175 / 8.750e-4 | 87 / 4.350e-4 | 64 / 3.200e-4 | 9 / 4.500e-5 | 0 / 0 (Wilson upper 1.92e-5) |
| 0.30 | 1256 / 6.280e-3 | 884 / 4.420e-3 | 967 / 4.835e-3 | 566 / 2.830e-3 | 41 / 2.050e-4 |
| 0.35 | 4544 / 2.272e-2 | 3480 / 1.740e-2 | 4964 / 2.482e-2 | 5173 / 2.5865e-2 | 2670 / 1.335e-2 |

Direct G gains vs \(\mathbb Z^2\):

| σ | \(A_2\) | \(D_4\) | \(E_8\) | Leech |
|---:|---:|---:|---:|---:|
| 0.25 | +3.04 dB / +0.30 ord | +4.37 dB / +0.44 | +12.89 dB / +1.29 | >+16.59 dB / >+1.66 (0 events) |
| 0.30 | +1.53 dB / +0.15 | +1.14 dB / +0.11 | +3.46 dB / +0.35 | +14.86 dB / +1.49 |
| 0.35 | +1.16 dB / +0.12 | -0.38 dB / -0.04 | -0.56 dB / -0.06 | +2.31 dB / +0.23 |

Supplementary exact symplectic-dual D4 row (`D4_H`, G lattice scaled by \(2^{1/4}\)): \(\sigma=0.25\): 2 events, \(1.0\times10^{-5}\pm7.07\times10^{-6}\), +19.42 dB; \(\sigma=0.30\): 45 events, \(2.25\times10^{-4}\pm3.35\times10^{-5}\), +14.46 dB; \(\sigma=0.35\): 708 events, \(3.54\times10^{-3}\pm1.33\times10^{-4}\), +8.07 dB.

### 3.4 Importance-sampling refinement for small probabilities (Convention G)
Unbiased estimator \(p=\mathbb E[(\tau/\sigma)^d\exp(-\|x\|^2/2(1/\sigma^2-1/\tau^2))\,\mathbf 1_{\rm err}]\) with proposal \(N(0,\tau^2I_d)\), \(\tau=0.20,0.22,0.24\) for \(\sigma=0.25,0.30,0.35\); non-Leech \(N_{\rm IS}=200{,}000\), Leech \(N_{\rm IS}=100{,}000\). As a check, IS \(Z^2\) estimates are \(8.0544\times10^{-4}\pm1.37\times10^{-5}\), \(6.1726\times10^{-3}\pm7.20\times10^{-5}\), \(2.2364\times10^{-2}\pm1.93\times10^{-4}\), all within ~1.3σ of the exact closed form.

| σ | \(A_2\) | \(D_4\) | \(D_{4,H}\) | \(E_8\) | Leech |
|---:|---|---|---|---|---|
| 0.25 | 4.1116e-4 ± 7.76e-6 | 2.9388e-4 ± 5.08e-6 | 6.2074e-6 ± 1.43e-7 | 6.0881e-5 ± 1.24e-6 | 1.1071e-7 ± 8.18e-9 (ESS 3358) |
| 0.30 | 4.2722e-3 ± 5.30e-5 | 4.7002e-3 ± 4.90e-5 | 3.4426e-4 ± 4.49e-6 | 2.8697e-3 ± 2.83e-5 | 2.3364e-4 ± 4.36e-6 (ESS 11352) |
| 0.35 | 1.7911e-2 ± 1.62e-4 | 2.5148e-2 ± 1.79e-4 | 3.6098e-3 ± 3.16e-5 | 2.5673e-2 ± 1.57e-4 | 1.3842e-2 ± 1.11e-4 (ESS 26770) |

IS gains vs exact \(\mathbb Z^2\): at \(\sigma=0.25\): \(A_2\) +2.81 dB, \(D_4\) +4.27 dB, \(D_{4,H}\) +21.02 dB, \(E_8\) +11.11 dB, **Leech +38.51 dB (3.85 orders)**; at \(\sigma=0.30\): +1.66, +1.25, +12.60, +3.39, +14.28 dB; at \(\sigma=0.35\): +1.00, -0.47, +7.96, -0.56, +2.12 dB. Leech IS estimates were validated against direct MC at \(\sigma=0.30,0.35\) (IS \(2.34\times10^{-4}\) vs direct \(2.05\times10^{-4}\pm3.2\times10^{-5}\); IS \(1.384\times10^{-2}\) vs direct \(1.335\times10^{-2}\pm2.57\times10^{-4}\)).

### 3.5 Interpretation and falsification
- The **uniform-suppression hypothesis is falsified** under equal covolume U: at fixed per-coordinate \(\sigma\), increasing dimension increases the Gaussian mass outside a volume-1 Voronoi cell (\(P_L\) at \(\sigma=0.25\): 0.090, 0.080, 0.133, 0.198, 0.331).
- Under G the absolute scale is the standard square GKP logical cell \(\sqrt\pi\mathbb Z^2\). At \(\sigma=0.25\) all higher-dimensional shapes improve, with Leech best by far (\(1.11\times10^{-7}\), ~38.5 dB = 3.85 orders below square). The gain is **not monotone in \(\sigma\)**: at \(\sigma=0.35\) the \(D_4\) and \(E_8\) shapes are slightly worse than square, and Leech's gain falls to +2.1 dB.
- Direct 200k MC at G \(\sigma=0.25\) has 0 Leech events; the Wilson 95% upper bound is \(1.92\times10^{-5}\), while IS gives \(1.11\times10^{-7}\pm8.2\times10^{-9}\) with ESS 3358 (3.4% of 100k).

## 4. Proved / exact vs numerical vs falsified

**Exact / symbolic (zero numerical tolerance in H4A/H4B).**
- H4A: Gegenbauer coefficients, exact Laplacian zero, exact \(W(E_8)\) invariance, exact shell counts \(240\sigma_3(n)\), exact integer shell sums \(c_1,c_2\), exact determinant, exact \(\mathbb Q(\sqrt{18209})\) arithmetic, exact \(T_2,T_3\) eigen-relations and Hecke checks, exact theta decomposition, PARI `y^2-y-4552` cross-check through \(n=60\).
- H4B: Hilbert symbols and maximal-order trace determinant, exact 35-subspace right-ideal search, exact matrix/theta enumeration, exact identity \(\Theta_{Q_0}-\Theta_{Q_1}=4f_{11}\) through \(n=200\), exact Eisenstein decomposition, PARI `mfcoefs` through \(n=200\), exact Hecke multiplicativity.
- H4C: exact decoders for all five lattices; Leech shell counts (196560, 16773120), exact determinant \(2^{36}\); facet-equivalence checks with 0 mismatches over 200k samples each; Leech shell-2 facet scan 0/300, midpoint tests 50/50, pure-Python reference 0/60.

**Numerical only.** H4C Monte Carlo probabilities, binomial/Wilson error bars, batch convergence ratios, and importance-sampled rare-event estimates (exact decoder, float64 sampling, seeds recorded in the script). H4A/H4B modular-form identifications use the classical harmonic-theta and quaternion-theta theorems; no rounding is used in H4A/H4B identities.

**Falsified / negative.**
1. Under equal unit covolume U, the statement that higher-dimensional \(D_4,E_8,\Lambda_{24}\) suppress logical error at \(\sigma=0.25,0.30,0.35\) is **false**; only \(A_2\) is better (+0.49/+0.21/+0.15 dB), while the others are worse by 1.7–6.3 dB.
2. Under G, the statement that suppression persists uniformly at all three \(\sigma\) is **false** for \(D_4\) and \(E_8\) at \(\sigma=0.35\) (−0.38 and −0.56 dB), although Leech and A2 remain positive.
3. A literal difference of two full lattice theta series can never equal \(f_{11}\) (odd coefficients); the exact quaternion-order difference is \(4f_{11}\), not \(f_{11}\).

## 5. Caveats / errata
- The two H4C conventions are not interchangeable: U compares shapes at fixed covolume; G uses the standard single-mode square GKP logical cell \(\sqrt\pi\mathbb Z^2\). For \(D_4\) the exact one-qubit symplectic-dual logical lattice is Hurwitz \(H\) scaled by \(\sqrt{2\pi}\), which is \(2^{1/4}\) times the G-convention \(D_4\) lattice; both are reported (`D4` and `D4_H`).
- The Leech decoder is exact Fincke–Pohst enumeration on an LLL-reduced Leech basis, not the Vardy–Be'ery/Golay hard decoder; it is validated against exact shell counts, shell-2 facet scans, midpoint tests, and a pure-Python reference. The enumeration uses float64 GSO with a \(10^{-9}\) squared-distance pruning margin; no sample was flagged as a near-boundary event in the reported runs.
- Monte Carlo statistical fluctuations are visible in the direct G \(\sigma=0.25\) rows (e.g. \(Z^2\) 175 events vs 157.1 expected, 1.43σ). The IS refinement is provided for those rare cases and is consistent with direct MC where events are abundant.
- Output map: H4A lines 1–92; H4B lines 93–177; H4C definitions/validation lines 178–215; direct MC tables lines 216–271; IS tables and summary lines 272–315.
- PARI's `mfeigenbasis` returned one of the two conjugate S28 eigenforms; it matches our \(g_{28}^+\) exactly (0/60 mismatches), while the conjugate differs at 59/60 terms by construction.

## 6. Reproduce
```bash
cd ~/newmath
python3 experiments/pythagorean_zeta_round30_s28_gkp.py \
  > experiments/output_round30_s28_gkp.txt
```
Runtime here: 279.06 s (315 output lines, exit 0). `/home/raver1975/lean` was read-only and untouched.
All deliverables are under `~/newmath` (script, output and this report); no file outside `~/newmath` was modified.
