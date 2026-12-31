# Round 30 Track 1 Lean report: `DihedralForestD71` and `GenericPoleCancellation`

**Date:** 2026-12-31. **Projects:** `~/newmath/lean/berggren-zeta/` (Lean `v4.28.0`),
`~/newmath/lean/prove2me-bridge/` (Lean `v4.33.1`). **Boundary:** `/home/raver1975/lean`
was untouched (`git -C ~/lean status --short` empty); all writes are under `~/newmath/`.

## 1. Summary
- `BerggrenZeta/DihedralForestD71.lean` (623 lines): seven reduced forms of discriminant
  `-71` in four norm orbits, reflection bijections and representation-count/formal `Z`
  equalities, exact real heptagonal pole-residue cosine cancellations for `j ∈ {1,2,3}`
  via the primitive seventh root of unity, and finite `C_7` character algebra.
- `Prove2meBridge/GenericPoleCancellation.lean` (457 lines): general finite-group character
  orthogonality, concrete additive characters on `ZMod n`, the odd-order cosine identity
  `1 + 2∑_{r=1}^m cos(2πjr/n) = 0`, a `CyclicFormModel` over
  `RamanujanPetersson.Hurwitz.BQF`, and five concrete models (orders `2,3,3,5,7`,
  discriminants `-20,-23,-31,-47,-71`).
- `Prove2meBridge/NewmathLinks.lean` (extended to 329 lines): explicit `E_8` root lattice
  from the eight Bourbaki simple roots, shortest-vector dominance, norm-shell emptiness
  below the shortest length, `E_8` Epstein-zeta summability/tail bound, and the Möbius
  primitive-detector identity for Gaussian/Berggren parameter norm counts.
- Updated `BerggrenZeta.lean`, both `scripts/check_axioms.lean`, both READMEs, and appended
  Round 30 Track 1 audit notes to `ERRATA.md`.
- Builds: berggren-zeta `Build completed successfully (8044 jobs).`; prove2me-bridge
  `Build completed successfully (8728 jobs).`; both axiom checks exit `0`; no `sorry`,
  `admit`, `native_decide`, or new `axiom`.

## 2. Directive / baseline audit

1. **`D = 71` forms are correct:** `Q1 = x²+xy+18y²`, `Q2± = 2x²±xy+9y²`,
   `Q3± = 3x²±xy+6y²`, `Q4± = 4x²±3xy+5y²`, all with `b² - 4ac = -71`; each conjugate
   pair is related by `(x,y) ↦ (x,-y)`.
2. **Heptagonal identity is true:** `1 + 2 cos(2πj/7) + 2 cos(4πj/7) + 2 cos(6πj/7) = 0`
   for `j ∈ {1,2,3}`, from `∑_{k=0}^6 ζ₇^{jk} = 0`, `ζ₇ = exp(2πi/7)`. It is a finite
   trigonometric identity, not a residue statement about Epstein zeta functions.
3. **Finite scope retained:** no Epstein convergence, residue `2π/√71`, newform
   identification, primitive `1/ζ(2s)` factor, or entireness is claimed; the analytic gap is
   stated in the module docstrings.

## 3. `BerggrenZeta/DihedralForestD71.lean`

Namespace `BerggrenZeta.DihedralForestD71`.
- **Forms/discriminants:** `Q1`, `Q2p`, `Q2m`, `Q3p`, `Q3m`, `Q4p`, `Q4m` as above;
  `disc a b c = b^2 - 4*a*c`; `disc_Q1`, `disc_Q2p`, `disc_Q2m`, `disc_Q3p`,
  `disc_Q3m`, `disc_Q4p`, `disc_Q4m` each prove `disc ... = -71`.
- **Reflections:** `Q2p_eq_Q2m_neg_y`, `Q2p_neg_y_eq_Q2m`, `Q2m_eq_Q2p_neg_y`;
  `Q3p_eq_Q3m_neg_y`, `Q3p_neg_y_eq_Q3m`, `Q3m_eq_Q3p_neg_y`;
  `Q4p_eq_Q4m_neg_y`, `Q4p_neg_y_eq_Q4m`, `Q4m_eq_Q4p_neg_y`.
- **Representation counts:** `repCount (Q : ℤ → ℤ → ℤ) (n : ℕ) : ℕ`,
  `primRepCount`, bijections `repEquivQ2m`, `primRepEquivQ2m`, `repEquivQ3m`,
  `primRepEquivQ3m`, `repEquivQ4m`, `primRepEquivQ4m` sending `p ↦ (p.1, -p.2)`.
  Consequences: `repCount_Q2p_eq_Q2m`, `repCount_Q3p_eq_Q3m`, `repCount_Q4p_eq_Q4m`,
  their primitive versions, `formalZ_Q2p_eq_Q2m`, `formalZ_Q3p_eq_Q3m`,
  `formalZ_Q4p_eq_Q4m`, and the primitive formal equalities (`formalZ`, `primFormalZ`).
- **Seventh root and cosine sums:** `zeta7 : ℂ := Complex.exp (2 * (Real.pi : ℂ) * Complex.I / 7)`;
  `zeta7_isPrimitiveRoot : IsPrimitiveRoot zeta7 7`; `zeta7_pow_seven : zeta7 ^ 7 = 1`;
  `zeta7_ne_one`; `zeta7_sum_zero : ∑ k ∈ Finset.range 7, zeta7 ^ k = 0`;
  `zeta7_pow_sum_zero (j : ℕ) (hj : j % 7 ≠ 0) : ∑ k ∈ Finset.range 7, (zeta7 ^ j) ^ k = 0`;
  `zeta7_pow_re (m : ℕ) : (zeta7 ^ m).re = Real.cos (2 * Real.pi * (m : ℝ) / 7)`;
  `cos_sum_zero (j : ℕ) (hj : j % 7 ≠ 0) :
  ∑ k ∈ Finset.range 7, Real.cos (2 * Real.pi * (j : ℝ) * (k : ℝ) / 7) = 0`.
- **Exact cancellation:**
  `heptagonal_cancellation_general (j : ℕ) (hj : j % 7 ≠ 0) :
  1 + 2*cos(2πj/7) + 2*cos(4πj/7) + 2*cos(6πj/7) = 0`;
  literal `heptagonal_cancellation_1`, `heptagonal_cancellation_2`,
  `heptagonal_cancellation_3`, `heptagonal_cancellation_all`;
  `heptagonalCombination A0 A1 A2 A3` with
  `heptagonalCombination_diagonal_zero (R : ℝ) : heptagonalCombination R R R R = 0`.
- **Finite `C_7` characters:** `chi7 w : Fin 7 → ℂ := ![1,w,w^2,w^3,w^4,w^5,w^6]`;
  under `hw : w^6+w^5+w^4+w^3+w^2+w+1 = 0`:
  `seventh_root_pow_seven : w^7 = 1`, `seventh_root_ne_one`, `chi7_sum_zero`,
  `chi7_sq_sum_zero`, `chi7_pow_seven`; `symmetricCharacterCombination`,
  `symmetricCharacterCombination_eq_pair_sums`,
  `pair_sums_add : (w+w^6)+(w^2+w^5)+(w^3+w^4) = -1`,
  `chi7_coefficients_sum_zero`, `symmetricCharacterCombination_diagonal_zero`.

## 4. `Prove2meBridge/GenericPoleCancellation.lean`

Namespace `GenericPoleCancellation`; imports `Prove2meBridge.BinaryQuadraticForm`,
`...BinaryQuadraticFormCard_automorphs`, `...BinaryQuadraticFormExistsUnique_reduced_and_finite`;
opens `RamanujanPetersson.Hurwitz`.
```lean
theorem character_sum_zero {G : Type*} [Group G] [Fintype G]
    (χ : G →* ℂˣ) (hχ : χ ≠ 1) : (∑ g : G, (χ g : ℂ)) = 0
theorem character_orthogonality (n : ℕ) [NeZero n] (_hn : 2 ≤ n)
    (χ : Multiplicative (ZMod n) →* ℂˣ) (hχ : χ ≠ 1) (R : ℂ) :
    (∑ g : Multiplicative (ZMod n), (χ g : ℂ)) * R = 0
theorem cyclic_character_sum_zero (n : ℕ) [NeZero n] (j : ZMod n) (hj : j ≠ 0) :
    (∑ k : ZMod n, cyclicCharacter n (k * j)) = 0
theorem cyclic_cos_sum_zero (n : ℕ) [NeZero n] (j : ZMod n) (hj : j ≠ 0) :
    (∑ k : ZMod n, Real.cos (2 * Real.pi * ((k * j).val : ℝ) / (n : ℝ))) = 0
theorem cos_range_sum_zero (n j : ℕ) (hn : 0 < n) (hj : j % n ≠ 0) :
    (∑ k ∈ Finset.range n,
      Real.cos (2 * Real.pi * (j : ℝ) * (k : ℝ) / (n : ℝ))) = 0
theorem odd_cosine_combination (m j : ℕ) (hj : j % (2 * m + 1) ≠ 0) :
    (1 : ℝ) + 2 * (∑ r ∈ Finset.range m,
      Real.cos (2 * Real.pi * (j : ℝ) * ((r + 1 : ℕ) : ℝ) /
        ((2 * m + 1 : ℕ) : ℝ))) = 0
```
- `character_sum_zero` composes `χ` with `Units.coeHom ℂ` and applies Mathlib's
  `sum_hom_units_eq_zero`.
- `rootOfUnity n := Complex.exp (2 * (Real.pi : ℂ) * Complex.I / (n : ℂ))`;
  `rootOfUnity_isPrimitiveRoot`, `rootOfUnity_pow_eq_one`;
  `cyclicCharacter n : AddChar (ZMod n) ℂ := AddChar.zmodChar n ...`;
  `cyclicCharacter_primitive`; `cyclicCharacter_apply`; `rootOfUnity_pow_re`;
  `re_cyclicCharacter`. `cyclic_character_sum_zero` uses `AddChar.sum_mulShift`.
- `odd_cosine_combination` uses `geom_sum_eq` for `(rootOfUnity n ^ j)^k` and the pairing
  `cos((n-k)θ) = cos(kθ)`.
```lean
structure CyclicFormModel where
  order : ℕ
  order_ge_two : 2 ≤ order
  discr : ℤ
  discr_neg : discr < 0
  forms : Finset RamanujanPetersson.Hurwitz.BQF
  forms_disc : ∀ f ∈ forms, f.disc = discr
  forms_reduced : ∀ f ∈ forms, f.IsReduced
  forms_primitive : ∀ f ∈ forms, f.IsPrimitive
  forms_card : forms.card = order

theorem model_character_orthogonality (M : CyclicFormModel) [NeZero M.order]
    (χ : Multiplicative (ZMod M.order) →* ℂˣ) (hχ : χ ≠ 1) (R : ℂ) :
    (∑ g : Multiplicative (ZMod M.order), (χ g : ℂ)) * R = 0

theorem model_odd_cosine_pole_cancellation (M : CyclicFormModel) (n m : ℕ)
    (_horder : M.order = n) (hn : n = 2 * m + 1) (j : ℕ) (hj : j % n ≠ 0) (R : ℝ) :
    (1 + 2 * (∑ r ∈ Finset.range m,
      Real.cos (2 * Real.pi * (j : ℝ) * ((r + 1 : ℕ) : ℝ) / (n : ℝ)))) * R = 0

theorem model_cyclic_character_sum_zero (M : CyclicFormModel) [NeZero M.order]
    (j : ZMod M.order) (hj : j ≠ 0) :
    (∑ k : ZMod M.order, cyclicCharacter M.order (k * j)) = 0
```
- **Five concrete models:** `modelD5` (`2`, `-20`), `modelD23` (`3`, `-23`),
  `modelD31` (`3`, `-31`), `modelD47` (`5`, `-47`), `modelD71` (`7`, `-71`), each with
  listed forms reduced, primitive, of the stated discriminant, and `forms.card = order`.
  Corollaries: `D5_character_pole_cancellation` … `D71_character_pole_cancellation`,
  `D5_cosine_pole_cancellation` … `D71_cosine_pole_cancellation`, `five_models_summary`.

## 5. `Prove2meBridge/NewmathLinks.lean` extensions
- **Explicit E8 lattice:** `e8Vec : Fin 8 → (Fin 8 → ℝ)` lists the eight Bourbaki simple
  roots; `e8Vec_linind : LinearIndependent ℝ e8Vec`; `e8VecE` and `e8VecE_linind` embed
  them in `EuclideanSpace ℝ (Fin 8)`; `e8Basis : Module.Basis (Fin 8) ℝ
  (EuclideanSpace ℝ (Fin 8))`; `E8Lattice : Submodule ℤ (EuclideanSpace ℝ (Fin 8)) =
  Submodule.span ℤ (Set.range e8Basis)` with `DiscreteTopology` and `IsZLattice ℝ`
  instances.
- **Root facts:** `e8Basis_coe`, `e8_root_mem`, `e8_root_norm_sq : ‖e8Basis 0‖^2 = 2`,
  `e8_root_norm : ‖e8Basis 0‖ = Real.sqrt 2`, `e8_root_ne_zero`,
  `E8_root_exists : ∃ v : E8Lattice, (v : EuclideanSpace ℝ (Fin 8)) ≠ 0 ∧
  ‖(v : EuclideanSpace ℝ (Fin 8))‖ = Real.sqrt 2`.
- **Shortest-vector dominance:**
  ```lean
  theorem E8_shortest_vec_dominance :
      0 < FractionalTorusHeatTrace.shortestNonzeroLength E8Lattice ∧
      FractionalTorusHeatTrace.shortestNonzeroLength E8Lattice ≤ Real.sqrt 2 ∧
      (∀ v : E8Lattice, (v : EuclideanSpace ℝ (Fin 8)) ≠ 0 →
        FractionalTorusHeatTrace.shortestNonzeroLength E8Lattice ≤
          ‖(v : EuclideanSpace ℝ (Fin 8))‖)
  ```
  It applies `FractionalTorusHeatTrace.shortestNonzeroLength_pos_and_le 8 ... E8Lattice`.
- **Norm shells and Epstein zeta:**
  `normShellCount L r := Nat.card {v : L // ‖(v : EuclideanSpace ℝ (Fin 8))‖ = r}`;
  `normShellCount_eq_zero_of_lt_shortest (L) [DiscreteTopology L] [IsZLattice ℝ L]
  {r : ℝ} (hrpos : 0 < r) (hr : r < shortestNonzeroLength L) :
  normShellCount L r = 0`;
  `E8_epsteinZeta {s : ℝ} (hs : 8 < s) : Summable (fun n : {n : E8Lattice //
  (n : EuclideanSpace ℝ (Fin 8)) ≠ 0} => ‖n‖ ^ (-s)) ∧ 0 < epsteinZeta E8Lattice s ∧
  ∀ s' ≥ s, epsteinZeta E8Lattice s' ≤ shortestNonzeroLength E8Lattice ^ (s - s') *
  epsteinZeta E8Lattice s`.
- **Berggren/Gaussian Möbius link:** `gaussianPrimitiveMobiusSum N` sums
  `∑_{d | gcd(|x|,|y|)} μ(d)` over `x²+y²=N` in `[-N,N]²`; `gaussianPrimitiveCount N`
  counts the primitive representations; `gaussianPrimitiveCount_eq_mobiusSum (N : ℕ) :
  gaussianPrimitiveMobiusSum N = (gaussianPrimitiveCount N : ℂ)` follows termwise from
  `RationalLargeSieve.coprime_detector`.

## 6. Build, axioms, reproducibility
```bash
cd ~/newmath/lean/berggren-zeta && lake build && lake env lean scripts/check_axioms.lean
cd ~/newmath/lean/prove2me-bridge && lake build && lake env lean scripts/check_axioms.lean
```

bergren-zeta final build tail (exit 0; pre-existing `FiniteProduct` `ring` info only):
```text
✔ [8042/8044] Built BerggrenZeta.DihedralForestD71 (36s)
✔ [8043/8044] Built BerggrenZeta (10s)
Build completed successfully (8044 jobs).
```

prove2me-bridge final build tail (exit 0; only pre-existing warnings):
```text
✔ [8726/8728] Built Prove2meBridge.Basic (6.8s)
✔ [8727/8728] Built Prove2meBridge (7.6s)
Build completed successfully (8728 jobs).
```

Axiom check: both exit `0`; raw logs are
`round30/output_round30_lean_track1_{berggren,bridge}_{build,axioms}.txt`.
- berggren-zeta: `108` declarations printed; all only `[propext, Classical.choice,
  Quot.sound]` or `[propext, Quot.sound]` (pure integer reflection lemmas). New samples:
  ```text
  'BerggrenZeta.DihedralForestD71.seventh_root_pow_seven' depends on axioms: [propext, Classical.choice, Quot.sound]
  'BerggrenZeta.DihedralForestD71.chi7_sum_zero' depends on axioms: [propext, Classical.choice, Quot.sound]
  'BerggrenZeta.DihedralForestD71.symmetricCharacterCombination_diagonal_zero' depends on axioms: [propext,
   Classical.choice,
   Quot.sound]
  ```
- prove2me-bridge: `40` declarations printed; every one only `[propext, Classical.choice,
  Quot.sound]`. New samples:
  ```text
  'GenericPoleCancellation.D71_cosine_pole_cancellation' depends on axioms: [propext, Classical.choice, Quot.sound]
  'GenericPoleCancellation.five_models_summary' depends on axioms: [propext, Classical.choice, Quot.sound]
  ```
Forbidden-token check (`grep -nE "sorry|admit|native_decide|axiom"` over
`DihedralForestD71.lean`, `GenericPoleCancellation.lean`, `NewmathLinks.lean`): no output,
exit `1`.

## 7. Honest limitations
- **No analytic zeta theorem.** Nothing proves convergence/continuation of the Epstein
  series, the residue `2π/√71` or `2π/√|Δ|`, the weight-one newform identification, or
  entireness after division by `ζ(2s)`. All cancellation results are exact finite
  trigonometric/character identities on a common-residue parameter `R`.
- **E8 minimum not identified exactly.** `E8_shortest_vec_dominance` proves
  `0 < l_min ≤ √2` and the lower-bound domination property, but not `l_min = √2`.
  `normShellCount_eq_zero_of_lt_shortest` is stated for `0 < r < shortestNonzeroLength L`,
  not for all `r < √2`.
- **E8 shell cardinality not enumerated.** `E8_root_exists` exhibits one root of norm `√2`;
  the 240-root count and explicit 240-root set are not constructed in the bridge project.
- **Model form certificates.** The five models check their listed forms are reduced,
  primitive, of the stated discriminant and cardinality by kernel `decide`; the full
  `redPrim (-71)` finset is not recomputed in the bridge. Character orthogonality is
  group-theoretic and independent of the form wrapper.
