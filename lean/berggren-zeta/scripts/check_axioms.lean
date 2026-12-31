import BerggrenZeta

-- Main closed-form theorem
#print axioms BerggrenZeta.berggren_closed_form
#print axioms BerggrenZeta.Zarith_closed_form

-- Round 25: D4 boundary partition / exact boundary correction
#print axioms BerggrenZeta.primSet_card_eq_sum_parts
#print axioms BerggrenZeta.interiorOppPart_card
#print axioms BerggrenZeta.oddOddInteriorPart_card
#print axioms BerggrenZeta.boundary_partition_counts
#print axioms BerggrenZeta.boundary_partition_coeff
#print axioms BerggrenZeta.boundary_partition_formal_dirichlet

-- Round 25: Perron pole leakage algebraic kernel
#print axioms BerggrenZeta.perron_pole_leakage
#print axioms BerggrenZeta.perron_kernel_abs_le
#print axioms BerggrenZeta.perron_pole_leakage_bound


-- Round 26: parabolic submonoid height summability and D=5 finite-group model
#print axioms BerggrenZeta.Parabolic.parabolic_height_summable
#print axioms BerggrenZeta.Parabolic.parabolic_height_summable_49_50
#print axioms BerggrenZeta.Parabolic.height_rpow_le_codeWeight
#print axioms BerggrenZeta.Parabolic.codeWeight_summable
#print axioms BerggrenZeta.Parabolic.head_bounds
#print axioms BerggrenZeta.Parabolic.tsum_wA_le
#print axioms BerggrenZeta.Parabolic.tsum_wC_le
#print axioms BerggrenZeta.TwinForestD5.classDifference_eq_weighted_char
#print axioms BerggrenZeta.TwinForestD5.local_factor_identity

-- Round 27: D=-23 coefficient/class-character model
#print axioms BerggrenZeta.CubicForestD23.Q2_eq_Q3_neg_y
#print axioms BerggrenZeta.CubicForestD23.repCount_Q2_eq_Q3
#print axioms BerggrenZeta.CubicForestD23.primRepCount_Q2_eq_Q3
#print axioms BerggrenZeta.CubicForestD23.formalZ_Q2_eq_Q3
#print axioms BerggrenZeta.CubicForestD23.signedCoeff_eq_two_lCoeff
#print axioms BerggrenZeta.CubicForestD23.characterCombination_eq_signed
#print axioms BerggrenZeta.CubicForestD23.chi3_sum_zero
#print axioms BerggrenZeta.CubicForestD23.chi3_sq_sum_zero
#print axioms BerggrenZeta.CubicForestD23.classCharacterCoeff_eq_lCoeff
#print axioms BerggrenZeta.CubicForestD23.signedCoeff_eq_two_classCharacter
#print axioms BerggrenZeta.CubicForestD23.primSigned_eq_two_primClassCharacter


-- Round 28: D=-47 coefficient/class-character model
#print axioms BerggrenZeta.DihedralForestD47.Q2p_eq_Q2m_neg_y
#print axioms BerggrenZeta.DihedralForestD47.Q3p_eq_Q3m_neg_y
#print axioms BerggrenZeta.DihedralForestD47.repCount_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD47.repCount_Q3p_eq_Q3m
#print axioms BerggrenZeta.DihedralForestD47.primRepCount_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD47.formalZ_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD47.phi_pole_residue_cancellation
#print axioms BerggrenZeta.DihedralForestD47.goldenConj_eq_one_sub_goldenRatio
#print axioms BerggrenZeta.DihedralForestD47.goldenRatio_quadratic
#print axioms BerggrenZeta.DihedralForestD47.weight_sum_zero_at_phi
#print axioms BerggrenZeta.DihedralForestD47.L1Combination_diagonal_zero
#print axioms BerggrenZeta.DihedralForestD47.chi5_sum_zero
#print axioms BerggrenZeta.DihedralForestD47.chi5_sq_sum_zero
#print axioms BerggrenZeta.DihedralForestD47.pair_sum_quadratic
#print axioms BerggrenZeta.DihedralForestD47.symmetric_coefficients_sum_zero
#print axioms BerggrenZeta.DihedralForestD47.symmetricCharacterCombination_diagonal_zero

-- Round 28: E8 degree-8 zonal harmonic and root-shell evaluation
#print axioms BerggrenZeta.E8HarmonicDelta.zonal8_eq_C8
#print axioms BerggrenZeta.E8HarmonicDelta.zonal8_harmonic
#print axioms BerggrenZeta.E8HarmonicDelta.P8RootSum_eq_144
#print axioms BerggrenZeta.E8HarmonicDelta.e8_root_shell_P8_ne_zero
#print axioms BerggrenZeta.E8HarmonicDelta.P8ZonalShell_eq_103680

-- Round 29: induced jump maps of A and C
#print axioms BerggrenZeta.InducedJumpMap.NA_sq
#print axioms BerggrenZeta.InducedJumpMap.NC_sq
#print axioms BerggrenZeta.InducedJumpMap.MA_pow
#print axioms BerggrenZeta.InducedJumpMap.MC_pow
#print axioms BerggrenZeta.InducedJumpMap.MA_pow_explicit
#print axioms BerggrenZeta.InducedJumpMap.MC_pow_explicit
#print axioms BerggrenZeta.InducedJumpMap.MA_pow_modEq
#print axioms BerggrenZeta.InducedJumpMap.MC_pow_modEq
#print axioms BerggrenZeta.InducedJumpMap.hasDerivAt_gA
#print axioms BerggrenZeta.InducedJumpMap.hasDerivAt_gC
#print axioms BerggrenZeta.InducedJumpMap.deriv_gA_Icc
#print axioms BerggrenZeta.InducedJumpMap.deriv_gC_Icc
#print axioms BerggrenZeta.InducedJumpMap.deriv_gA_le
#print axioms BerggrenZeta.InducedJumpMap.deriv_gC_le
#print axioms BerggrenZeta.InducedJumpMap.gA_mem_Icc
#print axioms BerggrenZeta.InducedJumpMap.gC_mem_Icc
#print axioms BerggrenZeta.InducedJumpMap.deriv_gA_one_sharp
#print axioms BerggrenZeta.InducedJumpMap.deriv_gC_one_sharp

-- Round 29: general-k E8 zonal harmonic tower and degree-12 shell witness
#print axioms BerggrenZeta.E8HarmonicTower.c_recurrence
#print axioms BerggrenZeta.E8HarmonicTower.c_recurrence_directive
#print axioms BerggrenZeta.E8HarmonicTower.eval_Zpoly
#print axioms BerggrenZeta.E8HarmonicTower.laplacianPoly_Zpoly
#print axioms BerggrenZeta.E8HarmonicTower.eval_laplacianPoly_Zpoly
#print axioms BerggrenZeta.E8HarmonicTower.C12_eq_sum
#print axioms BerggrenZeta.E8HarmonicTower.E8RootShell_grouped_counts
#print axioms BerggrenZeta.E8HarmonicTower.shellSum12_eq
#print axioms BerggrenZeta.E8HarmonicTower.e8_shell_P12_ne_zero

-- Round 30: D=-71 finite dihedral class-character model
#print axioms BerggrenZeta.DihedralForestD71.Q2p_eq_Q2m_neg_y
#print axioms BerggrenZeta.DihedralForestD71.Q3p_eq_Q3m_neg_y
#print axioms BerggrenZeta.DihedralForestD71.Q4p_eq_Q4m_neg_y
#print axioms BerggrenZeta.DihedralForestD71.repCount_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD71.repCount_Q3p_eq_Q3m
#print axioms BerggrenZeta.DihedralForestD71.repCount_Q4p_eq_Q4m
#print axioms BerggrenZeta.DihedralForestD71.primRepCount_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD71.primRepCount_Q3p_eq_Q3m
#print axioms BerggrenZeta.DihedralForestD71.primRepCount_Q4p_eq_Q4m
#print axioms BerggrenZeta.DihedralForestD71.formalZ_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD71.formalZ_Q3p_eq_Q3m
#print axioms BerggrenZeta.DihedralForestD71.formalZ_Q4p_eq_Q4m
#print axioms BerggrenZeta.DihedralForestD71.primFormalZ_Q2p_eq_Q2m
#print axioms BerggrenZeta.DihedralForestD71.primFormalZ_Q3p_eq_Q3m
#print axioms BerggrenZeta.DihedralForestD71.primFormalZ_Q4p_eq_Q4m
#print axioms BerggrenZeta.DihedralForestD71.zeta7_isPrimitiveRoot
#print axioms BerggrenZeta.DihedralForestD71.zeta7_pow_sum_zero
#print axioms BerggrenZeta.DihedralForestD71.cos_sum_zero
#print axioms BerggrenZeta.DihedralForestD71.heptagonal_cancellation_general
#print axioms BerggrenZeta.DihedralForestD71.heptagonal_cancellation_1
#print axioms BerggrenZeta.DihedralForestD71.heptagonal_cancellation_2
#print axioms BerggrenZeta.DihedralForestD71.heptagonal_cancellation_3
#print axioms BerggrenZeta.DihedralForestD71.heptagonal_cancellation_all
#print axioms BerggrenZeta.DihedralForestD71.heptagonalCombination_diagonal_zero
#print axioms BerggrenZeta.DihedralForestD71.seventh_root_pow_seven
#print axioms BerggrenZeta.DihedralForestD71.chi7_sum_zero
#print axioms BerggrenZeta.DihedralForestD71.chi7_sq_sum_zero
#print axioms BerggrenZeta.DihedralForestD71.chi7_pow_seven
#print axioms BerggrenZeta.DihedralForestD71.symmetricCharacterCombination_diagonal_zero
