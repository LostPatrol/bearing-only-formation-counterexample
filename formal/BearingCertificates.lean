/- Machine-checked algebra and the interval-to-equilibrium bridge for the SCL manuscript. -/

import Mathlib

open Filter Set Matrix
open scoped Matrix NNReal Topology

namespace BearingCertificates

noncomputable section

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The added sensing arc acts through the outer product of its injection and return vectors. -/
def addedArc (J : Matrix ι ι ℝ) (b c : ι → ℝ) (gain : ℝ) : Matrix ι ι ℝ :=
  J + gain • Matrix.vecMulVec b c

/-- Evaluate the actual characteristic polynomial of the rank-one updated Jacobian. -/
theorem charpoly_addedArc (J : Matrix ι ι ℝ) (b c : ι → ℝ) (gain z : ℝ)
    (h : IsUnit (Matrix.scalar ι z - J).det) :
    (addedArc J b c gain).charpoly.eval z =
      (Matrix.scalar ι z - J).det *
        (1 - gain * (c ⬝ᵥ ((Matrix.scalar ι z - J)⁻¹ *ᵥ b))) := by
  let A := Matrix.scalar ι z - J
  let u : ι → ℝ := (-gain) • b
  have hupdate : Matrix.scalar ι z - addedArc J b c gain =
      A + Matrix.replicateCol (Fin 1) u * Matrix.replicateRow (Fin 1) c := by
    ext i j
    simp [A, u, addedArc, Matrix.mul_apply, Matrix.vecMulVec]
    ring
  have hunit : IsUnit A.det := h
  rw [Matrix.eval_charpoly, hupdate,
    Matrix.det_add_mul (Matrix.replicateCol (Fin 1) u) (Matrix.replicateRow (Fin 1) c) hunit]
  have hcolumn : A⁻¹ * Matrix.replicateCol (Fin 1) u =
      Matrix.replicateCol (Fin 1) (A⁻¹ *ᵥ u) := by
    ext i j
    simp [Matrix.mul_apply, Matrix.mulVec, dotProduct]
  rw [Matrix.mul_assoc, hcolumn, Matrix.det_fin_one, Matrix.add_apply,
    Matrix.one_apply_eq, Matrix.replicateRow_mul_replicateCol_apply]
  change A.det * (1 + c ⬝ᵥ (A⁻¹ *ᵥ ((-gain) • b))) =
    A.det * (1 - gain * (c ⬝ᵥ (A⁻¹ *ᵥ b)))
  rw [Matrix.mulVec_smul, dotProduct_smul]
  simp [smul_eq_mul, sub_eq_add_neg]

/-- A strictly negative constant term forces a positive real characteristic root. -/
theorem positive_root_of_const_neg [Nonempty ι] (J : Matrix ι ι ℝ)
    (hzero : J.charpoly.eval 0 < 0) :
    ∃ z : ℝ, 0 < z ∧ J.charpoly.eval z = 0 := by
  have hdegree : 0 < J.charpoly.degree := by
    rw [Matrix.charpoly_degree_eq_dim]
    exact_mod_cast Fintype.card_pos (α := ι)
  have htop : Tendsto J.charpoly.eval atTop atTop :=
    Polynomial.tendsto_atTop_of_leadingCoeff_nonneg hdegree
      (by rw [J.charpoly_monic.leadingCoeff]; exact zero_le_one)
  have hpos : ∀ᶠ R in atTop, 0 < J.charpoly.eval R :=
    htop.eventually (eventually_gt_atTop 0)
  obtain ⟨R, hR, hvalue⟩ := ((eventually_gt_atTop (0 : ℝ)).and hpos).exists
  have hmem : (0 : ℝ) ∈ Icc (J.charpoly.eval 0) (J.charpoly.eval R) :=
    ⟨hzero.le, hvalue.le⟩
  obtain ⟨z, hz, hzval⟩ :=
    intermediate_value_Icc hR.le J.charpoly.continuous.continuousOn hmem
  refine ⟨z, lt_of_le_of_ne hz.1 ?_, hzval⟩
  intro heq
  subst z
  exact (ne_of_lt hzero) hzval

/-- The static return crossing gives a positive characteristic root for the added arc. -/
theorem addedArc_positive_root [Nonempty ι] (J : Matrix ι ι ℝ) (b c : ι → ℝ)
    (gain : ℝ) (hJ : 0 < (-J).det)
    (hgain : 1 < gain * (c ⬝ᵥ ((-J)⁻¹ *ᵥ b))) :
    ∃ z : ℝ, 0 < z ∧ (addedArc J b c gain).charpoly.eval z = 0 := by
  apply positive_root_of_const_neg
  have hinv : IsUnit (Matrix.scalar ι (0 : ℝ) - J).det := by
    simpa using isUnit_iff_ne_zero.mpr (ne_of_gt hJ)
  rw [charpoly_addedArc J b c gain 0 hinv]
  simpa using mul_neg_of_pos_of_neg hJ (sub_neg.mpr hgain)

/-- Here r is the positive cubic length of the 31 target edge. -/
def threshold (a r : ℝ) : ℝ := a^2 * (2*a - 3) / (r + 12*a + 6)

/-- The actual two-coordinate Schur complement after eliminating followers 4 and 5. -/
def schur (a r gain : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  let eta := 2 * (a - 1) / (2*a - 3)
  !![-(1/2 + 9/r), -(3*a/r); -(3*a/r) - gain*eta/a, -(a^2/r) + gain*(eta-1)]

/-- The Schur determinant for the complete five-agent geometric family. -/
theorem schur_det_at_gain (a r gain : ℝ) (ha : 3 ≤ a) (hr : 0 < r) :
    (schur a r gain).det = a^2 / (2*r) * (1 - gain / threshold a r) := by
  have ha0 : a ≠ 0 := by linarith
  have hd : 2*a - 3 ≠ 0 := by linarith
  have hs : r + 12*a + 6 ≠ 0 := by linarith
  simp [schur, threshold, Matrix.det_fin_two]
  field_simp [ha0, hd, hs, ne_of_gt hr]
  ring

/-- A supercritical gain makes the anchored Schur determinant strictly negative. -/
theorem schur_det_neg_above (a r gain : ℝ) (ha : 3 ≤ a) (hr : 0 < r)
    (hg : threshold a r < gain) : (schur a r gain).det < 0 := by
  have ha0 : 0 < a := by linarith
  have hd : 0 < 2*a - 3 := by linarith
  have hs : 0 < r + 12*a + 6 := by positivity
  have hthreshold : 0 < threshold a r := by
    unfold threshold
    positivity
  have habove : 1 < gain / threshold a r :=
    (lt_div_iff₀ hthreshold).2 (by simpa using hg)
  rw [schur_det_at_gain a r gain ha hr]
  exact mul_neg_of_pos_of_neg (by positivity) (sub_neg.mpr habove)

/-- The family formula specializes to the exact threshold of the original target. -/
theorem original_threshold :
    threshold 3 (Real.sqrt 18 ^ 3) = 9 / (14 + 18 * Real.sqrt 2) := by
  have h2 : Real.sqrt (2 : ℝ) ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have h18 : Real.sqrt (18 : ℝ) = 3 * Real.sqrt 2 := by
    rw [show (18 : ℝ) = 9 * 2 by norm_num, Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 9)]
    norm_num
  have hcube : (3 * Real.sqrt 2) ^ 3 = 54 * Real.sqrt 2 := by
    calc
      _ = 27 * (Real.sqrt 2) ^ 2 * Real.sqrt 2 := by ring
      _ = _ := by rw [h2]; ring
  have hden : 0 < 14 + 18 * Real.sqrt 2 := by positivity
  have hden' : 0 < 54 * Real.sqrt 2 + 12 * (3 : ℝ) + 6 := by positivity
  rw [threshold, h18, hcube]
  field_simp [ne_of_gt hden, ne_of_gt hden']
  ring

/-- The non-target fixed-point certificate with the rational bounds used for a = 34/5. -/
theorem nonTarget_zero_from_interval
    {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
    (F : E → E) (B : E →L[ℝ] E) (hB : Function.Injective B) (center target : E)
    (htarget : target ∉ Metric.closedBall center (1 / 10^8 : ℝ))
    (hresidual : ‖B (F center)‖ ≤ (1 / 10^10 : ℝ))
    (hdiff : ∀ x ∈ Metric.closedBall center (1 / 10^8 : ℝ),
      DifferentiableAt ℝ (fun x => x - B (F x)) x)
    (hderiv : ∀ x ∈ Metric.closedBall center (1 / 10^8 : ℝ),
      ‖fderiv ℝ (fun x => x - B (F x)) x‖₊ ≤ (1 / 10 : ℝ≥0)) :
    ∃ x ∈ Metric.closedBall center (1 / 10^8 : ℝ), F x = 0 ∧ x ≠ target := by
  let R : ℝ := 1 / 10^8
  let S := Metric.closedBall center R
  let G : E → E := fun x => x - B (F x)
  have hR : 0 ≤ R := by norm_num [R]
  have hc : center ∈ S := Metric.mem_closedBall_self hR
  have hlip : LipschitzOnWith (1/10 : ℝ≥0) G S :=
    (convex_closedBall center R).lipschitzOnWith_of_nnNorm_fderiv_le hdiff hderiv
  have hdist : dist (G center) center ≤ (1 / 10^10 : ℝ) := by
    have heq : G center - center = -(B (F center)) := by
      simp only [G]
      abel
    simpa [dist_eq_norm, heq] using hresidual
  have hmap : MapsTo G S S := by
    intro x hx
    have hxc : dist x center ≤ R := hx
    have hl := (lipschitzOnWith_iff_dist_le_mul.mp hlip) x hx center hc
    have htriangle := dist_triangle (G x) (G center) center
    change dist (G x) center ≤ R
    have hsmall : ((1/10 : ℝ≥0) : ℝ) * R + (1 / 10^10 : ℝ) ≤ R := by
      norm_num [R]
    calc
      dist (G x) center ≤ dist (G x) (G center) + dist (G center) center := htriangle
      _ ≤ ((1/10 : ℝ≥0) : ℝ) * R + (1 / 10^10 : ℝ) :=
        add_le_add (hl.trans (mul_le_mul_of_nonneg_left hxc (by positivity))) hdist
      _ ≤ R := hsmall
  have hcontract : ContractingWith (1/10 : ℝ≥0) (hmap.restrict G S S) := by
    refine ⟨by norm_num, lipschitzWith_iff_dist_le_mul.mpr ?_⟩
    intro x y
    exact (lipschitzOnWith_iff_dist_le_mul.mp hlip) x x.property y y.property
  have hcomplete : IsComplete S := Metric.isClosed_closedBall.isComplete
  obtain ⟨x, hx, hfix, _⟩ := hcontract.exists_fixedPoint' hcomplete hmap hc (edist_ne_top _ _)
  refine ⟨x, hx, ?_, ?_⟩
  · change x - B (F x) = x at hfix
    apply hB
    simpa using sub_eq_self.mp hfix
  · intro heq
    subst x
    exact htarget hx

#print axioms charpoly_addedArc
#print axioms addedArc_positive_root
#print axioms schur_det_at_gain
#print axioms schur_det_neg_above
#print axioms original_threshold
#print axioms nonTarget_zero_from_interval

end

end BearingCertificates
