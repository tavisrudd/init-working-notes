import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.LinearAlgebra.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Vandermonde
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.MeasureTheory.Integral.Pi
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Order.Interval.Finset.Fin
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.Tactic

/-!
# Intersection Matrices and Period Determinants for Hyperelliptic M-Curves

The inputs are abstract matrices and weighted interval moments. The results give algebraic
and analytic implications for hyperelliptic M-curves when geometric intersection numbers
and periods have these forms. The identification of those data with cycles and integrals
on a curve lies outside the statements here.

1. **Unimodular lower-triangular intersection matrix**
   (`det_lowerBidiag_pm_one`, `det_symplectic_intersection_one`):
   Any `g × g` lower-triangular integer matrix `I_ac` with diagonal entries in `{±1}` has
   `det I_ac ∈ {±1}`, and the associated `2g × 2g` symplectic intersection matrix
   `[[0, I_ac], [-I_acᵀ, 0]]` has exact determinant `+1`.

2. **Exact row-differencing reduction of the density coefficient matrix**
   (`det_densityMatrix_eq`):
   For any `g × g` half-oval period matrix `Π`, the density coefficient matrix
   `M_{r, k} = (g / π) (-1)^k C(g - 1, k) ∑_{j ≤ r} (-1)^j Π_{j, g - 1 - k}`
   satisfies
   `det M = (-1)^{g(g-1)/2} · (g^g · ∏_{k=0}^{g-1} C(g - 1, k) / π^g) · det Π`.

3. **Andréief–Vandermonde strict positivity**
   (`andreief_vandermonde_pos`, `det_densityMatrix_pos`):
   For nonempty open intervals `(a_i, b_i)` ordered by `b_j ≤ a_i` for `i < j`
   and weights `w_r` continuous on `[a_r, b_r]` and positive on the interior, the half-oval
   moment matrix `Π_{r, k} = ∫_{a_r}^{b_r} x^k w_r(x) dx` satisfies
   `(-1)^{g(g-1)/2} det Π > 0`. Combining this with the row-differencing reduction yields
   `det M > 0` for every genus `g ≥ 1`.
-/

namespace TavisRudd.Papers.InitWorkingNotes.MCurvePeriodDeterminant

open scoped BigOperators
open Matrix MeasureTheory

section IntersectionUnimodularity

/-- Any `g × g` lower-triangular integer matrix whose diagonal entries lie in `{1, -1}` has
determinant `1` or `-1`. -/
theorem det_lowerBidiag_pm_one {g : ℕ} (I : Matrix (Fin g) (Fin g) ℤ)
    (hlow : ∀ i j : Fin g, i < j → I i j = 0)
    (hdiag : ∀ i : Fin g, I i i = 1 ∨ I i i = -1) :
    I.det = 1 ∨ I.det = -1 := by
  have htri : I.BlockTriangular OrderDual.toDual := by
    intro i j hij
    exact hlow i j hij
  rw [Matrix.det_of_lowerTriangular I htri]
  have hsq : (∏ i : Fin g, I i i) ^ 2 = 1 := by
    rw [← Finset.prod_pow]
    refine Finset.prod_eq_one fun i _ => ?_
    rcases hdiag i with h | h <;> simp [h]
  have hfac : (∏ i : Fin g, I i i - 1) * (∏ i : Fin g, I i i + 1) = 0 := by
    linear_combination hsq
  rcases mul_eq_zero.mp hfac with h1 | h2
  · left; linarith
  · right; linarith

private lemma det_stdSymplectic (g : ℕ) :
    (Matrix.fromBlocks (0 : Matrix (Fin g) (Fin g) ℤ) (1 : Matrix (Fin g) (Fin g) ℤ)
      (-1 : Matrix (Fin g) (Fin g) ℤ) (0 : Matrix (Fin g) (Fin g) ℤ)).det = 1 := by
  let U : Matrix (Fin g ⊕ Fin g) (Fin g ⊕ Fin g) ℤ := Matrix.fromBlocks 1 1 0 1
  let L : Matrix (Fin g ⊕ Fin g) (Fin g ⊕ Fin g) ℤ := Matrix.fromBlocks 1 0 (-1) 1
  have hfac :
      Matrix.fromBlocks (0 : Matrix (Fin g) (Fin g) ℤ) 1 (-1) 0 = U * L * U := by
    simp only [U, L, Matrix.fromBlocks_multiply]
    ext (i | i) (j | j) <;> simp
  rw [hfac, Matrix.det_mul, Matrix.det_mul]
  have hU : U.det = 1 := by
    dsimp only [U]
    rw [Matrix.det_fromBlocks_zero₂₁, Matrix.det_one, mul_one]
  have hL : L.det = 1 := by
    dsimp only [L]
    rw [Matrix.det_fromBlocks_zero₁₂, Matrix.det_one, mul_one]
  rw [hU, hL]
  ring

/-- The `2g × 2g` symplectic intersection matrix `[[0, I], [-Iᵀ, 0]]` associated to any
unimodular `g × g` lower-triangular integer matrix `I` with diagonal entries in `{±1}` has
exact determinant `+1`. -/
theorem det_symplectic_intersection_one {g : ℕ} (I : Matrix (Fin g) (Fin g) ℤ)
    (hlow : ∀ i j : Fin g, i < j → I i j = 0)
    (hdiag : ∀ i : Fin g, I i i = 1 ∨ I i i = -1) :
    (Matrix.fromBlocks (0 : Matrix (Fin g) (Fin g) ℤ) I (-Iᵀ) 0).det = 1 := by
  have hfac :
      Matrix.fromBlocks (0 : Matrix (Fin g) (Fin g) ℤ) I (-Iᵀ) 0 =
        Matrix.fromBlocks (0 : Matrix (Fin g) (Fin g) ℤ) 1 (-1) 0 *
          Matrix.fromBlocks Iᵀ 0 0 I := by
    simp [Matrix.fromBlocks_multiply]
  rw [hfac, Matrix.det_mul, det_stdSymplectic, one_mul, Matrix.det_fromBlocks_zero₂₁,
    Matrix.det_transpose]
  rcases det_lowerBidiag_pm_one I hlow hdiag with h | h <;> simp [h]

end IntersectionUnimodularity

section DensityMatrixReduction

/-- The `g × g` alternating-interval polynomial density coefficient matrix built from a
`g × g` half-oval period matrix `Π`:
`M_{r, k} = (g / π) (-1)^k C(g - 1, k) ∑_{j ≤ r} (-1)^j Π_{j, g - 1 - k}`. -/
noncomputable def densityMatrix {g : ℕ} (periods : Matrix (Fin g) (Fin g) ℝ) :
    Matrix (Fin g) (Fin g) ℝ :=
  Matrix.of fun r k =>
    ((g : ℝ) / Real.pi) * (-1 : ℝ) ^ k.val * (Nat.choose (g - 1) k.val : ℝ) *
      ∑ j ∈ Finset.Iic r, (-1 : ℝ) ^ j.val * periods j (Fin.rev k)

private def rowDiffMatrix (g : ℕ) : Matrix (Fin g) (Fin g) ℝ :=
  Matrix.of fun r j =>
    if r = j then 1 else if j.val + 1 = r.val then -1 else 0

private lemma det_rowDiffMatrix (g : ℕ) : (rowDiffMatrix g).det = 1 := by
  have hlow : ∀ i j : Fin g, i < j → rowDiffMatrix g i j = 0 := by
    intro i j hij
    unfold rowDiffMatrix
    have hne : i ≠ j := ne_of_lt hij
    have hne2 : j.val + 1 ≠ i.val := by
      have : i.val < j.val := hij
      omega
    simp [hne, hne2]
  rw [Matrix.det_of_lowerTriangular _ hlow]
  refine Finset.prod_eq_one fun i _ => ?_
  simp [rowDiffMatrix]

private lemma rowDiffMatrix_mul_densityMatrix {g : ℕ} (periods : Matrix (Fin g) (Fin g) ℝ) :
    rowDiffMatrix g * densityMatrix periods =
      Matrix.of fun r k =>
        ((g : ℝ) / Real.pi) * (-1 : ℝ) ^ r.val *
          ((-1 : ℝ) ^ k.val * (Nat.choose (g - 1) k.val : ℝ)) * periods r (Fin.rev k) := by
  ext r k
  rw [Matrix.mul_apply]
  unfold rowDiffMatrix densityMatrix
  simp only [Matrix.of_apply]
  by_cases hr0 : r.val = 0
  · have hsum : ∑ x : Fin g, (if r = x then (1 : ℝ) else if x.val + 1 = r.val then -1 else 0) *
        (((g : ℝ) / Real.pi) * (-1 : ℝ) ^ k.val * (Nat.choose (g - 1) k.val : ℝ) *
          ∑ j ∈ Finset.Iic x, (-1 : ℝ) ^ j.val * periods j (Fin.rev k)) =
        (((g : ℝ) / Real.pi) * (-1 : ℝ) ^ k.val * (Nat.choose (g - 1) k.val : ℝ) *
          ∑ j ∈ Finset.Iic r, (-1 : ℝ) ^ j.val * periods j (Fin.rev k)) := by
      rw [Finset.sum_eq_single r]
      · simp
      · intro x _ hxr
        have hne1 : r ≠ x := hxr.symm
        have hne2 : x.val + 1 ≠ r.val := by omega
        simp [hne1, hne2]
      · intro h; exact (h (Finset.mem_univ r)).elim
    rw [hsum]
    have hIic : Finset.Iic r = {r} := by
      ext j
      simp only [Finset.mem_Iic, Finset.mem_singleton, Fin.le_def, Fin.ext_iff]
      omega
    rw [hIic, Finset.sum_singleton]
    ring
  · let rPrev : Fin g := ⟨r.val - 1, by omega⟩
    have hrPrev_ne : rPrev ≠ r := by
      intro h
      have := congrArg Fin.val h
      dsimp only [rPrev] at this
      omega
    have hsum : ∑ x : Fin g, (if r = x then (1 : ℝ) else if x.val + 1 = r.val then -1 else 0) *
        (((g : ℝ) / Real.pi) * (-1 : ℝ) ^ k.val * (Nat.choose (g - 1) k.val : ℝ) *
          ∑ j ∈ Finset.Iic x, (-1 : ℝ) ^ j.val * periods j (Fin.rev k)) =
        (((g : ℝ) / Real.pi) * (-1 : ℝ) ^ k.val * (Nat.choose (g - 1) k.val : ℝ) *
          ∑ j ∈ Finset.Iic r, (-1 : ℝ) ^ j.val * periods j (Fin.rev k)) -
        (((g : ℝ) / Real.pi) * (-1 : ℝ) ^ k.val * (Nat.choose (g - 1) k.val : ℝ) *
          ∑ j ∈ Finset.Iic rPrev, (-1 : ℝ) ^ j.val * periods j (Fin.rev k)) := by
      rw [Finset.sum_eq_add r rPrev hrPrev_ne.symm]
      · have h1 : rPrev.val + 1 = r.val := by dsimp [rPrev]; omega
        simp [hrPrev_ne.symm, h1]; ring
      · rintro x _ ⟨hxr, hxrP⟩
        have hne2 : x.val + 1 ≠ r.val := by
          intro heq
          apply hxrP
          ext; dsimp [rPrev]; omega
        simp [Ne.symm hxr, hne2]
      · intro h; exact (h (Finset.mem_univ r)).elim
      · intro h; exact (h (Finset.mem_univ rPrev)).elim
    rw [hsum]
    have hsplit : Finset.Iic r = insert r (Finset.Iic rPrev) := by
      ext j
      simp only [Finset.mem_Iic, Finset.mem_insert, Fin.le_def, Fin.ext_iff]
      dsimp only [rPrev]
      omega
    have hr_not_mem : r ∉ Finset.Iic rPrev := by
      simp only [Finset.mem_Iic, Fin.le_def]
      dsimp only [rPrev]
      omega
    rw [hsplit, Finset.sum_insert hr_not_mem]
    ring

private lemma sum_fin_val (g : ℕ) :
    ∑ i : Fin g, i.val = g * (g - 1) / 2 := by
  exact (Finset.sum_range (n := g) (fun i => i)).symm.trans (Finset.sum_range_id g)

private lemma sum_card_Ioi (g : ℕ) :
    ∑ i : Fin g, (Finset.Ioi i).card = g * (g - 1) / 2 := by
  calc
    _ = ∑ i : Fin g, (Fin.revPerm i).val := by
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [Fin.card_Ioi, Fin.revPerm_apply]
      simp only [Fin.rev]; omega
    _ = ∑ i : Fin g, i.val :=
      Equiv.sum_comp (Fin.revPerm : Equiv.Perm (Fin g)) (fun i => i.val)
    _ = _ := sum_fin_val g

private lemma signed_vandermonde {g : ℕ} (x : Fin g → ℝ) :
    (-1 : ℝ) ^ (g * (g - 1) / 2) * (Matrix.vandermonde x).det =
      ∏ i : Fin g, ∏ j ∈ Finset.Ioi i, (x i - x j) := by
  have hrow (i : Fin g) :
      (∏ j ∈ Finset.Ioi i, (x i - x j)) =
        (-1 : ℝ) ^ (Finset.Ioi i).card * ∏ j ∈ Finset.Ioi i, (x j - x i) := by
    rw [← Finset.prod_const, ← Finset.prod_mul_distrib]
    exact Finset.prod_congr rfl fun j _ => by ring
  simp_rw [hrow]
  rw [Finset.prod_mul_distrib, Finset.prod_pow_eq_pow_sum, sum_card_Ioi,
    Matrix.det_vandermonde]

-- Reversing equally spaced nodes negates every Vandermonde difference.
private lemma sign_revPerm (g : ℕ) :
    ((Equiv.Perm.sign (Fin.revPerm : Equiv.Perm (Fin g)) : ℤ) : ℝ) =
      (-1 : ℝ) ^ (g * (g - 1) / 2) := by
  let v : Fin g → ℝ := fun i => (i.val : ℝ)
  have hinj : Function.Injective v := by
    intro i j h
    apply Fin.ext
    dsimp only [v] at h
    exact_mod_cast h
  have hconst (i : Fin g) : v (Fin.rev i) + v i = ((g - 1 : ℕ) : ℝ) := by
    dsimp only [v]
    rw [← Nat.cast_add]
    congr 1
    simp only [Fin.rev]; omega
  apply mul_right_cancel₀ (Matrix.det_vandermonde_ne_zero_iff.mpr hinj)
  have hsub : (Matrix.vandermonde v).submatrix Fin.revPerm id =
      Matrix.vandermonde (v ∘ Fin.revPerm) := by
    ext i j
    rfl
  rw [← Matrix.det_permute, hsub, signed_vandermonde, Matrix.det_vandermonde]
  refine Finset.prod_congr rfl fun i _ => Finset.prod_congr rfl fun j _ => ?_
  change v (Fin.rev j) - v (Fin.rev i) = v i - v j
  rw [sub_eq_sub_iff_add_eq_add, hconst, add_comm (v i), hconst]

/-- For any real square matrix `periods` of size `g`, row differencing gives
`det (densityMatrix periods) = (-1)^{g(g-1)/2} · (g^g · ∏_{k=0}^{g-1} C(g - 1, k) / π^g) · det periods`. -/
theorem det_densityMatrix_eq {g : ℕ} (periods : Matrix (Fin g) (Fin g) ℝ) :
    (densityMatrix periods).det =
      (-1 : ℝ) ^ (g * (g - 1) / 2) *
        (((g : ℝ) ^ g * ∏ k : Fin g, (Nat.choose (g - 1) k.val : ℝ)) / Real.pi ^ g) *
        periods.det := by
  have h1 : (densityMatrix periods).det = (rowDiffMatrix g * densityMatrix periods).det := by
    rw [Matrix.det_mul, det_rowDiffMatrix, one_mul]
  rw [h1, rowDiffMatrix_mul_densityMatrix]
  let rowS : Fin g → ℝ := fun r => ((g : ℝ) / Real.pi) * (-1 : ℝ) ^ r.val
  let colS : Fin g → ℝ := fun k => (-1 : ℝ) ^ k.val * (Nat.choose (g - 1) k.val : ℝ)
  have hfac :
      (Matrix.of fun r k : Fin g =>
          ((g : ℝ) / Real.pi) * (-1 : ℝ) ^ r.val *
            ((-1 : ℝ) ^ k.val * (Nat.choose (g - 1) k.val : ℝ)) * periods r (Fin.rev k)) =
        Matrix.diagonal rowS * periods.submatrix id Fin.revPerm * Matrix.diagonal colS := by
    ext r k
    simp [Matrix.diagonal_mul, Matrix.mul_diagonal, rowS, colS]
    ring
  rw [hfac, Matrix.det_mul, Matrix.det_mul, Matrix.det_diagonal, Matrix.det_diagonal]
  have hperm : (periods.submatrix id Fin.revPerm).det =
      ((Equiv.Perm.sign (Fin.revPerm : Equiv.Perm (Fin g)) : ℤ) : ℝ) * periods.det := by
    exact Matrix.det_permute' Fin.revPerm periods
  rw [hperm, sign_revPerm]
  have hrow_prod : (∏ r : Fin g, rowS r) =
      ((g : ℝ) ^ g / Real.pi ^ g) * (-1 : ℝ) ^ (g * (g - 1) / 2) := by
    simp only [rowS, Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ,
      Fintype.card_fin, div_pow, Finset.prod_pow_eq_pow_sum, sum_fin_val]
  have hcol_prod : (∏ k : Fin g, colS k) =
      (-1 : ℝ) ^ (g * (g - 1) / 2) * ∏ k : Fin g, (Nat.choose (g - 1) k.val : ℝ) := by
    simp only [colS, Finset.prod_mul_distrib, Finset.prod_pow_eq_pow_sum, sum_fin_val]
  rw [hrow_prod, hcol_prod]
  have hsq : (-1 : ℝ) ^ (g * (g - 1) / 2) * (-1 : ℝ) ^ (g * (g - 1) / 2) = 1 := by
    rw [← mul_pow]
    norm_num
  calc ((g : ℝ) ^ g / Real.pi ^ g) * (-1 : ℝ) ^ (g * (g - 1) / 2) *
          ((-1 : ℝ) ^ (g * (g - 1) / 2) * periods.det) *
          ((-1 : ℝ) ^ (g * (g - 1) / 2) * ∏ k : Fin g, (Nat.choose (g - 1) k.val : ℝ))
      = ((-1 : ℝ) ^ (g * (g - 1) / 2) * (-1 : ℝ) ^ (g * (g - 1) / 2)) *
          (-1 : ℝ) ^ (g * (g - 1) / 2) *
          (((g : ℝ) ^ g * ∏ k : Fin g, (Nat.choose (g - 1) k.val : ℝ)) / Real.pi ^ g) * periods.det := by
        ring
    _ = (-1 : ℝ) ^ (g * (g - 1) / 2) *
          (((g : ℝ) ^ g * ∏ k : Fin g, (Nat.choose (g - 1) k.val : ℝ)) / Real.pi ^ g) * periods.det := by
        rw [hsq, one_mul]

end DensityMatrixReduction

section AndreiefVandermonde

/-- The `g × g` half-oval moment matrix `Π_{i, j} = ∫_{a_i}^{b_i} x^j w_i(x) dx`. -/
noncomputable def periodMatrix {g : ℕ} (a b : Fin g → ℝ) (w : Fin g → ℝ → ℝ) :
    Matrix (Fin g) (Fin g) ℝ :=
  Matrix.of fun i j => ∫ x in a i..b i, x ^ j.val * w i x

/-- **Andréief–Vandermonde Strict Positivity Theorem:**
Let `(a_0, b_0), …, (a_{g-1}, b_{g-1})` be nonempty bounded open intervals in strictly
decreasing order (`b_j ≤ a_i` whenever `i < j`), and let `w_i : ℝ → ℝ` be continuous on
`[a_i, b_i]` and strictly positive on `(a_i, b_i)`. Then the moment matrix
`Π_{i, j} = ∫_{a_i}^{b_i} x^j w_i(x) dx` satisfies `(-1)^{g(g-1)/2} det Π > 0`. -/
theorem andreief_vandermonde_pos {g : ℕ} (a b : Fin g → ℝ) (w : Fin g → ℝ → ℝ)
    (hab : ∀ i, a i < b i)
    (hord : ∀ i j : Fin g, i < j → b j ≤ a i)
    (hw_cont : ∀ i, ContinuousOn (w i) (Set.Icc (a i) (b i)))
    (hw_pos : ∀ i x, x ∈ Set.Ioo (a i) (b i) → 0 < w i x) :
    0 < (-1 : ℝ) ^ (g * (g - 1) / 2) * (periodMatrix a b w).det := by
  let μ : Fin g → Measure ℝ := fun i => volume.restrict (Set.Ioo (a i) (b i))
  haveI : ∀ i, IsFiniteMeasure (μ i) := fun i => by
    dsimp only [μ]
    exact ⟨by rw [Measure.restrict_apply_univ, Real.volume_Ioo]; exact ENNReal.ofReal_lt_top⟩
  let P : Measure (Fin g → ℝ) := Measure.pi μ
  -- Each factor `x ↦ x^k * w_i(x)` is integrable on `μ i`.
  have hfac_int : ∀ (i : Fin g) (k : ℕ), Integrable (fun x => x ^ k * w i x) (μ i) := by
    intro i k
    have hcont : ContinuousOn (fun x => x ^ k * w i x) (Set.Icc (a i) (b i)) :=
      (continuous_pow k).continuousOn.mul (hw_cont i)
    exact (hcont.integrableOn_Icc).mono_set Set.Ioo_subset_Icc_self
  -- Convert interval integrals to `μ i` integrals.
  have hentry : ∀ i j : Fin g,
      periodMatrix a b w i j = ∫ x, x ^ j.val * w i x ∂(μ i) := by
    intro i j
    unfold periodMatrix
    rw [Matrix.of_apply, intervalIntegral.integral_of_le (hab i).le,
      MeasureTheory.integral_Ioc_eq_integral_Ioo]
  -- Expanding the transposes assigns one integration variable to each row.
  let f : Equiv.Perm (Fin g) → Fin g → ℝ → ℝ :=
    fun σ i t => t ^ (σ i).val * w i t
  let term : Equiv.Perm (Fin g) → (Fin g → ℝ) → ℝ :=
    fun σ x => ((Equiv.Perm.sign σ : ℤ) : ℝ) * ∏ i, f σ i (x i)
  have hterm : ∀ σ, Integrable (term σ) P := by
    intro σ
    exact (Integrable.fintype_prod (μ := μ) (f := f σ)
      (fun i => hfac_int i (σ i).val)).const_mul ((Equiv.Perm.sign σ : ℤ) : ℝ)
  let F : (Fin g → ℝ) → ℝ := fun x =>
    (Matrix.vandermonde x).det * ∏ i : Fin g, w i (x i)
  have hexp : ∀ x, F x = ∑ σ, term σ x := by
    intro x
    dsimp only [F, term, f]
    rw [← Matrix.det_transpose (Matrix.vandermonde x), Matrix.det_apply', Finset.sum_mul]
    simp only [Matrix.transpose_apply, Matrix.vandermonde_apply, Finset.prod_mul_distrib,
      mul_assoc]
  have hF_int : Integrable F P := by
    rw [funext hexp]
    exact integrable_finsetSum _ fun σ _ => hterm σ
  have hdet_int : (periodMatrix a b w).det = ∫ x, F x ∂P := by
    rw [← Matrix.det_transpose (periodMatrix a b w), Matrix.det_apply']
    simp_rw [hexp]
    rw [integral_finsetSum _ (fun σ _ => hterm σ)]
    refine Finset.sum_congr rfl fun σ _ => ?_
    dsimp only [term, P]
    rw [integral_const_mul, integral_fintype_prod_eq_prod (μ := μ) (f σ)]
    simp only [Matrix.transpose_apply, hentry, f]
  let c : ℝ := (-1 : ℝ) ^ (g * (g - 1) / 2)
  rw [hdet_int, ← MeasureTheory.integral_const_mul]
  let box : Set (Fin g → ℝ) := Set.pi Set.univ (fun i => Set.Ioo (a i) (b i))
  have hbox_meas : MeasurableSet box :=
    MeasurableSet.univ_pi fun i => measurableSet_Ioo
  have hP_box_compl : P boxᶜ = 0 := by
    have h1 : P = (Measure.pi fun _ : Fin g => volume).restrict box :=
      (Measure.restrict_pi_pi (fun _ : Fin g => (volume : Measure ℝ))
        (fun i => Set.Ioo (a i) (b i))).symm
    rw [h1, Measure.restrict_apply hbox_meas.compl, Set.compl_inter_self, measure_empty]
  have hF_pos_box : ∀ x ∈ box, 0 < c * F x := by
    intro x hx
    dsimp only [F, c]
    rw [← mul_assoc, signed_vandermonde x]
    refine mul_pos ?_ ?_
    · refine Finset.prod_pos fun i _ => Finset.prod_pos fun j hj => ?_
      have hij : i < j := Finset.mem_Ioi.mp hj
      have hxi : x i ∈ Set.Ioo (a i) (b i) := hx i (Set.mem_univ i)
      have hxj : x j ∈ Set.Ioo (a j) (b j) := hx j (Set.mem_univ j)
      exact sub_pos.mpr (hxj.2.trans_le ((hord i j hij).trans hxi.1.le))
    · exact Finset.prod_pos fun i _ => hw_pos i (x i) (hx i (Set.mem_univ i))
  have hF_ae_pos : ∀ᵐ x ∂P, 0 < c * F x := by
    rw [ae_iff]
    refine measure_mono_null (fun x hx => ?_) hP_box_compl
    exact fun hbox => hx (hF_pos_box x hbox)
  have hP_pos : 0 < P Set.univ := by
    dsimp only [P]
    rw [Measure.pi_univ, pos_iff_ne_zero, Finset.prod_ne_zero_iff]
    intro i _
    dsimp only [μ]
    rw [Measure.restrict_apply_univ, Real.volume_Ioo]
    exact (ENNReal.ofReal_pos.mpr (sub_pos.mpr (hab i))).ne'
  have hbox_pos : 0 < P box := by
    have hle := measure_union_le (μ := P) box boxᶜ
    rw [Set.union_compl_self, hP_box_compl, add_zero] at hle
    exact hP_pos.trans_le hle
  refine (MeasureTheory.integral_pos_iff_support_of_nonneg_ae
    (f := fun x => c * F x) (hF_ae_pos.mono fun _ hx => hx.le) (hF_int.const_mul c)).mpr ?_
  exact hbox_pos.trans_le (measure_mono fun x hx => (hF_pos_box x hx).ne')

/-- For `g ≥ 1`, take nonempty intervals `(a_i, b_i)` with `b_j ≤ a_i` whenever `i < j`.
If each weight `w_i` is continuous on the closed interval and strictly positive in its
interior, the alternating-interval density coefficient matrix
`densityMatrix (periodMatrix a b w)` has strictly positive determinant. -/
theorem det_densityMatrix_pos {g : ℕ} (hg : 1 ≤ g)
    (a b : Fin g → ℝ) (w : Fin g → ℝ → ℝ)
    (hab : ∀ i, a i < b i)
    (hord : ∀ i j : Fin g, i < j → b j ≤ a i)
    (hw_cont : ∀ i, ContinuousOn (w i) (Set.Icc (a i) (b i)))
    (hw_pos : ∀ i x, x ∈ Set.Ioo (a i) (b i) → 0 < w i x) :
    0 < (densityMatrix (periodMatrix a b w)).det := by
  rw [det_densityMatrix_eq]
  have hpi : 0 < Real.pi ^ g := pow_pos Real.pi_pos g
  have hgg : 0 < (g : ℝ) ^ g := pow_pos (Nat.cast_pos.mpr hg) g
  have hbin : 0 < ∏ k : Fin g, (Nat.choose (g - 1) k.val : ℝ) := by
    refine Finset.prod_pos fun k _ => ?_
    exact Nat.cast_pos.mpr (Nat.choose_pos (by omega))
  have hcoeff : 0 < ((g : ℝ) ^ g * ∏ k : Fin g, (Nat.choose (g - 1) k.val : ℝ)) / Real.pi ^ g :=
    div_pos (mul_pos hgg hbin) hpi
  have hdet := andreief_vandermonde_pos a b w hab hord hw_cont hw_pos
  have hre :
      (-1 : ℝ) ^ (g * (g - 1) / 2) *
          (((g : ℝ) ^ g * ∏ k : Fin g, (Nat.choose (g - 1) k.val : ℝ)) / Real.pi ^ g) *
          (periodMatrix a b w).det =
        (((g : ℝ) ^ g * ∏ k : Fin g, (Nat.choose (g - 1) k.val : ℝ)) / Real.pi ^ g) *
          ((-1 : ℝ) ^ (g * (g - 1) / 2) * (periodMatrix a b w).det) := by ring
  rw [hre]
  exact mul_pos hcoeff hdet

end AndreiefVandermonde

end TavisRudd.Papers.InitWorkingNotes.MCurvePeriodDeterminant
