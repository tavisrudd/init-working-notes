import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.ZMod.Basic
import Mathlib.GroupTheory.Abelianization.Defs
import Mathlib.GroupTheory.Exponent
import Mathlib.GroupTheory.GroupAction.Basic
import Mathlib.GroupTheory.Index
import Mathlib.GroupTheory.SpecificGroups.Cyclic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Block
import Mathlib.Tactic

/-!
# Trace-Kernel Polarizability Obstructions and Cyclic Identities

This module formalizes three algebraic results governing trace-kernel lattices
associated with finite transitive permutation actions:

1. **First-cohomology cyclicity criterion** (`isCyclic_of_pow_augKernel_equiv_augDual`):
   For a finite group `G` acting faithfully and transitively on a nonempty finite set `Ω`,
   let `I_Ω` be the augmentation-kernel `ℤ[G]`-module of zero-sum integer functions on `Ω`
   and `I_Ω*` the quotient of integer functions on `Ω` by constants. The first cohomology
   of the kernel contains an element of order `Fintype.card Ω`. For the dual, the exponent
   of the quotient of `G` by the join of a point stabilizer and the commutator subgroup
   annihilates first cohomology. Consequently, if `(Fin k → I_Ω)` and
   `(Fin k → I_Ω*)` are `G`-equivariantly isomorphic for any `k ≥ 1`, then `G` is cyclic.

2. **Discrete Green function Laplacian identity** (`discreteGreen_laplacian`):
   For every odd integer `n ≥ 3`, the integer-valued function
   `g_n(k) = k (n - k) / 2` on `ZMod n` satisfies the exact discrete Laplacian equation
   `2 (-g_n(k)) - (-g_n(k - 1)) - (-g_n(k + 1)) = n δ_{k,0} - 1`.

3. **Cyclic-four Gram determinant factorization** (`cyclicFour_gram_det_factorization`):
   For any `C₄`-invariant symmetric integer block Gram matrix `G` on `I_{C₄}^k`, a
   change of basis of determinant `2^k` block-diagonalizes `G` into `2 M_r` (where `M_r`
   is a symmetric integer matrix with all diagonal entries even) and a realified complex
   Hermitian block `[[X, Y], [-Y, X]]`, yielding
   `2^k det G = det M_r · det [[X, Y], [-Y, X]]`.
-/

namespace TavisRudd.Papers.InitWorkingNotes.TraceKernelPolarizability

open scoped BigOperators
open Matrix

section DiscreteGreen

/-- For `n : ℕ` and `k : ZMod n`, the discrete Green value `k (n - k) / 2` in `ℤ`.
When `n` is odd, `k.val * (n - k.val)` is always even, so division by `2` is exact. -/
def discreteGreen (n : ℕ) (k : ZMod n) : ℤ :=
  ((k.val : ℤ) * ((n : ℤ) - (k.val : ℤ))) / 2

private lemma two_dvd_mul_sub_of_odd {n : ℕ} (hn : Odd n) (j : ℕ) :
    (2 : ℤ) ∣ (j : ℤ) * ((n : ℤ) - (j : ℤ)) := by
  rcases hn with ⟨m, rfl⟩
  rcases Int.even_or_odd (j : ℤ) with ⟨r, hr⟩ | ⟨r, hr⟩
  · refine ⟨r * ((2 * (m : ℤ) + 1) - (j : ℤ)), ?_⟩
    push_cast
    rw [hr]
    ring
  · refine ⟨(j : ℤ) * ((m : ℤ) - r), ?_⟩
    push_cast
    rw [hr]
    ring

/-- For every odd `n ≥ 3` and `k : ZMod n`, the negated discrete Green function satisfies
`2 (-g_n(k)) - (-g_n(k - 1)) - (-g_n(k + 1)) = n - 1` when `k = 0` and `-1` when `k ≠ 0`. -/
theorem discreteGreen_laplacian {n : ℕ} (hn : Odd n) (hn3 : 3 ≤ n) (k : ZMod n) :
    2 * (-discreteGreen n k) - (-discreteGreen n (k - 1)) - (-discreteGreen n (k + 1)) =
      if k = 0 then (n : ℤ) - 1 else -1 := by
  haveI : NeZero n := ⟨by omega⟩
  have htwo_eq : ∀ x : ZMod n, 2 * discreteGreen n x = (x.val : ℤ) * ((n : ℤ) - (x.val : ℤ)) := by
    intro x
    unfold discreteGreen
    exact Int.mul_ediv_cancel' (two_dvd_mul_sub_of_odd hn x.val)
  suffices h :
      2 * (2 * (-discreteGreen n k) - (-discreteGreen n (k - 1)) - (-discreteGreen n (k + 1))) =
        2 * (if k = 0 then (n : ℤ) - 1 else -1) by
    omega
  have hlin :
      2 * (2 * (-discreteGreen n k) - (-discreteGreen n (k - 1)) - (-discreteGreen n (k + 1))) =
        -2 * (2 * discreteGreen n k) + (2 * discreteGreen n (k - 1)) +
          (2 * discreteGreen n (k + 1)) := by ring
  rw [hlin, htwo_eq k, htwo_eq (k - 1), htwo_eq (k + 1)]
  have hlt : k.val < n := ZMod.val_lt k
  by_cases hk0 : k = 0
  · subst hk0
    have h0 : (0 : ZMod n).val = 0 := ZMod.val_zero
    have h1 : ((1 : ZMod n)).val = 1 := ZMod.val_one'' (by omega)
    have hm1 : ((-1 : ZMod n)).val = n - 1 := by
      cases n with
      | zero => omega
      | succ t => exact ZMod.val_neg_one t
    have hsub : (0 : ZMod n) - 1 = -1 := zero_sub 1
    have hadd : (0 : ZMod n) + 1 = 1 := zero_add 1
    rw [hsub, hadd, h0, h1, hm1]
    simp only [↓reduceIte]
    have hnm1 : ((n - 1 : ℕ) : ℤ) = (n : ℤ) - 1 := by omega
    rw [hnm1]
    ring
  · simp only [hk0, ↓reduceIte]
    have hkpos : 0 < k.val := by
      by_contra h
      push Not at h
      have hz : k.val = 0 := Nat.eq_zero_of_le_zero h
      exact hk0 ((ZMod.val_eq_zero k).mp hz)
    have hprev : (k - 1).val = k.val - 1 := by
      have h1 : (1 : ZMod n).val = 1 := ZMod.val_one'' (by omega)
      have hsub : k.val - (1 : ZMod n).val = k.val - 1 := by rw [h1]
      have hle : (1 : ZMod n).val ≤ k.val := by omega
      have := ZMod.val_sub hle
      omega
    by_cases hlast : k.val = n - 1
    · have hnext : (k + 1).val = 0 := by
        rw [ZMod.val_add, ZMod.val_one'' (by omega), hlast]
        have : n - 1 + 1 = n := by omega
        rw [this, Nat.mod_self]
      rw [hprev, hnext, hlast]
      have h1 : ((n - 1 : ℕ) : ℤ) = (n : ℤ) - 1 := by omega
      have h2 : ((n - 1 - 1 : ℕ) : ℤ) = (n : ℤ) - 2 := by omega
      rw [h1, h2]
      ring
    · have hnext : (k + 1).val = k.val + 1 := by
        rw [ZMod.val_add, ZMod.val_one'' (by omega)]
        exact Nat.mod_eq_of_lt (by omega)
      rw [hprev, hnext]
      have h1 : ((k.val - 1 : ℕ) : ℤ) = (k.val : ℤ) - 1 := by omega
      push_cast
      rw [h1]
      ring

end DiscreteGreen

section CyclicFourGram

/-- The `3k × 3k` symmetric block Gram matrix on `I_{C₄}^k` determined by a symmetric
diagonal block `B₀` and an adjacent block `B₁`, with opposite block
`B₂ = -(B₀ + B₁ + B₁ᵀ)`. -/
def cyclicFourGram {k : ℕ} (B₀ B₁ : Matrix (Fin k) (Fin k) ℤ) :
    Matrix (Fin 3 × Fin k) (Fin 3 × Fin k) ℤ :=
  Matrix.of fun ⟨i, a⟩ ⟨j, b⟩ =>
    let B₂ := -(B₀ + B₁ + B₁ᵀ)
    match i, j with
    | 0, 0 => B₀ a b
    | 0, 1 => B₁ a b
    | 0, 2 => B₂ a b
    | 1, 0 => B₁ b a
    | 1, 1 => B₀ a b
    | 1, 2 => B₁ a b
    | 2, 0 => B₂ a b
    | 2, 1 => B₁ b a
    | 2, 2 => B₀ a b

/-- The `(-1)`-eigenspace integer Gram block `M_r = -(B₁ + B₁ᵀ)` extracted from
`cyclicFourGram B₀ B₁`. -/
def cyclicFourRealBlock {k : ℕ} (B₁ : Matrix (Fin k) (Fin k) ℤ) :
    Matrix (Fin k) (Fin k) ℤ :=
  -(B₁ + B₁ᵀ)

/-- Every diagonal entry of `cyclicFourRealBlock B₁` is an even integer. -/
theorem cyclicFourRealBlock_diag_even {k : ℕ} (B₁ : Matrix (Fin k) (Fin k) ℤ) (a : Fin k) :
    Even (cyclicFourRealBlock B₁ a a) := by
  refine ⟨-B₁ a a, ?_⟩
  simp [cyclicFourRealBlock]

/-- The `2k × 2k` realified Hermitian block `[[2B₀ + B₁ + B₁ᵀ, B₁ - B₁ᵀ], [-(B₁ - B₁ᵀ), 2B₀ + B₁ + B₁ᵀ]]`
on the `(±i)`-eigenspace of `C₄`. -/
def cyclicFourComplexBlock {k : ℕ} (B₀ B₁ : Matrix (Fin k) (Fin k) ℤ) :
    Matrix (Fin 2 × Fin k) (Fin 2 × Fin k) ℤ :=
  Matrix.of fun ⟨i, a⟩ ⟨j, b⟩ =>
    let X := B₀ + B₀ + B₁ + B₁ᵀ
    let Y := B₁ - B₁ᵀ
    match i, j with
    | 0, 0 => X a b
    | 0, 1 => Y a b
    | 1, 0 => (-Y) a b
    | 1, 1 => X a b

private def c4BasisScalar : Matrix (Fin 3) (Fin 3) ℤ :=
  !![1, 1, 0;
     0, 1, 1;
     1, 0, 1]

private def c4Basis (k : ℕ) : Matrix (Fin 3 × Fin k) (Fin 3 × Fin k) ℤ :=
  Matrix.kroneckerMap (· * ·) c4BasisScalar (1 : Matrix (Fin k) (Fin k) ℤ)

private lemma det_c4BasisScalar : c4BasisScalar.det = 2 := by
  decide

private lemma det_c4Basis (k : ℕ) : (c4Basis k).det = 2 ^ k := by
  unfold c4Basis
  rw [Matrix.det_kronecker, det_c4BasisScalar, Matrix.det_one, one_pow, mul_one]
  simp

private def c4BlockDiag {k : ℕ} (B₀ B₁ : Matrix (Fin k) (Fin k) ℤ) :
    Matrix (Fin 3 × Fin k) (Fin 3 × Fin k) ℤ :=
  Matrix.of fun ⟨i, a⟩ ⟨j, b⟩ =>
    match i, j with
    | 0, 0 => ((2 : ℤ) • cyclicFourRealBlock B₁) a b
    | 0, 1 => 0
    | 0, 2 => 0
    | 1, 0 => 0
    | 1, 1 => (B₀ + B₀ + B₁ + B₁ᵀ) a b
    | 1, 2 => (B₁ - B₁ᵀ) a b
    | 2, 0 => 0
    | 2, 1 => (-(B₁ - B₁ᵀ)) a b
    | 2, 2 => (B₀ + B₀ + B₁ + B₁ᵀ) a b

private lemma c4Basis_transpose_mul_gram_mul {k : ℕ}
    (B₀ B₁ : Matrix (Fin k) (Fin k) ℤ) (_hB₀ : B₀.IsSymm) :
    (c4Basis k)ᵀ * cyclicFourGram B₀ B₁ * c4Basis k = c4BlockDiag B₀ B₁ := by
  ext ⟨i, a⟩ ⟨j, b⟩
  simp only [Matrix.mul_apply, Matrix.transpose_apply, c4Basis, Matrix.kroneckerMap_apply,
    Matrix.one_apply, Fintype.sum_prod_type, mul_ite, mul_one, mul_zero,
    Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
  fin_cases i <;> fin_cases j <;>
    simp [Fin.sum_univ_three, c4BasisScalar, cyclicFourGram, c4BlockDiag,
      cyclicFourRealBlock, Matrix.smul_apply] <;> ring

private def fin3SplitEquiv (k : ℕ) : (Fin 3 × Fin k) ≃ (Fin k ⊕ (Fin 2 × Fin k)) where
  toFun
    | ⟨0, a⟩ => Sum.inl a
    | ⟨1, a⟩ => Sum.inr ⟨0, a⟩
    | ⟨2, a⟩ => Sum.inr ⟨1, a⟩
  invFun
    | Sum.inl a => ⟨0, a⟩
    | Sum.inr ⟨0, a⟩ => ⟨1, a⟩
    | Sum.inr ⟨1, a⟩ => ⟨2, a⟩
  left_inv := by
    rintro ⟨i, a⟩
    fin_cases i <;> rfl
  right_inv := by
    rintro (a | ⟨i, a⟩)
    · rfl
    · fin_cases i <;> rfl

private lemma det_c4BlockDiag {k : ℕ} (B₀ B₁ : Matrix (Fin k) (Fin k) ℤ) :
    (c4BlockDiag B₀ B₁).det =
      2 ^ k * (cyclicFourRealBlock B₁).det * (cyclicFourComplexBlock B₀ B₁).det := by
  have hreidx :
      (c4BlockDiag B₀ B₁).det =
        (Matrix.reindex (fin3SplitEquiv k) (fin3SplitEquiv k) (c4BlockDiag B₀ B₁)).det := by
    rw [Matrix.det_reindex_self]
  rw [hreidx]
  have hblock :
      Matrix.reindex (fin3SplitEquiv k) (fin3SplitEquiv k) (c4BlockDiag B₀ B₁) =
        Matrix.fromBlocks ((2 : ℤ) • cyclicFourRealBlock B₁) 0 0 (cyclicFourComplexBlock B₀ B₁) := by
    ext x y
    rcases x with a | ⟨i, a⟩ <;> rcases y with b | ⟨j, b⟩
    · rfl
    · fin_cases j <;> simp [fin3SplitEquiv, c4BlockDiag]
    · fin_cases i <;> simp [fin3SplitEquiv, c4BlockDiag]
    · fin_cases i <;> fin_cases j <;> simp [fin3SplitEquiv, c4BlockDiag, cyclicFourComplexBlock]
  rw [hblock, Matrix.det_fromBlocks_zero₂₁, Matrix.det_smul, Fintype.card_fin]

/-- Exact determinant factorization for any symmetric `C₄`-invariant integer block Gram matrix:
`2^k * det (cyclicFourGram B₀ B₁) = det (cyclicFourRealBlock B₁) * det (cyclicFourComplexBlock B₀ B₁)`.
In particular, since every diagonal entry of `cyclicFourRealBlock B₁` is even, unimodularity
`det (cyclicFourGram B₀ B₁) = 1` forces `cyclicFourRealBlock B₁` to be an even symmetric integer
matrix whose determinant divides `2^k`. -/
theorem cyclicFour_gram_det_factorization {k : ℕ}
    (B₀ B₁ : Matrix (Fin k) (Fin k) ℤ) (hB₀ : B₀.IsSymm) :
    (2 : ℤ) ^ k * (cyclicFourGram B₀ B₁).det =
      (cyclicFourRealBlock B₁).det * (cyclicFourComplexBlock B₀ B₁).det := by
  have h := congrArg Matrix.det (c4Basis_transpose_mul_gram_mul B₀ B₁ hB₀)
  rw [Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose, det_c4Basis, det_c4BlockDiag] at h
  have hpow : (2 : ℤ) ^ k ≠ 0 := pow_ne_zero k (by decide)
  have h1 : (2 : ℤ) ^ k * ((2 : ℤ) ^ k * (cyclicFourGram B₀ B₁).det) =
      (2 : ℤ) ^ k * ((cyclicFourRealBlock B₁).det * (cyclicFourComplexBlock B₀ B₁).det) := by
    linarith
  exact mul_left_cancel₀ hpow h1

end CyclicFourGram

section GroupCohomologyCyclicity

variable {G : Type*} [Group G]

/-- A `1`-cocycle (crossed homomorphism) from a group `G` to an additive `G`-module `M`. -/
structure Cocycle1 (G : Type*) [Group G] (M : Type*) [AddCommGroup M] [DistribMulAction G M] where
  /-- Underlying map `G → M`. -/
  toFun : G → M
  /-- The `1`-cocycle identity `f (g h) = f g + g • f h`. -/
  map_mul' : ∀ g h : G, toFun (g * h) = toFun g + g • toFun h

instance {M : Type*} [AddCommGroup M] [DistribMulAction G M] :
    FunLike (Cocycle1 G M) G M where
  coe := Cocycle1.toFun
  coe_injective f g h := by cases f; cases g; congr

section
variable {M : Type*} [AddCommGroup M] [DistribMulAction G M]

private lemma cocycle_mul (f : Cocycle1 G M) (x y : G) :
    f (x * y) = f x + x • f y := f.map_mul' x y

instance : Zero (Cocycle1 G M) := ⟨⟨fun _ => 0, fun _ _ => by simp⟩⟩
instance : Add (Cocycle1 G M) := ⟨fun f g =>
  ⟨fun x => f x + g x, fun x y => by
    rw [cocycle_mul, cocycle_mul, smul_add]; abel⟩⟩
instance : Neg (Cocycle1 G M) := ⟨fun f =>
  ⟨fun x => -f x, fun x y => by rw [cocycle_mul, smul_neg]; abel⟩⟩
instance : Sub (Cocycle1 G M) := ⟨fun f g =>
  ⟨fun x => f x - g x, fun x y => by
    rw [cocycle_mul, cocycle_mul, smul_sub]; abel⟩⟩
instance : SMul ℕ (Cocycle1 G M) := ⟨fun n f =>
  ⟨fun x => n • f x, fun x y => by
    rw [cocycle_mul, smul_add, smul_comm n x]⟩⟩
instance : SMul ℤ (Cocycle1 G M) := ⟨fun z f =>
  ⟨fun x => z • f x, fun x y => by
    rw [cocycle_mul, smul_add, smul_comm z x]⟩⟩

instance : AddCommGroup (Cocycle1 G M) :=
  DFunLike.coe_injective.addCommGroup _ rfl (fun _ _ => rfl) (fun _ => rfl)
    (fun _ _ => rfl) (fun _ _ => rfl) (fun _ _ => rfl)

end

/-- The `1`-coboundary `g ↦ g • m - m` associated to `m : M`. -/
def coboundary1 {M : Type*} [AddCommGroup M] [DistribMulAction G M] (m : M) : Cocycle1 G M where
  toFun g := g • m - m
  map_mul' g h := by
    rw [mul_smul, smul_sub]
    abel

/-- The subgroup `B¹(G, M)` of `1`-coboundaries inside `Cocycle1 G M`. -/
def coboundarySubgroup (G : Type*) [Group G] (M : Type*) [AddCommGroup M] [DistribMulAction G M] :
    AddSubgroup (Cocycle1 G M) where
  carrier := Set.range (coboundary1 (G := G))
  zero_mem' := ⟨0, DFunLike.ext _ _ fun g => by
    change g • (0 : M) - 0 = 0
    simp⟩
  add_mem' := by
    rintro _ _ ⟨m₁, rfl⟩ ⟨m₂, rfl⟩
    refine ⟨m₁ + m₂, DFunLike.ext _ _ fun g => ?_⟩
    change g • (m₁ + m₂) - (m₁ + m₂) = (g • m₁ - m₁) + (g • m₂ - m₂)
    rw [smul_add]; abel
  neg_mem' := by
    rintro _ ⟨m, rfl⟩
    refine ⟨-m, DFunLike.ext _ _ fun g => ?_⟩
    change g • (-m) - (-m) = -(g • m - m)
    rw [smul_neg]; abel

/-- First group cohomology `H¹(G, M) = Z¹(G, M) / B¹(G, M)` as an additive abelian group. -/
abbrev H1 (G : Type*) [Group G] (M : Type*) [AddCommGroup M] [DistribMulAction G M] : Type _ :=
  Cocycle1 G M ⧸ coboundarySubgroup G M

private def cocycleMap {M N : Type*} [AddCommGroup M] [AddCommGroup N]
    [DistribMulAction G M] [DistribMulAction G N]
    (φ : M →+ N) (hφ : ∀ (g : G) m, φ (g • m) = g • φ m) :
    Cocycle1 G M →+ Cocycle1 G N where
  toFun f := ⟨fun g => φ (f g), fun g h => by rw [cocycle_mul, map_add, hφ]⟩
  map_zero' := DFunLike.ext _ _ fun _ => map_zero φ
  map_add' := fun f h => DFunLike.ext _ _ fun g => map_add φ (f g) (h g)

/-- An equivariant homomorphism induces a homomorphism on first cohomology
by composition with cocycles. -/
def H1.map {M N : Type*} [AddCommGroup M] [AddCommGroup N]
    [DistribMulAction G M] [DistribMulAction G N]
    (φ : M →+ N) (hφ : ∀ (g : G) m, φ (g • m) = g • φ m) : H1 G M →+ H1 G N :=
  QuotientAddGroup.lift (coboundarySubgroup G M)
    ((QuotientAddGroup.mk' (coboundarySubgroup G N)).comp (cocycleMap φ hφ))
    (by
      rintro _ ⟨m, rfl⟩
      change (QuotientAddGroup.mk (cocycleMap φ hφ (coboundary1 m)) : H1 G N) = 0
      rw [QuotientAddGroup.eq_zero_iff]
      refine ⟨φ m, DFunLike.ext _ _ fun g => ?_⟩
      change g • φ m - φ m = φ (g • m - m)
      rw [map_sub, hφ])

/-- An equivariant additive isomorphism induces an additive isomorphism on first cohomology. -/
def H1.congr {M N : Type*} [AddCommGroup M] [AddCommGroup N]
    [DistribMulAction G M] [DistribMulAction G N]
    (e : M ≃+ N) (he : ∀ (g : G) m, e (g • m) = g • e m) : H1 G M ≃+ H1 G N := by
  have hs : ∀ (g : G) n, e.symm (g • n) = g • e.symm n := by
    intro g n
    apply e.injective
    rw [he, e.apply_symm_apply, e.apply_symm_apply]
  refine
    { toFun := H1.map e.toAddMonoidHom he
      invFun := H1.map e.symm.toAddMonoidHom hs
      map_add' := map_add (H1.map e.toAddMonoidHom he)
      left_inv := ?_
      right_inv := ?_ }
  · intro x
    refine QuotientAddGroup.induction_on x fun c => ?_
    exact congrArg (QuotientAddGroup.mk' (coboundarySubgroup G M))
      (show cocycleMap e.symm.toAddMonoidHom hs (cocycleMap e.toAddMonoidHom he c) = c from
        DFunLike.ext _ _ fun g => e.symm_apply_apply (c g))
  · intro x
    refine QuotientAddGroup.induction_on x fun c => ?_
    exact congrArg (QuotientAddGroup.mk' (coboundarySubgroup G N))
      (show cocycleMap e.toAddMonoidHom he (cocycleMap e.symm.toAddMonoidHom hs c) = c from
        DFunLike.ext _ _ fun g => e.apply_symm_apply (c g))

/-- Left permutation action of `G` on integer functions `Ω → ℤ` via `(g • f)(ω) = f (g⁻¹ • ω)`. -/
def PermMod (_G : Type*) (Ω : Type*) : Type _ := Ω → ℤ

instance {Ω : Type*} : AddCommGroup (PermMod G Ω) :=
  inferInstanceAs (AddCommGroup (Ω → ℤ))

instance {Ω : Type*} [MulAction G Ω] : DistribMulAction G (PermMod G Ω) where
  smul g f ω := f (g⁻¹ • ω)
  one_smul f := by
    funext ω
    change f ((1 : G)⁻¹ • ω) = f ω
    simp
  mul_smul g h f := by
    funext ω
    change f ((g * h)⁻¹ • ω) = f (h⁻¹ • (g⁻¹ • ω))
    rw [_root_.mul_inv_rev, mul_smul]
  smul_zero _ := rfl
  smul_add _ _ _ := rfl

private def augSubgroup (G Ω : Type*) [Fintype Ω] : AddSubgroup (PermMod G Ω) where
  carrier := { f | ∑ ω, f ω = 0 }
  zero_mem' := by change ∑ _ : Ω, (0 : ℤ) = 0; simp
  add_mem' := by
    intro f g hf hg
    change ∑ ω, (f ω + g ω) = 0
    rw [Finset.sum_add_distrib, show ∑ ω, f ω = 0 from hf, show ∑ ω, g ω = 0 from hg, zero_add]
  neg_mem' := by
    intro f hf
    change ∑ ω, -f ω = 0
    rw [Finset.sum_neg_distrib, show ∑ ω, f ω = 0 from hf, neg_zero]

/-- The augmentation kernel `I_Ω = {f : Ω → ℤ | ∑ ω, f ω = 0}` as a `G`-submodule of `PermMod G Ω`. -/
def AugKernel (G : Type*) (Ω : Type*) [Fintype Ω] : Type _ :=
  { f : PermMod G Ω // ∑ ω : Ω, f ω = 0 }

instance {Ω : Type*} [Fintype Ω] : AddCommGroup (AugKernel G Ω) :=
  inferInstanceAs (AddCommGroup (augSubgroup G Ω))

instance {Ω : Type*} [Fintype Ω] [MulAction G Ω] : DistribMulAction G (AugKernel G Ω) where
  smul g f := ⟨g • f.1, by
    change ∑ ω : Ω, f.1 (g⁻¹ • ω) = 0
    exact (Equiv.sum_comp (MulAction.toPerm g⁻¹) f.1).trans f.2⟩
  one_smul f := Subtype.ext (one_smul G f.1)
  mul_smul g h f := Subtype.ext (mul_smul g h f.1)
  smul_zero g := Subtype.ext (smul_zero g)
  smul_add g f₁ f₂ := Subtype.ext (smul_add g f₁.1 f₂.1)

/-- The subgroup of constant integer functions inside `PermMod G Ω`. -/
def constSubgroup (G : Type*) (Ω : Type*) : AddSubgroup (PermMod G Ω) where
  carrier := { f | ∃ c : ℤ, ∀ ω, f ω = c }
  zero_mem' := ⟨0, fun _ => rfl⟩
  add_mem' := by rintro f g ⟨c₁, h₁⟩ ⟨c₂, h₂⟩; exact ⟨c₁ + c₂, fun ω => congrArg₂ (· + ·) (h₁ ω) (h₂ ω)⟩
  neg_mem' := by rintro f ⟨c, h⟩; exact ⟨-c, fun ω => congrArg Neg.neg (h ω)⟩

/-- The dual trace-kernel module `I_Ω* = (Ω → ℤ) / ℤ · 1` with induced `G`-action. -/
abbrev AugDual (G : Type*) (Ω : Type*) : Type _ :=
  PermMod G Ω ⧸ constSubgroup G Ω

instance {Ω : Type*} [MulAction G Ω] : DistribMulAction G (AugDual G Ω) where
  smul g := QuotientAddGroup.map (constSubgroup G Ω) (constSubgroup G Ω)
    (DistribSMul.toAddMonoidHom (PermMod G Ω) g)
    (by
      rintro f ⟨c, hc⟩
      exact ⟨c, fun ω => hc (g⁻¹ • ω)⟩)
  one_smul x := QuotientAddGroup.induction_on x fun f => by
    change QuotientAddGroup.mk ((1 : G) • f) = QuotientAddGroup.mk f
    rw [one_smul]
  mul_smul g h x := QuotientAddGroup.induction_on x fun f => by
    change QuotientAddGroup.mk ((g * h) • f) = QuotientAddGroup.mk (g • h • f)
    rw [mul_smul]
  smul_zero g := by
    change QuotientAddGroup.mk (g • (0 : PermMod G Ω)) = 0
    rw [smul_zero]; rfl
  smul_add g x y := QuotientAddGroup.induction_on x fun f₁ =>
    QuotientAddGroup.induction_on y fun f₂ => by
    change QuotientAddGroup.mk (g • (f₁ + f₂)) =
      QuotientAddGroup.mk (g • f₁) + QuotientAddGroup.mk (g • f₂)
    rw [smul_add]; rfl

/-- For a transitive action of a group `G` on a nonempty finite set `Ω`,
`H¹(G, I_Ω)` contains an element of exact additive order `Fintype.card Ω`. -/
theorem exists_h1_augKernel_order_card {Ω : Type*} [Fintype Ω] [DecidableEq Ω] [MulAction G Ω]
    (htrans : MulAction.IsPretransitive G Ω) (hnonempty : Nonempty Ω) :
    ∃ x : H1 G (AugKernel G Ω), addOrderOf x = Fintype.card Ω := by
  obtain ⟨ω₀⟩ := hnonempty
  let e₀ : PermMod G Ω := fun ω => if ω = ω₀ then 1 else 0
  have he₀_sum : ∑ ω : Ω, e₀ ω = 1 := by
    simp [e₀]
  let c₀ : Cocycle1 G (AugKernel G Ω) :=
    { toFun := fun g => ⟨g • e₀ - e₀, by
        change ∑ ω : Ω, (e₀ (g⁻¹ • ω) - e₀ ω) = 0
        rw [Finset.sum_sub_distrib]
        exact sub_eq_zero.mpr (Equiv.sum_comp (MulAction.toPerm g⁻¹) e₀)⟩
      map_mul' := fun g h => Subtype.ext (by
        change (g * h) • e₀ - e₀ = (g • e₀ - e₀) + g • (h • e₀ - e₀)
        rw [mul_smul, smul_sub]; abel) }
  let x : H1 G (AugKernel G Ω) := QuotientAddGroup.mk c₀
  refine ⟨x, ?_⟩
  have hkill : ∀ m : ℕ, m • x = 0 ↔ Fintype.card Ω ∣ m := by
    intro m
    change QuotientAddGroup.mk (m • c₀) = 0 ↔ Fintype.card Ω ∣ m
    rw [QuotientAddGroup.eq_zero_iff]
    constructor
    · rintro ⟨f, hf⟩
      have hinv : ∀ g : G, g • (m • e₀ - f.1) = m • e₀ - f.1 := by
        intro g
        have hg := congrArg Subtype.val (DFunLike.congr_fun hf g)
        change g • f.1 - f.1 = m • (g • e₀ - e₀) at hg
        rw [smul_sub, smul_comm g m]
        rw [smul_sub] at hg
        calc
          _ = (m • (g • e₀) - m • e₀) - (g • f.1 - f.1) + (m • e₀ - f.1) := by abel
          _ = _ := by rw [hg, sub_self, zero_add]
      have hconst : ∀ ω : Ω, (m • e₀ - f.1) ω = (m • e₀ - f.1) ω₀ := by
        intro ω
        obtain ⟨g, rfl⟩ := htrans.exists_smul_eq ω₀ ω
        have := congrFun (hinv g⁻¹) ω₀
        change (m • e₀ - f.1) ((g⁻¹)⁻¹ • ω₀) = _ at this
        rwa [inv_inv] at this
      have hsum : ∑ ω : Ω, (m • e₀ - f.1) ω = (m : ℤ) := by
        change ∑ ω : Ω, (m • e₀ ω - f.1 ω) = (m : ℤ)
        rw [Finset.sum_sub_distrib, f.2, sub_zero, ← Finset.smul_sum, he₀_sum, nsmul_eq_mul, mul_one]
      have hsum2 : ∑ ω : Ω, (m • e₀ - f.1) ω = (Fintype.card Ω : ℤ) * (m • e₀ - f.1) ω₀ := by
        calc ∑ ω : Ω, (m • e₀ - f.1) ω
            = ∑ _ω : Ω, (m • e₀ - f.1) ω₀ := Finset.sum_congr rfl fun ω _ => hconst ω
          _ = (Fintype.card Ω : ℤ) * (m • e₀ - f.1) ω₀ := by simp
      have hdvd : (Fintype.card Ω : ℤ) ∣ (m : ℤ) := ⟨(m • e₀ - f.1) ω₀, by linarith⟩
      exact Int.ofNat_dvd.mp hdvd
    · rintro ⟨q, rfl⟩
      let f : AugKernel G Ω :=
        ⟨fun ω => (Fintype.card Ω * q : ℤ) * e₀ ω - (q : ℤ), by
          rw [Finset.sum_sub_distrib, ← Finset.mul_sum, he₀_sum, mul_one]
          simp [mul_comm]⟩
      refine ⟨f, DFunLike.ext _ _ fun g => Subtype.ext ?_⟩
      funext ω
      change ((Fintype.card Ω * q : ℤ) * e₀ (g⁻¹ • ω) - (q : ℤ)) -
          ((Fintype.card Ω * q : ℤ) * e₀ ω - (q : ℤ)) =
          (Fintype.card Ω * q : ℕ) • (e₀ (g⁻¹ • ω) - e₀ ω)
      rw [nsmul_eq_mul]
      push_cast
      ring
  have hpos : 0 < Fintype.card Ω := Fintype.card_pos_iff.mpr ⟨ω₀⟩
  exact addOrderOf_eq_iff hpos |>.mpr ⟨(hkill (Fintype.card Ω)).mpr dvd_rfl,
    fun m hm hmp => by
      intro h0
      have hd := (hkill m).mp h0
      exact absurd (Nat.le_of_dvd hmp hd) (not_le_of_gt hm)⟩

private theorem stabSup_normal {Ω : Type*} [MulAction G Ω] (ω₀ : Ω) :
    (MulAction.stabilizer G ω₀ ⊔ commutator G).Normal :=
  Subgroup.Normal.of_commutator_le G le_sup_right

variable [Fintype G]

/-- For any finite group `G` acting transitively on a nonempty finite set `Ω` with basepoint `ω₀`,
let `M = MulAction.stabilizer G ω₀ ⊔ commutator G`. Every element of `H¹(G, I_Ω*)` is annihilated
by `Monoid.exponent (G ⧸ M)`. -/
theorem exponent_nsmul_h1_augDual_eq_zero {Ω : Type*} [Fintype Ω] [MulAction G Ω]
    (htrans : MulAction.IsPretransitive G Ω) (ω₀ : Ω) :
    let M : Subgroup G := MulAction.stabilizer G ω₀ ⊔ commutator G
    haveI : M.Normal := stabSup_normal (G := G) ω₀
    ∀ y : H1 G (AugDual G Ω), Monoid.exponent (G ⧸ M) • y = 0 := by
  classical
  intro M y
  letI : M.Normal := stabSup_normal (G := G) ω₀
  refine QuotientAddGroup.induction_on y fun β => ?_
  change QuotientAddGroup.mk (Monoid.exponent (G ⧸ M) • β) = 0
  rw [QuotientAddGroup.eq_zero_iff]
  choose b hb using fun g : G => QuotientAddGroup.mk'_surjective (constSubgroup G Ω) (β g)
  have hcoc : ∀ g h : G, ∃ c : ℤ, ∀ ω : Ω, b (g * h) ω = b g ω + b h (g⁻¹ • ω) + c := by
    intro g h
    have hm := cocycle_mul β g h
    rw [← hb (g * h), ← hb g, ← hb h] at hm
    have hdiff : b (g * h) - (b g + g • b h) ∈ constSubgroup G Ω := by
      have : (QuotientAddGroup.mk (b (g * h)) : AugDual G Ω) = QuotientAddGroup.mk (b g + g • b h) := hm
      exact QuotientAddGroup.eq_iff_sub_mem.mp this
    rcases hdiff with ⟨c, hc⟩
    refine ⟨c, fun ω => ?_⟩
    have hw := hc ω
    change b (g * h) ω - (b g ω + b h (g⁻¹ • ω)) = c at hw
    linarith
  choose c hc using hcoc
  let N : ℕ := Fintype.card G
  have hNpos : (N : ℚ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  let v : Ω → ℚ := fun ω => -(∑ x : G, (b x ω : ℚ)) / (N : ℚ)
  let χ : G → ℚ := fun g => -(∑ x : G, (c g x : ℚ)) / (N : ℚ)
  have hshift : ∀ g : G, ∀ ω : Ω, v (g⁻¹ • ω) - v ω = (b g ω : ℚ) - χ g := by
    intro g ω
    have hsum :
        ∑ x : G, (b (g * x) ω : ℚ) =
          (N : ℚ) * (b g ω : ℚ) + ∑ x : G, (b x (g⁻¹ • ω) : ℚ) + ∑ x : G, (c g x : ℚ) := by
      have hterm : ∀ x : G, (b (g * x) ω : ℚ) = (b g ω : ℚ) + (b x (g⁻¹ • ω) : ℚ) + (c g x : ℚ) :=
        fun x => by exact_mod_cast hc g x ω
      simp only [hterm, Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, N]
    have hreidx : ∑ x : G, (b (g * x) ω : ℚ) = ∑ x : G, (b x ω : ℚ) :=
      Equiv.sum_comp (Equiv.mulLeft g) fun x => (b x ω : ℚ)
    rw [hreidx] at hsum
    dsimp [v, χ]
    field_simp [hNpos]
    linarith
  have hχ_mul : ∀ g₁ g₂ : G, ∃ k : ℤ, χ (g₁ * g₂) - (χ g₁ + χ g₂) = (k : ℚ) := by
    intro g₁ g₂
    have h1 := hshift (g₁ * g₂) ω₀
    have h2 := hshift g₁ ω₀
    have h3 := hshift g₂ (g₁⁻¹ • ω₀)
    have hinv : (g₁ * g₂)⁻¹ • ω₀ = g₂⁻¹ • (g₁⁻¹ • ω₀) := by rw [_root_.mul_inv_rev, mul_smul]
    rw [hinv] at h1
    refine ⟨b (g₁ * g₂) ω₀ - b g₁ ω₀ - b g₂ (g₁⁻¹ • ω₀), ?_⟩
    push_cast
    linarith
  have hχ_stab : ∀ h : G, h ∈ MulAction.stabilizer G ω₀ → ∃ k : ℤ, χ h = (k : ℚ) := by
    intro h hh
    have h1 := hshift h ω₀
    have hinv : h⁻¹ • ω₀ = ω₀ := inv_smul_eq_iff.mpr (show h • ω₀ = ω₀ from hh).symm
    rw [hinv, sub_self] at h1
    exact ⟨b h ω₀, by linarith⟩
  -- View χ modulo ℤ as a group homomorphism `G → AddCircle (1 : ℚ)` (here `ℚ ⧸ ℤ`).
  let QZ := ℚ ⧸ AddSubgroup.zmultiples (1 : ℚ)
  let qmk : ℚ →+ QZ := QuotientAddGroup.mk' (AddSubgroup.zmultiples (1 : ℚ))
  have hqmk_int : ∀ k : ℤ, qmk (k : ℚ) = 0 := by
    intro k
    change QuotientAddGroup.mk (k : ℚ) = 0
    rw [QuotientAddGroup.eq_zero_iff]
    exact ⟨k, by simp⟩
  let φ : G →* Multiplicative QZ :=
    { toFun := fun g => Multiplicative.ofAdd (qmk (χ g))
      map_one' := by
        obtain ⟨k, hk⟩ := hχ_stab 1 (one_smul G ω₀)
        simp [hk, hqmk_int]
      map_mul' := fun g₁ g₂ => by
        obtain ⟨k, hk⟩ := hχ_mul g₁ g₂
        have heq : qmk (χ (g₁ * g₂)) = qmk (χ g₁) + qmk (χ g₂) := by
          have : χ (g₁ * g₂) = χ g₁ + χ g₂ + (k : ℚ) := by linarith
          rw [this, map_add, map_add, hqmk_int, add_zero]
        simp [heq, ofAdd_add] }
  have hM_le_ker : M ≤ φ.ker := by
    refine sup_le ?_ ?_
    · intro h hh
      obtain ⟨k, hk⟩ := hχ_stab h hh
      change Multiplicative.ofAdd (qmk (χ h)) = 1
      simp [hk, hqmk_int]
    · exact Abelianization.commutator_subset_ker φ
  let e : ℕ := Monoid.exponent (G ⧸ M)
  have he_kill : ∀ g : G, ∃ k : ℤ, (e : ℚ) * χ g = (k : ℚ) := by
    intro g
    have hg : (QuotientGroup.mk g : G ⧸ M) ^ e = 1 := Monoid.pow_exponent_eq_one _
    have hpow : g ^ e ∈ M := by
      rwa [← QuotientGroup.mk_pow, QuotientGroup.eq_one_iff] at hg
    have hker : φ (g ^ e) = 1 := hM_le_ker hpow
    rw [map_pow] at hker
    have hadd : e • qmk (χ g) = 0 := by
      have := congrArg Multiplicative.toAdd hker
      simpa [φ, toAdd_pow] using this
    rw [← map_nsmul, nsmul_eq_mul] at hadd
    change QuotientAddGroup.mk ((e : ℚ) * χ g) = 0 at hadd
    rw [QuotientAddGroup.eq_zero_iff] at hadd
    rcases hadd with ⟨k, hk⟩
    exact ⟨k, by simpa using hk.symm⟩
  -- Normalization at the basepoint gives an integral potential.
  have hw_int : ∀ ω : Ω, ∃ m : ℤ, (e : ℚ) * (v ω - v ω₀) = (m : ℚ) := by
    intro ω
    obtain ⟨g, rfl⟩ := htrans.exists_smul_eq ω₀ ω
    have hsh' := hshift g⁻¹ ω₀
    rw [inv_inv] at hsh'
    obtain ⟨k, hk⟩ := he_kill g⁻¹
    refine ⟨(e : ℤ) * b g⁻¹ ω₀ - k, ?_⟩
    push_cast
    rw [hsh', mul_sub, hk]
  choose w' hw using hw_int
  let w : PermMod G Ω := w'
  refine ⟨QuotientAddGroup.mk w, DFunLike.ext _ _ fun g => ?_⟩
  change QuotientAddGroup.mk (g • w - w) = e • β g
  rw [← hb g]
  change QuotientAddGroup.mk (g • w - w) = QuotientAddGroup.mk (e • b g)
  rw [QuotientAddGroup.eq]
  obtain ⟨k, hk⟩ := he_kill g
  refine ⟨k, fun ω => ?_⟩
  change -(w' (g⁻¹ • ω) - w' ω) + e • b g ω = k
  rw [nsmul_eq_mul]
  have h1 := hw (g⁻¹ • ω)
  have h2 := hw ω
  have h3 := hshift g ω
  have hq : (-((w' (g⁻¹ • ω) : ℚ) - (w' ω : ℚ)) + (e : ℚ) * (b g ω : ℚ)) = (k : ℚ) := by
    linarith only [h1, h2, congrArg (fun t : ℚ => (e : ℚ) * t) h3, hk]
  exact_mod_cast hq

/-- Let a finite group `G` act faithfully and transitively on a nonempty finite set `Ω`.
If the `k`-fold powers of the integral augmentation kernel and its dual admit a
`G`-equivariant additive isomorphism for some `k ≥ 1`, then `G` is cyclic. -/
theorem isCyclic_of_pow_augKernel_equiv_augDual {Ω : Type*} [Fintype Ω] [DecidableEq Ω]
    [MulAction G Ω] [FaithfulSMul G Ω]
    (htrans : MulAction.IsPretransitive G Ω) (hnonempty : Nonempty Ω)
    {k : ℕ} (hk : 1 ≤ k)
    (e : (Fin k → AugKernel G Ω) ≃+ (Fin k → AugDual G Ω))
    (he : ∀ (g : G) x, e (g • x) = g • e x) :
    IsCyclic G := by
  obtain ⟨ω₀⟩ := hnonempty
  let M : Subgroup G := MulAction.stabilizer G ω₀ ⊔ commutator G
  haveI hMnorm : M.Normal := stabSup_normal (G := G) ω₀
  let expQ : ℕ := Monoid.exponent (G ⧸ M)
  -- The diagonal cocycle retains the order of its class under projection to any coordinate.
  obtain ⟨x, hx⟩ := exists_h1_augKernel_order_card htrans ⟨ω₀⟩
  obtain ⟨c, rfl⟩ := QuotientAddGroup.mk'_surjective (coboundarySubgroup G (AugKernel G Ω)) x
  let cPow : Cocycle1 G (Fin k → AugKernel G Ω) :=
    ⟨fun g _ => c g, fun g h => funext fun _ => cocycle_mul c g h⟩
  let xPow : H1 G (Fin k → AugKernel G Ω) := QuotientAddGroup.mk cPow
  have hkill_dual : ∀ y : H1 G (Fin k → AugDual G Ω), expQ • y = 0 := by
    intro y
    refine QuotientAddGroup.induction_on y fun d => ?_
    change (QuotientAddGroup.mk (expQ • d) : H1 G (Fin k → AugDual G Ω)) = 0
    rw [QuotientAddGroup.eq_zero_iff]
    have hcoord : ∀ j : Fin k, ∃ m : AugDual G Ω,
        ∀ g : G, g • m - m = expQ • d g j := by
      intro j
      let dj : Cocycle1 G (AugDual G Ω) :=
        ⟨fun g => d g j, fun g h => congrFun (cocycle_mul d g h) j⟩
      have h0 := exponent_nsmul_h1_augDual_eq_zero htrans ω₀ (QuotientAddGroup.mk dj)
      change (QuotientAddGroup.mk (expQ • dj) : H1 G (AugDual G Ω)) = 0 at h0
      rw [QuotientAddGroup.eq_zero_iff] at h0
      rcases h0 with ⟨m, hm⟩
      exact ⟨m, fun g => DFunLike.congr_fun hm g⟩
    choose m hm using hcoord
    exact ⟨m, DFunLike.ext _ _ fun g => funext fun j => hm j g⟩
  have hkill_xPow : expQ • xPow = 0 := by
    let Φ := H1.congr (G := G) e he
    apply Φ.injective
    rw [map_nsmul, map_zero]
    exact hkill_dual (Φ xPow)
  have hdvd_card : Fintype.card Ω ∣ expQ := by
    rw [← hx]
    apply addOrderOf_dvd_of_nsmul_eq_zero
    change (QuotientAddGroup.mk (expQ • cPow) : H1 G (Fin k → AugKernel G Ω)) = 0 at hkill_xPow
    rw [QuotientAddGroup.eq_zero_iff] at hkill_xPow
    rcases hkill_xPow with ⟨u, hu⟩
    change (QuotientAddGroup.mk (expQ • c) : H1 G (AugKernel G Ω)) = 0
    rw [QuotientAddGroup.eq_zero_iff]
    let i₀ : Fin k := ⟨0, hk⟩
    exact ⟨u i₀, DFunLike.ext _ _ fun g => congrFun (DFunLike.congr_fun hu g) i₀⟩
  -- The divisibilities |Ω| ∣ exp(G/M) ∣ [G : M] ∣ |Ω| force M to equal the stabilizer.
  have hcard_orb : (MulAction.stabilizer G ω₀).index = Fintype.card Ω :=
    (MulAction.index_stabilizer_of_transitive G ω₀).trans Nat.card_eq_fintype_card
  have hle : MulAction.stabilizer G ω₀ ≤ M := le_sup_left
  have hexp : expQ ∣ M.index := by
    rw [Subgroup.index_eq_card]
    exact Group.exponent_dvd_nat_card
  have hidx : M.index = (MulAction.stabilizer G ω₀).index := by
    refine Nat.dvd_antisymm (Subgroup.index_dvd_of_le hle) ?_
    rw [hcard_orb]
    exact dvd_trans hdvd_card hexp
  have hM_le : M ≤ MulAction.stabilizer G ω₀ := by
    apply Subgroup.relIndex_eq_one.mp
    have hpos : 0 < M.index := by
      rw [hidx, hcard_orb]
      exact Fintype.card_pos_iff.mpr ⟨ω₀⟩
    apply Nat.eq_of_mul_eq_mul_right hpos
    rw [Subgroup.relIndex_mul_index hle, one_mul, hidx]
  -- Normality makes every element of M fix the whole orbit.
  have hM_bot : M = ⊥ := by
    apply le_bot_iff.mp
    intro g hg
    apply Subgroup.mem_bot.mpr
    apply eq_of_smul_eq_smul (α := Ω)
    intro ω
    obtain ⟨a, rfl⟩ := htrans.exists_smul_eq ω₀ ω
    have hconj : a⁻¹ * g * a ∈ M := by
      simpa using hMnorm.conj_mem g hg a⁻¹
    have hfix : (a⁻¹ * g * a) • ω₀ = ω₀ := hM_le hconj
    rw [one_smul]
    calc
      g • (a • ω₀) = a • ((a⁻¹ * g * a) • ω₀) := by simp [mul_smul]
      _ = a • ω₀ := by rw [hfix]
  have hcomm : commutator G = ⊥ :=
    le_bot_iff.mp ((le_sup_right : commutator G ≤ M).trans hM_bot.le)
  haveI : IsMulCommutative G := (commutator_eq_bot_iff G).mp hcomm
  letI : CommGroup G := { ‹Group G› with mul_comm := mul_comm' }
  apply IsCyclic.of_exponent_eq_card
  refine Nat.dvd_antisymm Group.exponent_dvd_nat_card ?_
  have hcard : Nat.card G = Fintype.card Ω := by
    rw [← Subgroup.index_bot, ← hM_bot, hidx, hcard_orb]
  rw [hcard]
  exact dvd_trans hdvd_card (Group.exponent_quotient_dvd M)

end GroupCohomologyCyclicity

end TavisRudd.Papers.InitWorkingNotes.TraceKernelPolarizability
