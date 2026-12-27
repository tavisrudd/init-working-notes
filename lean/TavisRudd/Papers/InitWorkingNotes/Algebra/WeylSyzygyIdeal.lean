import Mathlib.Algebra.MvPolynomial.Basic
import Mathlib.Algebra.MvPolynomial.CommRing
import Mathlib.Algebra.MvPolynomial.NoZeroDivisors
import Mathlib.Algebra.Polynomial.Basic
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Algebra.Polynomial.FieldDivision
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.RingTheory.Polynomial.GaussLemma
import Mathlib.RingTheory.UniqueFactorizationDomain.Basic
import Mathlib.RingTheory.UniqueFactorizationDomain.GCDMonoid
import Mathlib.Tactic

/-!
# Weyl-Density Syzygy Ideals, Saturation Generators, and Five-Term Support Bounds

We use a polynomial ring with variables for spanning reduced root subsystems of `BCₙ`.
The degrees below assign weight `n` to each of `b_n`, `c_n` and `d_n`.

1. **Formal spanning relations and exact support cardinalities**
   (`relR6_support_card`, `relG_support_card`, `relR10_support_card`):
   Inside the free polynomial algebra `ℤ[b_k, c_k, d_{k+1} : k ≥ 1]`, we construct the
   degree-6 relation `R₆` (8 terms), the infinite family of degree-`(4k+2)` quadratic
   relations `g_k` (`k ≥ 2`, 5 terms each), and the degree-10 saturation relation `R₁₀`
   (10 terms).

2. **Exact formal saturation identities** (`saturation_R6`, `saturation_R10`):
   `(4 b₁ - c₁) g₁ + b₂² c₁ g₀ = b₁ R₆` (in the extended algebra with `d₁`) and
   `b₁ (4 b₁ - c₁) g₂ - b₃² R₆ = b₂ R₁₀`.

3. **Exact Toeplitz–Hankel determinant vanishing** (`evalTH_relR6`, `evalTH_relG2`,
   `evalTH_relR10`):
   Under the Toeplitz–Hankel determinant homomorphism into `ℤ[x₀, …, x₆]`
   with `x_j = 0` for `j ≥ 7`,
   the formal polynomials `R₆`, `g₂`, and `R₁₀` vanish identically.

4. **Universal Five-Term Support Theorem** (`universal_five_term_support`):
   For any evaluation algebra homomorphism `eva : MvPolynomial SpanVar ℚ →ₐ[ℚ] U` into a
   unique factorization domain `U` satisfying the stated independence, primality,
   divisibility and root hypotheses, every nonzero element `F ∈ ker eva` has
   at least five nonzero monomials. These hypotheses concern an abstract rational
   evaluation. The three integral vanishing identities give no such specialization.
-/

namespace TavisRudd.Papers.InitWorkingNotes.WeylSyzygyIdeal

open scoped BigOperators
open MvPolynomial

/-- Generators of the spanning polynomial algebra `S = R[b_k, c_k, d_{k+1} : k ≥ 1]`.
The constructor argument is 0-indexed: `b k` represents `b_{k+1}`, `c k` represents
`c_{k+1}`, and `d k` represents `d_{k+2}`. -/
inductive SpanVar : Type
  | b (k : ℕ)
  | c (k : ℕ)
  | d (k : ℕ)
deriving DecidableEq

/-- The spanning generator `b_n` (`n ≥ 1`), mapped to `X (.b (n - 1))`. -/
noncomputable def bVar {R : Type*} [CommSemiring R] (n : ℕ) : MvPolynomial SpanVar R :=
  MvPolynomial.X (SpanVar.b (n - 1))

/-- The spanning generator `c_n` (`n ≥ 1`), mapped to `X (.c (n - 1))`. -/
noncomputable def cVar {R : Type*} [CommSemiring R] (n : ℕ) : MvPolynomial SpanVar R :=
  MvPolynomial.X (SpanVar.c (n - 1))

/-- The spanning generator `d_n` (`n ≥ 2`), mapped to `X (.d (n - 2))`. -/
noncomputable def dVar {R : Type*} [CommSemiring R] (n : ℕ) : MvPolynomial SpanVar R :=
  MvPolynomial.X (SpanVar.d (n - 2))

section FormalRelations

/-- The 8-term degree-6 formal syzygy `R₆` in `ℤ[b_k, c_k, d_{k+1}]`. -/
noncomputable def relR6 : MvPolynomial SpanVar ℤ :=
  2 * bVar 1 * (bVar 2) ^ 2 * cVar 1 +
  4 * (bVar 1) ^ 2 * cVar 2 * dVar 2 +
  4 * (bVar 1) ^ 2 * cVar 1 * dVar 3 +
  4 * bVar 2 * (cVar 1) ^ 2 * dVar 2 +
  4 * (bVar 2) ^ 2 * dVar 2 -
  bVar 1 * cVar 1 * cVar 2 * dVar 2 -
  bVar 1 * (cVar 1) ^ 2 * dVar 3 -
  16 * bVar 1 * bVar 2 * cVar 1 * dVar 2

/-- The 5-term degree-`(4k + 2)` quadratic formal syzygy `g_k` (`k ≥ 2`). -/
noncomputable def relG (k : ℕ) : MvPolynomial SpanVar ℤ :=
  (bVar (k + 1)) ^ 2 * cVar k * dVar k +
  (bVar (k + 1)) ^ 2 * cVar (k - 1) * dVar (k + 1) +
  (bVar k) ^ 2 * cVar (k + 1) * dVar (k + 1) +
  (bVar k) ^ 2 * cVar k * dVar (k + 2) -
  4 * bVar (k + 1) * bVar k * cVar k * dVar (k + 1)

/-- The 10-term degree-10 saturation syzygy `R₁₀`. -/
noncomputable def relR10 : MvPolynomial SpanVar ℤ :=
  (4 * bVar 1 - cVar 1) *
    (bVar 1 * bVar 2 * (cVar 2 * dVar 4 + cVar 3 * dVar 3) -
      4 * bVar 1 * cVar 2 * bVar 3 * dVar 3 +
      4 * cVar 1 * dVar 2 * (bVar 3) ^ 2) -
  2 * bVar 2 * (bVar 3) ^ 2 * (bVar 1 * cVar 1 + 2 * dVar 2)

/-- Exact formal saturation identity relating `g₂`, `R₆`, and `R₁₀`:
`b₁ (4 b₁ - c₁) g₂ - b₃² R₆ = b₂ R₁₀`. -/
theorem saturation_R10 :
    bVar 1 * (4 * bVar 1 - cVar 1) * relG 2 - (bVar 3) ^ 2 * relR6 = bVar 2 * relR10 := by
  unfold relG relR6 relR10
  ring

/-- Extended variable type adding `d₁` (`none`) to `SpanVar` (`some v`), used to express the
elimination identity generating `R₆` from `g₀` and `g₁`. -/
abbrev ExtSpanVar : Type := Option SpanVar

/-- Exact formal elimination identity generating `R₆` from `g₀` and `g₁` by eliminating `d₁`:
`(4 b₁ - c₁) g₁ + b₂² c₁ g₀ = b₁ R₆`. -/
theorem saturation_R6 :
    let lift : MvPolynomial SpanVar ℤ →ₐ[ℤ] MvPolynomial ExtSpanVar ℤ :=
      MvPolynomial.rename Option.some
    let d1 : MvPolynomial ExtSpanVar ℤ := MvPolynomial.X none
    let b1 := lift (bVar 1)
    let b2 := lift (bVar 2)
    let c1 := lift (cVar 1)
    let c2 := lift (cVar 2)
    let d2 := lift (dVar 2)
    let d3 := lift (dVar 3)
    let g0 := 2 * b1 ^ 2 + c1 * d1 + d2 - 4 * b1 * d1
    let g1 := b2 ^ 2 * (c1 * d1 + d2) + b1 ^ 2 * (c2 * d2 + c1 * d3) - 4 * b2 * b1 * c1 * d2
    (4 * b1 - c1) * g1 + b2 ^ 2 * c1 * g0 = b1 * lift relR6 := by
  intro lift d1 b1 b2 c1 c2 d2 d3 g0 g1
  dsimp only [g0, g1, b1, b2, c1, c2, d2, d3, relR6]
  simp only [map_add, map_sub, map_mul, map_pow, map_ofNat]
  ring

private lemma support_card_linear_comb {σ R : Type*} [CommRing R] [DecidableEq σ]
    {ι : Type*} [Fintype ι] [DecidableEq ι]
    (m : ι → (σ →₀ ℕ)) (c : ι → R)
    (hinj : Function.Injective m) (hc : ∀ i, c i ≠ 0) :
    (∑ i : ι, MvPolynomial.monomial (m i) (c i)).support.card = Fintype.card ι := by
  have hsupp : (∑ i : ι, MvPolynomial.monomial (m i) (c i)).support = Finset.univ.image m := by
    ext d
    simp only [MvPolynomial.mem_support_iff, Finset.mem_image, Finset.mem_univ, true_and]
    rw [MvPolynomial.coeff_sum]
    simp only [MvPolynomial.coeff_monomial]
    constructor
    · intro hne
      by_contra hnot
      push Not at hnot
      apply hne
      refine Finset.sum_eq_zero fun i _ => ?_
      simp [hnot i]
    · rintro ⟨i, rfl⟩
      rw [Finset.sum_eq_single i]
      · simp [hc i]
      · intro j _ hji
        simp [hinj.ne hji]
      · intro hi
        exact (hi (Finset.mem_univ i)).elim
  rw [hsupp, Finset.card_image_of_injective _ hinj, Finset.card_univ]

set_option maxHeartbeats 1000000 in
/-- For every `k ≥ 2`, the formal syzygy `relG k` has exact support cardinality `5`. -/
theorem relG_support_card {k : ℕ} (hk : 2 ≤ k) : (relG k).support.card = 5 := by
  let e : Fin 5 → (SpanVar →₀ ℕ) :=
    ![2 • Finsupp.single (SpanVar.b k) 1 + Finsupp.single (SpanVar.c (k - 1)) 1 +
        Finsupp.single (SpanVar.d (k - 2)) 1,
      2 • Finsupp.single (SpanVar.b k) 1 + Finsupp.single (SpanVar.c (k - 2)) 1 +
        Finsupp.single (SpanVar.d (k - 1)) 1,
      2 • Finsupp.single (SpanVar.b (k - 1)) 1 + Finsupp.single (SpanVar.c k) 1 +
        Finsupp.single (SpanVar.d (k - 1)) 1,
      2 • Finsupp.single (SpanVar.b (k - 1)) 1 + Finsupp.single (SpanVar.c (k - 1)) 1 +
        Finsupp.single (SpanVar.d k) 1,
      Finsupp.single (SpanVar.b k) 1 + Finsupp.single (SpanVar.b (k - 1)) 1 +
        Finsupp.single (SpanVar.c (k - 1)) 1 + Finsupp.single (SpanVar.d (k - 1)) 1]
  let coeff : Fin 5 → ℤ := ![1, 1, 1, 1, -4]
  have hrel : relG k = ∑ i : Fin 5, MvPolynomial.monomial (e i) (coeff i) := by
    have hk1 : k + 1 - 1 = k := by omega
    have hk2 : k - 1 - 1 = k - 2 := by omega
    have hk3 : k + 1 - 2 = k - 1 := by omega
    have hk4 : k + 2 - 2 = k := by omega
    unfold relG bVar cVar dVar
    rw [hk1, hk2, hk3, hk4]
    simp only [Fin.sum_univ_five, e, coeff, Matrix.cons_val_zero, Matrix.cons_val_one,
      Matrix.cons_val, MvPolynomial.X, MvPolynomial.monomial_mul, MvPolynomial.monomial_pow,
      one_pow, mul_one]
    have h4 : (4 : MvPolynomial SpanVar ℤ) = MvPolynomial.monomial 0 4 := by
      simp [← MvPolynomial.C_apply]
    rw [h4]
    simp only [MvPolynomial.monomial_mul, zero_add, mul_one, map_neg, sub_eq_add_neg]
  rw [hrel]
  have hinj : Function.Injective e := by
    let project (d : SpanVar →₀ ℕ) := (d (.b k), d (.d (k - 2)), d (.d k))
    let values : Fin 5 → ℕ × ℕ × ℕ :=
      ![(2,1,0), (2,0,0), (0,0,0), (0,0,1), (1,0,0)]
    have h1 : k - 1 ≠ k := by omega
    have h2 : k - 2 ≠ k - 1 := by omega
    have h3 : k - 2 ≠ k := by omega
    have hvalues : ∀ i, project (e i) = values i := by
      intro i
      fin_cases i <;> simp [project, e, values, h2, h3, Ne.symm h1, Ne.symm h3]
    have hdistinct : ∀ i j, values i = values j → i = j := by
      intro i j
      fin_cases i <;> fin_cases j <;> decide
    intro i j hij
    apply hdistinct
    rw [← hvalues, ← hvalues, hij]
  have hc : ∀ i : Fin 5, coeff i ≠ 0 := by intro i; fin_cases i <;> decide
  simpa using support_card_linear_comb e coeff hinj hc

set_option maxHeartbeats 1000000 in
/-- The degree-6 formal syzygy `relR6` has exact support cardinality `8`. -/
theorem relR6_support_card : relR6.support.card = 8 := by
  let b1 := Finsupp.single (SpanVar.b 0) 1
  let b2 := Finsupp.single (SpanVar.b 1) 1
  let c1 := Finsupp.single (SpanVar.c 0) 1
  let c2 := Finsupp.single (SpanVar.c 1) 1
  let d2 := Finsupp.single (SpanVar.d 0) 1
  let d3 := Finsupp.single (SpanVar.d 1) 1
  let e : Fin 8 → (SpanVar →₀ ℕ) :=
    ![b1 + 2 • b2 + c1,
      2 • b1 + c2 + d2,
      2 • b1 + c1 + d3,
      b2 + 2 • c1 + d2,
      2 • b2 + d2,
      b1 + c1 + c2 + d2,
      b1 + 2 • c1 + d3,
      b1 + b2 + c1 + d2]
  let coeff : Fin 8 → ℤ := ![2, 4, 4, 4, 4, -1, -1, -16]
  have hrel : relR6 = ∑ i : Fin 8, MvPolynomial.monomial (e i) (coeff i) := by
    unfold relR6 bVar cVar dVar
    simp only [Fin.sum_univ_eight, e, coeff, b1, b2, c1, c2, d2, d3, Matrix.cons_val_zero,
      Matrix.cons_val_one, Matrix.cons_val, MvPolynomial.X]
    have h2 : (2 : MvPolynomial SpanVar ℤ) = MvPolynomial.monomial 0 2 := by simp [← MvPolynomial.C_apply]
    have h4 : (4 : MvPolynomial SpanVar ℤ) = MvPolynomial.monomial 0 4 := by simp [← MvPolynomial.C_apply]
    have h16 : (16 : MvPolynomial SpanVar ℤ) = MvPolynomial.monomial 0 16 := by simp [← MvPolynomial.C_apply]
    rw [h2, h4, h16]
    simp only [MvPolynomial.monomial_pow, MvPolynomial.monomial_mul, zero_add, mul_one,
      one_pow, sub_eq_add_neg, map_neg]
  rw [hrel]
  have hinj : Function.Injective e := by
    let project (d : SpanVar →₀ ℕ) := (d (.b 0), d (.b 1), d (.c 0))
    let values : Fin 8 → ℕ × ℕ × ℕ :=
      ![(1,2,1), (2,0,0), (2,0,1), (0,1,2), (0,2,0), (1,0,1), (1,0,2), (1,1,1)]
    have hvalues : ∀ i, project (e i) = values i := by
      intro i
      fin_cases i <;> simp [project, e, values, b1, b2, c1, c2, d2, d3]
    have hdistinct : ∀ i j, values i = values j → i = j := by
      intro i j
      fin_cases i <;> fin_cases j <;> decide
    intro i j hij
    apply hdistinct
    rw [← hvalues, ← hvalues, hij]
  have hc : ∀ i : Fin 8, coeff i ≠ 0 := by intro i; fin_cases i <;> decide
  simpa using support_card_linear_comb e coeff hinj hc

private lemma sum_fin_ten {R : Type*} [AddCommMonoid R] (f : Fin 10 → R) :
    ∑ i, f i = f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6 + f 7 + f 8 + f 9 := by
  rw [Fin.sum_univ_castSucc, Fin.sum_univ_castSucc, Fin.sum_univ_eight]
  rfl

set_option maxHeartbeats 1000000 in
/-- The degree-10 formal saturation syzygy `relR10` has exact support cardinality `10`. -/
theorem relR10_support_card : relR10.support.card = 10 := by
  let b1 := Finsupp.single (SpanVar.b 0) 1
  let b2 := Finsupp.single (SpanVar.b 1) 1
  let b3 := Finsupp.single (SpanVar.b 2) 1
  let c1 := Finsupp.single (SpanVar.c 0) 1
  let c2 := Finsupp.single (SpanVar.c 1) 1
  let c3 := Finsupp.single (SpanVar.c 2) 1
  let d2 := Finsupp.single (SpanVar.d 0) 1
  let d3 := Finsupp.single (SpanVar.d 1) 1
  let d4 := Finsupp.single (SpanVar.d 2) 1
  let e : Fin 10 → (SpanVar →₀ ℕ) :=
    ![2 • b1 + b2 + c2 + d4,
      2 • b1 + b2 + c3 + d3,
      2 • b1 + b3 + c2 + d3,
      b1 + 2 • b3 + c1 + d2,
      b1 + b2 + c1 + c2 + d4,
      b1 + b2 + c1 + c3 + d3,
      b1 + b3 + c1 + c2 + d3,
      2 • b3 + 2 • c1 + d2,
      b1 + b2 + 2 • b3 + c1,
      b2 + 2 • b3 + d2]
  let coeff : Fin 10 → ℤ := ![4, 4, -16, 16, -1, -1, 4, -4, -2, -4]
  have hrel : relR10 = ∑ i : Fin 10, MvPolynomial.monomial (e i) (coeff i) := by
    have hexp : relR10 =
        4 * (bVar 1) ^ 2 * bVar 2 * cVar 2 * dVar 4 +
        4 * (bVar 1) ^ 2 * bVar 2 * cVar 3 * dVar 3 -
        16 * (bVar 1) ^ 2 * bVar 3 * cVar 2 * dVar 3 +
        16 * bVar 1 * (bVar 3) ^ 2 * cVar 1 * dVar 2 -
        bVar 1 * bVar 2 * cVar 1 * cVar 2 * dVar 4 -
        bVar 1 * bVar 2 * cVar 1 * cVar 3 * dVar 3 +
        4 * bVar 1 * bVar 3 * cVar 1 * cVar 2 * dVar 3 -
        4 * (bVar 3) ^ 2 * (cVar 1) ^ 2 * dVar 2 -
        2 * bVar 1 * bVar 2 * (bVar 3) ^ 2 * cVar 1 -
        4 * bVar 2 * (bVar 3) ^ 2 * dVar 2 := by
      unfold relR10; ring
    rw [hexp]
    unfold bVar cVar dVar
    simp only [sum_fin_ten, e, coeff, b1, b2, b3, c1, c2, c3, d2, d3, d4,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, MvPolynomial.X]
    have h2 : (2 : MvPolynomial SpanVar ℤ) = MvPolynomial.monomial 0 2 := by simp [← MvPolynomial.C_apply]
    have h4 : (4 : MvPolynomial SpanVar ℤ) = MvPolynomial.monomial 0 4 := by simp [← MvPolynomial.C_apply]
    have h16 : (16 : MvPolynomial SpanVar ℤ) = MvPolynomial.monomial 0 16 := by simp [← MvPolynomial.C_apply]
    rw [h2, h4, h16]
    simp only [MvPolynomial.monomial_pow, MvPolynomial.monomial_mul, zero_add, mul_one,
      one_pow, sub_eq_add_neg, map_neg]
  rw [hrel]
  have hinj : Function.Injective e := by
    let project (d : SpanVar →₀ ℕ) := (d (.b 0), d (.b 1), d (.b 2), d (.c 1))
    let values : Fin 10 → ℕ × ℕ × ℕ × ℕ :=
      ![(2,1,0,1), (2,1,0,0), (2,0,1,1), (1,0,2,0), (1,1,0,1),
        (1,1,0,0), (1,0,1,1), (0,0,2,0), (1,1,2,0), (0,1,2,0)]
    have hvalues : ∀ i, project (e i) = values i := by
      intro i
      fin_cases i <;> simp [project, e, values, b1, b2, b3, c1, c2, c3, d2, d3, d4]
    have hdistinct : ∀ i j, values i = values j → i = j := by
      intro i j
      fin_cases i <;> fin_cases j <;> decide
    intro i j hij
    apply hdistinct
    rw [← hvalues, ← hvalues, hij]
  have hc : ∀ i : Fin 10, coeff i ≠ 0 := by intro i; fin_cases i <;> decide
  simpa using support_card_linear_comb e coeff hinj hc

end FormalRelations

section ToeplitzHankelEvaluation

/-- Variable `x_m` for `m ≤ 6`, extended by zero for `m ≥ 7`. -/
noncomputable def thX (m : ℕ) : MvPolynomial (Fin 7) ℤ :=
  if h : m < 7 then MvPolynomial.X ⟨m, h⟩ else 0

/-- Toeplitz–Hankel determinant `b_n = det(x_{|i-j|} - x_{i+j+1})_{0 ≤ i, j < n}` in `ℤ[x₀, …, x₆]`. -/
noncomputable def thB (n : ℕ) : MvPolynomial (Fin 7) ℤ :=
  Matrix.det (Matrix.of fun i j : Fin n =>
    thX (Int.natAbs ((i.val : ℤ) - (j.val : ℤ))) - thX (i.val + j.val + 1))

/-- Toeplitz–Hankel determinant `c_n = det(x_{|i-j|} - x_{i+j+2})_{0 ≤ i, j < n}` in `ℤ[x₀, …, x₆]`. -/
noncomputable def thC (n : ℕ) : MvPolynomial (Fin 7) ℤ :=
  Matrix.det (Matrix.of fun i j : Fin n =>
    thX (Int.natAbs ((i.val : ℤ) - (j.val : ℤ))) - thX (i.val + j.val + 2))

/-- For `n ≥ 1`, the Toeplitz–Hankel determinant
`d_n = (1/2) det(x_{|i-j|} + x_{i+j})_{0 ≤ i, j < n}` with the factor `2` cancelled
from row `0` over `ℤ[x₀, …, x₆]`. At `n = 0` the empty determinant is `1`. -/
noncomputable def thD (n : ℕ) : MvPolynomial (Fin 7) ℤ :=
  Matrix.det (Matrix.of fun i j : Fin n =>
    if i.val = 0 then thX j.val
    else thX (Int.natAbs ((i.val : ℤ) - (j.val : ℤ))) + thX (i.val + j.val))

/-- The Toeplitz–Hankel evaluation algebra homomorphism
`ℤ[b_k, c_k, d_{k+1}] →ₐ[ℤ] ℤ[x₀, …, x₆]`. -/
noncomputable def evalTH : MvPolynomial SpanVar ℤ →ₐ[ℤ] MvPolynomial (Fin 7) ℤ :=
  MvPolynomial.aeval fun
    | SpanVar.b k => thB (k + 1)
    | SpanVar.c k => thC (k + 1)
    | SpanVar.d k => thD (k + 2)

private lemma thB_one : thB 1 = thX 0 - thX 1 := by
  simp [thB]

private lemma thC_one : thC 1 = thX 0 - thX 2 := by
  simp [thC]

private lemma thD_two : thD 2 = thX 0 * (thX 0 + thX 2) - 2 * thX 1 ^ 2 := by
  simp [thD, Matrix.det_fin_two]
  ring

private lemma thB_two :
    thB 2 = (thX 0 - thX 1) * (thX 0 - thX 3) - (thX 1 - thX 2) ^ 2 := by
  simp [thB, Matrix.det_fin_two]
  ring

private lemma thC_two :
    thC 2 = (thX 0 - thX 2) * (thX 0 - thX 4) - (thX 1 - thX 3) ^ 2 := by
  simp [thC, Matrix.det_fin_two]
  ring

private lemma thD_three :
    thD 3 =
      thX 0 * ((thX 0 + thX 2) * (thX 0 + thX 4) - (thX 1 + thX 3) ^ 2) -
      thX 1 * (2 * thX 1 * (thX 0 + thX 4) - 2 * thX 2 * (thX 1 + thX 3)) +
      thX 2 * (2 * thX 1 * (thX 1 + thX 3) - 2 * thX 2 * (thX 0 + thX 2)) := by
  simp [thD, Matrix.det_fin_three]
  ring

private lemma thB_three :
    thB 3 =
      (thX 0 - thX 1) * ((thX 0 - thX 3) * (thX 0 - thX 5) - (thX 1 - thX 4) ^ 2) -
      (thX 1 - thX 2) * ((thX 1 - thX 2) * (thX 0 - thX 5) - (thX 2 - thX 3) * (thX 1 - thX 4)) +
      (thX 2 - thX 3) * ((thX 1 - thX 2) * (thX 1 - thX 4) - (thX 2 - thX 3) * (thX 0 - thX 3)) := by
  simp [thB, Matrix.det_fin_three]
  ring

private lemma thC_three :
    thC 3 =
      (thX 0 - thX 2) * ((thX 0 - thX 4) * (thX 0 - thX 6) - (thX 1 - thX 5) ^ 2) -
      (thX 1 - thX 3) * ((thX 1 - thX 3) * (thX 0 - thX 6) - (thX 2 - thX 4) * (thX 1 - thX 5)) +
      (thX 2 - thX 4) * ((thX 1 - thX 3) * (thX 1 - thX 5) - (thX 2 - thX 4) * (thX 0 - thX 4)) := by
  simp [thC, Matrix.det_fin_three]
  ring

private def minorThree {R : Type*} [CommRing R] (a b c d e f g h i : R) : R :=
  a * e * i - a * f * h - b * d * i + b * f * g + c * d * h - c * e * g

set_option maxHeartbeats 1200000 in
private lemma thD_four :
    thD 4 =
      let a := thX 1 + thX 1
      let b := thX 0 + thX 2
      let c := thX 1 + thX 3
      let d := thX 2 + thX 4
      let e := thX 2 + thX 2
      let f := thX 0 + thX 4
      let g := thX 1 + thX 5
      let h := thX 3 + thX 3
      let i := thX 0 + thX 6
      (-1) ^ 0 * thX 0 * minorThree b c d c f g d g i +
      (-1) ^ 1 * thX 1 * minorThree a c d e f g h g i +
      (-1) ^ 2 * thX 2 * minorThree a b d e c g h d i +
      (-1) ^ 3 * thX 3 * minorThree a b c e c f h d g := by
  unfold thD
  rw [Matrix.det_succ_row_zero, Fin.sum_univ_four]
  simp only [Matrix.det_fin_three, Matrix.submatrix_apply]
  rfl

/-- The degree-6 syzygy `relR6` vanishes identically under Toeplitz–Hankel evaluation. -/
theorem evalTH_relR6 : evalTH relR6 = 0 := by
  unfold relR6 bVar cVar dVar evalTH
  simp only [map_add, map_sub, map_mul, map_pow, map_ofNat, MvPolynomial.aeval_X]
  rw [thB_one, thB_two, thC_one, thC_two, thD_two, thD_three]
  ring

-- For the two sizes needed here, use the determinants with a plus sign in
-- the Hankel part. The three product identities have degree at most six.
private noncomputable def plusTwo :=
  (thX 0 + thX 1) * (thX 0 + thX 3) - (thX 1 + thX 2) ^ 2

private noncomputable def plusThree :=
  (thX 0 + thX 1) * ((thX 0 + thX 3) * (thX 0 + thX 5) - (thX 1 + thX 4) ^ 2) -
  (thX 1 + thX 2) * ((thX 1 + thX 2) * (thX 0 + thX 5) - (thX 2 + thX 3) * (thX 1 + thX 4)) +
  (thX 2 + thX 3) * ((thX 1 + thX 2) * (thX 1 + thX 4) - (thX 2 + thX 3) * (thX 0 + thX 3))

private lemma paired_two :
    thC 2 * thD 2 + thC 1 * thD 3 = 2 * thB 2 * plusTwo := by
  rw [thB_two, thC_one, thC_two, thD_two, thD_three]
  unfold plusTwo
  ring

set_option maxHeartbeats 600000 in
private lemma paired_three :
    thC 3 * thD 3 + thC 2 * thD 4 = 2 * thB 3 * plusThree := by
  rw [thB_three, thC_two, thC_three, thD_three, thD_four]
  simp only [minorThree, plusThree]
  ring

private lemma paired_cross :
    2 * (thC 2 * thD 3) = thB 3 * plusTwo + thB 2 * plusThree := by
  rw [thB_two, thB_three, thC_two, thD_three]
  unfold plusTwo plusThree
  ring

/-- The 5-term degree-10 syzygy `relG 2` vanishes identically under Toeplitz–Hankel evaluation. -/
theorem evalTH_relG2 : evalTH (relG 2) = 0 := by
  unfold relG bVar cVar dVar evalTH
  simp only [map_add, map_sub, map_mul, map_pow, map_ofNat, MvPolynomial.aeval_X]
  change thB 3 ^ 2 * thC 2 * thD 2 + thB 3 ^ 2 * thC 1 * thD 3 +
    thB 2 ^ 2 * thC 3 * thD 3 + thB 2 ^ 2 * thC 2 * thD 4 -
    4 * thB 3 * thB 2 * thC 2 * thD 3 = 0
  linear_combination (thB 3)^2 * paired_two + (thB 2)^2 * paired_three -
    2 * thB 3 * thB 2 * paired_cross

/-- The 10-term degree-10 saturation syzygy `relR10` vanishes identically under
Toeplitz–Hankel evaluation. -/
theorem evalTH_relR10 : evalTH relR10 = 0 := by
  have hsat := congrArg evalTH saturation_R10
  simp only [map_sub, map_mul, map_pow, evalTH_relG2, evalTH_relR6, mul_zero, sub_self] at hsat
  have hb2_ne : evalTH (bVar 2) ≠ 0 := by
    unfold bVar evalTH
    simp only [MvPolynomial.aeval_X]
    change thB 2 ≠ 0
    rw [thB_two]
    intro h0
    have hev := congrArg (MvPolynomial.eval ![1, 0, 0, 0, 0, 0, 0]) h0
    norm_num [thX, Matrix.cons_val] at hev
  exact (mul_eq_zero.mp hsat.symm).resolve_left hb2_ne

end ToeplitzHankelEvaluation

section UniversalFiveTermSupport

/-- The coefficient slice of `F` at exponent `j` in variable `v`, with `v` stripped from
every monomial exponent. -/
noncomputable def coeffSlice (v : SpanVar) (j : ℕ) (F : MvPolynomial SpanVar ℚ) :
    MvPolynomial SpanVar ℚ :=
  ∑ d ∈ F.support.filter (fun d => d v = j),
    MvPolynomial.monomial (d - Finsupp.single v j) (F.coeff d)

private lemma coeffSlice_support_card (v : SpanVar) (j : ℕ) (F : MvPolynomial SpanVar ℚ) :
    (coeffSlice v j F).support.card = (F.support.filter (fun d => d v = j)).card := by
  unfold coeffSlice
  have hsupp :
      (∑ d ∈ F.support.filter (fun d => d v = j),
        MvPolynomial.monomial (d - Finsupp.single v j) (F.coeff d)).support =
      (F.support.filter (fun d => d v = j)).image (fun d => d - Finsupp.single v j) := by
    ext e
    rw [MvPolynomial.mem_support_iff, Finset.mem_image]
    simp only [Finset.mem_filter]
    rw [MvPolynomial.coeff_sum]
    simp only [MvPolynomial.coeff_monomial]
    constructor
    · intro hne
      by_contra hnot
      push Not at hnot
      apply hne
      refine Finset.sum_eq_zero fun d hd => ?_
      have hhd := Finset.mem_filter.mp hd
      have hne' : d - Finsupp.single v j ≠ e := hnot d hhd
      simp [hne']
    · rintro ⟨d, ⟨hd, hdv⟩, rfl⟩
      rw [Finset.sum_eq_single d]
      · simp [MvPolynomial.mem_support_iff.mp hd]
      · intro d' hd' hdd'
        have hd'v := (Finset.mem_filter.mp hd').2
        have hne' : d' - Finsupp.single v j ≠ d - Finsupp.single v j := by
          intro heq
          apply hdd'
          ext w
          have hw := DFunLike.congr_fun heq w
          by_cases hwv : w = v
          · subst hwv; rw [hd'v, hdv]
          · simp [Finsupp.tsub_apply, Finsupp.single_eq_of_ne hwv] at hw
            exact hw
        simp [hne']
      · intro hnot
        exact (hnot (Finset.mem_filter.mpr ⟨hd, hdv⟩)).elim
  rw [hsupp]
  refine Finset.card_image_of_injOn ?_
  intro d₁ hd₁ d₂ hd₂ heq
  have h1 := (Finset.mem_filter.mp hd₁).2
  have h2 := (Finset.mem_filter.mp hd₂).2
  ext w
  by_cases hwv : w = v
  · subst hwv; rw [h1, h2]
  · have hw := DFunLike.congr_fun heq w
    simp [Finsupp.tsub_apply, Finsupp.single_eq_of_ne hwv] at hw
    exact hw

private lemma coeffSlice_not_mem_var (v : SpanVar) (j : ℕ) (F : MvPolynomial SpanVar ℚ)
    {d : SpanVar →₀ ℕ} (hd : d ∈ (coeffSlice v j F).support) :
    d v = 0 := by
  unfold coeffSlice at hd
  rw [MvPolynomial.mem_support_iff, MvPolynomial.coeff_sum] at hd
  by_contra hne
  apply hd
  refine Finset.sum_eq_zero fun e he => ?_
  have hev := (Finset.mem_filter.mp he).2
  rw [MvPolynomial.coeff_monomial]
  have hne' : e - Finsupp.single v j ≠ d := by
    intro h
    have hv := DFunLike.congr_fun h v
    simp [Finsupp.tsub_apply, hev] at hv
    exact hne hv.symm
  simp [hne']

private lemma coeffSlice_var_le (v w : SpanVar) (hvw : w ≠ v) (j : ℕ)
    (F : MvPolynomial SpanVar ℚ) {d : SpanVar →₀ ℕ}
    (hd : d ∈ (coeffSlice v j F).support) (hw : d w ≠ 0) :
    ∃ e ∈ F.support, e w ≠ 0 := by
  unfold coeffSlice at hd
  rw [MvPolynomial.mem_support_iff, MvPolynomial.coeff_sum] at hd
  by_contra hnot
  push Not at hnot
  apply hd
  refine Finset.sum_eq_zero fun e he => ?_
  have heF := (Finset.mem_filter.mp he).1
  rw [MvPolynomial.coeff_monomial]
  have hne' : e - Finsupp.single v j ≠ d := by
    intro h
    have hval := DFunLike.congr_fun h w
    simp [Finsupp.tsub_apply, Finsupp.single_eq_of_ne hvw, hnot e heF] at hval
    exact hw hval.symm
  simp [hne']

private lemma sum_coeffSlice_mul_X_pow (v : SpanVar) (F : MvPolynomial SpanVar ℚ) (D : ℕ)
    (hD : ∀ d ∈ F.support, d v ≤ D) :
    ∑ j ∈ Finset.range (D + 1), coeffSlice v j F * (MvPolynomial.X v) ^ j = F := by
  unfold coeffSlice
  simp_rw [Finset.sum_mul]
  have hterm : ∀ j, ∀ d ∈ F.support.filter (fun d => d v = j),
      MvPolynomial.monomial (d - Finsupp.single v j) (F.coeff d) * (MvPolynomial.X v) ^ j =
        MvPolynomial.monomial d (F.coeff d) := by
    intro j d hd
    have hdv : d v = j := (Finset.mem_filter.mp hd).2
    rw [MvPolynomial.X, MvPolynomial.monomial_pow, MvPolynomial.monomial_mul, one_pow,
      mul_one]
    have hle : Finsupp.single v j ≤ d := Finsupp.single_le_iff.mpr hdv.ge
    rw [Finsupp.smul_single_one, tsub_add_cancel_of_le hle]
  calc ∑ j ∈ Finset.range (D + 1),
          ∑ d ∈ F.support.filter (fun d => d v = j),
            MvPolynomial.monomial (d - Finsupp.single v j) (F.coeff d) * (MvPolynomial.X v) ^ j
      = ∑ j ∈ Finset.range (D + 1),
          ∑ d ∈ F.support.filter (fun d => d v = j),
            MvPolynomial.monomial d (F.coeff d) := by
        refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun d hd => hterm j d hd
    _ = ∑ d ∈ F.support, MvPolynomial.monomial d (F.coeff d) := by
        refine Finset.sum_fiberwise_of_maps_to (s := F.support) (g := fun d => d v)
          (t := Finset.range (D + 1)) ?_ (fun d => MvPolynomial.monomial d (F.coeff d))
        intro d hd
        exact Finset.mem_range.mpr (Nat.lt_succ_of_le (hD d hd))
    _ = F := F.as_sum.symm

private lemma support_card_eq_sum_coeffSlice (v : SpanVar) (F : MvPolynomial SpanVar ℚ) (D : ℕ)
    (hD : ∀ d ∈ F.support, d v ≤ D) :
    F.support.card = ∑ j ∈ Finset.range (D + 1), (coeffSlice v j F).support.card := by
  simp_rw [coeffSlice_support_card]
  have h := Finset.card_eq_sum_card_fiberwise (f := fun d => d v) (s := F.support)
    (t := Finset.range (D + 1)) (fun d hd => Finset.mem_range.mpr (Nat.lt_succ_of_le (hD d hd)))
  exact h

private lemma two_le_support_card_of_prime_dvd {U : Type*} [CommRing U] [IsDomain U]
    [Algebra ℚ U] (eva : MvPolynomial SpanVar ℚ →ₐ[ℚ] U)
    (P : MvPolynomial SpanVar ℚ) (hP : eva P ≠ 0)
    (p : U) (hp : Prime p) (hndvd : ∀ v : SpanVar, ¬ p ∣ eva (MvPolynomial.X v))
    (hdvd : p ∣ eva P) :
    2 ≤ P.support.card := by
  by_contra hlt
  push Not at hlt
  have hpos : 1 ≤ P.support.card := by
    by_contra h0
    have hcard0 : P.support.card = 0 := by omega
    have hP0 : P = 0 := MvPolynomial.support_eq_empty.mp (Finset.card_eq_zero.mp hcard0)
    exact hP (by simp [hP0])
  have hcard1 : P.support.card = 1 := by omega
  rcases Finset.card_eq_one.mp hcard1 with ⟨d, hd⟩
  have hPeq : P = MvPolynomial.monomial d (P.coeff d) := by
    conv_lhs => rw [P.as_sum, hd, Finset.sum_singleton]
  have hcq : P.coeff d ≠ 0 := by
    rw [← MvPolynomial.mem_support_iff, hd]
    exact Finset.mem_singleton_self d
  have hevaP : eva P = algebraMap ℚ U (P.coeff d) * ∏ v ∈ d.support, eva (MvPolynomial.X v) ^ d v := by
    conv_lhs => rw [hPeq, MvPolynomial.monomial_eq, map_mul, ← MvPolynomial.algebraMap_eq,
      AlgHom.commutes]
    simp only [Finsupp.prod, map_prod, map_pow]
  rw [hevaP] at hdvd
  have hunit : IsUnit (algebraMap ℚ U (P.coeff d)) := (Ne.isUnit hcq).map (algebraMap ℚ U)
  have hdvd_prod : p ∣ ∏ v ∈ d.support, eva (MvPolynomial.X v) ^ d v :=
    (hp.dvd_or_dvd hdvd).resolve_left (fun h => hp.not_unit (isUnit_of_dvd_unit h hunit))
  rcases (hp.dvd_finsetProd_iff _).mp hdvd_prod with ⟨v, _, hdv⟩
  exact hndvd v (hp.dvd_of_dvd_pow hdv)

set_option maxHeartbeats 1600000 in
/-- **Universal five-term support bound.** Let `eva` evaluate the rational polynomial
ring on `SpanVar` in a unique factorization domain `U` over `ℚ`. Write
`B_m = eva (X (.b m))` and `p_m = b' m`, both indexed from zero. Thus `B_m` is
the image of `b_{m+1}`, and the corresponding prime in one-based notation is
`b'_{m+1}`. Suppose the following conditions hold.

1. All generator images are nonzero. For every `m ≥ 0`, the element `p_m` is prime
   and divides neither a generator image nor `p_{m+1}`.
2. Every nonzero polynomial in the kernel involves some `X (.b m)` with `m ≥ 1`.
3. For each `m ≥ 1`, the polynomial `gTilde m` in `U[T]` is primitive with leading
   coefficient `2 p_{m-1}` and constant coefficient `2 B_m p_m B_{m-1}`.
   Over the fraction field it has the root `B_{m-1} p_m / p_{m-1}` (`hConjRoot`).
4. Over the fraction field, `gTilde m` divides every polynomial in `U[T]` vanishing
   at `B_m` whose coefficients are images of polynomials omitting all `X (.b k)`
   with `k ≥ m`, for each `m ≥ 1` (`hDivFrac`).

Then every nonzero polynomial in the kernel has at least five monomials.
The bound requires no separate degree assumption on `gTilde m`. -/
theorem universal_five_term_support {U : Type*} [CommRing U] [IsDomain U]
    [UniqueFactorizationMonoid U] [Algebra ℚ U]
    (eva : MvPolynomial SpanVar ℚ →ₐ[ℚ] U)
    (b' : ℕ → U)
    (hX_ne : ∀ v : SpanVar, eva (MvPolynomial.X v) ≠ 0)
    (hPrime : ∀ m : ℕ, Prime (b' m))
    (hNotDvdGen : ∀ m : ℕ, ∀ v : SpanVar, ¬ b' m ∣ eva (MvPolynomial.X v))
    (hNotDvdNext : ∀ m : ℕ, ¬ b' m ∣ b' (m + 1))
    (hIndep : ∀ F : MvPolynomial SpanVar ℚ, F ≠ 0 → eva F = 0 →
      ∃ m ≥ 1, ∃ d ∈ F.support, d (SpanVar.b m) ≠ 0)
    (gTilde : ℕ → Polynomial U)
    (hPrim : ∀ m ≥ 1, (gTilde m).IsPrimitive)
    (hLead : ∀ m ≥ 1, (gTilde m).leadingCoeff = 2 * b' (m - 1))
    (hConst : ∀ m ≥ 1, (gTilde m).coeff 0 =
      2 * eva (MvPolynomial.X (SpanVar.b m)) * b' m * eva (MvPolynomial.X (SpanVar.b (m - 1))))
    (hDivFrac : ∀ m ≥ 1, ∀ (Fhat : Polynomial U),
      (∀ j, ∃ P : MvPolynomial SpanVar ℚ,
        (∀ k ≥ m, ∀ d ∈ P.support, d (SpanVar.b k) = 0) ∧ Fhat.coeff j = eva P) →
      Fhat.eval (eva (MvPolynomial.X (SpanVar.b m))) = 0 →
      (gTilde m).map (algebraMap U (FractionRing U)) ∣
        Fhat.map (algebraMap U (FractionRing U)))
    (hConjRoot : ∀ m ≥ 1,
      ((gTilde m).map (algebraMap U (FractionRing U))).eval
        ((algebraMap U (FractionRing U) (eva (MvPolynomial.X (SpanVar.b (m - 1))) * b' m)) /
          (algebraMap U (FractionRing U) (b' (m - 1)))) = 0) :
    ∀ F : MvPolynomial SpanVar ℚ, F ≠ 0 → eva F = 0 → 5 ≤ F.support.card := by
  -- Well-founded induction on support cardinality, then total degree.
  suffices h : ∀ s : ℕ, ∀ deg : ℕ, ∀ F : MvPolynomial SpanVar ℚ,
      F.support.card = s → F.totalDegree = deg → F ≠ 0 → eva F = 0 → 5 ≤ s by
    intro F hF hker
    exact h F.support.card F.totalDegree F rfl rfl hF hker
  intro s
  induction s using Nat.strong_induction_on with
  | h s ihs =>
    intro deg
    induction deg using Nat.strong_induction_on with
    | h deg ihdeg =>
      intro F hs hdeg hF hker
      -- Pick the largest index m ≥ 1 such that `b m` appears in `F`.
      obtain ⟨m₀, hm₀1, d₀, hd₀, hd₀m⟩ := hIndep F hF hker
      let idx : SpanVar → ℕ
        | .b k => k
        | _ => 0
      let bIdx : Finset ℕ := F.support.biUnion fun d => d.support.image idx
      have hm₀_mem : m₀ ∈ bIdx := by
        refine Finset.mem_biUnion.mpr ⟨d₀, hd₀, ?_⟩
        exact Finset.mem_image.mpr ⟨SpanVar.b m₀, Finsupp.mem_support_iff.mpr hd₀m, rfl⟩
      have hbIdx_ne : bIdx.Nonempty := ⟨m₀, hm₀_mem⟩
      let m := bIdx.max' hbIdx_ne
      have hm_mem : m ∈ bIdx := Finset.max'_mem bIdx hbIdx_ne
      have hm1 : 1 ≤ m := le_trans hm₀1 (Finset.le_max' bIdx m₀ hm₀_mem)
      have hno_above : ∀ k > m, ∀ d ∈ F.support, d (SpanVar.b k) = 0 := by
        intro k hk d hd
        by_contra hne
        have hk_mem : k ∈ bIdx :=
          Finset.mem_biUnion.mpr ⟨d, hd,
            Finset.mem_image.mpr ⟨SpanVar.b k, Finsupp.mem_support_iff.mpr hne, rfl⟩⟩
        exact absurd (Finset.le_max' bIdx k hk_mem) (not_le_of_gt hk)
      -- Let D be the maximum exponent of `b m` in `F`.
      have hFsupp_ne : F.support.Nonempty := MvPolynomial.support_nonempty.mpr hF
      let D := (F.support.image (fun d => d (SpanVar.b m))).max' (hFsupp_ne.image _)
      have hD_le : ∀ d ∈ F.support, d (SpanVar.b m) ≤ D := fun d hd =>
        Finset.le_max' _ _ (Finset.mem_image_of_mem (fun d : SpanVar →₀ ℕ => d (.b m)) hd)
      have hD_pos : 1 ≤ D := by
        rcases Finset.mem_biUnion.mp hm_mem with ⟨dm, hdm, hmem⟩
        rcases Finset.mem_image.mp hmem with ⟨v, hv, hvm⟩
        have hvb : v = SpanVar.b m := by
          cases v <;> simp [idx] at hvm ⊢ <;> omega
        rw [hvb] at hv
        exact le_trans (Nat.pos_of_ne_zero (Finsupp.mem_support_iff.mp hv)) (hD_le dm hdm)
      have hPD_ne : coeffSlice (SpanVar.b m) D F ≠ 0 := by
        have hmemD : D ∈ F.support.image (fun d => d (SpanVar.b m)) := Finset.max'_mem _ _
        rcases Finset.mem_image.mp hmemD with ⟨dD, hdD, hdDm⟩
        have hcard_pos : 0 < (coeffSlice (SpanVar.b m) D F).support.card := by
          rw [coeffSlice_support_card]
          exact Finset.card_pos.mpr ⟨dD, Finset.mem_filter.mpr ⟨hdD, hdDm⟩⟩
        exact MvPolynomial.support_nonempty.mp (Finset.card_pos.mp hcard_pos)
      -- If `coeffSlice (b m) 0 F = 0`, divide F by `X (b m)` to reduce totalDegree.
      by_cases hP0_zero : coeffSlice (SpanVar.b m) 0 F = 0
      · let F' : MvPolynomial SpanVar ℚ :=
          ∑ d ∈ F.support, MvPolynomial.monomial (d - Finsupp.single (SpanVar.b m) 1) (F.coeff d)
        have hpos_all : ∀ d ∈ F.support, 1 ≤ d (SpanVar.b m) := by
          intro d hd
          by_contra hlt
          have hdz : d (SpanVar.b m) = 0 := by omega
          have hcard0 : (coeffSlice (SpanVar.b m) 0 F).support.card = 0 := by simp [hP0_zero]
          rw [coeffSlice_support_card] at hcard0
          have hne0 : 0 < (F.support.filter (fun d => d (SpanVar.b m) = 0)).card :=
            Finset.card_pos.mpr ⟨d, Finset.mem_filter.mpr ⟨hd, hdz⟩⟩
          omega
        have hmul : F' * MvPolynomial.X (SpanVar.b m) = F := by
          unfold F'
          rw [Finset.sum_mul]
          calc ∑ d ∈ F.support,
                  MvPolynomial.monomial (d - Finsupp.single (SpanVar.b m) 1) (F.coeff d) *
                    MvPolynomial.X (SpanVar.b m)
              = ∑ d ∈ F.support, MvPolynomial.monomial d (F.coeff d) := by
                refine Finset.sum_congr rfl fun d hd => ?_
                rw [MvPolynomial.X, MvPolynomial.monomial_mul, mul_one]
                have hle : Finsupp.single (SpanVar.b m) 1 ≤ d :=
                  Finsupp.single_le_iff.mpr (hpos_all d hd)
                rw [tsub_add_cancel_of_le hle]
            _ = F := F.as_sum.symm
        have hF'_ne : F' ≠ 0 := by
          intro hzero
          apply hF
          rw [← hmul, hzero, zero_mul]
        have hF'_ker : eva F' = 0 := by
          have := congrArg eva hmul
          rw [map_mul, hker] at this
          exact (mul_eq_zero.mp this).resolve_right (hX_ne (SpanVar.b m))
        have hF'_card : F'.support.card = s := by
          rw [← hs, ← hmul, MvPolynomial.support_mul_X, Finset.card_map]
        have hF'_deg : F'.totalDegree < deg := by
          rw [← hdeg, ← hmul, MvPolynomial.totalDegree_mul_of_isDomain hF'_ne
            (MvPolynomial.X_ne_zero _), MvPolynomial.totalDegree_X]
          omega
        exact ihdeg F'.totalDegree hF'_deg F' hF'_card rfl hF'_ne hF'_ker
      have hP0_ne : coeffSlice (SpanVar.b m) 0 F ≠ 0 := hP0_zero
      have hcard_sum := support_card_eq_sum_coeffSlice (SpanVar.b m) F D hD_le
      -- Every slice has strictly smaller support card than F because both j=0 and j=D are nonempty.
      have hP0_card_pos : 0 < (coeffSlice (SpanVar.b m) 0 F).support.card :=
        Finset.card_pos.mpr (MvPolynomial.support_nonempty.mpr hP0_ne)
      have hPD_card_pos : 0 < (coeffSlice (SpanVar.b m) D F).support.card :=
        Finset.card_pos.mpr (MvPolynomial.support_nonempty.mpr hPD_ne)
      have hslice_lt : ∀ j ∈ Finset.range (D + 1), (coeffSlice (SpanVar.b m) j F).support.card < s := by
        intro j hj
        rw [← hs, hcard_sum]
        by_cases hj0 : j = 0
        · subst hj0
          have hpair : (coeffSlice (SpanVar.b m) 0 F).support.card +
              (coeffSlice (SpanVar.b m) D F).support.card ≤
              ∑ i ∈ Finset.range (D + 1), (coeffSlice (SpanVar.b m) i F).support.card := by
            have hsub : ({0, D} : Finset ℕ) ⊆ Finset.range (D + 1) := by
              intro x hx
              simp only [Finset.mem_insert, Finset.mem_singleton] at hx
              rcases hx with rfl | rfl <;> exact Finset.mem_range.mpr (by omega)
            calc _ = ∑ i ∈ ({0, D} : Finset ℕ), (coeffSlice (SpanVar.b m) i F).support.card := by
                  rw [Finset.sum_pair (by omega)]
              _ ≤ _ := Finset.sum_le_sum_of_subset hsub
          omega
        · have hpair : (coeffSlice (SpanVar.b m) 0 F).support.card +
              (coeffSlice (SpanVar.b m) j F).support.card ≤
              ∑ i ∈ Finset.range (D + 1), (coeffSlice (SpanVar.b m) i F).support.card := by
            have hsub : ({0, j} : Finset ℕ) ⊆ Finset.range (D + 1) := by
              intro x hx
              simp only [Finset.mem_insert, Finset.mem_singleton] at hx
              rcases hx with rfl | rfl
              · exact Finset.mem_range.mpr (by omega)
              · exact hj
            calc _ = ∑ i ∈ ({0, j} : Finset ℕ), (coeffSlice (SpanVar.b m) i F).support.card := by
                  rw [Finset.sum_pair (Ne.symm hj0)]
              _ ≤ _ := Finset.sum_le_sum_of_subset hsub
          omega
      -- If any nonzero slice is in ker eva, induction on support card already gives 5 ≤ s!
      by_cases hex_ker : ∃ j ∈ Finset.range (D + 1),
          coeffSlice (SpanVar.b m) j F ≠ 0 ∧ eva (coeffSlice (SpanVar.b m) j F) = 0
      · rcases hex_ker with ⟨j, hj, hne, hkj⟩
        have hlt := hslice_lt j hj
        have h5 := ihs _ hlt _ (coeffSlice (SpanVar.b m) j F) rfl rfl hne hkj
        omega
      push Not at hex_ker
      have hevaPD_ne : eva (coeffSlice (SpanVar.b m) D F) ≠ 0 :=
        hex_ker D (Finset.mem_range.mpr (Nat.lt_succ_self D)) hPD_ne
      have hevaP0_ne : eva (coeffSlice (SpanVar.b m) 0 F) ≠ 0 :=
        hex_ker 0 (Finset.mem_range.mpr (by omega)) hP0_ne
      -- Form Fhat ∈ U[T] and apply Gauss's Lemma.
      let Fhat : Polynomial U :=
        ∑ j ∈ Finset.range (D + 1),
          Polynomial.C (eva (coeffSlice (SpanVar.b m) j F)) * Polynomial.X ^ j
      have hFhat_coeff : ∀ j, Fhat.coeff j =
          if j < D + 1 then eva (coeffSlice (SpanVar.b m) j F) else 0 := by
        intro j
        unfold Fhat
        rw [Polynomial.finsetSum_coeff]
        simp only [Polynomial.coeff_C_mul, Polynomial.coeff_X_pow, mul_ite, mul_one, mul_zero]
        by_cases hj : j < D + 1
        · rw [if_pos hj, Finset.sum_eq_single j]
          · simp
          · intro i _ hij; simp [Ne.symm hij]
          · intro hnot; exact (hnot (Finset.mem_range.mpr hj)).elim
        · rw [if_neg hj]
          refine Finset.sum_eq_zero fun i hi => ?_
          have hil : i < D + 1 := Finset.mem_range.mp hi
          simp [show j ≠ i by omega]
      have hFhat_eval : Fhat.eval (eva (MvPolynomial.X (SpanVar.b m))) = 0 := by
        unfold Fhat
        rw [Polynomial.eval_finsetSum]
        simp only [Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow, Polynomial.eval_X]
        have hsum := congrArg eva (sum_coeffSlice_mul_X_pow (SpanVar.b m) F D hD_le)
        simp only [map_sum, map_mul, map_pow, hker] at hsum
        exact hsum
      have hFhat_div_frac :
          (gTilde m).map (algebraMap U (FractionRing U)) ∣
            Fhat.map (algebraMap U (FractionRing U)) := by
        refine hDivFrac m hm1 Fhat ?_ hFhat_eval
        intro j
        by_cases hj : j < D + 1
        · refine ⟨coeffSlice (SpanVar.b m) j F, ?_, by rw [hFhat_coeff, if_pos hj]⟩
          intro k hkm d hd
          by_cases hkeq : k = m
          · subst k; exact coeffSlice_not_mem_var (SpanVar.b m) j F hd
          · by_contra hne
            have hkm' : k > m := lt_of_le_of_ne hkm (Ne.symm hkeq)
            rcases coeffSlice_var_le (SpanVar.b m) (SpanVar.b k) (by simp [hkeq]) j F hd hne with
              ⟨e, he, hene⟩
            exact hene (hno_above k hkm' e he)
        · refine ⟨0, fun _ _ _ hd => by simp at hd, by rw [hFhat_coeff, if_neg hj, map_zero]⟩
      have hFhat_div : gTilde m ∣ Fhat := by
        letI : NormalizedGCDMonoid U := Nonempty.some inferInstance
        by_cases hz : Fhat = 0
        · rw [hz]
          exact dvd_zero _
        -- The content becomes a unit in the fraction field. Apply Gauss's lemma
        -- to the two primitive polynomials before restoring the content.
        have hcontent : algebraMap U (FractionRing U) Fhat.content ≠ 0 := by
          intro hzero
          apply hz
          apply Polynomial.content_eq_zero_iff.mp
          apply IsFractionRing.injective U (FractionRing U)
          rw [map_zero]
          exact hzero
        have hu := (Ne.isUnit hcontent).map Polynomial.C
        refine dvd_trans ?_ Fhat.primPart_dvd
        refine ((hPrim m hm1).dvd_iff_fraction_map_dvd_fraction_map
          (FractionRing U) Fhat.isPrimitive_primPart).mpr ?_
        rw [Fhat.eq_C_content_mul_primPart, Polynomial.map_mul, Polynomial.map_C] at hFhat_div_frac
        exact hu.dvd_mul_left.mp hFhat_div_frac
      rcases hFhat_div with ⟨Q, hQ⟩
      -- Compute leadingCoeff and coeff 0 of Fhat.
      have hFhat_deg : Fhat.natDegree = D := by
        apply le_antisymm
        · refine Polynomial.natDegree_le_iff_coeff_eq_zero.mpr fun j hj => ?_
          rw [hFhat_coeff, if_neg (by omega)]
        · exact Polynomial.le_natDegree_of_ne_zero (by rw [hFhat_coeff, if_pos (by omega)]; exact hevaPD_ne)
      have hFhat_lead : Fhat.leadingCoeff = eva (coeffSlice (SpanVar.b m) D F) := by
        rw [Polynomial.leadingCoeff, hFhat_deg, hFhat_coeff, if_pos (by omega)]
      have hFhat_c0 : Fhat.coeff 0 = eva (coeffSlice (SpanVar.b m) 0 F) := by
        rw [hFhat_coeff, if_pos (by omega)]
      -- Step 1: `b' (m - 1) ∣ eva (coeffSlice (b m) D F)` implies `2 ≤ (coeffSlice D).support.card`.
      have hlead_dvd : b' (m - 1) ∣ eva (coeffSlice (SpanVar.b m) D F) := by
        have hlc := congrArg Polynomial.leadingCoeff hQ
        rw [Polynomial.leadingCoeff_mul, hLead m hm1, hFhat_lead] at hlc
        exact ⟨2 * Q.leadingCoeff, by rw [hlc]; ring⟩
      have hcardD : 2 ≤ (coeffSlice (SpanVar.b m) D F).support.card :=
        two_le_support_card_of_prime_dvd eva _ hevaPD_ne (b' (m - 1))
          (hPrime (m - 1)) (hNotDvdGen (m - 1)) hlead_dvd
      -- Step 2: `b' m ∣ eva (coeffSlice (b m) 0 F)` implies `2 ≤ (coeffSlice 0).support.card`.
      have hc0_dvd : b' m ∣ eva (coeffSlice (SpanVar.b m) 0 F) := by
        have hc0 := congrArg (fun p : Polynomial U => p.coeff 0) hQ
        rw [Polynomial.mul_coeff_zero, hConst m hm1, hFhat_c0] at hc0
        exact ⟨2 * eva (MvPolynomial.X (SpanVar.b m)) *
          eva (MvPolynomial.X (SpanVar.b (m - 1))) * Q.coeff 0, by rw [hc0]; ring⟩
      have hcard0 : 2 ≤ (coeffSlice (SpanVar.b m) 0 F).support.card :=
        two_le_support_card_of_prime_dvd eva _ hevaP0_ne (b' m)
          (hPrime m) (hNotDvdGen m) hc0_dvd
      -- Step 3: At least one intermediate slice `1 ≤ j < D` is nonzero.
      have hmid : ∃ j ∈ Finset.Ioo 0 D, 1 ≤ (coeffSlice (SpanVar.b m) j F).support.card := by
        by_contra hno_mid
        push Not at hno_mid
        have hmid_zero : ∀ j ∈ Finset.Ioo 0 D, coeffSlice (SpanVar.b m) j F = 0 := by
          intro j hj
          have hlt1 := hno_mid j hj
          exact MvPolynomial.support_eq_empty.mp (Finset.card_eq_zero.mp (by omega))
        have hFhat_binom : Fhat =
            Polynomial.C (eva (coeffSlice (SpanVar.b m) 0 F)) +
            Polynomial.C (eva (coeffSlice (SpanVar.b m) D F)) * Polynomial.X ^ D := by
          ext j
          rw [hFhat_coeff, Polynomial.coeff_add, Polynomial.coeff_C, Polynomial.coeff_C_mul,
            Polynomial.coeff_X_pow]
          by_cases hj0 : j = 0
          · subst hj0
            have hD0 : (0 : ℕ) ≠ D := by omega
            simp [hD0]
          · by_cases hjD : j = D
            · subst hjD
              simp [hj0]
            · by_cases hjlt : j < D + 1
              · have hjmem : j ∈ Finset.Ioo 0 D := Finset.mem_Ioo.mpr ⟨by omega, by omega⟩
                simp [hjlt, hj0, hjD, hmid_zero j hjmem]
              · simp [hjlt, hj0, hjD]
        -- Evaluate `Fhat` at both roots in `FractionRing U`.
        let ι := algebraMap U (FractionRing U)
        have hFhat_map : Fhat.map ι =
            Polynomial.C (ι (eva (coeffSlice (SpanVar.b m) 0 F))) +
            Polynomial.C (ι (eva (coeffSlice (SpanVar.b m) D F))) * Polynomial.X ^ D := by
          rw [hFhat_binom]
          simp [Polynomial.map_add, Polynomial.map_mul, Polynomial.map_C, Polynomial.map_pow,
            Polynomial.map_X]
        let r₁ : FractionRing U := ι (eva (MvPolynomial.X (SpanVar.b m)))
        let r₂ : FractionRing U :=
          ι (eva (MvPolynomial.X (SpanVar.b (m - 1))) * b' m) / ι (b' (m - 1))
        have hr1 : (Fhat.map ι).eval r₁ = 0 := by
          have := congrArg ι hFhat_eval
          rw [map_zero] at this
          simpa [r₁, Polynomial.eval_map_apply] using this
        have hr2 : (Fhat.map ι).eval r₂ = 0 := by
          have hmap := congrArg (Polynomial.map ι) hQ
          rw [Polynomial.map_mul] at hmap
          rw [hmap, Polynomial.eval_mul, hConjRoot m hm1, zero_mul]
        rw [hFhat_map] at hr1 hr2
        simp only [Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C,
          Polynomial.eval_pow, Polynomial.eval_X] at hr1 hr2
        have hPD_frac_ne : ι (eva (coeffSlice (SpanVar.b m) D F)) ≠ 0 := by
          intro h0
          exact hevaPD_ne ((IsFractionRing.injective U (FractionRing U)) (h0.trans (map_zero ι).symm))
        have hpow_eq : r₁ ^ D = r₂ ^ D := by
          have hsub : ι (eva (coeffSlice (SpanVar.b m) D F)) * (r₁ ^ D - r₂ ^ D) = 0 := by
            linear_combination hr1 - hr2
          exact sub_eq_zero.mp ((mul_eq_zero.mp hsub).resolve_left hPD_frac_ne)
        have hbm1_ne : ι (b' (m - 1)) ≠ 0 := by
          intro h0
          exact (hPrime (m - 1)).ne_zero
            ((IsFractionRing.injective U (FractionRing U)) (h0.trans (map_zero ι).symm))
        have hpow_U_frac :
            ι (eva (MvPolynomial.X (SpanVar.b m)) ^ D * (b' (m - 1)) ^ D) =
              ι ((eva (MvPolynomial.X (SpanVar.b (m - 1))) * b' m) ^ D) := by
          have hmul := congrArg (fun z => z * (ι (b' (m - 1))) ^ D) hpow_eq
          dsimp only [r₁, r₂] at hmul
          rw [div_pow, div_mul_cancel₀ _ (pow_ne_zero D hbm1_ne)] at hmul
          simpa [map_mul, map_pow] using hmul
        have hpow_U :
            eva (MvPolynomial.X (SpanVar.b m)) ^ D * (b' (m - 1)) ^ D =
              (eva (MvPolynomial.X (SpanVar.b (m - 1))) * b' m) ^ D :=
          IsFractionRing.injective U (FractionRing U) hpow_U_frac
        have hdvd_lhs : b' (m - 1) ∣ (eva (MvPolynomial.X (SpanVar.b (m - 1))) * b' m) ^ D := by
          rw [← hpow_U]
          exact dvd_mul_of_dvd_right (dvd_pow_self _ (by omega)) _
        have hdvd_base : b' (m - 1) ∣ eva (MvPolynomial.X (SpanVar.b (m - 1))) * b' m :=
          (hPrime (m - 1)).dvd_of_dvd_pow hdvd_lhs
        rcases (hPrime (m - 1)).dvd_or_dvd hdvd_base with h1 | h2
        · exact hNotDvdGen (m - 1) (SpanVar.b (m - 1)) h1
        · have hm_eq : m - 1 + 1 = m := by omega
          apply hNotDvdNext (m - 1)
          rw [hm_eq]
          exact h2
      rcases hmid with ⟨j₀, hj₀, hcardj₀⟩
      have hj₀_bounds := Finset.mem_Ioo.mp hj₀
      have hsub : ({0, j₀, D} : Finset ℕ) ⊆ Finset.range (D + 1) := by
        intro x hx
        simp only [Finset.mem_insert, Finset.mem_singleton] at hx
        rcases hx with rfl | rfl | rfl <;> exact Finset.mem_range.mpr (by omega)
      have hsum_ge :
          (coeffSlice (SpanVar.b m) 0 F).support.card +
          (coeffSlice (SpanVar.b m) j₀ F).support.card +
          (coeffSlice (SpanVar.b m) D F).support.card ≤ s := by
        rw [← hs, hcard_sum]
        calc _ = ∑ i ∈ ({0, j₀, D} : Finset ℕ), (coeffSlice (SpanVar.b m) i F).support.card := by
              rw [Finset.sum_insert (by simp; omega), Finset.sum_pair (by omega)]
              ring
          _ ≤ ∑ i ∈ Finset.range (D + 1), (coeffSlice (SpanVar.b m) i F).support.card :=
              Finset.sum_le_sum_of_subset hsub
      omega

end UniversalFiveTermSupport

end TavisRudd.Papers.InitWorkingNotes.WeylSyzygyIdeal
