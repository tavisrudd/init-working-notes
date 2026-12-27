import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Topology.Algebra.InfiniteSum.Order
import Mathlib.Tactic

/-!
# Strict Quotient Monotonicity for Group Walk Moments and Heisenberg Excess

This module formalizes the strict monotonicity of closed-walk return weights under a
group quotient homomorphism and evaluates the exact length-4 signed-area defect on the
discrete Heisenberg quotient `H₃(ℤ) → ℤ²`:

1. **General quotient trace monotonicity** (`quotient_returnWeight_ge`,
   `quotient_returnWeight_gt_of_kernel_word`):
   For any group homomorphism `π : Γ →* Γ̄`, finite step alphabet `S` with generator map
   `gen : S → Γ`, and positive step weights `w : S → ℝ`, every `k`-step return weight
   satisfies `τ_{Γ̄}(k) ≥ τ_Γ(k)`, with strict inequality at any length `k₀` admitting
   a word in `S^{k₀}` evaluating to a nontrivial element of `ker π`.

2. **Finite series lower bound** (`quotient_logDet_partialSum_ge`):
   For nonnegative step weights, `c₀ > 0`, and `1 ≤ k₀ ≤ M`, the finite sum
   `∑_{k=1}^M (τ_{Γ̄}(k) - τ_Γ(k)) / (k c₀^k)` is at least its `k₀`th term.
   No convergence or operator-determinant identity is asserted here.

3. **Exact Heisenberg signed-area excess at length 4** (`heisenberg_fourStep_excess`,
   `heisenberg_logDet_lower_bound`):
   For `H₃(ℤ) → ℤ²` with the four unit-weight Harper steps `U, U⁻¹, V, V⁻¹`,
   `τ_{ℤ²}(4) = 36`, `τ_{H₃(ℤ)}(4) = 28`, and the excess equals `8`, giving the explicit
   lower bound `2 / c₀⁴ > 0` for all `c₀ > 0`.
-/

namespace TavisRudd.Papers.InitWorkingNotes.QuotientWalkMonotonicity

open scoped BigOperators

section GeneralQuotient

/-- Product of step weights along a length-`k` word `γ : Fin k → S`. -/
def wordWeight {S : Type*} (w : S → ℝ) {k : ℕ} (γ : Fin k → S) : ℝ :=
  ∏ i : Fin k, w (γ i)

/-- Evaluation of a length-`k` word `γ : Fin k → S` in a group `Γ` via `gen : S → Γ`. -/
def evalWord {S Γ : Type*} [Group Γ] (gen : S → Γ) {k : ℕ} (γ : Fin k → S) : Γ :=
  (List.ofFn (fun i => gen (γ i))).prod

private lemma map_evalWord {S Γ Γbar : Type*} [Group Γ] [Group Γbar]
    (π : Γ →* Γbar) (gen : S → Γ) {k : ℕ} (γ : Fin k → S) :
    π (evalWord gen γ) = evalWord (π ∘ gen) γ := by
  unfold evalWord
  rw [map_list_prod, List.map_ofFn]
  rfl

/-- Total weight of all closed `k`-step words evaluating to `1` in `Γ`. -/
noncomputable def returnWeight {S Γ : Type*} [Fintype S] [Group Γ] [DecidableEq Γ]
    (gen : S → Γ) (w : S → ℝ) (k : ℕ) : ℝ :=
  ∑ γ : Fin k → S, if evalWord gen γ = 1 then wordWeight w γ else 0

/-- For every group homomorphism `π : Γ →* Γ̄` and nonnegative step weights `w`, the
`k`-step return weight in `Γ̄` dominates that in `Γ`. -/
theorem quotient_returnWeight_ge {S Γ Γbar : Type*} [Fintype S]
    [Group Γ] [DecidableEq Γ] [Group Γbar] [DecidableEq Γbar]
    (π : Γ →* Γbar) (gen : S → Γ) (w : S → ℝ) (hw : ∀ s, 0 ≤ w s) (k : ℕ) :
    returnWeight gen w k ≤ returnWeight (π ∘ gen) w k := by
  unfold returnWeight
  refine Finset.sum_le_sum fun γ _ => ?_
  by_cases h1 : evalWord gen γ = 1
  · have h2 : evalWord (π ∘ gen) γ = 1 := by
      rw [← map_evalWord, h1, map_one]
    simp [h1, h2]
  · simp only [h1, ↓reduceIte]
    split_ifs
    · exact Finset.prod_nonneg fun i _ => hw (γ i)
    · exact le_rfl

/-- If `γ₀ : Fin k₀ → S` evaluates to a nontrivial element of `ker π` and all step weights
are strictly positive, then `returnWeight (π ∘ gen) w k₀ > returnWeight gen w k₀`. -/
theorem quotient_returnWeight_gt_of_kernel_word {S Γ Γbar : Type*} [Fintype S]
    [Group Γ] [DecidableEq Γ] [Group Γbar] [DecidableEq Γbar]
    (π : Γ →* Γbar) (gen : S → Γ) (w : S → ℝ) (hw : ∀ s, 0 < w s)
    {k₀ : ℕ} (γ₀ : Fin k₀ → S)
    (hker : evalWord (π ∘ gen) γ₀ = 1) (hne : evalWord gen γ₀ ≠ 1) :
    returnWeight gen w k₀ < returnWeight (π ∘ gen) w k₀ := by
  unfold returnWeight
  refine Finset.sum_lt_sum ?_ ⟨γ₀, Finset.mem_univ γ₀, ?_⟩
  · intro γ _
    by_cases h1 : evalWord gen γ = 1
    · have h2 : evalWord (π ∘ gen) γ = 1 := by rw [← map_evalWord, h1, map_one]
      simp [h1, h2]
    · simp only [h1, ↓reduceIte]
      split_ifs
      · exact Finset.prod_nonneg fun i _ => (hw (γ i)).le
      · exact le_rfl
  · simp only [hne, ↓reduceIte, hker]
    exact Finset.prod_pos fun i _ => hw (γ₀ i)

/-- Every partial sum of the quotient log-determinant defect series through `M ≥ k₀` is
bounded below by its `k₀`-th term. -/
theorem quotient_logDet_partialSum_ge {S Γ Γbar : Type*} [Fintype S]
    [Group Γ] [DecidableEq Γ] [Group Γbar] [DecidableEq Γbar]
    (π : Γ →* Γbar) (gen : S → Γ) (w : S → ℝ) (hw : ∀ s, 0 ≤ w s)
    {c₀ : ℝ} (hc₀ : 0 < c₀) {k₀ M : ℕ} (hk₀ : 1 ≤ k₀) (hM : k₀ ≤ M) :
    (returnWeight (π ∘ gen) w k₀ - returnWeight gen w k₀) / ((k₀ : ℝ) * c₀ ^ k₀) ≤
      ∑ k ∈ Finset.Icc 1 M,
        (returnWeight (π ∘ gen) w k - returnWeight gen w k) / ((k : ℝ) * c₀ ^ k) := by
  have hmem : k₀ ∈ Finset.Icc 1 M := Finset.mem_Icc.mpr ⟨hk₀, hM⟩
  refine Finset.single_le_sum (f := fun k =>
      (returnWeight (π ∘ gen) w k - returnWeight gen w k) / ((k : ℝ) * c₀ ^ k)) ?_ hmem
  intro k hk
  have hdiff : 0 ≤ returnWeight (π ∘ gen) w k - returnWeight gen w k :=
    sub_nonneg.mpr (quotient_returnWeight_ge π gen w hw k)
  have hden : 0 ≤ (k : ℝ) * c₀ ^ k :=
    mul_nonneg (Nat.cast_nonneg k) (pow_nonneg hc₀.le k)
  exact div_nonneg hdiff hden

end GeneralQuotient

section DiscreteHeisenberg

/-- The discrete Heisenberg group `H₃(ℤ)` represented by integer triples `(x, y, z)` with
multiplication `(x₁, y₁, z₁) * (x₂, y₂, z₂) = (x₁ + x₂, y₁ + y₂, z₁ + z₂ + x₁ y₂)`. -/
@[ext]
structure Heisenberg3 where
  /-- First abelian coordinate. -/
  x : ℤ
  /-- Second abelian coordinate. -/
  y : ℤ
  /-- Central signed-area coordinate. -/
  z : ℤ
deriving DecidableEq

instance : Group Heisenberg3 where
  one := ⟨0, 0, 0⟩
  mul a b := ⟨a.x + b.x, a.y + b.y, a.z + b.z + a.x * b.y⟩
  inv a := ⟨-a.x, -a.y, -a.z + a.x * a.y⟩
  mul_assoc a b c := by
    ext
    · change (a.x + b.x) + c.x = a.x + (b.x + c.x)
      ring
    · change (a.y + b.y) + c.y = a.y + (b.y + c.y)
      ring
    · change (a.z + b.z + a.x * b.y) + c.z + (a.x + b.x) * c.y =
        a.z + (b.z + c.z + b.x * c.y) + a.x * (b.y + c.y)
      ring
  one_mul a := by
    ext
    · change 0 + a.x = a.x
      ring
    · change 0 + a.y = a.y
      ring
    · change 0 + a.z + 0 * a.y = a.z
      ring
  mul_one a := by
    ext
    · change a.x + 0 = a.x
      ring
    · change a.y + 0 = a.y
      ring
    · change a.z + 0 + a.x * 0 = a.z
      ring
  inv_mul_cancel a := by
    ext
    · change -a.x + a.x = 0
      ring
    · change -a.y + a.y = 0
      ring
    · change (-a.z + a.x * a.y) + a.z + (-a.x) * a.y = 0
      ring

/-- The abelianization quotient homomorphism `H₃(ℤ) →* Multiplicative (ℤ × ℤ)`. -/
def heisenbergAb : Heisenberg3 →* Multiplicative (ℤ × ℤ) where
  toFun a := Multiplicative.ofAdd (a.x, a.y)
  map_one' := rfl
  map_mul' a b := by
    change Multiplicative.ofAdd (a.x + b.x, a.y + b.y) =
      Multiplicative.ofAdd (a.x, a.y) * Multiplicative.ofAdd (b.x, b.y)
    rw [← ofAdd_add]
    rfl

/-- The four Harper step directions `U, U⁻¹, V, V⁻¹` indexed by `Fin 4`. -/
def harperGen : Fin 4 → Heisenberg3
  | 0 => ⟨1, 0, 0⟩
  | 1 => ⟨-1, 0, 0⟩
  | 2 => ⟨0, 1, 0⟩
  | 3 => ⟨0, -1, 0⟩

/-- Exact count of closed 4-step Harper words in `H₃(ℤ)` (`28`) and in `ℤ²` (`36`). -/
theorem heisenberg_fourStep_counts :
    (Finset.univ.filter fun γ : Fin 4 → Fin 4 => evalWord harperGen γ = 1).card = 28 ∧
    (Finset.univ.filter fun γ : Fin 4 → Fin 4 => evalWord (heisenbergAb ∘ harperGen) γ = 1).card = 36 := by
  decide

/-- The exact 4-step return-weight excess between `ℤ²` and `H₃(ℤ)` with unit Harper weights
equals `8`. -/
theorem heisenberg_fourStep_excess :
    returnWeight (heisenbergAb ∘ harperGen) (fun _ => (1 : ℝ)) 4 -
      returnWeight harperGen (fun _ => (1 : ℝ)) 4 = 8 := by
  have h1 : returnWeight harperGen (fun _ => (1 : ℝ)) 4 =
      ((Finset.univ.filter fun γ : Fin 4 → Fin 4 => evalWord harperGen γ = 1).card : ℝ) := by
    unfold returnWeight wordWeight
    simp
  have h2 : returnWeight (heisenbergAb ∘ harperGen) (fun _ => (1 : ℝ)) 4 =
      ((Finset.univ.filter fun γ : Fin 4 → Fin 4 => evalWord (heisenbergAb ∘ harperGen) γ = 1).card : ℝ) := by
    unfold returnWeight wordWeight
    simp
  rw [h1, h2, heisenberg_fourStep_counts.1, heisenberg_fourStep_counts.2]
  norm_num

/-- Explicit lower bound `2 / c₀⁴` for every truncation `M ≥ 4` of the Heisenberg-vs-`ℤ²`
log-determinant defect series at any `c₀ > 0`. -/
theorem heisenberg_logDet_lower_bound {c₀ : ℝ} (hc₀ : 0 < c₀) {M : ℕ} (hM : 4 ≤ M) :
    2 / c₀ ^ 4 ≤
      ∑ k ∈ Finset.Icc 1 M,
        (returnWeight (heisenbergAb ∘ harperGen) (fun _ => (1 : ℝ)) k -
          returnWeight harperGen (fun _ => (1 : ℝ)) k) / ((k : ℝ) * c₀ ^ k) := by
  have h := quotient_logDet_partialSum_ge heisenbergAb harperGen (fun _ => (1 : ℝ))
    (fun _ => zero_le_one) hc₀ (k₀ := 4) (M := M) (by omega) hM
  rw [heisenberg_fourStep_excess] at h
  have hsimp : (8 : ℝ) / ((4 : ℕ) * c₀ ^ 4) = 2 / c₀ ^ 4 := by
    push_cast
    ring
  rwa [hsimp] at h

end DiscreteHeisenberg

end TavisRudd.Papers.InitWorkingNotes.QuotientWalkMonotonicity
