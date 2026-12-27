import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Polynomial.Basic
import Mathlib.Data.Nat.Choose.Factorization
import Mathlib.Algebra.Polynomial.Coeff
import Mathlib.Data.Nat.Log
import Mathlib.Data.ZMod.Basic
import Mathlib.NumberTheory.Padics.PadicVal.Basic
import Mathlib.Tactic
import TavisRudd.Papers.InitWorkingNotes.Algebra.TraceKernelPolarizability

/-!
# Minimal Killing Modules, Norm-Annihilation Exponents, and Exact-Tower Plateaus

This module formalizes three unconditional algebraic results on finite group cohomology
and `p`-power torsion towers:

1. **Exact connecting map and minimal killing module bound**
   (`exact_connecting_map`, `card_killing_module_ge`, `pullback_fixed_quotient`):
   For any short exact sequence `0 → M → E → Q → 0` of `G`-modules, the kernel of
   `H¹(G, M) → H¹(G, E)` equals the image of the connecting homomorphism `δ : Q^G → H¹(G, M)`.
   Consequently:
   - Every finite killing module `E ⊇ M` killing `U = ker(H¹(G, M) → H¹(G, E))` satisfies
     `|M| · |U| ≤ |E|`.
   - The preimage `E₀ = π⁻¹(Q^G)` kills exactly the classes killed by `E`.
     Every natural number that annihilates `E` also annihilates `E₀`.

2. **Sharp minimal norm-annihilation exponent**
   (`padicValNat_choose_prime_pow`, `norm_annihilates_iff`):
   For a prime `p` and integers `e ≥ 1`, `r ≥ 1`, the `p^d`-norm operator
   `N_d(X) = ∑_{j=0}^{p^d - 1} (1 + X)^j` annihilates `(ℤ / p^e ℤ)[X] / (X^r)` if and only
   if `d ≥ e + ⌊log_p r⌋`.

3. **Abstract exact-tower plateau criterion** (`exact_tower_plateau_iff_rank_zero`):
   In any exact `p`-power tower whose `m`-th level has size
   `p^{r m} · |C / p^m C| · |T[p^m]|` with finite `C` and `T` killed by `p^e`, a plateau
   `|S_{m+1}| = |S_m|` at any level `m ≥ e` holds if and only if the free rank `r` is zero.
-/

namespace TavisRudd.Papers.InitWorkingNotes.MinimalKillingModule

open scoped BigOperators Classical
open TavisRudd.Papers.InitWorkingNotes.TraceKernelPolarizability

section KillingModules

variable {G M E Q : Type*} [Group G]
  [AddCommGroup M] [DistribMulAction G M]
  [AddCommGroup E] [DistribMulAction G E]
  [AddCommGroup Q] [DistribMulAction G Q]

/-- The additive subgroup `Q^G` of `G`-fixed points in a `G`-module `Q`. -/
def fixedSubgroup (G Q : Type*) [Group G] [AddCommGroup Q] [DistribMulAction G Q] :
    AddSubgroup Q where
  carrier := { q : Q | ∀ g : G, g • q = q }
  zero_mem' := fun g => smul_zero g
  add_mem' := fun h₁ h₂ g => by rw [smul_add, h₁ g, h₂ g]
  neg_mem' := fun h g => by rw [smul_neg, h g]

private theorem map_vanishes_iff (ι : M →+ E)
    (hι_eq : ∀ (g : G) m, ι (g • m) = g • ι m) (c : Cocycle1 G M) :
    H1.map ι hι_eq (QuotientAddGroup.mk c) = 0 ↔
      ∃ e : E, ∀ g : G, g • e - e = ι (c g) := by
  let d : Cocycle1 G E :=
    ⟨fun g => ι (c g), fun g h => by
      change ι (c.toFun (g * h)) = ι (c.toFun g) + g • ι (c.toFun h)
      rw [c.map_mul', map_add, hι_eq]⟩
  change (QuotientAddGroup.mk d : H1 G E) = 0 ↔ _
  rw [QuotientAddGroup.eq_zero_iff]
  constructor
  · rintro ⟨e, he⟩
    exact ⟨e, fun g => DFunLike.congr_fun he g⟩
  · rintro ⟨e, he⟩
    exact ⟨e, DFunLike.ext _ _ he⟩

private theorem lift_exists
    (ι : M →+ E) (hι_inj : Function.Injective ι) (hι_eq : ∀ (g : G) m, ι (g • m) = g • ι m)
    (π : E →+ Q) (hπ_surj : Function.Surjective π) (hπ_eq : ∀ (g : G) e, π (g • e) = g • π e)
    (hexact : ∀ e : E, π e = 0 ↔ e ∈ Set.range ι) :
    ∀ q : fixedSubgroup G Q, ∃ c : Cocycle1 G M,
      ∀ g : G, ι (c g) = g • Classical.choose (hπ_surj q.1) - Classical.choose (hπ_surj q.1) := by
  intro q
  let e := Classical.choose (hπ_surj q.1)
  have he : π e = q.1 := Classical.choose_spec (hπ_surj q.1)
  have hc : ∀ g : G, ∃ m : M, ι m = g • e - e := by
    intro g
    apply (hexact _).mp
    rw [map_sub, hπ_eq, he, q.2 g, sub_self]
  choose c h using hc
  refine ⟨⟨c, fun g k => ?_⟩, h⟩
  apply hι_inj
  rw [h, map_add, hι_eq, h, h, smul_sub, mul_smul]
  abel

/-- The connecting homomorphism `δ : Q^G →+ H¹(G, M)` associated to a short exact sequence
`0 → M → E → Q → 0` of `G`-modules. -/
noncomputable def connectingHom
    (ι : M →+ E) (hι_inj : Function.Injective ι) (hι_eq : ∀ (g : G) m, ι (g • m) = g • ι m)
    (π : E →+ Q) (hπ_surj : Function.Surjective π) (hπ_eq : ∀ (g : G) e, π (g • e) = g • π e)
    (hexact : ∀ e : E, π e = 0 ↔ e ∈ Set.range ι) :
    fixedSubgroup G Q →+ H1 G M := by
  let L := lift_exists ι hι_inj hι_eq π hπ_surj hπ_eq hexact
  let c (q : fixedSubgroup G Q) := Classical.choose (L q)
  let e (q : fixedSubgroup G Q) := Classical.choose (hπ_surj q.1)
  have he (q : fixedSubgroup G Q) : π (e q) = q.1 := Classical.choose_spec (hπ_surj q.1)
  have hc (q : fixedSubgroup G Q) (g : G) : ι (c q g) = g • e q - e q :=
    Classical.choose_spec (L q) g
  refine AddMonoidHom.mk' (fun q => (QuotientAddGroup.mk (c q) : H1 G M)) ?_
  intro x y
  change (QuotientAddGroup.mk (c (x + y)) : H1 G M) = QuotientAddGroup.mk (c x + c y)
  rw [QuotientAddGroup.eq_iff_sub_mem]
  have h : π (e (x + y) - (e x + e y)) = 0 := by
    rw [map_sub, map_add, he, he, he]
    exact sub_self _
  obtain ⟨m, hm⟩ := (hexact _).mp h
  refine ⟨m, DFunLike.ext _ _ fun g => ?_⟩
  change g • m - m = c (x + y) g - (c x g + c y g)
  apply hι_inj
  rw [map_sub, hι_eq, hm, map_sub, map_add, hc, hc, hc, smul_sub, smul_add]
  abel

/-- Exactness at `H¹(G, M)`: a cohomology class vanishes in `H¹(G, E)` if and only if it lies
in the image of the connecting homomorphism `δ : Q^G →+ H¹(G, M)`. -/
theorem exact_connecting_map
    (ι : M →+ E) (hι_inj : Function.Injective ι) (hι_eq : ∀ (g : G) m, ι (g • m) = g • ι m)
    (π : E →+ Q) (hπ_surj : Function.Surjective π) (hπ_eq : ∀ (g : G) e, π (g • e) = g • π e)
    (hexact : ∀ e : E, π e = 0 ↔ e ∈ Set.range ι) (u : H1 G M) :
    H1.map ι hι_eq u = 0 ↔
      u ∈ Set.range (connectingHom ι hι_inj hι_eq π hπ_surj hπ_eq hexact) := by
  let L := lift_exists ι hι_inj hι_eq π hπ_surj hπ_eq hexact
  let d (q : fixedSubgroup G Q) := Classical.choose (L q)
  let a (q : fixedSubgroup G Q) := Classical.choose (hπ_surj q.1)
  have ha (q : fixedSubgroup G Q) : π (a q) = q.1 := Classical.choose_spec (hπ_surj q.1)
  have hd (q : fixedSubgroup G Q) (g : G) : ι (d q g) = g • a q - a q :=
    Classical.choose_spec (L q) g
  constructor
  · refine QuotientAddGroup.induction_on u fun c => ?_
    rw [map_vanishes_iff]
    rintro ⟨e, he⟩
    have hfix : ∀ g : G, g • π e = π e := by
      intro g
      have h := congrArg π (he g)
      rw [map_sub, hπ_eq, (hexact _).mpr ⟨c g, rfl⟩] at h
      exact sub_eq_zero.mp h
    let q : fixedSubgroup G Q := ⟨π e, hfix⟩
    refine ⟨q, ?_⟩
    change (QuotientAddGroup.mk (d q) : H1 G M) = QuotientAddGroup.mk c
    rw [QuotientAddGroup.eq_iff_sub_mem]
    have h : π (a q - e) = 0 := by rw [map_sub, ha]; exact sub_self _
    obtain ⟨m, hm⟩ := (hexact _).mp h
    refine ⟨m, DFunLike.ext _ _ fun g => ?_⟩
    change g • m - m = d q g - c g
    apply hι_inj
    rw [map_sub, hι_eq, hm, map_sub, hd, ← he, smul_sub]
    abel
  · rintro ⟨q, rfl⟩
    exact (map_vanishes_iff ι hι_eq (d q)).mpr ⟨a q, fun g => (hd q g).symm⟩

/-- **Minimal Killing Module Lower Bound:**
For a short exact sequence `0 → M → E → Q → 0` of finite `G`-modules with a finite
kernel `U = ker(H¹(G, M) → H¹(G, E))`, we have `|M| · |U| ≤ |E|`. -/
theorem card_killing_module_ge [Fintype M] [Fintype E] [Fintype Q]
    (ι : M →+ E) (hι_inj : Function.Injective ι) (hι_eq : ∀ (g : G) m, ι (g • m) = g • ι m)
    (π : E →+ Q) (hπ_surj : Function.Surjective π) (hπ_eq : ∀ (g : G) e, π (g • e) = g • π e)
    (hexact : ∀ e : E, π e = 0 ↔ e ∈ Set.range ι)
    [Fintype (H1.map ι hι_eq).ker] :
    Fintype.card M * Fintype.card (H1.map ι hι_eq).ker ≤ Fintype.card E := by
  classical
  -- Step 1: `|E| = |M| * |Q|`.
  have hker_eq : π.ker = ι.range := by
    ext e
    exact hexact e
  have hE_card : Fintype.card E = Fintype.card M * Fintype.card Q := by
    have hquot : Fintype.card (E ⧸ π.ker) = Fintype.card Q :=
      Fintype.card_congr (QuotientAddGroup.quotientKerEquivOfSurjective π hπ_surj).toEquiv
    have hker_card : Fintype.card π.ker = Fintype.card M := by
      rw [← Nat.card_eq_fintype_card, ← Nat.card_eq_fintype_card, hker_eq]
      let f : M → ι.range := fun m => ⟨ι m, ⟨m, rfl⟩⟩
      have hf : Function.Bijective f := by
        refine ⟨fun _ _ h => hι_inj (congrArg Subtype.val h), ?_⟩
        rintro ⟨_, m, rfl⟩
        exact ⟨m, rfl⟩
      exact Nat.card_congr (Equiv.ofBijective f hf).symm
    have hlag' : Fintype.card E = Fintype.card (E ⧸ π.ker) * Fintype.card π.ker := by
      simpa only [Nat.card_eq_fintype_card] using
        AddSubgroup.card_eq_card_quotient_mul_card_addSubgroup π.ker
    rw [hlag', hquot, hker_card, mul_comm]
  -- Step 2: `δ : Q^G →+ ker(H¹(G, M) → H¹(G, E))` is surjective, so `|U| ≤ |Q^G| ≤ |Q|`.
  let δ := connectingHom ι hι_inj hι_eq π hπ_surj hπ_eq hexact
  have hδ_mem : ∀ q : fixedSubgroup G Q, δ q ∈ (H1.map ι hι_eq).ker := fun q =>
    (exact_connecting_map ι hι_inj hι_eq π hπ_surj hπ_eq hexact (δ q)).mpr ⟨q, rfl⟩
  let δ' : fixedSubgroup G Q → (H1.map ι hι_eq).ker := fun q => ⟨δ q, hδ_mem q⟩
  have hδ'_surj : Function.Surjective δ' := by
    rintro ⟨u, hu⟩
    rcases (exact_connecting_map ι hι_inj hι_eq π hπ_surj hπ_eq hexact u).mp hu with ⟨q, hq⟩
    exact ⟨q, Subtype.ext hq⟩
  have hU_le_Qfix : Fintype.card (H1.map ι hι_eq).ker ≤ Fintype.card (fixedSubgroup G Q) :=
    Fintype.card_le_of_surjective δ' hδ'_surj
  have hQfix_le_Q : Fintype.card (fixedSubgroup G Q) ≤ Fintype.card Q :=
    Fintype.card_le_of_injective Subtype.val Subtype.val_injective
  rw [hE_card]
  exact Nat.mul_le_mul_left (Fintype.card M) (le_trans hU_le_Qfix hQfix_le_Q)

/-- The additive subgroup of elements of `E` whose images under the equivariant
homomorphism `π` are fixed by every element of `G`. -/
def fixedPullback (π : E →+ Q) (_hπ_eq : ∀ (g : G) e, π (g • e) = g • π e) : AddSubgroup E where
  carrier := { e : E | ∀ g : G, g • π e = π e }
  zero_mem' := fun g => by simp
  add_mem' := fun h₁ h₂ g => by simp [map_add, smul_add, h₁ g, h₂ g]
  neg_mem' := fun h g => by simp [map_neg, smul_neg, h g]

instance (π : E →+ Q) (hπ_eq : ∀ (g : G) e, π (g • e) = g • π e) :
    DistribMulAction G (fixedPullback π hπ_eq) where
  smul g e := ⟨g • e.1, fun h => by
    rw [hπ_eq, e.2 g, e.2 h]⟩
  one_smul e := Subtype.ext (one_smul G e.1)
  mul_smul g h e := Subtype.ext (mul_smul g h e.1)
  smul_zero g := Subtype.ext (smul_zero g)
  smul_add g e₁ e₂ := Subtype.ext (smul_add g e₁.1 e₂.1)

/-- Given a short exact sequence `0 → M → E → Q → 0` of `G`-modules, put
`E₀ = π⁻¹(Q^G)`. A class in `H¹(G, M)` vanishes in `H¹(G, E₀)` exactly when it
vanishes in `H¹(G, E)`. Every natural number annihilating `E` also annihilates `E₀`. -/
theorem pullback_fixed_quotient
    (ι : M →+ E) (_hι_inj : Function.Injective ι) (hι_eq : ∀ (g : G) m, ι (g • m) = g • ι m)
    (π : E →+ Q) (_hπ_surj : Function.Surjective π) (hπ_eq : ∀ (g : G) e, π (g • e) = g • π e)
    (hexact : ∀ e : E, π e = 0 ↔ e ∈ Set.range ι) :
    let E₀ := fixedPullback π hπ_eq
    let ι₀ : M →+ E₀ :=
      { toFun := fun m => ⟨ι m, fun g => by rw [(hexact (ι m)).mpr ⟨m, rfl⟩, smul_zero]⟩
        map_zero' := Subtype.ext (map_zero ι)
        map_add' := fun m₁ m₂ => Subtype.ext (map_add ι m₁ m₂) }
    have hι₀_eq : ∀ (g : G) m, ι₀ (g • m) = g • ι₀ m := fun g m => Subtype.ext (hι_eq g m)
    (∀ u : H1 G M, H1.map ι₀ hι₀_eq u = 0 ↔ H1.map ι hι_eq u = 0) ∧
    (∀ n : ℕ, (∀ e : E, n • e = 0) → ∀ e : E₀, n • e = 0) := by
  intro E₀ ι₀ hι₀_eq
  refine ⟨?_, fun n hn e => Subtype.ext (hn e.1)⟩
  intro u
  refine QuotientAddGroup.induction_on u fun c => ?_
  rw [map_vanishes_iff, map_vanishes_iff]
  constructor
  · rintro ⟨e, he⟩
    exact ⟨e.1, fun g => congrArg Subtype.val (he g)⟩
  · rintro ⟨e, he⟩
    have hfix : ∀ g : G, g • π e = π e := by
      intro g
      have h := congrArg π (he g)
      rw [map_sub, hπ_eq, (hexact _).mpr ⟨c g, rfl⟩] at h
      exact sub_eq_zero.mp h
    exact ⟨⟨e, hfix⟩, fun g => Subtype.ext (he g)⟩

end KillingModules

section NormAnnihilationExponent

/-- For any prime `p`, `d : ℕ`, and `m < p^d`, the binomial coefficient `C(p^d - 1, m)` is
not divisible by `p`. -/
theorem not_prime_dvd_choose_prime_pow_sub_one {p d m : ℕ} (hp : Nat.Prime p) (hm : m < p ^ d) :
    ¬ p ∣ (p ^ d - 1).choose m := by
  have hpos : 0 < p ^ d := pow_pos hp.pos d
  have hk : m + 1 ≤ p ^ d := hm
  have hch : (p ^ d - 1).choose m ≠ 0 := (Nat.choose_pos (by omega)).ne'
  have h := Nat.add_one_mul_choose_eq (p ^ d - 1) m
  rw [Nat.sub_add_cancel hpos] at h
  have hfac := congrArg (fun n : ℕ => n.factorization p) h
  rw [Nat.factorization_mul hpos.ne' hch,
    Nat.factorization_mul (Nat.choose_pos hk).ne' (Nat.succ_ne_zero m),
    Finsupp.add_apply, Finsupp.add_apply, Nat.factorization_pow_self hp,
    Nat.factorization_choose_prime_pow_add_factorization hp hk (Nat.succ_ne_zero m)] at hfac
  have hz : ((p ^ d - 1).choose m).factorization p = 0 := by omega
  simpa [hp, hch] using (Nat.factorization_eq_zero_iff _ _).mp hz

/-- Exact `p`-adic valuation of `C(p^d, k)` for `1 ≤ k ≤ p^d`:
`v_p(C(p^d, k)) = d - v_p(k)`. -/
theorem padicValNat_choose_prime_pow {p d k : ℕ} (hp : Nat.Prime p)
    (hk1 : 1 ≤ k) (hk2 : k ≤ p ^ d) :
    padicValNat p ((p ^ d).choose k) = d - padicValNat p k := by
  simpa only [Nat.factorization_def _ hp] using
    Nat.factorization_choose_prime_pow hp hk2 (by omega)

/-- The `p^d`-norm polynomial `N_d(X) = ∑_{j=0}^{p^d - 1} (X + 1)^j ∈ ℤ[X]`. -/
noncomputable def unipotentNormPoly (p d : ℕ) : Polynomial ℤ :=
  ∑ j ∈ Finset.range (p ^ d), (Polynomial.X + 1) ^ j

/-- The `k`-th coefficient (`0 ≤ k`) of `unipotentNormPoly p d` equals `C(p^d, k + 1)`. -/
theorem unipotentNormPoly_coeff (p d k : ℕ) :
    (unipotentNormPoly p d).coeff k = ((p ^ d).choose (k + 1) : ℤ) := by
  have hX : Polynomial.X * unipotentNormPoly p d = (Polynomial.X + 1) ^ (p ^ d) - 1 := by
    unfold unipotentNormPoly
    have hgeom := geom_sum_mul (Polynomial.X + 1 : Polynomial ℤ) (p ^ d)
    have hsub : (Polynomial.X + 1 : Polynomial ℤ) - 1 = Polynomial.X := by ring
    rw [hsub] at hgeom
    rw [mul_comm, hgeom]
  have hc := congrArg (fun f : Polynomial ℤ => f.coeff (k + 1)) hX
  simpa only [Polynomial.coeff_X_mul, Polynomial.coeff_sub, Polynomial.coeff_one,
    if_neg (Nat.succ_ne_zero k), sub_zero, Polynomial.coeff_X_add_one_pow] using hc

/-- **Sharp Minimal Norm-Annihilation Exponent Theorem:**
For a prime `p`, exponent `e ≥ 1`, and nilpotency index `r ≥ 1`, the `p^d`-norm operator
`N_d(X) = ∑_{j=0}^{p^d - 1} (1 + X)^j` annihilates `(ℤ / p^e ℤ)[X] / (X^r)` (i.e., `p^e`
divides every coefficient `0 ≤ j < r` of `N_d(X)`) if and only if `e + ⌊log_p r⌋ ≤ d`. -/
theorem norm_annihilates_iff {p e r d : ℕ} (hp : Nat.Prime p) (he : 1 ≤ e) (hr : 1 ≤ r) :
    (∀ j < r, ((p ^ e : ℕ) : ℤ) ∣ (unipotentNormPoly p d).coeff j) ↔
      e + Nat.log p r ≤ d := by
  haveI : Fact p.Prime := ⟨hp⟩
  have hiff_nat :
      (∀ j < r, ((p ^ e : ℕ) : ℤ) ∣ (unipotentNormPoly p d).coeff j) ↔
        (∀ k, 1 ≤ k → k ≤ r → p ^ e ∣ (p ^ d).choose k) := by
    constructor
    · intro h k hk1 hkr
      have hj := h (k - 1) (by omega)
      rw [unipotentNormPoly_coeff, Nat.sub_add_cancel hk1] at hj
      exact Int.ofNat_dvd.mp hj
    · intro h j hj
      rw [unipotentNormPoly_coeff]
      exact Int.ofNat_dvd.mpr (h (j + 1) (by omega) (by omega))
  rw [hiff_nat]
  constructor
  · intro hall
    -- First show `Nat.log p r < d`, otherwise `k = p^d ≤ r` gives `p^e ∣ 1`.
    have hlog_lt : Nat.log p r < d := by
      by_contra hle
      push Not at hle
      have hpd_le : p ^ d ≤ r :=
        le_trans (Nat.pow_le_pow_right hp.pos hle) (Nat.pow_log_le_self p (by omega))
      have hdvd1 : p ^ e ∣ (p ^ d).choose (p ^ d) := hall (p ^ d) (Nat.one_le_pow d p hp.pos) hpd_le
      rw [Nat.choose_self] at hdvd1
      have hpe_gt : 1 < p ^ e := one_lt_pow₀ hp.one_lt (by omega)
      exact absurd (Nat.le_of_dvd Nat.one_pos hdvd1) (not_le_of_gt hpe_gt)
    -- Apply to `k₀ = p^(Nat.log p r) ≤ r < p^d`.
    let k₀ := p ^ Nat.log p r
    have hk₀_le_r : k₀ ≤ r := Nat.pow_log_le_self p (by omega)
    have hk₀_le_pd : k₀ ≤ p ^ d := Nat.pow_le_pow_right hp.pos hlog_lt.le
    have hdvd := hall k₀ (Nat.one_le_pow _ p hp.pos) hk₀_le_r
    have hch_ne : (p ^ d).choose k₀ ≠ 0 := Nat.ne_of_gt (Nat.choose_pos hk₀_le_pd)
    have hval_ge : e ≤ padicValNat p ((p ^ d).choose k₀) :=
      (padicValNat_dvd_iff_le hch_ne).mp hdvd
    rw [padicValNat_choose_prime_pow hp (Nat.one_le_pow _ p hp.pos) hk₀_le_pd,
      padicValNat.prime_pow] at hval_ge
    omega
  · intro hd k hk1 hkr
    have hr_lt : r < p ^ d :=
      lt_of_lt_of_le (Nat.lt_pow_succ_log_self hp.one_lt r)
        (Nat.pow_le_pow_right hp.pos (by omega))
    have hk_le_pd : k ≤ p ^ d := le_of_lt (lt_of_le_of_lt hkr hr_lt)
    have hch_ne : (p ^ d).choose k ≠ 0 := Nat.ne_of_gt (Nat.choose_pos hk_le_pd)
    rw [padicValNat_dvd_iff_le hch_ne, padicValNat_choose_prime_pow hp hk1 hk_le_pd]
    have hvk_le : padicValNat p k ≤ Nat.log p r := by
      have hpvk_le : p ^ padicValNat p k ≤ r :=
        le_trans (Nat.le_of_dvd (by omega) pow_padicValNat_dvd) hkr
      exact Nat.le_log_of_pow_le hp.one_lt hpvk_le
    omega

end NormAnnihilationExponent

section ExactTowerPlateau

/-- **Abstract Exact-Tower Plateau Criterion:**
Let `p ≥ 2`, `r : ℕ`, and let `C, T` be finite additive abelian groups annihilated by `p^e`.
Suppose a sequence of natural numbers `cardS m` satisfies the cardinality identity for
`0 → (ℤ/p^m ℤ)^r × (C / p^m C) → S_m → T[p^m] → 0`, then for every level `m ≥ e`,
`cardS (m+1) = p^r · cardS m`. A plateau `cardS (m+1) = cardS m` occurs at level
`m ≥ e` if and only if `r = 0`. -/
theorem exact_tower_plateau_iff_rank_zero {p e r m : ℕ} (hp : 2 ≤ p) (hm : e ≤ m)
    {C T : Type*} [AddCommGroup C] [Fintype C] [AddCommGroup T] [Fintype T]
    (hC : ∀ x : C, (p ^ e) • x = 0) (hT : ∀ y : T, (p ^ e) • y = 0)
    (cardS : ℕ → ℕ)
    (hcard : ∀ n : ℕ,
      cardS n = p ^ (r * n) *
        Fintype.card (C ⧸ (AddMonoidHom.range (nsmulAddMonoidHom (α := C) (p ^ n)))) *
        Fintype.card (AddMonoidHom.ker (nsmulAddMonoidHom (α := T) (p ^ n)))) :
    cardS (m + 1) = p ^ r * cardS m ∧ (cardS (m + 1) = cardS m ↔ r = 0) := by
  classical
  have hC_zero : ∀ n ≥ e, AddMonoidHom.range (nsmulAddMonoidHom (α := C) (p ^ n)) = ⊥ := by
    intro n hn
    ext x
    simp only [AddMonoidHom.mem_range, nsmulAddMonoidHom_apply, AddSubgroup.mem_bot]
    constructor
    · rintro ⟨y, rfl⟩
      have hpow : p ^ n = p ^ (n - e) * p ^ e := by rw [← pow_add, Nat.sub_add_cancel hn]
      rw [hpow, mul_nsmul]
      exact hC _
    · rintro rfl
      exact ⟨0, smul_zero _⟩
  have hT_top : ∀ n ≥ e, AddMonoidHom.ker (nsmulAddMonoidHom (α := T) (p ^ n)) = ⊤ := by
    intro n hn
    ext y
    simp only [AddMonoidHom.mem_ker, nsmulAddMonoidHom_apply, AddSubgroup.mem_top, iff_true]
    have hpow : p ^ n = p ^ (n - e) * p ^ e := by rw [← pow_add, Nat.sub_add_cancel hn]
    rw [hpow, mul_nsmul]
    exact hT _
  have hC_card : ∀ n ≥ e,
      Fintype.card (C ⧸ AddMonoidHom.range (nsmulAddMonoidHom (α := C) (p ^ n))) =
        Fintype.card C := by
    intro n hn
    rw [← Nat.card_eq_fintype_card, ← Nat.card_eq_fintype_card, hC_zero n hn]
    exact Nat.card_congr (QuotientAddGroup.quotientBot.toEquiv)
  have hT_card : ∀ n ≥ e,
      Fintype.card (AddMonoidHom.ker (nsmulAddMonoidHom (α := T) (p ^ n))) = Fintype.card T := by
    intro n hn
    rw [← Nat.card_eq_fintype_card, ← Nat.card_eq_fintype_card, hT_top n hn]
    exact Nat.card_congr (AddSubgroup.topEquiv.toEquiv)
  have hstep : cardS (m + 1) = p ^ r * cardS m := by
    rw [hcard (m + 1), hcard m, hC_card (m + 1) (by omega), hC_card m hm,
      hT_card (m + 1) (by omega), hT_card m hm]
    rw [mul_add, mul_one, pow_add]
    ring
  refine ⟨hstep, ?_⟩
  have hpos : 0 < cardS m := by
    rw [hcard m, hC_card m hm, hT_card m hm]
    exact Nat.mul_pos (Nat.mul_pos (Nat.pow_pos (by omega)) Fintype.card_pos) Fintype.card_pos
  constructor
  · intro heq
    rw [hstep] at heq
    have hpr : p ^ r = 1 := by
      have : p ^ r * cardS m = 1 * cardS m := by simpa using heq
      exact Nat.eq_of_mul_eq_mul_right hpos this
    by_contra hr0
    have hgt : 1 < p ^ r := one_lt_pow₀ (by omega) hr0
    omega
  · rintro rfl
    simp [hstep]

end ExactTowerPlateau

end TavisRudd.Papers.InitWorkingNotes.MinimalKillingModule
