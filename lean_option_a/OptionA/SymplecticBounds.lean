/-
  OptionA.SymplecticBounds
  Pure Lean 4 (v4.20.0, zero Mathlib, zero sorry, zero axiom, zero admit)
  formalization of symplectic dimension, counting, and bipartite matching bounds:
    1. WS6-1.4 — Isotropic Intersection Bound (Grassmann & rank-nullity forms)
    2. WS7-1.2 — Exact 2D Symplectic Plane Isotropic Dimension Lemma over F_2
    3. WS7-1.1 — Exact Symplectic Counting & Exponent Identities
    4. WS6-1.5 — Bipartite Anticommutation Matching Bound
-/

namespace OptionA.SymplecticBounds

/-! ## 1. WS6-1.4 — Isotropic Intersection Bound -/

/-- Abstract Grassmann dimension inequality:
    if `dim(L1) + dim(L2) = dim(L1 + L2) + dim(L1 ∩ L2)`,
    `dim(L1 + L2) ≤ n`, and `dim(L1 ∩ L2) ≤ κ`,
    then `dim(L1) + dim(L2) ≤ n + κ`. -/
theorem grassmann_bound
    (n k1 k2 d_sum d_inter kappa : Nat)
    (h_grassmann : k1 + k2 = d_sum + d_inter)
    (h_sum : d_sum ≤ n)
    (h_inter : d_inter ≤ kappa) :
    k1 + k2 ≤ n + kappa := by
  omega

/-- Direct rank-nullity form:
    if `rank(G) ≥ m - (κ + 1)` and `k1 + k2 ≤ 2 * m - rank(G)`,
    then `k1 + k2 ≤ m + κ + 1`. -/
theorem rank_nullity_bound
    (m k1 k2 rankG kappa : Nat)
    (h_rank : m - (kappa + 1) ≤ rankG)
    (h_indep : k1 + k2 ≤ 2 * m - rankG) :
    k1 + k2 ≤ m + kappa + 1 := by
  omega

/-- Rank-nullity bound rewritten with `n = m + 1`, yielding `k1 + k2 ≤ n + κ`. -/
theorem rank_nullity_bound_n
    (n m k1 k2 rankG kappa : Nat)
    (hn : n = m + 1)
    (h_rank : m - (kappa + 1) ≤ rankG)
    (h_indep : k1 + k2 ≤ 2 * m - rankG) :
    k1 + k2 ≤ n + kappa := by
  omega

/-! ## 2. WS7-1.2 — Exact 2D Symplectic Plane Isotropic Dimension Lemma over F_2 -/

/-- Vectors in the 2-dimensional vector space `F_2^2`. -/
abbrev Vec2 := Bool × Bool

/-- The zero vector in `F_2^2`. -/
def zero2 : Vec2 := (false, false)

/-- Standard nondegenerate symplectic form on `F_2^2`:
    `ω((a, b), (c, d)) = (a ∧ d) ⊕ (b ∧ c)`. -/
def symp2 (u v : Vec2) : Bool := xor (u.1 && v.2) (u.2 && v.1)

/-- Alternating property: `ω(u, u) = 0` for all `u ∈ F_2^2`. -/
theorem symp2_self (u : Vec2) : symp2 u u = false := by
  cases u with
  | mk a b => cases a <;> cases b <;> rfl

/-- Antisymmetry (symmetry in characteristic 2): `ω(u, v) = ω(v, u)`. -/
theorem symp2_antisym (u v : Vec2) : symp2 u v = symp2 v u := by
  cases u with
  | mk a b =>
    cases v with
    | mk c d => cases a <;> cases b <;> cases c <;> cases d <;> rfl

/-- Nondegeneracy: every nonzero vector in `F_2^2` has a symplectic partner. -/
theorem symp2_nondeg (u : Vec2) (hu : u ≠ zero2) : ∃ v : Vec2, symp2 u v = true := by
  cases u with
  | mk a b =>
    cases a <;> cases b
    · exact absurd rfl hu
    · exact ⟨(true, false), rfl⟩
    · exact ⟨(false, true), rfl⟩
    · exact ⟨(true, false), rfl⟩

/-- Key Isotropic Plane Lemma over `F_2`:
    Any two nonzero vectors in `F_2^2` that are symplectically orthogonal must be equal.
    Hence every isotropic subspace of `(F_2^2, ω)` has at most 1 nonzero vector (dim ≤ 1). -/
theorem symp2_iso_unique (u v : Vec2)
    (hu : u ≠ zero2) (hv : v ≠ zero2) (h : symp2 u v = false) :
    u = v := by
  cases u with
  | mk a b =>
    cases v with
    | mk c d =>
      cases a <;> cases b <;> cases c <;> cases d <;> simp_all [zero2, symp2]

/-- Cardinality corollary: any duplicate-free list of pairwise isotropic vectors
    in `F_2^2` contains at most 2 elements (`0` and at most one nonzero vector). -/
theorem symp2_iso_list_le_two :
    ∀ (xs : List Vec2),
      xs.Nodup →
      (∀ u ∈ xs, ∀ v ∈ xs, symp2 u v = false) →
      xs.length ≤ 2 := by
  intro xs hnd hiso
  match xs with
  | [] => simp
  | [_] => simp
  | [a, b] => simp
  | a :: b :: c :: rest =>
    have hnd_ab : a ≠ b := by
      simp only [List.nodup_cons, List.mem_cons, not_or] at hnd
      exact hnd.1.1
    have hnd_ac : a ≠ c := by
      simp only [List.nodup_cons, List.mem_cons, not_or] at hnd
      exact hnd.1.2.1
    have hnd_bc : b ≠ c := by
      simp only [List.nodup_cons, List.mem_cons, not_or] at hnd
      exact hnd.2.1.1
    have hab : symp2 a b = false := hiso a (by simp) b (by simp)
    have hac : symp2 a c = false := hiso a (by simp) c (by simp)
    have hbc : symp2 b c = false := hiso b (by simp) c (by simp)
    by_cases ha : a = zero2
    · have hb : b ≠ zero2 := by intro hb; exact hnd_ab (ha.trans hb.symm)
      have hc : c ≠ zero2 := by intro hc; exact hnd_ac (ha.trans hc.symm)
      exact absurd (symp2_iso_unique b c hb hc hbc) hnd_bc
    · by_cases hb : b = zero2
      · have hc : c ≠ zero2 := by intro hc; exact hnd_bc (hb.trans hc.symm)
        exact absurd (symp2_iso_unique a c ha hc hac) hnd_ac
      · exact absurd (symp2_iso_unique a b ha hb hab) hnd_ab

/-- Any finite list of distinct nonzero elements in the image of a quotient map
    `q : α → Vec2` with isotropic image has length at most 1. -/
theorem quotient_nonzero_iso_le_one (xs : List Vec2)
    (hnd : xs.Nodup)
    (hnz : ∀ u ∈ xs, u ≠ zero2)
    (hiso : ∀ u ∈ xs, ∀ v ∈ xs, symp2 u v = false) :
    xs.length ≤ 1 := by
  match xs with
  | [] => simp
  | [_] => simp
  | a :: b :: rest =>
    have hnd_ab : a ≠ b := by
      simp only [List.nodup_cons, List.mem_cons, not_or] at hnd
      exact hnd.1.1
    have ha : a ≠ zero2 := hnz a (by simp)
    have hb : b ≠ zero2 := hnz b (by simp)
    have hab : symp2 a b = false := hiso a (by simp) b (by simp)
    exact absurd (symp2_iso_unique a b ha hb hab) hnd_ab

/-- Quotient dimension bound:
    if a subspace `S` maps via `q : S → F_2^2` onto an isotropic subspace (`dimIm ≤ 1`),
    then `dim(S) ≤ dim(ker q) + 1 ≤ κ + 1`. -/
theorem quotient_iso_dim_bound
    (dimS dimKer dimIm kappa : Nat)
    (h_rank_nullity : dimS = dimKer + dimIm)
    (h_iso_im : dimIm ≤ 1)
    (h_ker : dimKer ≤ kappa) :
    dimS ≤ kappa + 1 := by
  omega

/-! ## 3. WS7-1.1 — Exact Symplectic Counting & Exponent Identities -/

/-- Number of hyperbolic (nondegenerate) 2-planes in `F_2^{2d}`. -/
def nPlane (d : Nat) : Nat := ((4 ^ d - 1) * 2 ^ (2 * d - 1)) / 6

theorem nPlane_2 : nPlane 2 = 20 := by decide
theorem nPlane_3 : nPlane 3 = 336 := by decide
theorem nPlane_4 : nPlane 4 = 5440 := by decide

/-- Exact divisibility of the unordered 4-qubit symplectic decomposition product by 3! = 6. -/
theorem total_n4_divisibility : 6 ∣ (5440 * 336 * 20) := by decide

/-- Exact count of Astra's exhaustive 4-qubit Clifford symplectic decompositions. -/
theorem total_n4_decomps : (5440 * 336 * 20) / 6 = 6092800 := by decide

theorem total_n4_decomps_from_nPlane :
    (nPlane 4 * nPlane 3 * nPlane 2) / 6 = 6092800 := by decide

/-- Exact exponent identity for all `k : Nat`:
    `2 * (2*k + k*(k+1)/2) = 2 * (k*(k+5)/2)`, stated without division as
    `4 * k + k * (k + 1) = k * (k + 5)`. -/
theorem exponent_identity (k : Nat) : 4 * k + k * (k + 1) = k * (k + 5) := by
  rw [Nat.mul_add, Nat.mul_add]
  omega

/-- Numerator of the exact isotropic `k`-plane count in `F_2^{2n}`:
    `∏_{i=0}^{k-1} (2^{2(n-i)} - 1)`. -/
def isoNum (n : Nat) : Nat → Nat
  | 0 => 1
  | k + 1 => (2 ^ (2 * (n - k)) - 1) * isoNum n k

/-- Denominator of the exact isotropic `k`-plane count in `F_2^{2n}`:
    `∏_{i=0}^{k-1} (2^{i+1} - 1)`. -/
def isoDen : Nat → Nat
  | 0 => 1
  | k + 1 => (2 ^ (k + 1) - 1) * isoDen k

/-- Exact number of isotropic `k`-planes in `F_2^{2n}`. -/
def isoCount (n k : Nat) : Nat := isoNum n k / isoDen k

theorem isoCount_div_2_1 : isoDen 1 ∣ isoNum 2 1 := by decide
theorem isoCount_div_3_2 : isoDen 2 ∣ isoNum 3 2 := by decide
theorem isoCount_div_4_3 : isoDen 3 ∣ isoNum 4 3 := by decide

theorem isoCount_2_1 : isoCount 2 1 = 15 := by decide
theorem isoCount_3_2 : isoCount 3 2 = 315 := by decide
theorem isoCount_4_3 : isoCount 4 3 = 11475 := by decide

/-! ## 4. WS6-1.5 — Bipartite Anticommutation Matching Bound -/

private theorem length_filter_add_not {α : Type} (xs : List α) (p : α → Bool) :
    (xs.filter p).length + (xs.filter (fun x => !p x)).length = xs.length := by
  induction xs with
  | nil => simp
  | cons a as ih =>
    cases h : p a <;> simp [List.filter, h] <;> omega

private theorem nodup_length_le_of_subset {α : Type} [DecidableEq α]
    (A B : List α) (hA : A.Nodup) (hsub : ∀ x ∈ A, x ∈ B) :
    A.length ≤ B.length := by
  induction A generalizing B with
  | nil => simp
  | cons a as ih =>
    have hnd_a : a ∉ as := (List.nodup_cons.mp hA).1
    have hnd_as : as.Nodup := (List.nodup_cons.mp hA).2
    have ha_mem : a ∈ B := hsub a (by simp)
    have hsub_erase : ∀ x ∈ as, x ∈ B.erase a := by
      intro x hx
      have hne : x ≠ a := fun h => hnd_a (h ▸ hx)
      exact (List.mem_erase_of_ne hne).mpr (hsub x (by simp [hx]))
    have hle := ih (B.erase a) hnd_as hsub_erase
    have hlen : (B.erase a).length = B.length - 1 := List.length_erase_of_mem ha_mem
    have hpos : B.length ≥ 1 := List.length_pos_of_mem ha_mem
    simp only [List.length_cons]
    omega

private theorem length_filter_subset_le {α : Type} [DecidableEq α]
    (A B : List α) (p : α → Bool)
    (hA : A.Nodup) (hsub : ∀ x ∈ A, x ∈ B) :
    (A.filter p).length ≤ (B.filter p).length := by
  apply nodup_length_le_of_subset (A.filter p) (B.filter p) (hA.filter p)
  intro x hx
  simp only [List.mem_filter] at hx ⊢
  exact ⟨hsub x hx.1, hx.2⟩

private theorem length_filter_mem_nodup {α : Type} [DecidableEq α]
    (A B : List α) (hA : A.Nodup) (hB : B.Nodup) (hsub : ∀ x ∈ A, x ∈ B) :
    (B.filter (fun x => decide (x ∈ A))).length = A.length := by
  have h1 : (B.filter (fun x => decide (x ∈ A))).length ≤ A.length := by
    have hnd : (B.filter (fun x => decide (x ∈ A))).Nodup := hB.filter _
    apply nodup_length_le_of_subset _ A hnd
    intro x hx
    simp only [List.mem_filter, decide_eq_true_eq] at hx
    exact hx.2
  have h2 : A.length ≤ (B.filter (fun x => decide (x ∈ A))).length := by
    apply nodup_length_le_of_subset A _ hA
    intro x hx
    simp only [List.mem_filter, decide_eq_true_eq]
    exact ⟨hsub x hx, hx⟩
  omega

private theorem length_filter_mem_cons {α : Type} [DecidableEq α]
    (I : List α) (u : α) (rest : List α)
    (hI : I.Nodup) (hu : u ∉ rest) :
    (I.filter (fun x => decide (x ∈ u :: rest))).length =
      (I.filter (fun x => decide (x ∈ rest))).length + (if u ∈ I then 1 else 0) := by
  induction I with
  | nil => simp
  | cons a as ih =>
    have hnd_a : a ∉ as := (List.nodup_cons.mp hI).1
    have hnd_as : as.Nodup := (List.nodup_cons.mp hI).2
    have iha := ih hnd_as
    by_cases h_au : a = u
    · subst h_au
      have h_not_in_as : a ∉ as := hnd_a
      simp [List.filter, hu, h_not_in_as] at iha ⊢
      omega
    · have h_if : (if u ∈ a :: as then (1 : Nat) else 0) = (if u ∈ as then 1 else 0) := by
        simp [List.mem_cons, Ne.symm h_au]
      rw [h_if]
      by_cases h_ar : a ∈ rest
      · simp [List.filter, h_au, h_ar] at iha ⊢
        omega
      · simp [List.filter, h_au, h_ar] at iha ⊢
        exact iha

private theorem matched_indep_le {α β : Type} [DecidableEq α] [DecidableEq β]
    (I : List α) (J : List β) (edge : α → β → Bool) (M : List (α × β))
    (hI : I.Nodup) (hJ : J.Nodup)
    (h_indep : ∀ x ∈ I, ∀ y ∈ J, edge x y = false)
    (h_edges : ∀ p ∈ M, edge p.1 p.2 = true)
    (h_ML : (M.map Prod.fst).Nodup)
    (h_MR : (M.map Prod.snd).Nodup) :
    (I.filter (fun x => decide (x ∈ M.map Prod.fst))).length +
    (J.filter (fun y => decide (y ∈ M.map Prod.snd))).length ≤ M.length := by
  induction M with
  | nil => simp
  | cons p rest ih =>
    cases p with
    | mk u v =>
      simp only [List.map_cons, List.nodup_cons] at h_ML h_MR
      have hu_not : u ∉ rest.map Prod.fst := h_ML.1
      have hv_not : v ∉ rest.map Prod.snd := h_MR.1
      have h_rest_edges : ∀ q ∈ rest, edge q.1 q.2 = true := fun q hq => h_edges q (by simp [hq])
      have huv : edge u v = true := h_edges (u, v) (by simp)
      have h_step := ih h_rest_edges h_ML.2 h_MR.2
      simp only [List.map_cons]
      rw [length_filter_mem_cons I u (rest.map Prod.fst) hI hu_not,
          length_filter_mem_cons J v (rest.map Prod.snd) hJ hv_not]
      have h_at_most_one : (if u ∈ I then 1 else 0) + (if v ∈ J then 1 else 0) ≤ 1 := by
        by_cases huI : u ∈ I
        · by_cases hvJ : v ∈ J
          · have hfalse := h_indep u huI v hvJ
            rw [huv] at hfalse
            contradiction
          · simp [huI, hvJ]
        · by_cases hvJ : v ∈ J
          · simp [huI, hvJ]
          · simp [huI, hvJ]
      simp only [List.length_cons]
      omega

/-- **WS6-1.5 — Bipartite Anticommutation Matching Bound:**
    In any bipartite graph with `m` left vertices `L` and `m` right vertices `R`,
    if `I ⊆ L` and `J ⊆ R` form an independent set (no edges between `I` and `J`)
    and `M` is any matching of size `ν = M.length`, then
    `I.length + J.length ≤ 2 * m - M.length`. -/
theorem bipartite_matching_bound {α β : Type} [DecidableEq α] [DecidableEq β]
    (m : Nat)
    (L : List α) (R : List β)
    (I : List α) (J : List β)
    (edge : α → β → Bool)
    (M : List (α × β))
    (hL_nd : L.Nodup) (hL_len : L.length = m)
    (hR_nd : R.Nodup) (hR_len : R.length = m)
    (hI_nd : I.Nodup) (hI_sub : ∀ x ∈ I, x ∈ L)
    (hJ_nd : J.Nodup) (hJ_sub : ∀ y ∈ J, y ∈ R)
    (h_indep : ∀ x ∈ I, ∀ y ∈ J, edge x y = false)
    (h_edges : ∀ p ∈ M, edge p.1 p.2 = true)
    (h_ML_nd : (M.map Prod.fst).Nodup)
    (h_ML_sub : ∀ x ∈ M.map Prod.fst, x ∈ L)
    (h_MR_nd : (M.map Prod.snd).Nodup)
    (h_MR_sub : ∀ y ∈ M.map Prod.snd, y ∈ R) :
    I.length + J.length ≤ 2 * m - M.length := by
  have h_matched := matched_indep_le I J edge M hI_nd hJ_nd h_indep h_edges h_ML_nd h_MR_nd
  have h_M_le_m : M.length ≤ m := by
    have := nodup_length_le_of_subset (M.map Prod.fst) L h_ML_nd h_ML_sub
    simpa [hL_len] using this
  have h_I_split := length_filter_add_not I (fun x => decide (x ∈ M.map Prod.fst))
  have h_J_split := length_filter_add_not J (fun y => decide (y ∈ M.map Prod.snd))
  have h_L_split := length_filter_add_not L (fun x => decide (x ∈ M.map Prod.fst))
  have h_R_split := length_filter_add_not R (fun y => decide (y ∈ M.map Prod.snd))
  have h_L_matched : (L.filter (fun x => decide (x ∈ M.map Prod.fst))).length = M.length := by
    have := length_filter_mem_nodup (M.map Prod.fst) L h_ML_nd hL_nd h_ML_sub
    simpa using this
  have h_R_matched : (R.filter (fun y => decide (y ∈ M.map Prod.snd))).length = M.length := by
    have := length_filter_mem_nodup (M.map Prod.snd) R h_MR_nd hR_nd h_MR_sub
    simpa using this
  have h_I_unmatched :
      (I.filter (fun x => !decide (x ∈ M.map Prod.fst))).length ≤
      (L.filter (fun x => !decide (x ∈ M.map Prod.fst))).length :=
    length_filter_subset_le I L (fun x => !decide (x ∈ M.map Prod.fst)) hI_nd hI_sub
  have h_J_unmatched :
      (J.filter (fun y => !decide (y ∈ M.map Prod.snd))).length ≤
      (R.filter (fun y => !decide (y ∈ M.map Prod.snd))).length :=
    length_filter_subset_le J R (fun y => !decide (y ∈ M.map Prod.snd)) hJ_nd hJ_sub
  omega

end OptionA.SymplecticBounds
