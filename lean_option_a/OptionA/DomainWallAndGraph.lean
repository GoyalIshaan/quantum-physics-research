/-!
# Domain-Wall Nulling and Universal Graph-State Symplectic Identities

Pure Lean 4 (v4.20.0, no Mathlib, zero `sorry`, zero `axiom`, zero `admit`).

Proves:
1. **WS7-3.3** — Forward domain-Wall nulling XOR identity and reverse-map coupling identities.
2. **WS6-1.3** — `𝔽₂` parity-weight criterion for `J - I` and `fanOut0`.
3. **WS6-1.2** — Universal graph-state symplectic commutation identity for `CZ` conjugation.
-/

namespace OptionA.DomainWallAndGraph

/-! ## Helper Boolean / XOR Lemmas -/

private theorem xor_self' (b : Bool) : xor b b = false := by
  cases b <;> rfl

private theorem xor_false' (b : Bool) : xor b false = b := by
  cases b <;> rfl

private theorem false_xor' (b : Bool) : xor false b = b := by
  cases b <;> rfl

private theorem xor_comm' (a b : Bool) : xor a b = xor b a := by
  cases a <;> cases b <;> rfl

private theorem xor_assoc' (a b c : Bool) : xor (xor a b) c = xor a (xor b c) := by
  cases a <;> cases b <;> cases c <;> rfl

private theorem xor_cancel_left (a b : Bool) : xor a (xor a b) = b := by
  cases a <;> cases b <;> rfl

private theorem xor_cancel_right (a b : Bool) : xor (xor a b) b = a := by
  cases a <;> cases b <;> rfl

private theorem xor_cancel_middle (a b c : Bool) :
    xor (xor a b) (xor b c) = xor a c := by
  cases a <;> cases b <;> cases c <;> rfl

private theorem bool_and_xor_distrib_left (a b c : Bool) :
    (a && xor b c) = xor (a && b) (a && c) := by
  cases a <;> cases b <;> cases c <;> rfl

private theorem bool_and_xor_distrib_right (a b c : Bool) :
    (xor a b && c) = xor (a && c) (b && c) := by
  cases a <;> cases b <;> cases c <;> rfl

/-! ## 1. WS7-3.3 — Forward Domain-Wall Nulling XOR Identity -/

/-- Domain-wall transform on an infinite bitstring:
    `dw x 0 = x 0`, `dw x (i + 1) = x i ⊕ x (i + 1)`. -/
def dw (x : Nat → Bool) : Nat → Bool
  | 0     => x 0
  | i + 1 => xor (x i) (x (i + 1))

/-- Inclusive prefix XOR on an infinite bitstring:
    `prefixXor y 0 = y 0`, `prefixXor y (k + 1) = prefixXor y k ⊕ y (k + 1)`. -/
def prefixXor (y : Nat → Bool) : Nat → Bool
  | 0     => y 0
  | k + 1 => xor (prefixXor y k) (y (k + 1))

/-- Inverse domain-wall transform. -/
def invDw (y : Nat → Bool) : Nat → Bool := prefixXor y

/-- `prefixXor` is a left inverse to `dw`, proved by induction on `k`. -/
theorem prefixXor_dw (x : Nat → Bool) (k : Nat) :
    prefixXor (dw x) k = x k := by
  induction k with
  | zero =>
    rfl
  | succ k ih =>
    simp only [prefixXor, dw, ih, xor_cancel_left]

/-- **WS7-3.3 Exact Forward Nulling Theorem:**
    For all bitstrings `x` and all `j : Nat`,
    `x 0 ⊕ x (j + 1) = prefixXor (fun i => dw x (i + 1)) j`.
    Thus qubit 0 completely decouples from every term in
    `U_dw H_star U_dw† = J ∑_{j=1}^m Z_1 … Z_j`. -/
theorem forward_nulling (x : Nat → Bool) (j : Nat) :
    xor (x 0) (x (j + 1)) = prefixXor (fun i => dw x (i + 1)) j := by
  induction j with
  | zero =>
    rfl
  | succ j ih =>
    simp only [prefixXor, dw] at *
    rw [← ih, xor_cancel_middle]

/-- `dw` is a left inverse to `invDw` pointwise. -/
theorem dw_invDw_apply (y : Nat → Bool) (k : Nat) :
    dw (invDw y) k = y k := by
  cases k with
  | zero => rfl
  | succ k => simp only [dw, invDw, prefixXor, xor_cancel_left]

/-- `dw (invDw y) = y` for all bitstrings `y`. -/
theorem dw_invDw (y : Nat → Bool) : dw (invDw y) = y :=
  funext (dw_invDw_apply y)

/-- Reverse-map coupling identity at `j = 0`: `invDw y 0 ⊕ invDw y 1 = y 1`. -/
theorem reverse_coupling_invDw_0 (y : Nat → Bool) :
    xor (invDw y 0) (invDw y 1) = y 1 := by
  simp only [invDw, prefixXor, xor_cancel_left]

/-- Reverse-map coupling identity at `j = 1`:
    `invDw y 0 ⊕ invDw y 2 = y 1 ⊕ y 2` (does not involve `y 0`). -/
theorem reverse_coupling_invDw_1 (y : Nat → Bool) :
    xor (invDw y 0) (invDw y 2) = xor (y 1) (y 2) := by
  simp only [invDw, prefixXor]
  rw [xor_assoc', xor_cancel_left]

/-- Reverse transform `H_star(dw x)` at `j = 0`:
    `dw x 0 ⊕ dw x 1 = x 1`. -/
theorem reverse_coupling_dw_0 (x : Nat → Bool) :
    xor (dw x 0) (dw x 1) = x 1 := by
  simp only [dw, xor_cancel_left]

/-- Reverse transform `H_star(dw x)` at `j ≥ 1` (written as `j + 1`):
    `dw x 0 ⊕ dw x (j + 1) = x 0 ⊕ (x j ⊕ x (j + 1))` (qubit 0 stays coupled). -/
theorem reverse_coupling_dw_succ (x : Nat → Bool) (j : Nat) :
    xor (dw x 0) (dw x (j + 1)) = xor (x 0) (xor (x j) (x (j + 1))) :=
  rfl

/-! ## 2. WS6-1.3 — `𝔽₂` Parity-Weight Criterion -/

/-- Parity (XOR fold) of a list of booleans. -/
def parity (v : List Bool) : Bool := v.foldl xor false

private theorem foldl_xor_init (a : Bool) (bs : List Bool) :
    bs.foldl xor a = xor a (bs.foldl xor false) := by
  induction bs generalizing a with
  | nil =>
    simp [xor_false']
  | cons b bs ih =>
    simp only [List.foldl_cons, false_xor']
    rw [ih (xor a b), ih b, xor_assoc']

theorem parity_nil : parity [] = false := rfl

theorem parity_cons (b : Bool) (bs : List Bool) :
    parity (b :: bs) = xor b (parity bs) := by
  simp only [parity, List.foldl_cons, false_xor']
  exact foldl_xor_init b bs

theorem parity_append (xs ys : List Bool) :
    parity (xs ++ ys) = xor (parity xs) (parity ys) := by
  induction xs with
  | nil =>
    simp [parity_nil, false_xor']
  | cons x xs ih =>
    simp only [List.cons_append, parity_cons, ih, xor_assoc']

theorem parity_all_true (n : Nat) :
    parity (List.replicate n true) = decide (n % 2 = 1) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [List.replicate_succ, parity_cons, ih]
    have hmod : n % 2 = 0 ∨ n % 2 = 1 := by omega
    rcases hmod with h | h
    · have h' : (n + 1) % 2 = 1 := by omega
      simp [h, h']
    · have h' : (n + 1) % 2 = 0 := by omega
      simp [h, h']

/-- Hamming weight (number of `true` entries) of a list of booleans. -/
def weight : List Bool → Nat
  | []           => 0
  | true :: xs   => weight xs + 1
  | false :: xs  => weight xs

theorem parity_eq_weight_mod2 (l : List Bool) :
    parity l = decide (weight l % 2 = 1) := by
  induction l with
  | nil => rfl
  | cons b bs ih =>
    cases b with
    | false =>
      simp only [parity_cons, false_xor', weight, ih]
    | true =>
      simp only [parity_cons, weight, ih]
      have hmod : weight bs % 2 = 0 ∨ weight bs % 2 = 1 := by omega
      rcases hmod with h | h
      · have h' : (weight bs + 1) % 2 = 1 := by omega
        simp [h, h']
      · have h' : (weight bs + 1) % 2 = 0 := by omega
        simp [h, h']

private theorem parity_map_false {α : Type} (l : List α) :
    parity (l.map (fun _ => false)) = false := by
  induction l with
  | nil => rfl
  | cons _ xs ih => simp [parity_cons, false_xor', ih]

private theorem parity_map_xor {α : Type} (l : List α) (f g : α → Bool) :
    parity (l.map (fun x => xor (f x) (g x))) =
      xor (parity (l.map f)) (parity (l.map g)) := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.map_cons, parity_cons, ih]
    cases f x <;> cases g x <;> cases parity (xs.map f) <;> cases parity (xs.map g) <;> rfl

private theorem parity_fubini {α β : Type} (xs : List α) (ys : List β) (f : α → β → Bool) :
    parity (xs.map (fun x => parity (ys.map (fun y => f x y)))) =
      parity (ys.map (fun y => parity (xs.map (fun x => f x y)))) := by
  induction xs with
  | nil =>
    simp only [List.map_nil, parity_nil]
    exact (parity_map_false ys).symm
  | cons x xs ih =>
    simp only [List.map_cons, parity_cons, ih]
    exact (parity_map_xor ys (f x) (fun y => parity (xs.map (fun x' => f x' y)))).symm

/-- Weight of a single `decide (· = a)` indicator over a nodup list containing `a`. -/
private theorem weight_map_eq_mem {α : Type} [DecidableEq α]
    (l : List α) (hnd : l.Nodup) (a : α) (ha : a ∈ l) :
    weight (l.map (fun x => decide (x = a))) = 1 := by
  induction l with
  | nil => cases ha
  | cons x xs ih =>
    simp only [List.nodup_cons] at hnd
    simp only [List.mem_cons] at ha
    simp only [List.map_cons]
    by_cases hxa : x = a
    · subst hxa
      simp only [decide_true, weight]
      have : ∀ (l' : List α), x ∉ l' → weight (l'.map (fun y => decide (y = x))) = 0 := by
        intro l' hnot
        induction l' with
        | nil => rfl
        | cons y ys ihy =>
          simp only [List.mem_cons, not_or] at hnot
          have hne : y ≠ x := Ne.symm hnot.1
          simp [hne, weight, ihy hnot.2]
      rw [this xs hnd.1]
    · simp only [decide_eq_false hxa, weight]
      rcases ha with rfl | hmem
      · contradiction
      · exact ih hnd.2 hmem

/-- Complement law for boolean weights over any list. -/
private theorem weight_map_add_not {α : Type} (l : List α) (f : α → Bool) :
    weight (l.map f) + weight (l.map (fun x => !(f x))) = l.length := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.map_cons, List.length_cons]
    cases f x <;> simp [weight] <;> omega

/-- Disjoint OR additivity for boolean weights. -/
private theorem weight_map_or_disjoint {α : Type} (l : List α) (f g : α → Bool)
    (hdisj : ∀ x ∈ l, (f x && g x) = false) :
    weight (l.map (fun x => f x || g x)) = weight (l.map f) + weight (l.map g) := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.map_cons]
    have hx := hdisj x (List.mem_cons_self ..)
    have ih' := ih (fun y hy => hdisj y (List.mem_cons_of_mem x hy))
    cases hf : f x <;> cases hg : g x <;> simp [hf, hg] at hx
    · simp [weight, ih']
    · simp [weight, ih']; omega
    · simp [weight, ih']; omega

/-- The all-ones vector on `Fin n`. -/
def allTrue (n : Nat) : Fin n → Bool := fun _ => true

/-- Matrix-vector multiplication over `𝔽₂`. -/
def matVecMul {n : Nat} (M : Fin n → Fin n → Bool) (v : Fin n → Bool) : Fin n → Bool :=
  fun i => parity ((List.finRange n).map (fun j => M i j && v j))

/-- The matrix `J - I` over `𝔽₂` (off-diagonal entries `true`, diagonal `false`). -/
def J_minus_I (n : Nat) (i j : Fin n) : Bool := decide (i ≠ j)

private theorem mem_finRange' {n : Nat} (i : Fin n) : i ∈ List.finRange n := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    rw [List.finRange_succ]
    refine Fin.cases (List.mem_cons_self ..) (fun j => List.mem_cons_of_mem _ ?_) i
    exact List.mem_map.mpr ⟨j, ih j, rfl⟩

private theorem nodup_finRange' (n : Nat) : (List.finRange n).Nodup := by
  induction n with
  | zero => simp [List.finRange_zero]
  | succ n ih =>
    rw [List.finRange_succ, List.nodup_cons]
    refine ⟨?_, ?_⟩
    · intro h
      rcases List.mem_map.mp h with ⟨j, _, hj⟩
      exact absurd hj (Fin.succ_ne_zero j)
    · exact List.Pairwise.map Fin.succ
        (fun _ _ hne heq => hne (Fin.ext (Nat.succ.inj (congrArg Fin.val heq)))) ih

/-- Row weight of `J - I` is `n - 1` for every row `i : Fin n`. -/
theorem rowWeight_J_minus_I (n : Nat) (i : Fin n) :
    weight ((List.finRange n).map (J_minus_I n i)) = n - 1 := by
  have hcomp := weight_map_add_not (List.finRange n) (fun j => decide (j = i))
  have h1 : weight ((List.finRange n).map (fun j => decide (j = i))) = 1 :=
    weight_map_eq_mem (List.finRange n) (nodup_finRange' n) i (mem_finRange' i)
  have hlen : (List.finRange n).length = n := List.length_finRange
  have heq : (List.finRange n).map (J_minus_I n i) =
      (List.finRange n).map (fun j => !(decide (j = i))) := by
    apply List.map_congr_left
    intro j _
    simp only [J_minus_I]
    by_cases h : j = i
    · subst h; simp
    · have h' : i ≠ j := Ne.symm h
      simp [h, h']
  rw [heq]
  omega

/-- Column weight of `J - I` is `n - 1` for every column `j : Fin n`. -/
theorem colWeight_J_minus_I (n : Nat) (j : Fin n) :
    weight ((List.finRange n).map (fun i => J_minus_I n i j)) = n - 1 := by
  have heq : (List.finRange n).map (fun i => J_minus_I n i j) =
      (List.finRange n).map (J_minus_I n j) := by
    apply List.map_congr_left
    intro i _
    simp only [J_minus_I]
    by_cases h : i = j
    · subst h; simp
    · have h' : j ≠ i := Ne.symm h
      simp [h, h']
  rw [heq]
  exact rowWeight_J_minus_I n j

/-- For `J - I`, every row and column weight `n - 1` is odd iff `n % 2 = 0` (for `n ≥ 1`). -/
theorem weight_J_minus_I_odd_iff {n : Nat} (hn : 0 < n) :
    (n - 1) % 2 = 1 ↔ n % 2 = 0 := by
  omega

/-- Applying `J - I` to the all-ones vector gives `decide (n % 2 = 0)` at every coordinate. -/
theorem matVecMul_J_minus_I_allTrue (n : Nat) (i : Fin n) :
    matVecMul (J_minus_I n) (allTrue n) i = decide (n % 2 = 0) := by
  simp only [matVecMul, allTrue, Bool.and_true]
  rw [parity_eq_weight_mod2, rowWeight_J_minus_I]
  have hn : 0 < n := Nat.lt_of_le_of_lt (Nat.zero_le i.val) i.isLt
  have : ((n - 1) % 2 = 1) ↔ (n % 2 = 0) := weight_J_minus_I_odd_iff hn
  by_cases h : n % 2 = 0
  · simp [h, this.mpr h]
  · simp [h, show ¬ ((n - 1) % 2 = 1) from fun h' => h (this.mp h')]

/-- The `fanOut0` matrix: identity plus column 0 set for all rows `i ≠ 0`. -/
def fanOut0 (n : Nat) (i j : Fin n) : Bool :=
  decide (i = j) || (decide (i.val ≠ 0) && decide (j.val = 0))

/-- Row weight of `fanOut0` at row 0 is `1` (odd). -/
theorem rowWeight_fanOut0_zero {n : Nat} (i : Fin n) (hi : i.val = 0) :
    weight ((List.finRange n).map (fanOut0 n i)) = 1 := by
  have heq : (List.finRange n).map (fanOut0 n i) =
      (List.finRange n).map (fun j => decide (j = i)) := by
    apply List.map_congr_left
    intro j _
    simp only [fanOut0, hi, ne_eq, not_true_eq_false, decide_false, Bool.false_and, Bool.or_false]
    by_cases h : j = i
    · subst h; simp
    · simp [h, Ne.symm h]
  rw [heq]
  exact weight_map_eq_mem (List.finRange n) (nodup_finRange' n) i (mem_finRange' i)

/-- Row weight of `fanOut0` at any row `i > 0` is `2` (even). -/
theorem rowWeight_fanOut0_pos {n : Nat} (i : Fin n) (hi : i.val ≠ 0) :
    weight ((List.finRange n).map (fanOut0 n i)) = 2 := by
  have h0lt : 0 < n := Nat.lt_of_le_of_lt (Nat.zero_le i.val) i.isLt
  let z0 : Fin n := ⟨0, h0lt⟩
  have hiz0 : i ≠ z0 := fun h => hi (congrArg Fin.val h)
  have heq : (List.finRange n).map (fanOut0 n i) =
      (List.finRange n).map (fun j => decide (j = i) || decide (j = z0)) := by
    apply List.map_congr_left
    intro j _
    simp only [fanOut0, hi, ne_eq, not_false_eq_true, decide_true, Bool.true_and]
    have h1 : decide (i = j) = decide (j = i) := by
      by_cases h : j = i
      · subst h; simp
      · simp [h, Ne.symm h]
    have h2 : decide (j.val = 0) = decide (j = z0) := by
      by_cases h : j = z0
      · subst h; simp [z0]
      · have : j.val ≠ 0 := fun hv => h (Fin.ext hv)
        simp [h, this]
    rw [h1, h2]
  rw [heq]
  rw [weight_map_or_disjoint (List.finRange n)
        (fun j => decide (j = i))
        (fun j => decide (j = z0))]
  · rw [weight_map_eq_mem (List.finRange n) (nodup_finRange' n) i (mem_finRange' i),
        weight_map_eq_mem (List.finRange n) (nodup_finRange' n) z0 (mem_finRange' z0)]
  · intro j _
    by_cases h1 : j = i
    · subst h1; simp [hiz0]
    · simp [h1]

/-- Column weight of `fanOut0` at column 0 is `n` (odd iff `n % 2 = 1`). -/
theorem colWeight_fanOut0_zero {n : Nat} (j : Fin n) (hj : j.val = 0) :
    weight ((List.finRange n).map (fun i => fanOut0 n i j)) = n := by
  have heq : (List.finRange n).map (fun i => fanOut0 n i j) =
      List.replicate n true := by
    have h1 : (List.finRange n).map (fun i => fanOut0 n i j) =
        (List.finRange n).map (fun _ => true) := by
      apply List.map_congr_left
      intro i _
      simp only [fanOut0, hj, decide_true, Bool.and_true]
      by_cases hi : i.val = 0
      · have : i = j := Fin.ext (by omega)
        simp [this]
      · simp [hi]
    rw [h1, List.map_const', List.length_finRange]
  rw [heq]
  have : ∀ m, weight (List.replicate m true) = m := by
    intro m
    induction m with
    | zero => rfl
    | succ m ih => simp [List.replicate_succ, weight, ih]
  exact this n

/-- Column weight of `fanOut0` at any column `j > 0` is `1` (odd). -/
theorem colWeight_fanOut0_pos {n : Nat} (j : Fin n) (hj : j.val ≠ 0) :
    weight ((List.finRange n).map (fun i => fanOut0 n i j)) = 1 := by
  have heq : (List.finRange n).map (fun i => fanOut0 n i j) =
      (List.finRange n).map (fun i => decide (i = j)) := by
    apply List.map_congr_left
    intro i _
    simp [fanOut0, hj]
  rw [heq]
  exact weight_map_eq_mem (List.finRange n) (nodup_finRange' n) j (mem_finRange' j)

/-- Row-parity corollary for `fanOut0`: row 0 evaluates to `true` (odd). -/
theorem matVecMul_fanOut0_allTrue_zero {n : Nat} (i : Fin n) (hi : i.val = 0) :
    matVecMul (fanOut0 n) (allTrue n) i = true := by
  simp only [matVecMul, allTrue, Bool.and_true]
  rw [parity_eq_weight_mod2, rowWeight_fanOut0_zero i hi]
  rfl

/-- Row-parity corollary for `fanOut0`: every row `i > 0` evaluates to `false` (even). -/
theorem matVecMul_fanOut0_allTrue_pos {n : Nat} (i : Fin n) (hi : i.val ≠ 0) :
    matVecMul (fanOut0 n) (allTrue n) i = false := by
  simp only [matVecMul, allTrue, Bool.and_true]
  rw [parity_eq_weight_mod2, rowWeight_fanOut0_pos i hi]
  rfl

/-- Column-parity corollary for `fanOut0`: column 0 is odd iff `n % 2 = 1`. -/
theorem matVecMul_fanOut0_transpose_allTrue_zero {n : Nat} (j : Fin n) (hj : j.val = 0) :
    matVecMul (fun c r => fanOut0 n r c) (allTrue n) j = decide (n % 2 = 1) := by
  simp only [matVecMul, allTrue, Bool.and_true]
  rw [parity_eq_weight_mod2, colWeight_fanOut0_zero j hj]

/-- Column-parity corollary for `fanOut0`: every column `j > 0` evaluates to `true` (odd). -/
theorem matVecMul_fanOut0_transpose_allTrue_pos {n : Nat} (j : Fin n) (hj : j.val ≠ 0) :
    matVecMul (fun c r => fanOut0 n r c) (allTrue n) j = true := by
  simp only [matVecMul, allTrue, Bool.and_true]
  rw [parity_eq_weight_mod2, colWeight_fanOut0_pos j hj]
  rfl

/-! ## 3. WS6-1.2 — Universal Graph-State Symplectic Commutation Identity -/

/-- Binary Pauli vector `(x, z) : (Fin n → Bool) × (Fin n → Bool)`. -/
abbrev Pauli (n : Nat) := (Fin n → Bool) × (Fin n → Bool)

/-- Conjugation by the graph-state `CZ` circuit associated with adjacency matrix `adj`:
    `(x, z) ↦ (x, z ⊕ adj · x)`. -/
def czConj {n : Nat} (adj : Fin n → Fin n → Bool) (p : Pauli n) : Pauli n :=
  (p.1, fun i => xor (p.2 i) (matVecMul adj p.1 i))

/-- `czConj adj` is an involution for **all** `adj` (symmetry is not even needed). -/
theorem czConj_involutive {n : Nat} (adj : Fin n → Fin n → Bool) (p : Pauli n) :
    czConj adj (czConj adj p) = p := by
  cases p with
  | mk x z =>
    simp only [czConj]
    congr 1
    funext i
    rw [xor_cancel_right]

/-- `𝔽₂` dot product of two bitvectors on `Fin n`. -/
def dot {n : Nat} (u v : Fin n → Bool) : Bool :=
  parity ((List.finRange n).map (fun i => u i && v i))

/-- Symplectic inner product `⟨(x₁, z₁), (x₂, z₂)⟩ = x₁ · z₂ ⊕ z₁ · x₂` over `𝔽₂`. -/
def sympInner {n : Nat} (p q : Pauli n) : Bool :=
  xor (dot p.1 q.2) (dot p.2 q.1)

private theorem dot_comm {n : Nat} (u v : Fin n → Bool) : dot u v = dot v u := by
  simp only [dot]
  congr 1
  apply List.map_congr_left
  intro i _
  exact Bool.and_comm (u i) (v i)

private theorem dot_xor_right {n : Nat} (u v w : Fin n → Bool) :
    dot u (fun i => xor (v i) (w i)) = xor (dot u v) (dot u w) := by
  simp only [dot]
  rw [← parity_map_xor]
  congr 1
  apply List.map_congr_left
  intro i _
  exact bool_and_xor_distrib_left (u i) (v i) (w i)

private theorem dot_xor_left {n : Nat} (u v w : Fin n → Bool) :
    dot (fun i => xor (u i) (v i)) w = xor (dot u w) (dot v w) := by
  rw [dot_comm, dot_xor_right, dot_comm w u, dot_comm w v]

private theorem bool_and_parity {α : Type} (b : Bool) (l : List α) (f : α → Bool) :
    (b && parity (l.map f)) = parity (l.map (fun x => b && f x)) := by
  induction l with
  | nil =>
    simp [parity_nil]
  | cons x xs ih =>
    simp only [List.map_cons, parity_cons, bool_and_xor_distrib_left, ih]

/-- For any symmetric matrix `adj`, `matVecMul adj` is self-adjoint under the `𝔽₂` dot product. -/
theorem dot_matVecMul_symm {n : Nat} (adj : Fin n → Fin n → Bool)
    (hsym : ∀ i j, adj i j = adj j i) (u v : Fin n → Bool) :
    dot u (matVecMul adj v) = dot v (matVecMul adj u) := by
  simp only [dot, matVecMul]
  have hL : (List.finRange n).map (fun i => u i && parity ((List.finRange n).map (fun j => adj i j && v j))) =
      (List.finRange n).map (fun i => parity ((List.finRange n).map (fun j => u i && (adj i j && v j)))) := by
    apply List.map_congr_left
    intro i _
    exact bool_and_parity (u i) (List.finRange n) (fun j => adj i j && v j)
  rw [hL, parity_fubini]
  congr 1
  apply List.map_congr_left
  intro j _
  have hR : (List.finRange n).map (fun i => u i && (adj i j && v j)) =
      (List.finRange n).map (fun i => v j && (adj j i && u i)) := by
    apply List.map_congr_left
    intro i _
    rw [hsym i j]
    cases u i <;> cases v j <;> cases adj j i <;> rfl
  rw [hR]
  exact (bool_and_parity (v j) (List.finRange n) (fun i => adj j i && u i)).symm

/-- **WS6-1.2 Symplectic Preservation (symmetric adjacency):**
    `czConj adj` preserves the symplectic inner product whenever `adj` is symmetric. -/
theorem czConj_preserves_sympInner_of_symm {n : Nat} (adj : Fin n → Fin n → Bool)
    (hsym : ∀ i j, adj i j = adj j i) (p q : Pauli n) :
    sympInner (czConj adj p) (czConj adj q) = sympInner p q := by
  cases p with
  | mk x1 z1 =>
    cases q with
    | mk x2 z2 =>
      simp only [sympInner, czConj, dot_xor_right, dot_xor_left]
      have hself : dot (matVecMul adj x1) x2 = dot x1 (matVecMul adj x2) := by
        rw [dot_comm, dot_matVecMul_symm adj hsym x2 x1]
      rw [hself]
      cases dot x1 z2 <;> cases dot z1 x2 <;> cases dot x1 (matVecMul adj x2) <;> rfl

/-- **WS6-1.2 Universal Graph-State Symplectic Commutation Identity:**
    For any simple undirected graph (`adj` symmetric and irreflexive),
    `czConj adj` is a symplectic (Clifford) automorphism. -/
theorem czConj_preserves_sympInner {n : Nat} (adj : Fin n → Fin n → Bool)
    (hsym : ∀ i j, adj i j = adj j i)
    (_hirr : ∀ i, adj i i = false)
    (p q : Pauli n) :
    sympInner (czConj adj p) (czConj adj q) = sympInner p q :=
  czConj_preserves_sympInner_of_symm adj hsym p q

/-- `czConj adj` maps the GHZ stabilizer generator `∏_j X_j` to a vector whose
    `Z`-component at qubit `i` is `deg(i) mod 2`. -/
theorem czConj_ghz_allX {n : Nat} (adj : Fin n → Fin n → Bool) :
    czConj adj (allTrue n, fun _ => false) =
      (allTrue n, fun i => decide (weight ((List.finRange n).map (adj i)) % 2 = 1)) := by
  simp only [czConj, matVecMul, allTrue, Bool.and_true, false_xor']
  congr 1
  funext i
  exact parity_eq_weight_mod2 ((List.finRange n).map (adj i))

/-- `czConj adj` fixes every pure-`Z` stabilizer generator `(0, z)` identically
    (in particular, every `Z_0 Z_j` generator). -/
theorem czConj_fixes_Z {n : Nat} (adj : Fin n → Fin n → Bool) (z : Fin n → Bool) :
    czConj adj (fun _ => false, z) = (fun _ => false, z) := by
  simp only [czConj]
  congr 1
  funext i
  simp only [matVecMul, Bool.and_false, parity_map_false, xor_false']

end OptionA.DomainWallAndGraph
