/-!
  OptionA.CounterexamplesAndAlgebra
  ---------------------------------
  100% pure Lean 4 (v4.20.0), zero Mathlib, zero `sorry`, zero `axiom`, zero `admit`.

  Kernel-checked exact integer / algebraic proofs for:
  1. WS6-1.1 (Fixed): Exact Type I counterexample `U = V H_0 V†` on `n = 3` qubits,
     represented exactly via the integer matrix `M = √2 * U = V * (√2 H_0) * V`.
  2. WS7-3.3: Exact `n = 2` forward vs. original product state counterexample (`CNOT_01`).
  3. WS6-2.4: Exact multi-frame pairwise sum identities for all `K : Nat` and `c : Fin K → Int`.
  4. WS6-2.1: Exact algebraic core of `χ ≤ (1 + t^2) / 2` over scaled integers.
  5. WS6-2.2: Exact dual-Ising denominator check `29 < 2 * (9 + 4 * √2) < 30`.
-/

namespace OptionA.CounterexamplesAndAlgebra

/-! ## Pure-Lean finite summation and integer matrix helpers -/

/-- Exact finite sum `∑_{i : Fin n} f i` over `Int`. -/
def sumFin : (n : Nat) → (Fin n → Int) → Int
  | 0, _ => 0
  | n + 1, f => sumFin n (fun i => f i.castSucc) + f (Fin.last n)

@[simp] theorem sumFin_zero (f : Fin 0 → Int) : sumFin 0 f = 0 := rfl

theorem sumFin_succ (n : Nat) (f : Fin (n + 1) → Int) :
    sumFin (n + 1) f = sumFin n (fun i => f i.castSucc) + f (Fin.last n) := rfl

theorem sumFin_congr {n : Nat} {f g : Fin n → Int} (h : ∀ i, f i = g i) :
    sumFin n f = sumFin n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp [sumFin_succ, ih (fun i => h i.castSucc), h (Fin.last n)]

theorem sumFin_add (n : Nat) (f g : Fin n → Int) :
    sumFin n (fun i => f i + g i) = sumFin n f + sumFin n g := by
  induction n with
  | zero => simp [sumFin]
  | succ n ih =>
    simp [sumFin_succ, ih]
    omega

theorem sumFin_const (n : Nat) (c : Int) :
    sumFin n (fun _ => c) = (n : Int) * c := by
  induction n with
  | zero => simp [sumFin]
  | succ n ih =>
    simp [sumFin_succ, ih, Int.add_mul]

theorem sumFin_const_mul (n : Nat) (c : Int) (f : Fin n → Int) :
    sumFin n (fun i => c * f i) = c * sumFin n f := by
  induction n with
  | zero => simp [sumFin]
  | succ n ih =>
    simp [sumFin_succ, ih, Int.mul_add]

theorem sumFin_mul_const (n : Nat) (f : Fin n → Int) (c : Int) :
    sumFin n (fun i => f i * c) = sumFin n f * c := by
  induction n with
  | zero => simp [sumFin]
  | succ n ih =>
    simp [sumFin_succ, ih, Int.add_mul]

theorem sumFin_ite_eq {n : Nat} (i : Fin n) (g : Fin n → Int) :
    sumFin n (fun j => if i = j then g j else 0) = g i := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    rw [sumFin_succ]
    refine Fin.lastCases ?_ ?_ i
    · have hzero : sumFin n (fun j => if Fin.last n = j.castSucc then g j.castSucc else 0) = 0 := by
        calc
          sumFin n (fun j => if Fin.last n = j.castSucc then g j.castSucc else 0)
              = sumFin n (fun _ => (0 : Int)) := by
                apply sumFin_congr
                intro j
                have hne : Fin.last n ≠ j.castSucc := by
                  intro heq
                  have hv := congrArg Fin.val heq
                  simp at hv
                  omega
                simp [hne]
          _ = 0 := by simp [sumFin_const]
      simp [hzero]
    · intro k
      have hne_last : k.castSucc ≠ Fin.last n := by
        intro heq
        have hv := congrArg Fin.val heq
        simp at hv
        omega
      have hcast : ∀ j : Fin n, (k.castSucc = j.castSucc) ↔ (k = j) := by
        intro j
        constructor
        · intro heq
          apply Fin.ext
          have hv := congrArg Fin.val heq
          simpa using hv
        · intro heq; simp [heq]
      have hrec : sumFin n (fun j => if k.castSucc = j.castSucc then g j.castSucc else 0) =
          sumFin n (fun j => if k = j then g j.castSucc else 0) := by
        apply sumFin_congr
        intro j
        by_cases hkj : k = j
        · simp [hkj]
        · have hne : k.castSucc ≠ j.castSucc := fun heq => hkj ((hcast j).mp heq)
          simp [hkj, hne]
      rw [hrec, ih k (fun j => g j.castSucc)]
      simp [hne_last]

theorem sumFin_ite_ne {n : Nat} (i : Fin n) (g : Fin n → Int) :
    sumFin n (fun j => if i = j then 0 else g j) = sumFin n g - g i := by
  have hsplit : sumFin n (fun j => (if i = j then g j else 0) + (if i = j then 0 else g j)) =
      sumFin n g := by
    apply sumFin_congr
    intro j
    by_cases hij : i = j <;> simp [hij]
  rw [sumFin_add, sumFin_ite_eq] at hsplit
  omega

/-- Square matrix over `Int`. -/
abbrev Mat (n : Nat) := Fin n → Fin n → Int

/-- Vector over `Int`. -/
abbrev Vec (n : Nat) := Fin n → Int

/-- Matrix multiplication over `Int`. -/
def matMul {n : Nat} (A B : Mat n) : Mat n :=
  fun i j => sumFin n (fun k => A i k * B k j)

/-- Matrix-vector multiplication over `Int`. -/
def matVec {n : Nat} (A : Mat n) (v : Vec n) : Vec n :=
  fun i => sumFin n (fun k => A i k * v k)

/-- Matrix transpose. -/
def transpose {n : Nat} (A : Mat n) : Mat n :=
  fun i j => A j i

/-- Identity matrix over `Int`. -/
def idMat (n : Nat) : Mat n :=
  fun i j => if i = j then 1 else 0

/-- Scalar multiplication of a matrix over `Int`. -/
def scaleMat {n : Nat} (c : Int) (A : Mat n) : Mat n :=
  fun i j => c * A i j

/-! ## 1. WS6-1.1 (Fixed): Exact Type I Counterexample `U = V H_0 V†` on `n = 3` qubits

We encode computational basis states `|x₀ x₁ x₂⟩` as `x = 4*x₀ + 2*x₁ + x₂ ∈ Fin 8`.
Scaling `H_0` by `√2` gives an **exact integer matrix** `M = √2 * U = V * H0Scaled * V`
with entries in `{-1, 0, 1}`. Hence:
- `M * Mᵀ = 2 * I₈` certifies `U U† = I₈` exactly.
- `M * Z₀Z₁ = Z₀Z₁ * M` and `M * Z₀Z₂ = Z₀Z₂ * M` certify exact commutation.
- `M * (√2 |GHZ₃⟩) = 2 |000⟩` certifies `U |GHZ₃⟩ = |000⟩` exactly (dividing by `√2 * √2 = 2`).
-/

/-- Fan-out permutation `V`: `|x₀, x₁, x₂⟩ ↦ |x₀, x₁ ⊕ x₀, x₂ ⊕ x₀⟩`. -/
def vPerm (x : Fin 8) : Fin 8 :=
  if x.val ≥ 4 then ⟨(x.val ^^^ 3) % 8, Nat.mod_lt _ (by decide)⟩ else x

theorem vPerm_involutive : ∀ x : Fin 8, vPerm (vPerm x) = x := by decide

/-- Permutation matrix of `V`. -/
def V : Mat 8 :=
  fun i j => if i = vPerm j then 1 else 0

/-- Exact integer matrix `√2 * H₀`: `|x₀, x₁, x₂⟩ ↦ |0, x₁, x₂⟩ + (-1)^{x₀} |1, x₁, x₂⟩`. -/
def H0Scaled : Mat 8 :=
  fun i j =>
    let i0 := i.val / 4
    let j0 := j.val / 4
    let irest := i.val % 4
    let jrest := j.val % 4
    if irest = jrest then
      (if i0 = 1 ∧ j0 = 1 then -1 else 1)
    else 0

/-- Exact integer matrix `M = √2 * U = V * (√2 * H₀) * V`. -/
def M : Mat 8 := matMul V (matMul H0Scaled V)

/-- Diagonal Pauli observable `Z₀ Z₁` on 3 qubits. -/
def Z0Z1 : Mat 8 :=
  fun i j =>
    if i = j then
      (if (i.val / 4 + (i.val / 2) % 2) % 2 = 0 then 1 else -1)
    else 0

/-- Diagonal Pauli observable `Z₀ Z₂` on 3 qubits. -/
def Z0Z2 : Mat 8 :=
  fun i j =>
    if i = j then
      (if (i.val / 4 + i.val % 2) % 2 = 0 then 1 else -1)
    else 0

/-- Scaled GHZ state `√2 |GHZ₃⟩ = |000⟩ + |111⟩`. -/
def ghzScaled : Vec 8
  | ⟨0, _⟩ => 1
  | ⟨7, _⟩ => 1
  | _ => 0

/-- Scaled computational basis state `2 |000⟩`. -/
def ket000Scaled2 : Vec 8
  | ⟨0, _⟩ => 2
  | _ => 0

/-- `V` is orthogonal (and symmetric, since it is an involution). -/
theorem V_orthogonal : ∀ i j : Fin 8, matMul V (transpose V) i j = idMat 8 i j := by decide

/-- `M` is symmetric (`Mᵀ = M`), so `U` is Hermitian as well as unitary. -/
theorem M_symmetric : ∀ i j : Fin 8, M i j = M j i := by decide

/-- **WS6-1.1 (a)**: Exact scaled unitarity `M * Mᵀ = 2 * I₈` (i.e. `U * U† = I₈`). -/
theorem M_is_scaled_unitary :
    ∀ i j : Fin 8, matMul M (transpose M) i j = scaleMat 2 (idMat 8) i j := by decide

/-- **WS6-1.1 (b)**: `U` preserves `Z₀ Z₁` pointwise (`M * Z₀Z₁ = Z₀Z₁ * M`). -/
theorem M_comm_Z0Z1 :
    ∀ i j : Fin 8, matMul M Z0Z1 i j = matMul Z0Z1 M i j := by decide

/-- **WS6-1.1 (c)**: `U` preserves `Z₀ Z₂` pointwise (`M * Z₀Z₂ = Z₀Z₂ * M`). -/
theorem M_comm_Z0Z2 :
    ∀ i j : Fin 8, matMul M Z0Z2 i j = matMul Z0Z2 M i j := by decide

/-- **WS6-1.1 (d)**: `U` destroys sender entropy on `|GHZ₃⟩`:
`M * (√2 |GHZ₃⟩) = 2 |000⟩`, i.e., `U |GHZ₃⟩ = |000⟩` exactly. -/
theorem M_ghz_eq_2_ket000 :
    ∀ i : Fin 8, matVec M ghzScaled i = ket000Scaled2 i := by decide

/-! ## 2. WS7-3.3: Exact `n = 2` Forward vs. Original Product State Counterexample

On `n = 2` qubits, `CNOT₀₁` maps `|+0⟩` (scaled `|00⟩ + |10⟩`) to the maximally entangled
Bell state `(|00⟩ + |11⟩)/√2` (not a product state at `t = 0`), while fixing `|++⟩`.
-/

/-- `CNOT₀₁` basis permutation on 2 qubits: `|x₀, x₁⟩ ↦ |x₀, x₁ ⊕ x₀⟩`. -/
def cnot01Perm (x : Fin 4) : Fin 4 :=
  if x.val ≥ 2 then ⟨(x.val ^^^ 1) % 4, Nat.mod_lt _ (by decide)⟩ else x

/-- `CNOT₀₁` permutation matrix on 2 qubits. -/
def CNOT01 : Mat 4 :=
  fun i j => if i = cnot01Perm j then 1 else 0

/-- Scaled state `√2 |+0⟩ = |00⟩ + |10⟩`. -/
def plusZeroScaled : Vec 4
  | ⟨0, _⟩ => 1
  | ⟨2, _⟩ => 1
  | _ => 0

/-- Scaled Bell state `√2 |Φ⁺⟩ = |00⟩ + |11⟩`. -/
def bellScaled : Vec 4
  | ⟨0, _⟩ => 1
  | ⟨3, _⟩ => 1
  | _ => 0

/-- Scaled state `2 |++⟩ = |00⟩ + |01⟩ + |10⟩ + |11⟩`. -/
def plusPlusScaled : Vec 4 := fun _ => 1

/-- `CNOT₀₁` is orthogonal (unitary). -/
theorem CNOT01_orthogonal :
    ∀ i j : Fin 4, matMul CNOT01 (transpose CNOT01) i j = idMat 4 i j := by decide

/-- **WS7-3.3 (a)**: `CNOT₀₁ |+0⟩ = |Φ⁺⟩` (exact scaled equality). -/
theorem CNOT01_plusZero_eq_bell :
    ∀ i : Fin 4, matVec CNOT01 plusZeroScaled i = bellScaled i := by decide

/-- **WS7-3.3 (b)**: `|Φ⁺⟩` (scaled) cannot factor as a product state `|a⟩ ⊗ |b⟩`
(the exact minor determinant obstruction `1 * 1 = 0 * 0`). -/
theorem bell_not_product :
    ¬ ∃ (a0 a1 b0 b1 : Int),
      a0 * b0 = bellScaled ⟨0, by decide⟩ ∧
      a0 * b1 = bellScaled ⟨1, by decide⟩ ∧
      a1 * b0 = bellScaled ⟨2, by decide⟩ ∧
      a1 * b1 = bellScaled ⟨3, by decide⟩ := by
  rintro ⟨a0, a1, b0, b1, h00, h01, h10, h11⟩
  have hprod : (a0 * b0) * (a1 * b1) = (a0 * b1) * (a1 * b0) := by
    calc
      (a0 * b0) * (a1 * b1) = a0 * (b0 * (a1 * b1)) := Int.mul_assoc _ _ _
      _ = a0 * ((a1 * b1) * b0) := by rw [Int.mul_comm b0 (a1 * b1)]
      _ = a0 * (b1 * (a1 * b0)) := by rw [Int.mul_comm a1 b1, Int.mul_assoc b1 a1 b0]
      _ = (a0 * b1) * (a1 * b0) := (Int.mul_assoc _ _ _).symm
  rw [h00, h01, h10, h11] at hprod
  exact (by decide : (1 : Int) * 1 ≠ 0 * 0) hprod

/-- **WS7-3.3 (c)**: `CNOT₀₁` fixes `|++⟩` (exact scaled equality). -/
theorem CNOT01_fixes_plusPlus :
    ∀ i : Fin 4, matVec CNOT01 plusPlusScaled i = plusPlusScaled i := by decide

/-! ## 3. WS6-2.4: Exact Multi-Frame Pairwise Sum Identities -/

/-- **WS6-2.4 (a)**: For all `K : Nat` and `c : Fin K → Int`,
`∑ i, ∑ j, (c i + c j) = 2 * K * ∑ i, c i`. -/
theorem pairwise_sum_eq (K : Nat) (c : Fin K → Int) :
    sumFin K (fun i => sumFin K (fun j => c i + c j)) = 2 * (K : Int) * sumFin K c := by
  have hinner : ∀ i : Fin K,
      sumFin K (fun j => c i + c j) = (K : Int) * c i + sumFin K c := by
    intro i
    rw [sumFin_add, sumFin_const]
  rw [sumFin_congr hinner, sumFin_add, sumFin_const_mul, sumFin_const]
  calc
    (K : Int) * sumFin K c + (K : Int) * sumFin K c
        = ((K : Int) + (K : Int)) * sumFin K c := (Int.add_mul _ _ _).symm
    _ = 2 * (K : Int) * sumFin K c := by congr 1; omega

/-- **WS6-2.4 (b)**: Diagonal-subtracted form:
`∑ i, ∑ j, (if i = j then 0 else c i + c j) = 2 * (K - 1) * ∑ i, c i`. -/
theorem pairwise_sum_off_diag_eq (K : Nat) (c : Fin K → Int) :
    sumFin K (fun i => sumFin K (fun j => if i = j then 0 else c i + c j)) =
      2 * ((K : Int) - 1) * sumFin K c := by
  have hinner : ∀ i : Fin K,
      sumFin K (fun j => if i = j then 0 else c i + c j) =
        ((K : Int) - 2) * c i + sumFin K c := by
    intro i
    rw [sumFin_ite_ne, sumFin_add, sumFin_const]
    have hsub : (K : Int) * c i - 2 * c i = ((K : Int) - 2) * c i := (Int.sub_mul _ _ _).symm
    have h2 : 2 * c i = c i + c i := by omega
    rw [← hsub, h2]
    omega
  rw [sumFin_congr hinner, sumFin_add, sumFin_const_mul, sumFin_const]
  have hK : ((K : Int) - 2) * sumFin K c + (K : Int) * sumFin K c =
      2 * ((K : Int) - 1) * sumFin K c := by
    calc
      ((K : Int) - 2) * sumFin K c + (K : Int) * sumFin K c
          = (((K : Int) - 2) + (K : Int)) * sumFin K c := (Int.add_mul _ _ _).symm
      _ = (2 * ((K : Int) - 1)) * sumFin K c := by
            congr 1
            omega
  exact hK

/-! ## 4. WS6-2.1: Exact Algebraic Core of `χ ≤ (1 + t^2) / 2` -/

/-- Scaled integer form of `χ ≤ (1 + t^2) / 2`:
Given scale `S > 0`, `0 ≤ C ≤ e`, `0 ≤ ln2 ≤ S`, and
`S * (S - t2) ≤ 2 * ln2 * e + 2 * (S - ln2) * C`,
we obtain `S * (S - t2) ≤ 2 * S * e`. -/
theorem holevo_bound_core_scaled (S ln2 e C t2 : Int)
    (_hC_nonneg : 0 ≤ C)
    (hC_le_e : C ≤ e)
    (_hln2_nonneg : 0 ≤ ln2)
    (hln2_le_S : ln2 ≤ S)
    (hbound : S * (S - t2) ≤ 2 * ln2 * e + 2 * (S - ln2) * C) :
    S * (S - t2) ≤ 2 * S * e := by
  have hdiff_nonneg : 0 ≤ 2 * (S - ln2) := by omega
  have hmono : 2 * (S - ln2) * C ≤ 2 * (S - ln2) * e :=
    Int.mul_le_mul_of_nonneg_left hC_le_e hdiff_nonneg
  have hsum : 2 * ln2 * e + 2 * (S - ln2) * e = 2 * S * e := by
    calc
      2 * ln2 * e + 2 * (S - ln2) * e
          = (2 * ln2 + 2 * (S - ln2)) * e := (Int.add_mul _ _ _).symm
      _ = (2 * S) * e := by
            congr 1
            omega
  exact Int.le_trans hbound (Int.le_trans (Int.add_le_add_left hmono _) (Int.le_of_eq hsum))

/-- Cancelling the positive scale `S > 0` yields `S - t2 ≤ 2 * e`
(equivalently `1 - t^2 ≤ 2 * e`, i.e. `χ ≤ (1 + t^2) / 2`). -/
theorem holevo_bound_core (S ln2 e C t2 : Int)
    (hS : 0 < S)
    (hC_nonneg : 0 ≤ C)
    (hC_le_e : C ≤ e)
    (hln2_nonneg : 0 ≤ ln2)
    (hln2_le_S : ln2 ≤ S)
    (hbound : S * (S - t2) ≤ 2 * ln2 * e + 2 * (S - ln2) * C) :
    S - t2 ≤ 2 * e := by
  have hscaled : S * (S - t2) ≤ 2 * S * e :=
    holevo_bound_core_scaled S ln2 e C t2 hC_nonneg hC_le_e hln2_nonneg hln2_le_S hbound
  have hrhs : 2 * S * e = S * (2 * e) := by
    calc
      2 * S * e = (S * 2) * e := by rw [Int.mul_comm 2 S]
      _ = S * (2 * e) := Int.mul_assoc S 2 e
  rw [hrhs] at hscaled
  exact Int.le_of_mul_le_mul_left hscaled hS

/-! ## 5. WS6-2.2: Exact Dual-Ising Denominator Check -/

/-- Exact integer proof of `29 < C₀' < 30` where `C₀' = 2 * (9 + 4 * √2) = 18 + 8 * √2`:
equivalent to `(29 - 18)² < 8² * 2 < (30 - 18)²`, i.e., `121 < 128 < 144`. -/
theorem dual_ising_denom_bounds :
    (29 - 18) ^ 2 < 8 ^ 2 * 2 ∧ 8 ^ 2 * 2 < (30 - 18) ^ 2 := by
  decide

/-- Explicit expanded inequality `121 < 128 ∧ 128 < 144`. -/
theorem dual_ising_denom_expanded : (121 : Int) < 128 ∧ (128 : Int) < 144 := by
  omega

end OptionA.CounterexamplesAndAlgebra
