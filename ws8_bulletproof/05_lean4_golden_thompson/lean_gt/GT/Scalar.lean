import Std

/-! The fragment of ordered scalar arithmetic used below. No completeness needed. -/
namespace GT
open Lean.Grind CommRing
set_option grind.warning false

class Scalar (R : Type) extends CommRing R, LE R, LT R, Div R where
  refl (a : R) : a ≤ a
  trans {a b c : R} : a ≤ b → b ≤ c → a ≤ c
  lt_le {a b : R} : a < b → a ≤ b
  le_lt {a b c : R} : a ≤ b → b < c → a < c
  lt_iff (a b : R) : a < b ↔ ¬ b ≤ a
  plus {a b c d : R} : a ≤ b → c ≤ d → a + c ≤ b + d
  shift (c : R) {a b : R} : a + c ≤ b + c ↔ a ≤ b
  times {a b c : R} : 0 ≤ c → a ≤ b → c*a ≤ c*b
  cancel {a b c : R} : 0 < c → c*a ≤ c*b → a ≤ b
  positive {a b : R} : 0 < a → 0 < b → 0 < a*b
  castOrder {a b : Nat} : a ≤ b → (a : R) ≤ (b : R)
  castStrict {a b : Nat} : a < b → (a : R) < (b : R)
  divMul (a : R) {b : R} : 0 < b → a/b*b = a
  divPos {a b : R} : 0 < a → 0 < b → 0 < a/b

open Scalar
variable {R : Type} [Scalar R]
instance : Trans (α := R) (· ≤ ·) (· ≤ ·) (· ≤ ·) := ⟨trans⟩
instance : Trans (α := R) (· ≤ ·) (· < ·) (· < ·) := ⟨le_lt⟩

/-- Use a named embedding so polynomial normalization treats variables as atoms. -/
def N (n : Nat) : R := n
theorem numeral (n : Nat) : N n = (OfNat.ofNat n : R) := (ofNat_eq_natCast n).symm
theorem nsucc (n : Nat) : N (n+1) = (N n : R) + 1 := natCast_succ n
theorem nmul (n m : Nat) : N (n*m) = (N n : R) * N m := natCast_mul n m
theorem npow (n k : Nat) : N (n^k) = (N n : R)^k := by
  induction k with
  | zero => rw [Nat.pow_zero, pow_zero, numeral]
  | succ k ih => rw [Nat.pow_succ, nmul, ih, pow_succ]

theorem npos {n : Nat} (h : 0 < n) : 0 < (N n : R) := by
  rw [← natCast_zero]; exact castStrict h
theorem nn (n : Nat) : 0 ≤ (N n : R) := by
  rw [← natCast_zero]; exact castOrder (Nat.zero_le n)
theorem posNum {n : Nat} (h : 0 < n) : 0 < (OfNat.ofNat n : R) := by
  rw [← numeral (R := R) n]; exact npos h
theorem nonneg (n : Nat) : 0 ≤ (OfNat.ofNat n : R) := by rw [← numeral (R := R) n]; exact nn n
theorem numLe {n m : Nat} (h : n ≤ m) : (OfNat.ofNat n : R) ≤ OfNat.ofNat m := by
  rw [← numeral, ← numeral]; exact castOrder h
theorem numLt {n m : Nat} (h : n < m) : (OfNat.ofNat n : R) < OfNat.ofNat m := by
  rw [← numeral, ← numeral]; exact castStrict h

theorem move {a b c d : R} (h : a ≤ b) (e : a + d = b + c) : c ≤ d := by
  apply (shift b).mp
  rw [add_comm c, ← e, add_comm d]
  exact plus h (refl _)

theorem moveLt {a b c d : R} (h : a < b) (e : a + d = b + c) : c < d := by
  rw [lt_iff] at h ⊢
  exact fun hd => h (move hd (by rw [add_comm, e, add_comm]))

theorem mulNN {a b : R} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a*b := by
  have h := times ha hb
  rwa [mul_zero] at h

theorem product {a b c d : R} (ha : 0 ≤ a) (hd : 0 ≤ d) (hab : a ≤ b) (hcd : c ≤ d) :
    a*c ≤ b*d := by
  refine trans (times ha hcd) ?_
  rw [mul_comm a, mul_comm b]; exact times hd hab

theorem divLe {a b c : R} (hb : 0 < b) : a/b ≤ c ↔ a ≤ b*c := by
  have e : b*(a/b) = a := by rw [mul_comm, divMul _ hb]
  exact ⟨fun h => e ▸ times (lt_le hb) h, fun h => cancel hb (by rw [e]; exact h)⟩

theorem leDiv {a b c : R} (hb : 0 < b) : c ≤ a/b ↔ b*c ≤ a := by
  have e : b*(a/b) = a := by rw [mul_comm, divMul _ hb]
  exact ⟨fun h => e ▸ times (lt_le hb) h, fun h => cancel hb (by rw [e]; exact h)⟩

class Analysis (R : Type) [Scalar R] where
  ln : R → R
  exp : R → R
  expPos (x : R) : 0 < exp x
  expOrder {x y : R} : exp x ≤ exp y ↔ x ≤ y
  expLn {x : R} : 0 < x → exp (ln x) = x
  expAdd (x y : R) : exp (x+y) = exp x * exp y
  lnOne : ln 1 = 0
  lnPos {x : R} : 1 < x → 0 < ln x
  lnMono {x y : R} : 0 < x → x ≤ y → ln x ≤ ln y
  lnMul {x y : R} : 0 < x → 0 < y → ln (x*y) = ln x + ln y
  tangent {x y : R} : 0 < x → 0 < y → y*(ln x - ln y) ≤ x-y

open Analysis
variable [Analysis R]
theorem logNatPow {n : Nat} (hn : 0 < n) (k : Nat) :
    ln (N (n^k) : R) = N k * ln (N n) := by
  induction k with
  | zero => rw [Nat.pow_zero, numeral 1, lnOne, numeral 0, zero_mul]
  | succ k ih =>
    rw [Nat.pow_succ, nmul, lnMul (npos (Nat.pow_pos hn)) (npos hn), ih, nsucc]
    grind +ring only

theorem logPosNat {d : Nat} (hd : 1 < d) : 0 < ln (N d : R) := by
  apply lnPos; rw [← numeral 1]; exact castStrict hd

theorem expStrict {a b : R} (h : a < b) : exp a < exp b := by
  rw [lt_iff, expOrder, ← lt_iff]; exact h

end GT
