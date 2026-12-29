import GT.Finite

namespace GT
open Scalar Analysis Lean.Grind.CommRing
set_option grind.warning false
set_option exponentiation.threshold 2100

theorem cert50 : Certificate 49 400 141 39159 46105 463 61472 1709 := by
  constructor <;> decide +kernel
theorem cert100 : Certificate 99 25000 123 46105 53054 1063 69811 1977 := by
  constructor <;> decide +kernel
theorem cert200 : Certificate 199 150000 113 53054 60005 2402 77993 2287 := by
  constructor <;> decide +kernel

variable {R : Type} [Scalar R] [Analysis R] {m t k r l g p z a : Nat}
theorem binary_tail (k : Nat) : exp (-(N k*ln (2:R))) = 1/N (2^k) := by
  have h : 0 < (N (2^k) : R) := npos (Nat.pow_pos (by decide))
  have he := expLn h
  rw [logNatPow (by decide : 0 < 2), show N 2 = (2:R) from numeral _] at he
  have one : exp (0:R) = 1 := by
    have e := expLn (posNum (R := R) (by decide : 0 < 1))
    rw [lnOne] at e
    exact e
  have eq : exp (-(N k*ln (2:R))) * N (2^k) = 1 := by
    rw [← he, ← expAdd, neg_add_cancel, one]
  calc
    _ = (exp (-(N k*ln (2:R))) * N (2^k)) * (1 / N (2^k)) := by
      rw [mul_assoc, mul_comm (N (2^k)), divMul _ h, mul_one]
    _ = _ := by rw [eq, one_mul]

def AtMost (C : Ctx R m 2 t) (u : C.U) (x : R) : Prop :=
  ∀ (ρ : C.State) (p q : Fin t) (a b : Fin m → C.Axis),
    score C (C.view p ρ) a + score C (C.view q (C.push u ρ)) b ≤ x

theorem finite_haar (cert : Certificate m k r l g p z a)
    {C : Ctx R m 2 t} (H : Haar C) (net : Nonempty (ProperNet C))
    (ht : 0 < t) (htn : t ≤ m+1) :
    H.prob (fun u => ¬ AtMost C u (N r/100)) < 1/N (2^k) := by
  have h := haar_holevo H net cert.hm (by decide) ht
  rw [← binary_tail]
  refine le_lt (Scalar.trans (H.mono ?_) h) (expStrict (finite_failure cert ht htn))
  intro u bad good
  apply bad
  intro ρ i j x y
  exact cancel (npos cert.hm) (Scalar.trans (good ρ i j x y) (finite_score cert))

theorem haar50 {C : Ctx R 49 2 t} (H : Haar C) (net : Nonempty (ProperNet C))
    (ht : 0 < t) (htn : t ≤ 50) :
    H.prob (fun u => ¬ AtMost C u (141/100)) < 1/N (2^400) := by
  rw [← show N 141 = (141:R) from numeral _]
  exact finite_haar cert50 H net ht htn

theorem haar100 {C : Ctx R 99 2 t} (H : Haar C) (net : Nonempty (ProperNet C))
    (ht : 0 < t) (htn : t ≤ 100) :
    H.prob (fun u => ¬ AtMost C u (123/100)) < 1/N (2^25000) := by
  rw [← show N 123 = (123:R) from numeral _]
  exact finite_haar cert100 H net ht htn

theorem haar200 {C : Ctx R 199 2 t} (H : Haar C) (net : Nonempty (ProperNet C))
    (ht : 0 < t) (htn : t ≤ 200) :
    H.prob (fun u => ¬ AtMost C u (113/100)) < 1/N (2^150000) := by
  rw [← show N 113 = (113:R) from numeral _]
  exact finite_haar cert200 H net ht htn

end GT
