import GT.Scalar

namespace GT
open Scalar Analysis Lean.Grind.CommRing
set_option grind.warning false
variable {R : Type} [Scalar R] [Analysis R]

/-- n = m+1 throughout. Scores are measured in dits, so a perfect site scores one. -/
def reg (m : Nat) : R := ln (N m : R) - ln (N (m+1))
def cutoff (m d : Nat) : R := 4 * N (m+1) * N (m+1) / N (d^(m+1))
def budget (m d : Nat) : R :=
  N (d^4*m) * ln (1 + N (2*(m+1)) * ln (N (d*(m+1))) : R)
def failLog (m d t : Nat) : R :=
  2*(ln (N t) + budget m d + N (m+1)*ln (N d)) -
    (N (d^(m+1)) - 1) * (cutoff m d : R)
def topLog (m d : Nat) : R :=
  2*ln (2:R) + 2*ln (N (m+1)) + 2*ln (N d) - N (m+1)*ln (N d)
def scoreCap (m d : Nat) : R :=
  2*N m - N (m+1) + 2*ln (N (m+1))/(ln (N d) : R) + 2 +
    (2*ln 2 + 2 - 2*N m*reg m)/ln (N d)

variable {m d : Nat}
theorem reg_identity (hm : 0 < m) :
    (reg m : R) = ln (1 - 1/N (m+1)) := by
  have hn : 0 < (N (m+1) : R) := npos (by omega)
  have e : (1 - 1/N (m+1) : R) = N m/N (m+1) := by
    have aux (a b : R) (h : 0 < b) : (a*b)/b = a := by
      have he := divMul (a*b) h
      calc
        _ = ((a*b/b)*b)*(1/b) := by rw [mul_assoc, mul_comm b, divMul _ h, mul_one]
        _ = a := by rw [he, mul_assoc, mul_comm b, divMul _ h, mul_one]
    have eq : (1 - 1/N (m+1))*N (m+1) = (N m : R) := by
      rw [sub_eq_add_neg, right_distrib, one_mul, neg_mul, divMul _ hn, nsucc]
      grind +ring only
    rw [← aux (1 - 1/N (m+1)) _ hn, eq]
  rw [e]
  have h := lnMul (divPos (npos (R := R) hm) hn) hn
  rw [divMul _ hn] at h
  unfold reg
  rw [h]; grind +ring only

theorem reg_cost (hm : 0 < m) : -(N m * reg m : R) ≤ 1 := by
  have h := tangent (npos (R := R) (Nat.succ_pos m)) (npos hm)
  apply move h
  unfold reg
  rw [nsucc]; grind +ring only

omit [Analysis R] in
theorem cutoff_pos (m : Nat) (hd : 0 < d) : 0 < (cutoff m d : R) := by
  have hn : 0 < (N (m+1) : R) := npos (by omega)
  exact divPos (positive (positive (posNum (by decide : 0 < 4)) hn) hn) (npos (Nat.pow_pos hd))

omit [Analysis R] in
theorem cutoff_eq (m : Nat) (hd : 0 < d) :
    (cutoff m d : R) * N (d^(m+1)) = 4*N (m+1)*N (m+1) :=
  divMul _ (npos (Nat.pow_pos hd))

theorem trace_log (m : Nat) (hd : 0 < d) :
    ln ((cutoff m d : R) * N d * N d) = topLog m d := by
  have hn : 0 < (N (m+1) : R) := npos (by omega)
  have hD : 0 < (N (d^(m+1)) : R) := npos (Nat.pow_pos hd)
  have hp : 0 < (N d : R) := npos hd
  have hs := cutoff_pos (R := R) m hd
  have h2 : 0 < (2:R) := posNum (by decide : 0 < 2)
  have h4 := positive h2 h2
  have h := lnMul hs hD
  rw [cutoff_eq m hd, logNatPow hd, show (4:R) = 2*2 by grind +ring only,
    lnMul (positive h4 hn) hn, lnMul h4 hn, lnMul h2 h2] at h
  rw [lnMul (positive hs hp) hp, lnMul hs hp]
  unfold topLog
  grind +ring only

/-- Move both frame lower bounds across the trace bound, preserving all constants. -/
theorem holevo_sum_ceiling (m : Nat) (hd : 1 < d) (c₁ c₂ x y : R)
    (hx : N m*((c₁-1)*ln (N d) + reg m) ≤ x)
    (hy : N m*((c₂-1)*ln (N d) + reg m) ≤ y)
    (hxy : x+y ≤ topLog m d + 2) :
    N m*(c₁+c₂) ≤ scoreCap m d := by
  have hp := logPosNat (R := R) hd
  apply cancel hp
  apply move (Scalar.trans (plus hx hy) hxy)
  unfold scoreCap topLog
  rw [left_distrib (ln (N d)) _ (_ / _), mul_comm (ln (N d)) (_ / _), divMul _ hp,
      left_distrib (ln (N d)) _ 2, left_distrib (ln (N d)) _ (_ / _),
      mul_comm (ln (N d)) (_ / _), divMul _ hp]
  grind +ring only

theorem qubit_formula (m : Nat) : (scoreCap m 2 : R) =
    2*N m - N (m+1) + 2*ln (N (m+1))/ln 2 + 4 + (2 - 2*N m*reg m)/ln 2 := by
  have hp : 0 < ln (2:R) := lnPos (numLt (by decide : 1 < 2))
  unfold scoreCap
  rw [show N 2 = (2:R) from numeral 2]
  have split (x y : R) : (2*ln (2:R) + x - y)/ln 2 = 2 + (x-y)/ln 2 := by
    have aux (a : R) : a = (a*ln 2)*(1/ln 2) := by
      rw [mul_assoc, mul_comm (ln 2), divMul _ hp, mul_one]
    rw [aux ((_ + _ - _) / _), divMul _ hp, aux (2 + _ / _), right_distrib, divMul _ hp]
    grind +ring only
  rw [split]
  grind +ring only

theorem constant_ceiling (hm : 0 < m) (hd : 1 < d) {c : R}
    (hc : N m*c ≤ scoreCap m d) :
    c ≤ 1 + (2*ln (N (m+1))/ln (N d) + (1 + (2*ln 2 + 4)/ln (N d)))/N m := by
  apply cancel (npos hm)
  rw [left_distrib, mul_one, mul_comm (N m) (_ / _), divMul _ (npos hm)]
  refine Scalar.trans hc ?_
  have h : (2*ln 2 + 2 - 2*N m*reg m : R) ≤ 2*ln 2 + 4 := by
    apply move (times (nonneg 2) (reg_cost (R := R) hm))
    grind +ring only
  have hp := logPosNat (R := R) hd
  have hh : (2*ln 2 + 2 - 2*N m*reg m : R)/ln (N d) ≤ (2*ln 2 + 4)/ln (N d) := by
    rw [divLe hp, mul_comm (ln (N d)), divMul _ hp]; exact h
  apply move hh
  unfold scoreCap
  rw [nsucc]; grind +ring only

end GT
