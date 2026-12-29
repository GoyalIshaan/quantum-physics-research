import GT.Intervals
namespace GT
open Scalar Analysis Lean.Grind.CommRing
set_option grind.warning false
set_option exponentiation.threshold 2100
set_option maxHeartbeats 1000000
variable {R : Type} [Scalar R] [Analysis R] {m t k r l g p z a : Nat}

/-- All checks are over naturals, including the conservative all-senders factor. -/
structure Certificate (m k r l g p z a : Nat) : Prop where
  hm : 0 < m
  hp : 0 < p
  mesh : LogTest (2*(m+1)) g
  roundUp : 10000 + 2*(m+1)*g ≤ 10000*p
  net : LogTest p z
  sites : LogTest (m+1) l
  small : 4*(m+1)*(m+1) ≤ 2^(m+1)
  fail : 32*m*z + (2*(m+1)+k)*6933 + 2*l + 10000 < 4*(m+1)*(m+1)*10000
  margin : 100*(m+3) + a = m*r
  score : 100*(2*l+40000) ≤ a*6930

variable (cert : Certificate m k r l g p z a)
include cert

theorem finite_score : (scoreCap m 2 : R) ≤ N m*(N r/100) := by
  have hl := log_upper (R := R) (Nat.succ_pos m) cert.sites
  have hc := (ln_two_interval (R := R)).1
  have hp : 0 < ln (2:R) := lnPos (numLt (by decide : 1 < 2))
  have hnum : (N (100*(2*l+40000)) : R) ≤ N (a*6930) := nle cert.score
  have hmargin : (N (100*(m+3)+a) : R) = N (m*r) := congrArg N cert.margin
  have addN (x y : Nat) : (N (x+y) : R) = N x + N y := natCast_add _ _
  rw [nmul, addN, nmul, nmul, show N 100 = (100:R) from numeral _,
    show N 2 = (2:R) from numeral _, show N 40000 = (40000:R) from numeral _,
    show N 6930 = (6930:R) from numeral _] at hnum
  rw [addN, nmul, addN, nmul, show N 100 = (100:R) from numeral _,
    show N 3 = (3:R) from numeral _] at hmargin
  have core : (100:R)*(2*ln (N (m+1))+4) ≤ N a*ln 2 := by
    apply cancel (posNum (by decide : 0 < 10000))
    apply move (plus (times (nonneg 200) hl) (plus hnum (times (nn a) hc)))
    grind +ring only
  have charge := times (nonneg 200) (reg_cost (R := R) cert.hm)
  rw [qubit_formula]
  apply cancel (positive (posNum (by decide : 0 < 100)) hp)
  apply move (plus core charge)
  have eh := divMul (N r : R) (posNum (by decide : 0 < 100))
  have e1 := divMul (2*ln (N (m+1))) hp
  have e2 := divMul (2-2*N m*reg m) hp
  rw [nsucc] at e1 ⊢
  have aux : 100*ln 2*(N m*(N r/100)) = (N m*N r: R)*ln 2 := by
    conv => rhs; rw [← eh]
    clear eh hmargin
    grind +ring only
  rw [aux, ← hmargin]
  clear eh hmargin aux
  grind +ring only

theorem finite_failure (ht : 0 < t) (htn : t ≤ m+1) :
    (failLog m 2 t : R) < -(N k*ln 2) := by
  have addN (x y : Nat) : (N (x+y) : R) = N x + N y := natCast_add _ _
  have numeric : (N (32*m*z + (2*(m+1)+k)*6933 + 2*l + 10000) : R) <
      N (4*(m+1)*(m+1)*10000) := castStrict cert.fail
  rw [addN, addN, addN, nmul (32*m), nmul 32, nmul _ 6933, addN, nmul 2, nmul 2,
    nmul _ 10000, nmul _ (m+1), nmul 4, show N 32 = (32:R) from numeral _,
    show N 2 = (2:R) from numeral _, show N 6933 = (6933:R) from numeral _,
    show N 4 = (4:R) from numeral _, show N 10000 = (10000:R) from numeral _] at numeric
  have hs : (cutoff m 2 : R) ≤ 1 := by
    unfold cutoff
    rw [divLe (npos (Nat.pow_pos (by decide : 0 < 2))), mul_one]
    have h := nle (R := R) cert.small
    rw [nmul, nmul 4, show N 4 = (4:R) from numeral _] at h
    exact h
  have eq := cutoff_eq (R := R) m (by decide : 0 < 2)
  have hn := net_log_upper (R := R) (Nat.succ_pos m) cert.hp cert.mesh cert.roundUp cert.net
  have hq := Scalar.trans (times (nonneg 10000) (lnMono (npos ht) (nle htn)))
    (log_upper (R := R) (Nat.succ_pos m) cert.sites)
  have factor := nn (R := R) (2*(m+1)+k)
  rw [addN, nmul 2, show N 2 = (2:R) from numeral _] at factor
  have h := plus (times (mulNN (nonneg 32) (nn m)) hn)
    (plus (times factor (ln_two_interval (R := R)).2)
    (plus (times (nonneg 2) hq) (times (nonneg 10000) hs)))
  have hslt := le_lt h (show _ < (4:R)*N (m+1)*N (m+1)*10000 from by
    apply moveLt numeric; grind +ring only)
  rw [lt_iff]; intro bad
  apply (lt_iff _ _).mp hslt
  unfold failLog budget at bad
  rw [nmul (2^4), show N (2^4) = (16:R) from numeral 16,
    show N 2 = (2:R) from numeral _] at bad
  apply move (times (nonneg 10000) bad)
  grind +ring only

end GT
