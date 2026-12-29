import GT.Haar
namespace GT
open Scalar Analysis Lean.Grind.CommRing
set_option grind.warning false
set_option exponentiation.threshold 2100
variable {R : Type} [Scalar R] [Analysis R]

omit [Analysis R] in
theorem nle {p q : Nat} (h : p ≤ q) : (N p : R) ≤ N q := castOrder h

/-- A rational comparison of powers certifies a log bound via the tangent at 1.
    B = 20000000, k = 2000, B/k = 10000. Works for negative logs too. -/
theorem log_ratio_upper {p q a : Nat} (hp : 0 < p) (hq : 0 < q) (ha : 0 < a)
    (test : p*20000000^2000 ≤ q*a^2000) :
    10000*(ln (N p : R) - ln (N q)) ≤ N a - 20000000 := by
  have hb : 0 < 20000000 := by decide
  have h := lnMono (npos (R := R) (Nat.mul_pos hp (Nat.pow_pos (n := 2000) hb))) (nle test)
  rw [nmul, nmul, lnMul (npos hp) (npos (Nat.pow_pos hb)),
    lnMul (npos hq) (npos (Nat.pow_pos ha)), logNatPow hb, logNatPow ha,
    show N 2000 = (2000:R) from numeral _, show N 20000000 = (20000000:R) from numeral _] at h
  have g := tangent (npos (R := R) ha) (npos hb)
  rw [show N 20000000 = (20000000:R) from numeral _] at g
  apply move (plus (times (nonneg 10000) h) g)
  grind +ring only

def LogTest (p u : Nat) := p*20000000^2000 ≤ (20000000+u)^2000
instance (p u : Nat) : Decidable (LogTest p u) := inferInstanceAs (Decidable (_ ≤ _ : Prop))

theorem log_upper {p u : Nat} (hp : 0 < p) (h : LogTest p u) :
    10000*ln (N p : R) ≤ N u := by
  have t := log_ratio_upper (R := R) hp (by decide : 0 < 1)
    (show 0 < 20000000+u by omega) (by rw [Nat.one_mul]; exact h)
  rw [show N 1 = (1:R) from numeral 1, lnOne,
      show N (20000000+u) = (20000000:R) + N u by
        change ((20000000+u:Nat):R) = _
        rw [natCast_add, ← ofNat_eq_natCast 20000000]; rfl] at t
  apply move t; grind +ring only

theorem ln_two_interval : (6930:R) ≤ 10000*ln 2 ∧ 10000*ln (2:R) ≤ 6933 := by
  have low := log_ratio_upper (R := R) (by decide : 0 < 1) (by decide : 0 < 2)
    (by decide : 0 < 19993070) (by decide +kernel)
  rw [show N 1 = (1:R) from numeral _, lnOne, show N 2 = (2:R) from numeral _,
      show N 19993070 = (19993070:R) from numeral _] at low
  have high := log_upper (R := R) (by decide : 0 < 2) (u := 6933) (by decide +kernel)
  rw [show N 2 = (2:R) from numeral _, show N 6933 = (6933:R) from numeral _] at high
  exact ⟨move low (by grind +ring only), high⟩

theorem reg_interval {m : Nat} (hm : 0 < m) :
    -1 ≤ N m*(reg m : R) ∧ N m*(reg m : R) ≤ 0 := by
  have h := times (nn m) (lnMono (npos (R := R) hm) (nle (Nat.le_succ m)))
  constructor
  · apply move (reg_cost hm); grind +ring only
  · unfold reg; apply move h; grind +ring only

theorem net_log_upper {n g p z : Nat} (hn : 0 < n) (hp : 0 < p)
    (hg : LogTest (2*n) g) (roundUp : 10000 + 2*n*g ≤ 10000*p) (hz : LogTest p z) :
    10000*ln (1 + N (2*n)*ln (N (2*n)) : R) ≤ N z := by
  have ht : 1 < 2*n := by omega
  have h := times (nn (2*n)) (log_upper (R := R) (by omega : 0 < 2*n) hg)
  have r : (10000:R) + N (2*n)*N g ≤ 10000*N p := by
    have e : N (10000+2*n*g) ≤ (N (10000*p) : R) := castOrder roundUp
    rw [show N (10000+2*n*g) = (N 10000 : R) + N (2*n*g) from natCast_add _ _,
      nmul (2*n), nmul 10000, show N 10000 = (10000:R) from numeral _] at e
    exact e
  have b : 1 + N (2*n)*ln (N (2*n)) ≤ (N p : R) := by
    apply cancel (posNum (by decide : 0 < 10000))
    refine Scalar.trans ?_ r
    apply move h; grind +ring only
  have pos : 0 < (1 + N (2*n)*ln (N (2*n)) : R) := by
    have v := mulNN (nn (2*n)) (lt_le (logPosNat (R := R) ht))
    rw [lt_iff]; intro hx
    have e : (1:R) ≤ 0 := by apply move (plus hx v); grind +ring only
    exact (lt_iff _ _).mp (posNum (by decide : 0 < 1)) e
  exact Scalar.trans (times (nonneg 10000) (lnMono pos b)) (log_upper hp hz)
end GT
