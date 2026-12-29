import GT.Bounds

/-! Classical, correlated and mixed. All entries of ρ and exp K are stored
    with their denominators cleared. K itself is diagonal with symbolic logs. -/
namespace GT.Witness
open Scalar Analysis Lean.Grind.CommRing
set_option grind.warning false
abbrev Bit := Fin 2
abbrev Index := Bit × Bit
def proj (a i j : Bit) : Nat := if i = a ∧ j = a then 1 else 0
def sigma4 (a i j : Bit) : Nat := 2*proj a i j + if i = j then 1 else 0
def rho2 (i j : Index) : Nat :=
  proj 0 i.1 j.1 * proj 0 i.2 j.2 + proj 1 i.1 j.1 * proj 1 i.2 j.2
def expK4 (i j : Index) : Nat :=
  proj 0 i.1 j.1 * sigma4 0 i.2 j.2 + proj 1 i.1 j.1 * sigma4 1 i.2 j.2

theorem mixed_marginal : ∀ i j : Bit,
    rho2 (0,i) (0,j) + rho2 (1,i) (1,j) = if i = j then 1 else 0 := by decide
theorem conditional_blocks : ∀ a i j : Bit, rho2 (a,i) (a,j) = proj a i j := by decide
theorem sigma_normal : ∀ a : Bit, sigma4 a 0 0 + sigma4 a 1 1 = 4 := by decide
theorem local_identity : ∀ a b : Bit,
    expK4 (a,0) (b,0) + expK4 (a,1) (b,1) = if a = b then 4 else 0 := by decide
theorem local_partition :
    expK4 (0,0) (0,0) + expK4 (0,1) (0,1) +
    expK4 (1,0) (1,0) + expK4 (1,1) (1,1) = 4*2 := by decide

variable {R : Type} [Scalar R] [Analysis R]
def diagonalK (i : Index) : R := ln (N (expK4 i i)) - ln 4
def contribution (i : Index) : R := N (rho2 i i)*diagonalK i
def twiceMean : R := contribution (0,0) + contribution (0,1) +
    contribution (1,0) + contribution (1,1)

theorem local_log_entry (i : Index) : exp (diagonalK i : R) * 4 = N (expK4 i i) := by
  have pos : ∀ a b : Bit, 0 < expK4 (a,b) (a,b) := by decide
  have h := expLn (npos (R := R) (pos i.1 i.2))
  have four : 0 < (4:R) := posNum (by decide : 0 < 4)
  calc
    _ = exp (diagonalK i + ln 4 : R) := by rw [expAdd, expLn four]
    _ = _ := by
      unfold diagonalK
      rw [show ln (N (expK4 i i) : R) - ln 4 + ln 4 = ln (N (expK4 i i)) by grind +ring only]
      exact h

theorem expectation : (twiceMean : R) = 2*(ln 3 - ln 4) := by
  change (N 1 : R)*(ln (N 3)-ln 4) + N 0*(ln (N 1)-ln 4) +
    N 0*(ln (N 1)-ln 4) + N 1*(ln (N 3)-ln 4) = _
  rw [show N 1 = (1:R) from numeral _, show N 0 = (0:R) from numeral _,
      show N 3 = (3:R) from numeral _]
  grind +ring only

/-- Twice the classical Holevo information in nats. The marginal has
    masses 1/2,1/2 and each conditional has one occupied atom of mass 1.
    Empty atoms have zero entropy contribution. -/
def twiceInfo : R := (ln 2 + ln 2) - (ln 1 + ln 1)

theorem one_bit : (twiceInfo : R) = 2*ln 2 := by
  unfold twiceInfo
  rw [lnOne]; grind +ring only

/-- Step 1 at χ = 1 for two equiprobable orthogonal pure conditionals. -/
theorem local_entropy :
    2*((1-1)*ln 2 + reg 1) ≤ (twiceMean : R) := by
  have hp : 0 < (2:R) := posNum (by decide : 0 < 2)
  have h : 2*ln (2:R) ≤ 2*ln 3 := times (nonneg 2) (lnMono hp (numLe (by decide : 2 ≤ 3)))
  have e : ln (4:R) = ln 2 + ln 2 := by
    rw [show (4:R) = 2*2 by grind +ring only, lnMul hp hp]
  rw [expectation, e]
  unfold reg
  rw [show N 1 = (1:R) from numeral _, lnOne, show N (1+1) = (2:R) from numeral 2]
  apply move h; grind +ring only

end GT.Witness
