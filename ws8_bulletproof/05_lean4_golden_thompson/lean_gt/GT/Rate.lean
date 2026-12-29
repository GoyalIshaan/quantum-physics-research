import GT.Haar
namespace GT
open Scalar Analysis Lean.Grind.CommRing
set_option grind.warning false
set_option maxHeartbeats 600000
variable {R : Type} [Scalar R] [Analysis R] {m d n t : Nat}

theorem log_tangent {x : R} (hx : 0 < x) : ln x ≤ x-1 := by
  have h := tangent hx (posNum (by decide : 0 < 1))
  rw [lnOne, one_mul] at h
  apply move h; grind +ring only

/-- If n ≥ (2b)², the tangent at 2b gives b ln n ≤ n. -/
theorem eventual_log {b : Nat} (hb : 0 < b) (hn : 0 < n) (large : (2*b)*(2*b) ≤ n) :
    N b*ln (N n : R) ≤ N n := by
  have hy : 0 < (N (2*b) : R) := npos (by omega)
  have h := tangent (npos (R := R) hn) hy
  have a := times (lt_le hy) (log_tangent hy)
  have u : (N (2*b) : R)*N (2*b) ≤ N n := by rw [← nmul]; exact castOrder large
  have v := plus h (plus a (plus u (times (nonneg 2) (lt_le hy))))
  rw [nmul 2, show N 2 = (2:R) from numeral _] at v
  apply cancel (posNum (by decide : 0 < 2))
  apply move v; grind +ring only

/-- 1 + 2n ln(dn) ≤ (dn)² whenever d ≥ 2. -/
theorem net_base (hd : 1 < d) (hn : 0 < n) (hdn : d ≤ n) :
    ln (1 + N (2*n)*ln (N (d*n)) : R) ≤ 4*ln (N n) := by
  have dx : 1 < d*n := Nat.lt_of_lt_of_le hd (Nat.le_mul_of_pos_right d hn)
  have hx : 0 < (N (d*n) : R) := npos (by omega)
  have hlog := lt_le (logPosNat (R := R) dx)
  have one : (1:R) ≤ N (d*n) := by rw [← show N 1 = (1:R) from numeral _]; exact castOrder (by omega)
  have ht : (N (2*n) : R) ≤ N (d*n) := castOrder (Nat.mul_le_mul_right _ hd)
  have p : 0 < (1 + N (2*n)*ln (N (d*n)) : R) := by
    rw [lt_iff]; intro h
    have a : (1:R) ≤ 0 := by
      apply move (plus h (mulNN (nn (2*n)) hlog)); grind +ring only
    exact (lt_iff _ _).mp (posNum (by decide : 0 < 1)) a
  have q : 1 + N (2*n)*ln (N (d*n)) ≤ (N (d*n) : R)*N (d*n) := by
    have z := log_tangent hx
    apply move (plus one (product (nn _) (Scalar.trans hlog z) ht z))
    grind +ring only
  refine Scalar.trans (lnMono p q) ?_
  rw [lnMul hx hx, nmul d, lnMul (npos (by omega : 0 < d)) (npos hn)]
  have h : ln (N d : R) ≤ ln (N n) := lnMono (npos (by omega)) (castOrder hdn)
  apply move (plus h h); grind +ring only

def onset (d : Nat) : Nat := (2*(4+8*d^4))*(2*(4+8*d^4))

theorem quadratic_failure (hd : 1 < d) (hdn : d ≤ m+1) (ht : 0 < t) (htn : t ≤ m+1)
    (large : onset d ≤ m+1) :
    (failLog m d t : R) ≤ -(N (m+1)*N (m+1)) := by
  have hn : 1 < m+1 := by omega
  have hlog := lt_le (logPosNat (R := R) hn)
  have pn := nn (R := R) (m+1)
  have h1 : (1:R) ≤ N (m+1) := by rw [← show N 1 = (1:R) from numeral _]; exact castOrder (by omega)
  have h2 : ln (N t : R) ≤ ln (N (m+1)) := lnMono (npos ht) (castOrder htn)
  have h3 : ln (N d : R) ≤ ln (N (m+1)) := lnMono (npos (by omega)) (castOrder hdn)
  have h4 : (N m : R) ≤ N (m+1) := castOrder (Nat.le_succ m)
  have htlog : ln (N t : R) ≤ N (m+1)*ln (N (m+1)) := by
    refine Scalar.trans h2 ?_
    rw [mul_comm]; simpa only [mul_one] using times hlog h1
  have hnet : (budget m d : R) ≤ N (d^4)*N (m+1)*(4*ln (N (m+1))) := by
    unfold budget; rw [nmul (d^4)]
    exact product (mulNN (nn _) (nn _)) (mulNN (nonneg 4) hlog)
      (times (nn _) h4) (net_base hd (by omega) hdn)
  have hsize := eventual_log (R := R) (b := 4+8*d^4) (by omega) (by omega : 0 < m+1) large
  rw [show (N (4+8*d^4) : R) = N 4 + N (8*d^4) from natCast_add _ _,
    nmul 8, show N 4 = (4:R) from numeral _, show N 8 = (8:R) from numeral _] at hsize
  have cost : 2*(ln (N t : R) + budget m d + N (m+1)*ln (N d)) ≤ N (m+1)*N (m+1) := by
    apply move (plus (times (nonneg 2) (plus (plus htlog hnet) (times pn h3))) (times pn hsize))
    grind +ring only
  have hD : (2:R) ≤ N (d^(m+1)) := by
    rw [← show N 2 = (2:R) from numeral _]
    exact castOrder (Nat.le_trans hd (Nat.le_self_pow (by omega) d))
  have hs := cutoff_pos (R := R) m (by omega : 0 < d)
  have eq := cutoff_eq (R := R) m (by omega : 0 < d)
  unfold failLog
  apply cancel (posNum (by decide : 0 < 2))
  apply move (plus (times (nonneg 2) cost) (times (lt_le hs) hD))
  grind +ring only

/-- One good event for all states, axis assignments and sender pairs. -/
theorem qudit_rate {C : Ctx R m d t} (H : Haar C) (net : Nonempty (ProperNet C))
    (hd : 1 < d) (hdn : d ≤ m+1) (ht : 0 < t) (htn : t ≤ m+1)
    (large : onset d ≤ m+1) :
    H.prob (fun u => ¬ ∀ (ρ : C.State) (p q : Fin t) (a b : Fin m → C.Axis),
      score C (C.view p ρ) a + score C (C.view q (C.push u ρ)) b ≤
      1 + (2*ln (N (m+1))/ln (N d) + (1 + (2*ln 2 + 4)/ln (N d)))/N m) ≤
      exp (-(N (m+1)*N (m+1))) := by
  have hm : 0 < m := by omega
  refine Scalar.trans (H.mono ?_) (Scalar.trans (haar_holevo H net hm hd ht)
    (expOrder.mpr (quadratic_failure hd hdn ht htn large)))
  intro u bad good
  exact bad fun ρ i j a b => constant_ceiling hm hd (good ρ i j a b)

end GT
