import GT.Operators
namespace GT
open Scalar Analysis Lean.Grind.CommRing
set_option grind.warning false
variable {R : Type} [Scalar R] [Analysis R] {m d t : Nat} (C : Ctx R m d t)

/-- Fact C in product form. Centers are genuine tuples of local logs.
    The mesh is stated after multiplication by n to avoid division. -/
structure ProperNet where
  count : Nat
  size : N count ≤ exp (budget m d : R)
  center : Fin count → Fin m → C.Site
  distance : C.Site → C.Site → R
  cover : ∀ f : Fin m → C.Site, ∃ a, ∀ j, N (m+1)*distance (f j) (center a j) ≤ 1
  triangle : ∀ p f g, C.dist (operator C p f) (operator C p g) ≤
    total m (fun j => distance (f j) (g j))

variable {C} (P : ProperNet C)
def point (p : Fin t) (a : Fin P.count) := operator C p (P.center a)

theorem net_partition (p : Fin t) (a : Fin P.count) : C.Z (point P p a) ≤ N d := by
  unfold point operator
  rw [C.placeZ]; exact gt_partition_induction _ _ _

omit [Analysis R] in
theorem total_bound {k : Nat} {f : Fin k → R} (h : ∀ i, f i ≤ 1) : total k f ≤ N k := by
  induction k with
  | zero => rw [total, numeral]; exact refl _
  | succ k ih =>
    rw [total, nsucc]; exact plus (ih (fun i => h i.castSucc)) (h _)

theorem net_error (p : Fin t) (f : Fin m → C.Site) :
    ∃ a, C.dist (operator C p f) (point P p a) ≤ 1 := by
  obtain ⟨a,ha⟩ := P.cover f
  refine ⟨a, Scalar.trans (P.triangle p f (P.center a)) ?_⟩
  apply cancel (npos (n := m+1) (by omega))
  rw [← total_mul, mul_one]
  exact Scalar.trans (total_bound ha) (castOrder (Nat.le_succ _))

/-- Fact D. Outer probability avoids measurability requirements on suprema. -/
structure Haar (C : Ctx R m d t) where
  prob : (C.U → Prop) → R
  empty : prob (fun _ => False) ≤ 0
  mono : ∀ {E F}, (∀ u, E u → F u) → prob E ≤ prob F
  union : ∀ E F, prob (fun u => E u ∨ F u) ≤ prob E + prob F
  tail : ∀ A B i j (s : R), 0 ≤ s →
    prob (fun u => s ≤ C.overlap u A B i j) ≤ exp (-((N (d^(m+1))-1)*s))

variable (H : Haar C)
theorem union_fin {k : Nat} (E : Fin k → C.U → Prop) {b : R} (h : ∀ i, H.prob (E i) ≤ b) :
    H.prob (fun u => ∃ i, E i u) ≤ N k*b := by
  induction k with
  | zero =>
    rw [numeral 0, zero_mul]
    exact Scalar.trans (H.mono (fun _ ⟨i,_⟩ => Fin.elim0 i)) H.empty
  | succ k ih =>
    let F := fun u => ∃ i : Fin k, E i.castSucc u
    have sub : ∀ u, (∃ i, E i u) → F u ∨ E (Fin.last k) u := by
      rintro u ⟨i,hi⟩
      revert hi
      refine Fin.lastCases ?_ ?_ i
      · exact Or.inr
      · exact fun j hj => Or.inl ⟨j,hj⟩
    rw [nsucc, right_distrib, one_mul]
    exact Scalar.trans (H.mono sub) (Scalar.trans (H.union F _)
      (plus (ih (fun i => E i.castSucc) (fun i => h _)) (h _)))

def Bad (u : C.U) : Prop :=
  ∃ p q a b i j, cutoff m d ≤ C.overlap u (point P p a) (point P q b) i j

theorem haar_failure (hd : 1 < d) (ht : 0 < t) :
    H.prob (Bad P) ≤ exp (failLog m d t) := by
  have hd0 : 0 < d := by omega
  let D := d^(m+1)
  let z : R := -((N D-1)*cutoff m d)
  have raw : H.prob (Bad P) ≤
      N t*(N t*(N P.count*(N P.count*(N D*(N D*exp z))))) := by
    unfold Bad
    apply union_fin H; intro p; apply union_fin H; intro q
    apply union_fin H; intro a; apply union_fin H; intro b
    apply union_fin H; intro i; apply union_fin H; intro j
    exact H.tail _ _ _ _ _ (lt_le (cutoff_pos m hd0))
  have dp := nn (R := R) D
  have ep := lt_le (expPos z)
  have ip := mulNN dp (mulNN dp ep)
  have bp := lt_le (expPos (budget m d : R))
  have h : N P.count*(N P.count*(N D*(N D*exp z))) ≤
      exp (budget m d)*(exp (budget m d)*(N D*(N D*exp z))) :=
    product (nn _) (mulNN bp ip) P.size (product (nn _) ip P.size (refl _))
  refine Scalar.trans raw (Scalar.trans (times (nn t) (times (nn t) h)) ?_)
  have eq : (failLog m d t : R) =
      ln (N t) + (ln (N t) + (budget m d + (budget m d + (ln (N D) + (ln (N D) + z))))) := by
    unfold failLog z D; rw [logNatPow hd0]; grind +ring only
  rw [eq, expAdd, expAdd, expAdd, expAdd, expAdd, expAdd, expLn (npos ht),
    expLn (npos (Nat.pow_pos hd0 : 0 < d^(m+1)))]
  exact refl _

theorem restore_errors (hd : 1 < d) (u : C.U) (good : ¬ Bad P u)
    (ρ : C.State) (p q : Fin t) (f g : Fin m → C.Site) :
    C.eval ρ (operator C p f) + C.eval (C.push u ρ) (operator C q g) ≤ topLog m d + 2 := by
  obtain ⟨a, ha⟩ := net_error P p f
  obtain ⟨b, hb⟩ := net_error P q g
  let A := point P p a
  let B := point P q b
  have hw : ∀ i j, C.overlap u A B i j ≤ cutoff m d := by
    intro i j
    exact lt_le ((lt_iff _ _).mpr (fun h => good ⟨p,q,a,b,i,j,h⟩))
  have hd0 : 0 < d := by omega
  have hs := cutoff_pos (R := R) m hd0
  obtain ⟨h₁,h₂,h₃⟩ := two_frame_trace_ceiling C u A B _ (lt_le hs)
    (net_partition P p a) (net_partition P q b) hw
  have htop : C.maxEig (C.add A (C.pull u B)) ≤ topLog m d := by
    apply expOrder.mp
    rw [← trace_log m hd0, expLn (positive (positive hs (npos hd0)) (npos hd0))]
    exact Scalar.trans h₁ (Scalar.trans h₂ h₃)
  have he := Scalar.trans (C.rayleigh ρ _) htop
  rw [C.evalAdd, C.evalPull] at he
  refine Scalar.trans (plus (C.lipschitz ρ _ A) (C.lipschitz (C.push u ρ) _ B)) ?_
  apply move (plus he (plus ha hb))
  unfold A B; grind +ring only

def Uniform (C : Ctx R m d t) (u : C.U) (bound : R) : Prop :=
  ∀ (ρ : C.State) (p q : Fin t) (a b : Fin m → C.Axis),
    N m*(score C (C.view p ρ) a + score C (C.view q (C.push u ρ)) b) ≤ bound

theorem good_event (hm : 0 < m) (hd : 1 < d) (u : C.U) (good : ¬ Bad P u) :
    Uniform C u (scoreCap m d) := by
  intro ρ p q a b
  exact holevo_sum_ceiling m hd _ _ _ _ (step_one C hm ρ p a) (step_one C hm (C.push u ρ) q b)
    (restore_errors P hd u good ρ p q _ _)

theorem haar_holevo (net : Nonempty (ProperNet C)) (hm : 0 < m) (hd : 1 < d) (ht : 0 < t) :
    H.prob (fun u => ¬ Uniform C u (scoreCap m d)) ≤ exp (failLog m d t) := by
  obtain ⟨Q⟩ := net
  refine Scalar.trans (H.mono ?_) (haar_failure Q H hd ht)
  exact fun u h => Classical.byContradiction fun hg => h (good_event Q hm hd u hg)

end GT
