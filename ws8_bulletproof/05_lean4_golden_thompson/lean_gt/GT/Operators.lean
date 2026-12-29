import GT.Bounds
namespace GT
open Scalar Analysis Lean.Grind.CommRing
set_option grind.warning false
variable {R : Type} [Scalar R]

def total : (k : Nat) → (Fin k → R) → R
  | 0, _ => 0
  | k+1, f => total k (fun i => f i.castSucc) + f (Fin.last k)

theorem total_mono {k : Nat} {f g : Fin k → R} (h : ∀ i, f i ≤ g i) :
    total k f ≤ total k g := by
  induction k with
  | zero => exact refl _
  | succ k ih => exact plus (ih (fun i => h i.castSucc)) (h (Fin.last k))

theorem total_mul (k : Nat) (a : R) (f : Fin k → R) :
    total k (fun i => a*f i) = a*total k f := by
  induction k with
  | zero => rw [total, total, mul_zero]
  | succ k ih => rw [total, total, ih, left_distrib]

theorem total_nn {k : Nat} {f : Fin k → R} (h : ∀ i, 0 ≤ f i) : 0 ≤ total k f := by
  induction k with
  | zero => exact refl _
  | succ k ih =>
    have p := plus (ih (fun i => h i.castSucc)) (h (Fin.last k))
    rwa [add_zero] at p

/-- Double spectral sum. The order of the basis vectors matters for the Haar test. -/
theorem spectral_sum {k : Nat} (a b : Fin k → R) (w : Fin k → Fin k → R) (s : R)
    (ha : ∀ i, 0 ≤ a i) (hb : ∀ j, 0 ≤ b j) (hw : ∀ i j, w i j ≤ s) :
    total k (fun i => total k (fun j => a i*b j*w i j)) ≤
      s*total k a*total k b := by
  calc
    _ ≤ total k (fun i => total k (fun j => (s*a i)*b j)) := by
      apply total_mono; intro i; apply total_mono; intro j
      rw [show s*a i*b j = a i*b j*s by grind +ring only]
      exact times (mulNN (ha i) (hb j)) (hw i j)
    _ = _ := by
      simp only [total_mul]
      have e : (fun i => s*a i*total k b) = fun i => (s*total k b)*a i := by
        funext i; grind +ring only
      rw [e, total_mul]; grind +ring only

/-- H r acts on the sender and r receivers. Site consists only of admissible
    regularized local logs. No commutativity between sites is imposed. -/
structure Tower (R : Type) [Scalar R] (d : Nat) where
  H : Nat → Type
  Site : Type
  zero : H 0
  add : {r : Nat} → H r → H r → H r
  lift : {r : Nat} → H r → H (r+1)
  site : (r : Nat) → Site → H (r+1)
  Z : {r : Nat} → H r → R
  pair : {r : Nat} → H r → H r → R
  partialExp : {r : Nat} → H (r+1) → H r
  identity : (r : Nat) → H r
  traceWith : {r : Nat} → H r → H r → R
  base : Z zero = N d
  gt : ∀ {r} (X Y : H r), Z (add X Y) ≤ pair X Y
  contract : ∀ {r} (X : H r) (Y : H (r+1)), pair (lift X) Y = traceWith X (partialExp Y)
  unit : ∀ {r} (X : H r), traceWith X (identity r) = Z X
  normalized : ∀ r j, partialExp (site r j) = identity r

variable {d m t : Nat} (T : Tower R d)
def prefixSum : (r : Nat) → (Fin r → T.Site) → T.H r
  | 0, _ => T.zero
  | r+1, f => T.add (T.lift (prefixSum r (fun i => f i.castSucc))) (T.site r (f (Fin.last r)))

theorem gt_partition_induction (r : Nat) (f : Fin r → T.Site) :
    T.Z (prefixSum T r f) ≤ N d := by
  induction r with
  | zero => rw [prefixSum, T.base]; exact refl _
  | succ r ih =>
    rw [prefixSum]
    refine Scalar.trans (T.gt _ _) ?_
    rw [T.contract, T.normalized, T.unit]
    exact ih _

variable [Analysis R]
/-- Full-system geometry, mixed-state pairing, and one-site entropy input.
    place and view change sender coordinates. pull and push change frames. -/
structure GoldenThompsonContext (R : Type) [Scalar R] [Analysis R] (m d t : Nat)
    extends Tower R d where
  State : Type
  Axis : Type
  U : Type
  view : Fin t → State → State
  place : Fin t → H m → H m
  push : U → State → State
  pull : U → H m → H m
  eval : {r : Nat} → State → H r → R
  χ : State → Fin m → Axis → R
  localLog : State → Fin m → Axis → Site
  maxEig : H m → R
  dist : H m → H m → R
  weight : H m → Fin (d^(m+1)) → R
  overlap : U → H m → H m → Fin (d^(m+1)) → Fin (d^(m+1)) → R
  evalZero : ∀ ρ, eval ρ zero = 0
  evalAdd : ∀ {r} ρ (A B : H r), eval ρ (add A B) = eval ρ A + eval ρ B
  evalLift : ∀ {r} ρ (A : H r), eval ρ (lift A) = eval ρ A
  evalPlace : ∀ ρ p A, eval ρ (place p A) = eval (view p ρ) A
  evalPull : ∀ ρ u A, eval ρ (pull u A) = eval (push u ρ) A
  placeZ : ∀ p A, Z (place p A) = Z A
  entropy : ∀ ρ i a, (χ ρ i a - 1)*ln (N d) + reg m ≤
    eval ρ (site i.val (localLog ρ i a))
  rayleigh : ∀ ρ A, eval ρ A ≤ maxEig A
  lipschitz : ∀ ρ A B, eval ρ A ≤ eval ρ B + dist A B
  maxTrace : ∀ A, exp (maxEig A) ≤ Z A
  weights : ∀ A i, 0 ≤ weight A i
  spectral : ∀ A, Z A = total _ (weight A)
  expansion : ∀ u A B, pair A (pull u B) =
    total _ (fun i => total _ (fun j => weight A i*weight B j*overlap u A B i j))

abbrev Ctx := GoldenThompsonContext
variable (C : Ctx R m d t)

def actual (ρ : C.State) (a : Fin m → C.Axis) := fun i => C.localLog ρ i (a i)
def score (ρ : C.State) (a : Fin m → C.Axis) : R :=
  total m (fun i => C.χ ρ i (a i)) / N m
def operator (p : Fin t) (f : Fin m → C.Site) := C.place p (prefixSum C.toTower m f)

theorem entropy_sum (ρ : C.State) (r : Nat) (f : Fin r → C.Site) (q : Fin r → R)
    (h : ∀ i, (q i - 1)*ln (N d) + reg m ≤ C.eval ρ (C.site i.val (f i))) :
    (total r q - N r)*ln (N d) + N r*reg m ≤ C.eval ρ (prefixSum C.toTower r f) := by
  induction r with
  | zero =>
    rw [prefixSum, C.evalZero, total, numeral 0]
    apply move (refl (0:R)); grind +ring only
  | succ r ih =>
    rw [prefixSum, C.evalAdd, C.evalLift, total, nsucc]
    have hp := plus (ih (fun i => f i.castSucc) (fun i => q i.castSucc) (fun i => h i.castSucc))
      (h (Fin.last r))
    apply move hp
    change _ + (_ + C.eval ρ (C.site r _)) = (_ + C.eval ρ (C.site r _)) + _
    grind +ring only

theorem step_one (hm : 0 < m) (ρ : C.State) (p : Fin t) (a : Fin m → C.Axis) :
    N m*((score C (C.view p ρ) a - 1)*ln (N d) + reg m) ≤
      C.eval ρ (operator C p (actual C (C.view p ρ) a)) := by
  unfold operator score
  rw [C.evalPlace]
  apply move (entropy_sum C (C.view p ρ) m (actual C (C.view p ρ) a)
    (fun i => C.χ (C.view p ρ) i (a i)) (fun i => C.entropy _ i (a i)))
  have eq := divMul (total m (fun i => C.χ (C.view p ρ) i (a i))) (npos (n := m) hm)
  grind +ring only

theorem two_frame_trace_ceiling (u : C.U) (A B : C.H m) (s : R) (hs : 0 ≤ s)
    (ha : C.Z A ≤ N d) (hb : C.Z B ≤ N d) (hw : ∀ i j, C.overlap u A B i j ≤ s) :
    exp (C.maxEig (C.add A (C.pull u B))) ≤ C.pair A (C.pull u B) ∧
    C.pair A (C.pull u B) ≤ s*C.Z A*C.Z B ∧ s*C.Z A*C.Z B ≤ s*N d*N d := by
  have za : 0 ≤ C.Z A := by rw [C.spectral]; exact total_nn (C.weights A)
  refine ⟨Scalar.trans (C.maxTrace _) (C.gt _ _), ?_, product (mulNN hs za) (nn d) (times hs ha) hb⟩
  rw [C.expansion, C.spectral, C.spectral]
  exact spectral_sum _ _ _ _ (C.weights A) (C.weights B) hw

end GT
