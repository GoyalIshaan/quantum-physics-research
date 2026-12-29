# WS8 Worker 5 · Golden–Thompson Haar Holevo upper bound

**Result.** Lean 4.20.0 verifies the five-step implication from explicit analytic inputs to a uniform bound on two Holevo averages. The three exact finite certificates hold even with up to **n sender choices in each frame simultaneously**. No network dependencies or Mathlib are used. The arithmetic certificates themselves have no axiom dependencies.

| Qubits n | Receivers m | Uniform upper bound on c₁ + c₂ | Probability that the bound fails | Lean theorem |
|---:|---:|---:|---:|---|
| 50 | 49 | 141/100 | < 2⁻⁴⁰⁰ | `GT.haar50` |
| 100 | 99 | 123/100 | < 2⁻²⁵⁰⁰⁰ | `GT.haar100` |
| 200 | 199 | 113/100 | < 2⁻¹⁵⁰⁰⁰⁰ | `GT.haar200` |

**Scope.** This is a conditional theorem over abstract scalars, Hermitian operators, density states and an outer probability. The project supplies no concrete instance for real numbers, complex matrices, the Holevo functional or Haar measure. The single-site entropy inequality, local normalization, Golden–Thompson, spectral identities, proper covering input and single-overlap tail are explicit premises. The mixed-state extension uses the entropy premise for arbitrary density states. No step needs a purification or the unresolved accessible-information inequality. The GHZ lower bound, existence of maximizers and the construction of the physical model remain outside this formalization.

## Reading the result

Start with [GT/Haar.lean](lean_gt/GT/Haar.lean) and [GT/Operators.lean](lean_gt/GT/Operators.lean). The project root is [GT.lean](lean_gt/GT.lean). The notation below uses \(n=m+1\), \(m>0\), \(d\ge2\), \(D=d^n\), \(1\le t\le n\) possible senders, and \(s=4n^2/D\). In Lean, `N` embeds natural numbers into the scalar type. Here \(L=\ln d\) and \(u=\ln(1-1/n)\).

The general result uses equal sender and receiver dimension \(d\) and measures information in **dits**, so a perfect record scores one. Multiply by \(\log_2 d\) for bits. The partition induction alone uses only the sender dimension and allows arbitrary receiver spaces. For each state and each ordered sender pair, each frame has an arbitrary function from receiver indices to sender measurements. These functions can depend on the state and the sampled unitary. Thus attained independent optima are included. An interpretation in terms of suprema requires the usual real-order argument externally.

### Kernel-checked chain

1. **Score.** `entropy_sum` adds the one-site inequalities along the prefix of the tensor product. `step_one` substitutes the defined average \(c=\sum_j\chi_j/m\) to obtain \(m((c-1)L+u)\le\langle K\rangle\).
2. **Partition.** `gt_partition_induction` recursively builds \(K^{(r+1)}=K^{(r)}\otimes I+K_{r+1}\). For every prefix length it applies Golden–Thompson, contracts the last receiver, rewrites its partial trace to the identity, and invokes the induction hypothesis. The base is \(Z(0)=d_S\). No common sender basis is assumed.
3. **Proper net.** `net_partition` applies the induction to every center. `net_error` sums the local mesh bounds and uses \(m\le n\) to get global distance at most one. The covering size and existence are inputs.
4. **Haar event.** `union_fin` proves finite subadditivity by induction from the binary case. `haar_failure` applies it six times, once for each sender, center and eigenvector index in both frames. With \(B=d^4m\ln(1+2n\ln(dn))\), failure is at most
   \[
   \exp F,\qquad F=2(\ln t+B+n\ln d)-(D-1)s.
   \]
   At \(t=1,d=2\) this is the audit's \(N_{\rm net}^2D^2e^{-(D-1)s}\), with \(N_{\rm net}=e^B\). Supporting all sender pairs costs \(t^2\). The bad event includes equality at the threshold. Its complement suffices for the weak overlap bound.
5. **Combination.** For net operators \(A,B'\), put \(X=A+U^\dagger B'U\). `two_frame_trace_ceiling` combines \(e^{\lambda_{\max}(X)}\le Z(X)\) and Golden–Thompson with a proved double-sum bound to obtain
   \[
   e^{\lambda_{\max}(X)}\le\operatorname{Tr}(e^A U^\dagger e^{B'} U)
   \le s Z(A) Z(B')\le s d^2.
   \]
   `restore_errors` uses exponential order, the Rayleigh bound and two separate expectation errors of at most one. It bounds the sum of actual expectations by \(\ln(sd^2)+2\). This route needs no eigenvalue perturbation hypothesis for the actual operators.

`holevo_sum_ceiling` and `qubit_formula` give the following exact qubit expression. `good_event` composes the deterministic proof and `haar_holevo` bounds the probability that the uniform statement fails.

\[
m(c_1+c_2) \le 2m-n+2\log_2 n+4+\frac{2-2mu}{\ln2}.
\]

For qudits, `scoreCap` gives \(2m-n+2\ln n/L+2+(2\ln2+2-2mu)/L\). From \(-mu\le1\), `constant_ceiling` gives
\[
c_1+c_2\le1+\frac{2\log_d n+C_d}{m},\qquad C_d=1+\frac{2\ln2+4}{\ln d}.
\]
In particular \(C_2=3+4/\ln2\). [GT/Rate.lean](lean_gt/GT/Rate.lean) proves this uniform bound with failure at most \(e^{-n^2}\) for \(n\ge\max\{d,[2(4+8d^4)]^2\}\). This sufficient threshold is deliberately loose. The finite results use \(F\) directly.

## Complete hypothesis interface

All inputs are binders, fields or local hypotheses. No field assumes the prefix bound, the two-frame trace estimate, the uniform event, its probability, or a finite numerical conclusion. The list includes basic scalar and operator laws needed in the absence of a mathematical library.

- **Scalars.** [GT/Scalar.lean](lean_gt/GT/Scalar.lean) uses `Scalar R`, extending Lean's `Grind.CommRing` with order and division. Its laws are `refl`, `trans`, `lt_le`, `le_lt`, `lt_iff` (strict order as the negation of reverse weak order), `plus`, `shift`, `times`, `cancel`, `positive`, `castOrder`, `castStrict`, `divMul` and `divPos`. These are the ordered-field operations used here. `Analysis R` supplies natural logarithm and exponential with `expPos`, `expOrder`, `expLn`, `expAdd`, `lnOne`, `lnPos`, `lnMono`, `lnMul` and the tangent inequality \(y(\ln x-\ln y)\le x-y\) for positive arguments. No numerical log enclosures are inputs.
- **A.** `GoldenThompsonContext.entropy` supplies precisely the local lower bound for any state, receiver and axis. The intended `localLog` is \(\sum_a P_{ja}\otimes\ln[(1-1/n)\rho_{ja}+I/(dn)]\). The interface abstracts this construction and \(\chi\). `evalZero`, `evalAdd`, `evalLift`, `evalPlace`, `evalPull` express linearity and compatibility of expectations with tensor embeddings, sender permutations and frame changes.
- **B.** `Tower` has Hermitian spaces indexed by receiver count. `Z X` denotes \(\operatorname{Tr}e^X\), `pair X Y` denotes \(\operatorname{Tr}(e^X e^Y)\) and `traceWith X M` denotes \(\operatorname{Tr}(e^X M)\). The fields are `base`, `gt`, `contract` (trace pairing against the partial trace of the second exponential), `unit` and `normalized` (each admissible local log has exponential with receiver partial trace equal to identity). `GoldenThompsonContext` adds `placeZ`, `rayleigh`, `lipschitz` (expectation change bounded by operator distance), `maxTrace`, `weights` (nonnegative), `spectral` (trace as a sum) and `expansion` (exact double sum of products of weights and squared overlaps). Eigenbases are understood to be fixed per operator before sampling. The double-sum **inequality** is proved separately.
- **C.** `Nonempty (ProperNet C)` supplies a product cover. The `count` satisfies `size` at most \(e^B\). Each `center` is a tuple of admissible sites. `cover` requires \(n\cdot\mathrm{distance}\le1\) at every site. `triangle` bounds full distance by the sum of site distances for each sender. The norm radius, dimension estimate and volumetric construction are subsumed in this existence hypothesis.
- **D.** `Haar C` supplies `prob` on predicates, `empty`, `mono`, binary `union`, and `tail` for each fixed pair of operators and eigenvector indices at any nonnegative threshold. Only this restriction of the fixed-unit-vector estimate is needed. Outer probability allows arbitrary predicates. Independence is unnecessary.

## Reproducing the arithmetic

[GT/Intervals.lean](lean_gt/GT/Intervals.lean) derives elementary rational enclosures. Write \(Q=20{,}000{,}000\). The test \(pQ^{2000}\le qa^{2000}\) for positive integers implies
\[
10000(\ln p-\ln q)\le a-Q.
\]
Lean applies log monotonicity and the product law, then the tangent inequality at \(Q\). For \(\ln2\) it uses \((p,q,a)=(2,1,Q+6933)\) and \((1,2,Q-6930)\), yielding \(6930\le10000\ln2\le6933\). For the regularization term the proved interval is \(-1\le m\ln(1-1/n)\le0\).

The remaining upper endpoints below are integers in units of \(10^{-4}\), except for the integer cover base \(p\) and margin \(a\). Here \(l,g,z\) bound \(\ln n,\ln(2n),\ln p\), respectively. The rounded base satisfies \(10000+2ng\le10000p\).

| n | l | g | p | z | a | Failure check slack | Score check slack |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | 39159 | 46105 | 463 | 61472 | 1709 | 57086 | 11570 |
| 100 | 46105 | 53054 | 1063 | 69811 | 1977 | 4024942 | 479610 |
| 200 | 53054 | 60005 | 2402 | 77993 | 2287 | 60501268 | 1238110 |

[GT/Finite.lean](lean_gt/GT/Finite.lean) defines `Certificate`. For the target failure \(2^{-k}\) and score \(r/100\), the final two comparisons are
\[
32mz+(2n+k)6933+2l+10000 < 4n^2\cdot10000,
\quad
100(2l+40000)\le a\cdot6930,\qquad a=mr-100(m+3).
\]
The slack columns give right side minus left side in these integer checks. The \(2l\) term pays for all sender choices and \(10000\) pays for replacing \(s\) by its certified upper bound 1 in \((D-1)s=4n^2-s\). Lean proves \(F<-k\ln2\) and \(\mathrm{scoreCap}\le mr/100\). [GT/Certificates.lean](lean_gt/GT/Certificates.lean) checks each record by `decide +kernel`, then derives the probability statements. No floating-point calculation or compiled decision oracle enters these proofs.

## Theorem index

All names below are in `GT` except the last row, in `GT.Witness`. [Audit.lean](lean_gt/Audit.lean) lists all 73 individually.

| Module | Theorems and meaning |
|---|---|
| [Scalar](lean_gt/GT/Scalar.lean) | `numeral`, `nsucc`, `nmul`, `npow` preserve numeric operations. `npos`, `nn`, `posNum`, `nonneg`, `numLe`, `numLt` transfer signs and comparisons. `move`, `moveLt` rearrange inequalities. `mulNN`, `product` preserve nonnegativity and order. `divLe`, `leDiv` clear positive denominators. `logNatPow`, `logPosNat`, `expStrict` prove the power rule, log positivity and strict exponential order. |
| [Bounds](lean_gt/GT/Bounds.lean) | `reg_identity`, `reg_cost` identify and bound the log correction. `cutoff_pos`, `cutoff_eq` prove positivity and clear the dimension denominator. `trace_log` expands the log of the trace ceiling. `holevo_sum_ceiling`, `qubit_formula`, `constant_ceiling` give the three score formulas above. |
| [Operators](lean_gt/GT/Operators.lean) | `total_mono`, `total_mul`, `total_nn` give finite-sum order, scaling and nonnegativity. `spectral_sum` bounds the weighted overlap sum. `gt_partition_induction`, `entropy_sum`, `step_one`, `two_frame_trace_ceiling` prove Steps 1, 2 and the trace part of Step 5. |
| [Haar](lean_gt/GT/Haar.lean) | `net_partition`, `total_bound` (sum of k terms bounded by one each), `net_error` establish center and error bounds. `union_fin`, `haar_failure` prove the finite union and log probability bounds. `restore_errors`, `good_event`, `haar_holevo` finish the uniform implication. |
| [Rate](lean_gt/GT/Rate.lean) | `log_tangent` gives \(\ln x\le x-1\). `eventual_log` gives \(b\ln n\le n\) for \(n\ge(2b)^2\). `net_base` bounds the log of the cover base by \(4\ln n\) for \(2\le d\le n\). `quadratic_failure` proves \(F\le-n^2\) at the stated onset. `qudit_rate` combines this with the constant ceiling. |
| [Intervals](lean_gt/GT/Intervals.lean) | `nle` transfers integer order. `log_ratio_upper`, `log_upper` validate power tests. `ln_two_interval`, `reg_interval`, `net_log_upper` prove the three scalar bounds used above. |
| [Finite](lean_gt/GT/Finite.lean) | `finite_score` and `finite_failure` transfer a certificate to the exact scalar score and log failure formulas. |
| [Certificates](lean_gt/GT/Certificates.lean) | `cert50`, `cert100`, `cert200` are pure integer proofs. `binary_tail` converts the exponential to a reciprocal power of two. `finite_haar` composes the generic result. `haar50`, `haar100`, `haar200` specialize it. |
| [Witness](lean_gt/GT/Witness.lean) | `mixed_marginal`, `conditional_blocks` check the marginal and conditionals. `sigma_normal`, `local_identity`, `local_partition` check the 2×2 and 4×4 trace identities. `local_log_entry` verifies the diagonal scalar exponential. `expectation`, `one_bit`, `local_entropy` verify the paired value, the explicit occupied-atom entropy expression and the Step 1 bound at one bit. |

The witness is \(\rho=\operatorname{diag}(1,0,0,1)/2\) at \(n=2\). It has marginal \(I/2\), pure orthogonal conditionals and \(e^K=\operatorname{diag}(3,1,1,3)/4\). The integer matrices store \(2\rho\) and \(4e^K\). The symbolic expectation is \(\ln3-\ln4\ge-\ln2\). The occupied-atom entropy expression is written explicitly using the marginal and conditional masses. This example uses a diagonal basis and does not implement general matrix functional calculus.

## Verification

Commands from the worker directory, using the installed Lean 4.20.0 release (arm64-apple-darwin23.6.0, commit 77cfc4d1a4f6) and Lake 5.0.0-77cfc4d. The manifest contains no packages.

```sh
export PATH="$HOME/.elan/bin:$PATH"
cd lean_gt
which lake lean
lake clean
lake build
lake env lean Audit.lean
```

Exact clean [lake build output](build.log), exit code **0**, zero warnings.

```text
✔ [2/12] Built GT.Scalar
✔ [3/12] Built GT.Bounds
✔ [4/12] Built GT.Witness
✔ [5/12] Built GT.Operators
✔ [6/12] Built GT.Haar
✔ [7/12] Built GT.Intervals
✔ [8/12] Built GT.Rate
✔ [9/12] Built GT.Finite
✔ [10/12] Built GT.Certificates
✔ [11/12] Built GT
Build completed successfully.
```

The [dependency audit](audit.log) ran successfully. Of 73 theorems, 23 have no axiom dependencies, 12 use only `propext`, 2 use `propext` and `Quot.sound`, and 36 use those two plus `Classical.choice`. These are Lean foundations. In particular, `gt_partition_induction` and all three integer certificates have no axiom dependencies. The analytic inputs are parameters and thus do not appear in `#print axioms`. The source has zero global `axiom` declarations and zero `sorry`, `admit` or `native_decide` uses. The files disable the Lean 4.20 experimental `grind` notice via `set_option grind.warning false`. Polynomial identities produced by this tactic are kernel checked.
