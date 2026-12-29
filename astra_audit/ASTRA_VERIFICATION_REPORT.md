# Option A — Independent Adversarial Audit

**Readiness verdict: NEEDS FIX before Paper 6.**

The central research program survives scrutiny. I found substantive proof defects, an explicit counterexample to part of WS6-1.1, and two potentially important improvements beyond the master synthesis.

| Finding | Result |
|---|---|
| Haar Holevo ceiling | **Stronger proof obtained: \(1+O(\log n/n)\)**, including independently optimized sender axes |
| Four-qubit universal Clifford conjecture | **Resolved by exhaustive computer-assisted enumeration**, subject to independent replication |
| Binary mixed-state \(I_{\rm acc}\ge g(\chi)\) | **Unresolved** despite 40,000 independent tests |
| Seed 60090 | Exact Pauli-check maximum **6**, confirmed |
| Type I arbitrary-weight preservation | **Disproved** |
| Forward domain-wall nulling | Confirmed |

**Delivery limitation.** I ran the independent Python checks using `python3 -B` with assertions enabled. Automatic approval review rejected creation of both `verify_option_a.py` and `ASTRA_VERIFICATION_REPORT.md` because the session is read-only, returning “approval request failed.” I have therefore included the audit directly below. No protected files were modified.

I also cannot independently certify that this session is running the requested `gpt-6.3-astra` model.

---

# 1. Complete theorem scorecard

| Theorem | Verdict | Finding |
|---|---|---|
| WS6-1.1 | **NEEDS FIX** | Existential classification survives. Type I arbitrary-weight and phase preservation is false. |
| WS6-1.2 | **PASS WITH MINOR FIX** | All weights work under the positive-entropy convention. Paper 4's entropy floor requires qualification. |
| WS6-1.3 | **PASS** | Both parity criteria correct. Backing fan-out pullback contains a Pauli typo. |
| WS6-1.4 | **PASS** | Isotropic dimension argument correct. |
| WS6-1.5 | **PASS WITH MINOR FIX** | All pure states with Pauli-axis checks. General continuous axes remain outside the proof. |
| WS6-1.6 | **PASS** | Corrected non-strict inequality and global balanced-state definition work. |
| WS6-2.1 | **PASS** | Correct. A stronger constant is available. |
| WS6-2.2 | **PASS** | Constant and common-axis construction verified. |
| WS6-2.3 | **NEEDS FIX** | Stated rate survives. Submitted asymptotic projection argument is insufficient. Replacement proof below. |
| WS6-2.4 | **PASS** | Both multi-frame inequalities correct. |
| WS6-2.5 | **PASS** | Master statement correct. Additional fractional-wall claim in backing report is false in unrestricted sizes. |
| WS7-1.1 | **PASS** | Exact first-moment calculation and exponent correct. |
| WS7-1.2 | **PASS WITH MINOR FIX** | Quotient argument correct for Pauli checks. |
| WS7-1.3 | **PASS WITH MINOR FIX** | Net must cover product rays up to phase. |
| WS7-1.4 | **NEEDS FIX** | Submitted binary-envelope proof incomplete. Stronger unconditional replacement obtained. |
| WS7-1.5 | **PASS** | Tripartite uncertainty argument correct. |
| WS7-3.1 | **PASS WITH MINOR FIX** | Expectation correct. Clarify the concentration scale and fixed-input quantifier. |
| WS7-3.2 | **PASS** | Exact dynamics confirmed, including a closed-form time average. |
| WS7-3.3 | **PASS** | Corrected forward conjugation and specified initial state confirmed. |

---

# 2. Major result — Closing the Haar Holevo gap

I obtain the following stronger result independently of the binary accessible-information conjecture.

## Proposed theorem

Let \(D=2^n\), \(m=n-1\), and \(U\) be Haar-random. With probability \(1-2^{-\Omega(n^2)}\),

\[
\boxed{
1\le \max_\psi(c_1+c_2)
\le 1+\frac{2\log_2 n+O(1)}{m}.
}
\]

Here \(c_l\) is the **independently optimized singleton Holevo average**, the stronger objective from WS6.

Consequently, the common-axis Holevo average satisfies the same bound.

### Proof

For each receiver \(j\), choose its individually optimal sender measurement, with projectors \(P_{ja}\) and conditional receiver states \(\rho_{ja}\).

Regularize these states by defining

\[
\sigma_{ja}
=\left(1-\frac1n\right)\rho_{ja}
+\frac{I}{2n}.
\]

Define the Hermitian operators

\[
K_j=\sum_a P_{ja}\otimes\ln\sigma_{ja},
\qquad
K=\sum_{j=1}^m K_j,
\]

with identities on all remaining sites. Matrix logarithms are natural.

### Step 1. Relate the score to an expectation

Since \(\sigma_{ja}\ge (1-1/n)\rho_{ja}\),

\[
\langle K\rangle
\ge
-(\ln2)\sum_j\sum_a p_{ja}S(\rho_{ja})
+m\ln(1-1/n).
\]

Using \(S(\rho_j)\le1\),

\[
\boxed{
\langle K\rangle
\ge -m(1-c)\ln2+m\ln(1-1/n).
}
\]

### Step 2. Bound the partition function

This is the crucial step.

Every local operator satisfies

\[
\operatorname{Tr}_j e^{K_j}
=\sum_a P_{ja}\operatorname{Tr}\sigma_{ja}
=I_0.
\]

Let \(K^{(r)}=\sum_{j=1}^r K_j\), acting on the sender and first \(r\) receivers.

By Golden–Thompson,

\[
\begin{aligned}
\operatorname{Tr}e^{K^{(r)}}
&\le
\operatorname{Tr}\left(
e^{K^{(r-1)}}e^{K_r}
\right)\\
&=
\operatorname{Tr}\left(
e^{K^{(r-1)}}\operatorname{Tr}_r e^{K_r}
\right)\\
&=\operatorname{Tr}e^{K^{(r-1)}}.
\end{aligned}
\]

Induction begins with the two-dimensional sender space. Hence

\[
\boxed{\operatorname{Tr}e^K\le2.}
\]

This argument permits different, noncommuting sender measurement axes at every site.

### Step 3. Construct a uniform finite net

Each \(K_j\) is a Hermitian \(4\times4\) matrix satisfying

\[
\|K_j\|\le\ln(2n).
\]

The family lives in a real vector space of dimension at most 16.

A \(1/n\)-net chosen within this family has cardinality at most

\[
(1+2n\ln(2n))^{16}.
\]

Thus the net of complete sums has size at most

\[
N=(1+2n\ln(2n))^{16m}.
\]

Every actual sum is approximated within operator norm one. Every net sum retains the partition-function bound.

Fix an eigenbasis for each net sum before sampling \(U\).

### Step 4. Haar concentration over eigenbasis overlaps

For fixed unit vectors,

\[
\Pr\left(|\langle x|U|y\rangle|^2\ge s\right)
\le e^{-(D-1)s}.
\]

Take

\[
s=\frac{4n^2}{D}.
\]

A union bound over all net pairs and eigenvectors gives failure probability at most

\[
N^2D^2
\exp\left[-4n^2\frac{D-1}{D}\right]
=2^{-\Omega(n^2)}.
\]

### Step 5. Combine the two frames

On this uniform good event, for any two net operators \(A,B\),

\[
\begin{aligned}
e^{\lambda_{\max}(A+U^\dagger BU)}
&\le \operatorname{Tr}e^{A+U^\dagger BU}\\
&\le \operatorname{Tr}(e^A U^\dagger e^B U)\\
&\le
\frac{4n^2}{D}
\operatorname{Tr}(e^A)\operatorname{Tr}(e^B)\\
&\le\frac{16n^2}{D}.
\end{aligned}
\]

Restoring the two approximation errors gives

\[
\lambda_{\max}(K_1+U^\dagger K_2U)
\le \ln(16n^2/D)+2.
\]

Combining with Step 1,

\[
m(c_1+c_2)
\le
2m-n+2\log_2 n+4+
\frac{2-2m\ln(1-1/n)}{\ln2}.
\]

Since \(m=n-1\),

\[
\boxed{
c_1+c_2\le
1+\frac{2\log_2 n+O(1)}m.
}
\]

The lower bound follows by choosing a balanced GHZ state in either frame.

\(\square\)

### Computational stress test

I independently tested 60 random pairs of noncommuting conditional-log operators at \(n=2,3,4,5\).

All 60 passed the partition-function and two-frame trace inequalities.

**Assessment:** This is the most consequential finding of the audit. It removes the dependency on the mixed-state binary inequality and closes the stronger WS6 Haar conjecture analytically, subject to independent review of the new proof.

---

# 3. High-priority binary accessible-information inequality

## Verdict: UNRESOLVED for arbitrary mixed states

I obtained a complete proof for arbitrary-prior pure ensembles and a reduction of the mixed problem to a smaller scalar inequality. I did not obtain a complete mixed-state proof or a counterexample.

The original WS7 report should withdraw its unconditional **PROVED** classification for this intermediate lemma.

### 3.1 Convexity of \(g\)

Define

\[
f(x)=h(\sqrt{1-x}).
\]

Then

\[
f'(x)=
\frac{\operatorname{atanh}\sqrt{1-x}}
{2\ln2\sqrt{1-x}}.
\]

This is positive and decreasing, so \(f\) is increasing and concave.

The proposed envelope satisfies

\[
g(f(x))=1-f(1-x).
\]

Consequently,

\[
g'(f(x))=\frac{f'(1-x)}{f'(x)},
\]

which is positive and increasing. Thus \(g\) is increasing and convex.

The Jensen step in WS7 is valid.

### 3.2 Complete proof for unequal-prior pure ensembles

Let the ensemble be

\[
\{(p,|u\rangle),(q,|v\rangle)\},
\qquad q=1-p.
\]

Define

\[
A=4pq,\qquad
B=A(1-|\langle u|v\rangle|^2).
\]

The determinant of the average state yields

\[
\chi=f(B).
\]

Perform the projective Helstrom measurement in the eigenbasis of

\[
p|u\rangle\langle u|-q|v\rangle\langle v|.
\]

In this basis the two weighted rank-one matrices have identical off-diagonal elements. Their diagonal-entry products consequently agree.

The two posterior odds are reciprocal, so both outcomes have the same absolute posterior bias, equal to

\[
\sqrt{1-A+B}.
\]

Therefore the measured mutual information is

\[
I=f(A)-f(A-B).
\]

Because \(f\) is concave, its increment over any fixed interval of width \(B\) decreases as the interval moves right. Since \(A\le1\),

\[
\begin{aligned}
I
&=f(A)-f(A-B)\\
&\ge f(1)-f(1-B)\\
&=g(f(B))\\
&=g(\chi).
\end{aligned}
\]

Thus

\[
\boxed{I_{\rm acc}\ge g(\chi)}
\]

for arbitrary-prior binary pure-state ensembles.

Commuting mixed ensembles also satisfy the inequality, since \(I_{\rm acc}=\chi\ge g(\chi)\).

### 3.3 Why the obvious mixed-state extension fails

A fidelity-preserving measurement does not generally give equal absolute posterior biases.

The tempting Jensen argument involving posterior square roots fails because

\[
z\mapsto f(z^2)
\]

is convex. The required conditional-entropy inequality goes in the opposite direction.

I encountered this failure directly in numerical testing of an attempted proof.

Related bounds appear in [Jain and Nayak, Accessible versus Holevo Information for a Binary Random Variable](https://arxiv.org/abs/quant-ph/0603278). They do not by themselves establish the exact curve required here.

### 3.4 Independent numerical verification

I used the projective measurement along the Bloch direction

\[
u\propto
(I-bb^T)^{-1}(x-y),
\]

where \(x,y\) are the conditional Bloch vectors and \(b=px+qy\).

| Ensemble family | Trials |
|---|---:|
| Equal-prior pure | 5,000 |
| Unequal-prior pure | 5,000 |
| One pure, one mixed | 5,000 |
| Two mixed states | 25,000 |
| **Total** | **40,000** |

Minimum observed measured-information slack:

\[
-1.5543122344752192\times10^{-15}.
\]

This is consistent with floating-point rounding.

**Zero numerical violations. No analytical certification of the general mixed case.**

A further technical requirement was overlooked in WS7. Its classical score maximizes over projective receiver measurements. A lower bound for unrestricted POVM-accessible information requires a projective-measurement reduction before it can be inserted into that theorem.

### 3.5 Reduced remaining problem

A useful sufficient reduction is obtained by decomposing both Bloch vectors along their common chord into pure endpoints.

Measure the Helstrom observable of the endpoint ensemble corresponding to the average state. In this basis, scale both conditional-state coherences together until one reaches the positivity boundary.

The original pair is obtainable from the scaled pair by a common dephasing channel. Consequently, Holevo information can only increase under the scaling, while the measured information remains fixed.

The measurement basis remains the eigenbasis of the symmetric logarithmic derivative for the binary label. This follows because classical relabeling acts affinely on that operator, and common coherence scaling preserves its defining anticommutator equation.

This reduces a sufficient proof to one pure state and one mixed state.

With endpoint posterior biases \(\pm r\), outcome weights \(w,1-w\), and relabeling probability \(c\), define

\[
p=\frac{1+c+(1-c)r(2w-1)}2,
\qquad
D=4w(1-w)r^2.
\]

Then the remaining scalar expressions are

\[
\chi=f(D)-p f(cD/p^2),
\]

and

\[
I=h(2p-1)
-wh(c+(1-c)r)
-(1-w)h(c-(1-c)r).
\]

Proving \(I\ge g(\chi)\) throughout this parameter domain would complete this route.

I have not established that final inequality.

---

# 4. Layer A — Exact Clifford audit

## WS6-1.1 — Explicit counterexample to Type I weight preservation

Let \(V\) be the fan-out Clifford from qubit zero and define

\[
U=VH_0V^\dagger,
\]

where \(H_0\) is a Hadamard acting on qubit zero.

For the repetition-code parity generators,

\[
VZ_jV^\dagger=Z_0Z_j.
\]

Since \(H_0\) commutes with every \(Z_j\) for \(j\ge1\),

\[
U(Z_0Z_j)U^\dagger=Z_0Z_j.
\]

Thus \(U\) satisfies Type I, even pointwise.

Nevertheless,

\[
U\frac{|0^n\rangle+|1^n\rangle}{\sqrt2}
=|0^n\rangle.
\]

The first sender entropy is one bit. The second is zero.

**This directly disproves the claim that Type I preserves all weights and phases.**

### Corrected theorem

Type I identifies the two-dimensional code spaces. Its induced action on the encoded qubit may be a nontrivial logical Clifford.

There always exists a balanced witness. Choose a logical Bloch vector perpendicular to the two logical sender Pauli directions.

Arbitrary input weights preserve sender entropy in both frames when the induced logical action preserves the computational axis up to sign.

Type II survives. Both transverse logical Pauli cosets flip every site. The unique balanced stabilizer state is unique **after fixing consistent generator signs**.

## WS6-1.2 — Entropy-floor ambiguity

The graph-unitary construction is correct.

However, Paper 4 defines

\[
R_0=\mathbf1_{H\ge1/2}
\sum_j\mathbf1_{\chi_*(j)\ge H}.
\]

Taking \(p=0.01\) gives

\[
h_2(p)\approx0.0808<1/2.
\]

Consequently, the literal reported redundancy is zero.

Introduce a separate \(R_0^+\) for the algebraic positive-entropy convention. Retain the all-\(p\) result for that convention.

## WS6-1.3 — Parity criteria

Both criteria pass.

For the fan-out example, the backing report gives different forward and reverse conjugations despite fan-out being involutive.

Both directions give

\[
X_0Z_1\mapsto
\left(\prod_{i=0}^mX_i\right)Z_0Z_1
\]

up to phase.

The missing \(Z_0\) in the written pullback must be restored.

## WS6-1.4 and WS6-1.5 — Intersection and matching

The Grassmann dimension argument is sound:

\[
k_1+k_2
=\dim(L_1+L_2)+\dim(L_1\cap L_2)
\le n+\kappa(U).
\]

For stabilizer states, positive sender entropy implies a maximally mixed sender. A perfect singleton requires a two-body stabilizer correlating it to the sender.

The matching bound follows because each cross-frame anticommutation edge excludes simultaneous inclusion of its endpoints. Every nonzero binary minor supplies a supported permutation.

Two corrections are necessary:

- The graph must contain all \(2m\) candidate vertices.
- For the stated row convention, the binary-linear example uses \(M_{ji}+M_{j0}+M_{0i}+M_{00}\).

The matching and rank values survive transposition.

## WS6-1.6 — Window packing

The corrected master statement passes.

I checked the Paper 4 stability coefficients directly, including

\[
\frac{1.387}
{2(1+\sqrt{1-1.387(0.065)})}<0.355.
\]

Completing the relevant quadratic gives a coefficient below \(0.36\).

Consequently,

\[
D(\psi_l,g_l)\le0.6\sqrt{E_l}
\]

and

\[
\Delta^2\le0.72(E_1+E_2).
\]

The non-strict inequality in the master is essential. Identity provides an immediate counterexample to the strict backing-report version.

The domain-wall value \(0.2175\) should be described as a certified separation lower bound.

---

# 5. Layer B — General-unitary audit

## WS6-2.1 — Stronger single-site inequality

The published proof is valid but unnecessarily loses a constant.

Let

\[
e=1-\chi,\qquad
C=\sum_\alpha p_\alpha h(|b_\alpha|).
\]

The entropy-series bounds give

\[
|b|^2\le2\ln2(e-C).
\]

The parallelogram identity gives

\[
t^2+|b|^2\ge1-2C.
\]

Combining,

\[
1-t^2
\le2\ln2\,e+2(1-\ln2)C
\le2e.
\]

Therefore

\[
\boxed{\chi_*(j)\le\frac{1+t_j^2}{2}.}
\]

This is stronger than WS6-2.1.

## WS6-2.2 — Dual-Ising constant

The original argument passes.

Independent numerical evaluation gives

\[
C_0=49.63242289681215,
\]

\[
2-\frac1{C_0}
=1.9798518802501535.
\]

Using the improved single-site inequality in the same argument permits

\[
\boxed{
C_0'=2(9+4\sqrt2)\approx29.3137.
}
\]

The commutator and anchor-site proof requires no structural change.

## WS6-2.3 — Replacement proof for the Haar projection estimate

The original proof invokes a fixed-rank-fraction free-projection edge, then substitutes a rank fraction tending to zero.

An unspecified \(o_D(1)\) does not establish the claimed explicit rate.

Here is a direct repair.

Choose

\[
t=\sqrt{\frac{4\ln m}{m}}.
\]

Hoeffding gives spectral projection ranks at most

\[
r\le D/m^2.
\]

For fixed projections \(P,Q\), choose quarter-nets of their complex unit spheres. Their combined cardinality is at most

\[
9^{4D/m^2}.
\]

The operator norm satisfies

\[
\|QUP\|\le
2\max_{\text{net pairs}}|\langle y|U|x\rangle|.
\]

The Haar tail at amplitude \(4/m\) gives

\[
\Pr[\|QUP\|>8/m]
\le
9^{4D/m^2}
e^{-16(D-1)/m^2}
=e^{-\Omega(D/m^2)}.
\]

Taking a further local-axis net of mesh \(1/m\) costs \(e^{O(m\ln m)}\) and incurs operator-norm error at most \(4/m\).

Thus

\[
\Lambda_*(U)
\le1+O(\sqrt{\ln m/m})
\]

with the advertised probability.

**The theorem survives. Replace the proof.**

The finite tables obtained from asymptotic free-projection edges must be labeled estimates.

## WS6-2.4 — Multi-frame bound

Both statements pass. In particular, every \(c_i\) occurs exactly \(K-1\) times in the pairwise sum.

## WS6-2.5 — Additional false backing claim

The continuous GHZ-preserving examples and compactness argument pass.

However, the backing report additionally claims strict fractional-wall exclusivity throughout the interpolation.

At \(n=2\), fractional CNOT is diagonal in the control-\(Z\), target-\(X\) product basis. A balanced superposition of opposite basis strings remains maximally entangled.

Furthermore, every fractional-CNOT staircase fixes \(|0^n\rangle\), implying

\[
\boxed{\Lambda_*(U(s))=2}
\]

throughout the interpolation.

The reported numerical estimate \(1.9977\) cannot certify a strict spectral gap. It is an optimization lower estimate.

---

# 6. Layer C — Symplectic and uncertainty audit

## WS7-1.1 — Exact symplectic counting

The number of isotropic \(k\)-planes is

\[
N_k=
\prod_{i=0}^{k-1}
\frac{2^{2n-2i}-1}{2^{k-i}-1}.
\]

At step \(i\), an ordered isotropic basis has \(2^{2n-i}-2^i\) possible next vectors.

Witt transitivity and double counting yield the expected number of common \(k\)-planes,

\[
\frac{{m\brack k}_2^2}{N_k}.
\]

Multiplication by \(9^n\) gives the claimed union bound.

Independent exhaustive enumeration produced:

| \(n\) | Number of isotropic \(m\)-planes | Intersection counts by increasing dimension |
|---:|---:|---|
| 2 | 15 | 14, 1 |
| 3 | 315 | 272, 42, 1 |
| 4 | 11,475 | 9,472, 1,904, 98, 1 |

All exact first-moment identities passed rational-arithmetic assertions.

For \(n=5,k=4\),

\[
\mathrm{UB}=0.07545282042435743.
\]

The exponent

\[
-2k-\frac{k(k+1)}2
=-\frac{k(k+5)}2
\]

is correct.

There is no implication that the true typical scale is \(\Theta(\sqrt n)\).

## WS7-1.2 — Quotient argument

The radical of \(L_2^\perp\) is \(L_2\).

The quotient is a nondegenerate symplectic plane, so the image of

\[
L'_1\cap L_2^\perp
\]

has dimension at most one.

Therefore

\[
\dim\ker G^T\le\kappa+1,
\]

and

\[
k_1+k_2\le n+\kappa.
\]

The proof genuinely covers non-stabilizer inputs with Pauli checks.

It does not establish the corresponding result for arbitrary continuous-axis records.

## WS7-1.3 — Classical Haar result

The proof survives with two clarifications.

1. Choose the optimizing measurement bases before writing the entropy identities.
2. Net product rays modulo phases. An axis net does not directly approximate arbitrary local unitaries in operator norm without fixing phases.

The Haar tail and Maassen–Uffink calculation then give the desired result.

Retain the finite correction \(n/m=1+1/m\).

## WS7-1.4 — Numerical constant

Independent root finding gives

\[
\boxed{2g^{-1}(1/2)=1.3906268350182114.}
\]

Writing \(1.3906\) as an exact upper-bound constant with a vanishing remainder is formally incorrect because it rounds downward.

Use the exact expression or round upward.

More importantly, replace this theorem with the direct sharp Haar argument in Section 2.

## WS7-1.5 — Tripartite uncertainty

The squared maximal eigenbasis overlap is

\[
\frac{1+|u\cdot v|}{2}.
\]

Applying the disjoint-memory uncertainty relation and using both classical marginal entropies at most one gives the claimed inequality exactly.

**PASS.**

---

# 7. Layer D — Preferred-space selection

## WS7-3.1 — Exact design suppression

The purity calculation is correct:

\[
\mathbb E\operatorname{Tr}\rho_{0j}^2
=\frac{4+D/4}{D+1}.
\]

Hence

\[
\boxed{
\mathbb E[c_2]
\le\frac{15}{(D+1)\ln2}.
}
\]

The numerical prefactor is

\[
15/\ln2=21.64042561333445.
\]

The concentration statement requires care. The purity function is 4-Lipschitz. Standard spherical concentration gives a sufficient additive tail estimate.

The proof does not establish relative concentration on the scale \(2^{-n}\).

The input must also be independent of the sampled frame. Taking

\[
\psi=U^\dagger|\mathrm{GHZ}\rangle
\]

immediately defeats any uniform-over-inputs suppression claim.

## WS7-3.2 — Exact closed-form period average

The dynamical formula passes:

\[
c_1(t)=h(|\cos2Jt|).
\]

The reported numerical period average has a simple closed form:

\[
\boxed{\overline c_1=2-\frac1{\ln2}.}
\]

Independent quadrature gives

\[
0.5573049591109586.
\]

The equality follows by differentiating the standard beta integral for powers of cosine.

Linearity of expectation gives the second-frame bound for a fixed averaging interval.

The research demonstrates dynamical separation against random frames. It does not establish uniqueness of the dynamically selected factorization.

Indeed, the CZ-star transformation gives a shifted curve \(h(|\sin2Jt|)\), with the same period average.

## WS7-3.3 — Forward versus reverse wall

I independently checked the complete computational-basis diagonal for every \(n=2,\ldots,10\).

The forward identity is exactly

\[
\boxed{
U_{\rm dw}H_{\rm star}U_{\rm dw}^\dagger
=J\sum_{j=1}^m Z_1\cdots Z_j.
}
\]

The inverse prefix relation gives

\[
x_0\oplus x_j=y_1\oplus\cdots\oplus y_j.
\]

The sender decouples, and the specified initial plus-product state is invariant under the permutation.

The reverse identity is

\[
U_{\rm dw}^\dagger H_{\rm star}U_{\rm dw}
=JZ_1+J\sum_{j=2}^mZ_0Z_{j-1}Z_j.
\]

At \(n=3,Jt=\pi/4\), I confirmed perfect correlations with both receivers and therefore \(c_2^{\rm rev}=1\).

**Additional referee error:** The referee extends forward nulling to arbitrary original product inputs. That extension is false. Already at \(n=2\), forward CNOT maps \(|+0\rangle\) to a Bell state at time zero.

---

# 8. Independent seed-60090 verification

I regenerated the circuit from the random gate sampling rule, including the otherwise irrelevant Pauli-sign random draws.

The resulting unsigned symplectic images agree exactly.

| Generator | Image |
|---|---|
| \(X_0\) | YYIXY |
| \(X_1\) | ZXZYZ |
| \(X_2\) | IYZYX |
| \(X_3\) | YXYYI |
| \(X_4\) | XZIYZ |
| \(Z_0\) | ZXZIZ |
| \(Z_1\) | XIIZY |
| \(Z_2\) | XZIII |
| \(Z_3\) | IIZII |
| \(Z_4\) | ZYIIX |

All generator symplectic pairings passed.

I independently enumerated 729 candidate partial check lists per frame containing at least two receivers. Only those can contribute to a sum of six or greater.

After cross-commutation testing and exclusion of the two sender Paulis from the joint stabilizer span, the exact surviving frontier was

\[
\boxed{\{(4,2),(3,3),(2,4)\}.}
\]

Therefore,

\[
\boxed{M_{\rm Pauli}(U_{60090})=6<7.}
\]

The numerical witness \(1.49958\) is consistent with a nearly balanced choice in a degenerate code.

**Required qualification:** The enumeration establishes the Pauli-check optimum. It does not establish an unrestricted continuous-axis redundancy optimum or a global continuous Holevo ceiling of \(1.5\).

---

# 9. Additional result — Four-qubit universal Clifford conjecture

I investigated the open \(n=4\) conjecture using exhaustive symplectic decomposition enumeration.

## Result

Every four-qubit Clifford in the resulting exhaustive classification admits a balanced simultaneous Pauli-axis GHZ witness.

The smallest number of compatible unsigned GHZ stabilizer subspaces was **six**.

### Enumeration method

There are

\[
3^4\times2=162
\]

unsigned four-qubit GHZ Lagrangian subspaces.

Each Clifford pulls the four output single-site Pauli planes back to a decomposition of \(\mathbb F_2^8\) into four mutually orthogonal nondegenerate symplectic planes.

Conversely, every such decomposition is realized by choosing symplectic bases.

For an input GHZ Lagrangian, test:

1. It contains no nonzero vector supported on a single output plane.
2. It contains a nonzero vector supported on every pair of output planes.

This criterion is exact. Isotropy forces the pairwise vectors to use the same local Pauli factor at each shared site. They generate the three-dimensional even parity subgroup.

The fourth generator must flip all four axes, since an extra diagonal generator would imply a singleton.

### Exhaustive counts

The number of nondegenerate symplectic planes in dimension \(2d\) is

\[
\frac{(4^d-1)2^{2d-1}}6.
\]

The successive counts are therefore 5,440, 336 and 20.

I reduced the first-plane enumeration using the multiset of coordinate restrictions of an ordered generating pair. Equal keys guarantee equivalence under input local symplectic transformations and qubit permutations.

This produced 24 representative keys.

I then enumerated every compatible remaining decomposition, sorting the last three planes to avoid repeated permutations.

| Quantity | Result |
|---|---:|
| Input GHZ Lagrangians | 162 |
| First-plane representative keys | 24 |
| Weighted first-marked decompositions | 6,092,800 |
| Minimum compatible GHZ Lagrangians | **6** |
| Counterexamples | **0** |

The weighted count agrees exactly with

\[
\frac{5440\cdot336\cdot20}{6}
=6,092,800.
\]

**Verdict:** This is a computer-assisted proof of the four-qubit conjecture, subject to independent replication and preservation of the verification code. It is substantially stronger than the earlier randomized evidence.

---

# 10. Numerical reporting defects

Several claims in the consolidated synthesis require correction.

| Existing claim | Required correction |
|---|---|
| 6,720 four-qubit trials | The 720 explorer total includes 160 three-qubit trials. |
| Crossing below DW at \(n=9\) | The mean first falls below the finite-size DW comparator at \(n=7\). It crosses the limiting slope \(1.5\) at \(n=9\). |
| Random Clifford scaling | The generator uses layered random circuits. Uniform Clifford sampling is not certified. |
| Haar mean maximum | These are optimizer-achieved lower estimates. |
| Re-entrant interpolation | Multistart optimization cannot certify a strict dip in the global maximum. |
| Sharp brickwork phase transition | A finite-sample onset at \(n=6\) is supported. A general phase transition is unproved. |
| Generic dual-local decay | Two system sizes and selected Hamiltonians cannot establish generic asymptotic decay. |

I independently recalculated the stored means.

| Experiment | Recomputed mean |
|---|---:|
| Haar \(n=3\) | 1.90961696 |
| Haar \(n=4\) | 1.76635488 |
| Haar \(n=5\) | 1.47188457 |
| Brickwork depth 1 | 10.000 |
| Brickwork depth 2 | 9.480 |
| Brickwork depth 3 | 9.040 |

The 560-sample scaling histogram arithmetic also passed.

These observations are useful numerical evidence. Their interpretation needs stricter language.

---

# 11. Final readiness verdict

## Is Option A ready for Paper 6?

**Yes for drafting after correction. No for circulation as an already verified mathematical package.**

I would structure Paper 6 around the following results.

1. Exact Clifford compatibility classification with corrected logical-action conditions.
2. Random Clifford Pauli-record exclusivity.
3. The sharp Haar Holevo theorem proved directly through conditional logarithmic operators.
4. Dynamical preferred-space separation under the star Hamiltonian.
5. Exact finite-size computational results, including the four-qubit classification and seed-60090 counterexample.

## Mandatory fixes before circulation

- [ ] Correct the Type I logical-action theorem.
- [ ] Separate positive-entropy redundancy from Paper 4's reporting threshold.
- [ ] Distinguish Pauli checks, arbitrary Bloch axes, common-axis Holevo averages and individually optimized scores.
- [ ] Replace the shrinking-rank free-projection proof.
- [ ] Independently review the new sharp Haar argument.
- [ ] Remove the mixed-state binary envelope from the required proof chain.
- [ ] Correct the fractional-wall spectral claims.
- [ ] Preserve the corrected forward-wall identity and initial-state hypothesis.
- [ ] Independently reproduce the four-qubit exhaustive enumeration.
- [ ] Complete a formal prior-art review.

**My strongest recommendation is to make the sharp Haar theorem the centerpiece of Paper 6.** If its new proof survives independent mathematical review, it establishes the asymptotic one-world result for the stronger continuous Holevo objective without requiring the unresolved binary information inequality.