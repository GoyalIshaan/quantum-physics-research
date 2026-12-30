# Proofs and exact computations

Full arguments for results in the [theorem sheet](OPTION_A_MASTER_SYNTHESIS.md) that are not written out in the topic reports, plus corrections to those reports. Where a topic report and this page differ, this page is right.

These proofs have not yet been checked by an independent human reviewer.

**Contents**

1. [The sharp ceiling for random slicings](#1-the-sharp-ceiling-for-random-slicings)
2. [Every 4-qubit Clifford allows two clear views](#2-every-4-qubit-clifford-allows-two-clear-views)
3. [A 5-qubit Clifford that does not (seed 60090)](#3-a-5-qubit-clifford-that-does-not-seed-60090)
4. [Clifford theory: details and corrections](#4-clifford-theory-details-and-corrections)
5. [General unitaries: single-site bound and the dual-Ising rate](#5-general-unitaries-single-site-bound-and-the-dual-ising-rate)
6. [Accessible versus Holevo information](#6-accessible-versus-holevo-information)
7. [Dynamics under the star Hamiltonian](#7-dynamics-under-the-star-hamiltonian)

---

## 1. The sharp ceiling for random slicings

This is WS7-1.4. The [conditional-logarithm report](../ws8_bulletproof/03_golden_thompson_upgrade/REPORT.md) extends it to mixed states, POVMs, qudits and random circuits, with explicit finite-size numbers.

Let $D=2^n$, $m=n-1$, and $U$ be Haar-random. With probability $1-2^{-\Omega(n^2)}$,

$$
\boxed{
1\le \max_\psi(c_1+c_2)
\le 1+\frac{2\log_2 n+O(1)}{m}.
}
$$

Here $c_l$ is the **independently optimized singleton Holevo average**, the score used throughout this repository.

Consequently, the common-axis Holevo average satisfies the same bound.

### Proof

For each receiver $j$, choose its individually optimal sender measurement, with projectors $P_{ja}$ and conditional receiver states $\rho_{ja}$.

Regularize these states by defining

$$
\sigma_{ja}
=\left(1-\frac1n\right)\rho_{ja}
+\frac{I}{2n}.
$$

Define the Hermitian operators

$$
K_j=\sum_a P_{ja}\otimes\ln\sigma_{ja},
\qquad
K=\sum_{j=1}^m K_j,
$$

with identities on all remaining sites. Matrix logarithms are natural.

### Step 1. Relate the score to an expectation

Since $\sigma_{ja}\ge (1-1/n)\rho_{ja}$,

$$
\langle K\rangle
\ge
-(\ln2)\sum_j\sum_a p_{ja}S(\rho_{ja})
+m\ln(1-1/n).
$$

Using $S(\rho_j)\le1$,

$$
\boxed{
\langle K\rangle
\ge -m(1-c)\ln2+m\ln(1-1/n).
}
$$

### Step 2. Bound the partition function

Every local operator satisfies

$$
\operatorname{Tr}_j e^{K_j}
=\sum_a P_{ja}\operatorname{Tr}\sigma_{ja}
=I_0.
$$

Let $K^{(r)}=\sum_{j=1}^r K_j$, acting on the sender and first $r$ receivers.

By Golden–Thompson,

$$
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
$$

Induction begins with the two-dimensional sender space. Hence

$$
\boxed{\operatorname{Tr}e^K\le2.}
$$

This argument permits different, noncommuting sender measurement axes at every site.

### Step 3. Construct a uniform finite net

Each $K_j$ is a Hermitian $4\times4$ matrix satisfying

$$
\|K_j\|\le\ln(2n).
$$

The family lives in a real vector space of dimension at most 16.

A $1/n$-net chosen within this family has cardinality at most

$$
(1+2n\ln(2n))^{16}.
$$

Thus the net of complete sums has size at most

$$
N=(1+2n\ln(2n))^{16m}.
$$

Every actual sum is approximated within operator norm one. Every net sum retains the partition-function bound.

Fix an eigenbasis for each net sum before sampling $U$.

### Step 4. Haar concentration over eigenbasis overlaps

For fixed unit vectors,

$$
\Pr\left(|\langle x|U|y\rangle|^2\ge s\right)
\le e^{-(D-1)s}.
$$

Take

$$
s=\frac{4n^2}{D}.
$$

A union bound over all net pairs and eigenvectors gives failure probability at most

$$
N^2D^2
\exp\left[-4n^2\frac{D-1}{D}\right]
=2^{-\Omega(n^2)}.
$$

### Step 5. Combine the two frames

On this uniform good event, for any two net operators $A,B$,

$$
\begin{aligned}
e^{\lambda_{\max}(A+U^\dagger BU)}
&\le \operatorname{Tr}e^{A+U^\dagger BU}\\
&\le \operatorname{Tr}(e^A U^\dagger e^B U)\\
&\le
\frac{4n^2}{D}
\operatorname{Tr}(e^A)\operatorname{Tr}(e^B)\\
&\le\frac{16n^2}{D}.
\end{aligned}
$$

Restoring the two approximation errors gives

$$
\lambda_{\max}(K_1+U^\dagger K_2U)
\le \ln(16n^2/D)+2.
$$

Combining with Step 1,

$$
m(c_1+c_2)
\le
2m-n+2\log_2 n+4+
\frac{2-2m\ln(1-1/n)}{\ln2}.
$$

Since $m=n-1$,

$$
\boxed{
c_1+c_2\le
1+\frac{2\log_2 n+O(1)}m.
}
$$

The lower bound follows by choosing a balanced GHZ state in either frame.

$\square$

### Numerical check

Finite checks covered 60 random pairs of noncommuting conditional-log operators at $n=2,3,4,5$.

All 60 passed the partition-function and two-frame trace inequalities.

Script: [`replications/replicate_golden_thompson_haar.py`](../replications/replicate_golden_thompson_haar.py).

---

## 2. Every 4-qubit Clifford allows two clear views

Every four-qubit Clifford admits a balanced simultaneous Pauli-axis GHZ witness.

The smallest number of compatible unsigned GHZ stabilizer subspaces was **six**.

### Enumeration method

There are

$$
3^4\times2=162
$$

unsigned four-qubit GHZ Lagrangian subspaces.

Each Clifford pulls the four output single-site Pauli planes back to a decomposition of $\mathbb F_2^8$ into four mutually orthogonal nondegenerate symplectic planes.

Conversely, every such decomposition is realized by choosing symplectic bases.

For an input GHZ Lagrangian, test:

1. It contains no nonzero vector supported on a single output plane.
2. It contains a nonzero vector supported on every pair of output planes.

This criterion is exact. Isotropy forces the pairwise vectors to use the same local Pauli factor at each shared site. They generate the three-dimensional even parity subgroup.

The fourth generator must flip all four axes, since an extra diagonal generator would imply a singleton.

### Exhaustive counts

The number of nondegenerate symplectic planes in dimension $2d$ is

$$
\frac{(4^d-1)2^{2d-1}}6.
$$

The successive counts are therefore 5,440, 336 and 20.

The first-plane enumeration is reduced using the multiset of coordinate restrictions of an ordered generating pair. Equal keys guarantee equivalence under input local symplectic transformations and qubit permutations.

This gives 24 representative keys. Every compatible remaining decomposition is then enumerated, sorting the last three planes to avoid repeated permutations.

| Quantity | Result |
|---|---:|
| Input GHZ Lagrangians | 162 |
| First-plane representative keys | 24 |
| Weighted first-marked decompositions | 6,092,800 |
| Minimum compatible GHZ Lagrangians | **6** |
| Counterexamples | **0** |

The weighted count agrees exactly with

$$
\frac{5440\cdot336\cdot20}{6}
=6,092,800.
$$

This is a computer-assisted proof. [`replications/replicate_n4_exhaustive_clifford.py`](../replications/replicate_n4_exhaustive_clifford.py) repeats it with a finer canonical form (9 keys instead of 24) and gets the same weighted count, the same minimum of 6 and no counterexamples.

---

## 3. A 5-qubit Clifford that does not (seed 60090)

The unsigned symplectic images of the generators are:

| Generator | Image |
|---|---|
| $X_0$ | YYIXY |
| $X_1$ | ZXZYZ |
| $X_2$ | IYZYX |
| $X_3$ | YXYYI |
| $X_4$ | XZIYZ |
| $Z_0$ | ZXZIZ |
| $Z_1$ | XIIZY |
| $Z_2$ | XZIII |
| $Z_3$ | IIZII |
| $Z_4$ | ZYIIX |

All generator symplectic pairings passed.

Enumerate the 729 candidate partial check lists per frame containing at least two receivers. Only those can contribute to a sum of six or greater.

After cross-commutation testing and exclusion of the two sender Paulis from the joint stabilizer span, the exact surviving frontier was

$$
\boxed{\{(4,2),(3,3),(2,4)\}.}
$$

Therefore,

$$
\boxed{M_{\rm Pauli}(U_{60090})=6<7.}
$$

The numerical witness $1.49958$ is consistent with a nearly balanced choice in a degenerate code.

**Scope.** The enumeration establishes the Pauli-check optimum. It does not establish an unrestricted continuous-axis redundancy optimum or a global continuous Holevo ceiling of $1.5$.

---

## 4. Clifford theory: details and corrections

### WS6-1.1: Type I does not preserve all weights

Let $V$ be the fan-out Clifford from qubit zero and define

$$
U=VH_0V^\dagger,
$$

where $H_0$ is a Hadamard acting on qubit zero.

For the repetition-code parity generators,

$$
VZ_jV^\dagger=Z_0Z_j.
$$

Since $H_0$ commutes with every $Z_j$ for $j\ge1$,

$$
U(Z_0Z_j)U^\dagger=Z_0Z_j.
$$

Thus $U$ satisfies Type I, even pointwise.

Nevertheless,

$$
U\frac{|0^n\rangle+|1^n\rangle}{\sqrt2}
=|0^n\rangle.
$$

The first sender entropy is one bit. The second is zero.

So Type I does not preserve all weights and phases.

**Corrected statement.**

Type I identifies the two-dimensional code spaces. Its induced action on the encoded qubit may be a nontrivial logical Clifford.

There always exists a balanced witness. Choose a logical Bloch vector perpendicular to the two logical sender Pauli directions.

Arbitrary input weights preserve sender entropy in both frames when the induced logical action preserves the computational axis up to sign.

For Type II, both transverse logical Pauli cosets flip every site. The unique balanced stabilizer state is unique **after fixing consistent generator signs**.

### WS6-1.2: entropy floor

With the entropy floor

$$
R_0=\mathbf1_{H\ge1/2}
\sum_j\mathbf1_{\chi_*(j)\ge H}.
$$

Taking $p=0.01$ gives

$$
h_2(p)\approx0.0808<1/2.
$$

so the redundancy with the floor is zero. The statement for all $p$ therefore uses $R_0^+$, which only asks for positive entropy.

### WS6-1.3: fan-out pullback

Fan-out is its own inverse, and both directions give

$$
X_0Z_1\mapsto
\left(\prod_{i=0}^mX_i\right)Z_0Z_1
$$

up to phase. The topic report omits the $Z_0$.

### WS6-1.4 and WS6-1.5: intersection and matching

The Grassmann dimension argument gives

$$
k_1+k_2
=\dim(L_1+L_2)+\dim(L_1\cap L_2)
\le n+\kappa(U).
$$

For stabilizer states, positive sender entropy implies a maximally mixed sender. A perfect singleton requires a two-body stabilizer correlating it to the sender.

The matching bound follows because each cross-frame anticommutation edge excludes simultaneous inclusion of its endpoints. Every nonzero binary minor supplies a supported permutation.

Two corrections to the topic report:

- The graph must contain all $2m$ candidate vertices.
- For the stated row convention, the binary-linear example uses $M_{ji}+M_{j0}+M_{0i}+M_{00}$.

The matching and rank values survive transposition.

### WS6-1.6: window packing

The stability coefficients satisfy

$$
\frac{1.387}
{2(1+\sqrt{1-1.387(0.065)})}<0.355.
$$

Completing the relevant quadratic gives a coefficient below $0.36$.

Consequently,

$$
D(\psi_l,g_l)\le0.6\sqrt{E_l}
$$

and

$$
\Delta^2\le0.72(E_1+E_2).
$$

The inequality must be non-strict: $U=I$ is a counterexample to the strict version in the topic report.

The domain-wall value $0.2175$ is a certified separation lower bound.

---

## 5. General unitaries: single-site bound and the dual-Ising rate

### WS6-2.1: stronger single-site inequality

Let

$$
e=1-\chi,\qquad
C=\sum_\alpha p_\alpha h(|b_\alpha|).
$$

The entropy-series bounds give

$$
|b|^2\le2\ln2(e-C).
$$

The parallelogram identity gives

$$
t^2+|b|^2\ge1-2C.
$$

Combining,

$$
1-t^2
\le2\ln2\,e+2(1-\ln2)C
\le2e.
$$

Therefore

$$
\boxed{\chi_*(j)\le\frac{1+t_j^2}{2}.}
$$

This improves the constant in the topic report.

### WS6-2.2: dual-Ising constant

The topic report uses

$$
C_0=49.63242289681215,
$$

$$
2-\frac1{C_0}
=1.9798518802501535.
$$

With the improved single-site inequality, the same argument gives

$$
\boxed{
C_0'=2(9+4\sqrt2)\approx29.3137.
}
$$

The rest of the proof is unchanged.

### WS6-2.3: proof of the rate for random slicings

This replaces the argument in the topic report, which used a fixed-rank estimate outside its range.

Choose

$$
t=\sqrt{\frac{4\ln m}{m}}.
$$

Hoeffding gives spectral projection ranks at most

$$
r\le D/m^2.
$$

For fixed projections $P,Q$, choose quarter-nets of their complex unit spheres. Their combined cardinality is at most

$$
9^{4D/m^2}.
$$

The operator norm satisfies

$$
\|QUP\|\le
2\max_{\text{net pairs}}|\langle y|U|x\rangle|.
$$

The Haar tail at amplitude $4/m$ gives

$$
\Pr[\|QUP\|>8/m]
\le
9^{4D/m^2}
e^{-16(D-1)/m^2}
=e^{-\Omega(D/m^2)}.
$$

Taking a further local-axis net of mesh $1/m$ costs $e^{O(m\ln m)}$ and incurs operator-norm error at most $4/m$.

Thus

$$
\Lambda_*(U)
\le1+O(\sqrt{\ln m/m})
$$

with the advertised probability.

The finite-size tables in the topic report come from asymptotic projection edges and are estimates.

### WS6-2.5: fractional walls

The topic report claims a strict gap along the whole fractional-wall interpolation. That is wrong.

At $n=2$, fractional CNOT is diagonal in the control-$Z$, target-$X$ product basis. A balanced superposition of opposite basis strings remains maximally entangled.

Furthermore, every fractional-CNOT staircase fixes $|0^n\rangle$, implying

$$
\boxed{\Lambda_*(U(s))=2}
$$

throughout the interpolation.

The numerical value $1.9977$ in the topic report is a lower estimate from an optimizer.

---

## 6. Accessible versus Holevo information

An earlier route to the ceiling, giving about 1.3906, used the inequality $I_{\rm acc}\ge g(\chi)$ for binary ensembles. It is proved below for pure states. **For general mixed states it is unproved**, although 40,000 numerical tests found no violation. Section 1 does not need it, so the 1.3906 bound in the WS7 report is superseded.

### Convexity of $g$

Define

$$
f(x)=h(\sqrt{1-x}).
$$

Then

$$
f'(x)=
\frac{\operatorname{atanh}\sqrt{1-x}}
{2\ln2\sqrt{1-x}}.
$$

This is positive and decreasing, so $f$ is increasing and concave.

The proposed envelope satisfies

$$
g(f(x))=1-f(1-x).
$$

Consequently,

$$
g'(f(x))=\frac{f'(1-x)}{f'(x)},
$$

which is positive and increasing. Thus $g$ is increasing and convex.

### Proof for pure ensembles with any priors

Let the ensemble be

$$
\{(p,|u\rangle),(q,|v\rangle)\},
\qquad q=1-p.
$$

Define

$$
A=4pq,\qquad
B=A(1-|\langle u|v\rangle|^2).
$$

The determinant of the average state yields

$$
\chi=f(B).
$$

Perform the projective Helstrom measurement in the eigenbasis of

$$
p|u\rangle\langle u|-q|v\rangle\langle v|.
$$

In this basis the two weighted rank-one matrices have identical off-diagonal elements. Their diagonal-entry products consequently agree.

The two posterior odds are reciprocal, so both outcomes have the same absolute posterior bias, equal to

$$
\sqrt{1-A+B}.
$$

Therefore the measured mutual information is

$$
I=f(A)-f(A-B).
$$

Because $f$ is concave, its increment over any fixed interval of width $B$ decreases as the interval moves right. Since $A\le1$,

$$
\begin{aligned}
I
&=f(A)-f(A-B)\\
&\ge f(1)-f(1-B)\\
&=g(f(B))\\
&=g(\chi).
\end{aligned}
$$

Thus

$$
\boxed{I_{\rm acc}\ge g(\chi)}
$$

for arbitrary-prior binary pure-state ensembles.

Commuting mixed ensembles also satisfy the inequality, since $I_{\rm acc}=\chi\ge g(\chi)$.

---

## 7. Dynamics under the star Hamiltonian

### WS7-3.1: average suppression

The average purity is

$$
\mathbb E\operatorname{Tr}\rho_{0j}^2
=\frac{4+D/4}{D+1}.
$$

Hence

$$
\boxed{
\mathbb E[c_2]
\le\frac{15}{(D+1)\ln2}.
}
$$

The numerical prefactor is

$$
15/\ln2=21.64042561333445.
$$

The purity function is 4-Lipschitz. Standard spherical concentration gives a sufficient additive tail estimate.

This does not establish relative concentration on the scale $2^{-n}$.

The input must also be independent of the sampled frame. Taking

$$
\psi=U^\dagger|\mathrm{GHZ}\rangle
$$

immediately defeats any uniform-over-inputs suppression claim.

### WS7-3.2: exact period average

The score in the first frame is

$$
c_1(t)=h(|\cos2Jt|).
$$

Its period average has a closed form:

$$
\boxed{\overline c_1=2-\frac1{\ln2}.}
$$

Numerical quadrature agrees:

$$
0.5573049591109586.
$$

The equality follows by differentiating the standard beta integral for powers of cosine.

Linearity of expectation gives the second-frame bound for a fixed averaging interval.

This shows a separation from random frames. It does not show uniqueness of the dynamically selected factorization.

Indeed, the CZ-star transformation gives a shifted curve $h(|\sin2Jt|)$, with the same period average.

### WS7-3.3: forward versus reverse domain wall

The forward identity, also checked on the full diagonal for $n=2,\ldots,10$, is

$$
\boxed{
U_{\rm dw}H_{\rm star}U_{\rm dw}^\dagger
=J\sum_{j=1}^m Z_1\cdots Z_j.
}
$$

The inverse prefix relation gives

$$
x_0\oplus x_j=y_1\oplus\cdots\oplus y_j.
$$

The sender decouples, and the specified initial plus-product state is invariant under the permutation.

The reverse identity is

$$
U_{\rm dw}^\dagger H_{\rm star}U_{\rm dw}
=JZ_1+J\sum_{j=2}^mZ_0Z_{j-1}Z_j.
$$

At $n=3,Jt=\pi/4$, both receivers are perfectly correlated and $c_2^{\rm rev}=1$.

The initial state matters. Nulling fails for general product inputs: already at $n=2$, forward CNOT maps $|+0\rangle$ to a Bell state at time zero.
