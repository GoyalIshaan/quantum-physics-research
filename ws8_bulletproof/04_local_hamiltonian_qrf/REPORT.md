# WS8 · Worker 4 — Locality, reference frames and circuit depth

**Verdict.** A one-dimensional locality requirement rules out most graph changes in a fixed ordering. It cannot establish uniqueness. A path of CZ gates preserves bounded range while permitting perfect records in both descriptions. The same path gives strong dynamical separation for the specified star experiment. For brickwork, the earliest possible failure is depth two for Cliffords and depth one for general two-qubit gates.

## Conventions and proof boundary

There are $n=m+1$ sites on an open line, sender 0, with states $\psi,U\psi$ and Hamiltonians $H,UHU^\dagger$. We use pure inputs. The sender measurement is rank-one projective and may be optimized independently for each site. In bits,
$$
\chi_j=S(\rho_j)-\sum_a p_a S(\rho_{j|a}),\qquad
c=\frac{\sum_{j>0}\max\chi_j}{m\log_2 d}.
$$
Here $d$ denotes site dimension and $D$ denotes depth. Each $\chi_j\le H_0=S(\rho_0)$ by purity and data processing. A perfect record saturates that bound with $H_0>0$. Write $(m,m)$ for all sites perfect in both frames under this convention. The score sum reaches two only with maximal sender entropies. The literal Paper 4 qubit count also requires $H_0\ge 1/2$ bit. No floor is used for the mean. $M_{\rm Pauli}$ counts signed two-site Pauli checks with positive sender entropies. Its normalization by $m$ is a feasible score lower bound when balanced witnesses exist.

**Imported results.** For qubits with $m\ge2$, full recording is equivalent to a two-branch state
$$
 \sqrt p\,\bigotimes_i |a_i\rangle +e^{i\phi}\sqrt{1-p}\,\bigotimes_i |a_i^\perp\rangle,\qquad 0<p<1.
$$
We use [WS5a, setting and reduction](../../ws5_tradeoff_bound/ws5a_exact_records/REPORT.md). Briefly, recovery at equality for the two pure environment rays would make every other site uninformative if those rays were nonorthogonal. With orthogonal rays the site perfectly distinguishes them and hence gives a parity check. Two checks on different receivers require parallel sender axes by their commutator. The common checks give the displayed form. Conversely reading either column gives $h_2(p)$ bits. In particular, failure of balanced compatibility implies a strict finite-size score gap by compactness and continuity, including zero-probability outcomes. This supplies no numerical gap by itself.

The analytic derivations below use this reduction. Exact finite enumeration is identified separately. Floating-point tests check implementations and examples. They cannot prove an all-size statement. The project bounds quoted from WS5 and the [Astra audit](../../astra_audit/ASTRA_VERIFICATION_REPORT.md) are dependencies, not fresh independent proofs of those bounds.

## 1 · PROVED — Locality of graph frames

Use maximum **support diameter** $\max S-\min S$ as range, and cardinality as Pauli weight, over nonzero strings of the collected expansion. A nearest-neighbor interaction has range one. A family is spatially local if its range stays bounded as $n$ grows in the specified ordering. This allows finite increases in body order. It is stronger to demand exactly the original interaction form.

Write $N_i$ for open neighborhoods, $S_i=N_i\cup\{i\}$, $B_i=\{i,i+1\}$, $L=\max_{ij\in E}|i-j|$ (zero when empty), and $\Delta=\max_i|N_i|$. Conjugation fixes $Z_i$ and sends $X_i,Y_i$ to themselves times $Z_{N_i}$. More generally the binary Pauli labels change by $(x,z)\mapsto(x,z+A_Gx)$. This bijection prevents cancellation between different input strings. Taking the largest cardinality and largest diameter **separately** in the following lists gives the exact pair $(w,R)$.

| Input with nonzero listed terms | Supports after $U_G$ |
|---|---|
| TFIM, $J h\ne0$ | $B_i$ and $S_i$ |
| $XX+YY+\Delta_z ZZ$ on each bond, including Heisenberg | $D_i=B_i\cup(N_i\triangle N_{i+1})$, plus $B_i$ if $\Delta_z\ne0$ |
| Generic one-site fields and all nine couplings per bond | All preceding sets, singletons and $\{i\}\cup(N_i\triangle\{j\})$ for both orientations of $\lvert i-j\rvert=1$ |

Two transverse factors toggle the outside neighbors twice where neighborhoods overlap. They remain transverse at both endpoints. One transverse factor and one longitudinal factor toggle just the longitudinal endpoint in the neighborhood. These observations also give the rule for sparse coefficients, including a model with the one-site fields removed, by retaining only the actual terms.

**TFIM theorem for $n\ge2$.**
$$
 w=\max(2,1+\Delta),\qquad R=\max(1,\max_i\operatorname{diam} S_i),\qquad
 \max(1,L)\le R\le\max(1,2L).
$$
The lower cutoff of two in the weight formula matters for an empty graph. The diameter can include two neighbors on opposite sides. The path has $L=1$ and $(w,R)=(3,2)$ for $n\ge3$. Bounded bandwidth is necessary and sufficient, and forces $\Delta\le2L$. For the generic model with fields, the same necessity holds and $R\le 2L+1$. A depth-$D$ nearest-neighbor circuit of any gates similarly gives $R\le1+2D$ and $w\le 2+2D$ by expanding the initial interval by at most one site per side per layer.

**XXZ exception and exact family criterion.** Let $\bar L$ be the complement bandwidth. Complementation leaves every $D_i$ unchanged, so $R\le 1+2\min(L,\bar L)$. Conversely, for fixed $j$, the adjacency bits $A_{ij}$ are constant for $i<j-R$ and separately for $i>j+R$ by the adjacent differences in $D_i$. Every pair $i<j-R$ therefore has $A_{ij}=A_{0j}=A_{0,n-1}$, using symmetry in the second equality. If there are no such pairs the claim is automatic. Thus $\min(L,\bar L)\le R$. In particular the complete graph preserves XXZ, exchanging $XX$ and $YY$ on each bond. Its TFIM weight is $n$.

**How typical is exclusion?** Under uniform labelled graphs, for $0\le r<n$,
$$
 \Pr[L\le r]=2^{-(n-r-1)(n-r)/2}.
$$
Every forbidden edge must be absent. For XXZ the upper bound for $\Pr[R\le r]$ is twice this probability by complementation. Taking even $r=\lfloor n/2\rfloor$ proves linear-range growth with overwhelming probability. TFIM also has linear weight with high probability by the binomial degree of one vertex. Finite bandwidth suffices for local implementation, for example by routing each bounded-length edge with swaps and coloring overlapping intervals in boundedly many rounds. Path CZ takes two disjoint-gate layers when $n\ge3$, or one simultaneous commuting interaction pulse if overlaps are allowed.

**Local dressings.** $C U_G D_{\rm in}$ always has a full witness. Apply $D_{\rm in}^\dagger$ to the computational two-column state. CZ changes only its relative phase, then $C$ changes local bases. Output local rotations preserve each exact support subspace. Input rotations can alter which strings are present. The TFIM necessity above is for bare $U_G$. For example, Hadamards on every input turn TFIM into $XX$ bonds and $Z$ fields, which remain local even for the complete graph. For fixed input dressing and generic couplings with fields, local rotations are invertible on each input support, so generic coefficients stay generic.

| Eight sites, bare graph | TFIM $(w,R)$ | XXZ | Generic |
|---|---|---|---|
| Empty | (2,1) | (2,1) | (2,1) |
| Path | (3,2) | (4,3) | (4,3) |
| Star centered at 0 | (8,7) | (8,7) | (8,7) |
| Complete | (8,7) | (2,1) | (8,7) |

## 2 · PROVED — Dynamics under the star, viewed through path CZ

Choose $H_\star=JZ_0\sum_{j>0}Z_j$ and $|+\rangle^{\otimes n}$ in the original frame. The comparison uses $U_{\rm path}\psi(t)$, including the transformed initial state. This Hamiltonian commutes with the path CZ and is itself long-range. The experiment isolates state dependence and does not establish a result for TFIM dynamics.

Write $C=|\cos 2Jt|,\ S=|\sin 2Jt|,\ h(r)=h_2((1+r)/2)$. In frame one, measuring $Z_0$ gives pure conditional receiver states with overlap $C$. Hence $c_1=h(C)$ by the receiver entropy upper bound, with period average $2-1/\ln 2$ [WS7-3.2 in the audit](../../astra_audit/ASTRA_VERIFICATION_REPORT.md).

**Cluster-frame bound.** For $m\ge4$,
$$
  \boxed{c_2(t)\le 1/m\quad\text{for every }t.}
$$
Equality holds at zero. At $Jt=\pi/4$, $c_1=1$ and $c_2=0$ for $n\ge6$. At this peak $n=4,5$ each retain exactly one perfect receiver, site 3. For $n=4$ our all-time bound is the weaker $c_2\le(1+8/23)/3$.

**Derivation.** For $m\ge3$ each receiver is maximally mixed. The sender has only a $Y$ component of magnitude $a=SC^{m-1}$. The complete nonzero candidate entries of the sender-receiver correlation matrix $T_j$ are listed in absolute value.

| Receiver | $XZ$ | Other entry |
|---|---|---|
| $1$ | $C^m$ | $XY$ of size $SC^{m-2}$ |
| $2$ | $S^2 C^{m-2}$ | $YX$ of size $SC^{m-2}$ |
| $3\le j<m$ | $S^2 C^{m-2}$ | $YX$ of size $S^3 C^{m-4}$ |
| $m$ | $S^2 C^{m-2}$ | $XX$ of size $S^2 C^{m-3}$ |

To derive the table, use uniform amplitudes with phase $(-1)^{\sum b_i b_{i+1}}\exp(-iJt z_0\sum_{j>0}z_j)$, $z_i=(-1)^{b_i}$. In a Pauli expectation let $F$ be the sites flipped by $X,Y$. The path sign ratio is a constant sign times $\prod_{k\in\triangle_{i\in F} N_i}z_k$. Include an extra $z$ at each $Y,Z$ and the usual $i$ per $Y$. With only the receiver flipped an unpaired environment neighbor averages to zero. With the sender flipped, every unflipped receiver $k$ contributes $C$ in magnitude for an even remaining power of $z_k$, or $S$ and a factor proportional to $i z_0$ for an odd power, from averaging $\exp(\pm 2iJt z_0z_k)$. A flipped receiver has no star phase difference and needs even parity. The final $z_0$ average also needs even parity. This yields the entries above, including joint flips.

For any sender axis $u$ the two conditional Bloch lengths are $\|T_j^Tu\|/(1\pm a_y u_y)$ with probabilities $(1\pm a_y u_y)/2$, $|a_y|=a$. The entropy series gives $1-h(r)\le r^2$ (positive even-power coefficients summing to one). Thus $\chi_j\le\|T_j\|_{\rm op}^2/(1-a^2)$. Set $x=S^2,y=C^2$. Bounding every squared operator norm by the squared Frobenius norm gives for $m\ge4$
$$
 a^2+\sum_j\|T_j\|_{\rm op}^2
 \le y^m+3xy^{m-1}+(m+2)x^2 y^{m-2}+(m-2)x^3 y^{m-3}+(m-3)x^4 y^{m-4}\le 1.
$$
Before homogenizing with $x+y=1$, the Frobenius terms including $a^2$ sum to $xy^{m-1}+y^m+2xy^{m-2}+(m-1)x^2 y^{m-2}+x^2 y^{m-3}+(m-3)x^3 y^{m-4}$. The second inequality compares coefficients with $(x+y)^m$. For $m=3$ the corresponding polynomial is $1+2x^2y$, with $x^2y,xy^2\le4/27$. The endpoint claims follow directly from unit or vanishing correlations. Hence the original frame wins in time average for all sizes analyzed, even though the cluster frame starts with one record and the original with none.

## 3 · PROVED — Discrete QRF shifts and the wall

**Classification of the specified maps.** Work over $\mathbb Z_d$ for any integer $d\ge2$. Allow a pivot $r$, any shift coefficients $a_j$, a unit $\lambda$ modulo $d$ and any final slot permutation. Before the permutation the coordinates are
$$
 x_r'=\lambda x_r,\qquad x_j'=x_j+a_j x_r\quad(j\ne r).
$$
All such maps permit simultaneous full records for every $n\ge3$. This includes fan-out ($r=0,\lambda=a_j=1$) and these choices of swap convention.

* With the old reference omitted from the input coordinates, the finite relative-position change from reference 0 to 1 takes $(x_1,x_2,\ldots,x_n)$ to $(-x_1,x_2-x_1,\ldots,x_n-x_1)$. The first output slot now denotes the old reference. This is the discrete parity and translation analogue of [Giacomini, Castro-Ruiz and Brukner, Eq. (2)](https://arxiv.org/pdf/1712.07207). It uses $n$ free coordinates for $n+1$ labels.
* With $n$ explicit slots one may implement a literal swap after a shift, e.g. $(x_0,x_1,x_2,\ldots)\mapsto(x_1-x_0,-x_0,x_2-x_0,\ldots)$, or keep the exchanged spectator unshifted, giving $(x_1,-x_0,x_2-x_0,\ldots)$. Interchanging 0 and 1 gives the pivot-1 convention. These are specified reversible finite models. Eliminating one coordinate from $n$ independently variable coordinates would change dimension.

**Witness.** Let $\omega=e^{2\pi i/d}$ and $|\tilde s\rangle=d^{-1/2}\sum_y\omega^{sy}|y\rangle$. Choose
$$
 \psi=\sum_{s=0}^{d-1}\alpha_s |s\rangle_r\bigotimes_{j\ne r}|\tilde s\rangle_j,\qquad p_s=|\alpha_s|^2.
$$
A shift by $a_js$ multiplies the corresponding Fourier vector by $\omega^{-a_js^2}$. The only changes are the total phase $\omega^{-s^2\sum_{j\ne r} a_j}$ per branch, the pivot label $\lambda s$, and the slot permutation. The columns remain orthonormal at every slot, including whichever is called sender. Measuring that slot in its column basis gives pure orthogonal conditional states and $H(p)$ bits at every receiver. Consequently both $c$ values equal $H(p)/\log_2 d$. Uniform weights give one each. Unequal positive-entropy weights give $(m,m)$ with a smaller score, even with arbitrary phases. A nonmaximally mixed sender cannot have unit normalized score. For qubits with $p=.01$ the half-bit floor suppresses the count. The computational GHZ state itself fails for binary fan-out, which turns all target bits into zeros on both branches.

**What parity explains.** For the binary column convention $y=Mx$, the $X$ labels transform by $M$ and $Z$ labels by $M^{-T}$. Preservation of the all-$X$ even subgroup is equivalent to preserving the kernel of $\mathbf1^T$, i.e. $M^T\mathbf1=\mathbf1$ over $\mathbb F_2$. The all-$Z$ condition is $M\mathbf1=\mathbf1$. For fan-out, the first vector is $(n\bmod2,1,\ldots,1)^T$ and the second is $e_0$. But every $Z_0 X_j$ is fixed. This mixed choice of axes works for both parities. In fact fan-out is a star CZ conjugated by target Hadamards.

For the forward anchored wall $y_0=x_0,\ y_j=x_{j-1}+x_j$, the inverse is the prefix sum. Here $M^T\mathbf1=e_m$ and $M\mathbf1=e_0$. The changes $X_i\mapsto X_iX_{i+1}$ for $i<m$ and $Z_j\mapsto Z_0\cdots Z_j$ produce overlapping bonds and strings. The wall's exclusion requires a separate argument beyond these two failed parity tests. Specifically, [WS5a](../../ws5_tradeoff_bound/ws5a_exact_records/REPORT.md) proves the sharp arbitrary-axis pure-state record bound $K=m+\lfloor m/2\rfloor+1<2m$ for $n\ge5$. [WS5b](../../ws5_tradeoff_bound/ws5b_continuous_bound/REPORT.md) gives
$$
 K/m\le \max_\psi(c_1+c_2)<2-0.065\lfloor n/5\rfloor/m\le1.991875 .
$$
For clarity, the all-size wall bounds here are imported. The Pauli implementation reproduces $K$ through $n=8$ and full recording at $n=3,4$. Reversing the map interchanges the optimizations. Locality is directional for a fixed Hamiltonian. The forward wall maps $Z_iZ_{i+1}$ to $Z_{i+1}$ and fixes $X_m$, so bare TFIM remains local, whereas a generic $Z_m$ field acquires full support. Fan-out sends $X_0$ to $X_0\cdots X_m$, destroying TFIM locality. A pivot with only a bounded number of nearby shifted targets need not do this.

## 4 · PROVED — Exactly what depth one permits

Call two product rays **opposite** when their factors are orthogonal on every site. On two sites let $J=(Y\otimes Y)K$ be spin flip with computational conjugation $K$. In a $J$-real orthonormal basis (the magic basis), write the gate as $V$, and put
$$
 M_V=V^T V,\qquad
 \mathcal B(V)=\{|\lambda_i+\lambda_j|/2:i<j\},
$$
where the four eigenvalues include multiplicities. Equivalently compute the spectrum of $(Y\otimes Y)V_{\rm comp}^T(Y\otimes Y)V_{\rm comp}$. A global phase is immaterial.

**Gate lemma.** A gate sends some opposite input pair to an opposite output pair iff $M_V$ has a repeated eigenvalue. Indeed a normalized ray $v$ is product iff $v^T v=0$ in the magic basis, since the spin-flip overlap is twice the absolute two-by-two amplitude determinant in modulus. Its opposite is $\bar v$. Requiring $V\bar v\propto\overline{Vv}$ makes $\bar v$ an eigenvector of $M_V$, and conversely. In that case $(Vv)^T Vv=0$ as well, since $M_V$ is symmetric. The real and imaginary parts of this symmetric unitary are commuting real symmetric matrices. Thus the eigenspaces have real bases. A simple eigenline contains no null vector, whereas two real orthonormal eigenvectors $a,b$ with the same eigenvalue give $(a+ib)/\sqrt2$.

**At least three blocks** (each unmatched site is one block, in particular the standard layer at $n\ge5$). Full recording in both frames is possible iff *every* pair gate passes the lemma. To see necessity, reduce to two blocks, tracing a third. The support is the span of two correlated orthogonal block products and has exactly two product rays across that cut, by Schmidt rank. Both output columns must therefore be the images of the input columns up to relabelling. Each pair passes the test. Sufficiency follows by assembling the local pairs with the same branch label, for arbitrary weights and phases.

**Two pair blocks, $n=4$.** Balanced compatibility is equivalent to
$$
                  \mathcal B(V_1)\cap\mathcal B(V_2)\ne\varnothing.
$$
An opposite pair spans a $J$-invariant complex plane. For that plane $T$ to be carried to another such plane is equivalent to invariance under $M_V$, since $T=\bar T$ and $V^\dagger\bar V=M_V^\dagger$. Thus it has a real orthonormal eigenbasis $a,b$ with eigenvalues $e^{i\theta_i},e^{i\theta_j}$. Indeed the real and imaginary parts restrict to commuting real symmetric operators. The real output basis is $e^{-i\theta_i/2}Va,e^{-i\theta_j/2}Vb$. In the opposite bases formed with $\pm i$, the logical two-by-two gate has squared entry magnitudes $\cos^2((\theta_i-\theta_j)/4)$ and its complement. Their absolute difference is precisely the listed value in $\mathcal B$.

The two-block coefficient matrix of a balanced state is a diagonal unitary divided by $\sqrt2$ in suitable opposite bases. After gates it is $T_1\operatorname{diag}(1,e^{i\phi})T_2^T/\sqrt2$ with logical matrices $T_k$. It must be diagonal up to swaps. Vanishing of one off-diagonal requires the two summands to have equal magnitudes, equivalently the same squared mixing probabilities after allowing swaps. Choosing $\phi$ for cancellation suffices by unitarity. This proves the intersection test. Unequal weights have unique Schmidt rays and require both gates to pass the repeated-eigenvalue test. With one pair and one singleton ($n=3$), any invariant plane works for balanced weights because the singleton basis can absorb the entire logical rotation. For unequal weights the gate lemma again applies.

**Counterexample.** Take a gate diagonal in the magic basis with phases $0,\pi/4,\pi/2,3\pi/4$ on sites 0 and 1 and identity elsewhere. Its four squared phases are distinct. At $n=4$ its largest mixing imbalance is $1/\sqrt2$ while identity requires 1. At $n\ge5$ apply the three-block result. Thus the unrestricted depth-one assertion fails for every $n\ge4$. In fact independent Haar pair gates fail almost surely. Degeneracy is a proper analytic discriminant condition. At four sites, equality between any two mixing imbalances also has measure zero. On the simple-spectrum locus one eigenphase can be varied locally by right multiplication by a phase on its real eigenline, so a given pair's imbalance has no atom. There are only finitely many pairs.

**Clifford contrast.** Up to local Cliffords every two-site Clifford is $I$, SWAP, CZ or SWAP CZ. Our exact finite verification generates all 720 unsigned symplectic actions (the count is $15\cdot8\cdot3\cdot2$ by ordered symplectic bases). The four disjoint local double cosets have sizes $36,36,324,324$. Pauli signs only add local corrections. Each representative carries the computational opposite pair to an opposite pair. Consequently every Clifford layer has balanced Pauli witnesses and admits arbitrary weights. This test includes gates acting solely among receivers.

## 5 · PROVED — Exact onset and classification at Clifford depth two

Layers act first on $(0,1),(2,3),\ldots$, then on $(1,2),(3,4),\ldots$. Regard unmatched sites as singleton blocks. The following criterion applies to **arbitrary qubit recording axes** for these Clifford circuits.

1. Strip outer local gates. Move the first layer's SWAPs to its input and the second layer's to its output. Outer permutations preserve full recording because each GHZ column is locally distinguishable everywhere. This reduction is for full recording only, since individual partial counts can depend on sender placement.
2. Mark a bond active if its representative contains CZ. At an interior site with two active incident bonds, call it a **conflict** when their middle-layer control axes differ up to sign. Equivalently the intervening single-qubit Clifford sends $Z$ to $X$ or $Y$ up to sign. All other sites have conflict bit zero. One can reduce the intervening gates to identity or a Hadamard at each conflict. Rotations preserving the unoriented $Z$ axis commute through CZ up to local Paulis, and left and right such rotations reduce any mismatched Clifford to $H$. With a missing bond the extra local gate can be absorbed on the free side.
3. For $n\ge6$, full recording is possible **iff no two adjacent sites are conflicts**. For $n=5$ the same rule holds with one additional success, the conflict string $111$. At $n\le4$ every depth-two Clifford succeeds. Every success admits a balanced Pauli witness.

### Proof

At the middle cut the state has two decompositions into two orthogonal columns over blocks. Call the partitions $P$ (first layer) and $Q$ (last layer). Each column factors across its own blocks, with orthogonal alternatives on each block. Use the middle coordinates just after the first layer.

**Alignment for $n\ge6$.** The first and last $Q$ blocks touch disjoint sets of $P$ blocks, leaving a whole $P$ block untouched. For example at six sites they are 0 and 5 and miss $(2,3)$. Read the two $Q$ labels. Their outcomes always agree. Tracing out the untouched $P$ block removes interference between $P$ columns, and within each such column the two readings are independent. They must therefore be deterministic and equal on each $P$ column, with opposite values across columns because both $Q$ outcomes occur. Projecting on the first $Q$ label now extracts the very same branch in both decompositions. Each common branch factors across both partitions, hence over individual sites. Indeed the two sites of any $P$ pair lie in different $Q$ blocks, so their pure pair state is a product.

**Local constraint.** On an active bond, apply CZ to opposite product inputs. A product output requires at least one input to be a $Z$ eigenray, since the output amplitude determinant is $-2a_0a_1b_0b_1$. That endpoint stays a pair of opposite $Z$ rays. The other endpoint gives opposite middle rays only if it too uses $Z$, since $\langle b|Z|b^\perp\rangle=0$ requires a $Z$ eigenbasis. The same argument applies backwards at a last-layer bond. Thus a conflict site cannot have opposite middle rays, and two such sites cannot share an active bond. Adjacent conflicts necessarily share one.

Conversely if conflicts are isolated, use opposite $Z$ rays on the ordinary sites and the *same* $Y$ ray on each conflict site in both middle branches. Each conflict has a $Z$ neighbor on each incident gate. Pull back through layer one or push forward through layer two. In either direction the differing neighbor bit flips the transverse ray into its opposite on one branch ($H$ preserves the $Y$ axis up to sign). Every outer site now carries opposite rays. This works with arbitrary positive weights. It also proves that two active gates alone can never suffice to obstruct full recording.

**The five-site boundary.** Here $P=01|23|4$ and $Q=0|12|34$. Jointly measure the $P$ label on 4 and the $Q$ label on 0. If they agree up to relabelling, the preceding alignment proof applies. Otherwise all four joint probabilities are positive. To see this, a zero cell would make the corresponding $P$ branch deterministic on 0, so its 01 pair is product. For CZ on opposite inputs (or identity) product in one branch implies product in both. The unconditional site-0 density matrix is diagonal in the $Q$ basis and the first row is already diagonal. Thus the second pure row is diagonal too. Positive marginals force a permutation.

With all four cells present, project on row $s$ and column $t$. On sites 1,2,3 the result factors both as $1|23$ and $12|3$. Its site-2 ray depends only on $s$ by $P$, and only on $t$ by $Q$, so it is common to all four cells. The $P$ pair 23 must therefore use an active bond and carry opposite $Z$ rays at 3. Likewise the $Q$ pair 12 uses an active bond and carries opposite rays on its CZ axis at 1.

At site 3 the other bond 34 must be active and misaligned. Indeed, conditional on either $Q$ column, measuring 3 in the $P$ bond axis predicts the $P$ row on 4, with both outcomes present. Thus 34 is entangled. If its CZ axis on 3 were aligned, projection onto a fixed $Z$ value there would leave at 4 the two orthogonal outer rays of the two $Q$ columns acted on by the same $Z$ power. Yet that fixed value determines the *same* row ray on 4 for either column. This is impossible. Interchanging left and right and $P,Q$ gives the same necessity at 1. So unaligned labels require conflicts at 1 and 3. If adjacent conflicts also occur, all three bits must be one.

For $111$, take the canonical unitary
$$
 U=(CZ_{12}CZ_{34})(H_1H_2H_3)(CZ_{01}CZ_{23}).
$$
Use input axes $XYYZX$, and take the equal plus superposition of the two opposite columns, with $X,Y$ eigenvectors $(1,\pm1)/\sqrt2,(1,\pm i)/\sqrt2$ and standard $Z$ basis. Direct multiplication gives only two complementary strings of equal magnitude in output axes $YZYYY$, as checked in the script. This proves sufficiency for the exception. At $n=3,4$ all canonical patterns pass exhaustive Pauli checking (5 and 13 cases respectively). For $n=2$ the single pair lemma for Cliffords suffices. The separate four-qubit audit enumeration also covers *all* depths.

### Minimal counterexample and exact frequencies

Take
$$
 U_{\rm bad}=CZ_{12}(H_1H_2)(CZ_{01}CZ_{23})
$$
and leave sites $4,\ldots,n-1$ untouched. The Hadamards are absorbed into the second-layer two-site gate. The first two interior sites conflict, the third does not. For every $n\ge5$ this forbids even unequal-weight full recording and gives a strict continuous gap. It uses the minimum three active bonds and the minimum five sites at this depth. A direct shorter proof traces out the untouched site 4. The perfect output readings on 0 and 3 are independent within either input column and must agree. Thus both edge pairs become products after layer one, with opposite $Z$ rays at 0 and 3. Conditioning on 0 isolates a column. To produce opposite product outputs on 1 and 2 the second CZ needs one opposite $Z$ pair at its input, impossible after the two Hadamards by the local constraint.

The exact count sum here is $2m-1$, even allowing arbitrary axes. For a lower witness use the opposite columns on axes $ZXZZX\ldots X$ with equal weights. The output loses only site 1, all other sites still carry opposite states. Thus $2-1/m\le\max(c_1+c_2)<2$. A strict gap need not be uniform for a localized obstruction.

For independent uniform two-qubit Cliffords, a bond is active with probability $9/10$. Conditional on active bonds the mismatches on eligible sites are independent with probability $2/3$, since uniform local factors before and after the double-coset representative give its uniform distribution (equal stabilizer multiplicities). Summing these probabilities yields the exact failure rates below. Disjoint triples of bonds have independent probability $(9/10)^3(2/3)^2=0.324$ of two consecutive conflicts. For $n\ge6$, the full-success probability is at most $0.676^{\lfloor(n-1)/3\rfloor}$. This is a statement about exact saturation.

| $n$ | Canonical patterns | Exact failure probability |
|---|---:|---:|
| 3 | 5 | 0 |
| 4 | 13 | 0 |
| 5 | 34 | 0.2592 |
| 6 | 89 | 0.5832 |
| 7 | 233 | 0.677808 |

**Further consequence for independent Haar gates at depth two, $n\ge5$.** Almost surely full recording fails. Here is a finite-candidate proof. In the real eigenbasis of $M_V$, write the first ray as $v$ with coordinates $v_k$. To have opposite product inputs and two product outputs (which need not be opposite) requires and suffices that
$$
 \sum v_k^2=\sum\lambda_k v_k^2=\sum\bar\lambda_k v_k^2=0 .
$$
These are the product tests for $v,Vv,V\bar v$. For distinct eigenvalues any three columns of the coefficient matrix are independent by multiplying by $\lambda_k$ and using Vandermonde. Thus the squared coordinates span one line with no zero entry. Square roots modulo overall scale give exactly eight rays. In an aligned solution the first gates 01 and 23 must each realize such a pair. Conditional on this layer, the independent 12 gate has at most 64 inputs to test. Each maps to a product with probability zero by lower dimension of product rays.

Alignment for $n\ge6$ was independent of gate type. At $n=5$ the joint endpoint outcomes still have positive marginals. If their support consists of just two cells they are aligned. Otherwise the occupied cells connect both rows and both columns, and the double projection argument still forces the two $P$ branches on 23 to be products with the same ray at 2. This has probability zero for a Haar gate. Opposite input rays require four real parameters, the output pair with a common first factor requires four (the common ray and one ray at the other site), and unitaries between specified ordered ray pairs have six more parameters (two phases and $U(2)$ on the complement). Smooth local orthonormal completions thus give at most 14 dimensions in $U(4)$ of dimension 16. No Clifford assumption is needed for this last exclusion.

## 6 · NUMERICALLY OBSERVED — Independent brickwork study

Each cell uses 100 independent circuits with gates uniform on the 720 unsigned two-site Clifford actions, and a separate 16 circuits with independent Haar $U(4)$ gates. For the former, each integer optimum is exact. Means and hit rates are finite samples. For the latter the entries are achieved sums, with sample standard deviation in parentheses. The two ensembles differ. These are not two solvers applied to the same draws.

| $n$ | $D$ | Mean $M_{\rm Pauli}$ | Full hits / 100 | Mean feasible Haar-gate sum (SD) |
|---:|---:|---:|---:|---:|
|4|1|6.00|100|1.9981 (0.0023)|
|4|2|6.00|100|1.9595 (0.0176)|
|4|3|6.00|100|1.9264 (0.0250)|
|4|4|6.00|100|1.9249 (0.0156)|
|5|1|8.00|100|1.9107 (0.0446)|
|5|2|7.79|79|1.8565 (0.0462)|
|5|3|7.72|73|1.7758 (0.0626)|
|5|4|7.66|66|1.7285 (0.0446)|
|6|1|10.00|100|1.8632 (0.0564)|
|6|2|9.41|41|1.8244 (0.0384)|
|6|3|9.25|33|1.6601 (0.0430)|
|6|4|9.13|24|1.5548 (0.0504)|
|7|1|12.00|100|1.8911 (0.0300)|
|7|2|11.17|37|1.8050 (0.0342)|
|7|3|10.64|11|1.6121 (0.0667)|
|7|4|10.30|8|1.4956 (0.0433)|

The earlier $10,9.480,9.040$ used a different gate mixer and sample. The new $n=6$ depth-two hit rate of 41% is close to its exact 41.68% success probability. Neither sample establishes monotonicity of the global continuous optimum.

**Exact solver.** For every pair of sender Paulis enumerate zero or one signed-axis check per receiver, ignoring signs while constructing the binary span. Require cross-commutation and exclude all nonidentity sender singletons from both frames from the joint span. Anticommutation or a forced singleton makes simultaneous positive-entropy checks impossible. Conversely one can choose consistent signs using independent generators. For nonempty lists in both frames only each selected sender axis can commute with its own checks. If the span has rank $n$, both sender marginals are mixed because neither singleton belongs to it. At rank $n-1$, any surviving commuting sender singles restrict to at most two nonidentity logical Paulis. Choose a logical Bloch vector perpendicular to both. At lower rank the same conclusion follows by extending to a stabilizer state avoiding both singleton classes. In a $2k$-dimensional logical symplectic space a uniform Lagrangian contains a specified nonzero point with probability $(2^k-1)/(4^k-1)=1/(2^k+1)$ by incidence counting. A union bound for two points is less than one. This proves balanced sufficiency throughout. The search prunes incompatible options, forced singletons and branches unable to beat the current sum. Every solved instance asserts an optimum above $m$, so omitting an empty frame cannot change it. Full-hit classification does not extrapolate partial Pauli counts to unrestricted axes.

**Continuous solver.** The state vector and $2m$ independent real sender vectors are normalized during optimization. Six starts alternate perturbed random local GHZ seeds between frames, with principal correlation axes for initialization. L-BFGS-B uses analytic derivatives of $-\mathrm{Tr}\,A\log_2(A/\mathrm{Tr}\,A)$ for unnormalized conditional matrices, a $10^{-15}$ log cutoff, and at most 180 iterations per start. Each cell has a directional finite-difference check. Every final candidate is rescored by independent eigenbasis projection and entropy evaluation. Of 256 retained candidates, 88 hit the iteration limit. All are feasible within numerical tolerance. Optimization errors can lower reported values. No confidence interval for the true optimum follows from the sample SD.

## 7 · Unified phase table

**PROVED or imported as identified above.** Locality means for the whole generic nearest-neighbor family in a fixed ordering, with special Hamiltonians noted. The score column refers to the maximum over inputs for the specified change. A class containing identity or any full witness has no universal ceiling below two.

| Change | Preserves bounded 1D range? | Full recording with balanced weights? | Score ceiling or exact statement |
|---|---|---|---|
| Local product unitary | Yes, exact supports | Always | 2 attained |
| Fan-out and all-target swap-shift | No, pivot shift operator spreads globally | Always, Fourier witness | 2 attained |
| Path CZ / bounded-bandwidth CZ | Yes, may increase body order | Always | 2 attained, with star-trajectory bound in §2 |
| Generic labelled graph CZ | Typically no for TFIM, XXZ and generic couplings | Always | 2 attained |
| Depth 1 Clifford | Yes | Always | 2 attained |
| Depth 1 arbitrary gates | Yes | §4 test, almost surely fails for Haar pairs at $n\ge4$ | Strictly below 2 on failure, class ceiling 2 |
| Depth 2 | Yes | Clifford criterion §5, Haar pairs almost surely fail at $n\ge5$ | Strict on failure, class ceiling 2 |
| Depth 3 or any fixed larger depth | Yes | Both behaviors at $n\ge5$ by identity padding | 2 for the class, no general numerical gap here |
| Polynomial depth | No guarantee, can implement the wall or fan-out | Both behaviors | 2 for the class, distribution matters |
| Forward domain wall | Generic no, TFIM yes | Yes for $n\le4$, no for $n\ge5$ | WS5b upper bound in §3 for $n\ge5$ |
| Global Haar $U(2^n)$ | Almost surely no for fixed nonscalar $H$ | Almost surely no at $n\ge4$ | $1+(2\log_2 n+O(1))/m$ upper bound with probability $1-2^{-\Omega(n^2)}$ per Astra §2 |

For the global Haar locality entry, the coefficient of $Z^{\otimes n}$ is a real analytic function which is nonzero for a unitary aligning the top and bottom spectral halves of any nonscalar $H$ with the two sign eigenspaces. Its zero set is Haar null. For the exact full-record entry the qubit GHZ family, including variable weights, has real dimension at most $2n+2$ (axes plus phase and weight). In projective dimension $2^{n+1}-2$, twice that dimension is strictly smaller for $n\ge4$. Mapping one specified ray to another imposes $2^{n+1}-2$ real conditions on $U$. Taking the union via smooth parameterizations therefore gives a Haar-null image. This finite-size argument is distinct from the imported asymptotic score theorem. No approximation by global Haar is assumed for finite-depth circuits.

## 8 · Relationship to earlier work

* [Carroll and Singh, Quantum Mereology](https://arxiv.org/abs/2005.12938) select decompositions using dynamical robustness and predictability. The support calculation here is a Hamiltonian filter. A pair of surviving decompositions may share perfect GHZ witnesses, while their time-dependent scores can differ for a specified preparation.
* [Riedel, Classical Branch Structure from Spatial Redundancy](https://arxiv.org/pdf/1608.05377) fixes spatial structure and studies compatibility of recorded observables under record-overlap conditions, including pair-covering. In §5 the two endpoint readings agree within each product column because an untouched block destroys interference. This is a concrete use of spatial separation. Graph witnesses can carry the very same branch label in two tensor descriptions. Uniqueness of a branch decomposition does not by itself pick unique tensor factors.
* [Le, Mironowicz and Horodecki, Blurred quantum Darwinism across quantum reference frames](https://arxiv.org/pdf/2006.06364) study when frame changes preserve or alter objective information, including distinguishability of shifted conditional states. The finite Fourier construction is existential and uses freely chosen local bases. It does not establish invariance of arbitrary observers' position records, or a spectrum broadcast structure for the coherent global pure state. The computational fan-out example shows how a particular record can vanish.

## 9 · DISPROVED and CONJECTURED

**DISPROVED.** These proposed universal statements have explicit counterexamples.

| False statement | Counterexample |
|---|---|
| The largest edge equals the TFIM interaction diameter | The path has edge length one and diameter two in its transformed fields |
| Dense graphs always delocalize XXZ | The complete graph preserves XXZ |
| Locality alone selects a unique factorization | Path CZ and identity both preserve bounded range and permit a common witness |
| Fan-out always preserves all-$X$ parity | Even $n$ gives an even pivot column |
| Nonuniform weights give $c_1=c_2=1$ | Binary weights $.99,.01$ give about $.0808$ bits per receiver |
| All depth-one unitaries allow full records | The simple-spectrum magic-basis gate in §4 with spectators |
| All depth-two Cliffords forbid full records | The path CZ or the $111$ five-site circuit |

**CONJECTURED / open.** The observed downward trend of the Haar-gate feasible means may persist for global optima at fixed size under the same ensemble. The data do not prove this. A size-independent deficit for typical fixed-depth circuits would require quantitative stability beyond the exact obstruction. No claim of priority or universal dynamical uniqueness is made.

## 10 · Reproduction

Run from this directory with assertions enabled. Tested with Python 3.14.3, NumPy 2.3.5 and SciPy 1.17.0. Each local script contains an explicit debug assertion. The runs write only the two CSVs and witness archive here. The final command reruns the pre-existing read-only audit enumeration.

~~~sh
python3 -B locality.py
python3 -B qrf.py
python3 -B clifford.py
python3 -B continuous.py
python3 -B depth_checks.py
python3 -B ../../astra_audit/replicate_n4_exhaustive_clifford.py
~~~

* [locality.py](locality.py) checks all graphs on 2–6 sites, direct signed matrix conjugations on all graphs through 4 and a subset at 5, dressed witnesses, coefficient bounds and 65 times per size at $n=4,\ldots,9$ against full reduced matrices.
* [qrf.py](qrf.py) checks binary forward and inverse transformations through 16 sites, six shift and swap conventions with three distributions, $2\le d\le8,\ 3\le n\le8,\ d^n\le5000$.
* [clifford.py](clifford.py) verifies symplectic action against matrices on generators, class sizes, all canonical patterns through 7, structured cases and [1,600 exact samples](clifford.csv). The separate audit rerun counted 6,092,800 weighted four-qubit decompositions, minimum six compatible unsigned GHZ stabilizer spaces, zero failures.
* [continuous.py](continuous.py) generates [256 optimized samples](haar.csv) and [saved state and axis parameters](witnesses.npz). NumPy seeds are lists of the ensemble tag (80104 Haar, 80105 Clifford), $n,D$, and zero-based sample number. QR phase adjustment produces Haar pair gates. Optimizer trajectories may vary with numerical libraries.
* [depth_checks.py](depth_checks.py) verifies magic-basis planes, Haar finite candidates, exceptional and minimal witnesses, and regenerates all Haar-gate circuits from their seeds to recheck the archived continuous values. It prints the comparison table from the two CSVs. Run this alone for a quick check of the saved results.
