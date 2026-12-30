# The two-frame Pareto frontier

**Answer.** Two half-clear worlds are asymptotically impossible for both ensembles. The limiting symmetric Holevo optimum is **0.1887218755 bits for Haar** and **0.3475898814 bits for uniform Cliffords**. For **exact Pauli checks** on uniform Cliffords the limiting symmetric fraction is **zero**. These are three different optimization problems. At the sizes tested the optima can be much larger.

## PROVED — statements and scope

Here “proved” means a mathematical argument given below, pending independent review. No optimization output is used as a proof. All logarithms in entropies are base two. Put $m=n-1$, $D=2^n$, $\rho^{(1)}=\rho$, $\rho^{(2)}=U\rho U^\dagger$. Use the raw score, with no entropy floor or division by sender entropy,

$$
c_l=\frac1m\sum_{j=1}^m C(\rho^{(l)}_{0j}),\qquad
C(R)=\max_{P_\pm}\left[S(R_j)-\sum_a w_a S(R_{j|a})\right].
$$

The sender uses a binary rank-one projective measurement, optimized separately for each receiver. Zero-weight terms are zero. The same limiting results hold for one common sender axis per frame, since the upper bounds allow individual axes and the witnesses use common axes.

Define $F(s)=1-h_2((1+s)/2)$ for $-1\le s\le1$, and

$$
G(s)=
\begin{cases}
s-F(s),&0\le s\le1/3,\\
F(s)+(1-s)/2-2F((1-s)/2),&1/3\le s\le1.
\end{cases}
$$

**Theorem.** For either pure inputs or arbitrary density matrices, the attainable set converges in probability in Hausdorff distance to

$$
\mathcal R_H=\bigcup_{0\le p\le1}[0,H(p)]\times[0,H(1-p)],
\qquad
H=F\ \text{for Haar},\qquad H=G\ \text{for uniform Clifford}.
$$

Its undominated boundary is exactly $(H(p),H(1-p))$. Equivalently $H^{-1}(c_1)+H^{-1}(c_2)\le1+o(1)$ uniformly over inputs with high probability. The maximum of the smaller coordinate converges to $H(1/2)$, also in expectation by boundedness. This statement concerns the limiting region and its frontier. It gives no sharp finite-size error bar.

![Limiting frontiers and symmetric finite-size searches](frontiers.svg)

| $p$ | Haar $c_1$ | Haar $c_2$ | Clifford $c_1$ | Clifford $c_2$ |
|---:|---:|---:|---:|---:|
| 0 | 0 | 1 | 0 | 1 |
| .10 | .00723 | .71360 | .09277 | .75999 |
| .25 | .04557 | .45644 | .20443 | .55883 |
| .50 | .18872 | .18872 | .34759 | .34759 |

Exchange coordinates for $1-p$. The larger Clifford value is possible because a frame-specific record can simultaneously fix the **other sender's outcome**. This raises the information carried by the diluted record. In Haar geometry, biasing the other sender costs additional state weight.

### 1. A receiver projection that works for every state

This step handles heterogeneous partial correlations. Fix a trace-norm tolerance $\epsilon>0$. Partition the compact set of two-qubit states into $L=L(\epsilon)$ cells of diameter at most $\epsilon$. In each frame group sites by the cell of their actual sender–receiver marginal. Discard groups of fewer than $\epsilon m/L$ sites, losing at most $\epsilon$ in score. For each retained group $I$ and Pauli $\sigma=X,Y,Z$ set

$$
M_{I,\sigma}=|I|^{-1}\sum_{j\in I}\sigma_j,\qquad
W=\sum_{I,\sigma}M_{I,\sigma}^2,\qquad P=\mathbf1_{(\eta,\infty)}(W)
$$

with $\eta>0$ fixed for now. All act trivially on the sender. Distinct one-site Paulis are trace orthogonal. Thus

$$
\operatorname{rank}P/D\le \operatorname{Tr}(W)/(D\eta)
 =\eta^{-1}\sum_I 3/|I|=O_{\epsilon,\eta}(1/m).
$$

Although states may depend on $U$, each frame has at most $L^m$ possible projections in its own coordinates. This finite family is fixed before drawing $U$.

Write $p=\operatorname{Tr}(P\rho)$ in this frame, $u=1-p$, and let $N$ be the subnormalized sender marginal of $(1-P)\rho(1-P)$. The sender cross terms vanish upon tracing out the environment because $P$ is receiver-only. The average two-qubit marginal in a retained group differs by $O(\sqrt\eta)$ in trace norm from

$$
R_I=p\,T_I+N\otimes I_2/2, \tag{1}
$$

where $T_I$ averages the two-qubit marginals of $P\rho P/p$ over that group (arbitrary if $p=0$). Indeed $\|M(1-P)\|\le\sqrt\eta$ since $M^2\le W$. For every sender Pauli or identity $A$, $\|AM-PAMP\|\le2\sqrt\eta$. These bounds control all 12 receiver-containing Pauli coefficients, and the remaining coefficients agree exactly. Every actual marginal in the group is within $\epsilon$ of its average. The score $C$ is uniformly continuous by the entropy formula for a measured classical–quantum state and compactness of the axis set. Consequently any common upper bound on (1) applies to $c$ up to $\epsilon+o_{\epsilon,\eta\to0}(1)$. We take the large-$n$ limit first for fixed tolerances. There is no assumption of typicality of the input or uniformity of its site scores.

### 2. Exact scalar inequalities for a diluted record

Let $b$ be the signed difference of the two measurement weights from $N$ and $d$ the corresponding difference from $pT_I$. Thus $|b|\le u$, $|d|\le p$. The total weights are $w_\pm=(1\pm(b+d))/2$, and the signal weights are $s_\pm=(p\pm d)/2$.

For these weights, $\chi$ is convex in the two signal conditional states by joint convexity of relative entropy applied to $\sum_a w_a D(\rho_a\|\bar\rho)$. A maximum occurs at pure signal conditionals. Their conditional entropies after dilution are then fixed, and antipodal Bloch vectors maximize the average entropy. This gives the exact scalar upper bound

$$
J(p,b,d)=\sum_\pm w_\pm F(s_\pm/w_\pm)-F(d).
$$

Equivalently it is the mutual information of the classical joint table

$$
\begin{pmatrix}a&c\\ e&f\end{pmatrix}
=\tfrac14\begin{pmatrix}1+p+b+2d&u+b\\u-b&1+p-b-2d\end{pmatrix}.
$$

All formulas at singular endpoints use continuity. Holding off-diagonals fixed, the derivative with respect to $a$ with $a+f$ fixed has the sign of
$(a-f)(ce-af)$, by differentiating to obtain the log of $a(f+c)(f+e)/[f(a+c)(a+e)]$. Here $a\ge c,f\ge e$. Moving toward equal diagonals preserves $af\ge ce$ since the product increases. Hence the best legal $d$ is $-b/2$ clipped to $[-p,p]$. Even allowing equal diagonals outside this interval gives the upper bound

$$
J\le B(p,b)= F(p)+\frac u2 F(b/u)-2F(b/2). \tag{2}
$$

**Free choice of bias.** At fixed $p,d$, the table is a binary channel with fixed receiver marginal (column sums independent of $b$). Mutual information is convex in a channel for fixed input, here reading the columns as input. Thus one of $b=\pm u$ maximizes it. Relabel to $b=u$ and use $d=-\min(p,u/2)$. Substitution gives exactly $G(p)$ above. It is strictly increasing. On the first interval $F'(p)=\operatorname{atanh}(p)/\ln2\le1/2$, and on the second $G'=F'(p)-1/2+F'(u/2)>0$ in the interior.

**Bias with a weight budget.** For $0\le t\le u$ we claim

$$
|b|\le 2\sqrt{t(u-t)}\quad\Longrightarrow\quad J\le F(p+t). \tag{3}
$$

Let $t_0=(u-\sqrt{u^2-b^2})/2\le t$, $Q=u-t_0$ and $x=\sqrt{t_0/Q}$. We can take $b\ge0$ in (2). Then $0\le x\le1$, $p=1-Q(1+x^2)$ and $b=2Qx$. At fixed $Q$, the derivative of $(\ln2) B$ in $x$, divided by $Q$, is

$$
D(Q,x)=(1+x)\ln(1+x)-(1-x)\ln(1-x)
-x\ln(2/Q-1-x^2)-2\operatorname{atanh}(Qx).
$$

For $0<Q\le1$, $0<x<1$ this expression increases weakly in $Q$, since

$$
\partial_Q D=2x\left(\frac1{Q(2-Q(1+x^2))}-\frac1{1-Q^2x^2}\right)\ge0
$$

by $(1-Q)^2\ge0$. The scalar expression extends to $Q=1$ where $D(1,x)=0$. Therefore $B$ cannot increase from $x=0$, where it is $F(1-Q)=F(p+t_0)$. This proves (3), including the endpoints by continuity. This inequality accounts for unequal priors, arbitrary mixed signal states and arbitrary sender axes.

### 3. Haar geometry and the cost of the two sender biases

Use frame-one coordinates. Let $P$ be the first projection, $Q=U^\dagger Q_0U$ the second. Here $Q$ denotes a projection, independent of the scalar notation in §2. Let $A$ and $B=U^\dagger B_0U$ be arbitrary sender Pauli directions (traceless Hermitian involutions). Then $[P,A]=[Q,B]=0$. We need more than $\|PQ\|=o(1)$, because a superposition with the unused part of the Hilbert space could bias a sender.

**Finite path lemma.** Start two paths of subspaces

$$
P,\ BP,\ ABP,\ BABP,\ldots \qquad
Q,\ AQ,\ BAQ,\ ABAQ,\ldots
$$

where a word denotes its action on the range. For every fixed depth $h$, the blocks have pairwise overlap norms $o(1)$ with high probability, uniformly in both projection families and both axes. The norm meant here is the largest cosine, between *different* blocks. Each path is indexed by depth starting at zero.

**Proof of the lemma.** The following deferred-exposure argument gives a tail $\exp(-c_{h,\delta}D)$ for any fixed pair of unit input vectors and fixed overlap tolerance $\delta>0$. Work in two copies connected by $U$. For a comparison take at most two initial vectors in their native frames, and include their images under the native involution. Orthonormalize these spans separately, retaining at most four initial columns per side. This makes each initial span invariant under its own involution. Track these columns and extend them along their respective paths.

A query from either side across the unitary has a known component on the span already queried there. The normalized perpendicular component has conditionally uniform image in the unexposed complement on the other side. This follows from left and right unitary invariance after fixing the previous pairs. At each arrival, retain the incoming vector **and** its reflection by the local involution, the latter being the next outgoing query. Query the native roots once each and thereafter only these new outgoing vectors, in increasing depth, through depth $h$ (one extra crossing is harmless).

For clarity, the induction invariant in each copy is that its initial basis and all incoming/reflected pairs are orthonormal to within $O_h(\gamma)$ entrywise. Previously exposed domain or range columns are among this list. An unused outgoing column therefore has projection $O_h(\gamma)$ onto the exposed span by the Gram matrix bound. The new uniform component has overlaps at most $\gamma$ with each earlier column and its local reflection except with probability $O_h(e^{-cD\gamma^2})$ by the sphere tail. Its overlap with **its own** reflection is also $O(\gamma)+O_h(1/D)$ with the same type of tail. Indeed on the complement of codimension $O_h(1)$ the compressed involution has norm at most one and trace $O_h(1)$. In its eigenbasis the uniform Rayleigh quotient is $\sum\lambda_i E_i/\sum E_i$ for independent mean-one exponentials. For $|s|\le1/2$, $\log\mathbb E e^{s\lambda_i(E_i-1)}\le s^2\lambda_i^2$; Chernoff on numerator and denominator gives the stated tail. Adding the known component changes inner products by $O_h(\gamma)$. This preserves the invariant, with constants growing only through finitely many queries. In frame one the stored columns include all desired blocks, after transporting frame-two columns as necessary. The initial linear combinations have unit coefficient norm. Taking $\gamma$ small enough proves the fixed-vector claim.

Take quarter-nets in the two input spheres for each comparison, including two nets when paths begin in the same root. Their log cost is $O_{\epsilon,\eta}(D/m)$ by §1. The bilinear net estimate loses at most a factor two. Projection choices add $O_\epsilon(m)$ to the log cost. Fixed-resolution nets of the two Bloch spheres suffice, since each length-$h$ word varies by at most $h$ times the maximum axis error. These costs are $o(D)$ for every fixed desired precision. This proves the lemma without assuming independence of reused copies of $U$.

**Weight allocation.** Write the state as a unit Hilbert–Schmidt vector $Y=\sqrt{\rho}$ with operators acting on the left. The argument also works for any purification. Set $p=\|PY\|_2^2$, $q=\|QY\|_2^2$ and choose $A,B$ along the respective residual sender Bloch vectors. For example

$$
b_1=\langle (1-P)Y,A(1-P)Y\rangle
$$

is the length of the subnormalized residual Bloch vector. Every measurement bias in (1) has magnitude at most this length. Use the same definition for $b_2$.

For fixed $h$ orthogonalize the path blocks simultaneously. If $V$ concatenates their isometries then $\|V^\dagger V-I\|=o(1)$ by the lemma, so $V(V^\dagger V)^{-1/2}$ changes the blocks by $o(1)$ in operator norm. All the following relations have this vanishing error. On each edge the indicated involution swaps the two blocks. The first root is invariant under $A$, the second under $B$. Every other node has one edge of each color, except at the truncation boundary.

Choose a depth $l$ between $1$ and $h$ whose two terminal blocks have total squared mass at most $1/h$. Decompose $Y$ into components through depth $l$ and an orthogonal residual of squared norm $r$. Orient edges away from the roots. Let $t_A$ be the sum of the squared masses of all children reached by an $A$ edge, plus $r/2$, and define $t_B$ likewise. Each nonroot is counted once, so

$$
t_A+t_B=1-p-q+o(1).
$$

In $b_1$ the first root is removed. The internal $A$ edges form a matching. They contribute in absolute value at most $2\sum_{i\to j}\sqrt{m_i m_j}$ for node masses $m_i$. The residual contributes at most $r$. Terms with an unmatched terminal cost $O(h^{-1/2})$ by Cauchy–Schwarz. All other cross terms vanish up to $o(1)$ since the matched blocks are swapped. Regard $r$ as $2\sqrt{(r/2)(r/2)}$ and use Cauchy–Schwarz on the matching. The parent mass plus $r/2$ is at most $1-p-t_A+o(1)$. Thus, in the successive limits $n\to\infty$, $h\to\infty$,

$$
b_1\le2\sqrt{t_A(1-p-t_A)},\qquad
b_2\le2\sqrt{t_B(1-q-t_B)}.
$$

Formally one can take convergent subsequences of the bounded scalar masses and biases before applying (3). This avoids any division by small probabilities. Applying (3) in every bin gives the two ceilings $F(p+t_A),F(q+t_B)$ with arguments adding to one, up to the errors of §1. Sending $\epsilon,\eta$ to zero proves the uniform Haar upper bound. Equivalently, for any target accuracy first fix the bin and cutoff errors, then the depth and the overlap tolerance, and finally take $n$ large. No growing-word concentration claim is required.

### 4. Uniform Clifford geometry for continuous Holevo scores

The following argument uses the full uniform Clifford distribution. Modulo signs its action on Paulis is a uniform symplectic transformation on $\mathbb F_2^{2n}$. Let $L_i$ run over all $3m$ single-receiver Paulis of frame one, and $R_j$ over the pulled-back $3m$ of frame two. Let $S_{ij}=\pm1$ be their commutation signs.

**Sign matrix bound.** With high probability $\|S\|=O(\sqrt n)$. Here is a direct block proof. Split each Pauli type into blocks of at most $s=\lfloor n/4\rfloor$ sites. Each side of a block pair consists of independent commuting vectors. Fix the first list, of span $X$. Expose the second list in order. After $i$ images spanning $Y_i$, the next image is uniform in $Y_i^\perp\setminus Y_i$ by extension of isotropic bases. Without the exclusion the pairings against the first list are uniform independent bits whenever $Y_i\cap X=0$, by linear independence of the functionals on $Y_i^\perp$. Exclusion costs total variation $2^{2i-2n}$. The probability of any intersection is at most $(2^s-1)^2/(2^{2n}-1)$ by a union bound on nonzero combinations. Thus a block can be coupled to iid signs with exponentially small failure probability. For iid signs the bilinear form on fixed real unit vectors has tail $2e^{-t^2/2}$ by the product of cosh bounds. Two quarter-nets cost at most $9^{2s}$, so the block norm is at most $8\sqrt s$ except with exponentially small probability. There are boundedly many blocks. No independence between blocks is needed.

For coefficients $a_i,b_j$, commuting the two Pauli sums past one another gives

$$
\left\|\left(\sum_i a_i L_i\right)\left(\sum_j b_j R_j\right)\right\|
\le\|S\|\,\|a\|_2\|b\|_2. \tag{4}
$$

Indeed the matrix element between unit vectors $v,w$ is a sum of $a_i b_j S_{ij}\langle R_j v,L_i w\rangle$. Apply the operator norm of $S$ tensored with the identity to the two lists of weighted vectors. This works for coefficients chosen **after** seeing the Clifford.

In particular any two retained means from opposite frames have product norm $O_\epsilon(n^{-1/2})$. Hence $\|W_1 W_2\|=o(1)$ by expanding the squares and using $\|M\|\le1$. Inverting each $W$ only on its upper spectral range shows $\|PQ\|\le\eta^{-2}\|W_1W_2\|=o(1)$. Thus $p+q\le\|P+Q\|\le1+o(1)$, using the Gram operator of the two range inclusions. The free-bias bound $G$ from §2 now proves the uniform Clifford upper bound. This argument controls arbitrary continuous axes and mixed inputs. It does not require the exact-record result in §7.

### 5. Attainment, including pure states

**Fixed GHZ branches for both ensembles.** Fix balanced GHZ vectors $g_1,g_2$ in their own frames, independently of $U$. For the mixture in the question and for its normalized coherent version, the limiting two-qubit tables in the native GHZ bases are

$$
R(t)=\tfrac14\operatorname{diag}(1+t,1-t,1-t,1+t),
\qquad t=p,\ 1-p.
$$

To see this, every nonidentity local Pauli expectation on $Ug_1$ or $U^\dagger g_2$ has second moment $1/(D+1)$. For Cliffords average the squared expectations over nonidentity Paulis, using purity and Pauli orthogonality. For Haar one can first average an independent Clifford by invariance. The mean projector is $I/D$ in either case (Pauli twirling). Thus each cross matrix element between a fixed branch and a random branch with any fixed local Pauli inserted, including identity, has second moment $1/D$. Markov and a union bound over $O(m)$ terms give simultaneous vanishing errors in both frames, even uniformly in $p$. This includes normalization of the superposition. For $n\ge3$ the native GHZ pair is diagonal. A sender axis at angle $\theta$ to its record axis gives $F(t|\cos\theta|)$ on the limiting table. Continuity therefore yields exactly

$$
(c_1,c_2)\longrightarrow (F(p),F(1-p)).
$$

At $p=1/2$ the sum is $0.3774437511$. This attains the Haar frontier. For all points beneath it take branch weights $p,q$ with $p+q\le1$ and an independent Haar vector of weight $1-p-q$ in a coherent sum. Conditional on $U$, the same second-moment estimates handle this extra vector and its cross terms in both frames. This proves existence with high probability over $U$ alone. The fixed GHZ construction does not attain the interior Clifford boundary.

**Clifford branches with prescribed opposite sender.** Choose a Pauli sender $B$ in frame two, pulled back to frame one. Choose $A$ on sender one equal to its local factor there if nonidentity, and arbitrary otherwise. Then $A,B$ commute. Consequently the frame-two expression of $A$ also has sender factor identity or the chosen axis. With high probability both opposite senders have receiver support. Indeed for each of the six single sender Paulis the chance to map to a sender-only Pauli is $3/(4^n-1)$, so adaptive choice among these is harmless.

Build $x$ in frame one as a superposition of two product strings. Use $A$ on the sender and local axes equal to the factors of $B$ wherever present, choosing any Pauli elsewhere. Copy the sender sign to all receivers except one supported parity site, whose sign is chosen separately in each string so that $Bx=x$ including the overall sign. Give the two strings probabilities $(1\pm d/p)/2$ with $d=-\min(p,(1-p)/2)$. Construct $y$ in frame two in the same fashion with weight $q=1-p$ and $Ay=y$ in common coordinates. Absent branches at the endpoints can be omitted.

For rigor, each product string is a $+1$ eigenvector of a signed receiver mean on its own side, using all sites and their individual signs. For any mean of a fixed receiver Pauli type with arbitrary signs on the opposite side, (4) bounds the norm of its action on that string by $O(n^{-1/2})$. This holds also for a bounded sum of strings. Thus the opposite branch contributes only its sender marginal times $I_2/2$ on average in trace norm. To see the absolute-value assertion, select signs to sum absolute Pauli coefficients for each sender/receiver pair of types, and use that the native sender commutes with its receiver mean. For coherent cross terms the same estimate holds with the mean acting on the opposite branch, selecting signs separately for real and imaginary parts. Overlaps and sender-only cross terms vanish too. For each string on the native side insert its stabilizing mean next to the native sender, commute the sender past that mean and apply the opposite-branch bound. These estimates hold uniformly even for the adaptive choices above.

Hence either the mixture or normalized coherent sum with weights $p,q$ has in frame one the table from §2 with $b=1-p$, $d=-\min(p,(1-p)/2)$ at all but a vanishing fraction of sites up to vanishing mean error. The discarded parity site costs $1/m$. Both frames attain $G$ simultaneously. A classical sender diagonal in its native basis cannot benefit from another measurement since that merely processes the classical label.

To fill the region continuously, within each branch replace the copied sign on the ordinary sites by the copied sign times an extra common random sign of mean $z\in[0,1]$, independently of the sender label. Encode the two labels in two reserved receiver sites (distinct from the parity site), and still fix the parity site per string. Use square roots of the probabilities for a pure superposition of at most four product strings per branch. Tracing out the tags removes coherences on every ordinary pair. The previous estimates still apply. At $z=0$ the ordinary receiver is maximally mixed for either sender outcome and the score is zero. At $z=1$ it attains the boundary. Continuity and separate choices in the two branches give the entire rectangle. In both ensembles a finite mesh of target points for any fixed tolerance suffices to pass from pointwise attainability to convergence of the region. This completes the theorem.

### 6. Partial locks and principal angles for Haar

A specified set of $k$ independent star parities in specified local bases and with specified signs has joint eigenspace dimension $2^{n-k}=2^{m-k+1}$. There are two sender strings and $2^{m-k}$ free strings per sender. For $k=m/2$ the exact dimension is $2^{(n+1)/2}$ when $m$ is even. The count also covers perfect balanced projective copies. A common sender axis is necessary for multiple such copies, since distinct receiver checks sharing a sender have an invertible commutator on that sender for nonparallel axes.

For two fixed subspaces of ranks $r,s$, their intersection under Haar rotation has dimension $\max(0,r+s-D)$ almost surely by full rank of a generic rectangular projection (equivalently use a Gaussian basis). Write $\gamma=\|Q_0UP\|$. Quarter-nets and the complex sphere tail give

$$
\Pr(\gamma>2a)\le 9^{2(r+s)}e^{-(D-1)a^2},\quad 0<a<1.
$$

With $a^2=8(r+s)/D$ this gives the upper scale $O_{\mathbb P}(\sqrt{(r+s)/D})$ when $r+s=o(D)$. For bounded ranks this is a statement in probability only: no fixed constant gives probability tending to one. Projection of one fixed vector onto the larger random subspace has squared norm a ratio of a sum of $\max(r,s)$ mean-one exponentials to their total over $D$. This gives a matching order lower bound with high probability when the larger rank diverges. Thus the half-lock overlap is of order $2^{-n/4}$, with no claim about an edge constant.

Subsets and signs cost $\exp(O(n))$. Cover each local $U(2)$ in operator norm at mesh $2^{-n}$ with at most $(1+2^{n+1})^8$ centers by volumetric packing in the real matrix space. Tensor products change by at most $n2^{-n}$ per frame by telescoping. The total log cost $O(n^2)$ is negligible compared with $r+s$ at fixed positive fractions strictly below one. For bounded ranks one can instead use $a^2=C(r+s+n^2)/D$ with a sufficiently large constant. Uniformly, two extensive locks have $\gamma=o(1)$ and their simultaneous projection probabilities sum to at most $1+\gamma$. No vector is close to both.

Even **optimization inside one lock** gives $c_2=o(1)$ for any fixed positive locked fraction. Apply the same net argument to that lock and the second family in §1, of rank $O_{\epsilon,\eta}(D/m)$ and log cardinality $O_\epsilon(m)$. Taking $a$ a sufficiently large constant times $1/\sqrt m$ makes the overlap vanish uniformly. A state supported in the lock has $q=o(1)$, hence $c_2\le G(q)+o(1)$ after removing the tolerances. The same conclusion holds for probability $1-o(1)$ in the lock by the triangle inequality on a purification. This argument alone does not handle all partially correlated states. Sections 1–3 handle them, including $\chi_j=1/2$ everywhere.

### 7. Exact Pauli checks for uniform Cliffords

Here $k_l$ counts deterministic signed checks $A_0 A_i$ on distinct receivers, with one Pauli sender per frame and positive sender entropy. The witnesses below have balanced sender outcomes. For at least two checks in a frame the common axis is forced by commutation.

**Theorem.** With high probability every state satisfies $\min(k_1,k_2)<\lceil6\log_2 n\rceil$ for all sufficiently large $n$. In particular two linear-size lists fail even if their dimensions sum to less than $n$. The limiting attainable normalized count set is the union of the two coordinate segments, whose only undominated points are $(1,0),(0,1)$.

For fixed length-$k$ lists let $X,Y$ be their isotropic spans, with $Y$ randomly transported. A common eigenstate requires $Y\subset X^\perp$. Put $t=\lceil k/2\rceil$. The probability of intersection dimension at least $t$ is bounded by

$$
\frac{2^{2kt}}{\prod_{i=0}^{t-1}(2^{2n-i}-2^i)}
\le 2^{-(2n-2k-t-1)t}.
$$

Indeed choose two ordered independent $t$-tuples in the original lists' spans and prescribe their matching under the symplectic map. Each next image is uniform among the indicated number of isotropic extensions. On histories with $\dim(Y_i\cap X)<t$, imposing commutation with $X$ removes at least $k/2$ independent bits from $Y_i^\perp$. Exclusion of $Y_i$ costs at most a factor two. The probability of commutation throughout **and** never reaching intersection $t$ is therefore at most $2^{k(1-k/2)}$. This is sequential multiplication on admissible prefixes, without conditioning on a future intersection event. Multiply the sum of both bounds by $[\binom mk3^{k+1}]^2$. For $k=\lceil6\log_2 n\rceil$ the result tends to zero. Longer lists contain such sublists. This proof applies to arbitrary states satisfying the checks.

The axes are attained by a stabilizer GHZ on the sender and any desired positive number of receivers, tensor product with single-site states elsewhere. The opposite list is sublinear for a linear native list. The origin follows, for instance, by taking a fixed graph state on a cycle of length at least five, with no weight-one or weight-two stabilizer (a generator has weight three and any two distinct vertices have different neighborhoods outside the pair). In a uniform Clifford image the probability of any weight-one or weight-two stabilizer is $O(n^2/(2^n+1))$ by uniformity of nonidentity Pauli images. These constructions have positive entropy in the opposite frame with high probability by the same weight-one bound. A finite mesh gives the set assertion.

**Finite search criterion.** For commuting lists let $L$ be their joint binary span. Neither sender Pauli may belong to $L$, since that would force a deterministic sender. This is also sufficient for a balanced stabilizer witness. Extend $L$ to a Lagrangian while avoiding both senders. In $L^\perp/L$ at most two nonzero cosets are forbidden, and a positive-dimensional symplectic quotient has at least three nonzero cosets. Repeat until dimension $n$ and choose consistent generator signs. The senders then have zero expectation. The code tests feasibility of **at least** $k$ per frame, allowing extra checks, with signs free. It constructs a completion and verifies isotropy. A check in each frame ensures the noncommuting local sender directions also have zero expectation.

## DISPROVED — proposed shortcuts and the half-and-half claim

1. The normalized sum bound by itself allows $(1/2,1/2)$. Its attainability is disproved by the sharper frontiers, even allowing mixed states. Partial locking also fails by §6.
2. **A larger inverse temperature in the direct trace argument cannot supply the missing improvement.** Put $\sigma_{ja}$ equal to the regularized conditionals in [PROOFS.md](../../docs/PROOFS.md#1-the-sharp-ceiling-for-random-slicings), $K_j=\sum_a P_{ja}\otimes\ln\sigma_{ja}$. The local partial trace of $e^{\beta K_j}$ has eigenvalues $z_{ja}=\operatorname{Tr}\sigma_{ja}^{\beta}$. Golden–Thompson induction gives $\operatorname{Tr}e^{\beta K}\le2\prod_j\max_a z_{ja}$. Strict shrinkage is real when both outcomes are mixed. But the expectation is multiplied by $\beta$ too.

   In natural units put $\tau_{ja}=\sigma_{ja}^\beta/z_{ja}$. The per-site cost after moving the expectation to the trace-bound side is exactly

$$
\ln\max_a z_{ja}-\beta\sum_a w_{ja}\operatorname{Tr}\rho_{ja}\ln\sigma_{ja}
=\sum_a w_{ja}\left[S_{\rm nat}(\rho_{ja})+
 D_{\rm nat}(\rho_{ja}\|\tau_{ja})+\ln\frac{\max_b z_{jb}}{z_{ja}}\right].
$$

   It is at least the conditional entropy, with equality at $\beta=1$ in the unregularized limit. The two-frame overlap proof bounds the **sum of costs from below** by $\ln D-O(\ln n)$, so a larger cost gives no tighter entropy constraint by this substitution. Even retaining the exact partition function cannot create a universal exclusion for the proposed homogeneous tables in this trace comparison. For a common axis and equal spectra at each site the partition product is exact. In bits the ideal per-site cost is $\beta h_2(\lambda)+\log_2(\lambda^\beta+(1-\lambda)^\beta)\ge h_2(\lambda)$. It equals the entropy for pure and maximally mixed conditionals for **every** $\beta>0$. Half pure and half maximally mixed give exactly $m/2$ bits per frame in the limit of zero regularization. This also explains why independently tuning temperatures with the same trace-overlap relaxation is insufficient. More sophisticated spectral arguments are not excluded.
3. Weighted linear objectives alone do **not** trace the full Pareto boundary. For Haar, strict convexity and $F(p)\le p$ give limiting support $\max(\cos\theta,\sin\theta)$, attained at endpoints. The nonlinear symmetric search and ratio searches are essential for interior points.

## NUMERICALLY OBSERVED

### Haar optimization

Four independently seeded Haar draws per size, via complex Gaussian QR with diagonal-phase correction. Each state is represented by $\rho=XX^\dagger$ with Frobenius-normalized complex $X$, using one or two columns. All $2m$ sender axes are independent normalized real three-vectors. Joint L-BFGS-B uses analytic state and axis derivatives, with multistarts, GHZ seeds and continuation. A second search fixes spectrum $(.9,.1)$ by differentiable Gram–Schmidt so that a genuine mixed comparison survives collapse of rank-two solutions. Symmetric and asymmetric minima use a decreasing-temperature smooth minimum for optimization and the actual minimum for reporting. Axis-only polishing follows, including for endpoints. The search includes leading pure vectors of rank-two solutions and pure reoptimization.

These are means of **feasible lower estimates** on the sampled instances. Parentheses give sample standard deviations across four draws. They do not certify the global optima, sampling error of the population mean, or an asymptotic rate. Reported axes witness the scores and can underestimate the individually optimized $C$. A sample mean need not be a lower bound on the population expectation.

| $n$ | pure symmetric | fixed 90/10 symmetric | best with rank $\le2$ | pure minus .5 | pure minus .188722 |
|---:|---:|---:|---:|---:|---:|
| 3 | 1.00000 (.00000) | .93273 (.00818) | 1.00000 | .50000 | .81128 |
| 4 | .95902 (.00751) | .85089 (.01134) | .95902 | .45902 | .77030 |
| 5 | .82402 (.02070) | .74494 (.01866) | .82402 | .32402 | .63530 |
| 6 | .67330 (.00523) | .62875 (.01444) | .67330 | .17330 | .48458 |
| 7 | .55564 (.00505) | .52187 (.00562) | .55564 | .05564 | .36692 |

The only improvement of the pooled rank-at-most-two symmetric mean over the pure search was about $1.31\cdot10^{-7}$ at $n=5$. That witness had purity above $0.999999999999$. No material mixed advantage was found. This does not prove a finite-size pure-state reduction.

Mean achieved support values $\cos\theta\,c_1+\sin\theta\,c_2$ in degrees, pure search. The endpoint values are also analytically exact. An endpoint objective leaves the other score unconstrained.

| $n$ | 0 | 15 | 30 | 45 | 60 | 75 | 90 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 1 | 1.22474 | 1.36603 | 1.41421 | 1.36603 | 1.22474 | 1 |
| 4 | 1 | 1.19223 | 1.31486 | 1.35654 | 1.31406 | 1.19149 | 1 |
| 5 | 1 | 1.10221 | 1.15411 | 1.16742 | 1.15645 | 1.10128 | 1 |
| 6 | 1 | 1.02920 | .99828 | .95565 | 1.01298 | 1.03645 | 1 |
| 7 | 1 | .99830 | .93251 | .81834 | .92918 | .99673 | 1 |

[map.csv](map.csv) gives both coordinates, purity, objective and winning witness per draw and domain. Targets w0 through w90 denote the seven support directions. Targets ray01, ray02 use $\min(.6c_1,c_2)$ and $\min(.25c_1,c_2)$, and ray11, ray12 exchange coordinates. The sym target uses $\min(c_1,c_2)$. All 48 candidates per draw are rescored in their eligible domains. Pooling includes candidates found under other objectives. These samples do not characterize an exact finite-$n$ Pareto set.

### Direct GHZ and geometry tests

At $p=.5$, mean fixed-$Z$ scores over both frames and five Haar draws per size are below. The final column is the largest trace distance of an actual pair from its predicted limiting table, over both constructions, all sites, frames and draws at that weight. Full grid $p=0,.25,.5,.75,1$ in [ghz.csv](ghz.csv). The simulation samples $y=Ug$ uniformly, then $x=U^\dagger g$ with $\langle g,x\rangle=\overline{\langle g,y\rangle}$ and independent uniform orthogonal direction, the exact joint law by Haar invariance.

| $n$ | mixture | coherent | worst distance |
|---:|---:|---:|---:|
| 4 | .23017 | .24258 | .48440 |
| 6 | .20290 | .19445 | .23961 |
| 8 | .18983 | .19012 | .11882 |
| 10 | .19131 | .18990 | .06766 |
| 12 | .18837 | .19023 | .03238 |
| 14 | .18898 | .19056 | .01697 |

[geometry.csv](geometry.csv) tests $k=\lfloor m/2\rfloor$ in each frame. On one draw per size the largest overlap over all subset pairs with fixed $Z$ bases and positive signs was .999986, .855128, .879471, .702318, .678263 at $n=4,\ldots,8$. Randomly rotated examples and fixed locks extend through $n=10$. No numerical maximization over all local bases is claimed. The Gram error of two depth-four Haar paths with rank-two roots fell from 1.498 at $n=5$ to .231 at $n=10$ on these draws. These are small examples with substantial errors. The ideal orthogonal matching inequality was tested separately.

### Uniform Cliffords

For each draw the search enumerates the first list, filters possible second axes by commutation masks, and checks joint span and balanced completion, descending from $m$ until success. Sampling draws each nonzero first vector and its symplectic partner uniformly in the remaining nondegenerate complement by projection and rejection. Recursion samples a uniform ordered symplectic basis, since each partial basis has the same number of extensions. Signs do not affect feasibility. The dense examples choose a lift with positive generator images, tracking other signs explicitly. They are examples of the unsigned draws, without a separately sampled Pauli displacement.

| $n$ | $\lceil m/2\rceil$ | histogram of $\max\min(k_1,k_2)$ as value × frequency | reaching target |
|---:|---:|---|---:|
| 4 | 2 | 3 × 32 | 32/32 |
| 5 | 2 | 3 × 9, 4 × 23 | 32/32 |
| 6 | 3 | 3 × 1, 4 × 24, 5 × 7 | 32/32 |
| 7 | 3 | 4 × 19, 5 × 12, 6 × 1 | 32/32 |
| 8 | 4 | 4 × 2, 5 × 30 | 32/32 |

[checks.csv](checks.csv) saves all sampled bases. The $n=4$ outcomes agree with the exhaustive enumeration. Every tested instance meets the threshold, even though §7 rules it out asymptotically. The logarithmic bound is deliberately loose at these sizes. [cliff_demo.csv](cliff_demo.csv) separately records continuous fixed-axis scores of the biased mixture and both fixed GHZ constructions for four dense examples per size through $n=9$. The biased construction sacrifices a parity site and has finite-size fluctuations. None of the Pauli counts were used as continuous-score upper bounds.

## CONJECTURED / open

- No conjecture about the limiting midpoint is needed if the proofs above withstand independent review.
- A matching logarithmic lower bound for the typical smaller exact Pauli count was not established. Its true sublinear scale remains open here.
- The global finite-$n$ Holevo optima, whether a mixed state can improve the finite symmetric optimum, and the sharp rate of convergence to the two limiting curves remain open here. In particular there is no extrapolated crossover size.
- These are new derivations. They have not had independent human or formal proof verification. No priority claim or literature survey is made.

## Reproduction

Run in this directory with assertions enabled. Tested under Python 3.14.3, NumPy 2.3.5 and SciPy 1.17.0 on Apple arm64. Use NumPy 2 or later for bit counts. Seeds are embedded in each script. Floating-point multistart paths can differ across numerical libraries. The saved arrays support replay without rerunning optimization.

~~~sh
python3 -B verify.py
python3 -B path_checks.py
python3 -B clifford.py
python3 -B haar.py
python3 -B refine.py
python3 -B summarize.py
~~~

- [verify.py](verify.py) checks scalar bounds, heterogeneous and noncommuting Golden–Thompson calculations, local compression, Pauli norm estimates, symplectic sign blocks, GHZ marginals, subspace geometry, Haar path errors and net exponents. [path_checks.py](path_checks.py) tests exact orthogonal path budgets, Clifford extremizers and a small symplectic exposure count.
- [clifford.py](clifford.py) regenerates both Clifford tables and checks union-bound exponents. [haar.py](haar.py) generates Haar matrices, initial witnesses and [haar.csv](haar.csv). [refine.py](refine.py) verifies these, checks fixed-spectrum gradients, polishes the states and axes, and produces [refined.csv](refined.csv) and [map.csv](map.csv).
- [summarize.py](summarize.py) alone replays all 960 polished candidates by independent conditional entropy evaluation, checks the 720 best-of-pool rows, prints the summary and writes the SVG. Each haar_n_draw.npz contains U and initial arrays. Each polished_n_draw.npz is indexed by the witness name in the CSV. Use unpack from haar.py to recover the factor and axes with $m=n-1$.
- The numerical assertions test finite instances and identities. The uniform limits, conditioning arguments and quantifiers rely on the mathematical proofs.
