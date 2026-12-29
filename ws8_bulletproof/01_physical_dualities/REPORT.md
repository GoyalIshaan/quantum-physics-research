# Structured physical dualities and singleton Holevo records

WS8 worker 1 · 30 December 2026

## Results at a glance

Write $C(U;s,t)=\max_{\psi}(c_1+c_2)$ for frames $\psi,U\psi$ with sender sites $s,t$. All asymptotic upper bounds below are uniform in the sender pair. They hold for independently optimized axes and hence also for common axes.

| Map | PROVED in this analysis unless attributed | Still open here |
|---|---|---|
| Any number-preserving mode rotation | $C=2$ for every pair, including Fourier, Walsh and DCT | Additional superselection constraints change the question |
| Mode Fourier, pure Gaussian inputs | $2$ attainable at $n=3,4$, strictly excluded at every $n\ge5$, $\limsup C_{\rm G}\le 2-1/(8\ln2)=1.819663\ldots$ | Sharp Gaussian limit |
| Integer QFT | $C=2$ at three sites, $C<2$ at **every** $n\ge4$ | Quantitative uniform gap |
| Anchored wall and inverse prefix | $\limsup C\le 2-3/(22\ln2)=1.803268858\ldots$ | Closing the gap to $1.5$ |
| Two interleaved prefix chains | $C=2$ through six sites, $C<2$ thereafter, same asymptotic ceiling as the wall | Sharp continuous curve |

These are mathematical arguments with computational stress tests, pending independent review. The asymptotic wall result does **not** give a finite-size cutoff for 1.804. Below I distinguish inherited results from the new arguments.

## Conventions and PROVED elementary tools

Use $n=m+1$, site zero most significant, and receivers all sites except the sender in the relevant frame. With $h(r)=h_2((1+r)/2)$, the projective sender score for conditional receiver Bloch vectors $b_+,b_-$ with probabilities $p,q$ is
$\chi=h(|pb_++qb_-|)-p h(|b_+|)-q h(|b_-|)$.
Then $c=m^{-1}\sum_j\max_{u_j}\chi_j(u_j)$ and $c^{\rm com}=\max_u m^{-1}\sum_j\chi_j(u)$. No entropy floor. Zero-probability terms contribute zero. All scores are continuous, including at these endpoints by boundedness of entropy. Compactness permits all maxima taken here (including the finite union over sender pairs).

### Equality and a stronger single-site estimate

$\chi\le1$ by receiver dimension. Equality requires pure conditional states averaging to $I/2$, hence equiprobable orthogonal qubit states. This supplies a signed check $A_sB_j\psi=\psi$. Two such checks sharing only the sender must have parallel sender axes since otherwise their commutator is invertible. Thus full score one at $n\ge3$ is equivalent to a balanced GHZ in local bases, a superposition of two product strings orthogonal at every site. The converse is direct and works for every sender. A two-or-more-site proper marginal of this cat is an equal mixture of the two product columns. Their span contains just those two product rays, since a combination with both coefficients nonzero has Schmidt rank two across the first site. This also proves uniqueness of the full product branches by taking a proper marginal and then projecting. Thus excluding simultaneous cats gives strictness for every finite sender choice.

Set $K=2\ln2$, $e=1-\chi$, $b=pb_++qb_-$, and $v=pb_+-qb_-$, the raw receiver correlation vector with this sender axis. We will use **both**
$$
1-|v|^2\le K e,\qquad
1-V\le K e,\qquad V=pq|b_+-b_-|^2.
$$
Indeed the series $1-h(r)=\sum_{k\ge1}r^{2k}/[(2k)(2k-1)\ln2]$ follows by integrating $\operatorname{atanh}(r)/\ln2$. Its positive coefficients sum to one so $r^2/K\le1-h(r)\le r^2$. Hence $Ke\ge |b|^2+K(1-p|b_+|^2-q|b_-|^2)$, proving the variance assertion by expansion.

For the raw assertion set $x=p|b_+|, y=q|b_-|$. Since $|v|^2+|b|^2=2(x^2+y^2)$, it suffices to prove
$$
1-2(x^2+y^2)\le K(1-x^2/p-y^2/q).
$$
At fixed $x,y$ the right side is concave in $p\in[x,1-y]$, so by symmetry check $y=q$. The inequality becomes
$(p-x)(1+q+x)\le(x-q)^2+K(p-x)(1+x/p)$.
If $q\le1/3$ the coefficient on the right dominates since $K\ge4/3$ (integrate $1/t$ on $[1,2]$ and use its midpoint). Otherwise $p\le2/3$, and the positive part of the difference of the coefficients is at most $(q-x-1/3)_+$. Multiplying by $p-x\le2/3$ gives at most $(q-x)^2$ by completing the square. Endpoints follow by continuity. This strengthens the audit's $1-|v|^2\le2e$.

For distinct receivers $B,C$ (also denoting their unit spin observables), let $u=\langle\boldsymbol\sigma_s B\rangle,w=\langle\boldsymbol\sigma_s C\rangle$, $d=\langle BC\rangle$. The pointwise spectral identity $|B\pm C|=1\pm BC$ and commutation with the sender give $|u\pm w|\le1\pm d$ by testing every sender direction. Thus $|u|^2+|w|^2\le1+d^2$. Also, after choosing the sign of $C$ to make $u\cdot w\ge0$, put $D=2-|u|^2-|w|^2$. For $D\le1$,
$$
|u+w|\ge1+\sqrt{1-D}.
$$
Indeed $a=|u+w|\ge b'=|u-w|$, $a+b'\le2$, $a^2+b'^2=4-2D$. Hence $a\ge1$ and $4-2D\le a^2+(2-a)^2$.

## PROVED — fermionic mode changes

Take $c_j=Z_{<j}(X_j+iY_j)/2$. For $F_{kx}=e^{2\pi ikx/n}/\sqrt n$ use $U=\bigoplus_r\wedge^rF$, with matrix element $\det F_{I,J}$ on equal-weight ordered occupations. Expanding the alternating product of transformed creation operators gives these minors, preserves orthonormality for unitary $F$, and gives $U^\dagger c_k U=\sum_x F_{kx}c_x$. The inverse orientation interchanges frame roles.

The vacuum and filled sectors have dimension one. Thus
$$
U(|0^n\rangle+|1^n\rangle)/\sqrt2
=(|0^n\rangle+\det(F)|1^n\rangle)/\sqrt2 .
$$
Both score one in $Z$. This also settles real orthogonal rotations, arbitrary mode permutations including their fermionic signs, and arbitrary sender pairs. The cat has definite parity for even $n$ only. It never has fixed particle number. For $n>2$ all its Majorana two-point covariances vanish (quadratics cannot connect the branches and the diagonal occupations average to half), excluding a pure Gaussian. We keep the requested qubit projective measurements even on parity-restricted states. A physical restriction to even observables would be another objective.

### Parity cats and strictness

A parity eigenstate cat must have either all $Z$ branches or all equatorial branches. Indeed the product of $Z$'s permutes its unique product rays. Fixing both forces $Z$ eigenstates everywhere, and exchanging them forces zero local $Z$ expectation everywhere. In the first case the two strings are complementary. For a pure Gaussian with $n\ge3$ the first case again has zero covariance. At odd $n$ even a general parity eigenstate cannot use the first case. An equatorial parity cat has amplitudes proportional to $\prod_{j\in J}z_j$ on the chosen parity, $|z_j|=1$, by expanding the two equatorial product columns.

These equatorial cats are Gaussian. With local equatorial branch axes $B_j$, the $n-1$ commuting checks $B_jB_{j+1}$ are disjoint Majorana bilinears in local rotated Majorana bases (multiplication by the intervening $Z_j$ rotates the left letter by a right angle). Total parity fixes the last two unpaired Majoranas' bilinear. Pairing the resulting orthonormal Majoranas gives a definite occupation state of the new modes, which is Gaussian.

At $n=3,4$ take **odd** parity with respectively $z=(1,e^{2\pi i/3},1)$ and $(1,1,1,-1)$. At three sites $Fz=(e^{i\pi/6},-i,e^{i\pi/6})$ and the triple acquires $\det F=-i$. Arbitrary unit phases on the singles and triple are compatible with an odd cat, since a common phase of the single-site parameters adjusts the relative triple phase by its square. Even parity also works at three sites with vacuum coefficient $1/2$ and ordered hole coefficients $(1,-e^{2\pi i/3},1)/2$. Cofactors act on holes by $\det(F)D\bar F D$, $D_{jj}=(-1)^j$, so the three hole magnitudes stay equal. Any three phase products $z_0z_1,z_0z_2,z_1z_2$ can be solved by taking a square root. At four sites $Fz=w=(1,i,1,-i)$. The input hole vector in units of the common amplitude is $-z$ and the same cofactor formula gives $i\bar w$, since $D\bar F D z=\bar w$ and $\det F=-i$. Thus the holes are a common phase times $\bar w$, exactly the odd cat condition as above.

For $n\ge5$, let $A_{jk}=\langle c_j c_k\rangle$. In an equatorial parity cat this antisymmetric matrix is supported on the cyclic nearest-neighbor edges, with $|a_j|=1/4$ for $a_j=A_{j,j+1\bmod n}$. Indeed an internal JW string contains a $Z$ with zero branch expectation and cross terms vanish on a missed site. Adjacent lowering letters have magnitude $1/2$ each, with the two branch signs cancelling. The wrap string reduces by fixed parity. But
$$
(FAF^T)_{kl}=(\omega^l-\omega^k)n^{-1}\sum_j a_j\omega^{(k+l)j},\quad \omega=e^{2\pi i/n}.
$$
For each sum $r=k+l$ there exists a difference $r-2k$ outside $0,\pm1$ modulo $n$. For odd sizes all residues occur and for even sizes at least three same-parity residues occur, of which at most two are forbidden. A second equatorial cat would force every Fourier coefficient of $a$ to vanish. This excludes score two for pure Gaussian states and, at odd sizes, for *all* parity eigenstates. Compactness follows for Gaussian rays by the closed pure-covariance condition below.

### Uniform Gaussian gap

Use the pure Gaussian characterization by an orthogonal Majorana basis with definite occupations. For $G_{ij}=\operatorname{Im}\langle\gamma_i\gamma_j\rangle$, this gives $GG^T=I$ in paired blocks. Conversely orthogonality and antisymmetry pair each unit vector with its image recursively on orthogonal complements. Unit bilinear expectations force each corresponding occupation, so the condition is closed and sufficient. For four distinct letters Wick's rule here follows by expanding the antisymmetrized product in the paired basis. Only complete pairs survive, with the permutation signs, giving the three signed pairings. Therefore
$$
\sum_{j\ne s}|\operatorname{cov}(Z_s,Z_j)|\le\tfrac12\sum_{j\ne s}\|G_{sj}\|_F^2=1-\langle Z_s\rangle^2
$$
where blocks are $2\times2$. Each covariance is up to sign the block determinant, bounded by half the squared Frobenius norm by AM–GM.

Let $b_j$ denote the largest singular value of the equatorial sender-receiver correlation block. Parity kills all mixed longitudinal/equatorial entries and transverse means. For sender longitudinal component $z$ and mean $s_z=\langle Z_s\rangle$, the variance $V$ above is the squared connected correlation norm divided by $1-z^2s_z^2$, by expanding the two outcomes. Its numerator is at most $(1-z^2)b_j^2+z^2\operatorname{cov}(Z_s,Z_j)^2$. Hence $1-Ke_j\le b_j^2+|\operatorname{cov}(Z_s,Z_j)|$ by the block sum bound, including deterministic cases by $V=0$.

For neighboring nonsenders take the respective optimal equatorial receiver letters. The two-receiver inequality gives $g_j^2\ge b_j^2+b_{j+1}^2-1$, with $g_j$ the largest equatorial bond correlation. Put $N_{jk}=\langle c_j^\dagger c_k\rangle-\delta_{jk}/2$. Expanding both equatorial letters into raising and lowering operators cancels adjacent strings and gives $g_j\le2(|A_{j,j+1}|+|N_{j,j+1}|)$. With $a=\|A\|_F^2$, $b=\|N\|_F^2$ one has $a+b=n/4$. Indeed changing from Majoranas to $\sqrt2(c,c^\dagger)$ is unitary on the letter list, so the squared Frobenius norm of the centered Gram matrix is both $2n$ and $8(a+b)$ by the four blocks. Both norms are invariant under passive mode rotations.

For cyclic edge projection $P$ on antisymmetric matrices, $L(A)=FAF^T$ has $\|PLP\|\le\epsilon=\min(1,\sqrt{8/n})$. In the edge formula each difference factor has modulus at most two, $2k+1$ has multiplicity at most two, and Parseval gives the claim (edge norms count both directions). Thus the ordinary path edge squared sums over both frames are at most $(1+\epsilon)a/2$ for $A$, and $b$ for $N$ by Hermiticity. For the first assertion, the stacked map $(P,PL)^T$ times its adjoint has diagonal blocks $P$ and off-diagonal norms at most $\epsilon$, hence norm at most $1+\epsilon$ by $2xy\le x^2+y^2$. By the triangle inequality and Cauchy–Schwarz,
$$
2(n-3)-2Km(2-c_1-c_2)-4\le\sum_{l,j}g_{lj}^2
\le4(\sqrt{(1+\epsilon)a/2}+\sqrt b)^2\le (3+\epsilon)n/2 .
$$
Here each frame has at least $n-3$ nonsender bonds and each deficit and connected term is charged at most twice. Divide by $n$ and take limits to get $\limsup C_{\rm G}\le2-1/(4K)$. This proof allows independent choices of the senders. It includes Slater determinants. A general number eigenstate with a full cat would need complementary fixed-weight branches (an equatorial cat has multiple weights for $n\ge3$). For such basis branches, the transformed one-body occupations of each branch are all $1/2$ at half filling. More directly, each output occupation amplitude is a sum of two minors. Hadamard's determinant bound gives magnitude at most $\sqrt2(1/2)^{n/4}$ by multiplying the restricted column lengths, strictly below $1/\sqrt2$ for even $n>4$. Thus fixed-number inputs cannot achieve two there.

## PROVED — integer QFT

Here $U_{yx}=2^{-n/2}\exp(2\pi ixy/2^n)$, with no implicit relabeling. The proof also covers inverse QFT by complex conjugation. Relabeling the output qubits permutes the sender table.

### Three qubits

Take the local cat with amplitudes
$$
\psi_{4a+2b+c}=8^{-1/2}t^{3b+4c+8a(b+c)},\qquad t=e^{i\pi/8}.
$$
The first bit selects opposite equatorial rays at both other sites. In the output let $p_y=8(U\psi)_y$. Summing over $a$ gives
$p_y=2\sum_{b+c\equiv y\ (2)}t^{3b+4c+2y(2b+c)}$.
For a short exact check, the following rows are $p_y/2$ in increasing order, reducing exponents by $t^8=-1$:
$$
1+t^7,\quad t^6+t^7,\quad 1+t^{19},\quad t^{10}+t^{15},\quad
1+t^{31},\quad t^{14}+t^{23},\quad 1+t^{43},\quad t^{18}+t^{31}.
$$
Multiplying these entries and reducing again gives for masks $d=1,2,4$ the same triple
$(\sum_{y\&d=0}|p_y|^2,\sum_{y\&d=0}|p_{y+d}|^2,\sum_{y\&d=0}p_y\bar p_{y+d})=(32,32,0)$. The script also evaluates this with integer coefficients directly from the exponents. Three maximally mixed singles imply a balanced cat. Indeed the two-dimensional Schmidt plane on the last two sites contains a product ray by a homogeneous quadratic determinant over $\mathbb C$. Use equal Schmidt weights to choose that ray as one column. The other must have both complementary pure marginals, so it is the opposite product ray.

### Strict obstruction for every $n\ge4$

Assume both frames are cats. Put $L=2^{n-2}$, $x=Lh+b$, $y=4d+a$ with $0\le h,a<4$, $0\le b,d<L$. Undo $F_L$ on the high output bits. Direct multiplication of the exponents leaves the low two-bit columns
$$
D_4(z_b)F_4\psi_{:,b},\qquad z_b=e^{i\pi b/(2L)},\qquad D_4(z)=\operatorname{diag}(1,z,z^2,z^3).
$$
Each nonzero column must lie in the output two-site cat plane $W$. The input two-site plane after $F_4$ is $V$. Let a tail site mean input bit $2,\ldots,n-1$. If no tail axis is $Z$, all $L$ columns are present, since the two prefix branches are orthogonal. With a $Z$ tail axis the branches have disjoint support, each on a subcube, all free bits having nonzero amplitudes. If every tail axis is $Z$, there are just two complementary indices $b,L-1-b$. Restoring $F_L$, the high-output marginal must have rank two and hence its plane is spanned by the two Fourier columns at these indices. They are products but orthogonal locally on just one bit, since their frequency difference is odd and the local ratios are $e^{2\pi i\Delta/2^j}$ for $j=1,\ldots,n-2$. This contradicts uniqueness of the two product rays in a cat plane. In all remaining cases at least four columns occur.

**Parity blocks.** Group rows by even and odd $a$, with two entries in each. Write $D=\operatorname{diag}(1,z_b^2)$, so the two blocks transform by $D,z_bD$. In $F_4$, the even block of a product $u\otimes v$ is $\langle+|u\rangle H v$, the odd block $\langle-|u\rangle H\operatorname{diag}(1,i)v$, with $H=F_2$. Thus $V$ is a graph from even to odd unless the first input axis is $X$, when it splits into two lines. Likewise $W$ is a graph unless the last output axis is $Z$, when it splits into two orthogonal directions in the two blocks. Signs of axes are immaterial.

We first prove that **any tail $Z$ is impossible**.

* When $W$ splits, choose two indices in the same branch differing in one free bit. A nonzero even or odd block remaining on one fixed line under both diagonal rotations must be a coordinate vector. If $V$ is a graph this requires $Hv$ and $H\operatorname{diag}(1,i)v$ both coordinate vectors, impossible since the corresponding axes are $X$ and $\pm Y$. If $V$ splits, the same requirements apply to $v$ and its orthogonal partner in opposite blocks, equally impossible.
* If $V$ splits and $W$ is a graph, a single branch occupies just one block, impossible for the invertible graph.
* Suppose both are graphs. Up to phases their graph matrices are
$$
G=\frac{I-iX}{\sqrt2}(rI+v\cdot\sigma),\qquad B=sI+w\cdot\sigma,
\qquad |v|^2=1+r^2,\quad |w|^2=1+s^2,
$$
with real parameters. Indeed the two odd/even amplitude ratios for orthogonal rays are a phase times $\lambda,-1/\lambda$ with $\lambda>0$. Resolve those eigenvalues in the second-bit basis after $H$ for the input, or the penultimate-bit basis for the output. The extra input factor comes from $H\operatorname{diag}(1,i)H$. In particular $r=0$ is equivalent to zero first-input $X$ component.

For each occupied angle $\theta=\arg z_b$ the graph intersection requires
$$
\operatorname{tr}(B^{-1}DGD^\dagger)=2\cos(\theta+\phi)
$$
for one fixed phase $\phi$. Indeed the matrix inside the trace has determinant one, and $e^{i(\theta+\phi)}$ times it must have eigenvalue one. The left side has only constant and second harmonics, so five distinct angles are impossible by multiplying through by $z_b^2$ to get a nonzero polynomial of degree at most four. At four angles its second harmonic and constant must both be present. Without the second harmonic a cosine cannot take the same value four times on this arc. Without the constant the polynomial lacks its quadratic coefficient, yet the six pairwise root products all have positive real part after a common rotation by $-\pi/2$ (angles are in $[0,\pi/2)$ and distinct). Thus their sum cannot vanish. In particular $w$ has a transverse component in the computational basis. Using $B^{-1}=w\cdot\sigma-sI$, the imaginary part of the trace is
$$
\sqrt2\,[s v_x-r(w_x\cos2\theta+w_y\sin2\theta)] .
$$
It vanishes at all four angles, forcing $r=0$ since a nonconstant first harmonic in $2\theta$ has at most two zeros here. The constant term of the trace before taking real parts comes from the identity and $Z$ coefficients of $G$. If the input second axis were $Z$, $v$ would be along $X$ after $H$. With $r=0$ the real constant would then vanish, already excluded. These graph conclusions also apply with no tail $Z$.

Return to the tail-$Z$ case with two graphs. Each branch now has exactly two indices separated by the same free-bit increment $h$. Its even and odd blocks have equal norm since $r=0$. If $s=0$, $B$ is unitary. Taking inner products between the two rotated blocks within one branch gives
$$
1-p+p\zeta^2=\zeta(1-q+q\zeta^2),\qquad \zeta=e^{i\pi h/(2L)},
$$
where $p,q$ are the second-coordinate probabilities of the normalized even and odd vectors before rotation. Scalar tail amplitudes cancel. The other branch replaces $p,q$ by $1-p,1-q$ by orthogonality in each block. Adding gives $(1+\zeta^2)(1-\zeta)=0$, impossible. If $s\ne0$, equal norms imply $\langle B^2-I\rangle=0$ on each rotated even ray. For its initial Bloch vector $l$ this says $w\cdot R_z(2\theta)l=-s$ on one pair, $+s$ on the other pair, because the initial vectors are opposite. Within either pair the two values are equal. A nonconstant sinusoid takes equal values at endpoints of a fixed nonzero increment only when their midpoint is an extremum. The two different midpoints in $[0,\pi)$ cannot both be extrema. A constant cannot give opposite nonzero values. This completes the exclusion of any input tail $Z$, without hypotheses on the other frame. Apply it to the conjugated inverse problem as well. In particular $W$ must be a graph.

**Remaining split input.** If $V$ splits, the two blocks have the form $p_b D e$ and $q_b z_b D f$ for fixed nonzero vectors $e,f$ and tail product amplitudes $p_b,q_b$. After a single common phase adjustment, $q_b/p_b$ is real and has alternating signs by Hamming parity, since the two ratios at each tail site are negative real multiples of one another. If $f_0\ne0$, the first row of the graph expresses this adjusted ratio as $A z_b^{-1}+B' z_b$. Its real part is a sinusoid with at most one zero on this arc, inconsistent with the first four signs $+,-,-,+$ up to global sign. If $f_0=0$, the second row gives $A z_b^{-3}+B'z_b^{-1}$. Reality, after subtracting the conjugate and multiplying by $z_b^3$, gives a polynomial of degree at most three in $z_b^2$ with at least four distinct roots. Both coefficients would vanish, impossible.

**Last case, four sites.** Both graphs now apply in both directions. The four-angle argument forces $L=4$, zero first-site $X$ component and a non-$Z$ second axis in both frames. Let $i$ be the output last bit (input first $X$ label), $j$ the input last bit (output first $X$ label). The corresponding observables commute. Conditional on both, the two middle qubits are related up to phase by
$$
D_j F_4 D_i,\qquad D_i=\operatorname{diag}_{k=0}^3 e^{2\pi \sqrt{-1}\,i k/8}
$$
where $i$ is the integer label. This follows by substituting $x=8a+2k+j$, $y=8b+2l+i$ and taking the endpoint $X$ overlaps. The cross term is $kl/4$ in turns and the residual phase independent of the middle bits is $ij/16$. All four label pairs have probability $1/4$ since the first $X$ is unbiased on either branch. In the input each middle marginal has Bloch vector $(-1)^j\delta n_k$, with $\delta$ the last-axis $Z$ component and $n_k$ its middle branch axis. Indeed the first $X$ gives equal weights and the other middle site removes coherence. At output replace $j,\delta,n_k$ by $i,\delta',n'_k$.

Under the conditional transform the input middle low $Z$ becomes output middle high $X$ rotated around $Z$ by $\pi j/2$ (a half-period shift under $F_4$). At fixed $j$ its input mean is independent of $i$, whereas its output mean changes sign. Thus $\delta'$ times both transverse components of the output second axis vanishes. Since that axis is non-$Z$, $\delta'=0$, and reversal gives $\delta=0$.

All conditional middle pairs must therefore be maximally entangled. The input rays at $(0,0)$ and $(1,1)$ coincide because changing each unbiased endpoint label negates the relative branch phase, twice in total. Factor $F_4$ as a Hadamard on the high bit, controlled phase $i$, Hadamard on the low bit and swap, by multiplying the matrices. A maximally entangled coefficient matrix $M$ just before the controlled phase has orthogonal rows. Afterwards their inner product changes by a nonzero factor times $M_{11}\bar M_{01}$. It stays zero only for diagonal or antidiagonal support, by the equal row and column norms. Hence the common input ray would be an eigenvector of both $X\otimes Z$ and $Y\otimes Z$ up to signs, after undoing the first Hadamard and $D_i$. These anticommute. This proves strictness.

## PROVED — wall and prefix strings

### Exact Pauli counts

For sender zero in both frames,
$$
M_{\rm Pauli}=\begin{cases}2m&n=3,4,\\ \lfloor3m/2\rfloor+1&n\ge5.\end{cases}
$$
Here checks must have positive sender entropy. The upper bound is the **prior WS5a exact-record theorem** in [its report](../../ws5_tradeoff_bound/ws5a_exact_records/REPORT.md), Level 1 for Pauli checks, Level 3 for arbitrary exact axes. I use that theorem as supplied. Here is a condensed adaptation of that Pauli derivation for the long-chain case, with finite enumeration below.

Suppose more than the asserted count is achieved. Mark senders and checked sites in lists $I,J$ in input and output respectively. The total number $d$ of holes is at most $(m-3)/2$. For input letters $B_j$ and pulled-back output letters $C_i$, the commutation bits $f_{ji}$ have zero XOR on every marked rectangle, by commutation of the two pairs of checks. The short letters are $X_j=X'_jX'_{j+1}$ and $Z'_i=Z_{i-1}Z_i$ with truncation at the boundaries. The other output letters contain $X$ on every input site strictly to their right, since flipping a wall flips a suffix. Put $k=\max J$, $h=m-k$. Then $f_{0i}=0$ for $i\ge2$ and $f_{jk}=0$ for $j\le k-2$. Thus $f_{ji}=0$ on the common rectangle $j\le k-2,i\ge2$. For $j>i$ the bit equals $s_j t_i$ with $s_j=[B_j\ne X]$, $t_i=[C'_i\ne Z]$, ignoring signs. Use $m\ge7$ below. Write $L=B_0\psi$, $R=C_0\psi$, choosing signs so each marked letter produces its frame's label vector. Neither is a sign times $\psi$. Let $A$ be the positions $j\in[1,m-1]$ with input $j$ and outputs $j,j+1$ marked. Let $D$ be the positions $i$ in that interval with output $i$ and inputs $i-1,i$ marked. Some $j\ge2$ lies in $A$, since each hole spoils at most two candidates and $m-2>2d$. Likewise some $2\le i<r=\max I$ lies in $D$, since $r-2>2(d-m+r)$. There is also a pair $i\in D,j\in A,i<j$. Otherwise, with $a=\max A$, all $D$ positions below $a$ and $A$ positions above $a$ are absent. A hole at $l$ spoils at most two of these $m-2$ requirements (input affects $A_l,D_l,D_{l+1}$ and output affects $D_l,A_{l-1},A_l$).

A short bond preserving opposite checks on a sublist of at least three sites must commute with each marked endpoint letter there, by pairing it with an untouched site. With both ends marked there it acts by a sign, impossible for a label. If $R=\pm L$, every pair of opposite letters commutes on $\psi$ by applying them in either order. The bond argument forces $s_j=t_i=1$ on the counted pair above, a contradiction. Thus $C_0$ is transverse, since $C_0=Z_0$ forces $B_0=Z_0$ by the rectangle with another marked input through $k-2$ and column $k$.

If $R$ preserved all input checks then $f_{ji}=f_{0i}$ and $s_j=f_{j0}$ would be constant for all positive marked inputs. The marked $j\ge2$ in $A$ forces this constant to one by the bond argument since $L=B_0\psi$ preserves all output checks on $[2,m]$. The marked $2\le i<r$ in $D$ likewise has $t_i=1$ since $R$ preserves input checks by hypothesis. Then $f_{ri}=1\ne f_{0i}$. Hence $R$ fails an input check. If both terminal sites are marked, exchange the lists by site reversal and all Hadamards after the wall to conclude that $L$ fails an output check. This exchange works because a binary permutation matrix action $M$ on bit strings becomes $M^{-T}$ under Hadamards by summing binary characters, and reversal transposes the bidiagonal wall matrix.

Consequently $t_i=1$ for every marked $1\le i\le k-2$. Otherwise its bond produces $R=C_k\psi$, preserving input checks on $[0,k-2]$. Every touched marked endpoint there commutes with it, so it preserves all input checks. Likewise if both terminal sites are marked, $s_j=1$ for marked $j\ge2$ by comparing to $L=B_0\psi$. Both sublists used here have at least $m-1-d\ge3$ marked sites.

Finally $s_j=f_{j0}$ is constant for marked $1\le j\le k-2$ by the rectangle with column $k$. If $A$ meets $[2,k-2]$ that constant is one by the bond argument. Otherwise $k-3\le2(d-h)$ by counting spoiled positions, forcing $h=0$, all holes output holes, hence both terminals marked and again the constant is one. In $[2,k-2]$ there must be marked output $i$ strictly before marked input $j$, since otherwise all but at most one position require a hole, giving $m-4\le d$, impossible at $m\ge7$. This contradicts the zero rectangle. The smaller upper checks for $n=5,6,7$ are exhaustive in `pauli.py`. For each possible input list and output sender letter, retain every output letter whose pair commutes with all input checks. Search every needed sublist, discarding a span containing either sender letter (that would force zero sender entropy). No larger sum survives. The script repeats through $n=9$.

For attainment use the WS5b product-column construction. A word gives the local branch axes with opposite eigenvalue signs and equal branch amplitudes. For odd $m$ use $ZX^m$, for even $m$ use $ZYX^{m-1}$. In an odd-length $X$ tail the inverse substitution $x_j=\bigoplus_{i\le j}y_i$ leaves the branch sign on every other output starting at the right end. With a preceding $Y$, the extra sign from the tail on that bit cancels its label sign, and the preceding XOR by the sender bit exchanges the two $Y$ rays. Thus all inputs record and $\lfloor m/2\rfloor+1$ outputs record, including both receivers at $n=3$. At four sites take $XZXZ$ with relative phase $i$. Directly, the output strings obey $y_2=y_3$ and amplitudes are proportional to $i^{y_0\oplus y_1}(-1)^{(y_0\oplus y_1)(y_0+y_3+1)}$ by inverse substitution. Equivalently the output checks are $-Y_0Y_1,Y_0Z_2,Y_0Z_3$.

### A continuous wall ceiling via macroscopic variances

The raw dual-Ising norm is trapped at two by the vacuum. Instead use the **variance** estimate above on many repeated local configurations. The following proof is asymptotic, without any entropy floor.

**1. Averaged bonds.** In one frame take $N$ disjoint receiver pairs and on each the same Pauli bond $Q_i=P_iP_{i+1}$ ($P=X$ or $Z$). Write $\bar Q=N^{-1}\sum Q_i$. Suppose the two sender-site reductions converge uniformly over the pairs to two limiting reductions, with selected projective deficits $e_B,e_C$. Then
$$
\limsup\operatorname{Var}(\bar Q)\le \tfrac43 K(e_B+e_C).
$$
Choose unit receiver letters $B,C$ along the respective limiting raw correlation vectors with the selected axes (arbitrary for zero vectors). In the earlier two-receiver notation $D\le K(e_B+e_C)$. The two-receiver inequalities pass to the limit by continuity, or by taking a convergent joint marginal subsequence. If $D\ge3/4$ the claim follows from variance at most one. Otherwise choose signs as before and measure the sender along $(u+w)/|u+w|$ with outcome $r=\pm1$.

For a given pair condition also on the bond measurements of all **other** pairs. In this conditional state let $p_0$ be the overlap with the product of the two eigenrays of $B,C$ of sign $r$. Its expected bond value on that product is the same $q_0=(B\cdot P)(C\cdot P)$ for both signs, using axis dot products. The actual conditional expectation differs from $q_0$ in square by at most $4(1-p_0)$. For pure rays this follows by diagonalizing the difference of two projectors (eigenvalues $\pm\sqrt{1-p_0}$), and mixing preserves the squared bound by convexity. The union bound on the two local failures gives
$$
4(1-p_0)\le2(2-r\langle B+C\rangle_{\rm cond}).
$$
Averaging gives at most $2(2-|u+w|)+o(1)$, since the other measurements commute with the tested pair and the sender. To pass to $\bar Q$, write $X_i$ for the simultaneous classical bond outcomes minus $q_0$ and $Y_i$ for the average of the other $X$'s. In the expansion of $E\bar X^2$, diagonal terms cost at most $4/N$. Each cross term $E X_iY_i$ is at most half the sum of the conditional-mean square and $E Y_i^2$ by conditioning then AM–GM. Averaging $E Y_i^2$ gives $E\bar X^2+O(1/N)$ since $|Y_i-\bar X|\le2/N$. Rearranging bounds the limiting second moment by $2(1-\sqrt{1-D})\le4D/3$, using $\sqrt{1-D}\ge1/2$. Variance can only be smaller.

**2. Transverse strings.** Use bulk positions $j$ separated by at least two. Input transverse letters $T_j$ lie in the $YZ$ plane. Output transverse letters $S_i$ lie in the $XY$ plane and are pulled back to the input. Then $T_jS_i=S_iT_j$ for $j<i-1$ and $T_jS_i=-S_iT_j$ for $j>i$, by the suffix formula. No assumption on sender axes enters here.

From arbitrarily many selected positions extract a growing ordered sublist on which the two real pair correlations $\langle T_iT_j\rangle,\langle S_iS_j\rangle$ each vary by $o(1)$ over distinct indices. To see this, bin both into a finite set of colors at any fixed precision. Repeatedly retain a vertex and a largest single-color neighbor set among the remaining vertices. For sufficiently many initial vertices this gives any desired finite sequence, each vertex having one color to all later ones. Pigeonhole among the retained vertices gives a monochromatic sublist. Then let precision increase and requested size grow along a subsequence.

Divide that sublist into four successive equally large groups (discard a remainder). Write $A,B,C,D$ here for the averages of $T,S,T,S$ respectively on groups 1 to 4. They are Hermitian contractions. Expanding the norm square and cancelling the common off-diagonal correlations shows $\|(A-C)\psi\|,\|(B-D)\psi\|=o(1)$, the diagonal terms costing $O(1/N)$ in squared norm. On $\psi$ one can therefore follow
$$
AD=DA\simeq DC=CD\simeq CB=-BC\simeq-BA=-AB\simeq-AD.
$$
Each replacement changes only the rightmost factor on the state and costs at most the corresponding norm difference. Thus $\|AD\psi\|=o(1)$. Since $A,D$ commute,
$$
t^2\le\langle(A^2+D^2)^2\rangle\le t+2\|AD\psi\|^2,\quad t=\langle A^2+D^2\rangle.
$$
This uses nonnegative variance and $A^4\le A^2,D^4\le D^2$. So the sum of the two transverse variances has limsup at most one.

**3. Combine without assuming translation invariance.** Write $e_{lj}=1-\chi_{lj}$ at the individually chosen axes. For interior $j$ exclude the bounded number of indices where a required site or bond touches its own sender. Consider
$$
g_j=e_{1j}+e_{2j}+\tfrac43(e_{2j}+e_{2,j+1}+e_{1,j-1}+e_{1j}).
$$
For any fixed $\eta>0$ there cannot be unboundedly many positions with $g_j<1/K-\eta$ along a sequence of sizes and states. Otherwise select separated positions, and by finite covers of the compact space of all six indicated sender-site reductions and axes, pass to growing lists uniformly converging to one configuration. Explicitly take covers of radius $1/k$ and at least $4k$ times the cover cardinality many offending sites, retain one large cell and pass to a convergent subsequence of centers. Further thinning as in step 2 is allowed by starting with arbitrarily large lists.

In each central reduction split $V$ into its longitudinal and transverse contributions, along $X$ and $YZ$ at input, $Z'$ and $X'Y'$ at output. Choose fixed transverse letters along the limiting conditional differences projected to those planes. For any one unit direction $P$ the corresponding contribution is
$$
\frac{\operatorname{cov}(A_s,P)^2}{1-\langle A_s\rangle^2},
$$
by expanding the binary outcomes. With common limiting axis on the chosen group, the limiting covariance equals the limit of the covariance with the **average** of the letters, by linearity and uniform convergence. Cauchy–Schwarz on the two centered vectors bounds this contribution by the limiting variance of that average (or its limsup). If the denominator vanishes in the limit then $V\le4pq\to0$ and there is nothing to bound. Use group 1 for input and group 4 for output. Their transverse contributions sum to at most one by step 2. The longitudinal input observable $X_j$ is the output bond $X'_jX'_{j+1}$, and longitudinal output $Z'_j$ is the input bond $Z_{j-1}Z_j$. Apply step 1 separately to those two groups in the opposite frames. Neither step requires measuring both senders jointly.

Consequently the limiting configuration satisfies
$$
2-K(e_{1j}+e_{2j})\le V_1+V_2\le1+\tfrac43K(e_{2j}+e_{2,j+1}+e_{1,j-1}+e_{1j}),
$$
contradicting its selection. Summing $g_j$ charges each deficit at most $11/3$ times. Divide by $m$, drop the bounded exceptional set and let $\eta\downarrow0$. This gives
$$
\boxed{\limsup_{n\to\infty}\max_{s,t} C(U_{\rm dw};s,t)\le2-\frac{3}{22\ln2}.}
$$
For finite $n\ge5$ with sender zero, the prior [WS5b bound](../../ws5_tradeoff_bound/ws5b_continuous_bound/REPORT.md) gives $2-0.065\lfloor n/5\rfloor/m$ as a valid upper bound. Its limiting gap is $0.013$, versus $0.196731\ldots$ here. This proof uses arbitrarily long sublists and gives no useful small-system replacement. Strict finite exclusion of two transfers to all senders by the full-cat equivalence.

### Jordan–Wigner and odd/even conventions

The standard JW formulas for $c_j$ above describe an operator representation. The bare qubit lowering operators commute on different sites and their JW images anticommute, so no common unitary conjugation takes the former to the latter. The usual identification of ordered occupations with bits by itself leaves the occupation basis unchanged. A comparison must specify the second tensor structure.

* **Prefix parity** stores $y_j=\bigoplus_{l=0}^j x_l$. Its inverse is exactly the anchored wall, by cancelling the repeated bits. Replacing the state by its image swaps the two scores and swaps the sender pair in the inverse problem.
* **Separate odd and even strings** here store $y_j=\bigoplus_{l\le j,\ l\equiv j\ (2)}x_l$. Their inverse is $x_j\oplus x_{j-2}$ with out-of-range bits zero, a tensor product of two walls after regrouping. The asymptotic proof applies on either chain, leaving all other sites as exterior systems. If there were unboundedly many offending positions one chain would have unboundedly many. The two extra ends cost only a bounded number of positions. The proof works for any fixed number of such chains.
* **Odd/even fermionic reordering** instead changes the ordering of JW creation operators. Its Fock permutation has the wedge sign of inversions among occupied modes. It is covered by the determinant witness. Likewise a permutation that only attaches diagonal occupation signs to implement a string convention preserves the vacuum/full cat up to phases. These statements do not classify all orthogonal transformations of individual Majoranas that mix creation and annihilation.

Here is the finite threshold for the two independent prefix chains. Work in the inverse direction. For lengths one, two, three respectively the words $Z,ZX,ZYX$ map each individual branch to itself up to phase. This follows from the single controlled flip on an $X$ eigenstate and, for $ZYX$, cancellation of the $Y$ phase sign described above. Use one common branch label on both chains. This attains two through $n=6$.

For $n\ge7$ the longer chain has length at least four. A simultaneous cat would require its two product columns to span a plane mapped to an output cat plane, since tracing the other chain gives both columns with equal weights. In fact the columns must map individually to the output branches. An output site at chain index 2 has all three pulled-back letters missing chain index 0. Its branch-axis compression therefore has zero off-diagonal between the input columns. On the output plane the eigenvalues are $\pm1$, so the images of the columns must be the two corresponding product rays.

The wall acts by CNOTs from right to left. A given gate is the only one crossing its cut, so if a product branch ends as a product, no gate can entangle across its cut. On a product a CNOT leaves a product exactly if the control is a $Z$ eigenray or the target an $X$ eigenray, by inspecting its two target columns. At each gate the control is untouched so far and the target has at most acquired a $Z$ phase flip as the preceding control, preserving its $X$-eigenray status. Thus at every edge the original control must be $Z$ or the original target $X$. Two consecutive $Z$ axes lose distinguishability on the target, since its label is flipped by the same label, and it is then finished. Any $X$ forces an $X$ suffix. Two consecutive $X$ axes therefore give a final pair of $X$ axes whose control loses distinguishability in the first gate. As the next target an identical $X$ eigenray can acquire only phase. This leaves at most one initial $Z$, one intermediate axis, one terminal $X$. A longer chain is impossible.

## NUMERICALLY OBSERVED (lower estimates)

Values are rounded to nearest. Only the analytic constructions establish exact saturation. These are attained scores at fitted axes, so even the fixed-ray projective optimum could be larger.

| $n$ | QFT 00 | QFT 00 common | best sampled pair | QFT pair score | best common over pairs | wall 00, both variants | mode FT 00, both variants |
|---|---:|---:|---|---:|---:|---:|---:|
|3|2.000000|2.000000|any by proof|2.000000|2.000000|2.000000|2.000000|
|4|1.931154|1.931154|(3,3)|1.941146|1.941132|2.000000|2.000000|
|5|1.902215|1.902215|(4,0)|1.902215|1.902215|1.750000|2.000000|
|6|1.889865|1.889865|(0,0)|1.889865|1.889865|1.600000|2.000000|
|7|1.881564|1.881564|(6,6)|1.881564|1.881564|1.666667|2.000000|

Pair labels give one representative, with ties to displayed precision. At five and seven sites 00 ties the reported pair to six decimals. The integer QFT includes the bit reversal of the conventional circuit. Conjugating a ray and interchanging frames swaps sender scores since the Fourier matrix is symmetric, even if independent restarts return an asymmetric grid.

| $n$ | mode FT Gaussian even | Gaussian odd | general even | general odd |
|---|---:|---:|---:|---:|
|3|2.000000|2.000000|2.000000|2.000000|
|4|1.444394|2.000000|1.444395|2.000000|
|5|1.582739|1.581320|1.585244|1.581571|
|6|1.487222|1.338820|1.497478|1.343887|
|7|1.311798|1.306944|1.327101|1.327101|

These restrictions use sender zero and independent axes. Even-parity search at $n=6$ missed the exact vacuum/full cat, giving a useful warning about local optima. Including the analytic seed raises that entry to two. The table deliberately shows what the random starts found. Real-mode DCT-II was checked through eight and Walsh at four and eight with the exact witness.

The additional all-ordered-pair search for the wall returned the same displayed best scores as 00. The two-chain inverse-prefix search returned $(2,2,2,2,1.833333)$ for $n=3,\dots,7$ (last pair $(6,4)$). At seven sites the value $11/6$ also follows by using $ZXXX$ on the length-four chain and $ZYX$ on the length-three chain, with a single shared branch. For example use sender 6 in both frames. Only the middle $X$ of the length-four tail ceases to record. The forward prefix has the same achievable sum by exchanging frames and sender roles.

## CONJECTURED

For the anchored wall with fixed sender zero, the continuous optimum equals $M_{\rm Pauli}/m$ for every size, hence tends to $1.5$. This agrees with the supplied WS5b experiments and the new searches. The variance proof leaves a substantial gap. No asymptotic QFT value is inferred from five sizes.

## DISPROVED

* A strict unrestricted mode-FT ceiling, even a finite-size one, is contradicted by the vacuum/full cat. For even sizes it survives parity superselection.
* $M_{\rm Pauli}\le\lfloor3m/2\rfloor$ for the anchored wall misses one check for every $n\ge5$. A uniform finite-size continuous ceiling of $1.5$ is false as well.
* An all-size strict QFT ceiling fails at $n=3$. Exact coexistence at any $n\ge4$ fails by the two-bit obstruction.
* Treating ordinary JW strings as simultaneous unitary images of qubit lowering letters is incompatible with commutator preservation.

## Reproduction and scope

Run in this directory. The delivered archives allow immediate verification with the last three commands. On this machine Python 3.14.3, NumPy 2.3.5 and SciPy 1.17.0 were used. Each individual invocation ran in under 60 seconds here. Seeds are fixed but local optimizer basins can vary across numerical libraries. Use ordinary Python with assertions enabled, without `-O` or `PYTHONOPTIMIZE`.

```sh
for n in 3 4 5 6 7
do
    python3 -B search.py "$n"
    python3 -B refine.py "$n"
    python3 -B fermions.py "$n"
    python3 -B strings.py "$n"
done
python3 -B verify_physics.py
python3 -B verify_bounds.py
python3 -B pauli.py
```

* `core.py` implements the exact matrices and the normalized complex-amplitude and real-axis L-BFGS-B objective. The Pauli data $(a,b,T)$ give outcome weights $(1\pm a\cdot u)/2$ and conditional vectors $(b\pm T^Tu)/(1\pm a\cdot u)$ by the projectors $(I\pm u\cdot\sigma)/2$. Denominators are protected at $10^{-15}$, entropy arguments clipped to the physical interval, and derivative radii capped at $1-2\cdot10^{-15}$.
* `search.py` uses 12 independent-axis and six common-axis dense starts at QFT 00, three and two elsewhere, then transfers the common solution to independent axes and back. The wall and mode FT each get eight random starts and one perturbed analytic ray per variant. `refine.py` adds 32 common-axis 00 restarts with independent refinement and transfers five candidate rays among sender pairs, screening by the leading eigenvector of $\sum_jT_jT_j^T$ per frame. The initial QFT grids are in `searchN.npz`. Final representative rays, axes and pairs are in `refinedN.npz`, with keys starting `q00`, `c00`, `qbest`, `cbest` and suffixes `_v`, `_u`, `_pair`.
* `fermions.py` performs seven starts per parity and class. The even Gaussian chart uses normalized Pfaffians of principal submatrices of a complex antisymmetric pairing matrix (expand the pair-creation exponential and group the signed pairings). The odd chart applies the first Majorana $X_0$. A finite chart need not cover boundary states exactly. Gaussianity is checked by the pure covariance identity in both frames. `fermionsN.npz` uses `G` for Gaussian, `P` for general parity, then parity bit, then `v` or `u`. `strings.py` uses two random starts per pair per step and saves grids and representative witnesses.
* `verify_physics.py` checks gradients by centered differences, rescoring via direct projection and density-matrix eigenvalues, anticommuting mode convention, exact three-site QFT arithmetic, QFT block identities and exceptional conditions, and witness columns. `verify_bounds.py` stress-tests the entropy inequalities, conditional product estimate, Gaussian covariance and edge bounds, ordered commutation and averaging steps. `pauli.py` uses integer masks and exact span tests. The numerical stress tests do not certify the analytic limit arguments.

Read-only reference stack was the [corrected synthesis](../../OPTION_A_MASTER_SYNTHESIS.md), [Astra audit](../../astra_audit/ASTRA_VERIFICATION_REPORT.md) and [conditional-log replication](../../astra_audit/replicate_golden_thompson_haar.py). No Haar concentration, accessible-information conjecture, or genericity hypothesis enters these structured-map proofs.
