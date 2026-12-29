# WS8 independent hostile referee report

30 December 2026 · Workstream 8 · Worker 06

**Decision. The two limiting frontiers survive.** I found no counterexample to a main theorem. The highest-risk argument, the Haar two-path proof, works with the *same* random unitary in both directions. Its key safeguards are the invariant native spans, fixed depth before the dimension limit, and bounding the two biases separately on the same residual. I would retain the main results and make the targeted corrections below before publication.

| Source | Result | Verdict |
|---|---|---|
| 2 §§1–5 | Receiver projection, scalar envelopes, Haar and uniform Clifford limiting regions, pure and mixed | **PASS** |
| 2 §6 | Extensive locks and half-lock asymptotics | **PASS**. **PASS WITH MINOR FIX** for the bounded-rank scale wording |
| 2 §7 | Exact Pauli list bound, balanced feasibility and limiting axes | **PASS** |
| 1 | Single-site estimates, mode rotations, Gaussian obstruction and gap | **PASS** |
| 1 | Integer QFT at three sites and all larger sizes | **PASS** |
| 1 | Wall Pauli optimum, continuous ceiling, prefix and two-chain results | **PASS**. **PASS WITH MINOR FIX** for the growing-pair hypothesis |
| 3 §§1–7, 9 | Conditional logs, covers, Haar and design bounds, finite numbers and examples | **PASS** within the cover domains. **PASS WITH MINOR FIX** for parameter ranges |
| 3 §8 | Periodic serial circuit bound | **PASS WITH MINOR FIX** for the source convention |
| 4 | Graph locality, star evolution, discrete shifts, depth-one and depth-two classifications | **PASS** |
| 5 | Abstract Lean implication, rates, arithmetic, three conditional probability theorems | **PASS** within the declared scope |

**Edits before publication**

1. Worker 1, line 189. Specify $N\to\infty$ in the averaged-bond lemma. One fixed bond can violate it.
2. Worker 2, line 222. State the bounded-rank overlap scale in probability. A fixed constant does not give high probability for rank one.
3. Worker 3, lines 120 and 170. Retain $\delta\le2L$ in the specialized P formula and use $(1-a)_+^D$ for an unrestricted positive-part threshold.
4. Worker 3, line 284. Distinguish the periodic gap identity from the open-chain convention in the original source. The stated serial depth survives.

No main statement earns **NEEDS FIX** or **DISPROVED**. Several proposed stronger statements really are **DISPROVED**, including direct POVM partial-trace domination and full recording for every depth-one gate. I distinguish them from the workers' own theorems below. The Haar and Clifford regions concern binary projective sender measurements. The POVM upper bound is a different theorem. No result here certifies a universal gap over arbitrary factorizations.

Line references below are to the five supplied reports in [the input manifest](audited.sha256). I read the derivations and all 11 Lean source files. I wrote six Python programs from scratch. They share only my own helpers and use no worker solver. [Replay instructions and limitations](#replay-and-evidence-boundary) are at the end. I treat prior WS5 results explicitly invoked as inputs separately from new WS8 arguments.

## 1. Worker 2 first — exact Pareto regions

### 1.1 Receiver projection and uniformity, lines 49–73 — PASS

With normalized trace, each mean square has trace $1/|I|$. The mixed terms vanish by Pauli orthogonality. Thus
$\operatorname{rank}P/D\le 3L^2/(\eta\epsilon m)$.
A cell assignment determines retention as well as the means, so $L^m$ suffices even with discards. No state net is needed.

Write $P^\perp=1-P$. The useful inequality is
$P^\perp M^2 P^\perp\le P^\perp W P^\perp\le\eta P^\perp$.
No simultaneous diagonalization of the different means is necessary. For a sender contraction $A$, expand the difference as $AMP^\perp+P^\perp AMP$. Its norm is at most $2\sqrt\eta$. For the sender-only coefficients the two off-diagonal blocks have zero receiver trace by cyclicity on that subsystem. The other 12 Pauli coefficients of the two-qubit error are bounded by $2\sqrt\eta$ each. With $\Delta=\sum d_{ab}\sigma_a\otimes\sigma_b/4$ this gives
$\|\Delta\|_1\le 2\|\Delta\|_F\le\sqrt{48\eta}$.
So (1) works for **every** density matrix, including a coherent state straddling the cutoff. It does not assert that a cross block itself is small in trace norm on the full system. The actual site adds at most $\epsilon$ by convexity. The measured classical–quantum entropy expression is uniformly continuous even at a zero probability. Maximizing over axes preserves a uniform modulus. Discarding costs at most $\epsilon$ on the mean. The limits in the report are in the right order.

### 1.2 Scalar extremum, lines 75–120 — PASS

Fix the four weights before using joint convexity. Varying the signal conditionals independently enlarges the feasible set if necessary. At pure extremizers the conditional spectra are fixed, and the shortest possible receiver sum has length $|d|$ by the reverse triangle inequality. Antipodal states attain it. I recovered the displayed table directly by adding a uniform noise row to each signal row.

Differentiation at fixed $c,e,a+f$ gives the reported logarithm. The numerator minus denominator of its argument is $(a-f)(ce-af)$. Initially $a\ge c,f\ge e$, and approaching equality of the diagonals increases $af$. This justifies continuing even outside the legal signal interval for an *upper* bound. Equal diagonals give (2). The best legal choice is the clipped $-b/2$. At fixed $d$ the column distribution is fixed. Convexity in the reverse channel therefore permits the extreme $b=\pm u$, with $d$ relabelled too. Substitution gives exactly the two branches of $G$. At $1/3$ both derivatives are $1/2$. Above it $F'(p)>1/2$ and the other derivative term is nonnegative. The inverse is unambiguous on the physical interval.

For (3) the smaller root $t_0$ is the only one needed because $F$ increases. The derivative of $\ln 2\,B/Q$ along $p=1-Q(1+x^2), b=2Qx$ gives the printed $D$. One way to check the nontrivial logarithms is $u\pm b=Q(1\pm x)^2$. Combining the two fractions gives
$$
\partial_Q D=\frac{2x(1-Q)^2}{Q\big[2-Q(1+x^2)\big]\,(1-Q^2x^2)}\ge0.
$$
The continuation to $Q=1$ is of this scalar expression, even where the corresponding $p$ would be negative. The logs are defined for $0<x<1$, and $D(1,x)=0$. Moving from zero to the actual $x$ at fixed $Q$ stays physical. $Q=0$ means $p=1$. Use continuity at this and the other singular endpoints. This closes the possible domain loophole.

[Scalar and projection tests](frontier.log) used 130,000 valid points, including saturated bias budgets, clipping, zero weights and both endpoints. Worst slacks in (2), $G$ and (3) were $-9.44\cdot10^{-16},-7.22\cdot10^{-16},1.05\cdot10^{-7}$ respectively. The first two are numerical roundoff. The separately evaluated optimized table attained $G$ to $10^{-12}$.

### 1.3 Finite path lemma, lines 122–141 — PASS

I tried to force a repeat query, a large history-dependent projection, a coincidence between the paths, and a missing exponential net factor. None works. Here are the details needed to reproduce the conditioning argument.

1. Fix the two blocks, the two native input vectors and both axes before drawing $U$. In each copy use an orthonormal basis of the span of its roots and their native reflections. This span is invariant by involutivity. If a root is an eigenvector, or two starts are nearly collinear, discard exact dependencies and use the orthonormal span. Each original unit vector has coefficient norm one. There is no inverse small angle in reconstructing it.
2. After any history, the exposed pairs specify an isometry $E_1\to E_2$ between spans of the same dimension. Given the history the remaining map is Haar between their complements. This statement follows inductively by conditioning on the image of a single new perpendicular direction. A reverse query uses the adjoint of the same residual Haar map. The next query is a function of past observations, so conditioning on it leaks no extra information. This is the place where treating the two paths as independent would be wrong.
3. Native basis columns go out once. An incoming column is already exposed and is never queried straight back. Its **reflection** is the next outgoing column. On each side the exposed list is a subset of the stored columns, consisting of used outgoing and incoming columns. If those columns are $O_h(\gamma)$ orthonormal entrywise, an unused outgoing column projects onto the exposed span with norm $O_h(\gamma)$ by the inverse Gram bound. The receiving side's uniform part lives in codimension $O_h(1)$. Include *unqueried* stored columns too when testing its overlaps. The stored span is closed under local reflection, including the initial basis. Thus testing against that basis and the reflected list controls all old/new terms.
4. For the new column against its own reflection, compression of a traceless involution to codimension $c$ has trace of magnitude at most $c$ and norm at most one. With $d'=D-c$, its uniform quadratic form is $\sum\lambda_j E_j/\sum E_j$. The centered log moment bound follows from $-z-\ln(1-z)\le z^2$ for $|z|\le1/2$. Exclude denominator below $d'/2$ and numerator fluctuations above $\gamma d'/2$. The cost is $O(\exp(-c' D\gamma^2))$ at fixed depth. The known part changes each test by $O_h(\gamma)$. This closes the induction. The argument needs the fixed native involutions to be traceless. It would fail for the identity.
5. In frame one the first root is native, and the second arrives across $U^\dagger$. Each crossing back from frame two and its local reflection supply the next two frame-one words. Distinct desired blocks use distinct stored slots, even for two starts in the same root. One extra crossing handles either parity of the stopping depth. There are only $O_h(1)$ columns and tests per fixed comparison up to depth-dependent constants.

For ranks $r,s$ the two complex quarter-nets cost at most $9^{2(r+s)}$ including when both roots are the same. Approximating the two arguments independently costs $2(1/4)\|T\|$, hence the factor two. Add at most $2m\ln L$ for the two assignments, $O(\ln(h+1))$ for block pairs and $O(\ln(1+h/\delta))$ for the two fixed-dimensional axis nets. Each word telescopes with error at most $h$ times the axis mesh, each comparison at most twice that. The total is $O_{\epsilon,\eta}(D/m)+O_\epsilon(m)+O_{h,\delta}(1)=o(D)$ for each fixed precision and depth. A net of all Grassmannians or states would destroy this argument and is unnecessary. The lemma gives convergence in probability, with no growing-depth rate.

### 1.4 Weight allocation, lines 143–166 — PASS

Let $K=2(h+1)$ and let $\delta$ be the largest off-block cosine. Then $\|V^*V-I\|\le(K-1)\delta$. Once this is below one, the polar isometry $W$ has $\|W-V\|\le\max_\lambda|\sqrt\lambda-1|=:d_h=o(1)$. On an edge $A V_i=V_j$ with the inherited column ordering, $\|A W_i-W_j\|\le2d_h$, and likewise backwards and for $B$. Root projections move by at most $2d_h$. These bounds extend to left action on a purification without a dimension factor.

Choose the light **combined** terminal level by averaging the $h$ positive levels. For $A$ delete root one. Root two has an outgoing $A$ edge. Every remaining nonterminal belongs to a matched pair. Writing $Y_i=W_i c_i$, the matched part maps to its swap with vector error at most $2d_h\sum_i\|c_i\|_2\le2\sqrt K d_h$. Its image is therefore orthogonal to the other path and the residual up to this error. Terms involving an unmatched terminal have total magnitude at most $2/\sqrt h+1/h$ by separating its vector before expanding. Treating that boundary as exactly invariant would be unjustified.

For the remaining vector $R$, both $|\langle R,AR\rangle|$ and $|\langle R,BR\rangle|$ are at most $r=\|R\|^2$. These are separate inequalities. In each matching use one extra pair $(r/2,r/2)$, whose contribution is $r$. The two child budgets together spend exactly $r$. Matched parent mass plus $r/2$ is at most $1-p-t_A+o(1)$, since parents and children are disjoint and the deleted root is excluded. Cauchy–Schwarz gives the claimed square root. The identical decomposition gives the other bound. The two residual Bloch lengths dominate all bin-specific measurement biases by duality. A zero length permits any axis.

At fixed cutoffs take the dimension limit first, then depth, then remove bin and cutoff errors. Compact scalar subsequences pass through the square-root inequalities even at zero mass. Equation (3) applies with arguments adding to one. The sampled largest block cosines over three axis pairs at depth four were 0.380, 0.285, 0.180 at dimensions 128, 256, 512. These are sizable finite errors. I also checked 50,000 ideal matchings with both residual terms set to their worst value. The proof, rather than this trend, establishes uniformity.

### 1.5 Uniform Clifford geometry and attainment, lines 168–210 — PASS

At a good exposure prefix, pairing against $X$ on $Y_i^\perp$ has full rank by nondegeneracy. Removing $Y_i$ costs exactly $2^{2i-2n}$ in variation. The event that any prefix intersects $X$ is contained in the final intersection event. Each nonzero transported combination is uniform among $4^n-1$ vectors. This pays the stated union factor once. For the iid block the net exponent is $2s\ln9-8s<0$ using fixed-vector threshold $4\sqrt{s}$. Splitting by type is essential because the three Paulis at one site are dependent. Boundedly many blocks suffice.

For (4), commute before taking the matrix element. The resulting bilinear form is a matrix element of $S\otimes I$ between lists of norm $\|a\|_2,\|b\|_2$ with one set of coefficients conjugated in bra convention. No coefficient net is required. In $W_1W_2$ each term factors as $M(MN)N$, so the two inverse cutoffs cost only $\eta^{-2}$. The range-inclusion Gram bound gives $p+q\le1+o(1)$. [Dense tests](paulis.log) used 48 random symplectic actions with Clifford lifts, three complex coefficient pairs each. The random generator samples successive hyperbolic pairs in the unused complement and implements them by transvections. Independent displacement signs are unnecessary for tests invariant under Pauli sign changes.

The fixed GHZ second moments follow from purity $\sum_{P\ne I}|\langle P\rangle|^2=D-1$ and transitivity. Cross terms use only the first moment of a random projector. A union over both frames, sites and fixed Pauli components includes the identity, so normalization is controlled uniformly in weights. The extra independent Haar vector for the lower rectangle is valid conditional on $U$. A positive conditional success probability suffices for existence. Mesh plus continuity gives Hausdorff convergence.

For adaptive Clifford branches, fixing $A$ by the sender factor of $B$ makes the opposite sender factor compatible in both directions. A union over six candidates rules out a missing parity site with probability cost at most $18/(4^n-1)$. Either sign of a transported Pauli can be absorbed there. Every product string is stabilized by a signed mean with coefficient norm $1/\sqrt m$. Acting with the other signed mean costs $\|S\|/m$ by (4). Choosing signs separately by Pauli component and real or imaginary part controls **mean absolute** error. Insert the stabilizing mean on the native bra for the sender-only terms, commuting it through the native sender. This avoids any independence assumption on the selected strings. In the foreign frame the sender is pinned to a pure eigenstate. The native branch has the desired diagonal weights except on reserved sites. The two tags kill all ordinary-pair coherences, and the parity adjustment does not disturb the tags. Classical processing of the sender cannot improve the diagonal table. Varying the two extra tag biases independently fills the rectangle by continuity.

I constructed both biased branches as state vectors, testing mixtures and coherent sums at $p=.2,.5,.8$ over ten draws per size. Mean absolute ordinary-site **classical readout** errors against $G$ were .01954, .00111, .000367 at $n=6,9,12$. This is a lower-witness test. The limiting midpoints are $F(1/2)=0.18872187554$ and $G(1/2)=0.34758988139$. Strict increase, compactness and bounded scores justify the frontier, symmetric optimum and expectation claims. Common-axis attainability uses the same witnesses.

### 1.6 Locks, exact checks and rejected shortcuts, lines 212–261

**PASS** for the lock applications. Each independent parity halves the dimension, giving $2^{n-k}$. Two nonparallel checks on distinct receivers have invertible commutator. The generic intersection dimension follows from full rank of the projection to the first complement. The complex sphere tail and quarter-net constants match. For half locks $r=s=2^{(n+1)/2}$ the one-vector lower bound concentrates and the upper bound has exponentially small failure in $r+s$. Local basis nets cost $O(n^2)$ in the logarithm. Optimizing in an extensive lock against the receiver family still works since the latter contributes only $O(D/m)$ in the exponent. Near support follows by projection on a purification.

**PASS WITH MINOR FIX** at line 222. Qualify the constant-times scale at bounded rank as $O_{\mathbb P}$, or require $r+s\to\infty$ for high probability at fixed constant. For $r=s=1$, $\Pr(\sqrt D\,\gamma>C)=(1-C^2/D)^{D-1}\to e^{-C^2}$ for fixed $C$. A fixed constant cannot give probability tending to one there. The larger uniform threshold in line 224 already fixes this for the actual application.

**PASS** for §7. At a prefix write $d_i=\dim(X\cap Y_i)$. The rank of the new constraints on $Y_i^\perp$ is exactly $k-d_i$. Before hitting $t=\lceil k/2\rceil$ this is at least $k/2$. Relative to unrestricted sampling on that complement, exclusion costs $(1-2^{2i-2n})^{-1}\le2$ for $i<n$. Multiplication on surviving prefixes gives $2^{k(1-k/2)}$ without conditioning on future survival. The other event is covered by two ordered independent tuples, at most $2^{2kt}$ possibilities, with denominator $\prod_{i<t}(2^{2n-i}-2^i)$. Each factor is at least $2^{2n-t-1}$. Signs do not affect commutation. The double list count has leading log base two at most $2k\log_2 n+O(k)$, beaten by $-k^2/2$ at the claimed constant six. [Exact small-prefix counts](adversarial.log) independently check this rank and exclusion calculation.

The completion argument in $L^\perp/L$ is valid. Ignore senders already anticommuting with the span. Avoid the at most two remaining nonzero classes when adding a line. A two-dimensional quotient still has three choices. A selected check excludes both transverse singleton directions. The cycle witness has no low-weight stabilizers because generator supports include the chosen vertices and no two vertices are twins for $n\ge5$. The coordinate-axis construction and origin follow.

**PASS** for the limited negative results. The inverse-temperature identity follows by expanding $\ln\tau=\beta\ln\sigma-\ln z$. It bounds this particular trace relaxation, with equality examples in the zero-regularization limit. For nonnegative support weights the Haar support follows from $F(p)\le p$ and the endpoints. Neither shortcut determines the interior. The search tables are finite feasible observations, with no proof of a finite optimum or pure-state reduction.

## 2. Worker 1 — physical dualities

### 2.1 Elementary tools, lines 19–48 — PASS

A unit score forces the receiver to be maximally mixed and both occupied conditionals pure. One occupied outcome cannot do this. Hence the two are balanced and antipodal, giving a signed check. Nonparallel axes on the common sender give an invertible commutator. For a pure state the common eigenspace consists of the two product columns and balance fixes their weights. A proper marginal on at least two sites has just those product rays in its support by Schmidt rank. This proves the uniqueness used later. The pure-state qualification matters for coherent GHZ form.

The entropy series has leading coefficient $1/K$ and sums to one at radius one. Put $S=p|b_+|^2+q|b_-|^2$. Then $Ke\ge |b|^2+K(1-S)$ and $V=S-|b|^2$, proving the variance bound. For the raw bound the fixed-$x,y$ right side has second derivative $-2K(x^2/p^3+y^2/q^3)\le0$. The two endpoints reduce to $q=y$ by symmetry. Subtracting the coefficient on the right from the one on the left in line 41 gives
$$
1+q-K+x(1-K/p).
$$
For $q\le1/3$ both terms are nonpositive. Otherwise $p\le2/3$ and this is at most $q-x-1/3$. For $z=q-x>1/3$, $z^2-(2/3)(z-1/3)=(z-1/3)^2+1/9$. Multiply the positive part by $p-x\le2/3$. Limits handle zero priors. The constant is sharp already for balanced pure letters with a tiny nonzero mean. The [65,000 mixed tests](frontier.log) had minimum raw and variance slack .01100 and .00672. The raw constant also appears by a different argument in [WS5b, line 212](../../ws5_tradeoff_bound/ws5b_continuous_bound/REPORT.md). Do not claim its first discovery here.

For commuting receiver letters, $\lvert B\pm C\rvert=I\pm BC$. Squaring the two scalar bounds and using the parallelogram identity gives $|u|^2+|w|^2\le1+d^2$. With the sign chosen as reported, $a\ge b'$, $a^2+b'^2\ge2$ implies $a\ge1$. Solving the quadratic with this branch gives the stated lower bound on $a$.

### 2.2 Passive fermionic rotations and strictness, lines 50–73 — PASS

The exterior power construction follows from antisymmetry. The two extreme sectors acquire phases $1,\det F$, so every sender pair works. This witness violates fixed number and, for odd size, definite parity. For $n>2$ a quadratic cannot connect complementary occupations. At each site opposite occupations average to one half, so all centered Majorana covariances vanish.

Parity permutes the unique product rays, globally fixing them or globally exchanging them. This gives exactly the longitudinal and equatorial cases. In the equatorial case the adjacent checks pair orthogonal Majoranas at every internal site. The parity fixes the last pair. The block determinant rule on holes is the cofactor identity with both ordering signs. Multiplying the stated three- and four-site vectors gives the claimed single phases. The three-site even hole vector has equal output magnitudes as $D$ reduces it to $(1,\omega,1)$ and $\bar F$ has the same magnitude property here. For four sites the single and complementary hole products are constant. I checked the odd examples also by pure covariance in both frames.

For $n\ge5$ a nonadjacent, nonwrap JW string has a zero diagonal branch expectation on an intermediate site and vanishing cross terms on an omitted site. Nearest and parity-reduced wrap edges have magnitude $1/4$. Fourier transforming the two orientations gives exactly the reported difference factor. For odd $n$ all differences occur at fixed sum. For even $n\ge6$ at least three occur and only one even or two odd residues can be forbidden. Each sum therefore forces a vanishing Fourier coefficient. This excludes a second equatorial cat. At odd $n$ the longitudinal parity alternative is impossible as well. The fixed-number extension at even $n>4$ uses column norm $1/\sqrt2$ in the half-filled minor. The two amplitudes together are bounded by $\sqrt2\,2^{-n/4}<1/\sqrt2$.

### 2.3 Gaussian gap, lines 75–92 — PASS

Orthogonal antisymmetric covariance splits into two-dimensional planes. Unit bilinear expectations force simultaneous occupation eigenstates, establishing the closed characterization used for compactness. Antisymmetrizing four distinct Majoranas in a paired basis gives the three Wick terms. Subtracting the on-site product leaves the signed determinant of the off-site block. Thus
$$
\sum_{j\ne s}|\operatorname{cov}(Z_s,Z_j)|
\le \tfrac12(2-2\langle Z_s\rangle^2).
$$
The sender denominator is $(1-z^2)+z^2(1-s_z^2)$. Divide the equatorial numerator against the first summand and the covariance square against the second, using $|\mathrm{cov}|\le1-s_z^2$. This proves the stated estimate including by continuity or $V=0$ at deterministic outcomes.

For a path bond the two equatorial singular directions can be chosen independently. The two-letter inequality gives $g^2\ge b_j^2+b_{j+1}^2-1$. Adjacent JW expansion costs $2(|A|+|N|)$. The centered letter Gram has squared norm $2n=8(a+b)$, since the unitary letter change supplies two blocks of each kind with factor two in entries. Both norms are passive invariants.

For edge coordinates $a_j$, the projected transformed edge at $k$ equals $(\omega-1)\omega^k\widehat a_{2k+1}/\sqrt n$ with unitary Fourier normalization. Thus even the bound $|\omega-1|\sqrt{\gcd(2,n)/n}$ holds. Both edge orientations double the input and output squared norms equally. The stacked projection estimate applies on the antisymmetric Hilbert space. Retaining one oriented path per frame costs $(1+\epsilon)a/2$ for $A$ and $b$ for $N$. Cauchy–Schwarz gives $4((1+\epsilon)/2+1)n/4=(3+\epsilon)n/2$.

Deleting the sender destroys at most two of $n-1$ bonds in each frame. Each remaining site is charged at most twice, giving $2Km(2-c_1-c_2)$ and at most **four** in total for connected covariances. The asymptotic deficit is at least $1/(4K)$, so the ceiling is **1.81966311989**. [Tests](physical.log) used exterior Fourier matrices through seven sites, random Gaussian rays generated by Majorana rotations, actual $Z$ covariances, bond norms and edge matrices for $5\le n\le89$.

### 2.4 Integer Fourier transform, lines 94–161 — PASS

**Three sites.** I expanded all eight input terms per output directly in $\mathbb Z[t]/(t^8+1)$. For every mask the two diagonal polynomials are the constant 32 and both cross polynomials are zero. The input is a cat by the high-bit sign. In the output the Schmidt plane contains a product vector because a homogeneous quadratic in two complex variables has a projective zero, including the identically zero case. Equal Schmidt weights allow that vector to be the first column. Each other marginal forces the second column's complementary pure ray. This proves the witness without a numerical optimizer.

**All larger sizes.** I checked the following exhaustive branch tree.

* Undoing $F_L$ removes the $db/L$ phase, leaving $D_4(z_b)F_4$. The low cat plane is the support of the reduced state, so every surviving column lies in it. Non-$Z$ tails give all columns because the prefix columns are orthogonal. With at least one $Z$, the supports are disjoint. With all $Z$, the two high Fourier columns have odd frequency difference and local orthogonality at only one of at least two sites. Rank two forces them to be the only product rays of the high plane, a contradiction. Otherwise there are at least four occupied indices.
* The even and odd $F_4$ blocks follow by summing over the first bit. The two orthogonal second-bit inputs give bases under either unitary block factor. A vanishing first-bit amplitude in the $X$ basis forces the split case, and a vanishing last-output amplitude in $Z$ does the same there. In the graph cases both maps are invertible. If a tail $Z$ occurs and the output splits, rotate each single branch at two free-bit values. The relative diagonal has distinct eigenvalues, so every present block is a coordinate ray. This requires an $X$ and a $Y$ eigenray from the same second-axis basis, impossible even when the two requirements come from opposite branches. A split input against an invertible output graph cannot accommodate a one-block column.
* For two graphs the two amplitude ratios have common-phase representatives $\lambda,-1/\lambda$. Hence each Hermitian factor has determinant $-1$. The extra input rotation has determinant one after removing its phase. The determinant-one intersection matrix must have trace $2\cos(\theta+\phi)$. After multiplication by $z^2$ the uncancellable first harmonics supply nonzero degrees one and three. Five roots are impossible. At four distinct angles the quadratic coefficient cannot vanish because every pairwise root product has positive imaginary part. A second harmonic must also occur, forcing transverse $w$. I get the same imaginary trace $\sqrt2(sv_x-rw_x\cos2\theta-rw_y\sin2\theta)$. Its four zeros force $r=0$ and $sv_x=0$. With a $Z$ second input axis, $v$ is longitudinal along the transformed $X$ direction, killing the real constant, impossible.
* A tail $Z$ now leaves exactly one free bit and two equal-increment pairs. For $s=0$ unitarity allows the within-branch inner products to be equated after removing the common scalars. Opposite probabilities sum to one in each block, giving $(1+\zeta^2)(1-\zeta)=0$ with $0<\arg\zeta<\pi/2$. For $s\ne0$, $B^2-I=2s(sI+w\cdot\sigma)$. A sinusoid in $2\theta$ would have two distinct extremal midpoints less than $\pi$ apart, or be constant with opposite nonzero prescribed values. Neither works. Complex conjugation after swapping the frames restores the same Fourier convention. Thus the other tail also has no $Z$ and the output is a graph.
* For a remaining split input all ratios are nonzero. Orthogonality makes the two ratios at a given site negative real multiples. After a common phase the first four signs require two sign changes. The real part of the first-row sinusoid cannot supply them. When $f_0=0$, reality in the second row gives $A+B'z^2-\bar B'z^4-\bar A z^6=0$. Four distinct $z^2$ force both coefficients zero. This handles the potentially lost coordinate-ray branch.
* Both graphs therefore require $L=4$ and the same axis restrictions in both directions. Direct projection of the full $16\times16$ Fourier matrix gave **all four** maps $e^{2\pi\mathrm{i}\,ij/16}D_jF_4D_i$ with $i,j$ binary labels. The two commuting endpoint readings have probability $1/4$ per cell since the first $X$ is unbiased on each branch and the last $Z$ probabilities are complementary. Tracing the other middle site kills coherence. Input low middle $Z$ goes to $X\otimes I$ or $Y\otimes I$ according to $j$. Its input mean is fixed at each $j$, its output mean reverses with $i$. Since the second output axis is non-$Z$, $\delta'=0$. Reversal gives $\delta=0$.
* Both middle marginals are now maximally mixed and the conditional rays pure. Changing both unbiased labels reverses the relative phase twice, giving the same input ray at 00 and 11. I multiplied out the Hadamard, controlled-$i$, Hadamard and swap factorization. Preserving row orthogonality through the controlled phase forces $M_{11}\bar M_{01}=0$. Equal row and column norms then force diagonal or antidiagonal support. Pulling the parity back gives $X\otimes Z$ for one label and $\pm Y\otimes Z$ for the other. Anticommutation excludes that common ray.

Compactness yields strictness at each finite size. There is no quantitative uniform QFT gap in this proof.


### 2.5 Exact wall counts, lines 163–183 — PASS

The long-chain result is attributed to [WS5a](../../ws5_tradeoff_bound/ws5a_exact_records/REPORT.md). I checked the compressed Pauli argument separately. Deterministic checks give zero rectangle XOR. The zero margins at row zero and column $k$ force the claimed zero subrectangle. The suffix rule gives $s_jt_i$ strictly below the diagonal. A violating count has $2d\le m-3$. On $[2,m-1]$ at most $2d$ input-bond candidates are spoiled. On $[2,r-1]$ the $m-r$ missing terminal inputs cost no candidates, giving the second strict inequality. If no ordered pair exists, the $m-2$ requirements on opposite sides of $\max A$ each fail, yet each hole spoils at most two. The index at the split cannot spoil three because that position itself is omitted.

A short bond preserving all pair checks on a marked sublist with an untouched site must commute with each touched marked endpoint. With both touched and marked this would make the label deterministic. If the label vectors agreed up to sign, opposite marked letters would commute on the state, contradicting the ordered pair. A longitudinal output sender forces a longitudinal input sender by the rectangle and would give that forbidden equality. If $R$ preserved input checks, rectangles would make the positive input $s_j$ constant. A marked input bond forces one, then the output bond below $r$ contradicts column constancy. Reversal plus Hadamards interchanges the partitions when both terminals are marked, allowing relabelling the checked terminal as sender. For $i\le k-2$ a short output bond would preserve the input sublist by comparison with $C_k$, and hence all checks since it touches only that sublist. The corresponding input statement for $j\ge2$ uses $B_0$. If no $A$ lies in $[2,k-2]$, the covering cost $k-3\le2(d-h)$ forces $h=0$ and equality, requiring only output holes. The final interval with no ordered output-before-input would require at least $k-4$ holes there plus $h$ outside. This exceeds $d$. I also checked all candidate hole patterns for $7\le m\le13$.

For short sizes I enumerated all native words including omissions and recursively checked compatible pulled-back checks, pruning on the joint binary span. The exclusion of a sender singleton is necessary even when signs are free. Existence follows by isotropic completion as in §1.6 above. The direct column witnesses independently give the lower bounds.

| $n$ | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|
| Exact maximum | 4 | 6 | **7** | **8** | **10** |

The four-site phase and all three signed output checks pass. The other words retain exactly the claimed output sites by prefix substitution. See [exact counts](paulis.log) and [direct vectors](operators.log).

### 2.6 Continuous wall ceiling, lines 185–235 — PASS

**Averaged bonds — PASS WITH MINOR FIX.** Take the growing-pair limit $N\to\infty$. The selected limiting receiver letters ensure $|u|,|w|$ are at least the respective raw correlation lengths. A sign change leaves these lengths intact and is carried into $q_0$. When $D\ge3/4$, $4K(e_B+e_C)/3\ge1$. Otherwise measuring the sender along the common sum gives the stated simultaneous error bound. The conditional two-site product projector has failure probability at most the sum of the two local failures. For a pure state the expectation difference against a contraction is bounded by the trace norm $2\sqrt{1-p_0}$. Squaring and convex mixing preserves the bound. Because both eigenvalues flip together, the reference bond value is independent of the sender outcome. Measuring the sender and the **other** bonds is legitimate without measuring $B,C$ jointly with their own bond.

In particular, put $T=E\bar X^2$, $c_i=E[E(X_i\mid r,X_{-i})^2]$. Direct expansion gives
$$
T\le4/N+\frac{N-1}{2N}\left(N^{-1}\sum_i c_i+N^{-1}\sum_i E Y_i^2\right).
$$
The last mean differs from $T$ by $O(1/N)$ uniformly. Moving $T/2$ to the left leaves $2(2-|u+w|)$ in the limit, without another factor two. Now $2D/(1+\sqrt{1-D})\le4D/3$. Variance is bounded by this second moment about $q_0$. For clarity the convergence in the statement at line 189 must include growing $N$, as in the application. A fixed single bond on a perfect computational GHZ has variance one for an $XX$ bond at $n\ge3$, despite zero record deficits when the pair is a proper subset with the sender outside.

**Transverse strings.** At separation at least two the pulled-back output letter either misses the earlier input or contains $X$ on the later input. This works for every linear combination in the indicated planes. Within a frame different sites commute, so both correlations used as colors are real. Fix both precision and requested list size first. The finite-color thinning argument then provides them, and diagonal extraction costs no density assumption. With group size $a$, the common off-diagonal value cancels in each difference norm squared up to $O(1/a)$ and the color error. Only the rightmost factors may be substituted on the state. The sequence
$AD=DA\simeq DC=CD\simeq CB=-BC\simeq-BA=-AB\simeq-AD$
uses exactly that rule. Thus $2\|AD\psi\|\le2\|(A-C)\psi\|+2\|(B-D)\psi\|$. The commuting contractions imply $t^2\le t+2\|AD\psi\|^2$. This proves the claimed limsup, including for the centered variances.

**Combination.** If unboundedly many bad indices existed one could first separate by a bounded thinning, then select common limits of all needed marginals and axes by compactness, and still extract the Ramsey lists. No exchange of a spatial mean with an unproved translation-invariant limit occurs. A direction's variance contribution is the squared connected covariance divided by sender variance. Replace the sender by its limiting axis on that list, average by linearity and apply centered Cauchy–Schwarz. If sender variance tends to zero, $V\le4pq$ removes the apparent singularity. The chosen limiting transverse letter captures that entire component, with zero component arbitrary. Input group one and output group four share limiting data. $X_j$ becomes the output $XX$ bond starting at $j$, and $Z'_j$ becomes the input $ZZ$ bond ending there. Both groups use disjoint bonds, with all own-sender intersections removed. Hence every limiting configuration has $Kg_j\ge1$. For fixed tolerance the number of exceptions is bounded, although no useful bound is supplied.

Each deficit occurs once centrally and twice at weight $4/3$, giving $11/3$. Therefore the deficit is at least $3/(11K)$ and the ceiling is **1.80326885806**. The [finite WS5b estimate](../../ws5_tradeoff_bound/ws5b_continuous_bound/REPORT.md) is an imported result, with its floor and strict inequality as quoted. The new Ramsey proof supplies no finite crossover.

### 2.7 Prefix and JW variants, lines 237–249 — PASS

Bare lowering letters on distinct sites commute and their nonzero fermionic products anticommute, so a common unitary cannot implement that substitution. Inverting a prefix swaps frames. Finitely many interleaved chains have boundedly many ends, and one chain must contain unboundedly many bad sites in any proposed violation. The preceding proof allows the others as exterior.

For lengths one to three, $Z,ZX,ZYX$ work column by column up to phase. On the longer chain at length at least four the pulled-back site-2 algebra misses site zero. Its output branch observable compresses diagonally between input columns and has eigenvalues $\pm1$ on their image. This forces individual column mapping. A gate that entangled its cut could not be undone by gates confined to the two sides. Therefore each original edge needs a $Z$ control or $X$ target, since the earlier phase on the target preserves $X$ status. Consecutive $Z$ loses the completed target label. An $X$ forces an $X$ suffix and a final $XX$ loses the control label. At most one initial $Z$, one intermediate ray and one terminal $X$ remain. This proves the threshold through six versus seven and above. The conjectured continuous wall value and fitted finite QFT optima remain open.


## 3. Worker 3 — Golden–Thompson upgrade

### 3.1 Measurements and trace induction, lines 7–98 — PASS

The two dimension caps use different facts. The receiver entropy bounds by $\log_2 d$. After purifying the sender–receiver state, data processing bounds the outcome information by $S(jR)=S(S)\le\log_2 q$. Refining effects reduces the conditional cost by concavity. At fixed rays the cost is linear and dependence of more than $q^2$ Hermitian effects supplies a trace-preserving two-sided perturbation. Compactness of the trace-one density graph augmented with the continuous weighted cost gives a finite representative even for a general POVM. Eliminating weights then proves attainment, allowing zero padding. Equal-label GHZ gives the stated lower bound for $q=d$ and its embedding for $q\le d$.

For $x>0$, the regularized eigenvalue exceeds $ux$ by $\ell(1-x)$. Thus (2) follows with loss $R$, including pure states and zero-probability blocks. In the scalar proof of Golden–Thompson the diagonal Schur entries obey the norm-square bound, then scalar Jensen on the positive matrix bounds their powers. Cycling $Z^\dagger Z$ gives the dyadic recurrence. The two Taylor remainders each cost at most $a^2e^{a/p}/(2p^2)$ and telescoping yields the stated limit.

The compression isometry satisfies $V^\dagger V=I$. The Schur complement gives
$V^\dagger(X+tI)^{-1}V\ge(V^\dagger X V+tI)^{-1}$.
The **minus** inverse in the log integral therefore gives $K_j\le G_j$. Strict positivity comes from smoothing. Scaled concatenation makes the same statement true for convex-hull centers. The first trace inequality follows from eigenvalue ordering after adding the same $H\otimes I$. The second is Golden–Thompson. Partial tracing $e^{G_j}=W_j$ gives $I_q$, including identities on earlier receivers. This proves the trace recursion for noncommuting terms. It does not require $e^{K_j}\le e^{G_j}$. I checked 600 noncommuting compressions and trace steps in [operators.py](operators.py).

### 3.2 Covers, lines 100–140 — PASS WITH MINOR FIX

* **A — PASS.** The scalar shift reduces the operator radius to $L/2$ in real dimension $(qd)^2$. The standard disjoint-ball ratio gives the stated cardinality with actual family centers. The qudit specialization $L=\ln(1+d(n-1))$ follows at $\varepsilon=1/n$.
* **P — PASS on its stated axis domain.** Away from coincident logs the sender traceless components recover the axis up to sign. The two Bloch parameters are then identifiable, yielding eight generic real dimensions. Antipodal cap pairs of chord radius $r/2$ have combined area $\pi r^2/2$. The two receiver nets cost $(1+L/h)^6$. The block log perturbation is at most $2h$, and the axis perturbation at most $Lr/2$. The prescribed split gives $3\delta/4+\delta/4$. Repeat **$0<\delta\le2L$** alongside the specialized formula so $r=\delta/(2L)\le1$. This restriction is implicit upstream. Arbitrarily large $\delta/L$ would even make the printed size less than one, for example $\delta/L=100$. Alternatively cap $r$ at one and use the unspecialized size. No reported parameter violates the domain.
* **Q — PASS.** The radial and tangential eigenvalues of $\nabla^2 f$ are $\mathrm{sech}^2|v|$ and $\tanh|v|/|v|$, both between zero and one. The first-order error is at most $\varepsilon h$ because $\nabla f=(1-\varepsilon)b$. The softplus in $h$ has value $R$ and derivative $\varepsilon$ at zero and is convex. After log rounding the sender expectation is affine with slope norm at most $L/2$. Maximizing **after** rounding the logs can only help. Rounding that new maximizer costs $Lr^2/4$ since the chord square equals twice one minus the cosine. A sign swap just exchanges the two net logs. Validity requires normalized logs, not consistency with new conditionals. Hence the full loss is $\ln(1+e^{2h-L})+h^2/2+Lr^2/4$.
* **V — PASS.** Frobenius radius is at most $L$ in dimension 16. For $x=4L/h\ge1$, integrate $16y^{15}$ from $x-1$ to $x+1$ to obtain the shell bound $32(1+x)^{15}$. The support point exists by compactness and the ray length is at least $L$. Metric projection gives $\langle P+tu+e-A,P-A\rangle\le0$. Completing the square gives the loss $h^2/(4L)$ because the density has Frobenius norm at most one. The finite convex combinations retain a normalized dominator. [Independent tests](operators.log) include Q perturbations and exact face searches for projection onto triangular sub-hulls.

### 3.3 Incoherence, Theorems 1 and 2, lines 142–175 and 264–275 — PASS

The two-frame GT comparison yields $\ln(q^2 z_U)$ and $D=qd^m$ removes exactly one of the two $m\ln d$ terms when substituting $z_U=T/D$. Solving before the $Z_A Z_B$ relaxation gives the printed unnormalized threshold. The eigenbasis choices are fixed for each center. Dependence between squared overlaps is harmless because the positive part is convex with deterministic weights. For **$0\le a<s\le1$**,
$$
(s-a)\Pr(z_U\ge s)\le E(z_U-a)_+
\le\int_a^1(1-x)^{D-1}dx=(1-a)^D/D.
$$
The geometric tail follows by conditioning the exponential numerator on the other coordinates. The stationary point $a=(Ds-1)/(D-1)$ is the unique minimum for $1/D<s<1$. This yields exactly $T_H$ after the center union with no $D^2$. Minor domain edit to line 170 is to write $a\le1$ explicitly. If read literally for $a>1$ and odd $D$, the printed right side is negative although the event is empty. Use $(1-a)_+^D$ for arbitrary $a<s$. No application takes $a>1$.

At $n=20$ the Q loss estimate is at most $2e^{.1}/400+(1+1.5\ln20)/20<.281$, and V at most $.005+1/(120\ln20)<.008$. Both decrease thereafter. The inequality $1+12n\ln n<n^3$ follows from increasing $n^2-12\ln n-1/n$ there. The log-size bounds give the advertised $B$ range. $H\le1.15B<120n\ln n<2^{n-1}$ also supplies $D\ge2B$. Hence (1) yields exactly the claimed constant $240e^{.3}$ inside the logarithm. I checked both schedules for 20 through 1000 and two larger sizes. The separate failure budgets must be kept separate as the author states.

The formula-only lower bound also holds. In the small-loss branch $L>1$, A/P meshes are at most $n^{-1/4}$, Q has $h\le n^{-1/8}$, and V has $4L/h>n^{1/8}$. Each log cardinality allowance is at least $3\ln n/4$. Apply monotonicity at $B=n\ln n$ before using the small-argument inequality, even if the actual $B$ is much larger. The two-bit cap does not spoil the result. This is a limitation of these formulas.

### 3.4 Three obstructions and fragment repair, lines 177–224 — PASS

[Independent high-precision calculations](certificates.log) gave the following.

| Test | Recomputed value | Consequence |
|---|---:|---|
| Trine, first partial-trace diagonal | 1.010985140313521 | Direct $\operatorname{Tr}_j e^{K_j}\le I$ **DISPROVED** |
| Universal lower bound on projective mean conditional entropy from 1,000 cells | 0.4852243789645754 | All projectors lose to the displayed three effects |
| Three-effect mean conditional entropy | 0.4826754475310351 | Projective sufficiency **DISPROVED** |
| Four-dimensional relative trace | $88/15,\ 56/15$ | Subtracting $\ln d$ universally **DISPROVED** |
| Smoothed relative trace | $66376/11869,\ 44776/11869$ | Failure persists |

The trine effects sum to identity, the complementary input projectors give conditional label probabilities $0,1/2,1$, and the two log blocks differ by conjugation by $Z$. I exponentiated the real block directly. In the second example the determinant condition is $t^2<z$. The squared Bloch radius has derivative $2[bz+(z^2-t^2)x]>0$ throughout. Thus the two opposite endpoints of each interval really do lower-bound the two summands simultaneously. The weights sum to one with vanishing mean direction. I used the exact endpoint entropy zero. The fragment calculations use rational arithmetic.

For the proposed repair, GT bounds $\sum p_at_a$ by $d$ without any commutation of the logarithms. Concavity of $\ln$ then costs at most $\ln d$. The relative expectation gains the nonnegative marginal relative entropy. The maximally mixed countertest by Jensen forces $\operatorname{Tr} K/(qd)\le-\ln d$, excluding replacement by $-\ln q$ when $d>q$. Large blocks remain outside any useful improvement by this particular argument.

### 3.5 Designs, lines 226–269 — PASS

Both tensor-power test projectors have HS norm one. The additive, diamond and CP upper conventions in the report give the stated moment errors with their specified normalizations. Integration gives $\mu_k=1/\binom{D+k-1}k$. Jensen before Markov permits the same single moment for $z_U$. Solving the pair union inequality gives exactly $\varepsilon_*(k)=s^ke^{-B}-\mu_k$. The consecutive ratio is $(k+1)/[(D+k)s]$. Equality of two consecutive minima at an integer crossing causes no missing first hit. An additive constant in the numerator increases that ratio, so the stopping rule remains safe for fixed additive error.

The numerical inequalities $H\le1.15B$ and $(\ln B+2)(\ln B+4)\le B$ hold at 64 with derivatives preserving them. At $k=\lceil B\rceil$, $H-k\ge\ln B+3$, giving the stated $\ln B+2$ lower bound on $k\ln(H/k)$. The integral upper bound for $\ln k!$ then gives log ratio below $-B-\ln2$. For $k\le B/4$, $H(1+k/D)\le1.15B(9/8)<2B$. The decreasing lower log bound reaches $-B\ln(8e)/4>-B$. Thus $B/4<k_+\le k_{1/2}\le\lceil B\rceil$. This is a minimum for the specified Markov certificate only.

### 3.6 Circuit citation audit, lines 277–290 — PASS WITH MINOR FIX

[Haferkamp, Definition 2 and equations (9)–(12), pp. 4–5](https://arxiv.org/pdf/2203.16571#page=4) explicitly uses periodic boundaries and prints all three constants as quoted. The factor $4\ell$, the ceiling $\ell=\lceil2.5\log_2(4k)\rceil$ and the direct $1/[\ell(5e)^\ell]$ agree. **The original source has a convention discrepancy.** [Brandão–Harrow–Horodecki, p. 4](https://arxiv.org/pdf/1208.0692#page=4) samples from $n-1$ bonds. [Equation (28) and Lemma 16, p. 13](https://arxiv.org/pdf/1208.0692#page=13) define an open sum but print $n$ in the gap identity. [Equation (51), p. 17](https://arxiv.org/pdf/1208.0692#page=17) uses $n$ terms. For a uniform open chain the correct denominator with the unscaled open sum is $n-1$. At two sites the one open Haar step is already the Haar projector, making the mismatch immediate. [Lemma 18 and equation (41), pp. 14–15](https://arxiv.org/pdf/1208.0692#page=14) contain the advertised reduction and local constants. Avoid saying the two conventions coincide.

For the worker's ring the one-step operator is exactly $I-H_{\rm ring}/n$, a positive average of local Haar projections. The common invariant space is the Haar space since adjacent two-site gates generate the full unitary group. Thus $g_k=1-\Delta_{\rm ring}/n$. Even using the open-chain Hamiltonian bounds, adding the closing positive term leaves that kernel unchanged and cannot lower the gap. Use
$\Delta_{\rm ring,n}\ge\Delta_{\rm open,n}\ge\Delta_{\rm open,\ell}/(4\ell)$
when the reduction applies. This avoids inferring a ring-to-ring reduction merely by adding a bond on *both* sides. For smaller $n$ use the direct bound. With $\ell_c=\min(n,\ell)$ the stated $J=4n\ell_c^2(5e)^{\ell_c}$ is sufficient. The proof needs the norm on the orthogonal complement, so it need not count permutation vectors as independent at arbitrary moment order.

Independence and the two-sided fixed Haar projector give a power of the one-step difference. Equation (6) follows upon taking logs of $s^{k_{1/2}}e^{-B}/2$. The exponent $2.5\log_2(5e)\simeq9.4116$ is below ten. No change to the serial depth or polynomial scaling is needed. This verifies the citation and deduction, without claiming an independent proof of the imported many-body gap theorem.

### 3.7 Finite ceilings, lines 292–350 — PASS

I entered the decimal parameter tuples independently, used 115-digit arithmetic with stable exponential differences, and rounded upward only at the end. The baseline log column is the rounded-up log base two of the failure estimate. A dash means that the baseline does not certify the requested probability.

| $n$ | Baseline log | Baseline | A | P | Q | V |
|---:|---:|---:|---:|---:|---:|---:|
|20|2127|—|1.706775|1.665634|1.619754|1.666283|
|30|2251|—|1.486859|1.459229|1.428738|1.459451|
|50|−438|1.408765|1.305451|1.288740|1.270518|1.288738|
|100|−25653|1.222667|1.162593|1.154141|1.145061|1.154066|
|200|−158920|1.120861|1.086479|1.082206|1.077674|1.082138|

| $n$ | Q $(k_+,b_*,k_{1/2})$ | Q design | V $(k_+,b_*,k_{1/2})$ | V design |
|---:|---|---:|---|---:|
|20|1416, 15542, 1423|1.620313|2671, 26876, 2679|1.666674|
|30|2298, 46593, 2307|1.428956|4373, 84608, 4385|1.459574|
|50|4157, 163875, 4169|1.270594|7887, 303627, 7903|1.288781|
|100|9174, 809873, 9192|1.145080|17296, 1511055, 17319|1.154076|
|200|19991, 3741426, 20016|1.077679|37455, 6975985, 37488|1.082141|

The fixed-$4n^2$ comparison and all ten rounded $T_H$ entries also agree, including the two V failures. I checked each order against its predecessor using high-precision log gamma. The log-coordinate Hessian determinant in the report is correct since $L-2h\ge2$ and $1-p>1/2$. The remaining terms are convex in those coordinates. Secants of the increasing concave log threshold minorize it on each subinterval. A tangent to the resulting convex function is a lower bound on the full box even if its base point is outside that subinterval. My separate geometric subdivision and tangent checks reproduced the $10^{-6}$ box tolerance in all 20 cases. These are high-precision numerical cross-checks, not a second directed-rounding certificate. They establish no claim about a larger parameter domain.


## 4. Worker 4 — locality, dynamics, QRF and brickwork

### 4.1 Recording convention and graph locality, lines 5–58 — PASS

For the imported qubit reduction the relevant equality is with positive sender entropy, which can be below one. Equality under discarding the exterior gives a recovery channel for the pure environment ensemble. For two nonorthogonal rays the Stinespring environment of the recovered identity on these rays must be the same on both, by preservation of their nonzero overlap. The discarded exterior is then independent of the label. For full recording the other receiver cannot be informative in any basis in this case. More explicitly, the receiver supports cannot be orthogonal, since the original rays are nonorthogonal. Their intersection must be zero. Otherwise a common pure component of positive weight would have to be sent to both distinct pure rays by recovery. In dimension two both receiver states must therefore be pure. The two environment rays factor and have the same exterior ray. The entire state then factors off the other receivers. Orthogonal environment rays at equality instead give perfect local discrimination. Distinct checks force the common axis. This recovers the stated full-record reduction for $m\ge2$. A unit normalized score additionally requires balanced weights.

Conjugating by each CZ toggles the other endpoint's $Z$ bit iff the local $X$ bit is present. Composition yields the invertible binary shear and forbids cancellation between distinct Pauli words. TFIM gives the maximum of bond and closed-neighborhood supports, including the empty graph cutoff. Two transverse letters leave both endpoints and outside neighbors occurring an odd number of times. One transverse and one longitudinal toggle just the longitudinal endpoint in the neighborhood formula. These calculations give all three support lists, the TFIM bandwidth bounds and generic range bound. A disjoint nearest-neighbor layer can enlarge either end by at most one.

Complementation flips both adjacency entries outside a bond, leaving the XOR unchanged. If a remote column changed across a bond, that bond support would exceed $R$. Hence for $j-i>R$, $A_{ij}=A_{0j}=A_{0,n-1}$ by propagating along the two coordinates. The far triangle is constant, proving $\min(L,\bar L)\le R$ and the claimed converse up to the stated factor. On a complete graph, CZ on the endpoints maps $XX$ to $YY$ with **positive** sign and conversely. The external $Z$ strings cancel. $ZZ$ is unchanged. TFIM instead reaches weight $n$.

Exactly $(n-r-1)(n-r)/2$ edges are forbidden at bandwidth $r$ for integer $0\le r<n$. The XXZ union over complements costs two. Bounded bandwidth gives bounded overlap congestion for swap routing. Local output rotations preserve exact support spaces. Input Hadamards on TFIM give the claimed exception, and generic coefficients remain generic under fixed invertible changes. A computational cat before the diagonal graph gate, with inverse input dressing, always works. I enumerated all **33,866** labelled graphs on two through six sites and checked signed dense conjugation through four, including every two-site coupling on each bond. See [operators.log](operators.log).

### 4.2 Path CZ on the star trajectory, lines 60–88 — PASS

The comparison uses the transformed preparation as well as the commuting Hamiltonian. In frame one the two conditional product rays have local overlap $C$. The receiver entropy is attained by the $Z$ measurement. Averaging the two terms with probabilities $\cos^2 Jt,\sin^2 Jt$ over a period gives $2-1/\ln2$ by differentiating the beta integral.

I reconstructed $e^{-it Z_0\sum Z_j}|+\rangle^{\otimes n}$ at $J=1$, applied path CZ phases and formed each actual reduced density matrix. [All 99 times per size](physical.log) at $n=4,5,6,7$ matched every absolute Pauli coefficient, including all zeros. For the analytic step, an unflipped receiver with an odd leftover $Z$ power contributes a sine and an extra sender $Z$. An even power gives cosine. A flipped receiver has no star phase difference on its bond and requires even leftover power. A receiver flip without the sender leaves an uncancelled neighbor. With sender flip only, the path supplies a $Z$ at 1, giving the sender $Y$ and the distinct $XZ$ entries. With both flipped, the odd unflipped counts are one at sites 1 and 2, three in the strict interior and two at the last site. The remaining sender and flipped-site parities pick $XY,YX,YX,XX$ respectively. This accounts for the special last site even at $m=3$.

Since receiver means vanish, the weighted squared conditional radii sum to $\|T_j^Tu\|^2/(1-a_y^2u_y^2)$. The entropy series bounds the information by this quantity. In $x=S^2,y=C^2$ the prehomogeneous Frobenius sum in line 88 has the correct multiplicities. Multiplying its degree $m-1$ terms by $x+y$ gives coefficients
$1,3,m+2,m-2,m-3$.
They are bounded in order by $\binom m0,\ldots,\binom m4$ at $m=4$, and the binomial increments dominate the subsequent increments by Pascal's rule. Higher coefficients are zero. This proves $a^2+\sum\|T_j\|^2\le1$ and hence $c_2\le1/m$. At $m=3$ the excess is $2x^2y$, and division by $1-xy^2\ge23/27$ gives the claimed $8/23$ correction. At zero only site 1 survives. At the peak only site 3 survives for $n=4,5$, and none for $n\ge6$. These bounds prove the average comparison for the stated star experiment.

### 4.3 Discrete reference changes and wall, lines 90–113 — PASS

For any composite or prime modulus the pivot map is bijective exactly with invertible pivot multiplier in this triangular family. Translation by $a_js$ sends the positive Fourier ket to itself times $\omega^{-a_js^2}$ by changing the summation variable. The multiplier permutes the computational labels bijectively and the terminal permutation preserves local orthogonality. Any sender reads $H(p)$, giving unit normalized scores exactly for uniform weights. [5,048 direct maps](physical.log) cover both pivots, all three-slot shifts, all units and the identity or swap for $2\le d\le9$. This includes the unshifted spectator and shifted swap conventions. The relative-position interpretation is for the specified equal-dimensional coordinates.

Binary parity subgroup tests follow from preserving the kernel of the all-ones functional under $M$ or $M^{-T}$. The stated fan-out row and column parities follow by summation. $Z_0X_j$ is fixed, unlike the computational GHZ witness under fan-out. For the wall, adjacent prefix strings cancel to a singleton, while a last-site $Z$ becomes global. The quoted WS5a/b statements match the prior reports. The upper comparison $1.991875$ uses $m\le8\lfloor n/5\rfloor$ for $n\ge5$. It is not inferred from the finite Pauli search.

### 4.4 Depth one, lines 115–138 — PASS

In spin-flip-real coordinates, the null cone $v^Tv=0$ is exactly the product determinant condition. The opposite is $\bar v$. Multiplying $V\bar v\propto\overline{Vv}$ by $V^T$ gives $M_V\bar v\propto\bar v$. Real and imaginary parts of $M_V$ commute by symmetric unitarity. A real orthogonal change diagonalizes both, so conjugation preserves each eigenspace. A simple eigenline has no null ray. A repeated eigenvalue gives $(a+ib)/\sqrt2$ from real orthonormal eigenvectors, and the output is null as well. The computational-basis spin-flip expression is similar to $V^TV$. My [magic-basis tests](physical.py) used 200 simple and 200 repeated spectra with random real left and right factors.

With three or more blocks, tracing one away leaves a two-block plane with exactly two product rays. This aligns columns and forces the gate test separately. With two pair blocks and balanced weights, each supported plane must be conjugation invariant before and after the gate. Equivalently it reduces $M_V$, and admits a real eigenbasis. Rephasing the images by half eigenphases makes them real. Passing to opposite bases gives mixing probabilities $\cos^2((\theta_i-\theta_j)/4)$ and its complement, with absolute difference $|\lambda_i+\lambda_j|/2$. The two amplitudes of one off-diagonal can cancel iff the imbalances match after allowed swaps. At endpoints equal zero summands already suffice. The other off-diagonal vanishes by unitarity. Distinct Schmidt weights instead force individual columns. One singleton can absorb the logical change for a balanced three-site ray.

The four specified magic phases give simple squared phases and no imbalance one. With spectators this disproves universal depth-one compatibility at $n\ge4$. The simple-spectrum discriminant argument and varying one eigenphase give the Haar-null statements, including accidental matches at four sites. I generated the four unsigned local double cosets by all pairs of independent axis permutations at input and output. Their disjoint sizes were $36,36,324,324$, exhausting $15\cdot8\cdot3\cdot2=720$. Signs add local corrections. All four representatives admit opposite pairs.

### 4.5 Depth two, lines 140–196 — PASS

Outer swaps and local rotations can be removed for **full** recording. A middle Clifford preserving the $Z$ line is diagonal up to a bit flip and phases, so it slides past CZ up to a local correction. The single-qubit Clifford action on the other two axis lines is transitive under this stabilizer. This gives the identity/Hadamard representatives. Missing bonds allow absorption at a free side.

At $n=6$ the endpoint last-layer readings touch only the outer first-layer pairs and miss the middle pair. At odd $n\ge7$ even the last two-site reading leaves a whole first-layer block untouched. The same separation persists at all larger sizes. Tracing that block kills interference, and each first-layer column yields independent endpoint outcomes. A nonnegative mixture of independent distributions supported on the diagonal forces each product distribution to be a single diagonal atom. Both atoms occur. Label projection therefore identifies the same column in the two decompositions. Each first pair is pure and split across distinct last blocks, forcing individual product factors.

The CZ determinant vanishes only with a computational endpoint. That endpoint remains an opposite $Z$ pair. For the other site to stay opposite, the off-diagonal of $Z$ in its input basis must vanish. Thus a site opposite in the middle must use the corresponding CZ axis, and a conflict cannot be such a site. Each active edge requires one opposite endpoint. Adjacent conflicts violate this requirement. Isolated conflicts are achievable with common middle $Y$ rays, since the opposite computational neighbor induces the relative $Z$ flip in either direction. Changing a $Y$ sign under $H$ preserves this property.

At five sites a zero joint endpoint cell makes one row deterministic and hence its pair product. For an identity or CZ on opposite rays, product in one column implies product in both. The site-0 marginal is diagonal in the other endpoint basis, so the remaining pure row is diagonal too. Positive marginals force alignment. With all four cells occupied, the projected three-site vector factors across both cuts. The central ray is row-only and column-only, hence common. Both inner bonds are active and require opposite axes on their outer endpoints. Correlation with the row at site 4 within each column forces entanglement across 34. If the axes aligned, holding site 3 fixed would apply the same $Z$ power to two orthogonal rays at 4, which cannot yield the same prescribed row ray. Reflection gives the condition at site 1. Hence only 111 can rescue an adjacent conflict. I get output indices **11 and 20** in the $YZYYY$ basis, complementary and balanced, for the given $XYYZX$ witness.

I tested compatibility by transforming the whole set of unsigned GHZ stabilizer spaces. For each axis word the even signed-label subgroup is fixed modulo signs, and the two transverse parity classes exhaust its GHZ completions. For $n\ge3$ an unused completion with a local singleton is excluded. Consistent signs can be chosen on any matching space. This independently tests the Pauli criterion. The continuous exclusion is supplied by the alignment proof.

| $n$ | Canonical cases | Exact failure | Decimal |
|---:|---:|---:|---:|
|3|5|0|0|
|4|13|0|0|
|5|34|162/625|0.2592|
|6|89|729/1250|0.5832|
|7|233|42363/62500|0.677808|

The [enumeration](paulis.log) matches the classification in **every** case. Uniform independent local factors conditioned on the representative give uniform double cosets since fibers have equal size. Eligible middle mismatches use independent endpoint factors even when the neighboring gates share a bond. Weighting by $9/10$ activity and $2/3$ mismatch gives the table. Disjoint triples each force a forbidden pair with probability .324 at $n\ge6$. The minimal three-gate obstruction has only site 1 missing in the output of the proposed witness. Thus $2m-1$ is exact by integrality and exclusion of full recording. The strict score gap need not be uniform.

For Haar gates the equations in squared eigenbasis coordinates have rank three with every triple of columns independent, since multiplying columns by $\lambda_i$ gives Vandermonde columns up to row permutation. The kernel has full support. Square roots modulo overall sign give eight candidates. I checked all eight at each sampled simple spectrum. The at most 64 combined input rays to the independent middle gate have zero probability of product output. For five sites the three- or four-cell support is connected. The common middle factor forces an ordered output pair of dimension four, opposite inputs have dimension four, and the unitary fiber has dimension six. The smooth 14-dimensional images are null in $U(4)$. Two occupied cells align. This closes the extra Haar branch.

### 4.6 Solver criterion and phase table, lines 198–267 — PASS for the mathematical claims

The nonempty two-list feasibility proof agrees with the symplectic completion above. At rank $n-1$ a logical Bloch direction perpendicular to both surviving singleton directions exists. The incidence ratio $1/(2^k+1)$ and the two-point union are correct. The omission of an empty frame is harmless only after witnessing a count above $m$, as the report specifies. Finite empirical means and optimization trends do not imply monotonicity.

The global Haar locality argument uses a nonzero analytic coefficient after spectral rearrangement for a fixed nonscalar Hamiltonian. For full recording, $2(2n+2)<2^{n+1}-2$ starting at four sites, so the incidence image is null. This counting argument does not provide the separate asymptotic score bound. The phase table is valid with the stated family, fixed ordering and full-record qualifications. The earlier all-depth four-qubit enumeration is external to this depth-two proof.


## 5. Worker 5 — Lean 4 audit

### 5.1 Build, dependency surface and scope — PASS

I inspected the nine modules under GT plus GT.lean and Audit.lean. I copied only sources, toolchain, lakefile and manifest to a fresh directory **inside Worker 06**. With the requested Elan PATH the toolchain reported Lean 4.20.0, commit 77cfc4d1a4f6, Lake 5.0.0-77cfc4d. Fresh builds and dependency audits succeeded. The [final log](lean_build.log) has 73 theorem outputs, partitioned as 23 without axioms, 12 with propext, 2 with propext and Quot.sound, and 36 with those plus Classical.choice. The three integer certificates and partition induction have no axiom dependencies. No global axiom, sorry, admit or native_decide was found. The manifest has no external packages. GT.lean imports Certificates, Witness and Rate, covering the remaining modules transitively. Audit.lean only prints dependencies. The warning switch suppresses the experimental tactic notice, without bypassing the kernel.

**The proved statement is conditional.** A type with no states or a zero set function could meet much of this interface. This is no contradiction because the conclusion is likewise relative to the supplied state and probability functions. A kernel axiom listing does not test the truth, existence or physical interpretation of bound parameters. I checked separately that the intended mathematical interpretation is coherent. No full real/complex/Haar instance is supplied in Lean. The skeleton implements the original projective trace proof and eigenvector union, not Worker 3's improved POVM or positive-part proof.

### 5.2 Field-by-field model check

| Module and fields | Adversarial check | Verdict |
|---|---|---|
| Scalar inherited CommRing, LE, LT, Div | Real arithmetic with totalized division suffices. divMul requires a strictly positive denominator. | **PASS** |
| refl, trans, lt_le, le_lt, lt_iff | Standard weak and strict real order. The last equivalence uses totality, valid over the reals. | **PASS** |
| plus, shift, times, cancel, positive | Addition, translation equivalence, nonnegative left multiplication, strictly positive cancellation and positive products have correct hypotheses. | **PASS** |
| castOrder, castStrict, divMul, divPos | Natural inclusion is strictly increasing. Division cancellation and positivity require positive denominators. | **PASS** |
| Analysis ln, exp, expPos, expOrder, expLn, expAdd | Natural functions with arbitrary total extension of log outside its domain. Inversion requires positive input. Exponential order reflection is valid. | **PASS** |
| lnOne, lnPos, lnMono, lnMul, tangent | Positivity above one, monotonicity from a positive lower argument and product on positives are valid. Tangent is $\ln(x/y)\le x/y-1$ multiplied by $y>0$. | **PASS** |
| Tower H, Site, zero, add, lift, site | Prefix Hermitians, admissible local terms, sender zero, addition, tensor identity and placement at the newest receiver. Site can depend on the fixed full context even though the prefix index varies. | **PASS** |
| Z, pair, partialExp, identity, traceWith | Respectively $\operatorname{Tr}e^X,\operatorname{Tr}e^Xe^Y,\operatorname{Tr}_{last}e^Y,I,\operatorname{Tr}e^X M$. Trace pairings are real by cyclicity and conjugation. | **PASS** |
| base, gt, contract, unit, normalized | Base trace is $d$. GT is an imported inequality. Contraction holds for arbitrary second Hermitian by partial trace. The identity pairing returns $Z$. Normalization is imposed only on site terms. | **PASS** for normalized projective terms |
| GoldenThompsonContext State, Axis, U | Full density matrices, projective measurements and full unitaries work. No nonemptiness or concrete encoding is proved in this interface. | **PASS** |
| view, place, push, pull | Sender reordering and its dual, conjugation of the state by $U$ and of observables by $U^\dagger$. The second sender view is applied after the push. | **PASS** |
| eval, χ, localLog | Use expectations on prefixes, one-receiver information in dits, and admissible smoothed block logs. The evaluation field ranges over **all** prefix lengths. For $r>m$ append fixed normalized spectator states, and for $r<m$ take partial traces. This realizes lift compatibility even outside the physically used range. | **PASS** |
| maxEig, dist, weight, overlap | Largest eigenvalue, operator-norm difference, exponentiated eigenvalues and squared matrix elements in preselected eigenbases indexed by $d^{m+1}$. Any fixed degeneracy resolution works. | **PASS** |
| evalZero, evalAdd, evalLift, evalPlace, evalPull, placeZ | Zero, linearity, consistency, the two dualities, and trace invariance are genuine identities. No equality of incompatible sender coordinates is assumed. | **PASS** |
| entropy | Explicit local premise at receiver index i.val with regularizer $\ln(m/(m+1))$. It follows externally from the conditional spectral bound and $S_j\le\ln d$. It is weaker than the sharper smoothed estimate in Worker 3. It contains no global two-frame conclusion. | **PASS** as an input |
| rayleigh, lipschitz, maxTrace | State expectation below spectral maximum, one-sided norm stability, largest exponential below the sum. Unit trace is needed in the intended model and is built into the domain of states. | **PASS** |
| weights, spectral, expansion | Nonnegative weights, exact single trace sum and exact double trace expansion. They contain no incoherence bound. Nonnegativity of overlaps is unnecessary for the upper comparison. | **PASS** |
| ProperNet count, size, center | Count is for entire tuples. A local proper packing in real dimension $d^4$ and radius $\ln(dn)$ at mesh $1/n$ costs $(1+2n\ln(dn))^{d^4}$. Raising to $m$ fits the exact budget. Each center uses admissible logs. | **PASS** |
| distance, cover, triangle | The local operator norm gives $n\,\mathrm{distance}\le1$ by maximal packing. Tensor identities preserve distance, permutations are isometric and the sum obeys the triangle bound. Covering all tuples is stronger than covering physically co-realizable tuples but is true for this product family. | **PASS** |
| Haar prob, empty, mono, union | Outer Haar probability handles all predicates, vanishes at empty, is monotone and finitely subadditive. Normalization is not requested or derived. | **PASS** |
| tail | For each fixed pair and indices, $\Pr(X\ge s)=(1-s)^{D-1}\le e^{-(D-1)s}$ on $[0,1]$ for $D>1$. At zero equality is harmless, at one the event is null and above one empty. No simultaneous tail is assumed. | **PASS** |

The strongest trap is **normalized**. Taking an unrestricted POVM sum of conditional logs as Site would make it false, as the trine calculation shows. The claimed projective model satisfies it by block exponentiation. A separately constructed normalized POVM dominator might be used externally with a corresponding entropy and cover proof. That extension is outside this Lean result.

### 5.3 Proof audit by module — PASS

* **Scalar.lean** transports numerals, successor, multiplication and powers by the cast laws. Sign and comparison lemmas move along those casts. The order rearrangements use translation and strict-order duality. Positive denominators are supplied for both division equivalences. The log power rule uses induction on a positive natural base. No real completeness is used.
* **Bounds.lean** identifies the log regularizer for $m>0$ and bounds $-m\,\mathrm{reg}\le1$ by tangency. The cutoff identity is $sD=4n^2$. Taking logs of $sd^2$ gives topLog. Adding both local lower bounds and the restored expectation bound, then dividing by $\ln d>0$, yields scoreCap. At $d=2$ this reduces to $m+3+(2\ln n+2-2m\,\mathrm{reg})/\ln2$. The constant ceiling follows by replacing $-m\,\mathrm{reg}$ by one.
* **Operators.lean** recursively sums over Fin via castSucc and last. Monotonicity, scaling and nonnegative totals justify the double spectral sum with the nonnegative weight product. The partition recursion invokes gt, contract, normalized, unit, then the smaller prefix. The entropy recursion uses the same indexing. step_one cancels $m>0$. two_frame_trace_ceiling obtains the largest exponential bound and uses nonnegative partition factors in the product step. No global partition or two-frame overlap inequality appears as a field.
* **Haar.lean** proves that each chosen center inherits the partition bound, and multiplies the distance sum by $n$ before bounding by $m\le n$. The finite union proof includes the empty Fin case. The six applications pay $t^2\,\mathrm{count}^2D^2$. Bad uses a weak threshold, whose complement gives the required one-sided overlap control. Two expectation errors of one each are restored after the spectral argument. The same event covers all states, both sender indices and both functions assigning receiver axes. Extracting a fixed net from Nonempty precedes sampling in the bound. Failure of Uniform implies Bad in the correct direction.
* **Rate.lean** uses the tangent at $2b$ and $n\ge(2b)^2$ for $b\ln n\le n$. For $2\le d\le n$, $1+2n\ln(dn)\le(dn)^2$, giving the factor four. With $b=4+8d^4$ the positive log cost is at most $n^2$, while $(D-1)s\ge2n^2$. This proves the stated $e^{-n^2}$ at the conservative onset and the qudit constant for $1\le t\le n$. A failure bound is all the abstract probability assumptions support.
* **Intervals.lean** takes logs of $pQ^{2000}\le qa^{2000}$ and applies the tangent at $Q=20{,}000{,}000$, so the multiplier really is 10,000. The reciprocal test gives the lower bound on $\ln2$ with the correct sign. Rounding the net base upward before taking its log is valid. Negative regularization is bounded on both sides.
* **Witness.lean** uses integer matrices $2\rho$ and $4e^K$, giving conditional projectors, the mixed marginal, trace four per conditional numerator, $4I$ after partial trace and total eight. Scalar exponential recovery and twice the occupied expectation give $2\ln(3/4)$. The occupied-atom information expression equals $2\ln2$. The entropy check at score one is $2\ln(1/2)\le2\ln(3/4)$. The information expression is explicitly written out. There is no general entropy evaluator or formal bridge from a physical state type in this example.
* **Finite.lean and Certificates.lean** are audited next. The three hard integer propositions use kernel reduction. The later scalar inequalities and probability implications depend on the abstract interfaces exactly as advertised.

### 5.4 Every Certificate field and the actual conclusion — PASS

The fields **hm** and **hp** require positive receiver count and positive integer cover base. **mesh** bounds $10^4\ln(2n)$ by $g$, **roundUp** gives $1+2ng/10^4\le p$, **net** bounds $10^4\ln p$ by $z$, and **sites** bounds $10^4\ln n$ by $l$. **small** gives $s\le1$. In **fail**, $32mz$ pays for two qubit nets, $(2n+k)6933$ pays for two eigenbases and the desired tail, $2l$ for all sender pairs, and $10000$ for $+s$ in $-(D-1)s=-4n^2+s$. The strict comparison gives $F<-k\ln2$. **margin** is an equality $100(m+3)+a=mr$, so no truncated natural subtraction is hidden. **score** gives
$$
100(2\ln n+4)\le a\ln2,\quad
\mathrm{scoreCap}\le m+3+\frac{2\ln n+4}{\ln2}\le mr/100.
$$
The generic finite theorem cancels a positive $m$ and uses binary_tail to identify the reciprocal power. AtMost bounds the **sum of means**, with quantifiers over a common original state, two sender choices and both arbitrary axis assignments. Failure is the negation of that entire universal statement.

| $n$ | $r/100$ | Strict failure bound | Integer fail slack | Integer score slack |
|---:|---:|---:|---:|---:|
|50|141/100|$2^{-400}$|57,086|11,570|
|100|123/100|$2^{-25000}$|4,024,942|479,610|
|200|113/100|$2^{-150000}$|60,501,268|1,238,110|

I recomputed every power comparison and both slacks with Python integers in [certificates.py](certificates.py). All three specializations are correct, including the factor $t^2$ for up to $n$ sender choices in each frame. No numerical conclusion is circularly assumed. Existence of the intended analytic model is an external mathematical argument, not an axiom-free Lean theorem about complex matrices.

## Replay and evidence boundary

From this directory run **sh verify.sh**. The [driver](verify.sh) checks the input hashes, runs each program with python3 -B and unbuffered output, builds a fresh local Lean copy with the installed Elan toolchain, checks the dependency histogram, and verifies the hashes again. It leaves its build copy in this directory. Each program starts with an explicit debug assertion. No worker Python module is loaded. All six completed successfully in the [full replay](replay.log).

| Independent source | Focus | Output |
|---|---|---|
| [frontier.py](frontier.py) | Entropy, scalar tables, receiver projections, single-unitary paths, polar swaps, residual weights | [log](frontier.log) |
| [paulis.py](paulis.py) | Exact wall search, GHZ space test, Clifford double cosets, sign inequality, biased branches | [log](paulis.log) |
| [adversarial.py](adversarial.py) | Symplectic prefixes, long-chain holes, ordered commutation, conditional averaging and Haar positive parts | [log](adversarial.log) |
| [physical.py](physical.py) | Cyclotomic QFT, conditional Fourier maps, Gaussian tests, time evolution, QRF and magic basis | [log](physical.log) |
| [operators.py](operators.py) | Explicit cats, graph support, noncommuting compression, Q rounding and V projection | [log](operators.log) |
| [certificates.py](certificates.py) | Finite ceilings, design orders, box checks, counterexamples, exact Lean arithmetic | [log](certificates.log) |

**Evidence limits.** The asymptotic verdicts rest on the arguments above. Random checks cannot certify uniform limits or Haar concentration. Exact integer and binary calculations are distinguished from floating-point matrix tests. High-precision decimal recomputation does not replace an outward-rounded proof. I reviewed the reported optimization evidence as feasible observations and did not rerun every worker's optimization archive or reproduce the prior WS5 and Astra projects. The circuit gap is an external theorem. The Lean project proves a conditional implication. None of these limitations changes the stated projective Pareto verdicts.

