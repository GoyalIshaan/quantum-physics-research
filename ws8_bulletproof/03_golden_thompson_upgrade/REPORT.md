# Two-frame Holevo exclusivity from conditional logarithms

## 1. Statement and scope

Consider two coordinate descriptions of the same density operator, $\rho$ and $U\rho U^\dagger$. In each description let a sender $S$ of dimension $q$ have $m\ge1$ disjoint receivers $E_j$ of dimension $d$, with $D=qd^m$. The tensor factors exhaust the system. For equal dimensions write $n=m+1$. All $n$ choices of sender per frame are allowed. More generally let $F$ be the number of fixed layouts per frame, including the choice of sender. Layouts are specified independently of $U$.

For each receiver measure the sender with effects $M_{ja}\ge0$, $\sum_a M_{ja}=I_q$. Write
$$
T_{ja}=\operatorname{Tr}_S[(M_{ja}\otimes I)\rho_{Sj}],\qquad
p_{ja}=\operatorname{Tr}T_{ja},\qquad
\rho_{ja}=T_{ja}/p_{ja}\quad(p_{ja}>0).
$$
The same definitions apply to the second description. With $S_2$ the base-two von Neumann entropy, set
$$
\chi_j=S_2(\rho_j)-\sum_a p_{ja} S_2(\rho_{ja}),\qquad
c=\frac1m\sum_{j=1}^m \max_{M_j}\chi_j .
$$
Use either rank-one orthogonal measurements (P) or all POVMs (V). Each $j$ optimizes independently. Denote by $C(U)$ the maximum of $c_1+c_2$ over **all density matrices** and both layouts. A bound on this maximum also controls common-axis scores. There is no entropy floor. All logarithms written $\ln$ and all operator exponents use nats.

**Theorem 1 (qubits).** For $q=d=2$, $F=n$, $n\ge20$, with Haar probability at least $1-2^{-100}$,
$$
\boxed{\displaystyle
1\le C_{\rm P}(U)\le C_{\rm V}(U)
\le 1+\frac{\log_2 n+\log_2\ln n+\log_2 240+0.3/\ln 2}{n-1}.}
$$
The same statement holds for the circuit distributions in §8 with the V parameters of §7. The finite-size bounds below improve the displayed constants. Each numerical column has its own $2^{-100}$ failure budget. To certify two separately optimized bounds jointly at this budget, use $101$ in place of $100$ in each calculation. The single V bound already controls both classes.

**Theorem 2 (finite dimensions).** Choose a local family from §4 with size bound $N$ and per-site loss $E$ in nats. For failure budget $0<\eta<1$, put
$$
 B=\ln(1/\eta)+2\ln F+2m\ln N,\qquad
 T_H=1+(D-1)(1-e^{-B/(D-1)}).
$$
With Haar probability at least $1-\eta$,
$$
\boxed{\displaystyle
 C(U)\le\min\left\{2\log_2\min(q,d),\
 \log_2 d+\frac{\ln(q T_H)+2m E}{m\ln2}\right\}.} \tag{1}
$$
In particular for $q=d\ge2$, take $F=n$, $D=d^n$, $\varepsilon=1/n$, $\delta=1/n$ and
$$
 L=\ln(1+d(n-1)),\quad N=(1+nL)^{d^4},\quad
 E=\ln(1+(d-1)e^{-L})+1/n.
$$
These formulas cover V and P. The lower bound is $\log_2 d$ for either class, by measuring the equal superposition $d^{-1/2}\sum_{a=1}^d |a\rangle^{\otimes n}$ in the computational basis in the first frame. The second score is nonnegative by entropy concavity. Divide (1) by $\log_2 d$ for a normalized score. For $q\le d$ the same witness embeds $q$ orthogonal labels in each receiver and gives $\log_2 q$.

These statements concern a specified pair of frames, with uniformity in the input and indicated layouts. They do not assert uniqueness among all possible factorizations. The rate is an upper bound. A matching lower bound on the excess over one bit is not assumed or established.

### Reduction of measurements

For any effect the operator $T$ is positive by cycling $\sqrt M$ inside the partial trace. If $p=0$ then $T=0$ and we assign $I_d/d$ to its conditional state. The weighted entropy is continuous there since $0\le p S_2\le p\log_2 d$. Also $\sum_a T_a=\rho_j$. The bound $\chi_j\le\log_2 q$ follows by purifying $\rho_{Sj}$ to $SjR$. Discarding $R$ cannot increase the Holevo information, by strong subadditivity applied to the classical outcome, $j$ and $R$. Before discarding, the Holevo information is at most $S_2(jR)=S_2(S)$. The bound by $\log_2 d$ follows directly. For the standard entropy facts see [Watrous, *The Theory of Quantum Information*, Chapter 5](https://cs.uwaterloo.ca/~watrous/TQI/TQI.double.pdf).

Refining an effect into rank-one summands only lowers the mean conditional entropy by concavity. For fixed rank-one rays $P_i$ and weights $w_i\ge0$ with $\sum w_iP_i=I_q$, that mean is linear in the weights. If more than $q^2$ positive weights occur, a real linear dependence of the $P_i$ gives a feasible direction of both signs. Move in a non-increasing direction to the first zero and iterate. Trace fixes $\sum w_i=q$, so an endpoint exists. For general outcome spaces take the scalar measure $\operatorname{Tr}M/q$ and its matrix density divided by $q$ (positive of trace one almost everywhere by scalar Radon–Nikodym in finite dimension). Its mean and the mean of its continuous weighted entropy functional belong to the convex hull of their compact joint graph. Indeed finite convex sums approximate the integral and the convex hull is compact by Carathéodory. Multiplying the resulting finite weights by $q$ recovers a finite POVM with the same cost. Refinement and elimination now apply. Thus **at most four rank-one effects suffice for a qubit**, with zero padding allowed. Compactness and continuity give maxima, also jointly with the input state. Section 6 shows why restricting to projectors can lose information.

## 2. Conditional logarithms and singular states

For $0<\varepsilon<1$ write
$$
 \sigma_a=(1-\varepsilon)\rho_a+\varepsilon I_d/d,\quad
 K_j=\sum_a M_a\otimes\ln\sigma_a,\quad K=\sum_j K_j .
$$
Suppress unused tensor identities. Define
$$
 \ell=\varepsilon/d,\quad u=1-\varepsilon+\ell,\quad
 L=\ln(u/\ell),\quad R=-\ln u=\ln(1+(d-1)e^{-L}).
$$
Equivalently $\varepsilon=d/(e^L+d-1)$. Then $(\ln\ell)I\le K_j\le(\ln u)I$. For an eigenvalue $x>0$ of $\rho_a$, the corresponding eigenvalue of $\sigma_a$ is $(1-\varepsilon)x+\ell\ge ux$. Simultaneous diagonalization gives
$$
 \operatorname{Tr}\rho_a\ln\sigma_a\ge -S_2(\rho_a)\ln2-R .
$$
Zero eigenvalues have zero weight. This includes pure conditionals and improves the loss $-\ln(1-\varepsilon)$. No logarithm of a singular matrix is required. Therefore for the chosen measurements
$$
 \operatorname{Tr}\rho K_j\ge(\chi_j-\log_2 d)\ln2-R . \tag{2}
$$
It suffices to find a local net witness $A_j$ with the same inequality and loss $E$ in place of $R$ for every optimizing measurement. Then $A=\sum A_j$ obeys $\operatorname{Tr}\rho A\ge m(c\ln2-\ln d-E)$.

## 3. Partition functions for projectors and POVMs

We use $\operatorname{Tr}e^{X+Y}\le\operatorname{Tr}e^Xe^Y$ for Hermitian $X,Y$. For completeness, Schur triangularization and scalar Jensen give
$|\operatorname{Tr}Z^{2r}|\le\sum_i|\lambda_i(Z)|^{2r}\le\operatorname{Tr}(Z^\dagger Z)^r$
for integral $r\ge1$. In the Schur basis each squared diagonal modulus is at most the corresponding diagonal of $Z^\dagger Z$, and raising a diagonal entry to $r$ is bounded by the diagonal of the $r$th power. For $Z=e^{X/(2r)}e^{Y/(2r)}$, cycling shows the last trace equals $\operatorname{Tr}(e^{X/r}e^{Y/r})^r$. Iterate down powers of two and take the Lie product limit. The limit follows directly since the one-step product and $e^{(X+Y)/p}$ differ in norm by at most $a^2e^{a/p}/p^2$, $a=\|X\|+\|Y\|$, by summing the exponential series from degree two. Telescoping $p$ factors bounds the total difference by $a^2e^a/p$.

For projectors $e^{K_j}=\sum_a P_a\otimes\sigma_a$, hence $\operatorname{Tr}_j e^{K_j}=I_q$. For POVMs use
$$
 W_j=\sum_a M_a\otimes\sigma_a,\qquad
 K_j\le G_j=\ln W_j,\qquad \operatorname{Tr}_j e^{G_j}=I_q . \tag{3}
$$
To prove the middle inequality, compress $X=\bigoplus_a(I_q\otimes\sigma_a)$ by the isometry $V$ with block rows $\sqrt{M_a}\otimes I_d$. Then $V^\dagger X V=W_j$ and $V^\dagger(\ln X)V=K_j$. The top block of an inverse dominates the inverse of the top block by the Schur complement. Apply this to $X+tI$ in a basis extending $V$ and integrate the difference using $\ln x=\int_0^\infty[(1+t)^{-1}-(x+t)^{-1}]\,dt$. This proves (3). It works for convex combinations of valid local $K_j$ as well, by concatenating the effects scaled by their convex weights.

Let $H$ be the previous sum on the sender and the first $j-1$ receivers. For any such new term $A_j$ with dominator $G_j$,
$$
 \operatorname{Tr}e^{H\otimes I+A_j}
 \le\operatorname{Tr}e^{H\otimes I+G_j}
 \le\operatorname{Tr}[(e^H\otimes I)e^{G_j}]
 =\operatorname{Tr}e^H .
$$
The first inequality uses ordered eigenvalues by the min–max principle. The second is Golden–Thompson. Induction from $H=0$ on the sender gives $\operatorname{Tr}e^A\le q$. In particular the proof needs no joint sender eigenbasis and no operator monotonicity of the exponential. The direct POVM partial-trace assertion fails in §6.

## 4. Four explicit local covers

All centers are fixed before sampling $U$. A cover need only attain the one-sided expectation bound of §2. The first two covers approximate in operator norm as well.

**A. Ambient operator norm.** In a real normed space of dimension $p$, a maximal $\delta$-separated subset of a family in a radius-$r_0$ ball covers it. The disjoint open radius-$\delta/2$ balls lie in the radius-$(r_0+\delta/2)$ ball. Translation invariance and volume scaling give at most $(1+2r_0/\delta)^p$ centers. A greedy construction terminates by this bound. In $\mathrm{Herm}_{qd}$ with operator norm, $p=(qd)^2$, in particular $16$ for two qubits. The unshifted radius is $\ln(d/\varepsilon)$. Centering at $-(R+L/2)I$ gives radius $L/2$, so
$$
 N_A=(1+L/\delta)^{(qd)^2},\qquad E_A=R+\delta .
$$
The centers belong to the valid family. Tensoring identities preserves the norm and the total error is at most $m\delta$.

**P. Product operator norm for qubit projectors.** Let $\tau=(X,Y,Z)$ be the Pauli matrices and $P_\pm(x)=(I\pm x\cdot\tau)/2$, $|x|=1$. All regularized receiver logs are
$$
 H(v)=v\cdot\tau-f(v)I,\qquad f(v)=\ln(2\cosh |v|),\quad |v|\le L/2 .
$$
Indeed the eigenvalue ratio of $e^{H(v)}$ is $e^{2|v|}$ and its trace is one. Thus the image has at most $2+3+3=8$ real dimensions and generically has eight. If $H_+\ne H_-$, the traceless sender components are $x_i(H_+-H_-)/2$, recovering the axis up to sign and, with the sender identity component, both logs. Locally a nonzero matrix coordinate of the difference fixes a smooth sign choice. Coincident logs collapse the axis.

Cover axes modulo sign in chordal distance $r\le1$ by a maximal separated set. Caps of chordal radius $r/2$ about both representatives of each axis have disjoint interiors. Each area is $\pi r^2/4$ by the spherical cap height formula, giving at most $8/r^2$ axes. Swapping logs absorbs a sign. Two Euclidean $h$-nets of the $v$-ball give
$$
 N(r,h)=\frac8{r^2}(1+L/h)^6 .
$$
Since $|\nabla f|\le1$, log approximation costs at most $2h$ in norm for the block diagonal operator. Changing the axis costs at most $Lr/2$ by $\|H_+-H_-\|\le L$. With $h=3\delta/8$ and $r=\delta/(2L)$, for $\delta\le2L$,
$$
 N_P=32(L/\delta)^2(1+8L/(3\delta))^6,\qquad E_P=R+\delta .
$$

**Q. Product cover with quadratic score loss (preferred for P).** Use the same $N_Q=N(r,h)$. For a conditional Bloch vector $b$, the log expectation is $v\cdot b-f(v)$. At the regularized $v$, $\nabla f(v)=(1-\varepsilon)b$. The Hessian has radial eigenvalue $\operatorname{sech}^2 |v|$ and transverse eigenvalues $\tanh |v|/|v|$, with continuous value one at zero. A move of length at most $h$ therefore loses at most $\varepsilon h+h^2/2$ in conditional expectation. The probability-weighted loss obeys the same bound. For qubits $R+\varepsilon h\le\ln(1+e^{2h-L})$ by the tangent inequality at $h=0$.

With the two **rounded** logs now fixed, the expectation as a function of the sender axis is affine, $a+b'\cdot x$, with $|b'|\le L/2$ by the norm bound on the log difference. Reoptimize this linear function before rounding the axis. Moving from a maximizer to the nearest signed axis costs at most $|b'|r^2/2$ by the unit-vector chord identity, also when $b'=0$. The new operator is a valid net witness regardless of whether its logs equal the conditionals for its new axis. Thus
$$
 E_Q=\ln(1+e^{2h-L})+h^2/2+Lr^2/4 .
$$

**V. Quadratic score cover for arbitrary qubit POVMs.** Work in real Frobenius geometry on $\mathrm{Herm}_4$. Let $\mathcal C$ be the compact convex hull of the allowed local logs with at most four effects and arbitrary regularized receiver states. It lies in the radius-$L$ ball about the same center as A since $\|X\|_F\le2\|X\|$. Take a maximal $h$-separated set on the concentric radius-$2L$ sphere, $0<h\le4L$. Packing radius-$h/2$ balls in the spherical shell gives
$$
 (1+4L/h)^{16}-(4L/h-1)^{16}\le32(1+4L/h)^{15}=N_V .
$$
Project those points onto $\mathcal C$ in Frobenius norm. For reduced density $W$, take $u=W/\|W\|_F$, and let $P$ maximize $\langle u,P\rangle$ on $\mathcal C$. Continue the ray $P+tu$ to the sphere, so $t\ge L$. For a net point $P+tu+e$ with $\|e\|_F\le h$, let $A_j$ be its projection. Differentiating squared distance toward $P$ gives, with $z=P-A_j$,
$$
 t\langle u,z\rangle\le-\|z\|_F^2-\langle e,z\rangle\le h^2/4 .
$$
Since $\|W\|_F\le1$, this proves $E_V=R+h^2/(4L)$. The convex-hull centers retain (3). This cover also works for projectors, though Q is smaller in the reported tests.

## 5. Deterministic incoherence and the Haar event

Let $\mathcal A$ be all sums of net terms over the allowed layouts, $|\mathcal A|\le FN^m$. For fixed $A,B'\in\mathcal A$ set
$$
 Z_A=\operatorname{Tr}e^A,\qquad
 z_U(A,B')=\frac{\operatorname{Tr}(e^A U^\dagger e^{B'}U)}{Z_A Z_{B'}} .
$$
Choosing eigenbases of $A,B'$ before sampling gives $z_U=\sum_{ij} w_{ij}|\langle b_j|U|a_i\rangle|^2$ with $w_{ij}=e^{a_i'+b_j'}/(Z_A Z_{B'})$, where primes on eigenvalues distinguish them from vectors. These weights sum to one. For any $\rho$, select the two witnesses from §2. Then
$$
\begin{aligned}
 m[(c_1+c_2)\ln2-2\ln d-2E]
 &\le\operatorname{Tr}\rho(A+U^\dagger B'U)\\
 &\le\lambda_{\max}(A+U^\dagger B'U)\\
 &\le\ln\operatorname{Tr}e^{A+U^\dagger B'U}\\
 &\le\ln(Z_A Z_{B'} z_U)\le\ln(q^2 z_U).
\end{aligned} \tag{4}
$$
If $\max z_U\le s$, substituting $T=Ds$ yields (1) with $T$ replacing $T_H$. This is where $D=qd^m$ is essential.

**Fixed-unitary test.** For the target $\log_2 d+\Delta$ the exact threshold on the unnormalized final trace in (4) is
$$
 \max_{A,B'}\operatorname{Tr}(e^A U^\dagger e^{B'}U)
 \le d^{-m} 2^{m\Delta} e^{-2mE}.
$$
A sufficient normalized threshold is $\max z_U\le 2^{m\Delta}e^{-2mE}/(qD)$. The same threshold on every squared eigenvector overlap suffices. These are certificates for this proof, not necessary conditions on the actual Holevo maximum. For qubits the target is $1+\Delta$.

**Haar estimate.** A fixed overlap squared $X$ has tail $(1-s)^{D-1}$ for $0\le s\le1$. Indeed a normalized complex Gaussian gives a uniform vector, so the first squared coordinate is a rate-one exponential divided by the sum of $D$ independent such exponentials. Conditioning on the other $D-1$ gives the tail by their Laplace transform. In particular it is at most $e^{-(D-1)s}$. A direct eigenvector union bound costs $F^2N^{2m}D^2$ events and permits $s=1-e^{-(B+2\ln D)/(D-1)}$.

A smaller threshold follows without the $D^2$ factor. For $0\le a<s$ convexity and tail integration give
$$
 \Pr(z_U\ge s)\le\frac{\mathbb E(z_U-a)_+}{s-a}
 \le \frac{(1-a)_+^D}{D(s-a)}.
$$
For $1/D<s<1$, differentiation minimizes this expression at $a=(Ds-1)/(D-1)$, giving $(1-a)^{D-1}$. Set $a=1-e^{-B/(D-1)}$, hence $s=T_H/D$. This is the smallest threshold certified by this optimized positive-part bound. A union bound over $F^2N^{2m}$ pairs now gives failure at most $\eta$. No independence between overlaps is used. This proves Theorem 2. The event precedes every state, measurement and sender optimization.

## 6. Obstructions and limits of the extensions

### A three-outcome POVM breaks the local partial trace

In the real computational plane use unit vectors $v_1=(1/2,\sqrt3/2)$, $v_2=(1,0)$, $v_3=(1/2,-\sqrt3/2)$, with $P_i=v_iv_i^T$, $M_i=2P_i/3$. They sum as effects to $I_2$. Take
$$
 \rho_{Sj}=\tfrac12[(I-P_1)\otimes |0\rangle\langle0|+
                         (I-P_3)\otimes |1\rangle\langle1|].
$$
The three probabilities of receiver label zero conditional on the sender outcome are $0,1/2,1$. At $\varepsilon=1/128$ their smoothed values are $a=1/256,1/2,1-a$. The two receiver blocks of $K_j$ are $A$ and $ZAZ$ with $Z=\operatorname{diag}(1,-1)$ and
$$
 A=\begin{pmatrix}x&z\\z&y\end{pmatrix},\quad
 x=(l+u)/6-2\ln2/3,\quad y=(l+u)/2,\quad z=(l-u)/\sqrt{12},
 \quad l=\ln a,\quad u=\ln(1-a).
$$
Write $c=(x+y)/2$, $b=(x-y)/2$, $r=\sqrt{b^2+z^2}$. The first diagonal entry of $\operatorname{Tr}_j e^{K_j}$ is
$$
 e^{c+r}(1+b/r)+e^{c-r}(1-b/r)\in(1.01098,1.01099).
$$
The interval follows by outward interval arithmetic in `verify_examples.py`. Thus the proposed order inequality fails even for conditional states produced by the measurement. Splitting one effect into two equal halves reproduces the violation with four outcomes. Equation (3) avoids it.

### Three outcomes can strictly beat all projectors

Here is an independently checkable two-qubit certificate. Set $b=3/5$, $z=2/5$, $t=513/1000$ and
$$
 \rho=\tfrac14[I\otimes(I+bZ)+t(X\otimes X-Y\otimes Y)+zZ\otimes Z].
$$
The $00,11$ block is $\tfrac12\begin{pmatrix}1&t\\t&z\end{pmatrix}$, positive since $t^2<z$. The other entries on the diagonal are $0,b/2$, and the sender is maximally mixed. For a rank-one direction with vertical coordinate $x$ the receiver Bloch vector is $(t n_x,-t n_y,b+zx)$. Its entropy is
$$
 f(x)=h_2\!\left(\frac{1-\sqrt{t^2(1-x^2)+(b+zx)^2}}2\right),
$$
where $h_2$ is binary entropy. This decreases on $[-1,1]$ because $bz>|z^2-t^2|$. For a projective pair take $0\le x\le1$ by relabeling. On $[i/1000,(i+1)/1000]$ its average is at least
$$
 [f((i+1)/1000)+f(-i/1000)]/2>0.48522\qquad(0\le i<1000).
$$
The final finite comparison uses directed intervals in the example script, with $f(1)=0$ evaluated exactly. The three effects $w(I+n\cdot\tau)$ with directions $(0,0,1)$ and $(\pm\sqrt{21}/5,0,-2/5)$ and weights $2/7,5/14,5/14$ sum to identity. Their mean entropy is $5 f(-2/5)/7\in(0.482675,0.482676)$. The marginal entropy is unchanged. Thus three outcomes strictly increase $\chi$ here. No claim that four are ever necessary is needed. For related work see [Shi et al., *On the optimal measurement for quantum discord of two-qubit states*](https://arxiv.org/abs/1110.6681).

### Larger receivers

For a qubit sender and $m$ disjoint $b$-qubit blocks, substitute $q=2$, $d=2^b$, $D=2^{1+bm}$ and the desired layout count in A and (1). The leading term becomes $b$ bits and the trivial cap is two. The obstruction is that the two marginal entropy allowances contribute $2m\ln d$ and the Haar overlap removes only $m\ln d+\ln q$. A receiver can really have entropy $b$ while recording exactly one bit. Use equal labels and conditionally uniform states on complementary half-dimensional subspaces. Each conditional entropy is $b-1$. Reducing the marginal allowance alone would break (2).

Consider $K_j^{\rm rel}=\sum_a P_a\otimes(\ln\sigma_a-\ln\tilde\rho_j)$ with $\tilde\rho_j=\sum_a p_a\sigma_a$. Already identical conditionals give $K_j^{\rm rel}=0$ and partial trace $d I_q$. Even subtracting $(\ln d)I$ fails in general. Take diagonal states in dimension four with probability rows
$$
 p=(1/8,7/8),\qquad r_0=(13,1,1,1)/16,\qquad r_1=(1,5,5,5)/16.
$$
These are realized by the corresponding classical sender–receiver mixture. For $\sigma_a=r_a$ the two partial traces on the sender diagonal are $88/15,56/15$. With common smoothing $\varepsilon=1/16$ they are $66376/11869,44776/11869$. Both first entries exceed four.

An outcome-dependent repair for projectors subtracts $\ln t_a$ from each block, $t_a=\operatorname{Tr}\exp(\ln\sigma_a-\ln\tilde\rho_j)$. This gives exact local normalization. Golden–Thompson gives $\sum p_at_a\le\operatorname{Tr}(\sum p_a\sigma_a)\tilde\rho_j^{-1}=d$, hence $\sum p_a\ln t_a\le\ln d$. The relative expectation before repair is at least $\chi_j\ln2-R$ by (2)'s conditional estimate and nonnegativity of $D(\rho_j\Vert\tilde\rho_j)$ (equivalently scalar log-sum after diagonalizing both states and weighting by squared basis overlaps). This recovers the same worst-case loss. For identical maximally mixed conditionals, any Hermitian $K$ with $\operatorname{Tr}_j e^K\le I_q$ obeys $\operatorname{Tr}K/(qd)\le\ln(\operatorname{Tr}e^K/(qd))\le-\ln d$ by scalar Jensen. On the maximally mixed input $\chi_j=0$, so a universal lower estimate $\langle K\rangle\ge\chi_j\ln2-\ln q$ is impossible when $d>q$. This rules out that local strategy. It leaves open stronger tradeoffs using other arguments.

## 7. Approximate designs and exact moment budgets

Fix the covers, failure probability and desired $s$. A design order has no intrinsic minimum independent of these choices or of the definition of approximation. We give the **smallest integer that certifies the stated threshold by the single-moment Markov union bound**, including the allowed error. This makes no converse claim about distributions or other proofs.

Let $\Phi_\nu^{(k)}(X)=\mathbb E_\nu U^{\otimes k}X(U^\dagger)^{\otimes k}$. Use additive moment error
$$
 g_k=\|\Phi_\nu^{(k)}-\Phi_H^{(k)}\|_{2\to2}\le\varepsilon_{\rm des}
$$
for Hilbert–Schmidt norms. Here $H$ denotes Haar. Testing between tensor powers of pure projectors (both norm one) bounds the absolute error of each overlap moment by $\varepsilon_{\rm des}$. An unscaled diamond error at most $\varepsilon_{\rm des}$ also suffices by trace/operator duality. A convention bounding diamond error by $\epsilon/D^k$ permits $\epsilon\le D^k\varepsilon_{\rm des}$. For a relative upper bound $\Phi_\nu^{(k)}\preceq(1+\xi)\Phi_H^{(k)}$ in completely positive order, substitute $\xi\mu_k$ for the additive error below.

Tail integration or repeated integration by parts gives
$$
 \mu_k=\mathbb E_H X^k=k\int_0^1 x^{k-1}(1-x)^{D-1}dx
 =\frac{k!}{D(D+1)\cdots(D+k-1)}
 =\binom{D+k-1}{k}^{-1}.
$$
Convexity gives $\mathbb E_\nu z_U^k\le\mu_k+\varepsilon_{\rm des}$. Thus the failure bound is $F^2N^{2m}(\mu_k+\varepsilon_{\rm des})/s^k$. The exact remaining tolerance in this bound is
$$
 \boxed{\varepsilon_*(k)=s^k e^{-B}-\mu_k .} \tag{5}
$$
For $k$ with $\varepsilon_*(k)\ge0$, any $0\le\varepsilon_{\rm des}\le\varepsilon_*(k)$ works. In particular the exact minimum for an exact design uses $\mu_k/s^k\le e^{-B}$. Replace $\le$ by $<$ for positive tolerance. The ratio of consecutive values of $\mu_k/s^k$ is $(k+1)/[(D+k)s]$, increasing in $k$. It suffices to search through $\lceil(Ds-1)/(1-s)\rceil$ when $1/D<s<1$, including the first minimum. If none passes then that $s$ is uncertified. For prescribed additive error search for the first $k$ obeying (5) with that error. The ratio for $(\mu_k+\varepsilon_{\rm des})/s^k$ is no smaller than the error-free ratio, so the same stopping rule works. At fixed $k$ the least certified threshold is $[e^B(\mu_k+\varepsilon_{\rm des})]^{1/k}$ if below one.

**Explicit operating point.** Suppose $B\ge64$ and $D\ge2B$. Take
$$
 H=B+\ln B+4,\quad s=H/D,\quad
 k_+=\min\{k\ge1:\mu_k<s^k e^{-B}\},\quad
 k_{1/2}=\min\{k\ge1:\mu_k\le s^k e^{-B}/2\}.
$$
The second order permits the simple tolerance $\varepsilon_{\rm des}=s^{k_{1/2}}e^{-B}/2$. For either choice use $H$ in place of $T_H$ in (1). We have
$$
 B/4<k_+\le k_{1/2}\le\lceil B\rceil .
$$
Indeed $H\le1.15 B$ and $(\ln B+2)(\ln B+4)\le B$ from their values and derivative comparisons at and above 64. Put $k=\lceil B\rceil$. Integrating $\ln x$ bounds $\ln k!$ between $k\ln k-k+1$ and $k\ln k-k+1+\ln k$. Since
$$
 k\ln(H/k)\ge k(H-k)/H\ge B(\ln B+3)/H\ge\ln B+2,
$$
we get $\ln(\mu_k/s^k)\le-k+1+\ln k-k\ln(H/k)\le-B-1+\ln(1+1/B)<-B-\ln2$. Conversely for $k\le B/4$, $\mu_k/s^k\ge[k/(eH(1+k/D))]^k\ge[k/(2eB)]^k$. Its last log is decreasing up to $B/4$ and at that endpoint is $-B\ln(8e)/4>-B$. This proves the bounds.

**Uniform schedule proving Theorem 1.** Set $\eta=2^{-100}$, $F=n$, $L=3\ln n$, $h=1/n$ and, for Q, $r=1/n$. For $n\ge20$ both Q and V satisfy
$$
 4n\ln n<B<100n\ln n,\qquad 2mE<0.3,\qquad
 T_H\le1+B<H\le120n\ln n<2^{n-1}.
$$
For detail, $1+12n\ln n<n^3$ by division by $n$ and differentiation. Both $\ln N$ are between $6\ln n$ and $47\ln n$ by §4. Use $100\ln2+2\ln n<6n\ln n$. For Q, $2mE\le2e^{0.1}/n^2+(1+1.5\ln n)/n$. For V it is at most $2/n^2+1/(6n\ln n)$. These upper bounds decrease from values below $0.3$. The final exponential comparison holds at 20 and the ratio $2^{n-1}/(n\ln n)$ increases thereafter. Substitution proves the Haar result and gives $n\ln n<k_+\le k_{1/2}\le\lceil100n\ln n\rceil$ for this schedule. The rate refers to this certificate at a fixed failure budget. Different budgets enter through $B$.

### How sharp is the rate within these covers?

For $n\ge20$ no tuning of A, P, Q or V as written can remove either logarithm from the optimized Haar certificate. In fact its excess over one bit is at least $(\ln n+\ln\ln n)/(m\ln2)$. This is a lower bound on the **formula**, not on the physical maximum.

If $2mE\ge\ln n+\ln\ln n$, the claim follows from $T_H\ge1$. Otherwise $R\le E<\ln n/m<\ln(1+e^{-1})$, so $L>1$. Also $2\ln n/m\le n^{-1/4}$ since $2n^{1/4}\ln n/(n-1)$ decreases from below one at 20. For A and P, $\delta\le E<n^{-1/4}$. For Q, $h^2\le2E<n^{-1/4}$ and $r\le1$. For V, $4L/h\ge2\sqrt{L/E}>n^{1/8}$. Each displayed size bound therefore has $\ln N\ge(3/4)\ln n$, giving $B\ge n\ln n$. As $n\ln n\le D-1$, monotonicity and $1-e^{-x}\ge x/2$ on $[0,1]$ give $T_H\ge n\ln n/2$. Use $\ln(2T_H)$ in (1). The trivial two-bit cap also exceeds this claimed lower bound on the certificate because $2\ln n<m\ln2$. Thus Theorem 1 is within $\ln(240e^{0.3})/(m\ln2)$ of this method-specific lower bound.

## 8. An explicit circuit corollary

Use the 1D periodic qubit architecture. In each independent step choose an adjacent bond uniformly and apply a fresh Haar $U(4)$ gate. Count each step as one serial layer. Define
$$
 \ell_c=\min\{n,\lceil 2.5\log_2(4k)\rceil\},\qquad
 J=4n\ell_c^2(5e)^{\ell_c}.
$$
The external inputs are the local moment-gap identity and bounds in [Haferkamp, equations (9)–(12), Definition 2](https://arxiv.org/pdf/2203.16571#page=4), restating [Brandão, Harrow and Horodecki, Lemmas 16 and 18 and equation (41)](https://arxiv.org/pdf/1208.0692#page=14). The original source uses an open chain with $n-1$ bonds, not a ring; the serial depth below holds for the ring used here. In the notation of the cited periodic model the one-step $g_k$ is $1-\Delta_n/n$, the local moment Hamiltonian gap obeys $\Delta_{\ell_c}\ge1/[\ell_c(5e)^{\ell_c}]$, and for $n\ge\lceil2.5\log_2(4k)\rceil$ one has $\Delta_n\ge\Delta_{\ell_c}/(4\ell_c)$. In the complementary range use the direct gap at $\ell_c=n$. Thus $g_k\le1-1/J$ in both cases.

The Haar moment is a projection fixed on either side by every moment operator. Independence makes the difference after $a$ steps the $a$th power of the one-step difference. Hence $g_k^{\rm circuit}\le e^{-a/J}$. For $k=k_{1/2}$ the following integer depth suffices.
$$
 \boxed{a=\left\lceil J\,[B+\ln2+k\ln(D/H)]\right\rceil .} \tag{6}
$$
At $k_+$ one may instead use $\lceil J\ln(1/\varepsilon_*(k_+))\rceil$. Equation (6) has a uniform polynomial bound because $(5e)^{\ell_c}\le(5e)(4k)^{10}$ by $2.5\log_2(5e)<10$, $\ell_c\le n$, $\ln(D/H)\le n\ln2$, and §7 bounds $k_{1/2}$ and $B$. The new deduction is from moment error to uniform exclusivity. The spectral-gap theorem is imported. This is a sufficient serial depth, with no claim about optimal depth, a finite gate alphabet, or fixed experimental circuits.

## 9. Finite-size certificates

All ceilings in this section are in bits and rounded **up** to six decimals. Each uses $F=n$ and $\eta=2^{-100}$. A dash indicates that the indicated comparison does not certify the requested probability. The baseline uses the original radius, $\varepsilon=\delta=1/n$, overlap threshold $4n^2/D$, both operator errors rounded up to one each and both sender choices counted. Its displayed integer is the ceiling of the log-base-two union estimate before clipping to probability one,
$$
 \frac{2\ln n+32m\ln(1+2n\ln(2n))+2\ln D-4n^2(1-1/D)}{\ln2}.
$$
Its score bound is $1+[\ln(8n^2)+2-2m\ln(1-1/n)]/(m\ln2)$. A and V apply to all POVMs. P and Q concern projective measurements.

| $n$ | Baseline log bound | Baseline | A | P | Q | V |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 2127 | — | 1.706775 | 1.665634 | 1.619754 | 1.666283 |
| 30 | 2251 | — | 1.486859 | 1.459229 | 1.428738 | 1.459451 |
| 50 | -438 | 1.408765 | 1.305451 | 1.288740 | 1.270518 | 1.288738 |
| 100 | -25653 | 1.222667 | 1.162593 | 1.154141 | 1.145061 | 1.154066 |
| 200 | -158920 | 1.120861 | 1.086479 | 1.082206 | 1.077674 | 1.082138 |

To isolate the threshold change, the next table holds each new cover and its losses fixed. Compare the columns at $Ds=4n^2$ with Q and V above. The two integer columns round $T_H$ up for display only.

| $n$ | Q $\lceil T_H\rceil$ | Q at $4n^2$ | V $\lceil T_H\rceil$ | V at $4n^2$ |
|---:|---:|---:|---:|---:|
| 20 | 1558 | 1.621786 | 2900 | — |
| 30 | 2471 | 1.447466 | 4620 | — |
| 50 | 4397 | 1.294711 | 8227 | 1.294488 |
| 100 | 9542 | 1.165946 | 17814 | 1.165854 |
| 200 | 20551 | 1.092553 | 38239 | 1.092515 |

For designs use the same witnesses with $Ds=H$ from §7. Here $b_*=\lceil-\log_2\varepsilon_*(k_+)\rceil$, so $2^{-b_*}$ suffices at the minimum order. All preceding integers fail even at zero error in these rows. The last ceiling in each group works at either listed order with its specified tolerance.

| $n$ | Q $k_+$ | Q $b_*$ | Q $k_{1/2}$ | Q ceiling | V $k_+$ | V $b_*$ | V $k_{1/2}$ | V ceiling |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 1416 | 15542 | 1423 | 1.620313 | 2671 | 26876 | 2679 | 1.666674 |
| 30 | 2298 | 46593 | 2307 | 1.428956 | 4373 | 84608 | 4385 | 1.459574 |
| 50 | 4157 | 163875 | 4169 | 1.270594 | 7887 | 303627 | 7903 | 1.288781 |
| 100 | 9174 | 809873 | 9192 | 1.145080 | 17296 | 1511055 | 17319 | 1.154076 |
| 200 | 19991 | 3741426 | 20016 | 1.077679 | 37455 | 6975985 | 37488 | 1.082141 |

### Reproducible optimization

Each tuple below specifies exact decimal parameters. In all columns $\varepsilon=2/(1+e^L)$. For Q and V the mesh variables control expectation loss directly.

| $n$ | A $(L,\delta)$ | P $(L,\delta)$ | Q $(L,h,r)$ | V $(L,h)$ |
|---:|---:|---:|---:|---:|
| 20 | 7.75192195 .00333124 | 7.94922846 .00280457 | 7.55783211 .06117984 .01841876 | 8.05518290 .28699604 |
| 30 | 8.30391818 .00205508 | 8.48249883 .00175603 | 8.05501451 .04878257 .01417719 | 8.57900818 .23524386 |
| 50 | 8.98068011 .00112978 | 9.14023573 .00098030 | 8.68059892 .03668090 .01023736 | 9.22715034 .18298943 |
| 100 | 9.86977072 .00051038 | 10.01040454 .00044975 | 9.52339124 .02496641 .00663462 | 10.08726716 .13012846 |
| 200 | 10.73457953 .00023378 | 10.86114418 .00020842 | 10.35793831 .01704012 .00433493 | 10.93031936 .09250609 |

For each column the unrounded Haar ceiling at the displayed witness is within $10^{-6}$ bits of the infimum of that column's formula on $3\le L\le40$, $e^{-20}\le\delta,h,r\le1/2$ for the variables used. There is no optimization claim outside this box or over all proof techniques. The check is independent of local optimizer convergence.

Here are details of the numerical certificate. Use coordinates equal to the natural logs of the parameters. In them $B$ is convex by the log-sum-exp formula, and $2mE$ is convex. To verify the latter for the only nontrivial term, write $p=(1+e^{L-2h})^{-1}$. The Hessian of $\ln(1+e^{2h-L})$ in $(\ln L,\ln h)$ divided by $p$ is
$$
 \operatorname{diag}(-L,2h)+(1-p)(-L,2h)^T(-L,2h).
$$
Its second diagonal is positive and its determinant is $2hL[(1-p)(L-2h)-1]\ge0$ on the box. Setting $h=0$ in the first diagonal verifies convexity of $R$ in $\ln L$. The other losses are positive multiples of exponentials of affine functions.

The scalar $g(B)=\ln T_H(B)$ is increasing and concave since $T_H$ is positive, increasing and concave. Subdivide $[64,B_{\max}]$, with an upper endpoint obtained by largest $L$ and smallest meshes. On each subinterval the secant $\alpha B+\beta$ minorizes $g$. The convex function $2mE+\alpha B+\beta$ has a global lower bound from its tangent at any interior or boundary trial point, minimized as an affine function over the whole box. Thus a trial point need not itself be in the scalar subinterval. The script uses numerical minimization to suggest tangent points, then recomputes values and gradients with interval arithmetic. It accepts a subinterval only when the lower bound exceeds the witness objective minus $10^{-6}m\ln2$, or when monotonicity of $g$ alone suffices. Bisection covers every rejected subinterval. This certifies the stated precision for the formulas, including the optimization of $s$ in §5.

For the design table the script independently encloses $\ln\mu_k$ without subtracting large log-gamma values. In $\ln k!-k\ln D-\sum_{i=0}^{k-1}\ln(1+i/D)$ it bounds each logarithm between $x-x^2/2$ and $x-x^2/2+x^3/3$ for $x=i/D$, using exact integer power sums. It checks agreement with a second log-gamma evaluation and verifies strict inequalities on both sides of each reported integer cutoff.

## 10. Replication and evidence boundary

The reference run used Python 3.14.3, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. From this directory run

```sh
python3 -B verify_examples.py
python3 -B verify_operators.py
python3 -B verify_bounds.py
```

The scripts require NumPy, SciPy and mpmath. Each rejects optimized Python even if assertions would otherwise disappear. The first checks the exact fragment fractions, interval counterexamples and full projective comparison. The second uses seed 20261230 for finite matrix tests including singular and zero outcomes, pure and mixed inputs, all sender pairs in the equal-dimensional tests, noncommuting local choices, three- and four-effect qubit POVMs, qudits, covers, trace inequalities and moments. It uses absolute tolerance $2\cdot10^{-10}$ for the main matrix comparisons and separate explicit sampling tolerances for empirical moments. The third checks the tables against this file, the optimization certificates, design minima and tolerances, depth conversion and schedule inequalities. The universal statements follow from the proofs. Finite tests cannot establish universal quantifiers, and the scripts do not formally verify the cited spectral-gap theorem or simulate the large circuits.
