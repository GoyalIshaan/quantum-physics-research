# Universal Factorization Exclusivity: summary

The [theorem sheet](../docs/OPTION_A_MASTER_SYNTHESIS.md) has the corrected final statements. Where this page differs, the sheet is right.

---

## 1. Overview

**We generalized Paper 4's single domain-wall theorem into a universal theory of Factorization Exclusivity across ALL Clifford unitaries, ALL graph states, ALL binary linear maps $\mathrm{GL}(n,\mathbb{F}_2)$, ALL arbitrary non-Clifford unitaries $U \in U(2^n)$, Haar-random factorizations, and $K \ge 3$ incompatible frames.**

### Three surprises
1. **Paper 4's domain wall is *NOT* maximally exclusive — typical Cliffords crush it!** Starting right at $n=5$, we found an explicit verified Clifford (`global seed 60090`) whose exact Pauli-check maximum is **$R_0^{(1)} + R_0^{(2)} = 6 < 7$** (strictly below Paper 4's anchored domain-wall ceiling `7`), with witness `c_sum = 1.4996`. Across random Cliffords up to $n=12$, `mean/m` plunges from `2.000` ($n=4$) to **`1.227`** ($n=12$), crossing below the domain wall's `1.50` at $n=9$ (conjectured limit: $(R_0^{(1)}+R_0^{(2)})/m \to 1$).
2. **Every graph-state unitary is completely *non-exclusive* — and $n=4$ is permissive for ALL Cliffords!**
   - **PROVED:** Every $U = C U_G D$ (any graph $G$, including the maximally entangling complete graph $K_n$, and any local unitaries $C,D$) attains simultaneous perfect records $(m,m)$ for **all $n$**.
   - **PROVED (computer-assisted):** Every 4-qubit Clifford attains $(3,3)$. See [PROOFS.md](../docs/PROOFS.md#2-every-4-qubit-clifford-allows-two-clear-views).
3. **Typical (Haar-random) factorization changes are strictly *more* exclusive than Cliffords!**
   - Numerically, Haar-random $\max_\psi(c_1+c_2)$ drops from `1.910` ($n=3$) $\to$ `1.766` ($n=4$, vs. **300/300** Cliffords = `2.000`) $\to$ **`1.472`** ($n=5$).
   - **PROVED:** Using spectral projections + Hoeffding + Lévy concentration + $\epsilon$-net, Haar-random $U$ obeys a **size-independent** ceiling strictly below 2 with probability $1 - e^{-\Omega(2^m/m^2)}$!

---

## 2. Theorems

### Block I — Exact Clifford, Graph-State & $\mathrm{GL}(n,\mathbb{F}_2)$ Theory (`clifford_orbit_theory/REPORT.md`)
| # | Result | Exact Statement |
|---|---|---|
| **1.1** | Exact $(m,m)$ Criterion | A Clifford $U\in\mathcal{C}_n$ admits a Pauli-axis $(m,m)$ state with $H_1,H_2>0$ iff $\exists A,B\in\{X,Y,Z\}^n$ such that either **(Type I)** $U\mathcal{S}(A)U^\dagger=\mathcal{S}(B)$ (entire 2D GHZ subspace preserved, any $p\in(0,1)$) or **(Type II)** $\mathcal{S}(A)$ and $U^\dagger\mathcal{S}(B)U$ commute, intersect in dim $m-1$, and each remaining coset has a full-weight-$n$ operator anticommuting with every opposite-frame axis (unique balanced stabilizer state). |
| **1.2** | Universal Graph-State $(m,m)$ | Every $U = C U_G D$ (any graph $G$, any local $C,D\in U(2)^{\otimes n}$) attains $(m,m)$ for all $n$ and all $p\in(0,1)$. |
| **1.3** | $\mathrm{GL}(n,\mathbb{F}_2)$ Parity-Weight | $U_M\mathcal{S}(X^{\otimes n})U_M^\dagger=\mathcal{S}(X^{\otimes n})$ iff $M^T\mathbf{1}=\mathbf{1}$ (all columns odd weight); same for $Z^{\otimes n}$ iff $M\mathbf{1}=\mathbf{1}$ (all rows odd weight). `fan_out_0` ($n\ge 3$) and $M=J-I$ (even $n$) attain $(m,m)$ for all $n$. |
| **1.4** | **Isotropic Intersection Bound** | For **any** $U\in\mathcal{C}_n$ and any stabilizer state with $H_1,H_2>0$: $R_0^{(1)}(\psi)+R_0^{(2)}(\psi) \le n + \kappa(U)$, where $\kappa(U)=\max_{A,B}\dim(\mathcal{S}(A)\cap U^\dagger\mathcal{S}(B)U)$. |
| **1.5** | **Bipartite Anticommutation Bound** | For **any** $U\in\mathcal{C}_n$ and **all pure states** (not just stabilizers): $k_1+k_2 \le 2m - \nu(\Gamma_{U,A,B}) \le 2m - \mathrm{rank}_{\mathbb{F}_2}(G(U,A,B))$, where $G_{ij}=\langle U(A_0A_i)U^\dagger, B_0B_j\rangle_{\rm symp}$. |
| **1.6** | **Universal Window-Packing Ceiling** | For any $U$ and $b$ pairwise-disjoint windows $W_\ell$ ($|W_\ell|\ge 5$, no $H\ge 1/2$ floor): $c_1+c_2 \le 2 - \frac{b}{m}\min\{0.065, \Delta(U)^2/0.72\}$, where $\Delta(U)=\min_\ell\inf_{g,g'\in\mathcal{G}_{W_\ell}} D(Ug,g')$ over global pure states balanced on $W_\ell\cup\{0\}$. Recovers Paper 4's `0.065`. |

### Block II — Arbitrary Non-Clifford, Haar-Random & Multi-Frame Bounds (`nonclifford_and_general_U/REPORT.md`)
| # | Result | Exact Statement |
|---|---|---|
| **2.1** | Sharpened Single-Site Bound | $\chi_*(j) \le 1 - \frac{1-t_j^2}{2(1+\ln 2)} \le \frac{3+t_j}{4}$ for all states and all $t_j=\|T_j\|_{\rm op}\in[0,1]$. |
| **2.2** | **Universal Dual-Ising Ceiling** | For **every** $U\in U(2^{m+1})$ (no Clifford restriction, no entropy floor, size-independent): $c_1+c_2 \le 2 - \frac{2-\Lambda_*(U)}{C_0}$ ($C_0=2(1+\ln 2)(9+4\sqrt{2})\approx 49.6324$), where $\Lambda_*(U)=\frac{1}{m}\max_{A,B_j,A',B'_j}\lambda_{\max}(A_0\sum_j B_j + U^\dagger A'_0\sum_j B'_j U)$. |
| **2.3** | **Asymptotic Haar-Random Exclusivity** | Haar-random $U\in U(2^{m+1})$ satisfies $\Lambda_*(U)\le 1 + O(\sqrt{\ln m/m})$ with probability $1-e^{-\Omega(2^m/m^2)}$, giving generic size-independent $\max_\psi(c_1+c_2)\le 2 - \frac{1}{C_0} + o(1) \approx 1.97985+o(1)$. |
| **2.4** | Multi-Frame ($K\ge 3$) Ceilings | $\sum_{l=1}^K c_l \le K - \frac{K-\Lambda_*^{(K)}}{C_0}$, and from pairwise gaps $\Delta_{ij}$: $\sum_{l=1}^K c_l \le K - \frac{1}{K-1}\sum_{i<j}\Delta_{ij}$. |
| **2.5** | Vanishing Exclusivity & No-Go | Continuous non-Clifford families attain $c_1+c_2=2$. By compactness, no fixed finite-$n$ unitary gets arbitrarily close to 2 without hitting 2. Raw $\Lambda_*(U_{\rm wall})=2$ due to zero-entropy state $|{\rm GHZ}_Z\rangle\mapsto|+\rangle|0^m\rangle$. |

---

## 3. Sharp Computational Discoveries (`computational_lab/REPORT.md`)
- **An $n=5$ super-rigid Clifford (`seed 60090`):** Exact max $R_0^{(1)}+R_0^{(2)} = 6 < 7$ (Pareto `[(4,2),(3,3),(2,4)]`), witness `c_sum = 1.4996`.
- **Random Clifford scaling ($n=4$–$12$, 560 samples):** `mean/m` falls from `2.000` ($n=4$) $\to$ `1.227` ($n=12$); `min` hits `m+2` at $n=5,9,10,11,12$.
- **Sharp brickwork onset ($n=6$):** Exclusivity turns on abruptly at depth **$D=2$** (`D=1`: `10.000`, `D=2`: `9.480`, `D=3`: `9.040`).
- **Re-entrant non-monotonicity:** Along fractional $\mathrm{CNOT}^s$ interpolation ($I\to\text{DW}$), $c_1+c_2$ dips sharply *below* the endpoint ($n=4$: `2.000 → 1.901 → 2.000`; $n=5$: `2.000 → 1.646 → 1.750`).
- **What actually drives exclusivity:** Bipartite commutation invariants (`w2_frac` $\rho\approx +0.30$ to $+0.38$, `best_pair_comm` $\rho\approx +0.29$ to $+0.32$) decisively beat naive average Pauli weight (`avg_w_A0Bj` $\rho\approx -0.02$ to $-0.08$).

---

## 4. Open problems
The $n=4$ Clifford question, the sharp Haar limit and the random Clifford limit were open here and are now proved (see the theorem sheet). Still open:

1. **Zero-entropy-excluded $\Lambda_*^+(U)$:** Fix the raw $\Lambda_*(U_{\rm wall})=2$ trap to unify structured Clifford walls and arbitrary non-Clifford unitaries under one tight spectral invariant.

---

## 5. Reports
- [clifford_orbit_theory/REPORT.md](clifford_orbit_theory/REPORT.md)
- [nonclifford_and_general_U/REPORT.md](nonclifford_and_general_U/REPORT.md)
- [computational_lab/REPORT.md](computational_lab/REPORT.md)
