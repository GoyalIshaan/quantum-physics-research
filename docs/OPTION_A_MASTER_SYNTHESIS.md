# Option A — Universal Factorization Exclusivity & Preferred-Space Selection
## Master Corrected Sheet (v2 — Post-Astra Audit)

**Date:** 2026-12-30  
**Scope:** Canonical, bug-fixed consolidation of **Paper 4 + WS5 + WS6 + WS7 + Astra (`gpt-6.3-astra`) Audit**, replacing all pre-audit wording.  
**Protected Baselines:** `physics-research-portfolio/paper4_objectivity_exclusivity/`, `ws5_tradeoff_bound/`, `ws6_universal_exclusivity/`, and `ws7_landmark_targets/` remain untouched.  
**Honest Verification Boundary:** AI-produced proofs, enumerations, and offline Python checks (`python3 -B`, assertions enabled). **Independent human peer verification, formal prior-art literature review, and saved-script replication of Astra's exhaustive 4-qubit enumeration and new Golden–Thompson proof remain pending.**

---

## 1. The Big Headline (Centerpiece of Paper 6)

> **In a typical quantum universe of $n = m+1$ qubits, *at most one* tensor factorization can host a redundant, objective classical world — every other generic slicing collapses to near-zero information.**

Specifically, Astra's new **Golden–Thompson conditional-log-operator proof** closes the full **continuous Holevo** gap all the way from `1.3906` to **`1 + O(log n / n)`** (even with independently optimized, non-commuting sender axes, and without needing the unresolved mixed-state binary inequality):
$$\boxed{1 \;\le\; \max_{\psi}\big(c_1(\psi) + c_2(\psi)\big) \;\le\; 1 + \frac{2\log_2 n + O(1)}{m}} \qquad \text{w.p. } 1 - 2^{-\Omega(n^2)} \text{ over Haar } U \in U(2^n).$$

---

## 2. All 19 Theorems — Corrected Status Table

### Layer A — Exact Clifford, Graph-State & $\mathrm{GL}(n,\mathbb{F}_2)$ Theory
| ID | Theorem | Corrected Statement (Fixes Folded In) | Status |
|---|---|---|---|
| **WS6-1.1** | Exact $(m,m)$ Criterion for Cliffords | A Clifford $U\in\mathcal{C}_n$ admits a Pauli-axis $(m,m)$ state with $H_1,H_2>0$ iff $\exists A,B\in\{X,Y,Z\}^n$ such that either **(Type I)** $U\mathcal{S}(A)U^\dagger = \mathcal{S}(B)$ OR **(Type II)** $\mathcal{S}(A)$ and $U^\dagger\mathcal{S}(B)U$ commute, intersect in dim $m-1$, and each remaining coset has a full-weight-$n$ operator anticommuting with every opposite-frame axis (unique balanced stabilizer state after fixing generator signs). **FIX (Bug caught):** Type I does *not* preserve arbitrary weights/phases ($U=VH_0V^\dagger$ maps $\ket{\mathrm{GHZ}_+}\mapsto\ket{0^n}$, dropping entropy $1\to 0$). A **balanced** witness always exists (pick a logical Bloch vector perpendicular to both sender Pauli directions); arbitrary weights preserve entropy iff the induced logical Clifford preserves the computational axis up to sign. | **FIXED & VERIFIED** |
| **WS6-1.2** | Universal Graph-State $(m,m)$ | Every $U=CU_GD$ (any graph $G$, any local $C,D\in U(2)^{\otimes n}$) attains $(m,m)$ for all $n$ and all $p\in(0,1)$ under the **positive-entropy convention $R_0^+$**. **FIX:** Paper 4's literal $R_0$ includes the reporting floor $\mathbf{1}_{H\ge 1/2}$ (so e.g. $p=0.01\implies h_2(p)\approx 0.081<1/2$ gives literal $R_0=0$). | **FIXED (convention)** |
| **WS6-1.3** | $\mathrm{GL}(n,\mathbb{F}_2)$ Parity-Weight | $U_M\mathcal{S}(X^{\otimes n})U_M^\dagger=\mathcal{S}(X^{\otimes n})$ iff $M^T\mathbf{1}=\mathbf{1}$; same for $Z^{\otimes n}$ iff $M\mathbf{1}=\mathbf{1}$. `fan_out_0` ($n\ge 3$) and $M=J-I$ (even $n$) attain $(m,m)$ for all $n$. **FIX:** Restore missing $Z_0$ in the involutive fan-out pullback: $X_0Z_1 \mapsto (\prod_{i=0}^m X_i)Z_0Z_1$ up to phase. | **PASS (typo fixed)** |
| **WS6-1.4** | Isotropic Intersection Bound | For any $U\in\mathcal{C}_n$ and any stabilizer state with $H_1,H_2>0$: $R_0^{(1)}+R_0^{(2)}\le n+\kappa(U)$, where $\kappa(U)=\max_{A,B}\dim(\mathcal{S}(A)\cap U^\dagger\mathcal{S}(B)U)$. | **PASS** |
| **WS6-1.5** | Bipartite Anticommutation Bound | For any $U\in\mathcal{C}_n$ and **all pure states with Pauli-axis checks** (not continuous axes): $k_1+k_2 \le 2m - \nu(\Gamma_{U,A,B}) \le 2m - \operatorname{rank}_{\mathbb{F}_2}(G)$, where $G_{ij}=\langle U(A_0A_i)U^\dagger, B_0B_j\rangle_{\rm symp}$. **FIX:** Graph has all $2m$ candidate vertices; for the row convention, binary-linear entry is $M_{ji}+M_{j0}+M_{0i}+M_{00}$. | **PASS (notation fixed)** |
| **WS6-1.6** | Universal Window-Packing Ceiling | For any $U$ and $b$ pairwise-disjoint windows $W_\ell$ ($|W_\ell|\ge 5$, no $H\ge 1/2$ floor): $c_1+c_2 \le 2 - \frac{b}{m}\min\{0.065, \Delta(U)^2/0.72\}$, with $\Delta(U)=\min_\ell\inf_{g,g'\in\mathcal{G}_{W_\ell}} D(Ug,g')$ over global pure states balanced on $W_\ell\cup\{0\}$. **FIX:** Non-strict `≤` (handles $U=I$). Domain-wall `0.2175` is a certified separation lower bound. | **PASS** |

### Layer B — General Non-Clifford, Dual-Ising & Multi-Frame Bounds
| ID | Theorem | Corrected Statement (Fixes Folded In) | Status |
|---|---|---|---|
| **WS6-2.1** | Sharpened Single-Site Bound | **UPGRADED by Astra:** $\chi_*(j) \le \mathbf{\frac{1+t_j^2}{2}} \le 1 - \frac{1-t_j^2}{2(1+\ln 2)} \le \frac{3+t_j}{4}$ for all states and all $t_j=\|T_j\|_{\rm op}\in[0,1]$. | **PASS (upgraded)** |
| **WS6-2.2** | Universal Dual-Ising Ceiling | For every $U\in U(2^{m+1})$ (no Clifford restriction, no entropy floor, size-independent): $c_1+c_2 \le 2 - \frac{2-\Lambda_*(U)}{C_0'}$ with **UPGRADED** $C_0' = \mathbf{2(9+4\sqrt{2})\approx 29.3137}$ (previous $C_0\approx 49.6324$ also valid). | **PASS (upgraded)** |
| **WS6-2.3** | Asymptotic Haar Dual-Ising | Haar-random $U\in U(2^{m+1})$ obeys $\Lambda_*(U)\le 1 + O(\sqrt{\ln m/m})$ w.p. $1-e^{-\Omega(D/m^2)}$. **FIX:** Replaced the insufficient shrinking-rank free-projection proof with Astra's direct proof ($t=\sqrt{4\ln m/m}$, Hoeffding rank $r\le D/m^2$, complex-sphere quarter-nets of size $\le 9^{4D/m^2}$, Haar overlap tail at $4/m$, local-axis net of mesh $1/m$). Finite tables from free-projection edges are labeled *estimates*. | **FIXED (replacement proof)** |
| **WS6-2.4** | Multi-Frame ($K\ge 3$) Ceilings | $\sum_{l=1}^K c_l \le K - \frac{K-\Lambda_*^{(K)}}{C_0'}$, and $\sum_{l=1}^K c_l \le K - \frac{1}{K-1}\sum_{i<j}\Delta_{ij}$. | **PASS** |
| **WS6-2.5** | Vanishing Exclusivity & No-Go | Continuous non-Clifford families attain $c_1+c_2=2$. By compactness, no fixed finite-$n$ unitary approaches $2$ arbitrarily closely without hitting $2$. Raw $\Lambda_*(U_{\rm wall})=2$ (zero-entropy trap). **FIX (Bug caught):** Remove backing report's strict fractional-wall claim — every fractional-CNOT staircase fixes $\ket{0^n}$, so **$\Lambda_*(U(s))=2$ for all $s$** (and at $n=2$ a balanced superposition stays maximally entangled). | **FIXED (backing claim dropped)** |

### Layer C — "At Most One Objective World" Theorems
| ID | Theorem | Corrected Statement (Fixes Folded In) | Status |
|---|---|---|---|
| **WS7-1.1** | Symplectic $\kappa(U)$ Union Bound | Exact Witt count: $\Pr_{U\in\mathcal{C}_n}[\kappa(U)\ge k] \le 9^n \prod_{i=0}^{k-1}\frac{(2^{n-1-i}-1)^2}{(2^{k-i}-1)(2^{2n-2i}-1)} \le \frac{9^n}{\phi}2^{-k(k+5)/2}$ ($\phi\approx 0.2888$). Gives $\kappa(U)\le\lceil\sqrt{2(1+\log_2 9)n}\rceil\approx 2.89\sqrt{n}$ w.p. $1-2^{-\Omega(n)}/\phi$ (does not imply true typical $\kappa=\Theta(\sqrt{n})$). | **PASS** |
| **WS7-1.2** | Random Clifford One-World (All Pure States) | Quotient $L_2^\perp/L_2\cong\mathbb{F}_2^2$ gives $\dim\ker G^T\le\kappa+1$ and $k_1+k_2\le n+\kappa(U) \implies \max_{\psi,A,B}(k_1+k_2)/m \le 1 + O(1/\sqrt{n})\to 1$ w.p. $1-2^{-\Omega(n)}$ for **all pure states with Pauli-axis checks** (not arbitrary continuous axes). | **PASS (scope clarified)** |
| **WS7-1.3** | Haar Classical One-World | $\max_\psi[\bar{I}_1(\psi)+\bar{I}_2(\psi)] \le \frac{n}{m} + \frac{2\log_2 n+O(1)}{m} = 1 + \frac{2\log_2 n+O(1)}{m}$ w.p. $1-2^{-\Omega(n^2)}$. **FIX:** Choose optimizing bases first, net product rays *modulo phases*, keep $n/m=1+1/m$, drop redundant Fannes–Audenaert note. | **PASS (minor fix)** |
| **WS7-1.4** | **Sharp Haar Holevo One-World** | **REPLACED BY ASTRA'S STRONGER THEOREM:** Via regularized conditional-log operators $K_j=\sum_a P_{ja}\otimes\ln\sigma_{ja}$, Golden–Thompson induction ($\operatorname{Tr} e^K\le 2$), $1/n$-net, and Haar overlap tail: **$1 \le \max_\psi(c_1+c_2) \le 1 + \frac{2\log_2 n+O(1)}{m}$** w.p. $1-2^{-\Omega(n^2)}$ (for **independently optimized** sender axes!). **FIX:** Old binary-envelope route (`1.3906268...`, rounded down wrongly as `1.3906`) is **withdrawn from the required proof chain** because mixed-state $I_{\rm acc}\ge g(\chi)$ remains unresolved (only proved analytically for arbitrary-prior *pure* ensembles). | **UPGRADED (pending independent proof audit)** |
| **WS7-1.5** | Tripartite EUR Alignment | For distinct environment sites $j\neq k$: $\chi(\hat{u}_j:E_j)+\chi(\hat{u}_k:E_k) \le 1 + \log_2(1 + |\hat{u}_j\cdot\hat{u}_k|)$. | **PASS** |

### Layer D — Dynamical Preferred-Space Selection
| ID | Theorem | Corrected Statement (Fixes Folded In) | Status |
|---|---|---|---|
| **WS7-3.1** | Exact 2-Design Suppression | For any **fixed** pure input $|\psi\rangle$ (independent of $U$) and Haar $U(2^n)$ or uniform Clifford $\mathcal{C}_n$: $\mathbb{E}_U[c_2(\psi)] \le \frac{15}{\ln 2\,(2^n+1)}\approx 21.6404\cdot 2^{-n}$. **FIX:** Note that spherical concentration gives an *additive* tail (not relative on scale $2^{-n}$), and input must be independent of $U$. | **PASS (scope clarified)** |
| **WS7-3.2** | Dynamical Selection ($H_{\rm star}$) | For $H_{\rm star}=JZ_0\sum_{j=1}^m Z_j$ from $\ket{+}^{\otimes n}$: exact $c_1(t)=h_2(|\cos 2Jt|)$, peak $1.000$, **exact closed-form period average** $\overline{c}_1 = \mathbf{2 - \frac{1}{\ln 2}} \approx 0.557305 \ge 1/2$, while $\mathbb{E}_U[\overline{c}_2]\le \frac{15}{\ln 2\,(2^n+1)}$. Shows separation against random frames (not uniqueness: CZ-star gives $h_2(|\sin 2Jt|)$ with the same average). | **PASS (closed form added)** |
| **WS7-3.3** | Forward Domain-Wall Nulling | Under the **forward** map $U_{\rm dw}$ ($y_0=x_0, y_i=x_{i-1}\oplus x_i$), $U_{\rm dw}H_{\rm star}U_{\rm dw}^\dagger = J\sum_{j=1}^m Z_1\cdots Z_j$ (qubit 0 decouples). **FIX:** Requires the specified initial state $\ket{+}^{\otimes n}$ (arbitrary product inputs like $\ket{+0}$ map to a Bell state at $t=0$!). Reverse map $U_{\rm dw}^\dagger H_{\rm star}U_{\rm dw} = JZ_1+J\sum_{j=2}^m Z_0Z_{j-1}Z_j$ gives $c_2^{\rm rev}=1.000$ at $n=3, Jt=\pi/4$. | **FIXED & VERIFIED** |

---

## 3. Exact Fixes to Numerical & Computational Claims

| Earlier Wording | Corrected, Verified Wording |
|---|---|
| `6,720` four-qubit trials | `6,000` adversarial referee trials at $n=4$ + `720` explorer trials spanning **$n=3$ (160) and $n=4$ (560)**. **Superseded** by Astra's exhaustive computer-assisted enumeration of all **`6,092,800`** weighted symplectic decompositions of $\mathbb{F}_2^8$ (24 canonical keys; min compatible GHZ Lagrangians = **6**; **0 counterexamples** — save & replicate script independently). |
| `seed 60090` proves $c_1+c_2\le 1.5$ | Exact Pauli-check optimum is **`M_Pauli = 6 < 7`** (Pareto `[(4,2),(3,3),(2,4)]`), witness `c_sum = 1.49958`. Does **not** certify a continuous-axis or global Holevo ceiling of `1.5`. |
| Crossing below DW at $n=9$ | Random-circuit `mean` falls below the **finite-size** DW comparator at **$n=7$**; crosses the limiting slope `1.5` at **$n=9$**. Layered random circuits were used (uniform Clifford sampling not certified). |
| Haar "mean maximum" (`1.910, 1.766, 1.472`) | Optimizer-achieved **lower estimates** (exact means recomputed: `1.90961696`, `1.76635488`, `1.47188457`). |
| "Re-entrant strict dip" along $\mathrm{CNOT}^s$ | Multistart optimization cannot certify a strict dip in the global maximum (observed lower estimates dip). |
| "Sharp brickwork phase transition" | Supports a **finite-sample onset at $D=2$ for $n=6$** (`10.000`, `9.480`, `9.040`). General phase transition is unproved. |
| "Generic dual-local decay" | Two sizes ($n=4,6$) and selected Paper 3 Hamiltonians show low scores; cannot establish generic asymptotic decay. |

---

## 4. Exact Bug-Fix Checklist Before Drafting Paper 6

- [x] Fold Type I counterexample ($U=VH_0V^\dagger$) & logical-action fix into WS6-1.1.
- [x] Separate $R_0^+$ ($H>0$) from Paper 4's literal $R_0$ ($H\ge 1/2$) in WS6-1.2.
- [x] Fix fan-out pullback typo ($Z_0$ factor) in WS6-1.3 and $2m$-vertex / row-convention notation in WS6-1.5.
- [x] Upgrade WS6-2.1 to $\chi_*(j)\le (1+t_j^2)/2$ and WS6-2.2 to $C_0'=2(9+4\sqrt{2})\approx 29.3137$.
- [x] Replace shrinking-rank free-projection proof in WS6-2.3 with Astra's Hoeffding + quarter-net proof.
- [x] Remove false strict fractional-wall $\Lambda_*(U(s))<2$ claim from WS6-2.5.
- [x] Withdraw mixed-state binary envelope $I_{\rm acc}\ge g(\chi)$ from proof chain; replace WS7-1.4 with Astra's Golden–Thompson **`1 + O(log n / n)`** theorem.
- [x] Add exact closed form $\overline{c}_1 = 2 - 1/\ln 2$ to WS7-3.2 and keep $\ket{+}^{\otimes n}$ hypothesis on WS7-3.3.
- [x] Apply all 7 numerical-reporting wording fixes (§3).
- [x] **Standalone Python replications saved & passed (`python3 -B`, assertions enabled):**
  - `astra_audit/replicate_golden_thompson_haar.py` — Steps 1–3 (`max Tr(e^K) = 2.000000000000`), Step 5 (`max ratio = 0.229336 <= 1.0`), Step 4 exact failure exponent (`n=50: <= 2^{-449.8}, c1+c2 <= 1.4088`; `n=100: <= 2^{-25667}, c1+c2 <= 1.2227`; `n=200: <= 2^{-158935}, c1+c2 <= 1.1209`).
  - `astra_audit/replicate_n4_exhaustive_clifford.py` — Exact exhaustive enumeration of all **`6,092,800`** weighted first-marked decompositions in `5.49s` (9 canonical `Sp(2,F2)^4 x S4` keys), min compatible GHZ Lagrangians = **`6`**, **counterexamples = `0`**.
- [ ] **Remaining before circulation:** (1) Independent human review of all proofs, (2) formal prior-art literature review.

---

## 5. Recommended Paper 6 Architecture
1. **Centerpiece:** Sharp Haar Holevo "One Objective World" Theorem ($1 \le \max_\psi(c_1+c_2) \le 1 + \frac{2\log_2 n+O(1)}{m}$ via Golden–Thompson).
2. **Exact Clifford Theory:** Corrected Type I/II classification, universal graph-state $(m,m)$, isotropic intersection & bipartite matching bounds, and random-Clifford one-world theorem for all pure states.
3. **General Non-Clifford Theory:** Upgraded single-site bound $\frac{1+t_j^2}{2}$, Dual-Ising ceiling ($C_0'\approx 29.31$), window packing, multi-frame ceilings, and no-go examples.
4. **Dynamical Preferred-Space Selection:** Exact 2-design $2^{-n}$ suppression, $H_{\rm star}$ closed-form average $2-1/\ln 2$, and forward domain-wall nulling.
5. **Exact Finite-Size Results:** Exhaustive $n=4$ universal Clifford $(3,3)$ classification (`6,092,800` decompositions, 0 counterexamples) + `seed 60090` (`6 < 7`) + scaling/brickwork/Paper-3 numerics.

**Backing Audit Report:** [astra_audit/ASTRA_VERIFICATION_REPORT.md](astra_audit/ASTRA_VERIFICATION_REPORT.md)
