# Independent Adversarial Referee Report: `ws7_landmark_targets`

**Referee:** Independent Adversarial Audit (`referee_ws7`)  
**Audited Reports:**
1. [one_world_theorem/REPORT.md](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/one_world_theorem/REPORT.md) (Landmark 1)
2. [preferred_space_selection/REPORT.md](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/preferred_space_selection/REPORT.md) (Landmark 3)

**Verification Scripts:**
- [audit_all.py](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/referee_ws7/audit_all.py)
- [check_dw_direction.py](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/referee_ws7/check_dw_direction.py)
- [check_deep_details.py](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/referee_ws7/check_deep_details.py)

---

## Verdict Summary

| Target | Result | Verdict | Key Finding |
|---|---|---|---|
| **Landmark 1** | Theorem 1 ($\kappa(U)$ Symplectic Bound) | **PASS** | Exact $N_{\rm iso}(k, 2n)$ and $\mathrm{IGr}(m, 2n)$ intersection distribution match brute-force enumeration at $n=2,3$; closed-form bound $\frac{9^n}{\phi}2^{-k(k+5)/2}$ holds without off-by-one errors. |
| **Landmark 1** | Theorem 2 (All-Pure-State Pauli-Axis Bound) | **PASS** | Symplectic quotient $L_2^\perp / L_2 \cong \mathbb{F}_2^2$ step is exact; 400 random pairs ($n=3..6$) give excess $\in \{0, 1\}$ with 0 violations. |
| **Landmark 1** | Theorem 3 (Haar Classical One-World) | **PASS WITH MINOR FIX** | Subadditivity, Maassen–Uffink, Beta tail, and $\epsilon$-net union bound all hold; parenthetical Fannes–Audenaert remark is redundant since the net bounds the max overlap uniformly over all $V_1, V_2$. |
| **Landmark 1** | Theorem 4 (Holevo Ceiling `1.3906`) | **PASS WITH MINOR FIX** | Adversarial tests across asymmetric pure ($p$ down to $10^{-4}$) and mixed ($L_0, L_1 \in [0, 1]$) binary ensembles found **0 violations** of $I_{\rm acc} \ge g(\chi)$. Exact $2g^{-1}(0.5) = 1.39062684$. Jensen direction is correct. Still depends on proving $I_{\rm acc} \ge g(\chi)$ analytically (currently verified numerically / cited as standard). |
| **Landmark 1** | Theorem 5 (Tripartite EUR) | **PASS** | Proof from Berta et al. (2010) is sound; 500 random 3-qubit checks give min slack `0.172535`, 0 violations. |
| **Landmark 3** | Theorem 1 (2-Design + Lévy Bound) | **PASS** | Lubkin purity $\frac{4+2^{n-2}}{2^n+1}$, linearized constant $\frac{15}{\ln 2(2^n+1)}$, gradient bound $L \le 4$ (verified vs FD), and Lévy constant $144\pi^3$ are all exact. |
| **Landmark 3** | Theorem 2 (Dynamical Separation) | **PASS** | Exact period average $\overline{c}_1 = 0.55730496 \ge 1/2$, $c_1(t) \ge \sin^2(2Jt)$, and Tonelli/Fubini bound all hold. |
| **Landmark 3** | Theorem 3 (Exact Domain-Wall Nulling) | **NEEDS FIX** | **Proof/statement conjugation bug:** Under $U_{\rm dw}$, $U_{\rm dw} H_{\rm star} U_{\rm dw}^\dagger = J \sum_{j=1}^m Z_1 \cdots Z_j$ (qubit 0 decouples, making $c_2^{\rm dw}(t)\equiv 0$ trivially true). The displayed Hamiltonian $J Z_1 + J \sum_{j=2}^m Z_0 Z_{j-1} Z_j$ is actually $U_{\rm dw}^\dagger H_{\rm star} U_{\rm dw}$, for which $\rho_{0j}(t)$ is **not** product and $c_2 = \mathbf{1.000000}$ at $n=3, Jt=\pi/4$! |

---

## Detailed Findings

### Landmark 1 — Theorem 1: **PASS**
- **Brute-force check of $N_{\rm iso}(k, 2n)$:**
  - $n=2, k=1$: brute force `15`, formula `15`.
  - $n=2, k=2$: brute force `15`, formula `15`.
  - $n=3, k=1$: brute force `63`, formula `63`.
  - $n=3, k=2$: brute force `315`, formula `315`.
- **Exact intersection distributions on $\mathrm{IGr}(m, 2n)$:**
  - $n=2, m=1$: counts `{0: 14, 1: 1}`. Exact $\Pr[\dim \ge 1] = 1/15 = 0.066667 = \text{exact\_UB} \le 0.432843$.
  - $n=3, m=2$: counts `{0: 272, 1: 42, 2: 1}`. Exact $\Pr[\dim \ge 1] = 43/315 = 0.136508 \le 0.142857 = \text{exact\_UB} \le 0.432843$; $\Pr[\dim \ge 2] = 1/315 = 0.003175 = \text{exact\_UB} \le 0.027053$.
- **Algebraic inequality:** $4(2^{d-1}-1)^2 < 2^{2d}-1$ verified for $d=2..19$.
- **Closed-form bound:** Exact product $\le \phi^{-1} 2^{-k(k+5)/2}$ ($\phi = 0.2887880951$) verified for all $n=2..20$, $1 \le k \le m$.
- **At $n=5, k=4$:** $9^5 \times \text{exact\_UB} = 0.075453$ ($\log_2 = -3.7283$), matching the report.

### Landmark 1 — Theorem 2: **PASS**
- $L_2$ is $m$-dim isotropic in $\mathbb{F}_2^{2n}$ ($n=m+1$), so $\dim L_2^\perp = m+2$ and $(L_2^\perp / L_2, \bar\omega) \cong \mathbb{F}_2^2$ is non-degenerate. Any isotropic subspace of $\mathbb{F}_2^2$ has dimension $\le 1$, hence $\dim(L_1'\cap L_2^\perp) - \dim(L_1'\cap L_2) \in \{0, 1\}$.
- $\ker(G^T) \cong L_1' \cap L_2^\perp$, so $\operatorname{rank}_{\mathbb{F}_2}(G) = m - \dim(L_1'\cap L_2^\perp) \ge m - \kappa(U) - 1$.
- $2m - (m - \kappa(U) - 1) = m + \kappa(U) + 1 = n + \kappa(U)$.
- Verified on 400 random isotropic subspace pairs ($n=3..6$): excess counts `{0: 173, 1: 227}`, 0 violations.

### Landmark 1 — Theorem 3: **PASS WITH MINOR FIX**
- Subadditivity $H(q_l) = H(A_0) + H(B_1,\dots,B_m|A_0) \le 1 + \sum_{j=1}^m (1 - I(A_0:B_j)) = n - m\bar{I}_l$ is exact.
- Maassen–Uffink bound $H(q_1) + H(q_2) \ge -2\log_2 \max_{x,y} |\langle x | V_1^\dagger U^\dagger V_2 | y\rangle|$ is exact.
- Net cardinality $|\mathcal{N}_\epsilon| \le (C'/\epsilon)^{4n} = 2^{2n^2 + 8n\log_2 n + O(n)}$ with $\epsilon = 2^{-n/2}/n^2$ and Beta tail $e^{-(D-1)t}$ with $t = Cn^2/2^n$ ($C > 3\ln 2$) yields failure probability $2^{-\Omega(n^2)}$.
- **Minor fix:** Remove the unnecessary parenthetical mention of "negligible $O(n 2^{-n/2})$ Fannes–Audenaert error in $\bar{I}_l$" — the uniform overlap bound $\max_{V_1,V_2,x,y} |\langle x|V_1^\dagger U^\dagger V_2|y\rangle| \le \sqrt{t} + 2n\epsilon$ already applies to all $V_1, V_2 \in U(2)^{\otimes n}$ directly.

### Landmark 1 — Theorem 4: **PASS WITH MINOR FIX**
- **Adversarial search against $I_{\rm acc} \ge g(\chi)$:**
  - 1,100 asymmetric pure binary ensembles ($p \in [10^{-4}, 0.5]$): 0 violations (apparent `-6.97e-6` slack at $p=0.5, \phi=3.10986$ was solely from the 720-point measurement-angle grid; exact optimal measurement gives max $|I_{\rm acc} - g(\chi)| = 2.44 \times 10^{-15}$).
  - Grid of mixed binary ensembles ($p \in [10^{-3}, 0.5]$, $L_0, L_1 \in \{0, 0.2, 0.5, 0.7, 0.9, 1.0\}$): 0 violations (`min_slack = -6.11e-16`).
  - 5,000 random asymmetric mixed ensembles ($p \in [10^{-4}, 0.5]$, $L_0, L_1 \in [0, 1]$): 0 violations (`min_slack = +3.19e-7`).
- **Value check:** $2 g^{-1}(0.5) = 1.39062684$ (matches `1.3906`).
- **Jensen direction:** $g$ is convex and strictly increasing, so $g(\bar\chi_l) \le \bar{I}_l$ is valid.
- **Minor fix:** Cite an explicit analytic proof reference for $I_{\rm acc} \ge g(\chi)$ on arbitrary (possibly asymmetric/mixed) binary qubit ensembles, or include a self-contained proof.

### Landmark 1 — Theorem 5: **PASS**
- Follows cleanly from Berta–Christandl–Colbeck–Renes–Renner (2010) tripartite EUR with disjoint memories $E_j, E_k$.
- 500 random 3-qubit pure states with random sender axes: `min_slack = 0.172535`, 0 violations.

### Landmark 3 — Theorem 1: **PASS**
- Exact 2-design purity $\mathbb{E}[\operatorname{Tr}(\rho_{0j}^2)] = \frac{4 + 2^{n-2}}{2^n + 1}$ matches Lubkin's formula for $(d_A, d_B) = (4, 2^{n-2})$.
- $4\mathbb{E}[\operatorname{Tr}(\rho_{0j}^2)] - 1 = \frac{15}{2^n+1}$ is exact.
- Gradient of $g(\phi) = \operatorname{Tr}(\rho_{0j}(\phi)^2)$ on $S^{2D-1}$ checked against finite differences across 50 random $n=4$ states: exact match, $\max \|\nabla g\| = 2.9113 \le 4$.
- Lévy constant $9\pi^3 L^2 = 144\pi^3$ and exponent $\frac{2^{n+1}\delta^2}{144\pi^3}$ are exact.

### Landmark 3 — Theorem 2: **PASS**
- Period average $\overline{c}_1 = 0.55730496 \ge 1/2$ (matches `0.557305`).
- Lower bound $c_1(t) \ge \sin^2(2Jt)$ verified across 100,001 grid points.
- Tonelli/Fubini expectation bound is exact.

### Landmark 3 — Theorem 3: **NEEDS FIX**
**Bug found:** Under $U_{\rm dw} \ket{x_0, \dots, x_m} = \ket{x_0, x_0 \oplus x_1, \dots, x_{m-1} \oplus x_m}$:
1. The inverse map is $x_j = y_0 \oplus y_1 \oplus \cdots \oplus y_j$, so $x_0 \oplus x_j = y_1 \oplus \cdots \oplus y_j$. Therefore the **true** forward transform is:
   $$U_{\rm dw} H_{\rm star} U_{\rm dw}^\dagger = J \sum_{j=1}^m Z_1 Z_2 \cdots Z_j$$
   (verified explicitly for $n=3, 4, 5$). Qubit $0$ **decouples completely**, so $c_2^{\rm dw}(t) \equiv 0$ holds **trivially** for all $t \ge 0$, all $n \ge 2$, and even any product initial state!
2. The formula written in Theorem 3,
   $$H_{\rm rev} := J Z_1 + J \sum_{j=2}^m Z_0 Z_{j-1} Z_j,$$
   is actually the **inverse** conjugation $U_{\rm dw}^\dagger H_{\rm star} U_{\rm dw}$. For $H_{\rm rev}$ starting from $\ket{+}^{\otimes n}$, the proof's claim that $\rho_{0j}(t) = \rho_0(t)\otimes \rho_j(t)$ is **FALSE** for all $n \ge 3$ (the $J Z_1$ and $J Z_0 Z_1 Z_2$ terms combine to correlate qubits $0$ and $2$ when tracing out qubit $1$):
   - At $n=3, Jt = \pi/4$: $\chi(0:E_1) = 1.000000$, $\chi(0:E_2) = 1.000000$, **$c_2^{\rm rev} = 1.000000$** (and $I(0:E_2) = 1.000000$).
   - At $n=3, Jt = \pi/3$: $c_2^{\rm rev} = 0.811278$.
   - Non-product distance $\|\rho_{0j} - \rho_0 \otimes \rho_j\|_F$: `0.500` ($n=3,4$), `0.267` ($n=5$).
3. **Fix:** Replace the displayed equation and proof of Theorem 3 with $U_{\rm dw} H_{\rm star} U_{\rm dw}^\dagger = J \sum_{j=1}^m Z_1 \cdots Z_j$ and observe that qubit $0$ does not appear in $H_2$. (The numerical results in `exp1_results.json` already used the correct forward $U_{\rm dw}$ and remain valid.)
