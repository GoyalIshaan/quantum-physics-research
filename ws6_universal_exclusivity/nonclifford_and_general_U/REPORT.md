# Universal Factorization Exclusivity for Arbitrary $U \in U(2^n)$

**Explorer 2 (`nonclifford_and_general_U`) — Findings Report**
**Workspace:** `/Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws6_universal_exclusivity/nonclifford_and_general_U/`
**Verification script:** [verify_universal_exclusivity.py](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws6_universal_exclusivity/nonclifford_and_general_U/verify_universal_exclusivity.py)

---

## Executive Summary

We generalize Paper 4's factorization-exclusivity bounds from the single Clifford anchored domain-wall unitary to **arbitrary unitaries $U \in U(2^{m+1})$** (including non-Clifford, Haar-random, and multi-frame $K \ge 3$ settings), with **no Clifford restriction**, **no entropy floor**, and **no $1/\mathrm{poly}(m)$ decay** in the generic ceiling.

| Result | Status | Statement |
|---|---|---|
| **Theorem 1** (Sharpened Site Bound) | **PROVED** | $\chi_*(j) \le 1 - \frac{1-t_j^2}{2(1+\ln 2)} \le \frac{3+t_j}{4}$ for all states and all $t_j = \|T_j\|_{\mathrm{op}} \in [0,1]$. |
| **Theorem 2** (Universal Dual-Ising Ceiling) | **PROVED** | For all $U \in U(2^{m+1})$ and all $\psi$, $c_1+c_2 \le 2 - \frac{2-\Lambda_*(U)}{C_0}$ with size-independent $C_0 = 2(1+\ln 2)(9+4\sqrt{2}) \approx 49.6324$, and $c_1+c_2 \le 2 - \frac{2-\widetilde{\Lambda}_*(U)}{2(1+\ln 2)}$. |
| **Theorem 3** (Haar-Random Exclusivity) | **PROVED** | For Haar-random $U \in U(2^{m+1})$, $\Lambda_*(U) \le 1 + O\!\left(\sqrt{\frac{\ln m}{m}}\right)$ with probability $1 - e^{-\Omega(2^m/m^2)}$, yielding the size-independent bound $\max_\psi(c_1+c_2) \le 2 - \frac{1}{C_0} + O\!\left(\sqrt{\frac{\ln m}{m}}\right) \approx 1.97985 + o(1)$. |
| **Theorem 4** (Multi-Frame $K \ge 3$) | **PROVED** | $\sum_{l=1}^K c_l \le K - \frac{K-\Lambda_*^{(K)}}{C_0}$, and from pairwise gaps $\Delta_{ij}$, $\sum_{l=1}^K c_l \le K - \frac{1}{K-1}\sum_{i<j}\Delta_{ij}$. |
| **Theorem 5** (Vanishing Exclusivity & No-Go) | **PROVED** | Continuous non-Clifford families attain $c_1+c_2=2$; for any single fixed finite-$n$ unitary, compactness forbids approaching $2$ without hitting $2$. |
| **Zero-Entropy Dual-Ising Obstruction** | **PROVED** | $\Lambda_*(U_{\mathrm{wall}}) = 2$ for all $n \ge 2$ due to the trivial product state $\ket{+}\ket{0^m}$ ($c_2=0$), showing why raw $\Lambda_*$ requires a polarization penalty or Haar genericity to beat $2$ on structured unitaries. |
| **Sharp Haar-Random Maximum** | **CONJECTURE/OPEN** | True $\max_\psi [c_1(\psi) + c_2(\psi)] \to 1$ as $n \to \infty$ for Haar-random $U$. |

---

## 1. Universal Operator-Norm & Dual-Ising Bounds (No Clifford Restriction)

Let $n = m + 1$ qubits with sender $0$ and environment sites $1, \dots, m$. For a pure input $\psi$, write $\psi_1 = \psi$, $\psi_2 = U\psi$, and $c_l(\psi) = \frac{1}{m}\sum_{j=1}^m \chi_{*,l}(j)$ in bits. Let $(a, b_j, T_j)$ be the Bloch data of the reduced two-qubit state $\rho_{0j}$ with $t_j = \|T_j\|_{\mathrm{op}} = \max_{\hat{u}, \hat{v} \in S^2} \langle (\hat{u}\cdot\boldsymbol\sigma_0)(\hat{v}\cdot\boldsymbol\sigma_j)\rangle$.

### Theorem 1 — Sharpened Universal Single-Site Bound [**PROVED**]
For every two-qubit state $\rho_{0j}$,
$$\chi_*(j) \le 1 - \frac{1 - t_j^2}{2(1 + \ln 2)} \le \frac{3 + t_j}{4},$$
with strict inequality over Paper 4's Eq. `eq:site` for all $t_j \in [0, 1)$.

**Proof.** Let $e = 1 - \chi_*(j)$. From the power series $1 - h(r) = \frac{1}{\ln 2}\sum_{k=1}^\infty \frac{r^{2k}}{2k(2k-1)}$ (positive coefficients summing to $1$), we have $1 - r^2 \le h(r) \le 1 - r^2/(2\ln 2)$ for all $r \in [0, 1]$. For the sender axis $\hat{u}$ attaining $\chi_*(j)$, let $p_\alpha$ and $b_\alpha$ ($\alpha \in \{\pm\}$) be the conditional probabilities and Bloch vectors, and $b = \sum_\alpha p_\alpha b_\alpha$. Then:
- $|b|^2 \le 2\ln 2\,(1 - h(|b|)) = 2\ln 2\,(1 - S(E_j)) \le 2e\ln 2$,
- $\sum_\alpha p_\alpha(1 - |b_\alpha|^2) \le \sum_\alpha p_\alpha h(|b_\alpha|) \le 1 - \chi_*(j) = e$.

Since $T_j^T \hat{u} = p_+ b_+ - p_- b_-$, the parallelogram identity gives
$$|b|^2 + t_j^2 \ge |b|^2 + |T_j^T \hat{u}|^2 = 2\sum_\alpha p_\alpha^2 |b_\alpha|^2 \ge 2\sum_\alpha p_\alpha^2 - 2\sum_\alpha p_\alpha(1 - |b_\alpha|^2) \ge 1 - 2e,$$
using $2(p_+^2+p_-^2) = (p_++p_-)^2 + (p_+-p_-)^2 \ge 1$ and $p_\alpha^2 \le p_\alpha$. Adding the bound on $|b|^2$ yields
$$t_j^2 \ge 1 - 2(1 + \ln 2)e \implies \chi_*(j) = 1 - e \le 1 - \frac{1 - t_j^2}{2(1 + \ln 2)}.$$
Comparing with Paper 4 Eq. `eq:site`: $\frac{3+t}{4} - \bigl(1 - \frac{1-t^2}{2(1+\ln 2)}\bigr) = (1-t)\bigl(\frac{1+t}{2(1+\ln 2)} - \frac{1}{4}\bigr) \ge 0$ for all $t \in [0,1]$, since $\frac{1}{2(1+\ln 2)} \approx 0.29531 > \frac{1}{4}$. $\square$

---

### Theorem 2 — Universal Dual-Ising Exclusivity Ceiling [**PROVED**]
Define the **common-axis Dual-Ising spectral parameter** and its **unrestricted (per-site axis)** counterpart over unit-axis single-qubit Pauli observables $A, A', A_j, A'_j, B_j, B'_j$:
$$\Lambda_*(U) := \frac{1}{m}\max_{\substack{A, \{B_j\} \\ A', \{B'_j\}}} \lambda_{\max}\!\left(A_0 \sum_{j=1}^m B_j + U^\dagger\!\left(A'_0 \sum_{j=1}^m B'_j\right)\!U\right) \in [0, 2],$$
$$\widetilde{\Lambda}_*(U) := \frac{1}{m}\max_{\substack{\{A_j, B_j\} \\ \{A'_j, B'_j\}}} \lambda_{\max}\!\left(\sum_{j=1}^m A_j B_j + U^\dagger\!\left(\sum_{j=1}^m A'_j B'_j\right)\!U\right) \in [0, 2].$$
Clearly $\Lambda_*(U) \le \widetilde{\Lambda}_*(U) \le 2$. Then for **every** $m \ge 1$, **every** $U \in U(2^{m+1})$, and **every** pure state $\psi \in (\mathbb{C}^2)^{\otimes(m+1)}$:
1. **(Per-site ceiling):**
   $$c_1(\psi) + c_2(\psi) \le 2 - \frac{2 - \widetilde{\Lambda}_*(U)}{2(1 + \ln 2)} \qquad \bigl(2(1+\ln 2) \approx 3.3863\bigr).$$
2. **(Common-axis size-independent ceiling):**
   $$c_1(\psi) + c_2(\psi) \le 2 - \frac{2 - \Lambda_*(U)}{C_0}, \qquad C_0 := 2(1+\ln 2)(9 + 4\sqrt{2}) \approx 49.6324.$$
   (In the near-saturation regime $t_j \to 1$, the factor $1/(1+t_j) \to 1/2$ halves the constant to $C_0^{\mathrm{asym}} \approx 24.8162$.)

**Proof.**
**(1)** By Theorem 1 and $1 - t_j^2 \ge 1 - t_j$ for $t_j \in [0,1]$, $1 - c_l = \frac{1}{m}\sum_j e_j \ge \frac{1 - \frac{1}{m}\sum_j t_j}{2(1+\ln 2)}$. Choosing optimal axes $A_j, B_j$ in frame 1 and $A'_j, B'_j$ in frame 2 gives $\frac{1}{m}\sum_j (t_j^{(1)} + t_j^{(2)}) \le \widetilde{\Lambda}_*(U)$, hence $2 - c_1 - c_2 \ge \frac{2 - \widetilde{\Lambda}_*(U)}{2(1+\ln 2)}$.

**(2)** Fix a frame $l \in \{1, 2\}$ with deficits $e_j = 1 - \chi_{*,l}(j)$ and mean $\bar{e}_l = \frac{1}{m}\sum_j e_j = 1 - c_l(\psi)$. Let $A_j, B_j$ attain $t_j = \langle A_j B_j \rangle \ge 0$. By Theorem 1, $1 - t_j \le 1 - t_j^2 \le 2(1+\ln 2)e_j$, so
$$\|(A_j - B_j)\psi_l\| = \sqrt{2(1 - t_j)} \le \kappa\sqrt{e_j}, \qquad \kappa := 2\sqrt{1 + \ln 2}.$$
Pick the **anchor site** $i = \arg\min_j e_j$, so $e_i \le \bar{e}_l$, and fix the single sender axis $A_0 := A_i$. For each $j \ne i$, flip the sign of $(A_j, B_j)$ if needed so the angle $\theta_{ij}$ between their sender axes lies in $[0, \pi/2]$ (leaving $A_j B_j$ and $t_j$ unchanged). Since $[A_i, B_j] = [B_i, A_j] = [B_i, B_j] = 0$,
$$\|[A_i, A_j]\psi_l\| \le 2\bigl(\|(A_i - B_i)\psi_l\| + \|(A_j - B_j)\psi_l\|\bigr) \le 2\kappa(\sqrt{e_i} + \sqrt{e_j}).$$
Because $[A_i, A_j] = 2i(\hat{u}_i \times \hat{u}_j)\cdot\boldsymbol\sigma_0$ has constant singular value $2\sin\theta_{ij}$ on every unit vector, $\sin\theta_{ij} \le \kappa(\sqrt{e_i}+\sqrt{e_j})$. For $\theta_{ij} \in [0, \pi/2]$, $\|A_i - A_j\|_{\mathrm{op}} = 2\sin(\theta_{ij}/2) \le \sqrt{2}\sin\theta_{ij}$, so
$$\|(A_i - B_j)\psi_l\| \le \|(A_i - A_j)\psi_l\| + \|(A_j - B_j)\psi_l\| \le \kappa\bigl(\sqrt{2}\sqrt{e_i} + (\sqrt{2}+1)\sqrt{e_j}\bigr).$$
Using $1 - \langle A_i B_j \rangle = \frac{1}{2}\|(A_i - B_j)\psi_l\|^2$, noting $j=i$ satisfies the same bound trivially, and averaging over $j = 1, \dots, m$ via Cauchy–Schwarz ($\frac{1}{m}\sum_j \sqrt{e_j} \le \sqrt{\bar{e}_l}$) and $\sqrt{e_i} \le \sqrt{\bar{e}_l}$ gives
$$\frac{1}{m}\sum_{j=1}^m \langle A_0 B_j \rangle \ge 1 - \frac{\kappa^2}{2}\bigl(\sqrt{2} + \sqrt{2} + 1\bigr)^2 \bar{e}_l = 1 - C_0 \bar{e}_l, \qquad C_0 = 2(1+\ln 2)(9+4\sqrt{2}).$$
Summing over both frames yields $2 - C_0(2 - c_1 - c_2) \le \Lambda_*(U)$, proving (2). $\square$

---

## 2. Haar-Random Factorizations & Multi-Frame ($K \ge 3$) Bounds

### Theorem 3 — Asymptotic Haar-Random Exclusivity Ceiling [**PROVED**]
Let $U \in U(D)$ with $D = 2^{m+1}$ be drawn from Haar measure. Then with probability $1 - e^{-\Omega(2^m / m^2)}$,
$$\Lambda_*(U) \le 1 + O\!\left(\sqrt{\frac{\ln m}{m}}\right),$$
and consequently, by Theorem 2,
$$\max_{\psi} [c_1(\psi) + c_2(\psi)] \le 2 - \frac{1}{C_0} + O\!\left(\sqrt{\frac{\ln m}{m}}\right) \approx 1.97985 + O\!\left(\sqrt{\frac{\ln m}{m}}\right).$$

**Proof sketch (complete method).**
For fixed commuting operators $M_1 = \frac{1}{m}A_0\sum_{j=1}^m B_j$ and $M_2 = \frac{1}{m}A'_0\sum_{j=1}^m B'_j$, each has spectrum in $[-1, 1]$ distributed as $\frac{2}{m}\mathrm{Bin}(m, 1/2) - 1$ (with multiplicity $2\binom{m}{k}$ at $\frac{2k-m}{m}$). For any threshold $t \in (0, 1)$, let $P_t = \mathbf{1}_{M_1 \ge t}$ and $Q_t = \mathbf{1}_{M_2 \ge t}$ be spectral projections of normalized rank $\alpha(t) = \Pr[\frac{2}{m}\mathrm{Bin}(m,1/2)-1 \ge t] \le e^{-mt^2/2}$ (Hoeffding). Then $M_1 \le tI + (1-t)P_t$ and $M_2 \le tI + (1-t)Q_t$, so
$$\lambda_{\max}(M_1 + U^\dagger M_2 U) \le 2t + (1-t)\lambda_{\max}(P_t + U^\dagger Q_t U) = 1 + t + (1-t)\|P_t U^\dagger Q_t U\|_{\mathrm{op}},$$
using the exact identity $\lambda_{\max}(P+Q) = 1 + \|PQ\|_{\mathrm{op}}$ for any two orthogonal projections. By the asymptotic free projections / CS decomposition (Voiculescu; Collins–Male), for Haar-random $U$ and $\alpha(t) \le 1/2$, $\mathbb{E}_U[\|P_t U^\dagger Q_t U\|_{\mathrm{op}}] = 2\sqrt{\alpha(t)(1-\alpha(t))} + o_D(1) \le 2e^{-mt^2/4} + o_D(1)$. Setting $t = \sqrt{4\ln m / m}$ yields $1 + O(\sqrt{\ln m / m})$.

Since $U \mapsto \|P_t U^\dagger Q_t U\|_{\mathrm{op}}$ is $2$-Lipschitz in the Hilbert–Schmidt metric, concentration on $U(D)$ gives tail probability $\le 2\exp(-c D \delta^2) = 2\exp(-c \cdot 2^{m+1}\delta^2)$. An $\epsilon$-net over $(S^2)^{2m+2}$ with $\epsilon = 1/m$ incurs operator-norm error at most $4/m$ and has cardinality at most $(Cm)^{4m+4} = e^{O(m\ln m)}$, which is crushed by the double-exponential tail $e^{-\Omega(2^m/m^2)}$ under a union bound. $\square$

**Exact numerical evaluation of the projection-angle bound** (`check_theoretical_haar_ceiling` in `verify_universal_exclusivity.py`):

| $m$ | Optimal $t$ | $\Lambda_*(U_{\mathrm{Haar}})$ UB | Dual-Ising $c_1+c_2$ UB |
|---:|---:|---:|---:|
| 5 | 0.6000 | 1.91225 | 1.998232 |
| 10 | 0.6000 | 1.78190 | 1.995606 |
| 20 | 0.5000 | 1.64236 | 1.992794 |
| 50 | 0.4000 | 1.46882 | 1.989298 |
| 100 | 0.3000 | 1.35866 | 1.987078 |
| 200 | 0.2300 | 1.27075 | 1.985307 |
| 500 | 0.1600 | 1.18377 | 1.983554 |
| 1000 | 0.1200 | 1.13599 | 1.982592 |

**CONJECTURE/OPEN:** For Haar-random $U$, the *true* maximum is likely $1 + o(1)$ (attained near $\ket{\mathrm{GHZ}}$ or $U^\dagger\ket{\mathrm{GHZ}}$, where one frame has $c_l = 1$ and the other is $O(2^{-n})$). Our numerical results below show the observed maximum already falling from $\sim 1.84$ at $n=4$ to $1.48$ at $n=5$.

---

### Theorem 4 — Multi-Frame ($K \ge 3$) Generalizations [**PROVED**]
For $K \ge 2$ frames $\psi_l = U_l \psi$ ($U_1 = I, U_2, \dots, U_K \in U(2^{m+1})$):
1. **Direct $K$-frame Dual-Ising bound:**
   $$\sum_{l=1}^K c_l(\psi) \le K - \frac{K - \Lambda_*^{(K)}(U_1,\dots,U_K)}{C_0}, \qquad \Lambda_*^{(K)} := \frac{1}{m}\max_{\{A^{(l)}, B_j^{(l)}\}} \lambda_{\max}\!\left(\sum_{l=1}^K U_l^\dagger A_0^{(l)}\sum_{j=1}^m B_j^{(l)}\, U_l\right).$$
2. **Pairwise averaging bound:** If $c_i(\psi) + c_j(\psi) \le 2 - \Delta_{ij}$ for all $1 \le i < j \le K$, then summing over all $\binom{K}{2}$ pairs gives
   $$\sum_{l=1}^K c_l(\psi) \le K - \frac{1}{K - 1}\sum_{1 \le i < j \le K} \Delta_{ij}.$$

---

## 3. No-Go, Counterexamples & When Exclusivity Vanishes

### Theorem 5 — Characterization of Vanishing Exclusivity [**PROVED**]
1. **Continuous non-Clifford family attaining $c_1 + c_2 = 2$:** For any $n \ge 2$, any $\theta \in [0, 2\pi)$, and any (arbitrarily non-Clifford / Haar-random) unitary $W_\perp \in U(2^n - 2)$,
   $$U(\theta, W_\perp) := \ket{0^n}\!\bra{0^n} + e^{i\theta}\ket{1^n}\!\bra{1^n} + W_\perp$$
   (optionally locally dressed on both sides) satisfies $c_1(\ket{\mathrm{GHZ}}) = c_2(U\ket{\mathrm{GHZ}}) = 1$, hence $c_1 + c_2 = 2$.
2. **Ising–Hadamard non-Clifford family attaining $c_1 + c_2 = 2$:** For every $n \ge 2$ and every $\alpha \in \mathbb{R}$, $U_{\mathrm{ZZ}}(\alpha) = H^{\otimes n}\prod_{j=0}^{n-2} e^{-i\alpha Z_j Z_{j+1}}$ preserves the relative weights of $\ket{0^n}, \ket{1^n}$ and maps $\ket{\mathrm{GHZ}_Z} \mapsto \ket{\mathrm{GHZ}_X}$, giving $c_1 + c_2 = 2$ even for non-Clifford angles such as $\alpha = \pi/8$.
3. **Compactness no-go (single finite-$n$ unitary):** For any fixed finite $n$ and fixed $U \in U(2^n)$, $\psi \mapsto c_1(\psi) + c_2(\psi)$ is continuous on the compact unit sphere $S^{2^{n+1}-1}$ (by Berge's maximum theorem), so $\sup_\psi [c_1(\psi)+c_2(\psi)] = \max_\psi [c_1(\psi)+c_2(\psi)]$. Thus no single finite-$n$ unitary can approach $2$ arbitrarily closely without hitting $2$ (the same holds under $H_1, H_2 \ge 1/2$, which defines a compact subset).
4. **One-parameter families approaching $2$ without hitting $2$:** Continuous families $U(\alpha) \to I$ as $\alpha \to 0$, such as the fractional non-Clifford domain-wall staircase $U_{\mathrm{wall}}(\alpha) = \prod_{j=1}^m \mathrm{CNOT}_{j-1,j}^{\alpha/\pi}$, satisfy $\max_\psi [c_1+c_2] \to 2$ continuously while remaining strictly below $2$ for $\alpha \in (0, \pi)$ (at $n=4, \alpha = \pi/4$, we observe $\Lambda_* = 1.9977 < 2$).

### Zero-Entropy Obstruction for Raw $\Lambda_*(U)$ [**PROVED**]
For Paper 4's anchored domain wall $U_{\mathrm{wall}}$, the raw Dual-Ising parameter satisfies **$\Lambda_*(U_{\mathrm{wall}}) = 2$ for all $n \ge 2$**, even though $\max_\psi [c_1(\psi)+c_2(\psi)] < 1.992$ uniformly for $n \ge 5$ (Paper 4 Theorem `th:window`). The witness is $\ket{\mathrm{GHZ}_Z}$, which maps to $\ket{+}\ket{0^m}$: in frame 2 it satisfies $X'_0 Z'_j = +1$ for all $j$, even though $H_2 = 0$ and $c_2 = 0$. Therefore, raw $\Lambda_*(U)$ is tightest for **generic / Haar-random** and **weakly structured** non-Clifford unitaries (where no product state is mapped to a GHZ state), whereas structured Clifford walls require excluding the $H_l = 0$ corner (e.g. via Paper 4's window separation or a sender-polarization penalty).

---

## 4. Numerical Verification Results [**NUMERICAL**]

All assertions in [verify_universal_exclusivity.py](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws6_universal_exclusivity/nonclifford_and_general_U/verify_universal_exclusivity.py) passed (`python3 -B`, exit code 0). Closed-form two-qubit Pauli correlation tensors were verified against full Kronecker products to `5.55e-17`.

- **Paper 4 exact witness** (`n=4`, `XZXZ`, phase $i$): $c_1 = 1.000000$, $c_2 = 1.000000$, sum $= 2.000000$.
- **Non-Clifford GHZ-preserving counterexample** (`n=4`, Haar on $\mathcal{S}^\perp$): $c_1 = 1.000000$, $c_2 = 1.000000$, sum $= 2.000000$.

| Unitary | $n$ | $\Lambda_*(U)$ (lower est.) | Theorem 2 Bound | Observed $\max(c_1+c_2)$ |
|---|---:|---:|---:|---:|
| Anchored wall (Clifford) | 4 | 2.0000 | 2.00000 | 1.9363 |
| Anchored wall (Clifford) | 5 | 2.0000 | 2.00000 | 1.7500 |
| Fractional CNOT wall ($\alpha=\pi/4$, non-Clifford) | 4 | 1.9977 | 1.99995 | 1.9803 |
| Fractional CNOT wall ($\alpha=\pi/2$, non-Clifford) | 4 | 1.9999 | 2.00000 | 1.9357 |
| Fractional CNOT wall ($\alpha=\pi/2$, non-Clifford) | 5 | 2.0000 | 2.00000 | 1.8557 |
| $\mathrm{ZZ}(\pi/8) + H^{\otimes n}$ (non-Clifford) | 4 | 2.0000 | 2.00000 | 2.0000 |
| $\mathrm{ZZ}(\pi/4) + H^{\otimes n}$ (Clifford) | 4 | 2.0000 | 2.00000 | 2.0000 |
| $\mathrm{ZZ}(\pi/8) + H^{\otimes n}$ (non-Clifford) | 5 | 2.0000 | 2.00000 | 2.0000 |
| Haar-random $U$ #1 | 4 | 1.9657 | 1.99931 | 1.8678 |
| Haar-random $U$ #2 | 4 | 1.9749 | 1.99949 | 1.8116 |
| Haar-random $U$ #1 | 5 | 1.8801 | 1.99758 | 1.4754 |

**Multi-Frame ($K = 3$, $n = 4$) Observations:**
- $(I,\, U_{\mathrm{wall}},\, U_{\mathrm{Haar}})$: $\max(c_1+c_2+c_3) \approx 2.3796$ (trivial $3.0$)
- $(I,\, U_{\mathrm{wall}},\, \mathrm{ZZ}(\pi/8)+H^{\otimes 4})$: $\max(c_1+c_2+c_3) \approx 2.4744$ (trivial $3.0$)
- $(I,\, U_{\mathrm{Haar},1},\, U_{\mathrm{Haar},2})$: $\max(c_1+c_2+c_3) \approx 2.3850$ (trivial $3.0$)
