# Landmark 3: Dynamical "Preferred Space" Selection Principle

**Track:** `ws7_landmark_targets/preferred_space_selection/`  
**Bridges:** Paper 3 (*Dual Local Factorizations / Emergent Space*) $\times$ Paper 4 & WS6 (*Factorization Exclusivity / Quantum Darwinism*)  
**Scripts:** [holevo_utils.py](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/preferred_space_selection/holevo_utils.py) · [exp1_star_and_ising_frames.py](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/preferred_space_selection/exp1_star_and_ising_frames.py) · [exp2_paper3_dual_local.py](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/preferred_space_selection/exp2_paper3_dual_local.py) · [exp3_lightcone_and_scaling.py](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/preferred_space_selection/exp3_lightcone_and_scaling.py)  
**Data:** [exp1_results.json](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/preferred_space_selection/exp1_results.json) · [exp2_results.json](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/preferred_space_selection/exp2_results.json) · [exp3_results.json](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/preferred_space_selection/exp3_results.json)

> **Honest verification note:** All proofs, exact checks, and numerical experiments were produced by AI agents and verified offline with `python3 -B` (assertions enabled, exit code 0). No human has audited the proofs yet.

---

## Executive Summary

| Result | Status | Statement |
|---|---|---|
| **Theorem 1** (Haar & Clifford Exponential Suppression) | **PROVED** | For *any* pure state $\ket{\psi}$ on $n = m+1$ qubits and $U$ drawn from Haar measure on $U(2^n)$ *or* uniformly from the Clifford group $\mathcal{C}_n$, $\mathbb{E}_U[c_2(\psi)] \le \frac{15}{\ln 2\,(2^n+1)} \approx 21.641 \cdot 2^{-n}$. |
| **Theorem 2** (Dynamical Preferred-Space Separation) | **PROVED** | For the broadcast Hamiltonian $H_{\rm star} = J Z_0 \sum_{j=1}^m Z_j$ from $\ket{+}^{\otimes n}$, Frame 1 attains peak $c_1 = 1$ and exact time average $\overline{c}_1 \approx 0.5573 \ge \tfrac{1}{2}$ for all $n$, while generic Haar/Clifford frames obey $\mathbb{E}_U[\overline{c}_2] \le \frac{15}{\ln 2\,(2^n+1)}$ (exponentially zero!). |
| **Theorem 3** (Exact Domain-Wall Nulling of $H_{\rm star}$) | **PROVED** | Under Paper 4's anchored domain wall $U_{\rm dw}$, $U_{\rm dw} H_{\rm star} U_{\rm dw}^\dagger = J Z_1 + J \sum_{j=2}^m Z_0 Z_{j-1} Z_j$, forcing $c_2^{\rm dw}(t) \equiv 0$ identically for *all* $t \ge 0$ and *all* $n \ge 2$ starting from $\ket{+}^{\otimes n}$. |
| **Haar Concentration Tail (Lévy)** | **PROVED** | For Haar-random $U \in U(2^n)$ and any fixed $\ket{\psi}$, $c_2(\psi) \le \frac{15}{\ln 2(2^n+1)} + \frac{4}{\ln 2}\delta$ with probability $\ge 1 - m\exp\!\bigl(-\frac{2^{n+1}\delta^2}{144\pi^3}\bigr)$. Choosing $\delta = 2^{-n/3}$ gives $c_2(\psi) = O(2^{-n/3})$ with probability $1 - m e^{-\Omega(2^{n/3})}$. |
| **Paper 3 Dual-Local Dynamics** | **NUMERICAL** | On all three Paper 3 dual-local pairs (*anchored walls*, *mirror CZ / $\alpha=\pi/8$*, *rotated hopping*), 2-locality alone does *not* generate strong dynamical objectivity: both $c_1(t)$ and $c_2(t)$ decay from $n=4$ to $n=6$ even when static $\ket{\mathrm{GHZ}_Z}$ hits $(1,1)$. |
| **1D Ising vs. Star Broadcast** | **NUMERICAL** | A generic 1D mixed-field Ising chain ($n=6$) is a weak broadcaster even in Frame 1 (`peak=0.210`, `avg=0.137`), contrasting sharply with $H_{\rm star}$ (`peak=1.000`, `avg=0.557`). |
| **Light-Cone / Depth-1 Collapse** | **NUMERICAL** | Random brickwork Cliffords collapse $c_2$ on $\ket{\mathrm{GHZ}_Z}$ at depth $D=1$ (`n=8`: `1.000 → 0.226 → 0.095 → 0.048` at $D=0,1,2,3$; 75% exact zero at $D=3$). |
| **Conjecture: Exact Page Constant for $c_2$** | **CONJECTURE/OPEN** | For Haar-random states, $\mathbb{E}[c_2]$ scales with Page's mutual-information constant $\Theta(2^{-n})$ ($\mathbb{E}[I(0:E_j)] \sim \frac{9}{2\ln 2\cdot 2^n} \approx 6.492\cdot 2^{-n}$), tightly below our elementary bound $21.641\cdot 2^{-n}$. |

---

## 1. Exact Theory: Preferred-Space Selection Theorems

Let $n = m + 1$ qubits with sender $0$ and environment sites $1, \dots, m$, Hilbert space dimension $D = 2^n$. For a pure state $\ket{\psi}$, write $\ket{\psi_1} = \ket{\psi}$ and $\ket{\psi_2} = U\ket{\psi}$. The singleton Holevo objectivity in frame $l \in \{1,2\}$ (in bits) is
$$c_l(\psi) := \frac{1}{m}\sum_{j=1}^m \chi_{*,l}(j), \qquad \chi_{*,l}(j) := \max_{M_0 \in \mathrm{PVM}_2} \chi(M_0 : E_j)_{\psi_l}.$$

### Theorem 1 — Exponential Suppression in Haar & Random Clifford Frames [**PROVED**]
For **every** $n \ge 2$, **every** pure state $\ket{\psi} \in (\mathbb{C}^2)^{\otimes n}$, and $U$ drawn either from **Haar measure on $U(2^n)$** or **uniformly from the $n$-qubit Clifford group $\mathcal{C}_n$**:
$$\mathbb{E}_U\!\left[c_2(\psi)\right] \le \frac{15}{\ln 2\,(2^n + 1)}.$$
Moreover, by Markov's inequality (both Haar and Clifford),
$$\Pr_U\!\left[c_2(\psi) \ge \varepsilon\right] \le \frac{15}{\varepsilon \ln 2\,(2^n + 1)},$$
and for Haar-random $U$ specifically, Lévy's lemma on $S^{2D-1}$ yields, for every $\delta > 0$,
$$\Pr_{U \sim \mathrm{Haar}}\!\left[c_2(\psi) \ge \frac{15}{\ln 2\,(2^n + 1)} + \frac{4}{\ln 2}\,\delta\right] \le m \exp\!\left(-\frac{2^{n+1}\delta^2}{144\pi^3}\right).$$

**Proof.** Fix any site $j \in \{1,\dots,m\}$ and let $\rho_{0j}$ be the two-qubit reduced state of $\ket{\phi} = U\ket{\psi}$ with eigenvalues $\lambda_1,\dots,\lambda_4 \ge 0$, $\sum_i \lambda_i = 1$. Since Holevo information is upper bounded by quantum mutual information and single-qubit von Neumann entropies satisfy $S(\rho_0), S(\rho_j) \le 1$ bit:
$$\chi_{*,2}(j) \le I(0 : E_j) = S(\rho_0) + S(\rho_j) - S(\rho_{0j}) \le 2 - S(\rho_{0j}) = \frac{1}{\ln 2}\sum_{i=1}^4 \lambda_i \ln(4\lambda_i).$$
Applying the elementary inequality $\ln u \le u - 1$ for all $u > 0$ gives
$$2 - S(\rho_{0j}) \le \frac{1}{\ln 2}\sum_{i=1}^4 \lambda_i(4\lambda_i - 1) = \frac{4\operatorname{Tr}(\rho_{0j}^2) - 1}{\ln 2}.$$
Because $\operatorname{Tr}(\rho_{0j}^2) = \operatorname{Tr}[(\ket{\phi}\!\bra{\phi})^{\otimes 2}(\mathrm{SWAP}_{0j}\otimes I_{\rm rest})]$ is a degree-2 polynomial in $\ket{\phi}\!\bra{\phi}$, and the $n$-qubit Clifford group $\mathcal{C}_n$ is an exact unitary 2-design (indeed a 3-design), Haar and uniform Clifford averages coincide identically. For bipartition $d_A = 4$, $d_B = D/4 = 2^{n-2}$:
$$\mathbb{E}_U\!\left[\operatorname{Tr}(\rho_{0j}^2)\right] = \frac{d_A + d_B}{d_A d_B + 1} = \frac{4 + 2^{n-2}}{2^n + 1} \implies 4\mathbb{E}_U[\operatorname{Tr}(\rho_{0j}^2)] - 1 = \frac{15}{2^n + 1}.$$
Averaging over $j=1,\dots,m$ yields $\mathbb{E}_U[c_2(\psi)] \le \frac{15}{\ln 2(2^n+1)}$. Markov's inequality follows directly since $c_2(\psi) \ge 0$. For the Haar tail, $g(\phi) = \operatorname{Tr}(\rho_{0j}(\phi)^2)$ on the unit sphere $S^{2D-1}$ has real gradient bounded in norm by $4\|\rho_{0j}\|_{\rm op} \le 4$ (Lipschitz constant $L \le 4$). Applying Lévy's lemma $\Pr[g - \mathbb{E}g \ge \delta] \le \exp\!\bigl(-\frac{2D\delta^2}{9\pi^3 L^2}\bigr)$ and a union bound over $j=1,\dots,m$ completes the proof. $\square$

*Remark (Tightness vs. Page's Theorem):* Our elementary two-line bound is within a factor of $2$ of Page's exact asymptotic $\mathbb{E}[2 - S(\rho_{0j})] = \frac{15}{2\ln 2 \cdot 2^n} + O(2^{-2n}) \approx 10.820 \cdot 2^{-n}$ and a factor of $3.33$ of the exact mutual-information asymptotic $\mathbb{E}[I(0:E_j)] = \frac{9}{2\ln 2 \cdot 2^n} + O(2^{-2n}) \approx 6.492 \cdot 2^{-n}$.

---

### Theorem 2 — Dynamical Preferred-Space Selection Principle [**PROVED**]
Let $H_{\rm star} = J Z_0 \sum_{j=1}^m Z_j$ ($J > 0$) evolve the product state $\ket{\psi_0} = \ket{+}^{\otimes n}$. Then:
1. **Local Frame $\mathcal{F}_1$ (Exact):** For all $t \ge 0$ and all $n \ge 2$,
   $$c_1(t) = h_2\!\left(\frac{1 + |\cos(2Jt)|}{2}\right) \ge \sin^2(2Jt),$$
   achieving peak objectivity $c_1\!\bigl(\frac{\pi}{4J}\bigr) = 1$ and exact time average over any period $T = \frac{\pi}{2J}$:
   $$\overline{c}_1 = \frac{2}{\pi}\int_0^{\pi/2} h_2\!\left(\frac{1 + \cos\theta}{2}\right)d\theta \approx 0.557305 \ge \frac{1}{2}.$$
2. **Generic Non-Local Frames (Exact):** By linearity of expectation (Fubini's theorem) and Theorem 1, for both $U \sim \mathrm{Haar}$ and $U \sim \mathrm{Unif}(\mathcal{C}_n)$,
   $$\mathbb{E}_U[\overline{c}_2] = \frac{1}{T}\int_0^T \mathbb{E}_U[c_2(\psi(t))]\,dt \le \frac{15}{\ln 2\,(2^n + 1)}.$$
   Thus the time-averaged preferred-frame gap satisfies $\overline{c}_1 - \mathbb{E}_U[\overline{c}_2] \ge \frac{1}{2} - O(2^{-n})$, and the peak gap satisfies $c_1\!\bigl(\frac{\pi}{4J}\bigr) - \mathbb{E}_U\!\bigl[c_2(\tfrac{\pi}{4J})\bigr] \ge 1 - O(2^{-n})$.

**Proof.** In Frame 1, $\ket{\psi(t)} = \frac{1}{\sqrt{2}}(\ket{0}_0 \otimes_j \ket{\phi_+(t)}_j + \ket{1}_0 \otimes_j \ket{\phi_-(t)}_j)$ with $\ket{\phi_\pm(t)} = e^{\mp i Jt Z}\ket{+}$. The conditional states on site $j$ are pure with overlap $|\langle \phi_+ | \phi_- \rangle| = |\cos(2Jt)|$, so measuring qubit $0$ in $Z$ attains $\chi_{*,1}(j) = S(\rho_j) = h_2\bigl(\frac{1+|\cos(2Jt)|}{2}\bigr)$ (which equals the universal upper bound $S(\rho_j)$). Using $h_2\bigl(\frac{1+r}{2}\bigr) \ge 1 - r^2$ gives $c_1(t) \ge \sin^2(2Jt)$, whose period average is $1/2$. Part (2) follows immediately from Theorem 1 and Tonelli/Fubini. $\square$

---

### Theorem 3 — Exact Domain-Wall Nulling of $H_{\rm star}$ [**PROVED**]
Let $U_{\rm dw}$ be Paper 4's anchored domain-wall unitary ($y_0 = x_0$, $y_i = x_{i-1} \oplus x_i$ for $i \ge 1$). Then:
$$U_{\rm dw} H_{\rm star} U_{\rm dw}^\dagger = J Z_1 + J \sum_{j=2}^m Z_0 Z_{j-1} Z_j.$$
Starting from $\ket{\psi_0} = \ket{+}^{\otimes n}$ (which is fixed by $U_{\rm dw}$), the Frame 2 objectivity vanishes **identically**:
$$c_2^{\rm dw}(t) \equiv 0 \qquad \forall t \ge 0,\; \forall n \ge 2.$$

**Proof.** Under $U_{\rm dw}$, $Z_0 \mapsto Z_0$ and $Z_j \mapsto Z_{j-1} Z_j$ for $j \ge 1$. Hence $Z_0 Z_1 \mapsto Z_1$ and $Z_0 Z_j \mapsto Z_0 Z_{j-1} Z_j$ for $j \ge 2$. Since $\mathrm{CNOT}\ket{++} = \ket{++}$, $U_{\rm dw}\ket{+}^{\otimes n} = \ket{+}^{\otimes n}$. The transformed Hamiltonian consists of mutually commuting $Z$-products, each of which acts on $\ket{+}^{\otimes n}$ by attaching local phases. Tracing out all qubits except $\{0, j\}$: for $j=1$, no term couples $0$ and $1$; for $j \ge 2$, the only term touching $0$ and $j$ is $Z_0 Z_{j-1} Z_j$, whose phase averages to zero upon tracing out $j-1$ in the $X$-basis ($\bra{+}Z_{j-1}\ket{+} = 0$). Hence $\rho_{0j}(t) = \rho_0(t) \otimes \rho_j(t)$ for all $j$ and $t$, so $I(0:E_j) = 0$ and $c_2^{\rm dw}(t) = 0$. $\square$

---

## 2. Numerical Verification Tables

### Table 1 — Star Broadcast Plateau ($Jt = \pi/4$, $c_1 = 1.000$) Across Frames [**NUMERICAL**]
From [exp1_results.json](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/preferred_space_selection/exp1_results.json):

| $n$ | $c_1$ | Haar mean | Clifford mean | Proved bound $\frac{15}{\ln 2(2^n+1)}$ | Page $2-S$ | BW $D=1$ | BW $D=2$ | BW $D=3$ | $U_{\rm dw}$ ($Y$/$Z$) | $U_{\rm star}, U_{\rm path}, U_{K_n}$ on $\mathrm{GHZ}_Z$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 1.000 | 0.4595 | 0.5917 | 2.4045 | 1.3525 | 0.883 | 0.817 | 0.517 | 0.000 / 0.000 | 1.000, 1.000, 1.000 |
| 4 | 1.000 | 0.2865 | 0.5000 | 1.2730 | 0.6763 | 0.500 | 0.467 | 0.511 | 0.000 / 0.000 | 1.000, 1.000, 1.000 |
| 5 | 1.000 | 0.1452 | 0.2625 | 0.6558 | 0.3381 | 0.392 | 0.250 | 0.225 | 0.000 / 0.000 | 1.000, 1.000, 1.000 |
| 6 | 1.000 | 0.0769 | 0.1067 | 0.3329 | 0.1691 | 0.230 | 0.160 | 0.170 | 0.000 / 0.000 | 1.000, 1.000, 1.000 |
| 7 | 1.000 | **0.0381** | **0.0889** | **0.1678** | 0.0845 | 0.317 | 0.083 | 0.100 | **0.000 / 0.000** | 1.000, 1.000, 1.000 |

Every empirical Haar mean drops by almost exactly $2\times$ per added qubit and sits strictly below our proved bound at every $n$ (and roughly $2\times$ below Page's $2-S$ asymptotic). On the `n=6` star time series ($t \in [0, \pi/2]$): exact analytic $\overline{c}_1 = 0.557305$ (grid: `0.557274`), vs. Haar `0.0662`, Clifford `0.1177`, $U_{\rm dw}$ `6.88e-15`, $U_{\rm path}$ `0.0733`, $U_{K_n}$ `0.2558`, and $U_{\rm star}$ `0.5573` (exact preservation since $U_{\rm star}$ commutes with $H_{\rm star}$!).

### Table 2 — 1D Mixed-Field Ising Chain ($n=6$, $J=1, h_x=0.8, h_z=0.25$, $t \in [0,6]$) [**NUMERICAL**]
| Frame | Peak $c$ | Time-avg $\overline{c}$ | Note |
|---|---:|---:|---|
| Local Frame 1 | 0.210 | 0.137 | Local Ising scrambles, does *not* broadcast |
| Haar-random $U$ | 0.086 | 0.075 | Suppressed |
| Random Clifford $U$ | 0.200 | 0.084 | Suppressed |
| Brickwork $D=1,2,3$ | 0.216 / 0.154 / 0.280 | 0.141 / 0.115 / 0.107 | Comparable to Frame 1 |
| Anchored DW $U_{\rm dw}$ | 0.261 | 0.170 | Slightly exceeds Frame 1 |
| Graph $U_{\rm star}$ / $U_{K_n}$ | **1.000** / **1.000** | 0.280 / 0.178 | Exact peak at $t=0$ (LC-equivalent GHZ!) |

*Note:* $U_{\rm star}\ket{+}^{\otimes n}$ and $U_{K_n}\ket{+}^{\otimes n}$ are LC-equivalent graph states (complete graph $K_n$ is LC-equivalent to the star graph $S_n$ by local complementation at qubit 0), giving exact $c_2(0) = 1.000$ at $t=0$.

---

## 3. Paper 3 Dual-Local Factorizations: When *Both* Frames Have 2-Local Laws [**NUMERICAL**]

From [exp2_results.json](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/preferred_space_selection/exp2_results.json), evolving $e^{-i H_1 t}\ket{\psi_0}$ ($t \in [0, 10]$) for all three exact dual-local pairs in Paper 3 Proposition 1:

| Pair ($n=6$) | Ground state `(c1, c2)` | $\ket{+}^{\otimes 6}$ peak `sum (c1,c2)` | Best random product peak `sum (c1,c2)` | Static $\ket{\mathrm{GHZ}_Z}$ `(c1,c2)` |
|---|---|---|---|---|
| **Anchored DW** | (0.401, **0.000**) | 0.355 (0.355, **0.000**) | 0.544 (0.267, 0.277) | (1.000, **0.000**) |
| **Mirror CZ ($\alpha=\pi/2$)** | (0.014, **0.129**) | 0.424 (0.148, 0.275) | 0.373 (0.196, 0.177) | (**1.000, 1.000**) |
| **Mirror $\alpha=\pi/8$ (path vs ladder)** | (0.014, **0.036**) | 0.338 (0.144, 0.194) | 0.443 (0.248, 0.195) | (**1.000, 1.000**) |
| **Rotated hopping** | (0.213, **0.000**) | 0.274 (0.221, 0.054) | 0.515 (0.213, 0.302) | (**1.000, 1.000**) |

At $n=4$ the same qualitative pattern holds with higher finite-size peaks (`anchored_dw` best random product `1.118`, `mirror_cz_full` `1.065`, `mirror_pi_over_8` `1.177`, `rotated_hopping` `0.892`).

**Core unification insight:**
- **Paper 3** proved that *2-locality alone does not fix the emergent spatial metric* (the same ground state gives a 1D path $P_n$ in $\mathcal{F}_1$ and a ladder $P_2 \square P_{n/2}$ in $\mathcal{F}_2$).
- **Landmark 3** shows the exact dual statement for Quantum Darwinism: *2-locality alone does not create dynamical objectivity either.* Even when a dual pair *permits* static $(c_1, c_2) = (1, 1)$ (as Mirror CZ, Mirror $\pi/8$, and Rotated Hopping all do on $\ket{\mathrm{GHZ}_Z}$), **generic 2-local Hamiltonian dynamics fails to achieve high simultaneous objectivity $c_1 + c_2$** and shrinks sharply with $n$. In contrast, on a **broadcast** Hamiltonian ($H_{\rm star}$), **both** peak and time-averaged objectivity sharply select the preferred local frame ($1$ vs. $O(2^{-n})$ for Haar/Clifford, $1$ vs. $0$ for $U_{\rm dw}$).

---

## 4. Finite-Time / Continuous Deformation & Brickwork Light-Cone [**NUMERICAL**]

From [exp3_results.json](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws7_landmark_targets/preferred_space_selection/exp3_results.json):

1. **Paper 3 Mirror rotation $U_\alpha$ ($n=6$):**
   - On `GHZ_Z`: $c_2(\alpha) \equiv 1.0000$ for all $\alpha \in [0, \pi/2]$ (since $Z_i Z_{\bar{i}}$ commutes with the $Z$-basis GHZ stabilizers).
   - On `Star_Y` (the actual state created by $H_{\rm star}$ from $\ket{+}^{\otimes 6}$): smooth monotonic decay $c_2(\alpha) = 1.0000\;(\alpha=0) \to 0.7917\;(\alpha=\pi/8,\text{ ladder}) \to 0.4395\;(\alpha=\pi/4) \to 0.0000\;(\alpha=\pi/2)$.
2. **Paper 3 Continuous anchored DW $U_{\rm dw}(\theta)$ ($n=6$):**
   - On `GHZ_Z`: smooth decay $1.0000\;(0) \to 0.6009\;(\pi/2) \to 0.0000\;(\pi)$.
   - On `Star_Y`: faster decay $1.0000\;(0) \to 0.3775\;(\pi/2) \to 0.0000\;(\pi)$.
3. **Random Brickwork Clifford Depth Collapse on `GHZ_Z`:**

| $n$ | $D=0$ | $D=1$ | $D=2$ | $D=3$ | $D=4$ | $D=5$ | `frac_zero` at $D=3$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 1.000 | 0.168 | 0.168 | 0.160 | 0.168 | 0.128 | 0.36 |
| 8 | 1.000 | **0.226** | **0.095** | **0.048** | 0.048 | 0.060 | **0.75** |

Even **one layer** of random nearest-neighbor 2-qubit Cliffords drops $c_2$ by $\sim 77\text{--}83\%$, and by depth $D=3$ at $n=8$, **75% of brickwork circuits yield exact $c_2 = 0.000$**.

---

## 5. Open Problems
1. **Tighten Theorem 1's constant** from $\frac{15}{\ln 2(2^n+1)}$ down to Page's mutual-information constant $\frac{9}{2\ln 2 \cdot 2^n}$ (or compute the exact asymptotic $\mathbb{E}[c_2] / 2^{-n}$ for Haar-random pure states).
2. **Analytical brickwork decay law:** Prove that a depth-$D$ random brickwork Clifford circuit drives $\mathbb{E}[c_2(\mathrm{GHZ}_Z)] \le e^{-\Omega(D)}$ (or even drops to $O(2^{-D})$ in 1D).
3. **Broadcast-perturbed Hamiltonians:** Prove robustness of Theorem 2 when $H = H_{\rm star} + \varepsilon H_{\rm local}$ with small $\varepsilon$ over finite Darwinism plateaus.
