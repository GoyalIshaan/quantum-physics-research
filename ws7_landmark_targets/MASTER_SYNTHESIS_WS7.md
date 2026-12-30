# One-world theorem and preferred-space selection: summary

The [theorem sheet](../docs/OPTION_A_MASTER_SYNTHESIS.md) has the corrected final statements. Where this page differs, the sheet is right.

---

## 1. Landmark 1 — "At Most One Objective World" (`one_world_theorem/`)

| # | Result | Statement |
|---|---|---|
| **1.1** | **Symplectic $\kappa(U)$ Union Bound** | For random $U \in \mathcal{C}_n$, $\Pr[\kappa(U) \ge k] \le 9^n \prod_{i=0}^{k-1}\frac{(2^{n-1-i}-1)^2}{(2^{k-i}-1)(2^{2n-2i}-1)} \le \frac{9^n}{\phi}2^{-k(k+5)/2}$ ($\phi \approx 0.2888$). Thus $\kappa(U) \le \lceil\sqrt{2(1+\log_2 9)n}\rceil \approx 2.89\sqrt{n}$ w.p. $1 - 2^{-\Omega(n)}/\phi$. |
| **1.2** | **Random Clifford One-World (ALL Pure States)** | Because $L_2^\perp/L_2 \cong \mathbb{F}_2^2$ limits isotropic projection dimension to $\le 1$, $\operatorname{rank}_{\mathbb{F}_2}(G) \ge m - \kappa(U) - 1$, yielding $k_1 + k_2 \le n + \kappa(U) \implies \max_{\psi,A,B}(k_1+k_2)/m \le 1 + O(1/\sqrt{n}) \to \mathbf{1}$ w.p. $1 - 2^{-\Omega(n)}$ for **all** pure states (no stabilizer assumption). |
| **1.3** | **Haar Classical One-World Theorem** | Via entropy subadditivity, Maassen–Uffink, Haar Beta tail, and $\epsilon$-net union bound on $(S^2)^{2n}$: $\max_\psi [\bar{I}_1(\psi) + \bar{I}_2(\psi)] \le \mathbf{1 + \frac{2\log_2 n + O(1)}{m}}$ w.p. $1 - 2^{-\Omega(n^2)}$. |
| **1.4** | **Haar Holevo Ceiling** *(superseded)* | Superseded by the sharp ceiling $1+\frac{2\log_2 n+O(1)}{m}$ ([proof](../docs/PROOFS.md#1-the-sharp-ceiling-for-random-slicings)). The earlier route rested on an inequality still unproved for mixed states: using $g(\chi) = 1 - h(\sqrt{1 - (h^{-1}(\chi))^2})$ and Jensen's inequality with Thm 1.3: $\max_\psi [\bar{\chi}_1(\psi) + \bar{\chi}_2(\psi)] \le 2g^{-1}(1/2) + O(\frac{\log n}{n}) = \mathbf{1.390627} + O(\frac{\log n}{n})$ w.p. $1 - 2^{-\Omega(n^2)}$. |
| **1.5** | **Tripartite EUR Sender-Axis Alignment** | For distinct environment sites $j \neq k$: $\chi(\hat{u}_j : E_j) + \chi(\hat{u}_k : E_k) \le 1 + \log_2(1 + |\hat{u}_j\cdot\hat{u}_k|)$. |

- **Superposition Counterexample Check:** $\sqrt{p}\,g_1 + \sqrt{1-p}\,U^\dagger g_2$ gives $1-h(p)+1-h(1-p)<1$ on $(0,1)$ and peaks at $p\in\{0,1\}$ (with $c_2(|{\rm GHZ}\rangle)$ dropping from `0.3454` at $n=4$ to `0.0154` at $n=8$).

---

## 2. Landmark 3 — Dynamical "Preferred Space" Selection (`preferred_space_selection/`)

| # | Result | Statement |
|---|---|---|
| **3.1** | **Exact 2-Design & Lévy Suppression** | For **any** pure state $|\psi\rangle$ on $n=m+1$ qubits and $U$ drawn from Haar $U(2^n)$ **or** uniform Clifford $\mathcal{C}_n$: $\mathbb{E}_U[c_2(\psi)] \le \frac{15}{\ln 2\,(2^n+1)} \approx 21.641\cdot 2^{-n}$. Lévy's lemma on $S^{2D-1}$ gives exponential concentration around this bound for Haar $U$. |
| **3.2** | **Dynamical Preferred-Space Selection ($H_{\rm star}$)** | For $H_{\rm star} = J Z_0 \sum_{j=1}^m Z_j$ from $|+\rangle^{\otimes n}$, Frame 1 reaches peak $c_1(\pi/(4J)) = 1.000$ and exact period average $\overline{c}_1 \approx 0.557305 \ge 1/2$ independent of $n$, while $\mathbb{E}_U[\overline{c}_2] \le \frac{15}{\ln 2\,(2^n+1)}$ for both Haar and Clifford frames. |
| **3.3** | **Domain-Wall Nulling of $H_{\rm star}$** | Under the **forward** anchored domain wall $U_{\rm dw}$ ($y_0=x_0, y_i=x_{i-1}\oplus x_i$), the true transformed Hamiltonian is $U_{\rm dw} H_{\rm star} U_{\rm dw}^\dagger = J\sum_{j=1}^m Z_1\cdots Z_j$ — **qubit 0 completely decouples**, so $c_2^{\rm dw}(t) \equiv 0$ identically for all $t\ge 0, n\ge 2$. *(The reverse map is different: $U_{\rm dw}^\dagger H_{\rm star} U_{\rm dw} = JZ_1 + J\sum_{j=2}^m Z_0 Z_{j-1} Z_j$ gives $c_2^{\rm rev}=1.000$ at $n=3, Jt=\pi/4$.)* |

- **Paper 3 Dual-Local Factorizations Finding (`NUMERICAL`):** Across all three Paper 3 pairs at $n=4,6$, **2-locality alone does NOT produce strong dynamical objectivity** — natural evolution gives low, decaying $c_1, c_2$. (Notably, on the $n=6$ mirror ground state, the **ladder** frame beats the **path** frame: `(0.014, 0.129)` for full CZ and `(0.014, 0.036)` for $\alpha=\pi/8$.)
- **Brickwork Light-Cone Collapse (`NUMERICAL`):** On $|\mathrm{GHZ}_Z\rangle$ at $n=8$, random brickwork Cliffords collapse $c_2$ immediately: `1.000 → 0.226 → 0.095 → 0.048` for depths $D=0,1,2,3$ (**75%** exact zero at $D=3$).

---

## 3. Open problems
1. **Accessible information:** Prove $I_{\rm acc} \ge g(\chi)$ for all mixed binary qubit ensembles.
2. **Tightness of $\kappa(U)$:** Is $\kappa(U) = \Theta(\sqrt{n})$ tight for random Cliffords, or is the true typical value smaller (e.g. $O(1)$)?

---

## 4. Reports
- [one_world_theorem/REPORT.md](one_world_theorem/REPORT.md)
- [preferred_space_selection/REPORT.md](preferred_space_selection/REPORT.md)
