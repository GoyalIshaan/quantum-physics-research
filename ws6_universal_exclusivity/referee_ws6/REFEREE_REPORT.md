# Independent Adversarial Referee Report — `ws6_universal_exclusivity`

**Directory:** `/Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws6_universal_exclusivity/referee_ws6/`  
**Verification scripts (independent from-scratch implementations, run with `python3 -B`, exit code 0):**
- [`audit_ws6.py`](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws6_universal_exclusivity/referee_ws6/audit_ws6.py) — full audit of Explorers 1, 2, and 3
- [`deep_audit.py`](file:///Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws6_universal_exclusivity/referee_ws6/deep_audit.py) — $n=3$ DW Type I check, 5,000-trial adversarial $n=4$ Clifford search, Theorem 2 single-frame stress test

No explorer files or files outside `referee_ws6/` were modified.

---

## Summary Verdict Table

| Explorer | Theorem / Claim | Verdict | Key Audit Note |
|---|---|---|---|
| **Exp 1** | Theorem 1 (Type I / Type II exact $(m,m)$ criterion for Cliffords) | **PASS WITH MINOR FIX** | Proof is sound (including both cosets $\mathcal{S}(A)A^\perp$ and $\mathcal{S}(A)A_0A^\perp$, both weight $n$ and anticommuting with every $A_j$; signs freely matched on basis $v_1,\dots,v_{m-1},h,g$). **Minor fix:** for $n=3$ anchored DW, the report lists only Type II `XXZ -> XZX`, missing that $n=3$ also admits **Type I** `ZYX -> ZYX` (`U(ZYI)U^\dagger = IYX`, `U(ZIX)U^\dagger = ZIX`, verified to `0.00e+00`). |
| **Exp 1** | Theorem 2 (All graph-state unitaries $U = C U_G D$ attain $(m,m)$) | **PASS** | Verified analytically and numerically across $n=3,4,5,6$ (empty, path, cycle, star, $K_n$, disconnected, plus 5 random graphs each) with Haar-random local $C, D$ and arbitrary weights $p \in (0.1, 0.9)$ ($\text{err} < 10^{-12}$, $\chi_*(j) = h_2(p)$). |
| **Exp 1** | Theorem 3 ($\mathrm{GL}(n,\mathbb{F}_2)$ parity-weight criterion) | **PASS** | Verified algebraically ($M^T\mathbf{1}=\mathbf{1}$ for $X$; $(M^{-T})^T\mathbf{1} = M^{-1}\mathbf{1} = \mathbf{1} \iff M\mathbf{1}=\mathbf{1}$ for $Z$) and numerically on random invertible matrices over $\mathbb{F}_2$ for $n=3,4,5,6$. |
| **Exp 1** | Theorem 4 (Isotropic intersection bound $R_0^{(1)} + R_0^{(2)} \le n + \kappa(U)$) | **PASS** | Grassmann proof is exact (in fact does not even need $H_1,H_2>0$, only common Pauli eigenstates). Verified 15/15 random $n=4$ Cliffords. |
| **Exp 1** | Theorem 5 (Bipartite anticommutation matching/rank bound for all pure states) | **PASS** | Valid for *non-stabilizer* pure states: any single perfect check $\chi_*(i)=1$ on axes $(A_0, A_i)$ forces $A_0 A_i \psi = \pm \psi$, so optimal Frame-1 and Frame-2 checks must commute ($G_{E_1,E_2}=0$). Verified explicit $U_M$ formula $G_{ij} = M_{ij}+M_{i0}+M_{0j}+M_{00} \pmod 2$ and Kőnig/rank bound numerically. |
| **Exp 1** | Theorem 6 (Universal window-packing continuous ceiling) | **PASS WITH MINOR FIX** | Constants `0.507`, `2`, `0.36`, `0.72`, `0.065` all check out verbatim from Paper 4 for $k \ge 4$. Because Paper 4's local balancing gives *global* pure states $g_1, g_2$ with $D(\psi_l, g_l) \le 0.6\sqrt{E_l}$, the triangle inequality works for any global unitary $U$. **Minor fixes:** (1) Strict `<` fails when $\Delta(U) = 0$ (e.g. $U=I$ gives $c_1+c_2 = 2$, not $<2$); write $\le$ or assume $\Delta(U)>0$. (2) Clarify that $\mathcal{G}_{W_\ell}$ consists of *global* pure states balanced on $W_\ell \cup \{0\}$ (with arbitrary exterior), not localized states on $W_\ell$ alone. |
| **Exp 2** | Theorem 1 ($\chi_*(j) \le 1 - \frac{1-t_j^2}{2(1+\ln 2)} \le \frac{3+t_j}{4}$) | **PASS** | Verified algebraically for all $t_j \in [0,1]$ (strictly tighter on $[0,1)$) and on 250 random 2-qubit mixed states of ranks 1–4 (`max(chi - UB) = -8.044e-02`). |
| **Exp 2** | Theorem 2 (Universal Dual-Ising ceiling, $C_0 = 2(1+\ln 2)(9+4\sqrt{2}) \approx 49.6324$) | **PASS** | Every step verified exactly: $\kappa = 2\sqrt{1+\ln 2}$, $2\sin(\theta/2) \le \sqrt{2}\sin\theta$ on $[0,\pi/2]$, Cauchy–Schwarz yielding $(2\sqrt{2}+1)^2 = 9+4\sqrt{2}$, and $C_0 = 49.632423$. Valid with no small-$e_j$ or $H_l>0$ restriction. Verified on 50/50 random Haar & perturbed-GHZ states (`max lhs/rhs = 0.0165`). |
| **Exp 2** | Theorem 3 (Haar-random $\Lambda_*(U) \le 1 + O(\sqrt{\ln m/m})$) | **PASS WITH MINOR FIX** | Two-projection identity $\lambda_{\max}(P+U^\dagger Q U) = 1 + \|P U^\dagger Q U\|_{\rm op}$ verified to `<1e-12`; $\epsilon$-net error $4/m$ and cardinality $e^{O(m\ln m)}$ vs. Lévy tail $e^{-\Omega(2^m/m^2)}$ are exact; Wachter-law edge $2\sqrt{\alpha(1-\alpha)}$ reproduces the reported table for $m=5,10,20,50,100$ to `<5e-4` (exact matches to 5 decimals). **Minor note:** the proof sketch cites asymptotic free projections (fixed $\alpha$), whereas here $\alpha(t) \sim 1/m^2 \to 0$; since $r = \alpha D \sim 2^m/m^2 \to \infty$ exponentially, the claim holds, though noting the non-asymptotic Jacobi / finite-rank CS-decomposition step explicitly would tighten the proof. |
| **Exp 2** | Theorem 4 (Multi-frame $K \ge 3$ bounds) | **PASS** | Direct sum over $l=1,\dots,K$ and pairwise averaging factor $1/(K-1)$ are exact. |
| **Exp 2** | Theorem 5 (Vanishing exclusivity, compactness no-go, $\Lambda_*(U_{\rm wall}) = 2$) | **PASS** | Verified $\Lambda_*(U_{\rm wall}) = 2$ for $n=3,4,5$ to `<1e-12` (via $\ket{\mathrm{GHZ}_Z} \mapsto \ket{+}\ket{0^m}$ with $Z_0\sum Z_j$ and $X_0\sum Z_j$) and non-Clifford $U_{\rm ZZ}(\pi/8)+H^{\otimes n}$ achieving $c_1+c_2=2$ to `<1e-6` for $n=3,4$. Compactness no-go is exact. |
| **Exp 3** | $n=5$ super-rigid Clifford outlier (`global seed 60090`) | **PASS** | Built our own independent symplectic engine from the reported Pauli images (`X_q`, `Z_q`). Confirmed: `is_symplectic = True`, exact brute-force max $R_0^{(1)} + R_0^{(2)} = 6 < 7$ (DW baseline), exact Pareto frontier `[(4,2),(3,3),(2,4)]` (`0.10s`). Sample witness: $A_0=X$, $A_3=X, A_4=Y$; $B_0=X$, $B_1=Z, B_2=Y, B_3=Z, B_4=Y$. (The tiny `1.49958` vs `1.50000` discrepancy in Explorer 3's matrix check is numerical/optimization tolerance; the exact Pauli-check value is `6/4 = 1.5`.) |
| **Exp 1/3** | Conjecture: Every $n=4$ Clifford achieves $(3,3)$ | **PASS (UNBROKEN)** | Tested **6,000** additional adversarial $n=4$ Cliffords across 4 distinct ensembles (`audit_ws6.py`: 500 deep + 500 shallow → `I=376, II=624, FAIL=0`; `deep_audit.py`: 2,000 deep + 1,500 random `GL(4,F2)` CNOT + local Cliffords + 1,500 random 3-layer `CZ-H-S` → `I=2125, II=2875, FAIL=0`). **0 counterexamples in 6,000 trials.** Still formally **CONJECTURE/OPEN** pending a proof or exhaustive search over $\mathrm{Sp}(8,\mathbb{F}_2)/(\mathcal{C}_1^4 \times \mathcal{C}_1^4)$. |

---

## Key Details of Audit Findings

1. **No theorem was disproved.** All 11 proved theorems across Explorers 1 and 2 pass independent mathematical and numerical scrutiny.
2. **Three minor polish fixes recommended before paper integration:**
   - **Exp 1, Theorem 1 example:** Anchored DW at $n=3$ admits a **Type I** witness `ZYX -> ZYX` (in addition to the reported Type II `XXZ -> XZX`).
   - **Exp 1, Theorem 6 inequality:** Replace strict `<` with `≤` (or add hypothesis $\Delta(U) > 0$) so the identity $U=I$ ($\Delta(I)=0, c_1+c_2=2$) is not a counterexample; also explicitly state that $\mathcal{G}_{W_\ell}$ contains *global* pure states balanced on $W_\ell \cup \{0\}$.
   - **Exp 2, Theorem 3 proof sketch:** Explicitly note the non-asymptotic finite-rank regime $\alpha(t) = \Theta(1/m^2)$, $r = \alpha D = \Theta(2^m/m^2) \to \infty$ when invoking the Jacobi / free-projections upper edge $2\sqrt{\alpha(1-\alpha)}$.
3. **Top numerical surprises hold up completely:**
   - The $n=5$ super-rigid Clifford outlier (`max_sum = 6 < 7`) is genuinely valid and exact.
   - The $n=4$ Clifford conjecture (`every n=4 Clifford achieves (3,3)`) survived **6,000/6,000** adversarial tests with zero failures.
