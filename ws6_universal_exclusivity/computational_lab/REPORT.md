# Computational Lab Report — Universal Factorization Exclusivity

> The [theorem sheet](../../docs/OPTION_A_MASTER_SYNTHESIS.md) has the corrected final statements. Where this page differs, the sheet is right.

**Baseline:** Paper 4 (`paper4_objectivity_exclusivity/paper/manuscript.tex`), anchored domain-wall CNOT chain (`th:wall`): $M(m) = \lfloor 3m/2 \rfloor + 1$ for $n \ge 5$, and $(3,3)$ ($M=6$) at $n=4$, where $m = n-1$.

## Scripts & Data Artifacts

| File | Description |
|---|---|
| `lab_core.py` | Symplectic $\mathrm{GF}(2)$ Clifford engine, exact Pauli-check $(R_0^{(1)}, R_0^{(2)})$ branch-and-bound solver (with exact $\mathrm{GF}(2)$ nondegeneracy filter ensuring $H_1, H_2 > 0$), 11+ unitary family builders, Bloch-tensor Holevo evaluator $\chi_*(j)$, multistart optimizer, and structural invariants. Self-test **PASSED** for anchored DW $n=4\text{--}8$ (exact counts, Pareto diagonals, and matrix witness verification). |
| `run_clifford_lab.py` | Exact Pauli-check survey of 11 structured Clifford families ($n=4\text{--}8$), random Cliffords ($n=4,5,6$), and brickwork depth transition ($n=6, D=1\text{--}6$). |
| `run_surprise_hunt.py` | Hadamard-dressed graph states (`H_out`, `H_both`, $n=4\text{--}8$) and large random Clifford sweep ($n=4\text{--}8$, 750 total samples). |
| `run_continuous_lab.py` | Continuous $\max_\psi(c_1+c_2)$ optimization for structured Cliffords ($n=4,5$) and Haar-random unitaries ($n=3,4,5$). |
| `results_structured_clifford.json`, `results_dressed_graphs.json`, `results_structured_cont.json`, `results_random_clifford.json`, `results_surprise_hunt.json`, `results_random_scaling.json`, `results_brickwork.json`, `results_haar.json`, `results_cnot_s_interp.json` | Raw machine-readable outputs for every run. |

---

## Executive Summary of Sharpest Discoveries

1. **Random Cliffords break BELOW Paper 4's anchored domain-wall bound $M(m) = \lfloor 3m/2\rfloor + 1$ starting at $n = 5$!** *(EXACT ENUMERATION + MATRIX WITNESS CHECK)*
   - At $n = 5$ ($m = 4$), random Clifford `seed=90` (global seed `60090`) achieves **exact Pauli-check maximum $R_0^{(1)} + R_0^{(2)} = 6 < 7$**, Pareto frontier `[(4,2),(3,3),(2,4)]`. Its witness state is verified at $c_1 + c_2 = 1.4996$ ($H_1 = 0.9994, H_2 = 1.0000$; exact $6/4 = 1.5000$), and 10-restart continuous BFGS found nothing higher (`1.4717`).
   - Across $n = 7\text{--}12$, random Cliffords drop **below $M(m)$ routinely** (e.g., 32/80 = 40% below DW at $n=7$, 8/20 = 40% below DW at $n=8$), and even **below $m+3$** to $m+2$ starting at $n=9$ (`mean/m` falls from `2.000` at $n=4$ to `1.227` at $n=12$).

2. **All pure-CZ graph states, Hadamard-dressed graph states, and star/GHZ CNOT families are trivially permissive: $(R_0^{(1)}, R_0^{(2)}) = (m, m)$ for all $n = 4\text{--}8$.** *(EXACT ENUMERATION)*
   - For pure $CZ$ graph states $U_G$, $U_G$ commutes with all $Z_q$, so $Z_0 Z_j$ is preserved identically in both frames. Adding $H^{\otimes n}$ on the output or both sides preserves $(m,m)$ because local Cliffords preserve the exclusivity class.
   - `ring_cnot_inv` is the *only* non-DW structured family that exhibits nontrivial exclusivity in this survey: it beats DW at $n=5$ (`8` vs `7`) and $n=6$ (`9` vs `8`), then **joins DW exactly** at $n=7$ (`10`) and $n=8$ (`11`) with the exact same Pareto diagonal.

3. **Haar-random unitaries are strictly MORE exclusive than both DW and random Cliffords at $n=4,5$.** *(NUMERICAL)*
   - At $n=4$ ($m=3$): **300/300 random Cliffords** achieve $c_1+c_2 = 2.0000$ (`(3,3)`), whereas Haar-random unitaries drop to mean **`1.7664`** (range `1.6846–1.8245`).
   - At $n=5$ ($m=4$): DW gives `1.7500`, random Cliffords mean `1.910`, and even the rarest $n=5$ Clifford outlier gives `1.5000`, whereas **all 3 Haar-random samples** fall strictly below `1.50` (mean **`1.4719`**, range `1.4399–1.4930`).

4. **Sharp onset of exclusivity in 1D brickwork Cliffords at depth $D = 2$ ($n = 6$).** *(EXACT ENUMERATION)*
   - $D=1$: `mean = 10.000` (25/25 hit `(5,5)` — zero exclusivity).
   - $D=2$: `mean = 9.480` (`9: 13, 10: 12` — **first onset**).
   - $D=3$: `mean = 9.040` (`8: 5, 9: 14, 10: 6` — immediately hits the deep random-Clifford plateau `~9.00`).
   - $D=4\text{--}6$: fluctuates near `9.00–9.48`.

5. **Re-entrant non-monotonic exclusivity along the exact $\mathrm{CNOT}^s$ interpolation from $I$ ($s=0$) to anchored DW ($s=1$).** *(NUMERICAL)*
   - At $n=4$: $c_1 + c_2$ drops from `2.0000` ($s=0$) to a minimum of **`1.9005`** ($s=0.625$), then climbs back to `2.0000` ($s=1$).
   - At $n=5$: $c_1 + c_2$ drops from `2.0000` ($s=0$) to **`1.6459`** ($s=0.625$, over **0.10 bits below** the DW endpoint!), then climbs back to `1.7500` ($s=1$).
   - Operator spread $\overline{w}(U A_0 B_j U^\dagger)$ increases **strictly monotonically** across $s$, directly falsifying naive weight-spread monotonicity.

6. **Best structural predictors on random Cliffords: `w2_frac` and `best_pair_comm` — NOT average operator weight.** *(EXACT ENUMERATION + STATISTICAL)*
   - At $n=6, 7$ (`results_surprise_hunt.json` & `results_random_clifford.json`), `w2_frac` (fraction of $A_0 B_j$ checks mapping to weight $\le 2$) and `best_pair_comm` (max commuting fraction over the 9 sender-axis pairs $(A, A')$) correlate most strongly with $R_0^{(1)} + R_0^{(2)}$ (`Spearman` $+0.30$ to $+0.38$), while `avg_w_A0Bj` has near-zero correlation ($-0.025$ to $+0.02$).

---

## 1. Structured Family Survey ($n = 4\text{--}8$, **EXACT ENUMERATION** & **NUMERICAL**)

All exact Pauli-check maxima $(R_0^{(1)}, R_0^{(2)})$ enforce nondegeneracy ($H_1, H_2 > 0$ via $\mathrm{GF}(2)$ exclusion of $P_0$ and $U^\dagger P'_0 U$ from the stabilizer span). Continuous $\max_\psi(c_1+c_2)$ was checked for all 11 families at $n=4,5$ (`results_structured_cont.json`) and **matched `R0sum / m` to $< 10^{-12}$** in every case.

| Family | $n=4$ ($m=3$, DW=6) | $n=5$ ($m=4$, DW=7) | $n=6$ ($m=5$, DW=8) | $n=7$ ($m=6$, DW=10) | $n=8$ ($m=7$, DW=11) |
|---|---|---|---|---|---|
| `anchored_dw` | **6** `[(3,3)]` | **7** `[(4,3),(3,4)]` | **8** `[(5,3),(4,4),(3,5)]` | **10** `[(6,4),(5,5),(4,6)]` | **11** `[(7,4)..(4,7)]` |
| `ring_cnot_inv` | **6** `[(3,3)]` | **8** `[(4,4)]` | **9** `[(5,4),(4,5)]` | **10** `[(6,4),(5,5),(4,6)]` | **11** `[(7,4)..(4,7)]` |
| `star_cnot` | 6 `[(3,3)]` | 8 `[(4,4)]` | 10 `[(5,5)]` | 12 `[(6,6)]` | 14 `[(7,7)]` |
| `rev_star_cnot` | 6 `[(3,3)]` | 8 `[(4,4)]` | 10 `[(5,5)]` | 12 `[(6,6)]` | 14 `[(7,7)]` |
| `bidir_star_cnot` | 6 `[(3,3)]` | 8 `[(4,4)]` | 10 `[(5,5)]` | 12 `[(6,6)]` | 14 `[(7,7)]` |
| `ghz_enc_cliff` | 6 `[(3,3)]` | 8 `[(4,4)]` | 10 `[(5,5)]` | 12 `[(6,6)]` | 14 `[(7,7)]` |
| `graph_P_n` (also `H_out`, `H_both`) | 6 `[(3,3)]` | 8 `[(4,4)]` | 10 `[(5,5)]` | 12 `[(6,6)]` | 14 `[(7,7)]` |
| `graph_C_n` (also `H_out`, `H_both`) | 6 `[(3,3)]` | 8 `[(4,4)]` | 10 `[(5,5)]` | 12 `[(6,6)]` | 14 `[(7,7)]` |
| `graph_star` (also `H_out`, `H_both`) | 6 `[(3,3)]` | 8 `[(4,4)]` | 10 `[(5,5)]` | 12 `[(6,6)]` | 14 `[(7,7)]` |
| `graph_K_n` (also `H_out`, `H_both`) | 6 `[(3,3)]` | 8 `[(4,4)]` | 10 `[(5,5)]` | 12 `[(6,6)]` | 14 `[(7,7)]` |
| `graph_K_2m` (also `H_out`, `H_both`) | 6 `[(3,3)]` | 8 `[(4,4)]` | 10 `[(5,5)]` | 12 `[(6,6)]` | 14 `[(7,7)]` |

---

## 2. Random Clifford Scaling ($n = 4\text{--}12$, **EXACT ENUMERATION**)

From `results_random_scaling.json` (total 560 samples):

| $n$ | $m$ | Samples | DW $M(m)$ | `min` | `min − m` | `mean` | `mean − m` | `mean / m` | Distribution `{R0sum: count}` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 4 | 3 | 100 | 6 | 6 | +3 | 6.000 | +3.000 | 2.000 | `{6: 100}` |
| 5 | 4 | 100 | 7 | **6** | **+2** | 7.640 | +3.640 | 1.910 | `{6: 1, 7: 34, 8: 65}` |
| 6 | 5 | 100 | 8 | 8 | +3 | 8.960 | +3.960 | 1.792 | `{8: 16, 9: 72, 10: 12}` |
| 7 | 6 | 100 | 10 | **9** | +3 | 9.890 | +3.890 | 1.648 | `{9: 29, 10: 54, 11: 16, 12: 1}` |
| 8 | 7 | 50 | 11 | **10** | +3 | 10.660 | +3.660 | 1.523 | `{10: 20, 11: 28, 12: 1, 13: 1}` |
| 9 | 8 | 50 | 13 | **10** | **+2** | 11.280 | +3.280 | 1.410 | `{10: 1, 11: 37, 12: 10, 13: 1, 14: 1}` |
| 10 | 9 | 30 | 14 | **11** | **+2** | 12.067 | +3.067 | 1.341 | `{11: 3, 12: 22, 13: 5}` |
| 11 | 10 | 20 | 16 | **12** | **+2** | 12.600 | +2.600 | 1.260 | `{12: 8, 13: 12}` |
| 12 | 11 | 10 | 17 | **13** | **+2** | 13.500 | +2.500 | 1.227 | `{13: 5, 14: 5}` |

**CONJECTURE:** For random $n$-qubit Cliffords $U \sim \mathcal{C}_n$, $\max_\psi (R_0^{(1)} + R_0^{(2)}) = m + O(1)$ (specifically tending toward $m + 2$ or $m + 1$ as $m \to \infty$), so $(R_0^{(1)} + R_0^{(2)}) / m \to 1$ asymptotically — **strictly lower than the anchored domain-wall slope $3/2$**! Notice the `mean − m` curve peaks around $m = 5$ (`+3.96`) and then decreases monotonically through $m = 11$ (`+2.50`).

### Verified Super-Rigid $n=5$ Counterexample (`seed=90`, global seed `60090`)
- **Symplectic images:** `X_q`: `['YYIXY', 'ZXZYZ', 'IYZYX', 'YXYYI', 'XZIYZ']`, `Z_q`: `['ZXZIZ', 'XIIZY', 'XZIII', 'IIZII', 'ZYIIX']`.
- **Exact Pauli-check Pareto frontier:** `[(4,2), (3,3), (2,4)]`, sum **`6`** (strictly below DW `7`).
- **Invariants:** `w2_frac = 0.1111`, `w2_sender_site_frac = 0.0278` (vs DW `0.139`), `best_pair_comm = 0.5278`, `avg_w_A0Bj = 3.6667`, `avg_w_P0 = 4.3333`.
- **Matrix witness verification:** `c_sum = 1.49958`, `H1 = 0.9994`, `H2 = 1.0000`.
- **10-restart continuous BFGS:** best `c_sum = 1.47166` (did not exceed the stabilizer witness `1.5000`).

---

## 3. 1D Brickwork Depth Phase Transition ($n = 6$, 25 seeds/depth, **EXACT ENUMERATION**)

| Depth $D$ | `mean R0sum` | `min` | `max` | `mean wP0` | `mean wA0Bj` | `mean w2ss` | `mean bcomm` | Distribution |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 10.000 | 10 | 10 | 1.61 | 2.88 | 0.212 | 0.698 | `{10: 25}` |
| 2 | 9.480 | 9 | 10 | 2.12 | 3.50 | 0.151 | 0.676 | `{9: 13, 10: 12}` |
| 3 | 9.040 | 8 | 10 | 2.49 | 3.85 | 0.091 | 0.596 | `{8: 5, 9: 14, 10: 6}` |
| 4 | 9.200 | 8 | 10 | 3.00 | 4.11 | 0.055 | 0.573 | `{8: 5, 9: 10, 10: 10}` |
| 5 | 9.480 | 8 | 10 | 3.19 | 4.04 | 0.068 | 0.579 | `{8: 1, 9: 11, 10: 13}` |
| 6 | 9.000 | 8 | 10 | 3.43 | 4.28 | 0.036 | 0.566 | `{8: 4, 9: 17, 10: 4}` |

---

## 4. Haar-Random Unitaries (**NUMERICAL**)

From `results_haar.json` (multistart `L-BFGS-B`, polished with 200-pt Fibonacci sphere):

| $n$ | $m$ | Samples | `mean c1+c2` | `min` | `max` | `mean wA0Bj / n` | Comparison to Cliffords |
|---:|---:|---:|---:|---:|---:|---:|---|
| 3 | 2 | 6 | 1.9096 | 1.8585 | 1.9512 | 0.763 | — |
| 4 | 3 | 5 | **1.7664** | 1.6846 | 1.8245 | 0.753 | 300/300 Cliffords = `2.0000` |
| 5 | 4 | 3 | **1.4719** | 1.4399 | 1.4930 | 0.752 | DW = `1.7500`, Clifford mean = `1.910`, Clifford min = `1.5000` |

**CONJECTURE:** Typical Haar-random unitaries satisfy $\max_\psi (c_1 + c_2) \to 1$ as $n \to \infty$, and approach this limit much faster than random Cliffords because continuous non-Clifford rotations eliminate exact discrete Pauli commutation coincidences.

---

## 5. Exact $\mathrm{CNOT}^s$ Interpolation ($I \to$ Anchored DW, **NUMERICAL**)

$U(s) = \prod_{i=m}^{1} \mathrm{CNOT}_{i-1,i}^{s}$ with exact match $U(1) = U_{\rm DW}$ verified by assertion (`results_cnot_s_interp.json`):

| $s$ | $n=4$: $c_1+c_2$ | $n=4$: $\overline{w}(A_0 B_j)$ | $n=5$: $c_1+c_2$ | $n=5$: $\overline{w}(A_0 B_j)$ |
|---:|---:|---:|---:|---:|
| 0.000 | 2.0000 | 2.00 | 2.0000 | 2.00 |
| 0.125 | 1.9853 | 2.05 | 1.9852 | 2.05 |
| 0.250 | 1.9361 | 2.17 | 1.9352 | 2.21 |
| 0.375 | 1.9140 | 2.36 | 1.8436 | 2.44 |
| 0.500 | 1.9042 | 2.56 | 1.7099 | 2.73 |
| **0.625** | **1.9005** | 2.75 | **1.6459** | 3.00 |
| 0.750 | 1.9234 | 2.87 | 1.7025 | 3.22 |
| 0.875 | 1.9869 | 2.94 | 1.7345 | 3.35 |
| 1.000 | 2.0000 | 2.96 | 1.7500 | 3.39 |

---

## 6. Correlation of Structural Invariants with $R_0^{(1)} + R_0^{(2)}$ (**EXACT ENUMERATION + STATISTICAL**)

Rank (Spearman $\rho$) and linear (Pearson $r$) correlations on random Cliffords:

| Invariant | $n=5$ (80, `run_clifford_lab`) | $n=6$ (60, `run_clifford_lab`) | $n=6$ (150, `surprise_hunt`) | $n=7$ (80, `surprise_hunt`) |
|---|---|---|---|---|
| **`w2_frac`** | $\rho=+0.169$ | **$\rho=+0.382$** ($r=+0.425$) | **$\rho=+0.305$** | **$\rho=+0.347$** |
| **`best_pair_comm`** | $\rho=+0.209$ | **$\rho=+0.322$** ($r=+0.364$) | **$\rho=+0.293$** | **$\rho=+0.289$** |
| `comm_frac` | **$\rho=+0.219$** | $\rho=+0.217$ | $\rho=+0.125$ | **$\rho=+0.344$** |
| `w2_sender_site_frac` | $\rho=-0.017$ | $\rho=+0.273$ | $\rho=+0.139$ | — |
| `avg_w_A0Bj` | $\rho=-0.020$ | $\rho=-0.076$ | — | — |
| `avg_w_P0` | $\rho=+0.048$ | $\rho=+0.035$ | — | $\rho=-0.197$ |

**Key takeaway for theorists:** Average Pauli weight (`avg_w_A0Bj`) does **not** drive factorization exclusivity across Cliffords at fixed $n$. The cleanest monotonic predictors are **`w2_frac`** (weight-2 preservation of sender-site checks) and **`best_pair_comm`** (best-axis bipartite commutation density in the check compatibility graph), directly suggesting a **bipartite-biclique / symplectic-commutation bound** rather than a naive operator-weight bound!
