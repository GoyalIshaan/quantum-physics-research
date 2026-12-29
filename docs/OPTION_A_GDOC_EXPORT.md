# At Most One Clear World: Universal Factorization Exclusivity & Preferred-Space Selection

**Complete Research Pack — X Thread, Plain-English Explainer, Master Corrected Synthesis (Post-Astra Audit), Lean 4 Verification, Python Replications & Prior-Art Survey**

**Date:** December 30, 2026  
**Author:** Ishaan Goyal (Independent Researcher)  
**Status:** AI-assisted research & verification stack (Codex / Astra, Gemini, Claude). Independent human peer verification and full prior-art read-through remain pending.

---

## 1. Copy-Pasteable X (Twitter) Thread

### 1/7
For millennia, philosophers — from the Buddha's questions about how the mind carves up reality into separate "things" to modern philosophy of mind — have asked:

Could another observer carve the *exact same* universe into totally different "objects" and still see a completely different, equally clear reality?

We just put a sharp quantum-information ceiling on the physical version of that question. 🧵

*(Upfront: AI-assisted draft + Lean 4 algebraic core + Python checks. Not peer-reviewed yet; human review pending.)*

### 2/7
The setup (in plain English):
Take a quantum universe of n qubits.

A "slicing" (tensor factorization) decides what counts as an individual object.
In Quantum Darwinism, a reality feels *objective* when the environment stores many redundant copies of a fact — so everyone tuned to that slicing agrees on the same chair.

Question: Can ONE quantum state broadcast clear classical copies in **two incompatible slicings** at once?
Score c₁ + c₂ goes from 0 to 2 (2 = both crystal clear; 1 = at most one clear).

### 3/7
The surprise cliff at 4 vs. 5 qubits:

- At **4 qubits**, we exhaustively checked all **6,092,800** Clifford slicings (via 9 canonical symmetry classes in 5.49s): **ZERO** block shared objectivity. Every single one lets both slicings stay clear!
- At **5 qubits**, exclusivity snaps on. We verified an explicit 5-qubit Clifford dropping max perfect copies from **7 to 6**.

### 4/7
Wait — isn't it just "more entanglement = more conflict"?

**No.**
We proved that **every graph-state slicing** — even a completely wired, maximally connected network (Kₙ) — lets BOTH slicings share perfect copies at *every* size n.

What kills dual realities isn't entanglement. It's **incompatible, clashing yes/no checks**.

### 5/7
Now the main theorem — **"At Most One Clear World"**:

For two **generic (Haar-random)** slicings of an n-qubit universe, even with the best possible quantum state, a Golden–Thompson conditional-log-operator proof locks the combined Holevo score to:

`c₁ + c₂ ≤ 1 + (2 log₂ n + O(1)) / (n − 1)`

Plug in numbers:
- n = 50 → ≤ **1.41** (failure odds < 2⁻⁴⁵⁰)
- n = 100 → ≤ **1.22** (failure odds < 2⁻²⁵,⁶⁶⁷)
- n = 200 → ≤ **1.12** (→ **1.00**)

One FM station comes through crystal clear — everyone tuned to it agrees. A generic scrambled station gets static.

*(Random Clifford slicings also collapse → 1 for all pure states with Pauli checks, and under a broadcasting Hamiltonian H_star, the preferred frame averages 2 − 1/ln 2 ≈ 0.557 while generic random frames decay as ≤ 21.64·2⁻ⁿ.)*

### 6/7
How we checked it (and why adversarial AI auditing matters):

- A multi-model audit (Codex / Astra, Gemini, Claude) tried to break every theorem — it **caught real bugs** (including an explicit counterexample to arbitrary-weight preservation in Type I Cliffords, and a U vs U† swap), *then* discovered the stronger Golden–Thompson proof.
- **Lean 4.20.0:** We formalized the algebraic, symplectic, domain-wall, graph-state, and counterexample core (`lake build` passed — **0 `sorry`, 0 `axiom`, 0 warnings**).
- **Python:** Standalone assertion-checked replications of the Golden–Thompson steps and the full 6,092,800-case n = 4 check. *(The continuous Haar measure & Golden–Thompson analysis itself isn't in Lean yet.)*

### 7/7
Honest scope & where this sits in the literature:

- This answers **objective physical records**, *not* private inner feelings (qualia).
- Special fine-tuned pairs (like graph states) are exceptions — the "one station only" rule is for **generic** slicings at n ≥ 5.
- Initial arXiv survey found no direct match; closest neighbors are Carroll & Singh's *Quantum Mereology*, Zanardi et al.'s *Operational Quantum Mereology*, and Brandão–Piani–Horodecki (2015) on single-frame generic Quantum Darwinism.

**Full proofs, Lean 4 project & Python scripts:** [link]

If you work in quantum foundations, QI, or Lean 4 — pick one claim and try to break it.

---

## 2. Plain-English Dictionary & Intuition

| Term | Plain-English Meaning |
|---|---|
| **Qubit** | The simplest quantum bit (like a coin that can be Heads, Tails, or a quantum mix of both). Our mini-universe has n qubits (sender = qubit 0, environment = m = n − 1 qubits). |
| **Slicing (Tensor Factorization)** | Your rule for what counts as an individual "object" (e.g., each coin individually vs. whether neighboring coins match or disagree). |
| **Objectivity (Holevo score c)** | A grade from 0 to 1 for how clearly one environment qubit reveals a fact about the sender. So `c₁ + c₂` runs from 0 to 2 (`2` = both clear, `1` = at most one clear). |
| **Haar-random slicing** | A completely random, unstructured way of scrambling the universe into new "objects." |
| **Clifford slicing** | A structured, error-correction-friendly subset of quantum scrambles. |
| **Graph-state slicing** | A super-neat Clifford scramble defined by dots on a graph connected by controlled phase flips (`CZ`). |

**The FM Radio Analogy:** A typical quantum universe (n ≥ 5 qubits) can only broadcast **one clear FM station**. Everyone tuned to it (you, your friends, cameras) agrees completely on the physical facts. A hypothetical observer trying to read a completely random scrambled frequency hears static. *(This addresses objective physical records — not private inner feelings/qualia or brain chemistry.)*

---

## 3. Master Corrected Theorem Table (19 Theorems, Post-Astra Audit)

### Centerpiece Result
For a Haar-random unitary `U ∈ U(2ⁿ)` (`m = n − 1`), with probability `1 − 2⁻ᶱ⁽ⁿ²⁾`, even for independently optimized non-commuting sender axes:

`1 ≤ max_ψ (c₁(ψ) + c₂(ψ)) ≤ 1 + (2 log₂ n + O(1)) / m`

### Layer A — Exact Clifford, Graph-State & GL(n, 𝔽₂) Theory
| ID | Theorem | Corrected Statement | Status |
|---|---|---|---|
| **WS6-1.1** | Exact (m,m) Criterion for Cliffords | Pauli-axis (m,m) with `H₁, H₂ > 0` iff Type I (`U S(A) U† = S(B)`) or Type II (commuting, dim m−1 intersection, full-weight anticommuting cosets). **Fix:** Type I does *not* preserve arbitrary weights/phases (`U = V H₀ V†` maps `|GHZ₃⟩ → |000⟩`, entropy 1 → 0); a balanced witness always exists. | FIXED & VERIFIED |
| **WS6-1.2** | Universal Graph-State (m,m) | Every `U = C U_G D` (any graph G, any local C, D) attains (m,m) for all n and all `p ∈ (0,1)` under positive-entropy `R₀⁺` (Paper 4's literal `R₀` includes `H ≥ 1/2`). | FIXED (convention) |
| **WS6-1.3** | GL(n, 𝔽₂) Parity-Weight | `U_M S(X⊗ⁿ) U_M† = S(X⊗ⁿ)` iff `Mᵀ1 = 1`; same for `Z⊗ⁿ` iff `M1 = 1`. `fan_out_0` (n ≥ 3) and `M = J − I` (even n) attain (m,m) for all n. | PASS (typo fixed) |
| **WS6-1.4** | Isotropic Intersection Bound | For any Clifford U and stabilizer state with `H₁, H₂ > 0`: `R₀⁽¹⁾ + R₀⁽²⁾ ≤ n + κ(U)`. | PASS |
| **WS6-1.5** | Bipartite Anticommutation Bound | For any Clifford U and all pure states with Pauli-axis checks: `k₁ + k₂ ≤ 2m − ν(Γ) ≤ 2m − rank_𝔽₂(G)`. | PASS (notation fixed) |
| **WS6-1.6** | Universal Window-Packing Ceiling | For any U and b disjoint windows (`|Wₗ| ≥ 5`, no H floor): `c₁ + c₂ ≤ 2 − (b/m) min{0.065, Δ(U)²/0.72}`. | PASS |

### Layer B — General Non-Clifford, Dual-Ising & Multi-Frame Bounds
| ID | Theorem | Corrected Statement | Status |
|---|---|---|---|
| **WS6-2.1** | Sharpened Single-Site Bound | Upgraded by Astra: `χ*(j) ≤ (1 + tⱼ²)/2 ≤ 1 − (1−tⱼ²)/(2(1+ln 2)) ≤ (3+tⱼ)/4`. | PASS (upgraded) |
| **WS6-2.2** | Universal Dual-Ising Ceiling | Size-independent, no Clifford restriction, no entropy floor: `c₁ + c₂ ≤ 2 − (2 − Λ*(U)) / C₀'` with `C₀' = 2(9 + 4√2) ≈ 29.3137`. | PASS (upgraded) |
| **WS6-2.3** | Asymptotic Haar Dual-Ising | `Λ*(U) ≤ 1 + O(√(ln m / m))` w.p. `1 − exp(−Ω(D/m²))`. Replacement proof via Hoeffding + quarter-net. | FIXED (new proof) |
| **WS6-2.4** | Multi-Frame (K ≥ 3) Ceilings | `Σ cₗ ≤ K − (K − Λ*⁽ᴷ⁾)/C₀'`, and `Σ cₗ ≤ K − (1/(K−1)) Σ_{i<j} Δᵢⱼ`. | PASS |
| **WS6-2.5** | Vanishing Exclusivity & No-Go | Continuous non-Clifford families hit 2; compactness rules out approaching 2 without hitting it; raw `Λ*(U_wall) = 2` and `Λ*(U_frac(s)) = 2` for all s. | FIXED |

### Layer C — "At Most One Objective World" Theorems
| ID | Theorem | Corrected Statement | Status |
|---|---|---|---|
| **WS7-1.1** | Symplectic κ(U) Union Bound | `Pr[κ(U) ≥ k] ≤ (9ⁿ/φ) · 2^(−k(k+5)/2)` (`φ ≈ 0.2888`). Thus `κ(U) ≤ 2.89√n` w.p. `1 − 2⁻ᶱ⁽ⁿ⁾/φ`. | PASS |
| **WS7-1.2** | Random Clifford One-World | Quotient `L₂⊥/L₂ ≅ 𝔽₂²` gives `k₁ + k₂ ≤ n + κ(U)`, so `(k₁+k₂)/m ≤ 1 + O(1/√n) → 1` for all pure states with Pauli-axis checks. | PASS |
| **WS7-1.3** | Haar Classical One-World | `max_ψ (Ī₁ + Ī₂) ≤ 1 + (2 log₂ n + O(1)) / m` w.p. `1 − 2⁻ᶱ⁽ⁿ²⁾`. | PASS (minor fix) |
| **WS7-1.4** | Sharp Haar Holevo One-World | Upgraded via Golden–Thompson on regularized conditional-log operators: `1 ≤ max_ψ (c₁ + c₂) ≤ 1 + (2 log₂ n + O(1)) / m` w.p. `1 − 2⁻ᶱ⁽ⁿ²⁾`. (Old mixed-state binary envelope route withdrawn from proof chain.) | UPGRADED & REPLICATED |
| **WS7-1.5** | Tripartite EUR Alignment | For distinct sites `j ≠ k`: `χ(uⱼ : Eⱼ) + χ(uₖ : Eₖ) ≤ 1 + log₂(1 + |uⱼ · uₖ|)`. | PASS |

### Layer D — Dynamical Preferred-Space Selection
| ID | Theorem | Corrected Statement | Status |
|---|---|---|---|
| **WS7-3.1** | Exact 2-Design Suppression | For any fixed pure state `|ψ⟩` (independent of U) and Haar or uniform Clifford U: `E_U[c₂(ψ)] ≤ 15 / (ln 2 · (2ⁿ+1)) ≈ 21.6404 · 2⁻ⁿ`. | PASS (scope clarified) |
| **WS7-3.2** | Dynamical Selection (H_star) | For `H_star = J Z₀ Σ Zⱼ` from `|+⟩⊗ⁿ`: `c₁(t) = h₂(|cos 2Jt|)`, peak `1.000`, exact period average `2 − 1/ln 2 ≈ 0.557305 ≥ 1/2`, while random frames obey `≤ 21.6404 · 2⁻ⁿ`. | PASS (closed form) |
| **WS7-3.3** | Forward Domain-Wall Nulling | Forward map `U_dw H_star U_dw† = J Σ_{j=1}^m Z₁⋯Zⱼ` decouples qubit 0, giving `c₂^dw(t) ≡ 0` for initial state `|+⟩⊗ⁿ`. (Reverse map gives `c₂^rev = 1.000` at n=3, Jt=π/4.) | FIXED & VERIFIED |

---

## 4. Verification Receipts (Lean 4.20.0 + Python Replications)

### Lean 4.20.0 (`objectivity-exclusivity/lean_option_a/`)
- Build status: `lake build` → **`Build completed successfully.`** (0 `sorry`, 0 `axiom`, 0 `admit`, 0 warnings; pure Lean 4 core).
- **`OptionA/DomainWallAndGraph.lean`:** Forward domain-wall nulling XOR identity (`WS7-3.3`), F₂ parity-weight theorems (`WS6-1.3`), universal graph-state symplectic invariance & involution (`WS6-1.2`).
- **`OptionA/SymplecticBounds.lean`:** Isotropic intersection bound (`WS6-1.4`), exact 2D F₂ symplectic plane isotropic dimension lemma (`WS7-1.2`), exact counts (`20, 336, 5440`, `6,092,800`, `15, 315, 11475`) & exponent identity `4k + k(k+1) = k(k+5)` (`WS7-1.1`), general bipartite matching bound (`WS6-1.5`).
- **`OptionA/CounterexamplesAndAlgebra.lean`:** Exact integer-matrix Type I counterexample `M = √2 U = V H₀ V` (`M·Mᵀ = 2I₈`, commutes with `Z₀Z₁, Z₀Z₂`, maps `√2|GHZ₃⟩ → 2|000⟩`), n=2 `CNOT₀₁` Bell-state counterexample, multi-frame sum identity for all K, and exact algebraic core of `χ ≤ (1+t²)/2` and `29 < C₀' < 30`.

### Standalone Python Replications (`python3 -B`, assertions ON, exit `0`)
- **`astra_audit/replicate_golden_thompson_haar.py`:** Steps 1–3 (`max Tr(e^K) = 2.000000000000`, `min slack = +0.4394`), Step 5 (`max ratio = 0.229336 ≤ 1.0`), Step 4 exact bounds:
  - n = 50: fail prob ≤ `2⁻⁴⁴⁹.⁸`, `c₁ + c₂ ≤ 1.4088`
  - n = 100: fail prob ≤ `2⁻²⁵,⁶⁶⁷`, `c₁ + c₂ ≤ 1.2227`
  - n = 200: fail prob ≤ `2⁻¹,⁵⁸,⁹³⁵`, `c₁ + c₂ ≤ 1.1209`
- **`astra_audit/replicate_n4_exhaustive_clifford.py`:** Exhaustive enumeration of all `6,092,800` weighted first-marked decompositions in `5.49s` (9 canonical `Sp(2,F₂)⁴ × S₄` keys), min compatible unsigned GHZ Lagrangians = `6`, **counterexamples = `0`**.

---

## 5. Key Numerical Highlights (Corrected)
- **`n = 5` super-rigid Clifford (`seed 60090`):** Exact Pauli-check optimum `M_Pauli = 6 < 7`, Pareto `[(4,2),(3,3),(2,4)]`, witness `c_sum = 1.49958`.
- **Random-circuit Clifford scaling (n = 4–12, 560 samples):** Mean drops below finite-size DW at **n = 7**, crosses limiting slope 1.5 at **n = 9**, reaches `mean/m = 1.227` at **n = 12**.
- **Haar lower estimates (optimizer means):** `1.9096` (n=3), `1.7664` (n=4), `1.4719` (n=5).
- **Brickwork onset (n = 6, 25 seeds/depth):** `D = 1: 10.000`, `D = 2: 9.480`, `D = 3: 9.040`.
- **Paper 3 dual-local pairs (n = 4, 6):** Selected Hamiltonians show low scores; 2-locality alone did not produce strong dynamical objectivity.

---

## 6. Prior-Art & Novelty Summary
- **Closest neighbors (must cite):**
  1. Carroll & Singh (2021), *Quantum Mereology: Factorizing Hilbert Space into Subsystems with Quasi-Classical Dynamics*
  2. Zanardi, Dallas, Andreadakis & Lloyd, *Operational Quantum Mereology and Minimal Scrambling* (and *Mereological Quantum Phase Transitions*)
  3. Loizeau & Sels, *Quantum Mereology and Subsystems from the Spectrum*
  4. Brandão, Piani & Horodecki (2015), *Generic emergence of classical features in quantum Darwinism*, Nature Communications 6, 7908 (`arXiv:1310.8640`)
- **Known tools cited:** Holevo bound, Golden–Thompson inequality, Maassen–Uffink uncertainty, Witt's theorem / symplectic subspaces over F₂, graph states, Lubkin's purity / 2-design averages, Lévy's lemma, Jain & Nayak (`arXiv:quant-ph/0603278`).
- **Preliminary novelty:** No direct match found in our initial arXiv/web survey for the sharp Haar Holevo `1 + O(log n / n)` two-factorization theorem, the exhaustive n = 4 universal Clifford `(3,3)` classification, or the universal graph-state non-exclusivity + random-Clifford `→ 1` bounds.

---

## 7. Open Items Before Public Circulation
1. Independent human verification of all proofs (especially the Golden–Thompson Haar proof).
2. Full prior-art read-through of Carroll–Singh, Zanardi et al., Brandão–Piani–Horodecki, and recent (2023–2026) Quantum Darwinism / QRF papers.
3. Optional Lean 4 + Mathlib extension for the continuous Haar measure, Golden–Thompson, and `2 − 1/ln 2` calculus steps.
