# At Most One Clear World
### Universal Factorization Exclusivity & Preferred-Space Selection in Quantum Mechanics

> **If a quantum universe of n qubits is sliced into "objects" in two generic, incompatible ways, can both observers see a clear, redundant classical world?**
>
> **Above 4 qubits, almost never:** `1 ≤ max_ψ (c₁(ψ) + c₂(ψ)) ≤ 1 + (2 log₂ n + O(1)) / (n − 1)` with probability `1 − 2⁻ᶱ⁽ⁿ²⁾` over Haar-random factorization changes.

**Author:** Ishaan Goyal (Independent Researcher)  
**Google Doc companion:** [At Most One Clear World — Option A Complete Research Pack](https://docs.google.com/document/d/1HKBIKEE99SLbiLCDhfU61qM7YTWViPnjMd6WorXC3_I/edit)

> **Honest verification status:** This is an AI-assisted independent research repository (Codex / Astra, Gemini, Claude) featuring adversarial cross-audits, standalone Python replications (`python3 -B`, assertions enabled), and a **Lean 4.20.0** formalization of the algebraic/symplectic/counterexample core (`lake build` green, **0 `sorry`, 0 `axiom`, 0 warnings**). **Independent human peer review and a full prior-art read-through remain pending.**

---

## Headline Results (WS8 Hostile-Referee-Verified!)

> **WS8 update (Dec 30, 2026):** All 5 upgrade tracks passed independent hostile referee audit ([`ws8_bulletproof/06_hostile_referee/REFEREE_REPORT.md`](ws8_bulletproof/06_hostile_referee/REFEREE_REPORT.md)) — **ZERO `NEEDS FIX`, ZERO `DISPROVED` on any main theorem** (4 minor wording/domain edits noted).

1. **Sharp Golden–Thompson "One Objective World" Theorem (Upgraded to Real Physics!)**
   - Works for **mixed/noisy states, arbitrary senders, general POVMs, qudits & polynomial-depth periodic local circuits** (no infinite Haar randomness required!):
     - `n = 20`: `c₁ + c₂ ≤ 1.6198`
     - `n = 50`: `c₁ + c₂ ≤ 1.2705` (baseline `1.4088`, fail odds `≤ 2⁻⁴⁴⁹.⁸`)
     - `n = 100`: `c₁ + c₂ ≤ 1.1451` (baseline `1.2227`, fail odds `≤ 2⁻²⁵,⁶⁶⁷`)
     - `n = 200`: `c₁ + c₂ ≤ 1.0777` (baseline `1.1209`, fail odds `≤ 2⁻¹⁵⁸,⁹³⁵`)
   - **No "half-and-half" (`0.5 + 0.5`) escape:** Exact limiting symmetric midpoint for projective sender measurements drops to **`F(1/2) = 0.1887` per frame (`~0.377` total)**! (`G(1/2) = 0.3476` adaptive.)
   - Replicated in [`astra_audit/replicate_golden_thompson_haar.py`](astra_audit/replicate_golden_thompson_haar.py) and **73 kernel-checked Lean 4 theorems** in [`ws8_bulletproof/05_lean4_golden_thompson/lean_gt/`](ws8_bulletproof/05_lean4_golden_thompson/lean_gt/) (`0 sorry, 0 axiom, 0 admit`).

2. **Real Physics Dualities & Locality**
   - **Spins vs. Domain Walls:** Continuous ceiling tightened to **`≤ 1.80327`**.
   - **Quantum Fourier Transform:** Strictly `< 2` for all `n ≥ 4`.
   - **Position vs. Momentum (Fermions):** Physical Gaussian states strictly capped below **`1.81966`** (exotic empty+full cat hits `2`).
   - **Graph-State Loophole Closed:** Most graph-state slicings destroy locality; local path-CZ star evolution collapses to **`≤ 1/(n−1)`**; trivial discrete origin shifts allow `2`.

3. **Exact 4-Qubit Universal Clifford `(3,3)` Classification**
   - Exhaustive enumeration of all **`6,092,800`** weighted first-marked symplectic decompositions of `𝔽₂⁸` (9 canonical `Sp(2,𝔽₂)⁴ × S₄` representative keys, `5.49s` runtime):
     - Minimum compatible unsigned GHZ Lagrangians: **`6`**
     - Counterexamples: **`0`**
   - Replicated in [`astra_audit/replicate_n4_exhaustive_clifford.py`](astra_audit/replicate_n4_exhaustive_clifford.py).
   - Exclusivity snaps on at **`n = 5`** (e.g. verified `seed 60090`: exact Pauli-check optimum **`6 < 7`**).

3. **Exact Clifford, Graph-State & Non-Clifford Theory**
   - **Universal Graph-State Non-Exclusivity:** Every `U = C U_G D` (any graph `G`, including `Kₙ`, and any local `C, D`) attains `(m,m)` for all `n` (under positive-entropy `R₀⁺`).
   - **Isotropic Intersection Bound:** `R₀⁽¹⁾ + R₀⁽²⁾ ≤ n + κ(U)` for stabilizer states; **random Clifford One-World** `(k₁ + k₂)/m ≤ 1 + O(1/√n) → 1` for **all pure states** with Pauli-axis checks.
   - **Universal Dual-Ising Ceiling** (`C₀' = 2(9 + 4√2) ≈ 29.3137`), **Window-Packing Ceiling**, and **Multi-Frame (`K ≥ 3`) Ceilings**.

4. **Dynamical Preferred-Space Selection**
   - Exact 2-design suppression: for any fixed pure state `|ψ⟩` and Haar or uniform Clifford `U`, `E_U[c₂(ψ)] ≤ 15 / (ln 2 · (2ⁿ + 1)) ≈ 21.6404 · 2⁻ⁿ`.
   - Under `H_star = J Z₀ Σ Zⱼ` from `|+⟩⊗ⁿ`, the preferred frame hits peak `1.000` and exact period average `2 − 1/ln 2 ≈ 0.557305`, while forward anchored domain-wall `U_dw` gives `c₂^dw(t) ≡ 0`.

---

## Repository Layout

```text
.
├── README.md
├── docs/
│   ├── OPTION_A_MASTER_SYNTHESIS.md   # Canonical bug-fixed 19-theorem sheet (Post-Astra Audit)
│   ├── OPTION_A_GDOC_EXPORT.md        # X thread + plain-English guide + full research pack
│   └── PRIOR_ART_ASSESSMENT.md        # Initial arXiv/web survey & novelty scorecard
├── lean_option_a/                     # Pure Lean 4.20.0 project (0 sorry, 0 axiom, 0 warnings)
│   ├── OptionA/DomainWallAndGraph.lean
│   ├── OptionA/SymplecticBounds.lean
│   └── OptionA/CounterexamplesAndAlgebra.lean
├── astra_audit/                       # Independent Astra audit + standalone replications
│   ├── ASTRA_VERIFICATION_REPORT.md
│   ├── replicate_golden_thompson_haar.py
│   └── replicate_n4_exhaustive_clifford.py
├── ws6_universal_exclusivity/         # Clifford orbit theory, non-Clifford bounds & computational lab
└── ws7_landmark_targets/              # One-world theorem, preferred-space selection & referee audit
```

---

## Reproduce Locally

### 1. Lean 4.20.0 Algebraic Core
```sh
cd lean_option_a
lake build
```

### 2. Standalone Python Replications (assertions enabled)
```sh
python3 -B astra_audit/replicate_golden_thompson_haar.py
python3 -B astra_audit/replicate_n4_exhaustive_clifford.py
```

---

## Closest Prior Art
- Carroll & Singh (2021), *Quantum Mereology: Factorizing Hilbert Space into Subsystems with Quasi-Classical Dynamics*
- Zanardi, Dallas, Andreadakis & Lloyd, *Operational Quantum Mereology and Minimal Scrambling*
- Loizeau & Sels, *Quantum Mereology and Subsystems from the Spectrum*
- Brandão, Piani & Horodecki (2015), *Generic emergence of classical features in quantum Darwinism*, Nature Communications 6, 7908 (`arXiv:1310.8640`)

See [`docs/PRIOR_ART_ASSESSMENT.md`](docs/PRIOR_ART_ASSESSMENT.md) for the full comparison.
