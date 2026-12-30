# At Most One Clear World

> **A quantum universe of n qubits can be sliced into "objects" in many ways. Can two different slicings both show a clear, classical world?**
>
> **For almost every random slicing, no:** `c₁ + c₂ ≤ 1 + (2 log₂ n + O(1)) / (n − 1)`

**Author:** Ishaan Goyal (independent researcher)

## The idea

A fact is objective when many separate pieces of the environment each carry a copy of it, so everyone who looks agrees.

- **Slicing:** a rule for what counts as one object. Slicing 1 might be the original qubits. Slicing 2 is a new set of qubits made by applying a unitary `U` to all of them.
- **c₁ and c₂ (0 to 1):** how much, on average, one environment qubit in that slicing reveals about the system. `1` is perfectly clear and `0` is noise.
- **c₁ + c₂ (0 to 2):** `2` means both slicings show a perfectly clear world. `1` means at most one can be perfectly clear.

## Results

### 1. The ceiling for random slicings

For Haar-random `U`, with overwhelming probability and for every state at once, the sum is at most `1 + O(log n / n)`. This includes mixed states and any choice of measurement on the system. It extends to qudits and to very deep random local circuits.

| Qubits | Projective measurements | Any measurement (POVM) |
|---:|---:|---:|
| 20 | ≤ 1.620 | ≤ 1.667 |
| 50 | ≤ 1.271 | ≤ 1.289 |
| 100 | ≤ 1.146 | ≤ 1.155 |
| 200 | ≤ 1.078 | ≤ 1.083 |

Two equally clear worlds do much worse: with projective measurements, the best equal split tends to about `0.19 + 0.19` as `n` grows.

### 2. It is about random slicings, not all of them

Some structured slicings still allow the full `2` at every size. Every graph-state slicing does.

### 3. Small systems

- **4 qubits:** every one of the `6,092,800` Clifford decompositions lets both slicings be perfectly clear.
- **5 qubits:** some Clifford slicings do not. An explicit example is included.

### 4. Slicings from physics

| Slicing | Largest c₁ + c₂ |
|---|---|
| Spins vs. domain walls | at most 1.804 in the large-`n` limit |
| Quantum Fourier transform | below 2 for every `n ≥ 4` |
| Position vs. momentum, Gaussian fermion states | below 2 for every `n ≥ 5`, at most 1.820 in the large-`n` limit |

Without the Gaussian restriction, the fermion case reaches 2 at every size.

## Where to read

| Start here | What it is |
|---|---|
| [Theorem sheet](docs/OPTION_A_MASTER_SYNTHESIS.md) | Every statement in one place |
| [Proofs](docs/PROOFS.md) | The main proof, the 4-qubit result and other full arguments |
| [Prior art](docs/PRIOR_ART_ASSESSMENT.md) | Closest existing papers |

| Topic reports | |
|---|---|
| [Sharp ceiling: mixed states, POVMs, qudits, circuits](ws8_bulletproof/03_golden_thompson_upgrade/REPORT.md) | [Equal split and full trade-off curve](ws8_bulletproof/02_pareto_frontier/REPORT.md) |
| [Domain walls, Fourier transform, fermions](ws8_bulletproof/01_physical_dualities/REPORT.md) | [Locality and circuit depth](ws8_bulletproof/04_local_hamiltonian_qrf/REPORT.md) |
| [Clifford and graph-state slicings](ws6_universal_exclusivity/MASTER_SYNTHESIS_WS6.md) | [One-world theorem and dynamics](ws7_landmark_targets/MASTER_SYNTHESIS_WS7.md) |

## Run the checks

**Lean 4.20.0** (no Mathlib, no `sorry`, no added axioms):

```sh
(cd ws8_bulletproof/05_lean4_golden_thompson/lean_gt && lake build)   # logic of the main proof, 73 theorems
(cd lean_option_a && lake build)                                      # algebra, counting and counterexamples
```

The main-proof project checks the chain of reasoning. It takes standard results, such as the Golden–Thompson inequality and the Haar tail bound, as assumptions. [Details](ws8_bulletproof/05_lean4_golden_thompson/REPORT.md).

**Python 3** (needs NumPy and SciPy):

```sh
python3 -B replications/replicate_golden_thompson_haar.py
python3 -B replications/replicate_n4_exhaustive_clifford.py
```

## Status

This is AI-assisted research. The proofs have not yet been checked by an independent human reviewer or peer reviewed. If you find a mistake, please open an issue.
