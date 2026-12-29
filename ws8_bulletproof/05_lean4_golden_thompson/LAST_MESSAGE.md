**Completed.** The standalone Lean 4.20.0 project compiles cleanly offline.

- [Lean project](lean_gt/GT.lean)
- [Full verification report](REPORT.md)
- [Build log](build.log)
- [Theorem dependency audit](audit.log)

### Verification results

| Check | Result |
|---|---|
| Clean `lake build` | Exit 0 |
| Theorems verified | 73 |
| Build warnings | 0 |
| `sorry`, `admit`, global `axiom` | 0 |
| External dependencies | 0 |

All three finite certificates passed, including the additional union-bound cost for **all sender pairs simultaneously**.

| n | Certified \(c_1+c_2\) | Failure probability |
|---:|---:|---:|
| 50 | ≤ 1.41 | \(<2^{-400}\) |
| 100 | ≤ 1.23 | \(<2^{-25000}\) |
| 200 | ≤ 1.13 | \(<2^{-150000}\) |

The project also verifies the partition induction, two-frame trace ceiling, exact algebraic rearrangement, generalized qudit asymptotic bound, and a mixed-state 4×4 witness.

**Verification boundary:** All five proof steps are formally connected through explicit textbook hypotheses. Golden–Thompson itself, the entropy input, covering existence, and Haar concentration remain analytic premises. The three integer certificates and partition induction have zero axiom dependencies. The report documents the complete interface and remaining limitations.