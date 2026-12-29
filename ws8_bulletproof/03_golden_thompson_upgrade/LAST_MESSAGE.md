**Completed all six research axes.** The [REPORT.md](./REPORT.md) and three standalone verification scripts are saved in the designated Worker 3 directory. All scripts passed with `python3 -B` and assertions enabled.

### Upgraded flagship theorem

For \(n\ge20\), simultaneously over **all mixed states, all \(n^2\) sender pairs, and arbitrary independently optimized sender POVMs**, with Haar failure probability at most \(2^{-100}\),

\[
\boxed{
1\le\max(c_1+c_2)
\le 1+
\frac{\log_2 n+\log_2\ln n+\log_2 240+0.3/\ln2}{n-1}
}
\]

The optimized finite-size certificates are considerably tighter.

| Qubits | Original | Projective upgrade | Arbitrary POVMs |
|---:|---:|---:|---:|
| 20 | Uncertified | 1.619754 | 1.666283 |
| 30 | Uncertified | 1.428738 | 1.459451 |
| 50 | 1.408765 | 1.270518 | 1.288738 |
| 100 | 1.222667 | 1.145061 | 1.154066 |
| 200 | 1.120861 | 1.077674 | 1.082138 |

### Key findings

- **Eight-dimensional projective net** established, with a sharper quadratic approximation bound.
- **POVM partial-trace inequality disproved** by an explicit three-outcome counterexample. A logarithmic compression argument successfully restores the theorem.
- **Projective optimality disproved** by a certified two-qubit example.
- **Equal-dimensional qudits generalized** with explicit constants.
- **Macroscopic-fragment relative-log proposal disproved.** A stronger fragment theorem remains open.
- **Approximate designs established** with exact moment-order cutoffs, error tolerances and an explicit polynomial-depth circuit corollary using published spectral-gap bounds.

### Verification files

- [verify_operators.py](./verify_operators.py) — operator inequalities, mixed states, qudits, POVMs and nets.
- [verify_examples.py](./verify_examples.py) — counterexamples with interval arithmetic and exact fractions.
- [verify_bounds.py](./verify_bounds.py) — finite-size tables, optimization certificates, design exponents and circuit-depth calculations.

The rate is optimal within the four analyzed covering formulas. Optimality of the underlying physical maximum remains unproved. The numerical checks supplement the analytical proofs, and independent peer verification remains appropriate.