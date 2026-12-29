**The half-and-half point is asymptotically impossible.** I derived matching upper bounds and constructions for both ensembles, subject to independent proof review.

| Ensemble and score | Limiting symmetric optimum |
|---|---:|
| Haar — continuous Holevo | **0.1887218755** |
| Uniform Clifford — continuous Holevo | **0.3475898814** |
| Uniform Clifford — exact Pauli-check fraction | **0** |

For Haar, the exact limiting Pareto boundary is
\[
\boxed{(c_1,c_2)=\left(F(p),F(1-p)\right),\quad
F(p)=1-h_2\!\left(\frac{1+p}{2}\right).}
\]

Both GHZ superpositions and mixtures attain it. The upper bound covers arbitrary mixed states and independently optimized sender axes.

The proposed \(\beta>1\) Golden–Thompson shortcut fails because the expectation penalty offsets the partition-function improvement. The successful proof uses projection geometry and sender-bias bounds.

**Numerical verification:** All assertions passed, including 960 saved Haar candidates and 160 uniform Clifford searches. The Haar symmetric search averaged 0.55564 at \(n=7\), illustrating substantial finite-size effects.

- [Full REPORT.md with proofs and limitations](./REPORT.md)
- [Frontier and scaling plot](./frontiers.svg)
- [Numerical Pareto results](./map.csv)
- [Clifford enumeration results](./checks.csv)

All scripts, witnesses and results are saved in the designated directory. The new analytical arguments still require independent review, and the finite-size numerical optima are lower estimates.