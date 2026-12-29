Completed all four research tasks in [REPORT.md](./REPORT.md), with reproducible scripts and saved numerical results.

### Main findings

- **Graph locality:** Proved the exact TFIM weight and range formulas. Almost all graphs destroy locality, but path CZ survives. Locality alone cannot establish uniqueness.
- **QRF:** Proved simultaneous full objectivity for qubit and qudit controlled shifts, including swap-shift variants. Unequal weights preserve perfect records but yield scores below one.
- **Brickwork:** Proved that depth two is the first possible Clifford obstruction, with a minimal five-qubit counterexample. Arbitrary Haar gates can obstruct full objectivity already at depth one.
- **Dynamics:** Proved that under the specified star experiment, the cluster-frame score satisfies \(c_2(t)\le 1/(n-1)\) for \(n\ge5\).

### Verification

All five scripts passed with `python3 -B` and assertions enabled.

| Experiment | Coverage |
|---|---:|
| Graph locality | Every labelled graph through six sites |
| QRF | Dimensions 2–8 |
| Exact Clifford circuits | 1,600 |
| Continuous Haar-gate optimizations | 256 |
| Four-qubit audit replication | 6,092,800 decompositions |

The [Clifford results](./clifford.csv), [continuous results](./haar.csv), and [optimized witnesses](./witnesses.npz) are saved. Continuous optimization results are feasible lower estimates, not certified global maxima.

The report separates proofs, numerical observations, conjectures, and disproved claims. Independent mathematical peer review remains pending. No protected baseline files were modified.