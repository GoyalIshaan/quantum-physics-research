"""Experiment 3: Finite-time / operator-light-cone regime & continuous
factorization deformation U(theta) from Frame 1 to non-local frames.

Studies:
  (a) Paper 3 mirror rotation U_alpha for alpha in [0, pi/2] on the star plateau
      and on H_p dynamics (n=6, n=8)
  (b) Paper 3 continuous anchored domain-wall path U_dw(theta) for theta in [0, pi]
      on the star plateau (Z-GHZ and Y-star) at n=6
  (c) Exact brickwork depth scaling D = 0, 1, 2, 3, 4, 5 at n=6, 8
"""
from __future__ import annotations

import json
import numpy as np
from pathlib import Path
from scipy.linalg import expm

from holevo_utils import (
    I2,
    X,
    Z,
    PLUS,
    apply_brickwork_clifford,
    apply_local_pauli_op,
    apply_two_gate,
    build_star_H,
    frame_objectivity,
    product_state,
)

OUT_DIR = Path(__file__).parent


def dw_continuous(psi: np.ndarray, n: int, theta: float) -> np.ndarray:
    """Paper 3 continuous anchored domain-wall path:
    exp[i theta (1 - Z_{i-1})(1 - X_i) / 4] applied right to left for i = n-1..1.
    At theta = pi, equals CNOT_{i-1, i} up to global phase.
    """
    proj1 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
    projm = 0.5 * (I2 - X)
    gen = np.kron(proj1, projm)
    gate = expm(1j * theta * gen)
    out = psi.copy()
    for i in range(n - 1, 0, -1):
        out = apply_two_gate(out, gate, i - 1, i, n)
    return out


def mirror_alpha_state(psi: np.ndarray, n: int, alpha: float) -> np.ndarray:
    """U_alpha = exp(i alpha/2 sum_{i<n/2} Z_i Z_{n-1-i})."""
    gate = expm(1j * (alpha / 2.0) * np.kron(Z, Z))
    out = psi.copy()
    for i in range(n // 2):
        out = apply_two_gate(out, gate, i, n - 1 - i, n)
    return out


def main() -> None:
    n = 6
    D = 1 << n
    # Exact Z-GHZ and star-plateau states
    ghz_z = np.zeros(D, dtype=np.complex128)
    ghz_z[0] = ghz_z[-1] = 1.0 / np.sqrt(2.0)

    H_star = build_star_H(n)
    evals, evecs = np.linalg.eigh(H_star)
    psi0 = product_state([PLUS] * n)
    psi_star = evecs @ (np.exp(-1j * evals * (np.pi / 4.0)) * (evecs.conj().T @ psi0))

    # (a) Mirror alpha sweep
    alphas = np.linspace(0.0, np.pi / 2.0, 13)
    mirror_rows = []
    for a in alphas:
        cz = frame_objectivity(mirror_alpha_state(ghz_z, n, float(a)), n)["c"]
        cy = frame_objectivity(mirror_alpha_state(psi_star, n, float(a)), n)["c"]
        mirror_rows.append({"alpha": float(a), "c2_ghz_z": cz, "c2_star_y": cy})
    print("=== (a) Mirror U_alpha on n=6 Star Plateau (c1=1.000) ===")
    for r in mirror_rows:
        print(f"  alpha={r['alpha']:.4f} ({r['alpha']/np.pi:.3f}pi): c2(GHZ_Z)={r['c2_ghz_z']:.4f}, c2(Star_Y)={r['c2_star_y']:.4f}")
    # Assert GHZ_Z is completely invariant under Z_i Z_j rotations!
    assert all(abs(r["c2_ghz_z"] - 1.0) < 1e-10 for r in mirror_rows)

    # (b) Continuous anchored DW path theta sweep
    thetas = np.linspace(0.0, np.pi, 13)
    dw_rows = []
    for th in thetas:
        cz = frame_objectivity(dw_continuous(ghz_z, n, float(th)), n)["c"]
        cy = frame_objectivity(dw_continuous(psi_star, n, float(th)), n)["c"]
        dw_rows.append({"theta": float(th), "c2_ghz_z": cz, "c2_star_y": cy})
    print("\n=== (b) Continuous Anchored DW U_dw(theta) on n=6 Star Plateau ===")
    for r in dw_rows:
        print(f"  theta={r['theta']:.4f} ({r['theta']/np.pi:.3f}pi): c2(GHZ_Z)={r['c2_ghz_z']:.4f}, c2(Star_Y)={r['c2_star_y']:.4f}")
    assert abs(dw_rows[0]["c2_ghz_z"] - 1.0) < 1e-10
    assert abs(dw_rows[-1]["c2_ghz_z"]) < 1e-10

    # (c) Brickwork Clifford depth scaling on n=6 and n=8
    rng = np.random.default_rng(999)
    bw_rows = []
    for nn in [6, 8]:
        DD = 1 << nn
        gz = np.zeros(DD, dtype=np.complex128)
        gz[0] = gz[-1] = 1.0 / np.sqrt(2.0)
        n_samp = 25 if nn == 6 else 12
        for d in [0, 1, 2, 3, 4, 5]:
            vals = []
            for _ in range(n_samp):
                phi = gz if d == 0 else apply_brickwork_clifford(gz, nn, d, rng)
                vals.append(frame_objectivity(phi, nn)["c"])
            bw_rows.append({
                "n": nn,
                "depth": d,
                "mean_c2": float(np.mean(vals)),
                "std_c2": float(np.std(vals)),
                "frac_zero": float(np.mean([v < 1e-6 for v in vals])),
                "frac_one": float(np.mean([v > 1.0 - 1e-6 for v in vals])),
            })
    print("\n=== (c) Brickwork Clifford Depth Decay of c2 on GHZ_Z ===")
    for r in bw_rows:
        print(
            f"  n={r['n']} D={r['depth']}: mean_c2={r['mean_c2']:.4f} (std={r['std_c2']:.4f}) | "
            f"frac_0={r['frac_zero']:.2f}, frac_1={r['frac_one']:.2f}"
        )

    out = {"mirror_alpha_n6": mirror_rows, "dw_continuous_n6": dw_rows, "brickwork_depth": bw_rows}
    (OUT_DIR / "exp3_results.json").write_text(json.dumps(out, indent=2))
    print("\nSaved exp3_results.json. All assertions PASSED.")


if __name__ == "__main__":
    main()
