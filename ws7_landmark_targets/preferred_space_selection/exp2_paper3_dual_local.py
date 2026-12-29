"""Experiment 2: Paper 3 Dual Local Factorizations — Can BOTH frames
achieve high dynamical objectivity c1(t) + c2(t) simultaneously?

Tests the exact three dual-local pairs from Paper 3 Proposition 1 (Table 1):
  1. Anchored domain walls: H1 = -sum Z_i Z_{i+1} - (5/8) sum X_i, U_dw
  2. Mirror CZ (and Mirror alpha=pi/8 path-vs-ladder metric pair):
     H_p = -(5/8) sum Z_i Z_{i+1} - sum X_i - (1/4) sum Z_i, U_alpha = exp(i alpha/2 sum_{i<n/2} Z_i Z_{n-1-i})
  3. Rotated hopping: h1 = J_x / 4, h2 = (7 J_x + 24 J_z) / 100
"""
from __future__ import annotations

import json
import numpy as np
from pathlib import Path
from scipy.linalg import expm
from scipy.optimize import minimize

from holevo_utils import (
    I2,
    X,
    Y,
    Z,
    CZ,
    PLUS,
    MINUS,
    KET0,
    KET1,
    apply_domain_wall,
    apply_local_pauli_op,
    apply_two_gate,
    frame_objectivity,
    product_state,
)

OUT_DIR = Path(__file__).parent


def build_paper3_anchored_dw(n: int) -> tuple[np.ndarray, np.ndarray]:
    """H1 and H2 = U_dw H1 U_dw^dag from Paper 3 Section 1.1."""
    H1 = np.zeros((1 << n, 1 << n), dtype=np.complex128)
    ZZ = np.kron(Z, Z)
    for i in range(n - 1):
        H1 -= apply_local_pauli_op(ZZ, [i, i + 1], n)
    for i in range(n):
        H1 -= (5.0 / 8.0) * apply_local_pauli_op(X, [i], n)
    # Build U_dw matrix explicitly for small n verification
    D = 1 << n
    U = np.zeros((D, D), dtype=np.complex128)
    for col in range(D):
        v = np.zeros(D, dtype=np.complex128)
        v[col] = 1.0
        U[:, col] = apply_domain_wall(v, n)
    H2 = U @ H1 @ U.conj().T
    # Verify exact Paper 3 formula for H2
    H2_ref = np.zeros((D, D), dtype=np.complex128)
    XX = np.kron(X, X)
    for i in range(1, n):
        H2_ref -= apply_local_pauli_op(Z, [i], n)
    H2_ref -= (5.0 / 8.0) * apply_local_pauli_op(X, [n - 1], n)
    for i in range(n - 1):
        H2_ref -= (5.0 / 8.0) * apply_local_pauli_op(XX, [i, i + 1], n)
    assert np.allclose(H2, H2_ref, atol=1e-12), "Anchored DW H2 mismatch!"
    return H1, U


def build_paper3_mirror_cz(n: int, alpha: float = np.pi / 2.0) -> tuple[np.ndarray, np.ndarray]:
    """H_p and U_alpha = exp(i alpha/2 sum_{i<n/2} Z_i Z_{n-1-i}) from Paper 3 Eq. (eq:path)-(eq:mirror).
    At alpha = pi/2, U_alpha equals parallel CZ up to local phases.
    At alpha = pi/8, ground state gives path P_n vs ladder P_2 [] P_{n/2} (Paper 3 Theorem 1).
    """
    assert n % 2 == 0
    D = 1 << n
    H_p = np.zeros((D, D), dtype=np.complex128)
    ZZ = np.kron(Z, Z)
    for i in range(n - 1):
        H_p -= (5.0 / 8.0) * apply_local_pauli_op(ZZ, [i, i + 1], n)
    for i in range(n):
        H_p -= apply_local_pauli_op(X, [i], n)
        H_p -= 0.25 * apply_local_pauli_op(Z, [i], n)

    if abs(alpha - np.pi / 2.0) < 1e-12:
        U = np.zeros((D, D), dtype=np.complex128)
        for col in range(D):
            v = np.zeros(D, dtype=np.complex128)
            v[col] = 1.0
            for i in range(n // 2):
                v = apply_two_gate(v, CZ, i, n - 1 - i, n)
            U[:, col] = v
    else:
        gen = np.zeros((D, D), dtype=np.complex128)
        for i in range(n // 2):
            gen += apply_local_pauli_op(ZZ, [i, n - 1 - i], n)
        U = expm(1j * (alpha / 2.0) * gen)
    return H_p, U


def build_paper3_rotated_hopping(n: int) -> tuple[np.ndarray, np.ndarray]:
    """Rotated hopping H1, H2 via Jordan-Wigner from Paper 3 Section 1.3.
    Builds H1 from h1 = J_x / 4 and U from lifted SO(3) rotation R = exp(-i theta J_y).
    """
    # Single-particle J_x, J_z for spin s = (n-1)/2
    s = (n - 1) / 2.0
    Jx = np.zeros((n, n), dtype=np.float64)
    Jz = np.diag([s - i for i in range(n)])
    for i in range(n - 1):
        val = 0.5 * np.sqrt((i + 1) * (n - 1 - i))
        Jx[i, i + 1] = val
        Jx[i + 1, i] = val
    h1 = Jx / 4.0
    h2_ref = (7.0 * Jx + 24.0 * Jz) / 100.0

    # Compute Jy and single-particle unitary R = exp(-i theta Jy)
    Jy = np.zeros((n, n), dtype=np.complex128)
    for i in range(n - 1):
        val = -0.5j * np.sqrt((i + 1) * (n - 1 - i))
        Jy[i, i + 1] = val
        Jy[i + 1, i] = -val
    theta = -2.0 * np.arctan(3.0 / 4.0)
    R = expm(-1j * theta * Jy)
    assert np.allclose(R @ h1 @ R.conj().T, h2_ref, atol=1e-12), "Single-particle rotation mismatch!"

    # Build many-body H1 under Jordan-Wigner:
    # (h1)_{i-1,i}/2 (X_{i-1}X_i + Y_{i-1}Y_i) - (h1)_{ii}/2 Z_i
    D = 1 << n
    XX_YY = np.kron(X, X) + np.kron(Y, Y)
    H1 = np.zeros((D, D), dtype=np.complex128)
    for i in range(1, n):
        H1 += (h1[i - 1, i] / 2.0) * apply_local_pauli_op(XX_YY, [i - 1, i], n)
    for i in range(n):
        H1 -= (h1[i, i] / 2.0) * apply_local_pauli_op(Z, [i], n)

    # Lift R to Fock space via creation operators a_j^dagger
    # Build JW creation operators c_j^dag
    sp = 0.5 * (X - 1j * Y)  # |1><0|
    cdag = []
    for j in range(n):
        op = np.array([[1.0]], dtype=np.complex128)
        for k in range(n):
            if k < j:
                op = np.kron(op, Z)
            elif k == j:
                op = np.kron(op, sp)
            else:
                op = np.kron(op, I2)
        cdag.append(op)

    # Construct U acting on computational basis |b_0 ... b_{n-1}> = prod (c_j^dag)^{b_j} |0>
    U = np.zeros((D, D), dtype=np.complex128)
    # Transformed creation operators: d_j^dag = sum_k R_{kj} c_k^dag
    ddag = [sum(R[k, j] * cdag[k] for k in range(n)) for j in range(n)]
    vac = np.zeros(D, dtype=np.complex128)
    vac[0] = 1.0
    for col in range(D):
        state = vac.copy()
        for j in range(n):
            if (col >> (n - 1 - j)) & 1:
                state = ddag[j] @ state
        U[:, col] = state
    assert np.allclose(U.conj().T @ U, np.eye(D), atol=1e-12), "Lifted R not unitary!"
    # Verify H2 = U H1 U^dag matches JW(h2_ref)
    H2 = U @ H1 @ U.conj().T
    H2_ref = np.zeros((D, D), dtype=np.complex128)
    for i in range(1, n):
        H2_ref += (h2_ref[i - 1, i] / 2.0) * apply_local_pauli_op(XX_YY, [i - 1, i], n)
    for i in range(n):
        H2_ref -= (h2_ref[i, i] / 2.0) * apply_local_pauli_op(Z, [i], n)
    assert np.allclose(H2, H2_ref, atol=1e-11), "Rotated hopping H2 mismatch!"
    return H1, U


def evaluate_pair(name: str, H1: np.ndarray, U: np.ndarray, n: int, ts: np.ndarray) -> dict:
    evals, evecs = np.linalg.eigh(H1)
    gs = evecs[:, 0]

    def trace_state(psi0: np.ndarray) -> dict:
        coeffs = evecs.conj().T @ psi0
        c1s, c2s, sums = [], [], []
        for t in ts:
            pt = evecs @ (np.exp(-1j * evals * float(t)) * coeffs)
            c1 = frame_objectivity(pt, n)["c"]
            c2 = frame_objectivity(U @ pt, n)["c"]
            c1s.append(c1)
            c2s.append(c2)
            sums.append(c1 + c2)
        idx = int(np.argmax(sums))
        return {
            "peak_sum": float(sums[idx]),
            "at_peak_c1": float(c1s[idx]),
            "at_peak_c2": float(c2s[idx]),
            "at_peak_t": float(ts[idx]),
            "avg_c1": float(np.trapezoid(c1s, ts) / (ts[-1] - ts[0])),
            "avg_c2": float(np.trapezoid(c2s, ts) / (ts[-1] - ts[0])),
            "avg_sum": float(np.trapezoid(sums, ts) / (ts[-1] - ts[0])),
        }

    # Initial states
    states = {
        "ground_state": gs,
        "plus_all": product_state([PLUS] * n),
        "zero_all": product_state([KET0] * n),
        "plus0_zero_rest": product_state([PLUS] + [KET0] * (n - 1)),
        "zero0_plus_rest": product_state([KET0] + [PLUS] * (n - 1)),
    }
    res = {k: trace_state(v) for k, v in states.items()}

    # Quick random search over initial product states + global pure states (static ceiling comparison)
    rng = np.random.default_rng(101)
    best_prod = {"peak_sum": -1.0}
    for _ in range(15 if n == 4 else 8):
        angles = rng.uniform(0, np.pi, size=n)
        phis = rng.uniform(0, 2 * np.pi, size=n)
        single = [np.array([np.cos(a / 2), np.exp(1j * p) * np.sin(a / 2)]) for a, p in zip(angles, phis)]
        tr = trace_state(product_state(single))
        if tr["peak_sum"] > best_prod["peak_sum"]:
            best_prod = tr
    res["best_random_product"] = best_prod

    # Also test static GHZ states (reference ceiling for U)
    ghz_z = np.zeros(1 << n, dtype=np.complex128)
    ghz_z[0] = ghz_z[-1] = 1.0 / np.sqrt(2.0)
    ghz_x = product_state([PLUS] * n)
    ghz_x = (product_state([PLUS] * n) + product_state([MINUS] * n)) / np.sqrt(2.0)
    res["static_ghz_z"] = {
        "c1": frame_objectivity(ghz_z, n)["c"],
        "c2": frame_objectivity(U @ ghz_z, n)["c"],
    }
    res["static_ghz_x"] = {
        "c1": frame_objectivity(ghz_x, n)["c"],
        "c2": frame_objectivity(U @ ghz_x, n)["c"],
    }
    return {"name": name, "n": n, "results": res}


def main() -> None:
    all_out = []
    ts = np.linspace(0.0, 10.0, 26)
    for n in [4, 6]:
        print(f"\n================ n = {n} ================")
        pairs = [
            ("anchored_dw", *build_paper3_anchored_dw(n)),
            ("mirror_cz_full", *build_paper3_mirror_cz(n, np.pi / 2.0)),
            ("mirror_pi_over_8", *build_paper3_mirror_cz(n, np.pi / 8.0)),
            ("rotated_hopping", *build_paper3_rotated_hopping(n)),
        ]
        for pname, H1, U in pairs:
            out = evaluate_pair(pname, H1, U, n, ts)
            all_out.append(out)
            r = out["results"]
            print(f"\n--- {pname} (n={n}) ---")
            for k in ["ground_state", "plus_all", "zero_all", "plus0_zero_rest", "zero0_plus_rest", "best_random_product"]:
                d = r[k]
                print(
                    f"  {k:20s}: peak_sum={d['peak_sum']:.4f} (c1={d['at_peak_c1']:.3f}, c2={d['at_peak_c2']:.3f} @ t={d['at_peak_t']:.2f}) | "
                    f"avg_sum={d['avg_sum']:.4f} (avg_c1={d['avg_c1']:.3f}, avg_c2={d['avg_c2']:.3f})"
                )
            sz, sx = r["static_ghz_z"], r["static_ghz_x"]
            print(f"  static GHZ_Z: c1={sz['c1']:.3f}, c2={sz['c2']:.3f}, sum={sz['c1']+sz['c2']:.3f}")
            print(f"  static GHZ_X: c1={sx['c1']:.3f}, c2={sx['c2']:.3f}, sum={sx['c1']+sx['c2']:.3f}")

    (OUT_DIR / "exp2_results.json").write_text(json.dumps(all_out, indent=2))
    print("\nSaved exp2_results.json. All Paper 3 Hamiltonian assertions PASSED.")


if __name__ == "__main__":
    main()
