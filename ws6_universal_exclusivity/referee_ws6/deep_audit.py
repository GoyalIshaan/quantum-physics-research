#!/usr/bin/env python3
"""Deep adversarial follow-up checks for ws6_universal_exclusivity."""

import itertools
import math
import time
import numpy as np
from audit_ws6 import (
    CHAR_TO_XZ, I2, X2, Y2, Z2, axis_vec, chi_star_2q, exact_mm_type,
    gf2_rank, gf2_symp_inv, is_symplectic, kron_all, make_symp_cnot,
    make_symp_cz, make_symp_h, make_symp_s, pauli_from_str,
    partial_trace, random_clifford_symp, two_qubit_bloch,
)


def check_n3_dw_type_I():
    print("--- Deep Check 1: Anchored DW n=3 Type I (ZYX -> ZYX) ---")
    # Build exact 8x8 unitary U = CNOT_{0,1} CNOT_{1,2}
    n = 3
    U = np.eye(8, dtype=np.complex128)
    for i in (2, 1):
        cnot = np.zeros((8, 8), dtype=np.complex128)
        for b in range(8):
            bits = [(b >> (2 - q)) & 1 for q in range(3)]
            bits[i] ^= bits[i - 1]
            nb = (bits[0] << 2) | (bits[1] << 1) | bits[2]
            cnot[nb, b] = 1.0
        U = cnot @ U
    # Generators of S(ZYX): Z_0 Y_1 I_2 and Z_0 I_1 X_2
    g1 = pauli_from_str("ZYI")
    g2 = pauli_from_str("ZIX")
    ug1 = U @ g1 @ U.conj().T
    ug2 = U @ g2 @ U.conj().T
    # Check against I_0 Y_1 X_2 (= g1*g2) and Z_0 I_1 X_2 (= g2)
    print(f"  ||U(ZYI)U^dag - IYX|| = {np.linalg.norm(ug1 - pauli_from_str('IYX')):.2e}")
    print(f"  ||U(ZIX)U^dag - ZIX|| = {np.linalg.norm(ug2 - pauli_from_str('ZIX')):.2e}")
    assert np.linalg.norm(ug1 - pauli_from_str("IYX")) < 1e-12
    assert np.linalg.norm(ug2 - pauli_from_str("ZIX")) < 1e-12
    print("  CONFIRMED: Anchored DW n=3 IS Type I via ZYX -> ZYX (Explorer 1 only listed Type II XXZ -> XZX).")


def check_n4_adversarial_5000():
    print("\n--- Deep Check 2: Adversarial n=4 Clifford Search (5,000 trials) ---")
    rng = np.random.default_rng(987654321)
    n = 4
    counts = {"I": 0, "II": 0, "FAIL": 0}
    t0 = time.time()
    for t in range(5000):
        if t < 2000:
            # Deep random Cliffords
            F = random_clifford_symp(n, rng, layers=40)
        elif t < 3500:
            # Random GL(4, F2) CNOT circuits (mixed with random local Cliffords)
            F = np.eye(2 * n, dtype=np.int8)
            for _ in range(15):
                c, trg = rng.choice(n, size=2, replace=False)
                F = (make_symp_cnot(n, int(c), int(trg)) @ F) % 2
            for q in range(n):
                if rng.random() < 0.5:
                    F = (make_symp_h(n, q) @ F) % 2
                if rng.random() < 0.5:
                    F = (make_symp_s(n, q) @ F) % 2
        else:
            # Random 2-layer and 3-layer CZ-H-CZ-S-CZ-H circuits
            F = np.eye(2 * n, dtype=np.int8)
            for _ in range(3):
                edges = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < 0.5]
                F = (make_symp_cz(n, edges) @ F) % 2
                for q in range(n):
                    if rng.random() < 0.5:
                        F = (make_symp_h(n, q) @ F) % 2
                    if rng.random() < 0.5:
                        F = (make_symp_s(n, q) @ F) % 2
        res = exact_mm_type(F, n)
        if res is None:
            counts["FAIL"] += 1
            print(f"  *** COUNTEREXAMPLE AT TRIAL {t}! ***")
            print(F)
            break
        counts[res[0]] += 1
    dt = time.time() - t0
    print(f"  5,000 trials in {dt:.2f}s: {counts}")


def check_explorer2_thm2_single_frame():
    print("\n--- Deep Check 3: Explorer 2 Theorem 2 single-frame inequality on random states ---")
    # Verify: for any pure state psi on n=4 qubits,
    # 1 - C0 * e_bar <= max_{A0 in S^2, B_j in S^2} (1/m) sum_j <A0 B_j>
    # In fact, for each choice of A0, max_{B_j} <A0 B_j> = |T_j^T A0|!
    C0 = 2.0 * (1.0 + math.log(2.0)) * (9.0 + 4.0 * math.sqrt(2.0))
    rng = np.random.default_rng(777)
    n = 4
    m = n - 1
    idx = np.arange(160) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / 160)
    theta = np.pi * (1.0 + 5.0**0.5) * idx
    grid = [np.array([np.sin(p) * np.cos(t), np.sin(p) * np.sin(t), np.cos(p)]) for p, t in zip(phi, theta)]

    worst_ratio = 0.0
    for trial in range(50):
        # Mix of Haar pure states and perturbed GHZ states (where e_bar is small!)
        if trial < 25:
            psi = rng.normal(size=2**n) + 1j * rng.normal(size=2**n)
        else:
            ghz = np.zeros(2**n, dtype=np.complex128)
            ghz[0] = ghz[-1] = 1.0 / math.sqrt(2.0)
            noise = rng.normal(size=2**n) + 1j * rng.normal(size=2**n)
            eps = 10.0 ** float(rng.uniform(-2.0, -0.3))
            psi = ghz + eps * noise
        psi /= np.linalg.norm(psi)
        dm = np.outer(psi, psi.conj())
        Ts = []
        chis = []
        for j in range(1, n):
            rho_0j = partial_trace(dm, n, [0, j])
            _, _, T = two_qubit_bloch(rho_0j)
            Ts.append(T)
            chis.append(chi_star_2q(rho_0j, n_grid=120))
        e_bar = 1.0 - float(np.mean(chis))
        best_common = max(float(np.mean([np.linalg.norm(T.T @ u) for T in Ts])) for u in grid)
        lhs = 1.0 - best_common
        rhs = C0 * e_bar
        assert lhs <= rhs + 1e-6, f"Violated: lhs={lhs}, rhs={rhs}"
        if e_bar > 1e-6:
            worst_ratio = max(worst_ratio, lhs / rhs)
    print(f"  PASS: 50/50 states (25 Haar + 25 perturbed GHZ). Tightest (1-common)/(C0*e_bar) = {worst_ratio:.4f} (must be <= 1.0)")


if __name__ == "__main__":
    check_n3_dw_type_I()
    check_n4_adversarial_5000()
    check_explorer2_thm2_single_frame()
    print("\nDEEP AUDIT COMPLETE.")
