"""Numerically estimate continuous GHZ orbit separation d(U) = min_{g,g' in G} D(Ug, g')
for Cliffords with no Pauli-axis (m, m) witness, and verify the universal window-packing
ceiling formula.
"""

from __future__ import annotations
import numpy as np
from scipy.optimize import minimize


def ghz_state(n: int, thetas: np.ndarray, phis: np.ndarray, rel_phase: float) -> np.ndarray:
    """Balanced local GHZ state (|u0..u_{n-1}> + e^{i rel_phase} |v0..v_{n-1}>) / sqrt(2)."""
    a = np.array([1.0 + 0.0j])
    b = np.array([1.0 + 0.0j])
    for t, p in zip(thetas, phis):
        c, s = np.cos(t / 2.0), np.sin(t / 2.0)
        ep = np.exp(1j * p)
        u = np.array([c, ep * s], dtype=np.complex128)
        v = np.array([-np.conj(ep) * s, c], dtype=np.complex128)
        a = np.kron(a, u)
        b = np.kron(b, v)
    psi = (a + np.exp(1j * rel_phase) * b) / np.sqrt(2.0)
    return psi


def anchored_wall_unitary(n: int) -> np.ndarray:
    dim = 1 << n
    U = np.zeros((dim, dim), dtype=np.complex128)
    for x in range(dim):
        # bit 0 is MSB (qubit 0), bit n-1 is LSB (qubit n-1)
        bits = [(x >> (n - 1 - i)) & 1 for i in range(n)]
        ybits = [bits[0]] + [bits[i - 1] ^ bits[i] for i in range(1, n)]
        y = 0
        for b in ybits:
            y = (y << 1) | b
        U[y, x] = 1.0
    return U


def estimate_d(U: np.ndarray, n: int, restarts: int = 15, seed: int = 0) -> tuple[float, float]:
    """Return (min D(Ug, g'), max |<Ug|g'>|)."""
    rng = np.random.default_rng(seed)
    # Parameter vector: (theta1[n], phi1[n], rel1, theta2[n], phi2[n], rel2)
    def neg_ov(params: np.ndarray) -> float:
        t1 = params[:n]
        p1 = params[n : 2 * n]
        r1 = params[2 * n]
        t2 = params[2 * n + 1 : 3 * n + 1]
        p2 = params[3 * n + 1 : 4 * n + 1]
        r2 = params[4 * n + 1]
        g1 = ghz_state(n, t1, p1, r1)
        g2 = ghz_state(n, t2, p2, r2)
        ov = np.abs(np.vdot(g2, U @ g1))
        return -float(ov)

    best_ov = 0.0
    for _ in range(restarts):
        x0 = rng.uniform(-np.pi, np.pi, size=4 * n + 2)
        res = minimize(neg_ov, x0, method="L-BFGS-B", options={"maxiter": 200})
        if -res.fun > best_ov:
            best_ov = -res.fun
    d_est = float(np.sqrt(max(0.0, 1.0 - best_ov**2)))
    return d_est, best_ov


def main():
    print("=== Continuous GHZ orbit separation d(U) for anchored domain wall ===")
    for n in [4, 5, 6]:
        U = anchored_wall_unitary(n)
        d, ov = estimate_d(U, n, restarts=20, seed=42 + n)
        print(f"n={n}: max |<Ug|g'>| = {ov:.6f}, d(U) <= {d:.6f}")

    # Verify the universal window-packing formula against Paper 4's constant
    print("\n=== Verify universal window-packing constant ===")
    Delta_wall = 0.2175
    eps0 = min(0.065, Delta_wall**2 / 0.72)
    print(f"Delta_wall = {Delta_wall}, Delta^2/0.72 = {Delta_wall**2 / 0.72:.6f}, eps0 = {eps0:.6f}")
    assert abs(eps0 - 0.065) < 1e-12


if __name__ == "__main__":
    main()
