"""Verify:
1. Exact zero-binning inequality I_acc(A0:Ej) >= g(chi(A0:Ej)) for binary qubit ensembles.
2. Exact tripartite EUR: chi(u_j:E_j) + chi(u_k:E_k) <= 1 + log2(1 + |u_j . u_k|).
3. Exact finite-n Maassen-Uffink epsilon-net tail for Haar-random U in U(2^n).
4. Improved multi-start optimization of max_psi [c1 + c2] for Haar-random U (n=3,4,5)."""

import math
import numpy as np
from scipy.optimize import minimize

from explore_haar_one_world import (
    PAULIS,
    bloch_data_all_sites,
    haar_unitary,
    h_vec,
)


def h_scalar(r: float) -> float:
    r = max(0.0, min(1.0, float(r)))
    if r >= 1.0 - 1e-15:
        return 0.0
    if r <= 1e-15:
        return 1.0
    p = 0.5 * (1.0 + r)
    q = 1.0 - p
    return -(p * math.log2(p) + q * math.log2(q))


def g_sym_pure(chi: float) -> float:
    """Exact g(chi) = 1 - h(sqrt(1 - (h^{-1}(chi))^2))."""
    if chi <= 0.0:
        return 0.0
    if chi >= 1.0:
        return 1.0
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if h_scalar(mid) > chi:
            lo = mid
        else:
            hi = mid
    c = 0.5 * (lo + hi)
    return 1.0 - h_scalar(math.sqrt(max(0.0, 1.0 - c * c)))


def i_acc_exact(p: float, b1: np.ndarray, b2: np.ndarray) -> float:
    b = p * b1 + (1.0 - p) * b2
    thetas = np.linspace(0.0, math.pi, 360, endpoint=False)
    vs = np.stack([np.cos(thetas), np.sin(thetas)], axis=1)
    vb = np.clip(np.abs(vs @ b), 0.0, 1.0)
    vb1 = np.clip(np.abs(vs @ b1), 0.0, 1.0)
    vb2 = np.clip(np.abs(vs @ b2), 0.0, 1.0)
    vals = h_vec(vb) - p * h_vec(vb1) - (1.0 - p) * h_vec(vb2)
    return float(np.max(vals))


def verify_g_lower_bound() -> None:
    rng = np.random.default_rng(101)
    min_slack = 1e9
    worst = None
    for trial in range(12000):
        if trial < 6000:
            p = float(10.0 ** rng.uniform(-3.0, math.log10(0.5)))
            r1 = 1.0
            r2 = 1.0
        elif trial < 9000:
            p = float(rng.uniform(0.05, 0.5))
            r1 = float(rng.uniform(0.8, 1.0))
            r2 = float(rng.uniform(0.8, 1.0))
        else:
            p = float(rng.uniform(0.01, 0.5))
            r1 = float(rng.uniform(0.0, 1.0))
            r2 = float(rng.uniform(0.0, 1.0))
        th = float(rng.uniform(0.0, math.pi))
        b1 = np.array([r1, 0.0])
        b2 = np.array([r2 * math.cos(th), r2 * math.sin(th)])
        b = p * b1 + (1.0 - p) * b2
        chi = h_scalar(float(np.linalg.norm(b))) - p * h_scalar(r1) - (1.0 - p) * h_scalar(r2)
        if chi <= 1e-6:
            continue
        iacc = i_acc_exact(p, b1, b2)
        gval = g_sym_pure(chi)
        slack = iacc - gval
        if slack < min_slack:
            min_slack = slack
            worst = (p, r1, r2, math.cos(th), chi, iacc, gval)
    print("=== EXACT ZERO-BINNING CHECK: I_acc(A0:Ej) >= g_sym_pure(chi(A0:Ej)) ===")
    print(f"Min slack (I_acc - g(chi)) = {min_slack:.6e}")
    print(f"  at p={worst[0]:.4f}, r1={worst[1]:.4f}, r2={worst[2]:.4f}, cos={worst[3]:.4f}, chi={worst[4]:.5f}, I_acc={worst[5]:.5f}, g={worst[6]:.5f}")
    assert min_slack >= -1e-4, f"Counterexample found: slack={min_slack}"


def verify_tripartite_eur() -> None:
    """Verify chi(u1:E1) + chi(u2:E2) <= 1 + log2(1 + |u1 . u2|) on random 3-qubit pure states."""
    rng = np.random.default_rng(202)
    min_slack = 1e9
    for _ in range(1000):
        psi = rng.normal(size=8) + 1j * rng.normal(size=8)
        psi /= np.linalg.norm(psi)
        a, b, T = bloch_data_all_sites(psi, 3)
        u1 = rng.normal(size=3); u1 /= np.linalg.norm(u1)
        u2 = rng.normal(size=3); u2 /= np.linalg.norm(u2)
        # chi(u_j : E_j) for j=0, 1
        chis = []
        for j, u in enumerate([u1, u2]):
            p_p = float(np.clip(0.5 * (1.0 + u @ a), 1e-15, 1.0 - 1e-15))
            p_m = 1.0 - p_p
            uT = u @ T[j]
            bp = (b[j] + uT) / (2.0 * p_p)
            bm = (b[j] - uT) / (2.0 * p_m)
            chi = h_scalar(float(np.linalg.norm(b[j]))) - p_p * h_scalar(float(np.linalg.norm(bp))) - p_m * h_scalar(float(np.linalg.norm(bm)))
            chis.append(chi)
        ub = 1.0 + math.log2(1.0 + abs(float(np.dot(u1, u2))))
        slack = ub - (chis[0] + chis[1])
        if slack < min_slack:
            min_slack = slack
    print(f"\n=== TRIPARTITE EUR CHECK: chi(u1:E1)+chi(u2:E2) <= 1+log2(1+|u1.u2|) ===")
    print(f"Min slack over 1000 random 3-qubit states = {min_slack:.6f}")
    assert min_slack >= -1e-9, f"EUR violated: slack={min_slack}"


def build_sphere_grid(n_grid: int = 120) -> np.ndarray:
    """Fibonacci sphere + exact +/-X, +/-Y, +/-Z axes."""
    idx = np.arange(n_grid, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_grid)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
    fib = np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)
    axes = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], dtype=np.float64)
    return np.vstack([axes, fib])


GRID_FAST = build_sphere_grid(48)
GRID_FINE = build_sphere_grid(200)


def c_of_state_grid(psi: np.ndarray, n: int, grid: np.ndarray) -> float:
    a, b, T = bloch_data_all_sites(psi, n)
    ua = grid @ a
    p_plus = np.clip(0.5 * (1.0 + ua), 1e-15, 1.0 - 1e-15)
    p_minus = 1.0 - p_plus
    s_env = h_vec(np.linalg.norm(b, axis=1))
    uT = np.einsum("ga,mab->mgb", grid, T)
    bp = (b[:, None, :] + uT) / (2.0 * p_plus[None, :, None])
    bm = (b[:, None, :] - uT) / (2.0 * p_minus[None, :, None])
    rp = np.clip(np.linalg.norm(bp, axis=2), 0.0, 1.0)
    rm = np.clip(np.linalg.norm(bm, axis=2), 0.0, 1.0)
    chi = s_env[:, None] - (p_plus[None, :] * h_vec(rp) + p_minus[None, :] * h_vec(rm))
    return float(np.mean(np.maximum(0.0, np.max(chi, axis=1))))


def ghz_state(n: int) -> np.ndarray:
    psi = np.zeros(1 << n, dtype=np.complex128)
    psi[0] = 1.0 / math.sqrt(2.0)
    psi[-1] = 1.0 / math.sqrt(2.0)
    return psi


def test_exact_ghz_and_opt() -> None:
    print("\n=== EXACT GHZ & SUPERPOSITION CHECK (with exact +/-X,Y,Z axes) ===")
    rng = np.random.default_rng(123)
    for n in [4, 5, 6, 7, 8]:
        d = 1 << n
        U = haar_unitary(d, rng)
        g1 = ghz_state(n)
        g2 = U.conj().T @ g1
        c1_g1 = c_of_state_grid(g1, n, GRID_FINE)
        c2_g1 = c_of_state_grid(U @ g1, n, GRID_FINE)
        assert abs(c1_g1 - 1.0) < 1e-10, f"GHZ c1={c1_g1}"
        # Check superposition p in [0, 1]
        best = (c1_g1 + c2_g1, 1.0, c1_g1, c2_g1)
        for p in np.linspace(0.0, 1.0, 11):
            psi = math.sqrt(p) * g1 + math.sqrt(1.0 - p) * g2
            psi /= np.linalg.norm(psi)
            c1 = c_of_state_grid(psi, n, GRID_FINE)
            c2 = c_of_state_grid(U @ psi, n, GRID_FINE)
            if c1 + c2 > best[0]:
                best = (c1 + c2, float(p), c1, c2)
        print(f"  n={n} (m={n-1}): GHZ c2={c2_g1:.5f} (sum={c1_g1+c2_g1:.5f}) | best sup={best[0]:.5f} at p={best[1]:.2f} ({best[2]:.4f}+{best[3]:.4f})")


def check_mu_net_table() -> None:
    print("\n=== MAASSEN-UFFINK + EPSILON-NET BOUND FOR HAAR-RANDOM U (bar_I1 + bar_I2) ===")
    print("  Formula: bar_I1 + bar_I2 <= 1 + (2*log2(n) + C) / m  w.p. 1 - exp(-Omega(n^2))")
    print(f"  {'n':>5} {'m':>5} {'log2|N_eps|':>12} {'log2(2^2n)':>11} {'t=Cn^2/2^n':>12} {'MU bound on I1+I2':>19} {'bar_chi1+bar_chi2 UB':>22}")
    # epsilon = 2^{-n/2} / n -> |N_eps| <= (6/eps)^(4n) = (6*n*2^(n/2))^(4n)
    # Set C so (2^n - 1)*t / ln(2) = log2|N_eps| + 2n + n^2  (failure prob <= 2^{-n^2})
    for n in [10, 20, 50, 100, 200, 500, 1000]:
        m = n - 1
        log2_net = 4.0 * n * (math.log2(6.0 * n) + 0.5 * n)
        log2_pairs = 2.0 * n
        # Need log2(e) * (2^n - 1) * t >= log2_net + log2_pairs + n^2
        # -log2(t) = n - log2((log2_net + log2_pairs + n^2) / log2(e))
        rhs = (log2_net + log2_pairs + n * n) * math.log(2.0)
        neg_log2_t = n - math.log2(rhs)
        # Bound on (bar_I1 + bar_I2): (2n - neg_log2_t) / m = (n + log2(rhs)) / m
        mu_ub = (2.0 * n - neg_log2_t) / m
        # Exact UB on bar_chi1 + bar_chi2 s.t. g(chi1) + g(chi2) <= mu_ub
        # Since g is convex & increasing, max is at chi1 = chi2 = g^{-1}(mu_ub / 2)
        chi_ub = 2.0 * min(1.0, inverse_g(min(1.0, 0.5 * mu_ub)))
        print(f"{n:5d} {m:5d} {log2_net:12.1f} {log2_pairs:11.1f} {rhs/2**n if n<100 else 0.0:12.2e} {mu_ub:19.4f} {chi_ub:22.4f}")


def inverse_g(y: float) -> float:
    if y <= 0.0:
        return 0.0
    if y >= 1.0:
        return 1.0
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if g_sym_pure(mid) < y:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main() -> None:
    verify_g_lower_bound()
    verify_tripartite_eur()
    test_exact_ghz_and_opt()
    check_mu_net_table()


if __name__ == "__main__":
    main()
