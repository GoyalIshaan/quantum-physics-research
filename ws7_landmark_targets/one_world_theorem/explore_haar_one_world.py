"""Explore Haar-random max_psi [c1(psi) + c2(psi)] vs n, test candidate counterexamples,
and verify exact single-qubit Holevo vs accessible information inequalities."""

import math
import numpy as np
from scipy.optimize import minimize

# Pauli matrices
I2 = np.eye(2, dtype=np.complex128)
SX = np.array([[0, 1], [1, 0]], dtype=np.complex128)
SY = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
SZ = np.array([[1, 0], [0, -1]], dtype=np.complex128)
PAULIS = np.stack([SX, SY, SZ], axis=0)  # (3, 2, 2)


def h2(p: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -(p * math.log2(p) + (1.0 - p) * math.log2(1.0 - p))


def h_vec(r: np.ndarray) -> np.ndarray:
    """Binary entropy h_2((1+r)/2) vectorized for r in [0, 1]."""
    p = np.clip(0.5 * (1.0 + r), 1e-15, 1.0 - 1e-15)
    q = 1.0 - p
    out = -(p * np.log2(p) + q * np.log2(q))
    out = np.where(r >= 1.0 - 1e-15, 0.0, out)
    out = np.where(r <= 1e-15, 1.0, out)
    return out


def haar_unitary(d: int, rng: np.random.Generator) -> np.ndarray:
    z = (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) / math.sqrt(2.0)
    q, r = np.linalg.qr(z)
    diag = np.diag(r)
    ph = diag / np.abs(diag)
    return q * ph[None, :]


def bloch_data_all_sites(psi: np.ndarray, n: int):
    """Compute sender Bloch vector a (3,), environment Bloch vectors b (m, 3),
    and correlation tensors T (m, 3, 3) for pure state psi on n = m+1 qubits."""
    m = n - 1
    # Reshape psi to (2, 2^m) with qubit 0 as axis 0
    mat = psi.reshape(2, 1 << m)
    # Sender reduced state rho_0 = mat @ mat^\dagger
    rho0 = mat @ mat.conj().T
    a = np.real(np.einsum("aij,ji->a", PAULIS, rho0))

    # For each site j in 1..m, reshape psi to (2, 2^(j-1), 2, 2^(m-j))
    b = np.empty((m, 3), dtype=np.float64)
    T = np.empty((m, 3, 3), dtype=np.float64)
    for j in range(1, n):
        left = 1 << (j - 1)
        right = 1 << (n - 1 - j)
        arr = psi.reshape(2, left, 2, right)
        # rho_{0j}[a0, aj, b0, bj] = sum_{l,r} arr[a0,l,aj,r] * conj(arr[b0,l,bj,r])
        rho0j = np.einsum("aljr,bLkr->ajbk", arr, arr.conj(), optimize=False) if False else None
        # Faster: move axes (0, 2, 1, 3) -> (4, 2^(n-2))
        perm = arr.transpose(0, 2, 1, 3).reshape(4, left * right)
        rho0j = (perm @ perm.conj().T).reshape(2, 2, 2, 2)
        rhoj = np.einsum("ijik->jk", rho0j)
        b[j - 1] = np.real(np.einsum("aij,ji->a", PAULIS, rhoj))
        # T[alpha, beta] = Tr(rho_{0j} (sigma_alpha \otimes sigma_beta))
        T[j - 1] = np.real(np.einsum("ack,bdl,klcd->ab", PAULIS, PAULIS, rho0j))
    return a, b, T


def chi_star_from_bloch(a: np.ndarray, b: np.ndarray, T: np.ndarray, n_grid: int = 120) -> np.ndarray:
    """Compute chi_*(j) = max_{u in S^2} [S(rho_j) - p_+ S(rho_{+,j}) - p_- S(rho_{-,j})]."""
    # Use a deterministic Fibonacci sphere grid for initial scan + refine
    idx = np.arange(n_grid, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_grid)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
    u = np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)  # (G, 3)

    ua = u @ a  # (G,)
    p_plus = np.clip(0.5 * (1.0 + ua), 1e-15, 1.0 - 1e-15)  # (G,)
    p_minus = 1.0 - p_plus

    s_env = h_vec(np.linalg.norm(b, axis=1))  # (m,)

    # For each site j, conditional Bloch vectors are (b_j +/- T_j^T u) / (2 p_+/-)
    uT = np.einsum("ga,mab->mgb", u, T)  # (m, G, 3)
    bp = (b[:, None, :] + uT) / (2.0 * p_plus[None, :, None])
    bm = (b[:, None, :] - uT) / (2.0 * p_minus[None, :, None])
    rp = np.clip(np.linalg.norm(bp, axis=2), 0.0, 1.0)
    rm = np.clip(np.linalg.norm(bm, axis=2), 0.0, 1.0)
    chi = s_env[:, None] - (p_plus[None, :] * h_vec(rp) + p_minus[None, :] * h_vec(rm))
    return np.maximum(0.0, np.max(chi, axis=1))


def c_of_state(psi: np.ndarray, n: int, n_grid: int = 120) -> float:
    a, b, T = bloch_data_all_sites(psi, n)
    return float(np.mean(chi_star_from_bloch(a, b, T, n_grid=n_grid)))


def c_of_state_common_u(psi: np.ndarray, n: int, n_grid: int = 120) -> float:
    """Common-sender-axis Holevo average: max_u (1/m) sum_j chi(u; j)."""
    a, b, T = bloch_data_all_sites(psi, n)
    idx = np.arange(n_grid, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_grid)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
    u = np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)
    ua = u @ a
    p_plus = np.clip(0.5 * (1.0 + ua), 1e-15, 1.0 - 1e-15)
    p_minus = 1.0 - p_plus
    s_env = h_vec(np.linalg.norm(b, axis=1))
    uT = np.einsum("ga,mab->mgb", u, T)
    bp = (b[:, None, :] + uT) / (2.0 * p_plus[None, :, None])
    bm = (b[:, None, :] - uT) / (2.0 * p_minus[None, :, None])
    rp = np.clip(np.linalg.norm(bp, axis=2), 0.0, 1.0)
    rm = np.clip(np.linalg.norm(bm, axis=2), 0.0, 1.0)
    chi = s_env[:, None] - (p_plus[None, :] * h_vec(rp) + p_minus[None, :] * h_vec(rm))
    return float(np.max(np.mean(chi, axis=0)))


def ghz_state(n: int, rng: np.random.Generator = None, random_local: bool = False) -> np.ndarray:
    psi = np.zeros(1 << n, dtype=np.complex128)
    psi[0] = 1.0 / math.sqrt(2.0)
    psi[-1] = 1.0 / math.sqrt(2.0)
    if random_local and rng is not None:
        # Apply random single-qubit unitaries
        for q in range(n):
            u = haar_unitary(2, rng)
            left = 1 << q
            right = 1 << (n - 1 - q)
            psi = np.einsum("ij,ljr->lir", u, psi.reshape(left, 2, right)).reshape(-1)
    return psi


def verify_bloch_exactness():
    """Assert closed-form Bloch data matches explicit Kronecker products."""
    rng = np.random.default_rng(42)
    n = 4
    psi = rng.normal(size=1 << n) + 1j * rng.normal(size=1 << n)
    psi /= np.linalg.norm(psi)
    a, b, T = bloch_data_all_sites(psi, n)
    max_err = 0.0
    for j in range(1, n):
        for alpha in range(3):
            for beta in range(3):
                op = np.array([[1.0]], dtype=np.complex128)
                for q in range(n):
                    if q == 0:
                        op = np.kron(op, PAULIS[alpha])
                    elif q == j:
                        op = np.kron(op, PAULIS[beta])
                    else:
                        op = np.kron(op, I2)
                val = np.real(np.vdot(psi, op @ psi))
                max_err = max(max_err, abs(val - T[j - 1, alpha, beta]))
    assert max_err < 1e-13, f"Bloch tensor mismatch: {max_err}"
    print(f"Assertion passed: Bloch tensor exactness max_err = {max_err:.2e}")


def check_iacc_vs_chi():
    """Check worst-case gap chi(A0:Ej) - I_acc(A0:Ej) for single-qubit binary ensembles."""
    rng = np.random.default_rng(7)
    max_gap = 0.0
    min_ratio = 1.0
    worst = None
    idx = np.arange(200, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / 200)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
    v = np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)

    for _ in range(5000):
        p = float(rng.uniform(0.02, 0.5))
        # Random Bloch vectors in unit ball (skewed toward surface)
        r1 = float(rng.uniform(0.0, 1.0)) ** 0.3
        r2 = float(rng.uniform(0.0, 1.0)) ** 0.3
        d1 = rng.normal(size=3); d1 /= np.linalg.norm(d1)
        d2 = rng.normal(size=3); d2 /= np.linalg.norm(d2)
        b1, b2 = r1 * d1, r2 * d2
        b = p * b1 + (1.0 - p) * b2
        chi = float(h_vec(np.array([np.linalg.norm(b)]))[0] - p * h_vec(np.array([r1]))[0] - (1.0 - p) * h_vec(np.array([r2]))[0])
        if chi < 0.05:
            continue
        # I_acc over projective measurements v
        vb = v @ b
        vb1 = v @ b1
        vb2 = v @ b2
        i_acc = float(np.max(h_vec(vb) - p * h_vec(vb1) - (1.0 - p) * h_vec(vb2)))
        gap = chi - i_acc
        ratio = i_acc / chi
        if gap > max_gap:
            max_gap = gap
            worst = (p, r1, r2, float(np.dot(d1, d2)), chi, i_acc)
        if ratio < min_ratio:
            min_ratio = ratio
    print(f"\n=== SINGLE-QUBIT BINARY ENSEMBLE: chi vs I_acc ===")
    print(f"Max gap (chi - I_acc) = {max_gap:.4f} at p={worst[0]:.3f}, r1={worst[1]:.3f}, r2={worst[2]:.3f}, cos={worst[3]:.3f}, chi={worst[4]:.4f}, I_acc={worst[5]:.4f}")
    print(f"Min ratio (I_acc / chi) = {min_ratio:.4f}")


def test_ansatz_superposition(n_list=(4, 5, 6, 7, 8)):
    """Test psi = sqrt(p) g1 + e^{i phi} sqrt(1-p) U^dag g2 for Haar-random U."""
    print("\n=== ANSATZ: sqrt(p)*g1 + sqrt(1-p)*U^dag*g2 (Haar-random U) ===")
    rng = np.random.default_rng(123)
    for n in n_list:
        d = 1 << n
        U = haar_unitary(d, rng)
        g1 = ghz_state(n)
        g2 = U.conj().T @ ghz_state(n)
        ov = abs(np.vdot(g1, g2))
        best_sum = 0.0
        best_p = 0.0
        best_c1 = 0.0
        best_c2 = 0.0
        for p in np.linspace(0.0, 1.0, 21):
            psi = math.sqrt(p) * g1 + math.sqrt(1.0 - p) * g2
            psi /= np.linalg.norm(psi)
            c1 = c_of_state(psi, n, n_grid=80)
            c2 = c_of_state(U @ psi, n, n_grid=80)
            if c1 + c2 > best_sum:
                best_sum, best_p, best_c1, best_c2 = c1 + c2, float(p), c1, c2
        print(f"  n={n} (m={n-1}): |<g1|U^dag g2>|={ov:.4e}, max(c1+c2)={best_sum:.5f} at p={best_p:.2f} (c1={best_c1:.4f}, c2={best_c2:.4f})")


def test_partial_ghz(n_list=(4, 5, 6, 7)):
    """Test biased/partial GHZ: sqrt(p)|0...0>|r0> + sqrt(1-p)|1...1>|r1>."""
    print("\n=== PARTIAL-GHZ & TWO-STATE SUPERPOSITION TEST (Haar-random U) ===")
    rng = np.random.default_rng(456)
    for n in n_list:
        d = 1 << n
        U = haar_unitary(d, rng)
        # Non-orthogonal pure branches with overlap c in {0, 0.3, 0.5, 0.707, 0.9}
        best = (0.0, 0.0, 0.0)
        for c in [0.0, 0.5, 1.0 / math.sqrt(2.0)]:
            s = math.sqrt(1.0 - c * c)
            v0 = np.array([1.0, 0.0], dtype=np.complex128)
            v1 = np.array([c, s], dtype=np.complex128)
            b0 = v0
            b1 = v1
            for _ in range(n - 2):
                b0 = np.kron(b0, v0)
                b1 = np.kron(b1, v1)
            # Tensor with sender |0> and |1>
            g1 = (np.kron(np.array([1.0, 0.0]), b0) + np.kron(np.array([0.0, 1.0]), b1)) / math.sqrt(2.0)
            g2 = U.conj().T @ g1
            for p in [0.0, 0.25, 0.5, 0.75, 1.0]:
                psi = math.sqrt(p) * g1 + math.sqrt(1.0 - p) * g2
                psi /= np.linalg.norm(psi)
                c1 = c_of_state(psi, n, n_grid=80)
                c2 = c_of_state(U @ psi, n, n_grid=80)
                if c1 + c2 > best[0]:
                    best = (c1 + c2, c1, c2)
        print(f"  n={n}: best non-orth branch superposition max(c1+c2)={best[0]:.5f} (c1={best[1]:.4f}, c2={best[2]:.4f})")


def optimize_haar_max(n: int, n_trials: int = 2, n_restarts: int = 6, seed: int = 999):
    """Multi-start optimization of max_psi [c1(psi) + c2(psi)] for Haar-random U."""
    rng = np.random.default_rng(seed + n)
    d = 1 << n
    results = []
    for t in range(n_trials):
        U = haar_unitary(d, rng)
        best_val = 0.0
        best_pair = (0.0, 0.0)
        for r in range(n_restarts):
            x0 = rng.normal(size=2 * d)
            x0 /= np.linalg.norm(x0)

            def obj(x):
                v = x[:d] + 1j * x[d:]
                norm = np.linalg.norm(v)
                if norm < 1e-12:
                    return 0.0
                v = v / norm
                return -(c_of_state(v, n, n_grid=48) + c_of_state(U @ v, n, n_grid=48))

            res = minimize(obj, x0, method="Powell" if n <= 4 else "Nelder-Mead",
                           options={"maxiter": 60 if n >= 6 else 120, "maxfev": 400 if n >= 6 else 800})
            v = res.x[:d] + 1j * res.x[d:]
            v /= np.linalg.norm(v)
            c1 = c_of_state(v, n, n_grid=160)
            c2 = c_of_state(U @ v, n, n_grid=160)
            if c1 + c2 > best_val:
                best_val = c1 + c2
                best_pair = (c1, c2)
        results.append((best_val, best_pair[0], best_pair[1]))
    return results


def main() -> None:
    verify_bloch_exactness()
    check_iacc_vs_chi()
    test_ansatz_superposition((4, 5, 6, 7, 8))
    test_partial_ghz((4, 5, 6, 7))

    print("\n=== MULTI-START OPTIMIZATION: max_psi [c1 + c2] FOR HAAR-RANDOM U ===")
    for n, nt, nr in [(3, 3, 6), (4, 3, 6), (5, 2, 5)]:
        res = optimize_haar_max(n, n_trials=nt, n_restarts=nr)
        vals = [f"{v:.4f} ({c1:.3f}+{c2:.3f})" for v, c1, c2 in res]
        print(f"  n={n} (m={n-1}): " + ", ".join(vals))


if __name__ == "__main__":
    main()
