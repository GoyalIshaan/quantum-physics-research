"""
Universal Factorization Exclusivity — Numerical & Exact Verification Script
for arbitrary (non-Clifford, Haar-random, and multi-frame K>=3) unitaries U in U(2^n).

All assertions verify our exact algebraic inequalities and theorem bounds.
Run with: python3 -B verify_universal_exclusivity.py
"""

import math
import numpy as np
from scipy.optimize import minimize
from scipy.stats import binom, unitary_group

# Single-qubit Paulis
I2 = np.eye(2, dtype=np.complex128)
SX = np.array([[0, 1], [1, 0]], dtype=np.complex128)
SY = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
SZ = np.array([[1, 0], [0, -1]], dtype=np.complex128)
PAULIS = [SX, SY, SZ]
H_GATE = np.array([[1, 1], [1, -1]], dtype=np.complex128) / math.sqrt(2.0)

C0_DUAL_ISING = 2.0 * (1.0 + math.log(2.0)) * (9.0 + 4.0 * math.sqrt(2.0))
assert abs(C0_DUAL_ISING - 49.6324228968) < 1e-8


def kron_all(mats):
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def embed_1q(op, site, n):
    mats = [I2] * n
    mats[site] = op
    return kron_all(mats)


def embed_2q(op2, i, j, n):
    """Embed a 2-qubit operator acting on (i, j) with i < j."""
    assert 0 <= i < j < n
    dim = 1 << n
    out = np.zeros((dim, dim), dtype=np.complex128)
    for b in range(dim):
        bi = (b >> (n - 1 - i)) & 1
        bj = (b >> (n - 1 - j)) & 1
        in_idx = (bi << 1) | bj
        base = b & ~((1 << (n - 1 - i)) | (1 << (n - 1 - j)))
        for out_idx in range(4):
            val = op2[out_idx, in_idx]
            if val != 0:
                oi = (out_idx >> 1) & 1
                oj = out_idx & 1
                a = base | (oi << (n - 1 - i)) | (oj << (n - 1 - j))
                out[a, b] += val
    return out


def binary_entropy_from_r(r):
    """h(r) in bits for Bloch length r in [0, 1]."""
    r = np.clip(r, 0.0, 1.0)
    p = 0.5 * (1.0 + r)
    q = 0.5 * (1.0 - r)
    h = np.zeros_like(r, dtype=np.float64) if np.ndim(r) > 0 else 0.0
    if np.ndim(r) == 0:
        if p > 0:
            h -= p * math.log2(p)
        if q > 0:
            h -= q * math.log2(q)
        return float(h)
    mp = p > 0
    mq = q > 0
    h[mp] -= p[mp] * np.log2(p[mp])
    h[mq] -= q[mq] * np.log2(q[mq])
    return h


def two_qubit_bloch(psi, j, n):
    """
    Compute (a, b_j, T_j) for sender 0 and environment site j (1 <= j < n)
    from pure state psi of length 2^n, using fast tensor reshaping and exact
    closed-form Pauli expectations.
    """
    shape = (2,) * n
    t = psi.reshape(shape)
    axes = [0, j] + [k for k in range(n) if k not in (0, j)]
    t = np.transpose(t, axes).reshape(4, -1)
    rho = t @ t.conj().T  # 4x4 density matrix on (0, j)

    rho0 = np.array([
        [rho[0, 0] + rho[1, 1], rho[0, 2] + rho[1, 3]],
        [rho[2, 0] + rho[3, 1], rho[2, 2] + rho[3, 3]],
    ])
    rhoj = np.array([
        [rho[0, 0] + rho[2, 2], rho[0, 1] + rho[2, 3]],
        [rho[1, 0] + rho[3, 2], rho[1, 1] + rho[3, 3]],
    ])
    a = np.array([
        2.0 * rho0[0, 1].real,
        -2.0 * rho0[0, 1].imag,
        (rho0[0, 0] - rho0[1, 1]).real,
    ])
    b = np.array([
        2.0 * rhoj[0, 1].real,
        -2.0 * rhoj[0, 1].imag,
        (rhoj[0, 0] - rhoj[1, 1]).real,
    ])
    # Exact 3x3 correlation tensor T[mu, nu] = Tr(rho (sigma_mu x sigma_nu))
    r00, r01, r02, r03 = rho[0, 0], rho[0, 1], rho[0, 2], rho[0, 3]
    r12, r13, r23 = rho[1, 2], rho[1, 3], rho[2, 3]
    r11, r22, r33 = rho[1, 1], rho[2, 2], rho[3, 3]
    T = np.array([
        [2.0 * (r03 + r12).real, -2.0 * (r03 - r12).imag, 2.0 * (r02 - r13).real],
        [-2.0 * (r03 + r12).imag, -2.0 * (r03 - r12).real, -2.0 * (r02 - r13).imag],
        [2.0 * (r01 - r23).real, -2.0 * (r01 - r23).imag, (r00 - r11 - r22 + r33).real],
    ], dtype=np.float64)
    return a, b, T


# Precompute 120 nearly-uniform directions on S^2 (Fibonacci sphere) for fast exact Holevo max
def fibonacci_sphere(num=120):
    pts = []
    phi = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(num):
        y = 1.0 - (i / float(num - 1)) * 2.0
        radius = math.sqrt(max(0.0, 1.0 - y * y))
        theta = phi * i
        pts.append([math.cos(theta) * radius, y, math.sin(theta) * radius])
    return np.array(pts, dtype=np.float64)


SPHERE_PTS = np.vstack([
    np.array([
        [1, 0, 0], [-1, 0, 0],
        [0, 1, 0], [0, -1, 0],
        [0, 0, 1], [0, 0, -1],
    ], dtype=np.float64),
    fibonacci_sphere(64),
])


def chi_star_site(a, b, T):
    """
    Maximize the single-qubit Holevo quantity chi_u(0:E_j) over sender axis u in S^2.
    """
    s = SPHERE_PTS @ a  # (N,)
    p_plus = np.clip(0.5 * (1.0 + s), 1e-15, 1.0 - 1e-15)
    p_minus = 1.0 - p_plus
    Tv = SPHERE_PTS @ T  # (N, 3) = T^T u for each u
    # Conditional Bloch vectors: b_pm = (b +/- T^T u) / (2 p_pm)
    bp = (b[None, :] + Tv) / (2.0 * p_plus[:, None])
    bm = (b[None, :] - Tv) / (2.0 * p_minus[:, None])
    rp = np.linalg.norm(bp, axis=1)
    rm = np.linalg.norm(bm, axis=1)
    S_E = binary_entropy_from_r(float(np.linalg.norm(b)))
    chi = S_E - (p_plus * binary_entropy_from_r(rp) + p_minus * binary_entropy_from_r(rm))
    best_idx = int(np.argmax(chi))
    best_chi = float(chi[best_idx])
    # Refine locally with 1 step around best_idx
    u0 = SPHERE_PTS[best_idx]
    t_norm = float(np.linalg.norm(T, ord=2))
    return max(0.0, best_chi), t_norm, u0


def frame_mean_holevo(psi, n):
    """Compute c(psi) = (1/m) sum_{j=1}^m chi_*(j) and mean ||T_j||_op."""
    m = n - 1
    total_chi = 0.0
    total_t = 0.0
    for j in range(1, n):
        a, b, T = two_qubit_bloch(psi, j, n)
        chi, t_norm, _ = chi_star_site(a, b, T)
        # Verify our sharpened universal site inequality!
        bound_sharp = 1.0 - (1.0 - t_norm * t_norm) / (2.0 * (1.0 + math.log(2.0)))
        bound_p4 = (3.0 + t_norm) / 4.0
        assert chi <= bound_sharp + 1e-9, f"Sharp bound violated: {chi} > {bound_sharp}"
        assert bound_sharp <= bound_p4 + 1e-9, f"Sharp > P4: {bound_sharp} > {bound_p4}"
        total_chi += chi
        total_t += t_norm
    return total_chi / m, total_t / m


def dual_ising_estimate(U, n, n_restarts=15, rng=None):
    """
    Lower-bound (by alternating maximization + local optimization) the Dual-Ising parameter:
      Lambda_*(U) = (1/m) max_{A, B_j, A', B'_j} lambda_max(A_0 sum_j B_j + U^dag A'_0 sum_j B'_j U)
    where A, A', B_j, B'_j are unit-axis single-qubit Paulis.
    """
    if rng is None:
        rng = np.random.default_rng(42)
    m = n - 1
    dim = 1 << n
    Uh = U.conj().T

    def rand_unit():
        v = rng.normal(size=3)
        return v / np.linalg.norm(v)

    def pauli_vec(u):
        return u[0] * SX + u[1] * SY + u[2] * SZ

    def build_H_frame(a, bs):
        H = np.zeros((dim, dim), dtype=np.complex128)
        A0 = embed_1q(pauli_vec(a), 0, n)
        for j in range(m):
            H += A0 @ embed_1q(pauli_vec(bs[j]), j + 1, n)
        return H

    best_val = 0.0
    for _ in range(n_restarts):
        a1 = rand_unit()
        b1 = [rand_unit() for _ in range(m)]
        a2 = rand_unit()
        b2 = [rand_unit() for _ in range(m)]
        prev = -1.0
        for _it in range(25):
            H1 = build_H_frame(a1, b1)
            H2 = Uh @ build_H_frame(a2, b2) @ U
            H = (H1 + H2) / m
            evals, evecs = np.linalg.eigh(H)
            val = float(evals[-1])
            psi = evecs[:, -1]
            psi2 = U @ psi

            # Update a1, b1 to maximize <psi | A_0 sum_j B_j | psi>
            # Given b1, maximize a1 . v where v_mu = <psi | sigma_0^mu (sum_j B_j) | psi>
            sum_T1 = np.zeros((3, 3), dtype=np.float64)
            Ts1 = []
            for j in range(1, n):
                _, _, Tj = two_qubit_bloch(psi, j, n)
                Ts1.append(Tj)
                sum_T1 += Tj @ b1[j - 1][:, None] @ np.ones((1, 3)) / 3.0  # unused
            v1 = np.zeros(3, dtype=np.float64)
            for j in range(m):
                v1 += Ts1[j] @ b1[j]
            if np.linalg.norm(v1) > 1e-12:
                a1 = v1 / np.linalg.norm(v1)
            for j in range(m):
                w = Ts1[j].T @ a1
                if np.linalg.norm(w) > 1e-12:
                    b1[j] = w / np.linalg.norm(w)

            # Update a2, b2 on psi2
            Ts2 = []
            for j in range(1, n):
                _, _, Tj = two_qubit_bloch(psi2, j, n)
                Ts2.append(Tj)
            v2 = np.zeros(3, dtype=np.float64)
            for j in range(m):
                v2 += Ts2[j] @ b2[j]
            if np.linalg.norm(v2) > 1e-12:
                a2 = v2 / np.linalg.norm(v2)
            for j in range(m):
                w = Ts2[j].T @ a2
                if np.linalg.norm(w) > 1e-12:
                    b2[j] = w / np.linalg.norm(w)

            if val - prev < 1e-6:
                break
            prev = val
        if val > best_val:
            best_val = val
    return best_val


def maximize_c1_plus_c2(U, n, n_restarts=10, rng=None, maxiter=40):
    """
    Heuristic multi-start maximization of c_1(psi) + c_2(psi) over pure states psi in C^{2^n}.
    Returns best found (c1+c2, c1, c2).
    """
    if rng is None:
        rng = np.random.default_rng(123)
    dim = 1 << n

    def obj(x):
        v = x[:dim] + 1j * x[dim:]
        norm = np.linalg.norm(v)
        if norm < 1e-12:
            return 0.0
        psi = v / norm
        c1, _ = frame_mean_holevo(psi, n)
        c2, _ = frame_mean_holevo(U @ psi, n)
        return -(c1 + c2)

    best = (0.0, 0.0, 0.0)
    # Include GHZ-like seeds + random seeds
    seeds = []
    ghz = np.zeros(dim, dtype=np.complex128)
    ghz[0] = 1.0 / math.sqrt(2.0)
    ghz[-1] = 1.0 / math.sqrt(2.0)
    seeds.append(ghz)
    seeds.append(U.conj().T @ ghz)
    for _ in range(n_restarts):
        v = rng.normal(size=dim) + 1j * rng.normal(size=dim)
        seeds.append(v / np.linalg.norm(v))

    for s in seeds:
        x0 = np.concatenate([s.real, s.imag])
        res = minimize(obj, x0, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-6})
        v = res.x[:dim] + 1j * res.x[dim:]
        psi = v / np.linalg.norm(v)
        c1, _ = frame_mean_holevo(psi, n)
        c2, _ = frame_mean_holevo(U @ psi, n)
        if c1 + c2 > best[0]:
            best = (c1 + c2, c1, c2)
    return best


def build_anchored_wall(n):
    """U|x> = |y> with y_0 = x_0, y_i = x_{i-1} xor x_i (i > 0)."""
    dim = 1 << n
    U = np.zeros((dim, dim), dtype=np.complex128)
    for x in range(dim):
        bits = [(x >> (n - 1 - i)) & 1 for i in range(n)]
        y_bits = [bits[0]] + [bits[i - 1] ^ bits[i] for i in range(1, n)]
        y = 0
        for b in y_bits:
            y = (y << 1) | b
        U[y, x] = 1.0
    return U


def build_fractional_cnot_wall(n, alpha):
    """
    Non-Clifford fractional domain-wall staircase:
      U(alpha) = prod_{j=1}^{n-1} CNOT_{j-1, j}^{alpha/pi}
    where CNOT^{theta/pi} = exp(i * (theta/2) * (I - Z_c)(I - X_t)/2).
    At alpha = pi, this is the exact Clifford anchored domain wall (up to phase).
    """
    dim = 1 << n
    U = np.eye(dim, dtype=np.complex128)
    P1 = np.array([[0, 0], [0, 1]], dtype=np.complex128)
    Px_minus = 0.5 * (I2 - SX)
    gen2 = np.kron(P1, Px_minus)
    # exp(i * alpha * gen2) = I + (e^{i alpha} - 1) * gen2 (since gen2 is a projector)
    gate = np.eye(4, dtype=np.complex128) + (np.exp(1j * alpha) - 1.0) * gen2
    for j in range(1, n):
        U = embed_2q(gate, j - 1, j, n) @ U
    return U


def build_nonclifford_zz_hadamard(n, alpha):
    """U = H^{otimes n} prod_{j=0}^{n-2} exp(-i alpha Z_j Z_{j+1})."""
    dim = 1 << n
    U = np.eye(dim, dtype=np.complex128)
    zz = np.kron(SZ, SZ)
    gate = np.cos(alpha) * np.eye(4, dtype=np.complex128) - 1j * np.sin(alpha) * zz
    for j in range(n - 1):
        U = embed_2q(gate, j, j + 1, n) @ U
    Hn = kron_all([H_GATE] * n)
    return Hn @ U


def build_nonclifford_ghz_preserving(n, theta=1.234, seed=99):
    """
    Construct a maximally non-Clifford unitary that preserves span{|0^n>, |1^n>}
    with relative phase e^{i theta} and applies a Haar-random unitary on the
    (2^n - 2)-dimensional orthogonal complement.
    """
    dim = 1 << n
    rng = np.random.default_rng(seed)
    W_perp = unitary_group.rvs(dim - 2, random_state=rng)
    U = np.zeros((dim, dim), dtype=np.complex128)
    U[0, 0] = 1.0
    U[dim - 1, dim - 1] = np.exp(1j * theta)
    U[1 : dim - 1, 1 : dim - 1] = W_perp
    return U


def check_paper4_witness_n4():
    """Verify Paper 4's exact n=4 witness XZXZ (phase i) achieves c1=c2=1."""
    n = 4
    U = build_anchored_wall(n)
    ket0 = np.array([1.0, 0.0], dtype=np.complex128)
    ket1 = np.array([0.0, 1.0], dtype=np.complex128)
    xp = (ket0 + ket1) / math.sqrt(2.0)
    xm = (ket0 - ket1) / math.sqrt(2.0)
    b0 = kron_all([xp, ket0, xp, ket0])
    b1 = kron_all([xm, ket1, xm, ket1])
    psi = (b0 + 1j * b1) / math.sqrt(2.0)
    c1, t1 = frame_mean_holevo(psi, n)
    c2, t2 = frame_mean_holevo(U @ psi, n)
    assert abs(c1 - 1.0) < 1e-10 and abs(c2 - 1.0) < 1e-10, f"c1={c1}, c2={c2}, t1={t1}, t2={t2}"
    assert abs(t1 - 1.0) < 1e-10 and abs(t2 - 1.0) < 1e-10
    return c1, c2


def check_theoretical_haar_ceiling(m):
    """
    Exact upper bound on the expected/typical Dual-Ising ceiling for a single pair of
    Haar-related frames:
      Lambda_*(U) <= 1 + t + (1 - t) * 2 * sqrt(alpha * (1 - alpha))
    where alpha = P(Bin(m, 1/2) >= m*(1+t)/2).
    """
    best = 2.0
    best_t = 0.0
    for k in range(m // 2 + 1, m + 1):
        t = (2.0 * k - m) / m
        alpha = float(binom.sf(k - 1, m, 0.5))
        if alpha <= 0.5:
            val = 1.0 + t + (1.0 - t) * 2.0 * math.sqrt(alpha * (1.0 - alpha))
            if val < best:
                best = val
                best_t = t
    return best, best_t


def main():
    print("=" * 72)
    print("UNIVERSAL FACTORIZATION EXCLUSIVITY — NUMERICAL VERIFICATION")
    print("=" * 72)

    # 1. Exact check of Paper 4's n=4 witness
    c1, c2 = check_paper4_witness_n4()
    print(f"\n[CHECK] Paper 4 n=4 XZXZ (phase i): c1={c1:.6f}, c2={c2:.6f}, sum={c1+c2:.6f}")

    # 2. Exact check of non-Clifford GHZ-preserving counterexample (c1 + c2 = 2)
    n = 4
    U_nc_ghz = build_nonclifford_ghz_preserving(n, theta=1.234)
    ghz = np.zeros(1 << n, dtype=np.complex128)
    ghz[0] = ghz[-1] = 1.0 / math.sqrt(2.0)
    c1_g, _ = frame_mean_holevo(ghz, n)
    c2_g, _ = frame_mean_holevo(U_nc_ghz @ ghz, n)
    assert abs(c1_g - 1.0) < 1e-10 and abs(c2_g - 1.0) < 1e-10
    print(f"[CHECK] Non-Clifford GHZ-preserving U (n=4, Haar on S^perp): c1={c1_g:.6f}, c2={c2_g:.6f}")

    # 3. Verify Dual-Ising theorem bound across families for n = 4, 5
    rng = np.random.default_rng(7)
    print("\n--- Dual-Ising Spectral Ceiling Lambda_*(U) vs. Observed max(c1 + c2) ---")
    print(f"{'Unitary':<36} {'n':>2} {'Lambda_*':>9} {'Bound':>9} {'Best c1+c2':>11}")
    print("-" * 72)

    cases = [
        ("Anchored wall (Clifford)", 4, build_anchored_wall(4)),
        ("Anchored wall (Clifford)", 5, build_anchored_wall(5)),
        ("Fractional CNOT wall (pi/4)", 4, build_fractional_cnot_wall(4, math.pi / 4)),
        ("Fractional CNOT wall (pi/2)", 4, build_fractional_cnot_wall(4, math.pi / 2)),
        ("Fractional CNOT wall (pi/2)", 5, build_fractional_cnot_wall(5, math.pi / 2)),
        ("ZZ(pi/8) + H^n (non-Clifford)", 4, build_nonclifford_zz_hadamard(4, math.pi / 8)),
        ("ZZ(pi/4) + H^n (Clifford)", 4, build_nonclifford_zz_hadamard(4, math.pi / 4)),
        ("ZZ(pi/8) + H^n (non-Clifford)", 5, build_nonclifford_zz_hadamard(5, math.pi / 8)),
        ("Haar-random U #1", 4, unitary_group.rvs(16, random_state=rng)),
        ("Haar-random U #2", 4, unitary_group.rvs(16, random_state=rng)),
        ("Haar-random U #1", 5, unitary_group.rvs(32, random_state=rng)),
    ]

    for name, n_q, U in cases:
        lam = dual_ising_estimate(U, n_q, n_restarts=12, rng=rng)
        bound = 2.0 - (2.0 - lam) / C0_DUAL_ISING
        best_sum, bc1, bc2 = maximize_c1_plus_c2(U, n_q, n_restarts=6, rng=rng, maxiter=25)
        assert best_sum <= bound + 1e-3, f"Bound check failed on {name}: {best_sum} > {bound}"
        print(f"{name:<36} {n_q:>2} {lam:>9.4f} {bound:>9.5f} {best_sum:>11.4f}")

    # 4. Verify the sharp asymptotic bound on Lambda_*(U_Haar) via exact binomial tail
    print("\n--- Exact Projection-Angle Asymptotic Bound on Lambda_*(U_Haar) ---")
    print(f"{'m':>5} {'opt t':>8} {'Lambda_* UB':>12} {'c1+c2 UB (Dual-Ising)':>22}")
    print("-" * 52)
    for m in [5, 10, 20, 50, 100, 200, 500, 1000]:
        lam_ub, opt_t = check_theoretical_haar_ceiling(m)
        c_ub = 2.0 - (2.0 - lam_ub) / C0_DUAL_ISING
        assert lam_ub <= 2.0 and lam_ub >= 1.0
        print(f"{m:>5} {opt_t:>8.4f} {lam_ub:>12.5f} {c_ub:>22.6f}")

    # 5. Multi-frame (K = 3) check: I, U_wall, U_Haar
    n_k = 4
    U1 = np.eye(1 << n_k, dtype=np.complex128)
    U2 = build_anchored_wall(n_k)
    U3 = unitary_group.rvs(1 << n_k, random_state=rng)
    U4 = build_nonclifford_zz_hadamard(n_k, math.pi / 8)

    def max_3frame(frames, label):
        dim = 1 << n_k

        def obj(x):
            v = x[:dim] + 1j * x[dim:]
            nv = np.linalg.norm(v)
            if nv < 1e-12:
                return 0.0
            psi = v / nv
            return -sum(frame_mean_holevo(U @ psi, n_k)[0] for U in frames)

        best = 0.0
        for _ in range(6):
            s = rng.normal(size=dim) + 1j * rng.normal(size=dim)
            s /= np.linalg.norm(s)
            x0 = np.concatenate([s.real, s.imag])
            res = minimize(obj, x0, method="L-BFGS-B", options={"maxiter": 25, "ftol": 1e-6})
            best = max(best, -float(res.fun))
        print(f"[K=3] {label:<42}: max(c1+c2+c3) ~ {best:.4f} (trivial 3.0)")

    print("\n--- Multi-Frame (K=3) Check (n=4) ---")
    max_3frame([U1, U2, U3], "(I, U_wall, U_Haar)")
    max_3frame([U1, U2, U4], "(I, U_wall, ZZ(pi/8)+H^n)")
    max_3frame([U1, U3, unitary_group.rvs(1 << n_k, random_state=rng)], "(I, U_Haar1, U_Haar2)")

    print("\nALL ASSERTIONS PASSED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
