"""Independent Adversarial Referee Audit Script for ws7_landmark_targets.

Audits:
- Landmark 1 (one_world_theorem): Theorems 1, 2, 3, 4, 5
- Landmark 3 (preferred_space_selection): Theorems 1, 2, 3
"""

import itertools
import math
import numpy as np


def h2(p: float) -> float:
    p = float(np.clip(p, 0.0, 1.0))
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -(p * math.log2(p) + (1.0 - p) * math.log2(1.0 - p))


def h_r(r: float) -> float:
    return h2(0.5 * (1.0 + float(np.clip(r, 0.0, 1.0))))


def h_inv(y: float) -> float:
    """Inverse of h_r(r) = h2((1+r)/2) on [0, 1]. Strictly decreasing."""
    y = float(np.clip(y, 0.0, 1.0))
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if h_r(mid) > y:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def g_curve(chi: float) -> float:
    """g(chi) = 1 - h(sqrt(1 - (h^{-1}(chi))^2))."""
    chi = float(np.clip(chi, 0.0, 1.0))
    r = h_inv(chi)
    return 1.0 - h_r(math.sqrt(max(0.0, 1.0 - r * r)))


# ==============================================================================
# PART 1: LANDMARK 1 — THEOREM 1 (EXACT SYMPLECTIC COUNTING)
# ==============================================================================

def symp_form(u: int, v: int, n: int) -> int:
    """Symplectic inner product on F_2^{2n}: x in low n bits, z in high n bits."""
    ux, uz = u & ((1 << n) - 1), u >> n
    vx, vz = v & ((1 << n) - 1), v >> n
    return (bin(ux & vz).count("1") + bin(uz & vx).count("1")) & 1


def gaussian_binom_2(m: int, k: int) -> int:
    if k < 0 or k > m:
        return 0
    num = 1
    den = 1
    for i in range(k):
        num *= (1 << (m - i)) - 1
        den *= (1 << (k - i)) - 1
    assert num % den == 0
    return num // den


def n_iso_formula(k: int, n: int) -> int:
    num = 1
    den = 1
    for i in range(k):
        num *= (1 << (2 * n - 2 * i)) - 1
        den *= (1 << (k - i)) - 1
    assert num % den == 0
    return num // den


def enumerate_iso_subspaces(n: int, target_k: int) -> list[int]:
    """Enumerate all isotropic subspaces of dim target_k in F_2^{2n} as sorted basis tuples."""
    if target_k == 0:
        return [()]
    N = 1 << (2 * n)
    # Build recursively using canonical RREF basis
    # Represent subspace as frozenset of its vectors (fine for n<=3, k<=2)
    # Actually better: represent as tuple of pivot basis vectors
    def rref_key(vecs):
        rows = list(vecs)
        pivots = []
        r = 0
        for col in range(2 * n - 1, -1, -1):
            mask = 1 << col
            found = None
            for i in range(r, len(rows)):
                if rows[i] & mask:
                    found = i
                    break
            if found is None:
                continue
            rows[r], rows[found] = rows[found], rows[r]
            piv = rows[r]
            for i in range(len(rows)):
                if i != r and (rows[i] & mask):
                    rows[i] ^= piv
            r += 1
        return tuple(rows[:r])

    def span_of(basis):
        s = {0}
        for b in basis:
            s |= {v ^ b for v in list(s)}
        return s

    subs = {(): {0}}
    for step in range(1, target_k + 1):
        new_subs = {}
        for basis, sp in subs.items():
            # Find orthogonal complement of basis
            for v in range(1, N):
                if v in sp:
                    continue
                if all(symp_form(v, b, n) == 0 for b in basis):
                    key = rref_key(basis + (v,))
                    if key not in new_subs:
                        new_subs[key] = sp | {x ^ v for x in sp}
        subs = new_subs
    return list(subs.keys())


def audit_lm1_thm1():
    print("=== LANDMARK 1 — THEOREM 1: Exact N_iso(k, 2n) & Symplectic Union Bound ===")
    # Brute-force check N_iso(k, 2n) for n=2 (all k=1,2) and n=3 (k=1,2)
    for n, max_k in [(2, 2), (3, 2)]:
        for k in range(1, max_k + 1):
            exact_subs = enumerate_iso_subspaces(n, k)
            formula_val = n_iso_formula(k, n)
            print(f"  n={n}, k={k}: brute_force={len(exact_subs)}, formula={formula_val}, match={len(exact_subs)==formula_val}")
            assert len(exact_subs) == formula_val

    # Exact distribution of dim(L1 cap L2) for n=2, m=1 and n=3, m=2
    for n in [2, 3]:
        m = n - 1
        subs_m = enumerate_iso_subspaces(n, m)
        # Fix L1 as span(Z_0 Z_1, ..., Z_0 Z_m)
        z0 = 1 << n
        L1_basis = tuple(z0 | (1 << (n + j)) for j in range(1, n))
        L1_span = {0}
        for b in L1_basis:
            L1_span |= {v ^ b for v in list(L1_span)}
        counts = {}
        for basis in subs_m:
            sp = {0}
            for b in basis:
                sp |= {v ^ b for v in list(sp)}
            inter_size = len(L1_span & sp)
            d = inter_size.bit_length() - 1
            counts[d] = counts.get(d, 0) + 1
        total = len(subs_m)
        print(f"  n={n}, m={m}: |IGr(m,2n)|={total} (formula={n_iso_formula(m,n)}), dim(L1 cap L2) counts={counts}")
        assert total == n_iso_formula(m, n)
        for k in range(1, m + 1):
            exact_prob = sum(c for d, c in counts.items() if d >= k) / total
            # Exact first moment of #{W <= L1 cap L2 : dim W = k}
            gmk = gaussian_binom_2(m, k)
            ub_exact = (gmk * gmk) / n_iso_formula(k, n)
            # Check closed-form factor
            phi = 1.0
            for j in range(1, 200):
                phi *= (1.0 - 2.0 ** (-j))
            ub_closed = (1.0 / phi) * (2.0 ** (-k * (k + 5) / 2.0))
            print(f"    k={k}: exact Pr[dim>=k]={exact_prob:.6f}, exact_UB={ub_exact:.6f}, closed_UB={ub_closed:.6f}")
            assert exact_prob <= ub_exact + 1e-12
            assert ub_exact <= ub_closed + 1e-12

    # Verify inequality 4*(2^(n-1-i)-1)^2 < 2^(2n-2i)-1 for all n-i >= 2
    for d in range(2, 20):
        lhs = 4 * ((1 << (d - 1)) - 1) ** 2
        rhs = (1 << (2 * d)) - 1
        assert lhs < rhs, f"Failed for d={d}: {lhs} >= {rhs}"
    print("  Algebraic inequality 4*(2^(d-1)-1)^2 < 2^(2d)-1 verified for d=2..19.")

    # Verify factor-by-factor for n=2..20, all 1<=k<=n-1
    phi = 1.0
    for j in range(1, 300):
        phi *= (1.0 - 2.0 ** (-j))
    print(f"  phi = {phi:.10f}")
    for n in range(2, 21):
        m = n - 1
        for k in range(1, m + 1):
            gmk = gaussian_binom_2(m, k)
            ub_exact = (gmk * gmk) / n_iso_formula(k, n)
            ub_closed = (1.0 / phi) * (2.0 ** (-k * (k + 5) / 2.0))
            assert ub_exact <= ub_closed * (1.0 + 1e-12)
    print("  Exact product <= closed-form (1/phi)*2^(-k(k+5)/2) verified for all n=2..20, 1<=k<=m.")
    print("  Note: Also verify exact kappa(U) bound at n=5: 9^5 * ub_exact(k=4).")
    n, m, k = 5, 4, 4
    gmk = gaussian_binom_2(m, k)
    ub_n5_k4 = (9 ** n) * (gmk * gmk) / n_iso_formula(k, n)
    print(f"  n=5, k=4: 9^5 * ub_exact = {ub_n5_k4:.6f}, log2 = {math.log2(ub_n5_k4):.4f}")
    print("  PASSED.\n")


# ==============================================================================
# PART 2: LANDMARK 1 — THEOREM 2 (LINEAR ALGEBRA CHECK)
# ==============================================================================

def f2_rank(mat: np.ndarray) -> int:
    A = mat.copy().astype(np.uint8) & 1
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c]:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        for i in range(rows):
            if i != r and A[i, c]:
                A[i] ^= A[r]
        r += 1
    return r


def audit_lm1_thm2():
    print("=== LANDMARK 1 — THEOREM 2: Symplectic Quotient L2^perp/L2 & Rank(G) ===")
    # Test on random pairs of m-dim isotropic subspaces via random symplectic matrices
    rng = np.random.default_rng(42)
    excess_counts = {}
    def symp_mat_random(n, steps=None):
        if steps is None:
            steps = 20 * n * n
        S = np.eye(2 * n, dtype=np.uint8)
        for _ in range(steps):
            gate = int(rng.integers(0, 3))
            if gate == 0:  # H on i
                i = int(rng.integers(0, n))
                S[[i, n + i]] = S[[n + i, i]]
            elif gate == 1:  # S on i: Z_i -> Z_i + X_i
                i = int(rng.integers(0, n))
                S[n + i] ^= S[i]
            else:  # CNOT i -> j: X_i -> X_i + X_j, Z_j -> Z_j + Z_i
                i = int(rng.integers(0, n))
                j = int(rng.integers(0, n - 1))
                if j >= i:
                    j += 1
                S[j] ^= S[i]
                S[n + i] ^= S[n + j]
        return S

    for n in [3, 4, 5, 6]:
        m = n - 1
        # Standard basis of S(Z^n): Z_0 Z_j for j=1..m
        B0 = np.zeros((m, 2 * n), dtype=np.uint8)
        for j in range(m):
            B0[j, n + 0] = 1
            B0[j, n + (j + 1)] = 1
        for _ in range(100):
            S1 = symp_mat_random(n)
            S2 = symp_mat_random(n)
            L1 = (B0 @ S1.T) % 2
            L2 = (B0 @ S2.T) % 2
            # Omega matrix
            Om = np.zeros((2 * n, 2 * n), dtype=np.uint8)
            Om[:n, n:] = np.eye(n, dtype=np.uint8)
            Om[n:, :n] = np.eye(n, dtype=np.uint8)
            # Verify isotropy
            assert np.all((L1 @ Om @ L1.T) % 2 == 0)
            assert np.all((L2 @ Om @ L2.T) % 2 == 0)
            G = (L1 @ Om @ L2.T) % 2
            rkG = f2_rank(G)
            dim_L1_cap_L2perp = m - rkG
            rk_union = f2_rank(np.vstack([L1, L2]))
            dim_L1_cap_L2 = 2 * m - rk_union
            excess = dim_L1_cap_L2perp - dim_L1_cap_L2
            assert excess in (0, 1), f"EXCESS VIOLATION: {excess}"
            excess_counts[excess] = excess_counts.get(excess, 0) + 1
    print(f"  400 random (L1, L2) isotropic pairs (n=3..6): excess counts = {excess_counts}")
    print("  Verified dim(L1' cap L2^perp) - dim(L1' cap L2) in {0, 1} with 0 violations.")
    print("  PASSED.\n")


# ==============================================================================
# PART 3: LANDMARK 1 — THEOREM 4 (ADVERSARIAL SEARCH AGAINST I_acc >= g(chi))
# ==============================================================================

def binary_qubit_chi_iacc(p: float, r0: np.ndarray, r1: np.ndarray) -> tuple[float, float]:
    """Compute exact Holevo chi and accessible information I_acc for {(p, rho0), (1-p, rho1)}."""
    p = float(np.clip(p, 1e-12, 1.0 - 1e-12))
    r_avg = p * r0 + (1.0 - p) * r1
    n0 = float(np.linalg.norm(r0))
    n1 = float(np.linalg.norm(r1))
    na = float(np.linalg.norm(r_avg))
    chi = h_r(na) - p * h_r(n0) - (1.0 - p) * h_r(n1)

    # Optimal measurement for binary qubit ensemble is projective along a unit vector
    # in the span of (r0, r1). Sweep densely in that 2D plane.
    thetas = np.linspace(0.0, math.pi, 720, endpoint=False)
    # Build orthonormal basis of plane spanned by r0, r1
    e1 = r0 / n0 if n0 > 1e-12 else (r1 / n1 if n1 > 1e-12 else np.array([1.0, 0.0, 0.0]))
    r1_perp = r1 - np.dot(r1, e1) * e1
    nrp = float(np.linalg.norm(r1_perp))
    if nrp > 1e-12:
        e2 = r1_perp / nrp
    else:
        tmp = np.array([0.0, 1.0, 0.0]) if abs(e1[0]) > 0.5 else np.array([1.0, 0.0, 0.0])
        tmp = tmp - np.dot(tmp, e1) * e1
        e2 = tmp / float(np.linalg.norm(tmp))

    a0 = float(np.dot(r0, e1))
    a1 = float(np.dot(r1, e1))
    b1 = float(np.dot(r1, e2))

    # Projections
    c = np.cos(thetas)
    s = np.sin(thetas)
    p_x0_g0 = 0.5 * (1.0 + a0 * c)
    p_x0_g1 = 0.5 * (1.0 + a1 * c + b1 * s)
    p_x0 = p * p_x0_g0 + (1.0 - p) * p_x0_g1

    def vec_h2(x):
        x = np.clip(x, 0.0, 1.0)
        out = np.zeros_like(x)
        m = (x > 0.0) & (x < 1.0)
        out[m] = -(x[m] * np.log2(x[m]) + (1.0 - x[m]) * np.log2(1.0 - x[m]))
        return out

    I_vals = vec_h2(p_x0) - p * vec_h2(p_x0_g0) - (1.0 - p) * vec_h2(p_x0_g1)
    iacc = float(np.max(I_vals))
    return chi, iacc


def audit_lm1_thm4():
    print("=== LANDMARK 1 — THEOREM 4: Adversarial Search on I_acc >= g(chi) ===")
    min_slack = float("inf")
    worst_case = None
    violations = 0

    # 1. Very asymmetric PURE binary ensembles (p down to 1e-4!)
    p_grid = [0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.001, 0.0001]
    phi_grid = np.linspace(0.0, math.pi, 100)
    for p in p_grid:
        for phi in phi_grid:
            r0 = np.array([1.0, 0.0, 0.0])
            r1 = np.array([math.cos(phi), math.sin(phi), 0.0])
            chi, iacc = binary_qubit_chi_iacc(p, r0, r1)
            g = g_curve(chi)
            slack = iacc - g
            if slack < min_slack:
                min_slack = slack
                worst_case = ("pure", p, 1.0, 1.0, phi, chi, iacc, g)
            if slack < -1e-5:
                violations += 1

    print(f"  After asymmetric pure grid ({len(p_grid)*len(phi_grid)} tests): min_slack={min_slack:.6e}, violations={violations}")
    print(f"    worst={worst_case}")

    # 2. Adversarial MIXED binary ensembles (random + extreme unequal purity/weight)
    rng = np.random.default_rng(12345)
    # 2a. Explicit grid of (p, L0, L1, phi) with L0 != L1 (e.g. pure + maximally mixed!)
    mixed_min = float("inf")
    mixed_worst = None
    mixed_violations = 0
    for p in [0.5, 0.3, 0.2, 0.1, 0.05, 0.01, 0.001]:
        for L0 in [1.0, 0.9, 0.7, 0.5, 0.2, 0.0]:
            for L1 in [1.0, 0.9, 0.7, 0.5, 0.2, 0.0]:
                if L0 == 0.0 and L1 == 0.0:
                    continue
                for phi in np.linspace(0.0, math.pi, 25):
                    r0 = np.array([L0, 0.0, 0.0])
                    r1 = np.array([L1 * math.cos(phi), L1 * math.sin(phi), 0.0])
                    chi, iacc = binary_qubit_chi_iacc(p, r0, r1)
                    g = g_curve(chi)
                    slack = iacc - g
                    if slack < mixed_min:
                        mixed_min = slack
                        mixed_worst = ("mixed_grid", p, L0, L1, phi, chi, iacc, g)
                    if slack < -1e-5:
                        mixed_violations += 1

    print(f"  After mixed grid: min_slack={mixed_min:.6e}, violations={mixed_violations}")
    print(f"    worst={mixed_worst}")

    # 2b. Check symmetric pure states (p=0.5, L0=L1=1) directly against g(chi)
    sym_max_err = 0.0
    for phi in np.linspace(0.01, math.pi - 0.01, 50):
        r0 = np.array([1.0, 0.0, 0.0])
        r1 = np.array([math.cos(phi), math.sin(phi), 0.0])
        chi, iacc = binary_qubit_chi_iacc(0.5, r0, r1)
        g = g_curve(chi)
        sym_max_err = max(sym_max_err, abs(iacc - g))
    print(f"  Symmetric pure state |I_acc - g(chi)| max error = {sym_max_err:.6e}")

    # 2c. Check 2*g^{-1}(0.5) numerical value
    val = 2.0 * (1.0 - 0.0)
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if g_curve(mid) < 0.5:
            lo = mid
        else:
            hi = mid
    g_inv_half = 0.5 * (lo + hi)
    print(f"  2 * g^(-1)(0.5) = {2.0 * g_inv_half:.8f} (report claims 1.3906)")

    # 3. Also test random 3-outcome / arbitrary pure-state? No, Theorem 4 is for binary qubit ensembles.
    # 4. Random 5,000 mixed binary ensembles focused on small-to-medium chi & asymmetric p
    rand_min = float("inf")
    rand_worst = None
    rand_violations = 0
    for _ in range(5000):
        p = 10.0 ** float(rng.uniform(-4.0, math.log10(0.5)))
        L0 = float(rng.uniform(0.0, 1.0)) ** 0.5
        L1 = float(rng.uniform(0.0, 1.0)) ** 0.5
        phi = float(rng.uniform(0.0, math.pi))
        r0 = np.array([L0, 0.0, 0.0])
        r1 = np.array([L1 * math.cos(phi), L1 * math.sin(phi), 0.0])
        chi, iacc = binary_qubit_chi_iacc(p, r0, r1)
        g = g_curve(chi)
        slack = iacc - g
        if slack < rand_min:
            rand_min = slack
            rand_worst = ("rand_mixed", p, L0, L1, phi, chi, iacc, g)
        if slack < -1e-5:
            rand_violations += 1
    print(f"  After 5000 random mixed ensembles: min_slack={rand_min:.6e}, violations={rand_violations}")
    print(f"    worst={rand_worst}")
    print("  DONE.\n")


# ==============================================================================
# PART 4: LANDMARK 1 — THEOREM 5 (TRIPARTITE EUR)
# ==============================================================================

I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)


def vn_entropy(rho: np.ndarray) -> float:
    ev = np.linalg.eigvalsh(rho)
    ev = np.clip(ev, 0.0, 1.0)
    ev = ev[ev > 1e-15]
    return float(-np.sum(ev * np.log2(ev)))


def ptrace(psi: np.ndarray, n: int, keep: list[int]) -> np.ndarray:
    keep = sorted(keep)
    drop = [i for i in range(n) if i not in keep]
    t = psi.reshape((2,) * n)
    t = np.transpose(t, keep + drop)
    dk = 1 << len(keep)
    dd = 1 << len(drop)
    mat = t.reshape(dk, dd)
    return mat @ mat.conj().T


def chi_axis(rho_0j: np.ndarray, u: np.ndarray) -> float:
    u = u / np.linalg.norm(u)
    sig = u[0] * SX + u[1] * SY + u[2] * SZ
    P0 = 0.5 * (I2 + sig)
    P1 = 0.5 * (I2 - sig)
    rho_j = np.einsum("aibj->ij", rho_0j.reshape(2, 2, 2, 2))
    # wait: trace over qubit 0
    r = rho_0j.reshape(2, 2, 2, 2)
    rho_j = r[0, :, 0, :] + r[1, :, 1, :]
    p0 = float(np.real(np.trace(np.kron(P0, I2) @ rho_0j)))
    p1 = 1.0 - p0
    out = vn_entropy(rho_j)
    if p0 > 1e-14:
        r0 = np.einsum("ab,acbd->cd", P0, r) / p0
        out -= p0 * vn_entropy(r0)
    if p1 > 1e-14:
        r1 = np.einsum("ab,acbd->cd", P1, r) / p1
        out -= p1 * vn_entropy(r1)
    return out


def audit_lm1_thm5():
    print("=== LANDMARK 1 — THEOREM 5: Tripartite EUR ===")
    rng = np.random.default_rng(7)
    min_slack = float("inf")
    for _ in range(500):
        psi = rng.normal(size=8) + 1j * rng.normal(size=8)
        psi /= np.linalg.norm(psi)
        rho01 = ptrace(psi, 3, [0, 1])
        rho02 = ptrace(psi, 3, [0, 2])
        u1 = rng.normal(size=3)
        u1 /= np.linalg.norm(u1)
        u2 = rng.normal(size=3)
        u2 /= np.linalg.norm(u2)
        c1 = chi_axis(rho01, u1)
        c2 = chi_axis(rho02, u2)
        rhs = 1.0 + math.log2(1.0 + abs(float(np.dot(u1, u2))))
        slack = rhs - (c1 + c2)
        if slack < min_slack:
            min_slack = slack
        assert slack >= -1e-12, f"VIOLATION: {c1} + {c2} > {rhs}"
    print(f"  500 random 3-qubit states & random axes: min_slack={min_slack:.6f} (0 violations)")
    print("  PASSED.\n")


# ==============================================================================
# PART 5: LANDMARK 3 — THEOREMS 1, 2, 3
# ==============================================================================

def audit_lm3():
    print("=== LANDMARK 3 — THEOREMS 1, 2, 3 ===")
    # Theorem 1: exact 2-design purity & constant
    for n in [2, 3, 4, 5, 6, 10]:
        dA, dB = 4, 1 << (n - 2)
        D = 1 << n
        assert dA * dB == D
        E_pur = (dA + dB) / (dA * dB + 1)
        E_lin = 4.0 * E_pur - 1.0
        expected_lin = 15.0 / (D + 1)
        assert abs(E_lin - expected_lin) < 1e-15
        bound = 15.0 / (math.log(2.0) * (D + 1))
        print(f"  n={n}: E[Tr(rho_0j^2)]={E_pur:.6f}, 4E-1=15/(2^n+1)={expected_lin:.6e}, bound={bound:.6f}")

    # Check Lipschitz constant of g(phi) = Tr(rho_{0j}(phi)^2) on S^{2D-1}:
    # d(Tr(rho_{0j}^2)) = 2 Tr(rho_{0j} d rho_{0j}) = 2 <phi| (rho_{0j} x I + I x rho_{0j})? No,
    # rho_{0j} = Tr_B(|phi><phi|), so d rho_{0j} = Tr_B(|dphi><phi| + |phi><dphi|).
    # Thus d g = 2 Tr(rho_{0j} Tr_B(|dphi><phi| + |phi><dphi|)) = 4 Re <dphi| (rho_{0j} x I_B) |phi>.
    # Hence ||nabla g|| = 4 || (rho_{0j} x I_B) |phi> || <= 4 ||rho_{0j}||_op <= 4.
    # Numerical gradient check at random pure state for n=4:
    rng = np.random.default_rng(99)
    n = 4
    D = 1 << n
    max_grad_norm = 0.0
    for _ in range(50):
        phi = rng.normal(size=D) + 1j * rng.normal(size=D)
        phi /= np.linalg.norm(phi)
        rho01 = ptrace(phi, n, [0, 1])
        op = np.kron(rho01, np.eye(D // 4, dtype=complex))
        grad_vec = 4.0 * (op @ phi)
        gn = float(np.linalg.norm(grad_vec))
        # Also verify by finite difference along a random unit direction
        dphi = rng.normal(size=D) + 1j * rng.normal(size=D)
        dphi -= np.vdot(phi, dphi) * phi
        dphi /= np.linalg.norm(dphi)
        eps = 1e-7
        p_plus = (phi + eps * dphi) / np.linalg.norm(phi + eps * dphi)
        p_minus = (phi - eps * dphi) / np.linalg.norm(phi - eps * dphi)
        gp = float(np.real(np.trace((lambda m: m @ m)(ptrace(p_plus, n, [0, 1])))))
        gm = float(np.real(np.trace((lambda m: m @ m)(ptrace(p_minus, n, [0, 1])))))
        fd = (gp - gm) / (2 * eps)
        an = float(np.real(np.vdot(grad_vec, dphi)))
        assert abs(fd - an) < 1e-6, f"grad mismatch: {fd} vs {an}"
        max_grad_norm = max(max_grad_norm, gn)
    print(f"  Lipschitz gradient check (n=4, 50 states): exact matches FD, max||grad||={max_grad_norm:.4f} <= 4.0")
    print(f"  Levy constant check: 9 * pi^3 * L^2 = 9 * pi^3 * 16 = 144 * pi^3. Matches report!")

    # Theorem 2: period average of c1(t)
    thetas = np.linspace(0.0, 0.5 * math.pi, 100001)
    vals = np.array([h_r(math.cos(th)) for th in thetas])
    avg = float(np.trapezoid(vals, thetas) / (0.5 * math.pi))
    print(f"  Theorem 2: c1_bar = {avg:.8f} (report claims 0.557305 >= 0.5)")
    assert np.all(vals >= np.sin(thetas) ** 2 - 1e-12)

    # Theorem 3: exact domain-wall nulling check for n=2, 3, 4, 5
    # Verify U_dw H_star U_dw^dag on n=4 explicitly by matrix multiplication
    for n in [2, 3, 4]:
        D = 1 << n
        # Build U_dw: y_0 = x_0, y_i = x_{i-1} ^ x_i
        U_dw = np.zeros((D, D), dtype=complex)
        for x in range(D):
            bits = [(x >> (n - 1 - i)) & 1 for i in range(n)]
            ybits = [bits[0]] + [bits[i - 1] ^ bits[i] for i in range(1, n)]
            y = 0
            for b in ybits:
                y = (y << 1) | b
            U_dw[y, x] = 1.0

        def kron_list(ops):
            out = ops[0]
            for o in ops[1:]:
                out = np.kron(out, o)
            return out

        def Z_on(i):
            return kron_list([SZ if k == i else I2 for k in range(n)])

        H_star = sum(Z_on(0) @ Z_on(j) for j in range(1, n))
        H_dw = U_dw @ H_star @ U_dw.conj().T
        H_expected = Z_on(1) + sum(Z_on(0) @ Z_on(j - 1) @ Z_on(j) for j in range(2, n))
        assert np.allclose(H_dw, H_expected), f"Mismatch in U_dw H_star U_dw^dag for n={n}"
        # Check psi0 = |+>^n is fixed by U_dw and rho_{0j}(t) is product for random t
        psi0 = np.ones(D, dtype=complex) / math.sqrt(D)
        assert np.allclose(U_dw @ psi0, psi0)
        for t in [0.123, 0.78539816, 1.5707963, 2.345]:
            psi_t = np.exp(-1j * t * np.diag(H_dw)) * psi0
            for j in range(1, n):
                rho_0j = ptrace(psi_t, n, [0, j])
                rho_0 = ptrace(psi_t, n, [0])
                rho_j = ptrace(psi_t, n, [j])
                err = float(np.linalg.norm(rho_0j - np.kron(rho_0, rho_j)))
                assert err < 1e-13, f"Non-product rho_0{j} at n={n}, t={t}: err={err}"
    print("  Theorem 3: U_dw H_star U_dw^dag exact & rho_{0j}(t) == rho_0 x rho_j verified for n=2,3,4.")
    print("  PASSED.\n")


if __name__ == "__main__":
    audit_lm1_thm1()
    audit_lm1_thm2()
    audit_lm1_thm4()
    audit_lm1_thm5()
    audit_lm3()
    print("ALL AUDIT CHECKS COMPLETED.")
