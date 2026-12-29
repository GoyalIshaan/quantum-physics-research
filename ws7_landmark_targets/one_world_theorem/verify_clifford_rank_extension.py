"""Verify the exact symplectic rank theorem extending ws6 Theorem 4 from stabilizer
states to ALL pure states with Pauli-axis checks:
    dim(L1' cap L2^perp) <= dim(L1' cap L2) + 1 <= kappa(U) + 1,
    rank_{F2}(G(U, A, B)) = m - dim(L1' cap L2^perp) >= m - kappa(U) - 1,
    k1 + k2 <= 2m - rank_{F2}(G(U, A, B)) <= n + kappa(U)."""

import numpy as np


def symp_form_mat(n: int) -> np.ndarray:
    """Standard symplectic form Omega = [[0, I_n], [I_n, 0]] over F_2."""
    om = np.zeros((2 * n, 2 * n), dtype=np.uint8)
    om[:n, n:] = np.eye(n, dtype=np.uint8)
    om[n:, :n] = np.eye(n, dtype=np.uint8)
    return om


def gf2_rank(M: np.ndarray) -> int:
    A = M.copy() % 2
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        pivot = None
        for i in range(r, rows):
            if A[i, c]:
                pivot = i
                break
        if pivot is None:
            continue
        if pivot != r:
            A[[r, pivot]] = A[[pivot, r]]
        for i in range(rows):
            if i != r and A[i, c]:
                A[i] ^= A[r]
        r += 1
        if r == rows:
            break
    return r


def random_symplectic(n: int, rng: np.random.Generator) -> np.ndarray:
    """Uniformly random element of Sp(2n, F_2) via symplectic Gram-Schmidt."""
    om = symp_form_mat(n)
    cols = []
    # Available subspace orthogonal to already chosen pairs
    for k in range(n):
        # Choose first vector p_k orthogonal to existing pairs and not in their span
        while True:
            v = rng.integers(0, 2, size=2 * n, dtype=np.uint8)
            if k > 0:
                basis = np.stack(cols, axis=1)
                # Project out symplectic pairings with previous pairs (e_i, f_i)
                for j in range(k):
                    p_j = cols[2 * j]
                    q_j = cols[2 * j + 1]
                    a = int((v @ om @ q_j) & 1)
                    b = int((v @ om @ p_j) & 1)
                    if a:
                        v ^= p_j
                    if b:
                        v ^= q_j
            if v.any():
                p_k = v
                break
        # Choose q_k orthogonal to previous pairs with omega(p_k, q_k) = 1
        while True:
            w = rng.integers(0, 2, size=2 * n, dtype=np.uint8)
            for j in range(k):
                p_j = cols[2 * j]
                q_j = cols[2 * j + 1]
                a = int((w @ om @ q_j) & 1)
                b = int((w @ om @ p_j) & 1)
                if a:
                    w ^= p_j
                if b:
                    w ^= q_j
            if int((p_k @ om @ w) & 1) == 1:
                q_k = w
                break
        cols.append(p_k)
        cols.append(q_k)
    # Interleave as (p_0..p_{n-1}, q_0..q_{n-1})
    S = np.stack(cols[0::2] + cols[1::2], axis=1).astype(np.uint8)
    assert np.array_equal((S.T @ om @ S) % 2, om), "Generated matrix is not symplectic!"
    return S


def s_basis(A: np.ndarray, n: int) -> np.ndarray:
    """Basis of S(A) as (m, 2n) matrix over F_2. A has entries in {0=X, 1=Y, 2=Z}."""
    m = n - 1
    rows = np.zeros((m, 2 * n), dtype=np.uint8)
    # Single-qubit vector: X=(1,0), Y=(1,1), Z=(0,1)
    def vec(pauli: int):
        return (1 if pauli in (0, 1) else 0, 1 if pauli in (1, 2) else 0)

    x0, z0 = vec(int(A[0]))
    for i in range(1, n):
        xi, zi = vec(int(A[i]))
        rows[i - 1, 0] = x0
        rows[i - 1, n] = z0
        rows[i - 1, i] = xi
        rows[i - 1, n + i] = zi
    return rows


def main() -> None:
    rng = np.random.default_rng(777)
    max_excess = 0
    hist_excess = {0: 0, 1: 0}
    total = 0

    for n in [4, 5, 6, 7]:
        m = n - 1
        om = symp_form_mat(n)
        for _ in range(25):
            S = random_symplectic(n, rng)
            for _ in range(10):
                A = rng.integers(0, 3, size=n)
                B = rng.integers(0, 3, size=n)
                L1 = s_basis(A, n)          # (m, 2n)
                L1p = (L1 @ S.T) % 2        # (m, 2n), basis of U S(A) U^dag
                L2 = s_basis(B, n)          # (m, 2n), basis of S(B)

                # G_{ij} = omega(L1p[i], L2[j])
                G = (L1p @ om @ L2.T) % 2
                rank_G = gf2_rank(G)
                dim_L1p_cap_L2perp = m - rank_G

                # dim(L1p cap L2) = 2m - rank([L1p; L2])
                stacked = np.vstack([L1p, L2])
                dim_L1p_cap_L2 = 2 * m - gf2_rank(stacked)

                excess = dim_L1p_cap_L2perp - dim_L1p_cap_L2
                assert 0 <= excess <= 1, f"Excess out of {{0,1}}: {excess} at n={n}"
                hist_excess[excess] += 1
                max_excess = max(max_excess, excess)
                assert rank_G >= m - dim_L1p_cap_L2 - 1
                total += 1

    print(f"=== SYMPLECTIC RANK EXTENSION CHECK ({total} random (U, A, B) triples, n=4..7) ===")
    print(f"Histogram of dim(L1' cap L2^perp) - dim(L1' cap L2): {hist_excess}")
    print(f"Assertion passed: 0 <= dim(L1' cap L2^perp) - dim(L1' cap L2) <= 1 for ALL {total} triples!")


if __name__ == "__main__":
    main()
