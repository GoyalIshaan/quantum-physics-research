"""Compute the GHZ-check intersection number kappa(U) for Cliffords U.

kappa(U) = max_{A, B in {X, Y, Z}^n} dim(S(A) cap U^dag S(B) U).

Theorem: For every stabilizer state psi with H1, H2 > 0,
    R_0^(1)(psi) + R_0^(2)(psi) <= n + kappa(U) = m + 1 + kappa(U).

Wait: we can even compute the exact stabilizer maximum:
    M_stab(U) = max_{A, B, I, J} (|I|-1) + (|J|-1)
subject to S_1(A, I) and U^dag S_2(B, J) U commuting, and neither containing
A_0 or U^dag B_0 U (which would force H_1 = 0 or H_2 = 0).

To compute kappa(U) FAST for a fixed A:
We want max_B dim(U S(A) U^dag cap S(B)).
Note: for any Pauli p in U S(A) U^dag, let's check how to maximize over B!
Actually, for n <= 5, 3^n = 243, so iterating over both A and B (243^2 = 59049)
in numpy/bitmasks is doable — OR even faster, branch-and-bound on B!
"""

from __future__ import annotations
import itertools
import numpy as np
from explore_mm import (
    Clifford,
    anchored_wall,
    clifford_from_binary_matrix,
    pauli_bit,
    NAMES,
    NON_ID,
    symp_inner,
)
from sweep_mm import random_gl, random_clifford, compose_clifford, graph_state_cz, hadamard_all


def gf2_rank_masks(rows: list[int]) -> int:
    pivots = {}
    for r in rows:
        while r:
            lsb = r & -r
            if lsb in pivots:
                r ^= pivots[lsb]
            else:
                pivots[lsb] = r
                break
    return len(pivots)


def dim_intersection_SA_USB(U: Clifford, A: tuple[int, ...], B: tuple[int, ...]) -> int:
    """Compute dim(U S(A) U^dag cap S(B)) over F_2."""
    n = U.n
    # S(B) = { (x, z) : for each j, pauli_bit(x,z,j) in {0, B[j]} AND popcount(x|z) even }
    # For each generator p_i = U(A_0 A_i)U^dag (i=1..n-1), build constraint vector on c in F_2^{n-1}
    # representing sum c_i p_i in S(B):
    #   1. For each qubit j, let u_j, v_j be the two Paulis in {X,Z,Y}\{B[j]}... actually simpler:
    #      p_i at qubit j must be orthogonal (under symplectic or simply linear proj onto the 2D complement of {0, B[j]}).
    #      Specifically, in (x_j, z_j) in F_2^2, B[j] is a nonzero vector b_j;
    #      a vector (x, z) is in span(b_j) iff < (x,z), b_j > = 0 (since symplectic form is alternating!).
    #   2. Even weight: count of active qubits is even, i.e., for each p_i, wait:
    #      if all vectors satisfy <v_j, b_j> = 0, then v_j = t_j b_j, and weight mod 2 is sum_j t_j mod 2!
    #      Where t_j = 1 iff v_j != 0!
    m = n - 1
    p0 = U.push_single(0, A[0])
    gens = []
    for i in range(1, n):
        pi = U.push_single(i, A[i])
        gens.append((p0[0] ^ pi[0], p0[1] ^ pi[1]))

    # Linear constraints on c (m-bit mask):
    # (1) For each j in 0..n-1, <sum c_i p_{i,j}, B[j]> = 0
    constraint_rows = []
    for j in range(n):
        bjx = 1 << j if (B[j] & 1) else 0
        bjz = 1 << j if (B[j] & 2) else 0
        r = 0
        for i in range(m):
            if symp_inner(gens[i][0], gens[i][1], bjx, bjz):
                r |= 1 << i
        if r:
            constraint_rows.append(r)

    # (2) Parity constraint: sum_j t_j = 0 mod 2, where t_j(p) = 1 iff (x_j, z_j) != 0.
    # On the subspace where (x_j, z_j) in {0, b_j}, t_j IS linear!
    # Specifically, pick any d_j in {1,2,3}\{B[j]}, then t_j = <(x_j, z_j), d_j>!
    parity_r = 0
    for i in range(m):
        # Compute parity of sum_j <p_{i,j}, d_j> over all j
        par = 0
        for j in range(n):
            bj = B[j]
            dj = 2 if bj == 1 else 1  # if B=X use Z, else use X (always != bj)
            djx = 1 << j if (dj & 1) else 0
            djz = 1 << j if (dj & 2) else 0
            par ^= symp_inner(gens[i][0], gens[i][1], djx, djz)
        if par:
            parity_r |= 1 << i
    if parity_r:
        constraint_rows.append(parity_r)

    return m - gf2_rank_masks(constraint_rows)


def compute_kappa_and_best(U: Clifford) -> tuple[int, list[tuple[tuple[int, ...], tuple[int, ...]]]]:
    """Exact kappa(U) = max_{A, B} dim(U S(A) U^dag cap S(B))."""
    n = U.n
    best = -1
    pairs = []
    # Precompute images of A_j for each (j, p)
    all_B = list(itertools.product(NON_ID, repeat=n))
    for A in itertools.product(NON_ID, repeat=n):
        p0 = U.push_single(0, A[0])
        gens = []
        for i in range(1, n):
            pi = U.push_single(i, A[i])
            gens.append((p0[0] ^ pi[0], p0[1] ^ pi[1]))
        m = n - 1
        # Precompute for each (j, bj) the constraint row and parity contribution
        c_row = {}
        p_row = {}
        for j in range(n):
            for bj in NON_ID:
                bjx = 1 << j if (bj & 1) else 0
                bjz = 1 << j if (bj & 2) else 0
                dj = 2 if bj == 1 else 1
                djx = 1 << j if (dj & 1) else 0
                djz = 1 << j if (dj & 2) else 0
                r = 0
                pr = 0
                for i in range(m):
                    gx, gz = gens[i]
                    if symp_inner(gx, gz, bjx, bjz):
                        r |= 1 << i
                    if symp_inner(gx, gz, djx, djz):
                        pr |= 1 << i
                c_row[(j, bj)] = r
                p_row[(j, bj)] = pr

        # Fast branch-and-bound: maintain current pivot basis as we pick B[0]..B[n-1]
        def dfs(j: int, pivots: dict[int, int], par_r: int, cur_B: list[int]):
            nonlocal best, pairs
            rem_dim = m - len(pivots)
            if rem_dim < best:
                return
            if j == n:
                r = par_r
                while r:
                    lsb = r & -r
                    if lsb in pivots:
                        r ^= pivots[lsb]
                    else:
                        rem_dim -= 1
                        break
                if rem_dim > best:
                    best = rem_dim
                    pairs = [(A, tuple(cur_B))]
                elif rem_dim == best and len(pairs) < 5:
                    pairs.append((A, tuple(cur_B)))
                return
            for bj in NON_ID:
                r = c_row[(j, bj)]
                # Reduce r against pivots
                new_piv = None
                rr = r
                while rr:
                    lsb = rr & -rr
                    if lsb in pivots:
                        rr ^= pivots[lsb]
                    else:
                        new_piv = (lsb, rr)
                        break
                if new_piv is not None:
                    if rem_dim - 1 < best:
                        continue
                    pivots2 = dict(pivots)
                    pivots2[new_piv[0]] = new_piv[1]
                    dfs(j + 1, pivots2, par_r ^ p_row[(j, bj)], cur_B + [bj])
                else:
                    dfs(j + 1, pivots, par_r ^ p_row[(j, bj)], cur_B + [bj])

        dfs(0, {}, 0, [])
    return best, pairs


def main():
    print("=== 1. Anchored domain wall kappa(U) ===")
    for n in [3, 4, 5, 6]:
        m = n - 1
        k, pairs = compute_kappa_and_best(anchored_wall(n))
        a, b = pairs[0]
        sa = "".join(NAMES[x] for x in a)
        sb = "".join(NAMES[x] for x in b)
        M_wall = (3 * m) // 2 + 1
        print(f"n={n} (m={m}): kappa={k}, n+kappa={n+k}, Paper4 M(m)={M_wall}, ex: {sa}->{sb}")

    rng = np.random.default_rng(123)
    print("\n=== 2. Random M in GL(5, F_2) kappa(U) ===")
    hist = {}
    for _ in range(30):
        M = random_gl(5, rng)
        k, _ = compute_kappa_and_best(clifford_from_binary_matrix(M))
        hist[k] = hist.get(k, 0) + 1
    print("n=5 (30 random GL): kappa histogram =", dict(sorted(hist.items())))

    print("\n=== 3. Random Cliffords C_5 kappa(U) ===")
    hist = {}
    for _ in range(20):
        U = random_clifford(5, rng, depth=40)
        k, _ = compute_kappa_and_best(U)
        hist[k] = hist.get(k, 0) + 1
    print("n=5 (20 random Clifford): kappa histogram =", dict(sorted(hist.items())))

    print("\n=== 4. Random 2-layer CZ-H-CZ on n=5 kappa(U) ===")
    hist = {}
    for _ in range(20):
        A1 = np.triu(rng.integers(0, 2, size=(5, 5)), 1)
        A1 = A1 + A1.T
        A2 = np.triu(rng.integers(0, 2, size=(5, 5)), 1)
        A2 = A2 + A2.T
        U = compose_clifford(graph_state_cz(5, A2), compose_clifford(hadamard_all(5), graph_state_cz(5, A1)))
        k, _ = compute_kappa_and_best(U)
        hist[k] = hist.get(k, 0) + 1
    print("n=5 (20 random 2-layer CZ-H-CZ): kappa histogram =", dict(sorted(hist.items())))


if __name__ == "__main__":
    main()
