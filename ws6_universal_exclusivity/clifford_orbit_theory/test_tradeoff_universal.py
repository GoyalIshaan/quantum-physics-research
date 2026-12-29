"""Compute exact stabilizer tradeoff max M_stab(U) = max_{H1,H2>0} (R_0^(1) + R_0^(2))
for Pauli-axis (stabilizer) states under arbitrary Cliffords U.

Also compares against the anchored domain wall formula M(m) = floor(3m/2) + 1
and the intersection bound n + kappa(U).
"""

from __future__ import annotations
import itertools
import numpy as np
from explore_mm import (
    Clifford,
    anchored_wall,
    clifford_from_binary_matrix,
    NAMES,
    NON_ID,
    symp_inner,
)
from sweep_mm import random_gl, random_clifford, compose_clifford, graph_state_cz, hadamard_all


def in_span(vec: tuple[int, int], basis: list[tuple[int, int]]) -> bool:
    """Test whether Pauli (x, z) is in the F_2-span of basis."""
    def pack(p: tuple[int, int]) -> int:
        return p[0] | (p[1] << 16)

    pivots: dict[int, int] = {}
    for b in basis:
        r = pack(b)
        while r:
            lsb = r & -r
            if lsb in pivots:
                r ^= pivots[lsb]
            else:
                pivots[lsb] = r
                break
    r = pack(vec)
    while r:
        lsb = r & -r
        if lsb in pivots:
            r ^= pivots[lsb]
        else:
            return False
    return True


def exact_M_stab(U: Clifford, min_k: int = 2) -> tuple[int, tuple]:
    """Compute exact max (k1 + k2) over Pauli-axis states with k1, k2 >= min_k and H1, H2 > 0.

    Note: for any valid (A, B, E1, E2) with E1, E2 subset {1..m}, |E1|=k1, |E2|=k2:
      1. For all i in E1, j in E2: <U(A_0 A_i) U^dag, B_0 B_j> = 0 (commutation).
      2. A_0 not in S_1(A, E1) + U^dag S_2(B, E2) U  (so H_1 = 1 > 0).
      3. U^dag B_0 U not in S_1(A, E1) + U^dag S_2(B, E2) U  (so H_2 = 1 > 0).
    (Wait: if H_1 = 1 and H_2 = 1, the joint +1 eigenspace of K = S_1 + U^dag S_2 U
    is nonempty of dim 2^{n - dim K} >= 1, and there always exists a stabilizer state
    in it with H_1 = H_2 = 1 because A_0, U^dag B_0 U are not in K!
    Wait — double check: could A_0 not be in K, yet every element of the eigenspace
    have H_1 = 0? No! Because K is a Pauli subgroup not containing A_0; in fact,
    if A_0 commutes with K and A_0 not in K, we can add A_0 to K, or add a Pauli
    anticommuting with A_0 to get H_1 = 1! Even better: pick a maximal abelian
    extension of K containing a Pauli anticommuting with A_0 and a Pauli
    anticommuting with U^dag B_0 U — wait, since K does not contain A_0,
    either some element of K anticommutes with A_0 (then EVERY state in the
    eigenspace has <A_0> = 0, so H_1 = 1!), or A_0 commutes with all of K
    (then A_0 is a logical operator on the codespace of K, so we can stabilize
    X_L to set <A_0> = 0!). Wait: what if both A_0 and B_0' commute with K and
    A_0 == B_0' mod K? Then stabilizing a logical X_L anticommuting with A_0
    ALSO anticommutes with B_0', giving <A_0> = <B_0'> = 0 simultaneously!
    What if A_0 and B_0' anticommute? Then stabilizing a logical Y_L = i A_0 B_0'
    anticommutes with BOTH A_0 and B_0', giving <A_0> = <B_0'> = 0 simultaneously!
    So A_0 not in K AND U^dag B_0 U not in K is EXACTLY necessary AND sufficient
    for existence of a stabilizer state with H_1 = H_2 = 1!)
    """
    n = U.n
    m = n - 1
    assert n <= 16
    best = 0
    best_info = ()

    # Precompute images of A_j and pullbacks of B_j
    push_s = {(j, p): U.push_single(j, p) for j in range(n) for p in NON_ID}
    pull_s = {(j, p): U.pull_single(j, p) for j in range(n) for p in NON_ID}

    def max_indep_with_H(A: tuple[int, ...], B: tuple[int, ...]):
        nonlocal best, best_info
        a0 = (1 << 0 if (A[0] & 1) else 0, 1 << 0 if (A[0] & 2) else 0)
        b0 = pull_s[(0, B[0])]
        ua0 = push_s[(0, A[0])]

        s1_gens = []
        s1_push = []
        for i in range(1, n):
            ai = (1 << i if (A[i] & 1) else 0, 1 << i if (A[i] & 2) else 0)
            s1_gens.append((a0[0] ^ ai[0], a0[1] ^ ai[1]))
            ui = push_s[(i, A[i])]
            s1_push.append((ua0[0] ^ ui[0], ua0[1] ^ ui[1]))

        s2_pull = []
        for j in range(1, n):
            uj = pull_s[(j, B[j])]
            s2_pull.append((b0[0] ^ uj[0], b0[1] ^ uj[1]))

        # Build anticommutation bitmasks: compat[i] = mask of j in 0..m-1 commuting with s1[i]
        compat = [0] * m
        for i in range(m):
            cm = 0
            for j in range(m):
                if symp_inner(*s1_gens[i], *s2_pull[j]) == 0:
                    cm |= 1 << j
            compat[i] = cm

        # Quick upper bound via greedy matching? Skip if total possible <= best
        # Enumerate E1 subsets (represented as mask e1) of size >= min_k
        for e1 in range(1, 1 << m):
            k1 = e1.bit_count()
            if k1 < min_k:
                continue
            # Intersection of compat[i] for i in e1
            e2_max = (1 << m) - 1
            tmp = e1
            while tmp:
                lsb = tmp & -tmp
                i = lsb.bit_length() - 1
                e2_max &= compat[i]
                tmp ^= lsb
            k2_max = e2_max.bit_count()
            if k2_max < min_k or k1 + k2_max <= best:
                continue

            # Check if full (e1, e2_max) satisfies H1, H2 > 0
            g1 = [s1_gens[i] for i in range(m) if (e1 >> i) & 1]
            g2 = [s2_pull[j] for j in range(m) if (e2_max >> j) & 1]
            if not in_span(a0, g1 + g2) and not in_span(b0, g1 + g2):
                best = k1 + k2_max
                best_info = (
                    "".join(NAMES[x] for x in A),
                    "".join(NAMES[x] for x in B),
                    [i + 1 for i in range(m) if (e1 >> i) & 1],
                    [j + 1 for j in range(m) if (e2_max >> j) & 1],
                    k1,
                    k2_max,
                )
                continue

            # Otherwise, need a proper subset e2 of e2_max of size > best - k1 and >= min_k
            # DFS over subsets of e2_max in decreasing size order (or just iterate)
            e2_bits = [j for j in range(m) if (e2_max >> j) & 1]
            # Try removing r = 1, 2, ... elements while k2_max - r > best - k1
            max_r = min(k2_max - min_k, k1 + k2_max - best - 1)
            for r in range(1, max_r + 1):
                found = False
                for drop in itertools.combinations(e2_bits, r):
                    drop_mask = 0
                    for d in drop:
                        drop_mask |= 1 << d
                    e2 = e2_max ^ drop_mask
                    g2s = [s2_pull[j] for j in range(m) if (e2 >> j) & 1]
                    if not in_span(a0, g1 + g2s) and not in_span(b0, g1 + g2s):
                        k2 = k2_max - r
                        best = k1 + k2
                        best_info = (
                            "".join(NAMES[x] for x in A),
                            "".join(NAMES[x] for x in B),
                            [i + 1 for i in range(m) if (e1 >> i) & 1],
                            [j + 1 for j in range(m) if (e2 >> j) & 1],
                            k1,
                            k2,
                        )
                        found = True
                        break
                if found:
                    break

    for A in itertools.product(NON_ID, repeat=n):
        for B in itertools.product(NON_ID, repeat=n):
            max_indep_with_H(A, B)
            if best == 2 * m:
                return best, best_info
    return best, best_info


def main():
    print("=== 1. Anchored domain wall exact M_stab(U) ===")
    for n in [3, 4, 5]:
        m = n - 1
        val, info = exact_M_stab(anchored_wall(n))
        M_wall = (3 * m) // 2 + 1
        print(f"n={n} (m={m}): M_stab={val}, Paper4={M_wall}, info={info}")

    rng = np.random.default_rng(7)
    print("\n=== 2. Random M in GL(4, F_2) and GL(5, F_2) ===")
    for n, trials in [(4, 15), (5, 8)]:
        hist = {}
        for _ in range(trials):
            M = random_gl(n, rng)
            val, _ = exact_M_stab(clifford_from_binary_matrix(M))
            hist[val] = hist.get(val, 0) + 1
        print(f"n={n} ({trials} random GL): M_stab hist = {dict(sorted(hist.items()))}")

    print("\n=== 3. Random Cliffords C_5 ===")
    hist = {}
    for _ in range(8):
        U = random_clifford(5, rng, depth=40)
        val, _ = exact_M_stab(U)
        hist[val] = hist.get(val, 0) + 1
    print(f"n=5 (8 random Clifford): M_stab hist = {dict(sorted(hist.items()))}")

    print("\n=== 4. Random 2-layer CZ-H-CZ on n=5 ===")
    hist = {}
    for _ in range(8):
        A1 = np.triu(rng.integers(0, 2, size=(5, 5)), 1)
        A1 = A1 + A1.T
        A2 = np.triu(rng.integers(0, 2, size=(5, 5)), 1)
        A2 = A2 + A2.T
        U = compose_clifford(graph_state_cz(5, A2), compose_clifford(hadamard_all(5), graph_state_cz(5, A1)))
        val, _ = exact_M_stab(U)
        hist[val] = hist.get(val, 0) + 1
    print(f"n=5 (8 random 2-layer CZ-H-CZ): M_stab hist = {dict(sorted(hist.items()))}")


if __name__ == "__main__":
    main()
