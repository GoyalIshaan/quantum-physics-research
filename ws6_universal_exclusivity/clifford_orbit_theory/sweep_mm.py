"""Sweep binary linear maps M in GL(n, F_2), 2-layer graph circuits, and random Cliffords."""

from __future__ import annotations
import numpy as np
from explore_mm import (
    Clifford,
    clifford_from_binary_matrix,
    find_mm,
    NAMES,
    symp_inner,
)


def gf2_rank(A: np.ndarray) -> int:
    A = (A % 2).copy()
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c] == 1:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        for i in range(rows):
            if i != r and A[i, c] == 1:
                A[i] ^= A[r]
        r += 1
    return r


def random_gl(n: int, rng: np.random.Generator) -> np.ndarray:
    while True:
        M = rng.integers(0, 2, size=(n, n))
        if gf2_rank(M) == n:
            return M


def compose_clifford(U2: Clifford, U1: Clifford) -> Clifford:
    """Return U2 U1."""
    assert U1.n == U2.n
    img_x = [U2.push(*p) for p in U1.img_x]
    img_z = [U2.push(*p) for p in U1.img_z]
    return Clifford(U1.n, img_x, img_z)


def graph_state_cz(n: int, adj_mat: np.ndarray) -> Clifford:
    img_x = []
    img_z = []
    for j in range(n):
        zmask = 0
        for k in range(n):
            if adj_mat[j, k] & 1:
                zmask |= 1 << k
        img_x.append((1 << j, zmask))
        img_z.append((0, 1 << j))
    return Clifford(n, img_x, img_z)


def hadamard_all(n: int) -> Clifford:
    return Clifford(n, [(0, 1 << j) for j in range(n)], [(1 << j, 0) for j in range(n)])


def random_clifford(n: int, rng: np.random.Generator, depth: int = 30) -> Clifford:
    """Generate a random Clifford by applying random H, S, CNOT gates."""
    img_x = [(1 << j, 0) for j in range(n)]
    img_z = [(0, 1 << j) for j in range(n)]

    def apply_h(q: int):
        bit = 1 << q
        for arr in (img_x, img_z):
            for i in range(n):
                x, z = arr[i]
                xb, zb = (x >> q) & 1, (z >> q) & 1
                if xb != zb:
                    arr[i] = (x ^ bit, z ^ bit)

    def apply_s(q: int):
        bit = 1 << q
        for arr in (img_x, img_z):
            for i in range(n):
                x, z = arr[i]
                if (x >> q) & 1:
                    arr[i] = (x, z ^ bit)

    def apply_cnot(c: int, t: int):
        bc, bt = 1 << c, 1 << t
        for arr in (img_x, img_z):
            for i in range(n):
                x, z = arr[i]
                if (x >> c) & 1:
                    x ^= bt
                if (z >> t) & 1:
                    z ^= bc
                arr[i] = (x, z)

    for _ in range(depth):
        g = rng.integers(0, 3)
        if g == 0:
            apply_h(int(rng.integers(0, n)))
        elif g == 1:
            apply_s(int(rng.integers(0, n)))
        else:
            c = int(rng.integers(0, n))
            t = int(rng.integers(0, n - 1))
            if t >= c:
                t += 1
            apply_cnot(c, t)
    return Clifford(n, img_x, img_z)


def main():
    rng = np.random.default_rng(42)

    print("=== 1. Sweep random M in GL(n, F_2) ===")
    for n in [3, 4, 5]:
        n_trials = 60 if n == 5 else 100
        t1_cnt = t2_only_cnt = none_cnt = 0
        none_examples = []
        t1_examples = []
        for _ in range(n_trials):
            M = random_gl(n, rng)
            U = clifford_from_binary_matrix(M)
            res = find_mm(U, stop_at_first=True)
            if res["type1"]:
                t1_cnt += 1
                if len(t1_examples) < 2:
                    t1_examples.append((M, res["type1"][0]))
            elif res["type2"]:
                t2_only_cnt += 1
            else:
                none_cnt += 1
                if len(none_examples) < 2:
                    none_examples.append(M)
        print(f"n={n} ({n_trials} random GL): TypeI={t1_cnt}, TypeII_only={t2_only_cnt}, NONE={none_cnt}")

    print("\n=== 2. Specific GL(n, F_2) families (n=5, 6) ===")
    for n in [5, 6]:
        # (a) Anchored domain wall (lower bidiagonal)
        M_wall = np.eye(n, dtype=int)
        for i in range(1, n):
            M_wall[i, i - 1] = 1
        # (b) Fan-out from sender 0 (GHZ encoder): x0 -> x0, x_i -> x_i + x_0
        M_fan = np.eye(n, dtype=int)
        for i in range(1, n):
            M_fan[i, 0] = 1
        # (c) Upper triangular all-ones (prefix parity reverse)
        M_tri = np.triu(np.ones((n, n), dtype=int))
        # (d) Lower triangular all-ones (prefix parity)
        M_ltri = np.tril(np.ones((n, n), dtype=int))
        # (e) Star with center 1 (not 0)
        M_star1 = np.eye(n, dtype=int)
        for i in range(n):
            if i != 1:
                M_star1[i, 1] = 1
        # (f) Ring CNOT: y_i = x_i + x_{i-1 mod n} (only invertible for odd n? Wait det=0 over F2!)
        # Instead: circulant with 3 ones if invertible, or anchored wall + wrap on last
        # (g) Disjoint CNOTs (0->1), (2->3), ...
        M_disj = np.eye(n, dtype=int)
        for i in range(0, n - 1, 2):
            M_disj[i + 1, i] = 1
        # (h) Dense matrix: all ones minus identity (invertible iff n even!)
        # (i) Domain wall reversed (upper bidiagonal)
        M_uwall = np.eye(n, dtype=int)
        for i in range(n - 1):
            M_uwall[i, i + 1] = 1

        fams = [
            ("anchored_wall", M_wall),
            ("upper_wall", M_uwall),
            ("fan_out_0", M_fan),
            ("fan_out_1", M_star1),
            ("lower_tri_1s", M_ltri),
            ("upper_tri_1s", M_tri),
            ("disjoint_cnots", M_disj),
        ]
        if n % 2 == 0:
            M_comp = np.ones((n, n), dtype=int) - np.eye(n, dtype=int)
            fams.append(("all1_minus_I", M_comp))
        print(f"-- n={n} --")
        for name, M in fams:
            res = find_mm(clifford_from_binary_matrix(M), stop_at_first=True)
            tag = "TypeI" if res["type1"] else ("TypeII" if res["type2"] else "NONE")
            ex = ""
            if res["type1"]:
                a, b = res["type1"][0]
                ex = "".join(NAMES[x] for x in a) + "->" + "".join(NAMES[x] for x in b)
            elif res["type2"]:
                a, b = res["type2"][0]
                ex = "".join(NAMES[x] for x in a) + "->" + "".join(NAMES[x] for x in b)
            print(f"  {name:16s}: {tag:6s} {ex}")

    print("\n=== 3. Sweep 2-layer graph circuits U_{G2} H^{otimes n} U_{G1} ===")
    for n in [3, 4, 5]:
        n_trials = 30
        t1_cnt = t2_only_cnt = none_cnt = 0
        for _ in range(n_trials):
            A1 = np.triu(rng.integers(0, 2, size=(n, n)), 1)
            A1 = A1 + A1.T
            A2 = np.triu(rng.integers(0, 2, size=(n, n)), 1)
            A2 = A2 + A2.T
            U = compose_clifford(graph_state_cz(n, A2), compose_clifford(hadamard_all(n), graph_state_cz(n, A1)))
            res = find_mm(U, stop_at_first=True)
            if res["type1"]:
                t1_cnt += 1
            elif res["type2"]:
                t2_only_cnt += 1
            else:
                none_cnt += 1
        print(f"n={n} ({n_trials} 2-layer CZ-H-CZ): TypeI={t1_cnt}, TypeII_only={t2_only_cnt}, NONE={none_cnt}")

    print("\n=== 4. Sweep random Cliffords C_n ===")
    for n in [3, 4, 5]:
        n_trials = 30
        t1_cnt = t2_only_cnt = none_cnt = 0
        for _ in range(n_trials):
            U = random_clifford(n, rng, depth=40)
            res = find_mm(U, stop_at_first=True)
            if res["type1"]:
                t1_cnt += 1
            elif res["type2"]:
                t2_only_cnt += 1
            else:
                none_cnt += 1
        print(f"n={n} ({n_trials} random Clifford): TypeI={t1_cnt}, TypeII_only={t2_only_cnt}, NONE={none_cnt}")


if __name__ == "__main__":
    main()
