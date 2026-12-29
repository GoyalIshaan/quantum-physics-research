"""Exact symplectic characterization & search for Pauli-axis (m, m) states.

For any Clifford unitary U on n = m + 1 qubits (represented by its action on
single-qubit X_j, Z_j), determines whether there exist A, B in {X, Y, Z}^n
giving a Pauli-axis (stabilizer / local-Clifford) (m, m) state with H1, H2 > 0:
  - Type I:  U S(A) U^dag = S(B) (entire 2D GHZ subspace preserved, any H = h2(p)).
  - Type II: dim(S(A) cap U^dag S(B) U) = m - 1, H1 = H2 = 1 (unique stabilizer state).

Here Paulis mod phase are pairs of ints (x_mask, z_mask) with bit j for qubit j.
  I: (0,0), X: (1,0), Z: (0,1), Y: (1,1).
"""

from __future__ import annotations
import itertools
import numpy as np


# Single-qubit Pauli encoding in (x_bit, z_bit):
# 0 = I (0,0), 1 = X (1,0), 2 = Z (0,1), 3 = Y (1,1).
NAMES = {0: "I", 1: "X", 2: "Z", 3: "Y"}
# Map 1->X, 2->Z, 3->Y
NON_ID = (1, 2, 3)


def pauli_to_str(x: int, z: int, n: int) -> str:
    return "".join(NAMES[((x >> j) & 1) | (((z >> j) & 1) << 1)] for j in range(n))


def pauli_bit(x: int, z: int, j: int) -> int:
    return ((x >> j) & 1) | (((z >> j) & 1) << 1)


def symp_inner(x1: int, z1: int, x2: int, z2: int) -> int:
    return ((x1 & z2) ^ (z1 & x2)).bit_count() & 1


class Clifford:
    """Clifford unitary on n qubits represented by images of X_j, Z_j (mod phase)."""

    def __init__(self, n: int, img_x: list[tuple[int, int]], img_z: list[tuple[int, int]]):
        self.n = n
        self.img_x = img_x
        self.img_z = img_z
        # Verify symplectic preservation
        for i in range(n):
            assert symp_inner(*img_x[i], *img_z[i]) == 1
            for j in range(i + 1, n):
                assert symp_inner(*img_x[i], *img_x[j]) == 0
                assert symp_inner(*img_z[i], *img_z[j]) == 0
                assert symp_inner(*img_x[i], *img_z[j]) == 0
                assert symp_inner(*img_z[i], *img_x[j]) == 0
        # Compute inverse images (pullbacks U^dag P U) using symplectic transpose
        self.inv_x = []
        self.inv_z = []
        for k in range(n):
            # U^dag P U has X_j coeff = <U^dag P U, Z_j> = <P, U Z_j U^dag>
            # and Z_j coeff = <U^dag P U, X_j> = <P, U X_j U^dag>.
            px, pz = 1 << k, 0
            ix = iz = 0
            for j in range(n):
                ix |= symp_inner(px, pz, *img_z[j]) << j
                iz |= symp_inner(px, pz, *img_x[j]) << j
            self.inv_x.append((ix, iz))

            px, pz = 0, 1 << k
            ix = iz = 0
            for j in range(n):
                ix |= symp_inner(px, pz, *img_z[j]) << j
                iz |= symp_inner(px, pz, *img_x[j]) << j
            self.inv_z.append((ix, iz))

    def push(self, x: int, z: int) -> tuple[int, int]:
        ox = oz = 0
        for j in range(self.n):
            if (x >> j) & 1:
                ox ^= self.img_x[j][0]
                oz ^= self.img_x[j][1]
            if (z >> j) & 1:
                ox ^= self.img_z[j][0]
                oz ^= self.img_z[j][1]
        return ox, oz

    def pull(self, x: int, z: int) -> tuple[int, int]:
        ox = oz = 0
        for j in range(self.n):
            if (x >> j) & 1:
                ox ^= self.inv_x[j][0]
                oz ^= self.inv_x[j][1]
            if (z >> j) & 1:
                ox ^= self.inv_z[j][0]
                oz ^= self.inv_z[j][1]
        return ox, oz

    def push_single(self, j: int, p: int) -> tuple[int, int]:
        if p == 1:
            return self.img_x[j]
        if p == 2:
            return self.img_z[j]
        return (self.img_x[j][0] ^ self.img_z[j][0], self.img_x[j][1] ^ self.img_z[j][1])

    def pull_single(self, j: int, p: int) -> tuple[int, int]:
        if p == 1:
            return self.inv_x[j]
        if p == 2:
            return self.inv_z[j]
        return (self.inv_x[j][0] ^ self.inv_z[j][0], self.inv_x[j][1] ^ self.inv_z[j][1])


def clifford_from_binary_matrix(M: np.ndarray) -> Clifford:
    """U|x> = |Mx> over F_2."""
    n = M.shape[0]
    M = (M % 2).astype(int)
    # Invert M over F_2
    aug = np.hstack([M.copy(), np.eye(n, dtype=int)])
    for col in range(n):
        pivot = None
        for r in range(col, n):
            if aug[r, col] == 1:
                pivot = r
                break
        assert pivot is not None, "Matrix is singular over F_2"
        if pivot != col:
            aug[[col, pivot]] = aug[[pivot, col]]
        for r in range(n):
            if r != col and aug[r, col] == 1:
                aug[r] ^= aug[col]
    MinvT = aug[:, n:].T

    def vec_to_mask(v: np.ndarray) -> int:
        m = 0
        for i in range(n):
            if v[i] & 1:
                m |= 1 << i
        return m

    img_x = [(vec_to_mask(M[:, j]), 0) for j in range(n)]
    img_z = [(0, vec_to_mask(MinvT[:, j])) for j in range(n)]
    return Clifford(n, img_x, img_z)


def anchored_wall(n: int) -> Clifford:
    M = np.eye(n, dtype=int)
    for i in range(1, n):
        M[i, i - 1] = 1
    return clifford_from_binary_matrix(M)


def graph_state_cz(n: int, edges: list[tuple[int, int]]) -> Clifford:
    """Literal CZ graph unitary prod_{(i,j) in E} CZ_{ij}."""
    adj = [0] * n
    for i, j in edges:
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    img_x = [(1 << j, adj[j]) for j in range(n)]
    img_z = [(0, 1 << j) for j in range(n)]
    return Clifford(n, img_x, img_z)


def graph_state_vh(n: int, edges: list[tuple[int, int]]) -> Clifford:
    """V_G = U_G H^{otimes n}, mapping |x> to graph state basis U_G |x>_+."""
    adj = [0] * n
    for i, j in edges:
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    # V_G X_j V_G^dag = U_G Z_j U_G^dag = Z_j
    # V_G Z_j V_G^dag = U_G X_j U_G^dag = X_j Z_{N(j)}
    img_x = [(0, 1 << j) for j in range(n)]
    img_z = [(1 << j, adj[j]) for j in range(n)]
    return Clifford(n, img_x, img_z)


def check_basis_for_W(
    n: int, W_gens: list[tuple[int, int]], h_prime: tuple[int, int]
) -> list[tuple[int, ...]]:
    """Return all B in {1,2,3}^n such that W <= S(B) and h' anticommutes with all B_k."""
    B = [0] * n
    for wx, wz in W_gens:
        wt = (wx | wz).bit_count()
        if wt & 1:
            return []
        for k in range(n):
            p = pauli_bit(wx, wz, k)
            if p:
                if B[k] == 0:
                    B[k] = p
                elif B[k] != p:
                    return []
    # Check h' has full weight n and anticommutes with every non-zero B[k]
    hx, hz = h_prime
    if (hx | hz) != (1 << n) - 1:
        return []
    zero_cols = []
    for k in range(n):
        hp = pauli_bit(hx, hz, k)
        if B[k] == 0:
            zero_cols.append(k)
        elif B[k] == hp:
            return []
    if len(zero_cols) == 0:
        return [tuple(B)]
    if len(zero_cols) > 1:
        return []
    k = zero_cols[0]
    hp = pauli_bit(hx, hz, k)
    out = []
    for cand in NON_ID:
        if cand != hp:
            B2 = list(B)
            B2[k] = cand
            out.append(tuple(B2))
    return out


def check_dual_full_anti(U: Clifford, A: tuple[int, ...], B: tuple[int, ...]) -> bool:
    """Check whether U^dag S(B) U contains an element anticommuting with all A_j."""
    n = U.n
    # Pullback basis of S(B): B_0 B_j for j=1..n-1
    q0 = U.pull_single(0, B[0])
    basis = []
    for j in range(1, n):
        qj = U.pull_single(j, B[j])
        basis.append((q0[0] ^ qj[0], q0[1] ^ qj[1]))
    # Check if there exists linear combo of basis that on every qubit j is in {1,2,3} \ {A[j]}
    # Quick exact check: for each qubit j, define the linear functional f_j(p) = <p, A_j>.
    # Actually we need every qubit j to have <p, A_j> = 1!
    # That is a linear system over F_2: A_mat @ c = 1 (all ones)!
    m = n - 1
    rows = []
    for j in range(n):
        ajx = 1 << j if (A[j] & 1) else 0
        ajz = 1 << j if (A[j] & 2) else 0
        r = 0
        for i in range(m):
            if symp_inner(*basis[i], ajx, ajz):
                r |= 1 << i
        rows.append((r, 1))
    # Gaussian elimination on augmented matrix (rows, rhs) over F_2
    pivots: dict[int, tuple[int, int]] = {}
    for r, rhs in rows:
        while r:
            lsb = r & -r
            if lsb in pivots:
                pr, prhs = pivots[lsb]
                r ^= pr
                rhs ^= prhs
            else:
                pivots[lsb] = (r, rhs)
                break
        else:
            if rhs == 1:
                return False
    return True


def find_mm(U: Clifford, stop_at_first: bool = True) -> dict:
    """Find Type I and Type II Pauli-axis (m, m) witnesses for Clifford U."""
    n = U.n
    m = n - 1
    type1 = []
    type2 = []
    for A in itertools.product(NON_ID, repeat=n):
        p0 = U.push_single(0, A[0])
        gens = []
        for j in range(1, n):
            pj = U.push_single(j, A[j])
            gens.append((p0[0] ^ pj[0], p0[1] ^ pj[1]))
        # Check Type I: gens generate S(B) for some B
        B = [0] * n
        ok = True
        for px, pz in gens:
            if (px | pz).bit_count() & 1:
                ok = False
                break
            for k in range(n):
                p = pauli_bit(px, pz, k)
                if p:
                    if B[k] == 0:
                        B[k] = p
                    elif B[k] != p:
                        ok = False
                        break
            if not ok:
                break
        if ok and all(b != 0 for b in B):
            type1.append((A, tuple(B)))
            if stop_at_first:
                return {"type1": type1, "type2": type2}
            continue

        # Check Type II: iterate over hyperplanes W of span(gens)
        # Specified by nonzero alpha in {1..2^m-1} where W = {x : alpha . x = 0}
        for alpha in range(1, 1 << m):
            # Pick a pivot bit p where alpha has bit 1
            piv = (alpha & -alpha).bit_length() - 1
            W_gens = []
            for i in range(m):
                if i == piv:
                    continue
                if (alpha >> i) & 1:
                    W_gens.append((gens[i][0] ^ gens[piv][0], gens[i][1] ^ gens[piv][1]))
                else:
                    W_gens.append(gens[i])
            h_prime = gens[piv]
            for Bcand in check_basis_for_W(n, W_gens, h_prime):
                if check_dual_full_anti(U, A, Bcand):
                    type2.append((A, Bcand))
                    if stop_at_first:
                        return {"type1": type1, "type2": type2}
                    break
    return {"type1": type1, "type2": type2}


def main():
    print("=== Test 1: Anchored domain wall n = 3, 4, 5, 6 ===")
    for n in [3, 4, 5, 6]:
        res = find_mm(anchored_wall(n), stop_at_first=True)
        t1 = ["".join(NAMES[x] for x in a) + "->" + "".join(NAMES[x] for x in b) for a, b in res["type1"]]
        t2 = ["".join(NAMES[x] for x in a) + "->" + "".join(NAMES[x] for x in b) for a, b in res["type2"]]
        print(f"n={n}: Type I={t1}, Type II={t2}")

    print("\n=== Test 2: Graph-state unitaries V_G = U_G H^{otimes n} on standard graphs ===")
    graphs_n5 = {
        "P5 (path)": [(0, 1), (1, 2), (2, 3), (3, 4)],
        "C5 (cycle)": [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)],
        "S5 (star)": [(0, 1), (0, 2), (0, 3), (0, 4)],
        "K5 (complete)": [(i, j) for i in range(5) for j in range(i + 1, 5)],
        "K2,3 (bipartite)": [(i, j) for i in [0, 1] for j in [2, 3, 4]],
        "P5+chord(0,2)": [(0, 1), (1, 2), (2, 3), (3, 4), (0, 2)],
        "bull": [(0, 1), (1, 2), (2, 0), (0, 3), (1, 4)],
        "wheel-like": [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4)],
    }
    for name, edges in graphs_n5.items():
        res = find_mm(graph_state_vh(5, edges), stop_at_first=True)
        t1 = ["".join(NAMES[x] for x in a) + "->" + "".join(NAMES[x] for x in b) for a, b in res["type1"]]
        t2 = ["".join(NAMES[x] for x in a) + "->" + "".join(NAMES[x] for x in b) for a, b in res["type2"]]
        print(f"{name:18s}: Type I={t1}, Type II={t2}")


if __name__ == "__main__":
    main()
