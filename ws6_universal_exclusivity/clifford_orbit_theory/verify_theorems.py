"""Verify all proved theorems with explicit assertions."""

from __future__ import annotations
import numpy as np
from explore_mm import (
    Clifford,
    anchored_wall,
    clifford_from_binary_matrix,
    find_mm,
    graph_state_cz,
    graph_state_vh,
    symp_inner,
    NON_ID,
)
from sweep_mm import gf2_rank, random_clifford, random_gl
from check_kappa import gf2_rank_masks, dim_intersection_SA_USB


def verify_gl_parity_theorem():
    """Verify: U_M S(X^n) U_M^dag = S(X^n) <=> M^T 1 = 1 (all column weights odd);
               U_M S(Z^n) U_M^dag = S(Z^n) <=> M 1 = 1 (all row weights odd)."""
    rng = np.random.default_rng(101)
    for n in [3, 4, 5, 6]:
        for _ in range(50):
            M = random_gl(n, rng)
            U = clifford_from_binary_matrix(M)
            ones = np.ones(n, dtype=int)
            col_odd = bool(np.all((M.T @ ones) % 2 == 1))
            row_odd = bool(np.all((M @ ones) % 2 == 1))

            X_all = (1,) * n
            Z_all = (2,) * n
            dx = dim_intersection_SA_USB(U, X_all, X_all)
            dz = dim_intersection_SA_USB(U, Z_all, Z_all)
            assert (dx == n - 1) == col_odd, f"X mismatch: dx={dx}, col_odd={col_odd}"
            assert (dz == n - 1) == row_odd, f"Z mismatch: dz={dz}, row_odd={row_odd}"
    print("[PASS] GL(n, F_2) odd-column/row-weight Type I theorem (200 trials, n=3..6)")


def verify_fanout_and_complement():
    """Verify fan_out_0 has (m, m) for all n=3..7, and J-I has Type I for even n=4,6,8."""
    for n in [3, 4, 5, 6, 7]:
        M_fan = np.eye(n, dtype=int)
        M_fan[1:, 0] = 1
        U = clifford_from_binary_matrix(M_fan)
        # Analytical witness: odd n -> Type I (X^n -> X^n), even n -> Type II (XZ^{n-1} -> XZ^{n-1})
        if n % 2 == 1:
            dx = dim_intersection_SA_USB(U, (1,) * n, (1,) * n)
            assert dx == n - 1, f"fan_out_0 odd n={n} failed Type I"
        else:
            A = (1,) + (2,) * (n - 1)
            dx = dim_intersection_SA_USB(U, A, A)
            assert dx == n - 2, f"fan_out_0 even n={n} failed dim=m-1"
            # Check X_0 Z_1 pushes to full-weight anticommuting with A, and pulls back similarly
            p0 = U.push_single(0, 1)
            p1 = U.push_single(1, 2)
            hx, hz = p0[0] ^ p1[0], p0[1] ^ p1[1]
            for j in range(n):
                ajx = 1 << j if (A[j] & 1) else 0
                ajz = 1 << j if (A[j] & 2) else 0
                assert symp_inner(hx, hz, ajx, ajz) == 1
            q0 = U.pull_single(0, 1)
            q1 = U.pull_single(1, 2)
            gx, gz = q0[0] ^ q1[0], q0[1] ^ q1[1]
            for j in range(n):
                ajx = 1 << j if (A[j] & 1) else 0
                ajz = 1 << j if (A[j] & 2) else 0
                assert symp_inner(gx, gz, ajx, ajz) == 1
    for n in [4, 6, 8]:
        M_comp = np.ones((n, n), dtype=int) - np.eye(n, dtype=int)
        U = clifford_from_binary_matrix(M_comp)
        dx = dim_intersection_SA_USB(U, (1,) * n, (1,) * n)
        assert dx == n - 1
    print("[PASS] fan_out_0 (n=3..7) and J-I complement (n=4,6,8) exact witnesses")


def verify_graph_state_universal():
    """Verify every random graph G on n=5,6,7 has Type I for U_G and V_G = U_G H^{otimes n}."""
    rng = np.random.default_rng(202)
    for n in [5, 6, 7]:
        for _ in range(25):
            edges = []
            for i in range(n):
                for j in range(i + 1, n):
                    if rng.random() < 0.5:
                        edges.append((i, j))
            UG = graph_state_cz(n, edges)
            VG = graph_state_vh(n, edges)
            assert dim_intersection_SA_USB(UG, (2,) * n, (2,) * n) == n - 1
            assert dim_intersection_SA_USB(VG, (1,) * n, (2,) * n) == n - 1
    print("[PASS] Universal Type I for U_G and V_G = U_G H^{otimes n} (75 random graphs, n=5..7)")


def verify_n4_universality_probe():
    """Test whether any random Clifford on n=4 lacks a Pauli-axis (3,3) witness."""
    rng = np.random.default_rng(303)
    none_gl = 0
    for _ in range(200):
        U = clifford_from_binary_matrix(random_gl(4, rng))
        res = find_mm(U, stop_at_first=True)
        if not res["type1"] and not res["type2"]:
            none_gl += 1
    none_cl = 0
    for _ in range(200):
        U = random_clifford(4, rng, depth=40)
        res = find_mm(U, stop_at_first=True)
        if not res["type1"] and not res["type2"]:
            none_cl += 1
    print(f"[NUMERICAL] n=4 probe: NONE in 200 random GL = {none_gl}, NONE in 200 random Clifford = {none_cl}")


def verify_bipartite_rank_bound():
    """Check k1 + k2 <= 2m - rank_{F_2}(G(U, A, B)) on random Cliffords (n=5)."""
    rng = np.random.default_rng(404)
    for _ in range(20):
        n = 5
        m = n - 1
        U = random_clifford(n, rng, depth=30)
        A = tuple(int(x) for x in rng.choice(NON_ID, size=n))
        B = tuple(int(x) for x in rng.choice(NON_ID, size=n))
        # Build G_{ij} = <U(A_0 A_i) U^dag, B_0 B_j>
        p0 = U.push_single(0, A[0])
        q0 = (1 << 0 if (B[0] & 1) else 0, 1 << 0 if (B[0] & 2) else 0)
        G_rows = []
        for i in range(1, n):
            pi = U.push_single(i, A[i])
            ui = (p0[0] ^ pi[0], p0[1] ^ pi[1])
            row = 0
            for j in range(1, n):
                qj = (1 << j if (B[j] & 1) else 0, 1 << j if (B[j] & 2) else 0)
                bj = (q0[0] ^ qj[0], q0[1] ^ qj[1])
                if symp_inner(*ui, *bj):
                    row |= 1 << (j - 1)
            G_rows.append(row)
        rk = gf2_rank_masks(G_rows)
        # Find actual max independent set (k1 + k2) in G
        best = 0
        for e1 in range(1 << m):
            k1 = e1.bit_count()
            zero_cols = (1 << m) - 1
            for i in range(m):
                if (e1 >> i) & 1:
                    zero_cols &= ~G_rows[i]
            k2 = zero_cols.bit_count()
            if k1 + k2 > best:
                best = k1 + k2
        assert best <= 2 * m - rk, f"Rank bound violated: {best} > {2*m - rk}"
    print("[PASS] Bipartite anticommutation rank bound k1+k2 <= 2m - rank_F2(G) (20 trials, n=5)")


if __name__ == "__main__":
    verify_gl_parity_theorem()
    verify_fanout_and_complement()
    verify_graph_state_universal()
    verify_bipartite_rank_bound()
    verify_n4_universality_probe()
