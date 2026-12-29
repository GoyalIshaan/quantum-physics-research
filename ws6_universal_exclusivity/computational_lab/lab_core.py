"""Core library for Universal Factorization Exclusivity computational lab.

Provides:
- Fast symplectic (GF(2)) Clifford representation & exact Pauli-check (R0^(1), R0^(2)) solver.
- Unitary matrix builders for 10+ factorization-change families.
- Exact/high-precision continuous Holevo quantity c1(psi) + c2(psi) evaluator & multistart optimizer.
- Structural invariant calculators (operator spread, weight-2 preservation, commutation fraction, etc.).
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import minimize

# ---------------------------------------------------------------------------
# Basic Pauli & binary entropy helpers
# ---------------------------------------------------------------------------

I2 = np.eye(2, dtype=np.complex128)
PX = np.array([[0, 1], [1, 0]], dtype=np.complex128)
PY = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
PZ = np.array([[1, 0], [0, -1]], dtype=np.complex128)
PAULIS = (I2, PX, PY, PZ)
PAULI_CHARS = ("I", "X", "Y", "Z")


def bin_entropy_r(r: np.ndarray | float) -> np.ndarray | float:
    """Binary entropy h(r) in bits for Bloch length r in [0, 1]."""
    rc = np.clip(r, 0.0, 1.0 - 1e-15)
    p = 0.5 * (1.0 + rc)
    q = 0.5 * (1.0 - rc)
    with np.errstate(divide="ignore", invalid="ignore"):
        val = -(np.where(p > 0, p * np.log2(p), 0.0) + np.where(q > 0, q * np.log2(q), 0.0))
    return float(val) if np.ndim(r) == 0 else val


def fibonacci_sphere(n_pts: int = 66) -> np.ndarray:
    """Return approximately uniform unit vectors on S^2, always including ±X, ±Y, ±Z axes."""
    base = np.array([
        [1, 0, 0], [-1, 0, 0],
        [0, 1, 0], [0, -1, 0],
        [0, 0, 1], [0, 0, -1],
    ], dtype=np.float64)
    # Use half-sphere since chi_a == chi_{-a}
    idx = np.arange(0, n_pts, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_pts)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * idx
    pts = np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)
    # Keep positive-ish hemisphere + exact principal axes
    half = pts[pts[:, 2] >= -1e-9]
    axes = base[[0, 2, 4]]
    return np.vstack([axes, half])


SPHERE_PTS_FAST = fibonacci_sphere(64)
SPHERE_PTS_FINE = fibonacci_sphere(200)


# ---------------------------------------------------------------------------
# Symplectic GF(2) representation of n-qubit Cliffords
# A Pauli P is represented by an integer bitmask (x_bits, z_bits) where bit q
# corresponds to qubit q (0 = sender, 1..m = environment).
#   X_q: x = 1<<q, z = 0
#   Z_q: x = 0,    z = 1<<q
#   Y_q: x = 1<<q, z = 1<<q
# ---------------------------------------------------------------------------

def pauli_commute(x1: int, z1: int, x2: int, z2: int) -> bool:
    return ((x1 & z2) ^ (z1 & x2)).bit_count() % 2 == 0


def pauli_weight(x: int, z: int) -> int:
    return (x | z).bit_count()


def pauli_to_str(x: int, z: int, n: int) -> str:
    chars = []
    for q in range(n):
        xb = (x >> q) & 1
        zb = (z >> q) & 1
        if xb == 0 and zb == 0:
            chars.append("I")
        elif xb == 1 and zb == 0:
            chars.append("X")
        elif xb == 0 and zb == 1:
            chars.append("Z")
        else:
            chars.append("Y")
    return "".join(chars)


def str_to_pauli(s: str) -> Tuple[int, int]:
    x = 0
    z = 0
    for q, ch in enumerate(s):
        if ch in ("X", "Y"):
            x |= 1 << q
        if ch in ("Z", "Y"):
            z |= 1 << q
    return x, z


class Clifford:
    """Tableau representation storing images U P U^dagger for P in {X_q, Z_q}.

    Also supports fast pullback U^dagger P U via the symplectic inverse.
    Ignores global Pauli signs (sufficient for commutation, weight, and GF(2) span;
    actual state construction can be done via the unitary matrix U when needed).
    """

    def __init__(self, n: int, img_x: Optional[List[Tuple[int, int]]] = None,
                 img_z: Optional[List[Tuple[int, int]]] = None):
        self.n = n
        if img_x is None:
            self.img_x = [(1 << q, 0) for q in range(n)]
            self.img_z = [(0, 1 << q) for q in range(n)]
        else:
            self.img_x = list(img_x)
            self.img_z = list(img_z)
        self._inv_cache: Optional[Clifford] = None

    def copy(self) -> "Clifford":
        return Clifford(self.n, self.img_x, self.img_z)

    # Gate actions: left-multiply U <- G * U, so U P U^dagger <- G (U P U^dagger) G^dagger
    def _apply_h(self, q: int) -> None:
        m = 1 << q
        for arr in (self.img_x, self.img_z):
            for i, (x, z) in enumerate(arr):
                xb = (x >> q) & 1
                zb = (z >> q) & 1
                if xb != zb:
                    arr[i] = (x ^ m, z ^ m)
        self._inv_cache = None

    def _apply_s(self, q: int) -> None:
        m = 1 << q
        for arr in (self.img_x, self.img_z):
            for i, (x, z) in enumerate(arr):
                if (x >> q) & 1:
                    arr[i] = (x, z ^ m)
        self._inv_cache = None

    def _apply_cnot(self, c: int, t: int) -> None:
        mc = 1 << c
        mt = 1 << t
        for arr in (self.img_x, self.img_z):
            for i, (x, z) in enumerate(arr):
                xc = (x >> c) & 1
                zt = (z >> t) & 1
                nx = x ^ mt if xc else x
                nz = z ^ mc if zt else z
                arr[i] = (nx, nz)
        self._inv_cache = None

    def _apply_cz(self, a: int, b: int) -> None:
        ma = 1 << a
        mb = 1 << b
        for arr in (self.img_x, self.img_z):
            for i, (x, z) in enumerate(arr):
                xa = (x >> a) & 1
                xb = (x >> b) & 1
                nz = z
                if xa:
                    nz ^= mb
                if xb:
                    nz ^= ma
                arr[i] = (x, nz)
        self._inv_cache = None

    def h(self, q: int) -> "Clifford":
        self._apply_h(q)
        return self

    def s(self, q: int) -> "Clifford":
        self._apply_s(q)
        return self

    def cnot(self, c: int, t: int) -> "Clifford":
        self._apply_cnot(c, t)
        return self

    def cz(self, a: int, b: int) -> "Clifford":
        self._apply_cz(a, b)
        return self

    def pushforward(self, x: int, z: int) -> Tuple[int, int]:
        """Compute U P U^dagger (ignoring sign)."""
        ox = 0
        oz = 0
        for q in range(self.n):
            if (x >> q) & 1:
                px, pz = self.img_x[q]
                ox ^= px
                oz ^= pz
            if (z >> q) & 1:
                px, pz = self.img_z[q]
                ox ^= px
                oz ^= pz
        return ox, oz

    def inverse(self) -> "Clifford":
        """Compute symplectic inverse U^dagger using Omega M^T Omega."""
        if self._inv_cache is not None:
            return self._inv_cache
        n = self.n
        inv_x = []
        inv_z = []
        for q in range(n):
            # Pullback of X_q: bit j of inv_x[q].x is [X_q, U Z_j U^dagger], etc.
            ix = 0
            iz = 0
            # Z_j images determine X_j coefficients; X_j images determine Z_j coefficients
            for j in range(n):
                if (self.img_z[j][1] >> q) & 1:
                    ix |= 1 << j
                if (self.img_x[j][1] >> q) & 1:
                    iz |= 1 << j
            inv_x.append((ix, iz))
            ix = 0
            iz = 0
            for j in range(n):
                if (self.img_z[j][0] >> q) & 1:
                    ix |= 1 << j
                if (self.img_x[j][0] >> q) & 1:
                    iz |= 1 << j
            inv_z.append((ix, iz))
        # Verify: X_q -> (inv_x[q]) maps back to X_q
        inv = Clifford(n, inv_x, inv_z)
        self._inv_cache = inv
        return inv

    def pullback(self, x: int, z: int) -> Tuple[int, int]:
        """Compute U^dagger P U (ignoring sign)."""
        return self.inverse().pushforward(x, z)

    def verify_symplectic(self) -> None:
        """Assert symplectic commutation relations and exact inverse."""
        n = self.n
        for i in range(n):
            for j in range(n):
                assert pauli_commute(*self.img_x[i], *self.img_x[j])
                assert pauli_commute(*self.img_z[i], *self.img_z[j])
                assert pauli_commute(*self.img_x[i], *self.img_z[j]) == (i != j)
        inv = self.inverse()
        for q in range(n):
            assert inv.pushforward(*self.img_x[q]) == (1 << q, 0)
            assert inv.pushforward(*self.img_z[q]) == (0, 1 << q)


def gf2_in_span(basis_vecs: List[int], target: int) -> bool:
    """Check if integer bitvector `target` lies in the GF(2) span of `basis_vecs`."""
    # Gaussian elimination by highest bit
    pivots: Dict[int, int] = {}
    for v in basis_vecs:
        cur = v
        while cur:
            hb = cur.bit_length() - 1
            if hb in pivots:
                cur ^= pivots[hb]
            else:
                pivots[hb] = cur
                break
    cur = target
    while cur:
        hb = cur.bit_length() - 1
        if hb in pivots:
            cur ^= pivots[hb]
        else:
            return False
    return True


def gf2_reduce(basis_vecs: Sequence[int]) -> List[int]:
    """Return a reduced row-echelon-like pivot dict values list."""
    pivots: Dict[int, int] = {}
    for v in basis_vecs:
        cur = v
        while cur:
            hb = cur.bit_length() - 1
            if hb in pivots:
                cur ^= pivots[hb]
            else:
                pivots[hb] = cur
                break
    return list(pivots.values())


def gf2_check_with_pivots(pivots: Dict[int, int], target: int) -> bool:
    cur = target
    while cur:
        hb = cur.bit_length() - 1
        if hb in pivots:
            cur ^= pivots[hb]
        else:
            return False
    return True


# ---------------------------------------------------------------------------
# Exact Pauli-check solver for (R0^(1), R0^(2)) of a Clifford U
# ---------------------------------------------------------------------------

def _pauli_vec_to_int(x: int, z: int, n: int) -> int:
    return x | (z << n)


def solve_exact_pauli_tradeoff(cliff: Clifford, require_nondeg: bool = True) -> Dict:
    """Exact enumeration of max R0^(1) + R0^(2) over all Pauli-axis checks A, A' in {X,Y,Z}.

    For each of the 9 sender-axis pairs (A, A'):
      Frame 1 checks: A_0 B_j  (j = 1..m, B_j in {X,Y,Z})
      Frame 2 checks: U^dagger (A'_0 C_i) U  (i = 1..m, C_i in {X,Y,Z})

    When require_nondeg=True, ensures neither {X_0, Y_0, Z_0} nor
    {U^dagger X'_0 U, U^dagger Y'_0 U, U^dagger Z'_0 U} lies in the GF(2) span
    of the selected checks (guaranteeing a simultaneous +1 eigenstate with H1=H2=1).

    Returns dict with max_sum, best_pairs (Pareto frontier), and one witness per pair.
    """
    n = cliff.n
    m = n - 1
    inv = cliff.inverse()

    # Forbidden operators (must NOT be in GF(2) span to have H1 > 0 and H2 > 0)
    # Use consistent ordering: 0=X:(1,0), 1=Y:(1,1), 2=Z:(0,1)
    xyz = ((1, 0), (1, 1), (0, 1))
    xyz_chars = ("X", "Y", "Z")

    forbidden = []
    for fx, fz in xyz:  # X, Y, Z on sender site 0
        forbidden.append(_pauli_vec_to_int(fx, fz, n))
        px, pz = inv.pushforward(fx, fz)
        forbidden.append(_pauli_vec_to_int(px, pz, n))

    # Precompute pulled-back checks for each A' and site i=1..m, C_i in {X,Y,Z}
    # f2_ops[ap_idx][i-1][c_idx] = (x, z, vec_int)
    f2_ops = []
    for apx, apz in xyz:
        site_list = []
        for i in range(1, n):
            bit = 1 << i
            c_list = []
            for cx_b, cz_b in xyz:
                cx = apx | (bit if cx_b else 0)
                cz = apz | (bit if cz_b else 0)
                px, pz = inv.pushforward(cx, cz)
                c_list.append((px, pz, _pauli_vec_to_int(px, pz, n)))
            site_list.append(c_list)
        f2_ops.append(site_list)

    # Frame 1 checks f1_ops[a_idx][j-1][b_idx] = (x, z, vec_int)
    f1_ops = []
    for ax, az in xyz:
        site_list = []
        for j in range(1, n):
            bit = 1 << j
            b_list = []
            for bx_b, bz_b in xyz:
                bx = ax | (bit if bx_b else 0)
                bz = az | (bit if bz_b else 0)
                b_list.append((bx, bz, _pauli_vec_to_int(bx, bz, n)))
            site_list.append(b_list)
        f1_ops.append(site_list)

    # Map from (k1, k2) -> witness
    attained: Dict[Tuple[int, int], Dict] = {}
    max_sum = 0

    for a_idx in range(3):
        for ap_idx in range(3):
            # Compatibility bitmask: for each Frame 1 option (j, b), a 3m-bit mask
            # of which Frame 2 options (i, c) commute with it.
            all_f2_mask = (1 << (3 * m)) - 1
            compat = [[0] * 3 for _ in range(m)]
            for j in range(m):
                for b in range(3):
                    fx, fz, _ = f1_ops[a_idx][j][b]
                    mask = 0
                    for i in range(m):
                        for c in range(3):
                            px, pz, _ = f2_ops[ap_idx][i][c]
                            if pauli_commute(fx, fz, px, pz):
                                mask |= 1 << (3 * i + c)
                    compat[j][b] = mask

            def count_f2_sites(mask: int) -> int:
                cnt = 0
                for i in range(m):
                    if (mask >> (3 * i)) & 7:
                        cnt += 1
                return cnt

            def is_valid_pair(s1_choices: List[Tuple[int, int]], s2_choices: List[Tuple[int, int]]) -> bool:
                if not require_nondeg:
                    return True
                vecs = [f1_ops[a_idx][j][b][2] for j, b in s1_choices]
                vecs.extend(f2_ops[ap_idx][i][c][2] for i, c in s2_choices)
                pivots: Dict[int, int] = {}
                for v in vecs:
                    cur = v
                    while cur:
                        hb = cur.bit_length() - 1
                        if hb in pivots:
                            cur ^= pivots[hb]
                        else:
                            pivots[hb] = cur
                            break
                for f in forbidden:
                    if gf2_check_with_pivots(pivots, f):
                        return False
                return True

            # Search Frame 1 subsets via DFS with branch-and-bound pruning
            s1: List[Tuple[int, int]] = []

            def dfs_f1(j: int, mask: int, rem_sites: int) -> None:
                nonlocal max_sum
                k1 = len(s1)
                k2_max = count_f2_sites(mask)
                if k1 + rem_sites + k2_max < max_sum:
                    return
                if j == m:
                    if k1 == 0 or k2_max == 0:
                        return
                    k_tot = k1 + k2_max
                    if k_tot < max_sum:
                        return
                    if (k1, k2_max) in attained:
                        return
                    # Build one choice of c per active site i in mask
                    active_sites = []
                    for i in range(m):
                        bits = (mask >> (3 * i)) & 7
                        if bits:
                            opts = [c for c in range(3) if (bits >> c) & 1]
                            active_sites.append((i, opts))

                    def find_valid_s2_size(target_k2: int, init_piv: Dict[int, int]) -> Optional[List[Tuple[int, int]]]:
                        """Find a subset of active_sites of size target_k2 avoiding forbidden span."""
                        n_act = len(active_sites)
                        cur_s2: List[Tuple[int, int]] = []

                        def rec(idx: int, piv: Dict[int, int]) -> Optional[List[Tuple[int, int]]]:
                            need = target_k2 - len(cur_s2)
                            if need == 0:
                                return list(cur_s2)
                            if n_act - idx < need:
                                return None
                            si, opts = active_sites[idx]
                            for c in opts:
                                v = f2_ops[ap_idx][si][c][2]
                                if require_nondeg:
                                    cur = v
                                    new_hb = None
                                    while cur:
                                        hb = cur.bit_length() - 1
                                        if hb in piv:
                                            cur ^= piv[hb]
                                        else:
                                            new_hb = hb
                                            break
                                    if new_hb is not None:
                                        piv[new_hb] = cur
                                    ok = True
                                    for f in forbidden:
                                        if gf2_check_with_pivots(piv, f):
                                            ok = False
                                            break
                                    if ok:
                                        cur_s2.append((si, c))
                                        res = rec(idx + 1, piv)
                                        if res is not None:
                                            return res
                                        cur_s2.pop()
                                    if new_hb is not None:
                                        del piv[new_hb]
                                else:
                                    cur_s2.append((si, c))
                                    res = rec(idx + 1, piv)
                                    if res is not None:
                                        return res
                                    cur_s2.pop()
                            # Skip this active site (only allowed if remaining suffice)
                            if n_act - idx - 1 >= need:
                                return rec(idx + 1, piv)
                            return None

                        return rec(0, dict(init_piv))

                    if require_nondeg:
                        init_piv: Dict[int, int] = {}
                        deg_hit = False
                        for jj, bb in s1:
                            cur = f1_ops[a_idx][jj][bb][2]
                            while cur:
                                hb = cur.bit_length() - 1
                                if hb in init_piv:
                                    cur ^= init_piv[hb]
                                else:
                                    init_piv[hb] = cur
                                    break
                        for f in forbidden:
                            if gf2_check_with_pivots(init_piv, f):
                                deg_hit = True
                                break
                        if deg_hit:
                            return
                        min_k2 = max(1, max_sum - k1)
                        valid_s2 = None
                        found_k2 = 0
                        for tk2 in range(k2_max, min_k2 - 1, -1):
                            if k1 + tk2 == max_sum and (k1, tk2) in attained:
                                break
                            res_s2 = find_valid_s2_size(tk2, init_piv)
                            if res_s2 is not None:
                                valid_s2 = res_s2
                                found_k2 = tk2
                                break
                    else:
                        valid_s2 = [(si, opts[0]) for si, opts in active_sites]
                        found_k2 = k2_max

                    if valid_s2 is not None:
                        k_tot = k1 + found_k2
                        if k_tot > max_sum:
                            max_sum = k_tot
                            attained.clear()
                        if k_tot == max_sum and (k1, found_k2) not in attained:
                            attained[(k1, found_k2)] = {
                                "A": xyz_chars[a_idx],
                                "A_prime": xyz_chars[ap_idx],
                                "S1": [(jj + 1, xyz_chars[bb]) for jj, bb in s1],
                                "S2": [(ii + 1, xyz_chars[cc]) for ii, cc in valid_s2],
                            }
                    return

                # Branch: try B_j in {X, Y, Z} first (larger k1), then blank
                for b in range(3):
                    new_mask = mask & compat[j][b]
                    if new_mask:
                        s1.append((j, b))
                        dfs_f1(j + 1, new_mask, rem_sites - 1)
                        s1.pop()
                # Blank site j
                dfs_f1(j + 1, mask, rem_sites - 1)

            dfs_f1(0, all_f2_mask, m)

    # Also allow (k1, k2) = (m, 1) or (1, m) if max_sum < m+1? Already handled by DFS if k2_max >= 1.
    pareto_pairs = sorted(attained.keys(), reverse=True)
    return {
        "n": n,
        "m": m,
        "max_sum": max_sum,
        "pareto_pairs": pareto_pairs,
        "witnesses": attained,
    }


def make_stabilizer_state_from_witness(cliff: Clifford, witness: Dict, U_mat: np.ndarray) -> np.ndarray:
    """Construct a pure state psi with H1=H2=1 satisfying all checks in `witness`.

    Builds the projector onto the +1 eigenspace of all Frame 1 & Frame 2 checks,
    then picks a balanced state (maximizing entropy) inside that eigenspace.
    """
    n = cliff.n
    dim = 1 << n
    A_char = witness["A"]
    Ap_char = witness["A_prime"]

    def pauli_matrix(s: str) -> np.ndarray:
        mat = PAULIS[PAULI_CHARS.index(s[0])]
        for ch in s[1:]:
            mat = np.kron(mat, PAULIS[PAULI_CHARS.index(ch)])
        return mat

    # Note: qubit 0 is MSB in np.kron
    P = np.eye(dim, dtype=np.complex128)
    for j, b in witness["S1"]:
        chars = ["I"] * n
        chars[0] = A_char
        chars[j] = b
        M = pauli_matrix("".join(chars))
        P = 0.5 * (P @ (np.eye(dim, dtype=np.complex128) + M))

    Udag = U_mat.conj().T
    for i, c in witness["S2"]:
        chars = ["I"] * n
        chars[0] = Ap_char
        chars[i] = c
        Mp = pauli_matrix("".join(chars))
        M = Udag @ Mp @ U_mat
        # Project onto +1 or -1 depending on nonzero projection trace
        P_plus = 0.5 * (P @ (np.eye(dim, dtype=np.complex128) + M))
        if np.real(np.trace(P_plus)) > 0.5:
            P = P_plus
        else:
            P = 0.5 * (P @ (np.eye(dim, dtype=np.complex128) - M))

    # Extract eigenspace basis (eigenvalues ~ 1)
    eigvals, eigvecs = np.linalg.eigh(0.5 * (P + P.conj().T))
    basis = eigvecs[:, eigvals > 0.5]
    assert basis.shape[1] >= 1, "Empty simultaneous eigenspace!"
    if basis.shape[1] == 1:
        v = basis[:, 0]
        return v / np.linalg.norm(v)
    # Try a few random superpositions inside the eigenspace to maximize H1+H2
    rng = np.random.default_rng(42)
    best_v = basis[:, 0]
    best_score = -1.0
    for _ in range(16):
        coeff = rng.normal(size=basis.shape[1]) + 1j * rng.normal(size=basis.shape[1])
        v = basis @ coeff
        v /= np.linalg.norm(v)
        h1, h2 = state_entropies(v, U_mat, n)
        if h1 + h2 > best_score:
            best_score = h1 + h2
            best_v = v
    return best_v


# ---------------------------------------------------------------------------
# Unitary matrix builders (qubit 0 = MSB in tensor product)
# ---------------------------------------------------------------------------

class GateBuilder:
    """Simultaneously builds both a Clifford tableau (if Clifford) and a 2^n unitary matrix."""

    def __init__(self, n: int, track_clifford: bool = True, build_matrix: bool = True):
        self.n = n
        self.track_clifford = track_clifford
        self.build_matrix = build_matrix
        self.cliff = Clifford(n) if track_clifford else None
        self.ops: List[Tuple] = []

    def h(self, q: int) -> "GateBuilder":
        if self.cliff is not None:
            self.cliff.h(q)
        if self.build_matrix:
            self.ops.append(("H", q))
        return self

    def s(self, q: int) -> "GateBuilder":
        if self.cliff is not None:
            self.cliff.s(q)
        if self.build_matrix:
            self.ops.append(("S", q))
        return self

    def cnot(self, c: int, t: int) -> "GateBuilder":
        if self.cliff is not None:
            self.cliff.cnot(c, t)
        if self.build_matrix:
            self.ops.append(("CNOT", c, t))
        return self

    def cz(self, a: int, b: int) -> "GateBuilder":
        if self.cliff is not None:
            self.cliff.cz(a, b)
        if self.build_matrix:
            self.ops.append(("CZ", a, b))
        return self

    def crx(self, c: int, t: int, theta: float) -> "GateBuilder":
        """Controlled-RX(2*theta) so theta=pi/2 gives CNOT (up to -i phase on target)."""
        assert self.cliff is None or abs(theta) < 1e-12, "CRx is non-Clifford"
        if self.build_matrix:
            self.ops.append(("CRX", c, t, theta))
        return self

    def matrix(self) -> np.ndarray:
        """Build 2^n x 2^n unitary matrix by applying gates to basis vectors."""
        n = self.n
        dim = 1 << n
        state = np.eye(dim, dtype=np.complex128).reshape([2] * n + [dim])
        H_mat = np.array([[1, 1], [1, -1]], dtype=np.complex128) / math.sqrt(2.0)
        S_mat = np.array([[1, 0], [0, 1j]], dtype=np.complex128)

        for op in self.ops:
            name = op[0]
            if name == "H":
                q = op[1]
                state = np.tensordot(H_mat, state, axes=([1], [q]))
                state = np.moveaxis(state, 0, q)
            elif name == "S":
                q = op[1]
                state = np.tensordot(S_mat, state, axes=([1], [q]))
                state = np.moveaxis(state, 0, q)
            elif name == "CNOT":
                c, t = op[1], op[2]
                idx0 = [slice(None)] * (n + 1)
                idx1 = [slice(None)] * (n + 1)
                idx0[c] = 1
                idx0[t] = 0
                idx1[c] = 1
                idx1[t] = 1
                tmp = state[tuple(idx0)].copy()
                state[tuple(idx0)] = state[tuple(idx1)]
                state[tuple(idx1)] = tmp
            elif name == "CZ":
                a, b = op[1], op[2]
                idx = [slice(None)] * (n + 1)
                idx[a] = 1
                idx[b] = 1
                state[tuple(idx)] *= -1.0
            elif name == "CRX":
                c, t, theta = op[1], op[2], op[3]
                ct = math.cos(theta)
                st = -1j * math.sin(theta)
                idx0 = [slice(None)] * (n + 1)
                idx1 = [slice(None)] * (n + 1)
                idx0[c] = 1
                idx0[t] = 0
                idx1[c] = 1
                idx1[t] = 1
                s0 = state[tuple(idx0)].copy()
                s1 = state[tuple(idx1)].copy()
                state[tuple(idx0)] = ct * s0 + st * s1
                state[tuple(idx1)] = st * s0 + ct * s1
            else:
                raise ValueError(f"Unknown gate: {name}")
        return state.reshape(dim, dim)


# ---------------------------------------------------------------------------
# Factorization-change unitary families (10+ families)
# ---------------------------------------------------------------------------

def family_anchored_dw(n: int, build_matrix: bool = True) -> GateBuilder:
    """Anchored domain-wall CNOT chain: y_0=x_0, y_i=x_{i-1} xor x_i."""
    gb = GateBuilder(n, True, build_matrix)
    # Apply CNOT(i-1, i) from i=n-1 down to 1 so y_i = x_{i-1} ^ x_i
    for i in range(n - 1, 0, -1):
        gb.cnot(i - 1, i)
    return gb


def family_ring_cnot_invertible(n: int, build_matrix: bool = True) -> GateBuilder:
    """Invertible ring CNOT chain.

    For odd n, y_i = x_i xor x_{(i+1) mod n} is invertible over GF(2).
    For even n, standard ring sum has det 0, so we compose CNOT(i, (i+1)%n)
    sequentially in a cycle (which is always invertible for all n!).
    """
    gb = GateBuilder(n, True, build_matrix)
    for i in range(n):
        gb.cnot(i, (i + 1) % n)
    return gb


def family_star_cnot(n: int, build_matrix: bool = True) -> GateBuilder:
    """Star CNOT: sender controls all env qubits."""
    gb = GateBuilder(n, True, build_matrix)
    for i in range(1, n):
        gb.cnot(0, i)
    return gb


def family_reverse_star_cnot(n: int, build_matrix: bool = True) -> GateBuilder:
    """Reverse star CNOT: all env qubits control sender."""
    gb = GateBuilder(n, True, build_matrix)
    for i in range(1, n):
        gb.cnot(i, 0)
    return gb


def family_bidirectional_star(n: int, build_matrix: bool = True) -> GateBuilder:
    """Sender controls all env qubits, THEN all env qubits control sender."""
    gb = GateBuilder(n, True, build_matrix)
    for i in range(1, n):
        gb.cnot(0, i)
    for i in range(1, n):
        gb.cnot(i, 0)
    return gb


def family_ghz_encoding_cliff(n: int, build_matrix: bool = True) -> GateBuilder:
    """GHZ-encoding Clifford: H_0 then CNOT(0,1),...,CNOT(0,m) (maps |0^n> to GHZ)."""
    gb = GateBuilder(n, True, build_matrix)
    gb.h(0)
    for i in range(1, n):
        gb.cnot(0, i)
    return gb


def family_graph_state(n: int, edges: Sequence[Tuple[int, int]], build_matrix: bool = True) -> GateBuilder:
    """Graph-state unitary U_G = prod_{(i,j) in E} CZ_{ij} (pure CZ, or H^n if desired)."""
    gb = GateBuilder(n, True, build_matrix)
    for a, b in edges:
        gb.cz(a, b)
    return gb


def edges_path(n: int) -> List[Tuple[int, int]]:
    return [(i, i + 1) for i in range(n - 1)]


def edges_cycle(n: int) -> List[Tuple[int, int]]:
    return [(i, (i + 1) % n) for i in range(n)] if n >= 3 else edges_path(n)


def edges_star(n: int) -> List[Tuple[int, int]]:
    return [(0, i) for i in range(1, n)]


def edges_complete(n: int) -> List[Tuple[int, int]]:
    return list(itertools.combinations(range(n), 2))


def edges_complete_bipartite(n: int, k: int = 2) -> List[Tuple[int, int]]:
    return [(a, b) for a in range(k) for b in range(k, n)]


def family_brickwork_clifford(n: int, depth: int, seed: int = 0, build_matrix: bool = True) -> GateBuilder:
    """Layered 1D brickwork Clifford circuit of depth D (alternating even/odd bonds)."""
    rng = np.random.default_rng(seed)
    gb = GateBuilder(n, True, build_matrix)
    for d in range(depth):
        start = d % 2
        for i in range(start, n - 1, 2):
            _apply_random_2q_clifford(gb, i, i + 1, rng)
    return gb


def _apply_random_1q_clifford(gb: GateBuilder, q: int, rng: np.random.Generator) -> None:
    # Random sequence of H and S generates the 24-element single-qubit Clifford group uniformly enough
    # Better: pick from exact coset decomposition (H, S, HS, SH, HSH, ...)
    choice = int(rng.integers(0, 6))
    if choice == 1:
        gb.h(q)
    elif choice == 2:
        gb.s(q)
    elif choice == 3:
        gb.h(q).s(q)
    elif choice == 4:
        gb.s(q).h(q)
    elif choice == 5:
        gb.h(q).s(q).h(q)
    pauli_choice = int(rng.integers(0, 4))
    if pauli_choice in (1, 3):
        gb.h(q).s(q).s(q).h(q)  # X
    if pauli_choice in (2, 3):
        gb.s(q).s(q)  # Z


def _apply_random_2q_clifford(gb: GateBuilder, a: int, b: int, rng: np.random.Generator) -> None:
    """Apply a random 2-qubit Clifford (fast generator-based mixer, exact on 2q)."""
    for _ in range(3):
        _apply_random_1q_clifford(gb, a, rng)
        _apply_random_1q_clifford(gb, b, rng)
        kind = int(rng.integers(0, 3))
        if kind == 0:
            gb.cnot(a, b)
        elif kind == 1:
            gb.cnot(b, a)
        else:
            gb.cz(a, b)
    _apply_random_1q_clifford(gb, a, rng)
    _apply_random_1q_clifford(gb, b, rng)


def family_random_clifford(n: int, seed: int = 0, build_matrix: bool = True) -> GateBuilder:
    """Sample a well-mixed random n-qubit Clifford via layered all-to-all random 2q Cliffords."""
    rng = np.random.default_rng(seed)
    gb = GateBuilder(n, True, build_matrix)
    n_layers = max(6, 3 * n)
    for _ in range(n_layers):
        perm = rng.permutation(n)
        for idx in range(0, n - 1, 2):
            _apply_random_2q_clifford(gb, int(perm[idx]), int(perm[idx + 1]), rng)
        if n % 2 == 1:
            _apply_random_1q_clifford(gb, int(perm[-1]), rng)
    return gb


def family_haar_unitary(n: int, seed: int = 0) -> np.ndarray:
    """Sample Haar-random unitary matrix U in U(2^n) via QR decomposition."""
    rng = np.random.default_rng(seed)
    dim = 1 << n
    z = (rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))) / math.sqrt(2.0)
    q, r = np.linalg.qr(z)
    d = np.diag(r)
    ph = d / np.abs(d)
    return q * ph[np.newaxis, :]


def family_crx_ladder(n: int, theta: float) -> np.ndarray:
    """Continuous 1-parameter interpolation U(theta) from identity (theta=0) to anchored DW (theta=pi/2)."""
    gb = GateBuilder(n, track_clifford=False, build_matrix=True)
    for i in range(n - 1, 0, -1):
        gb.crx(i - 1, i, theta)
    return gb.matrix()


# ---------------------------------------------------------------------------
# Continuous Holevo evaluator & multistart optimizer
# ---------------------------------------------------------------------------

def two_qubit_bloch_data(psi: np.ndarray, n: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute sender Bloch vector a (3,), site Bloch vectors b (m, 3), and correlation tensors T (m, 3, 3).

    Qubit 0 is MSB. Vectorized over all m = n - 1 environment qubits.
    """
    m = n - 1
    psi_t = psi.reshape([2] * n)
    # Reduced density matrix on qubit 0: rho0[i, j] = sum_rest psi[i, rest] psi*[j, rest]
    p_mat = psi_t.reshape(2, 1 << m)
    rho0 = p_mat @ p_mat.conj().T
    a = np.array([
        2.0 * np.real(rho0[0, 1]),
        -2.0 * np.imag(rho0[0, 1]),
        np.real(rho0[0, 0] - rho0[1, 1]),
    ], dtype=np.float64)

    b = np.empty((m, 3), dtype=np.float64)
    T = np.empty((m, 3, 3), dtype=np.float64)

    # For each environment qubit j = 1..m, reshape psi into (2, 2, 2^(m-1)) for (q0, qj, rest)
    for j_idx in range(m):
        j = j_idx + 1
        # Move axis j to position 1
        perm = [0, j] + [k for k in range(1, n) if k != j]
        mat = np.transpose(psi_t, perm).reshape(4, 1 << (m - 1))
        rho0j = mat @ mat.conj().T  # (4, 4)

        # Site j Bloch vector (trace out qubit 0)
        rhoj = rho0j.reshape(2, 2, 2, 2)
        rj = rhoj[0, :, 0, :] + rhoj[1, :, 1, :]
        b[j_idx, 0] = 2.0 * np.real(rj[0, 1])
        b[j_idx, 1] = -2.0 * np.imag(rj[0, 1])
        b[j_idx, 2] = np.real(rj[0, 0] - rj[1, 1])

        # Correlation tensor T[p, q] = Tr(rho0j (sigma_p \otimes sigma_q))
        for p in range(3):
            sp = PAULIS[p + 1]
            # Partially contract qubit 0 with sp
            for q in range(3):
                sq = PAULIS[q + 1]
                # Fast trace: sum_{a,b,c,d} sp[b,a] sq[d,c] rho0j[2a+c, 2b+d]
                T[j_idx, p, q] = np.real(np.einsum("ba,dc,acbd->", sp, sq, rhoj))

    return a, b, T


def holevo_frame_stats(psi: np.ndarray, n: int, sphere_pts: np.ndarray = SPHERE_PTS_FAST) -> Tuple[float, float, np.ndarray]:
    """Return (H_sender, c_mean, chi_per_site) for pure state psi."""
    a, b, T = two_qubit_bloch_data(psi, n)
    H = float(bin_entropy_r(np.linalg.norm(a)))
    m = n - 1
    if H < 1e-12:
        return H, 0.0, np.zeros(m, dtype=np.float64)

    # Vectorized over sphere_pts: shape (K, 3)
    s = sphere_pts @ a  # (K,)
    p_plus = 0.5 * (1.0 + s)
    p_minus = 0.5 * (1.0 - s)
    h_b = bin_entropy_r(np.linalg.norm(b, axis=1))  # (m,)

    chi_sites = np.empty(m, dtype=np.float64)
    for j in range(m):
        v = sphere_pts @ T[j]  # (K, 3) = T_j^T u
        bj = b[j]
        with np.errstate(divide="ignore", invalid="ignore"):
            rp = np.where(p_plus > 1e-14, np.linalg.norm(bj[None, :] + v, axis=1) / (2.0 * p_plus), 1.0)
            rm = np.where(p_minus > 1e-14, np.linalg.norm(bj[None, :] - v, axis=1) / (2.0 * p_minus), 1.0)
        cond = p_plus * bin_entropy_r(rp) + p_minus * bin_entropy_r(rm)
        chi_sites[j] = max(0.0, float(h_b[j] - np.min(cond)))
    return H, float(np.mean(chi_sites)), chi_sites


def state_entropies(psi: np.ndarray, U: np.ndarray, n: int) -> Tuple[float, float]:
    """Fast sender entropies (H1, H2) for psi and U psi."""
    m = n - 1
    def _H(v: np.ndarray) -> float:
        p = v.reshape(2, 1 << m)
        rho0 = p @ p.conj().T
        r = math.sqrt(max(0.0, float(4.0 * (np.real(rho0[0, 1]) ** 2 + np.imag(rho0[0, 1]) ** 2) + (np.real(rho0[0, 0] - rho0[1, 1])) ** 2)))
        return float(bin_entropy_r(r))
    return _H(psi), _H(U @ psi)


def holevo_pair_sum(psi: np.ndarray, U: np.ndarray, n: int, sphere_pts: np.ndarray = SPHERE_PTS_FAST) -> Dict:
    H1, c1, chi1 = holevo_frame_stats(psi, n, sphere_pts)
    H2, c2, chi2 = holevo_frame_stats(U @ psi, n, sphere_pts)
    return {
        "H1": H1, "H2": H2,
        "c1": c1, "c2": c2,
        "c_sum": c1 + c2,
        "chi1": chi1, "chi2": chi2,
    }


def optimize_c1_c2(
    U: np.ndarray,
    n: int,
    n_restarts: int = 12,
    maxiter: int = 120,
    seed: int = 0,
    init_states: Optional[List[np.ndarray]] = None,
) -> Dict:
    """Multistart continuous optimization of max_psi [c1(psi) + c2(psi)].

    Uses fast coarse Fibonacci sphere inside L-BFGS-B, then polishes the best state
    with the fine Fibonacci sphere.
    """
    rng = np.random.default_rng(seed)
    dim = 1 << n

    def obj(x: np.ndarray) -> float:
        v = x[:dim] + 1j * x[dim:]
        nrm = np.linalg.norm(v)
        if nrm < 1e-12:
            return 0.0
        v /= nrm
        _, c1, _ = holevo_frame_stats(v, n, SPHERE_PTS_FAST)
        _, c2, _ = holevo_frame_stats(U @ v, n, SPHERE_PTS_FAST)
        return -(c1 + c2)

    starts: List[np.ndarray] = []
    if init_states:
        starts.extend(init_states)
    # Add random Haar states and random product-superposition (GHZ-like) states
    for i in range(n_restarts):
        if i < n_restarts // 2:
            # Random GHZ-like state: (|a0...am> + e^{i phi} |b0...bm>) / sqrt(2)
            b1 = np.array([1.0], dtype=np.complex128)
            b2 = np.array([1.0], dtype=np.complex128)
            for _ in range(n):
                th = rng.uniform(0, math.pi)
                ph = rng.uniform(0, 2 * math.pi)
                k1 = np.array([math.cos(th / 2), np.exp(1j * ph) * math.sin(th / 2)])
                k2 = np.array([math.sin(th / 2), -np.exp(1j * ph) * math.cos(th / 2)])
                b1 = np.kron(b1, k1)
                b2 = np.kron(b2, k2)
            rel = np.exp(1j * rng.uniform(0, 2 * math.pi))
            v = b1 + rel * b2
            v /= np.linalg.norm(v)
            starts.append(v)
        else:
            v = rng.normal(size=dim) + 1j * rng.normal(size=dim)
            v /= np.linalg.norm(v)
            starts.append(v)

    best_val = -1.0
    best_v = starts[0]
    for v0 in starts:
        x0 = np.concatenate([v0.real, v0.imag])
        res = minimize(obj, x0, method="BFGS", options={"maxiter": maxiter, "gtol": 1e-4})
        val = -float(res.fun)
        if val > best_val:
            best_val = val
            vr = res.x[:dim] + 1j * res.x[dim:]
            best_v = vr / np.linalg.norm(vr)

    stats = holevo_pair_sum(best_v, U, n, SPHERE_PTS_FINE)
    stats["best_psi"] = best_v
    return stats


# ---------------------------------------------------------------------------
# Structural invariants (operator spread, weight-2 preservation, commutation)
# ---------------------------------------------------------------------------

def compute_clifford_invariants(cliff: Clifford) -> Dict:
    """Compute candidate Dual-Ising / Operator-Spread invariants for a Clifford U."""
    n = cliff.n
    m = n - 1
    inv = cliff.inverse()

    # 1. Sender Pauli spread: avg Pauli weight of U P_0 U^dagger over P in {X, Y, Z}
    p0_weights = []
    for p in (1, 2, 3):
        px, pz = cliff.pushforward(1 if (p & 1) else 0, 1 if (p & 2) else 0)
        p0_weights.append(pauli_weight(px, pz))

    # 2. Environment Z_j spread: avg Pauli weight of U Z_j U^dagger and U X_j U^dagger
    zj_weights = []
    xj_weights = []
    for j in range(1, n):
        zx, zz = cliff.pushforward(0, 1 << j)
        zj_weights.append(pauli_weight(zx, zz))
        xx, xz = cliff.pushforward(1 << j, 0)
        xj_weights.append(pauli_weight(xx, xz))

    # 3. Sender-site weight-2 checks A_0 B_j pushforward weights (all 9m)
    a0bj_weights = []
    w2_count = 0
    w2_sender_site_count = 0
    f1_all = []
    for a in (1, 2, 3):
        ax = 1 if (a & 1) else 0
        az = 1 if (a & 2) else 0
        for j in range(1, n):
            bit = 1 << j
            for b in (1, 2, 3):
                bx = ax | (bit if (b & 1) else 0)
                bz = az | (bit if (b & 2) else 0)
                f1_all.append((bx, bz))
                ox, oz = cliff.pushforward(bx, bz)
                w = pauli_weight(ox, oz)
                a0bj_weights.append(w)
                if w <= 2:
                    w2_count += 1
                    if ((ox | oz) & 1) == 1:
                        w2_sender_site_count += 1

    # 4. Also pullback A'_0 C_i weights (symmetry check)
    f2_all = []
    w2_pull_ss = 0
    for ap in (1, 2, 3):
        apx = 1 if (ap & 1) else 0
        apz = 1 if (ap & 2) else 0
        for i in range(1, n):
            bit = 1 << i
            for c in (1, 2, 3):
                cx = apx | (bit if (c & 1) else 0)
                cz = apz | (bit if (c & 2) else 0)
                px, pz = inv.pushforward(cx, cz)
                f2_all.append((px, pz))
                if pauli_weight(px, pz) <= 2 and ((px | pz) & 1) == 1:
                    w2_pull_ss += 1

    # 5. Commutation fraction between all F1 and F2 checks
    comm_tot = 0
    for x1, z1 in f1_all:
        for x2, z2 in f2_all:
            if pauli_commute(x1, z1, x2, z2):
                comm_tot += 1
    comm_frac = comm_tot / (len(f1_all) * len(f2_all))

    # 6. Best (A, A') pair commutation fraction (max over 9 sender-axis pairs)
    best_pair_comm = 0.0
    for a_idx in range(3):
        s1 = f1_all[a_idx * 3 * m:(a_idx + 1) * 3 * m]
        for ap_idx in range(3):
            s2 = f2_all[ap_idx * 3 * m:(ap_idx + 1) * 3 * m]
            cc = sum(1 for x1, z1 in s1 for x2, z2 in s2 if pauli_commute(x1, z1, x2, z2))
            frac = cc / (len(s1) * len(s2))
            if frac > best_pair_comm:
                best_pair_comm = frac

    # 7. Check if ANY weight-2 check maps to a weight-2 check with exact sender-site support
    return {
        "avg_w_P0": float(np.mean(p0_weights)),
        "avg_w_Zj": float(np.mean(zj_weights)),
        "avg_w_Xj": float(np.mean(xj_weights)),
        "avg_w_A0Bj": float(np.mean(a0bj_weights)),
        "w2_frac": w2_count / len(a0bj_weights),
        "w2_sender_site_frac": w2_sender_site_count / len(a0bj_weights),
        "w2_sym_sender_site_frac": 0.5 * (w2_sender_site_count + w2_pull_ss) / len(a0bj_weights),
        "comm_frac": comm_frac,
        "best_pair_comm": best_pair_comm,
        "normalized_avg_w_A0Bj": float(np.mean(a0bj_weights)) / n,
    }


def compute_unitary_spread_invariants(U: np.ndarray, n: int) -> Dict:
    """Compute Pauli-basis operator-spread invariants for ANY unitary U (including non-Clifford)."""
    m = n - 1
    def pauli_mat(x: int, z: int) -> np.ndarray:
        mat = np.array([[1.0 + 0j]])
        for q in range(n):
            xb = (x >> q) & 1
            zb = (z >> q) & 1
            idx = xb + 2 * zb
            # Map xb,zb -> 0:I,1:X,2:Z,3:Y
            p = (I2, PX, PZ, PY)[idx]
            mat = np.kron(mat, p)
        return mat

    # Only feasible directly for n <= 6 due to 4^n Pauli basis
    # For general n, compute weight via partial traces of U P U^dagger:
    # For a normalized traceless operator O, sum_{P: P_q != I} c_P^2 = 1 - Tr(Tr_q(O)^2 / 2) / 2^n
    # Wait: average Pauli weight = sum_{q=0}^{n-1} (1 - (1 / 2^{n+1}) * Tr( (Tr_q(O))^2 ))!
    # That's O(n * 4^n), exact and super fast for n <= 6!
    dim = 1 << n
    def avg_pauli_weight_of_op(O: np.ndarray) -> float:
        Ot = O.reshape([2] * n + [2] * n)
        w = 0.0
        for q in range(n):
            # Trace out qubit q: sum_s O[..., s, ..., s, ...]
            tr_q = np.trace(Ot, axis1=q, axis2=q + n)
            # Squared Frobenius norm of Tr_q(O)
            norm2 = float(np.real(np.vdot(tr_q, tr_q)))
            # Since Tr(O^2) = dim and Tr_q(I_q \otimes R) = 2R, coeff on I_q is norm2 / (2*dim)
            p_I = norm2 / (2.0 * dim)
            w += 1.0 - p_I
        return w

    Udag = U.conj().T
    w_a0bj = []
    w2_weight_sum = 0.0
    for a in (1, 2, 3):
        ax = 1 if (a & 1) else 0
        az = 1 if (a & 2) else 0
        for j in range(1, n):
            bit = 1 << j
            for b in (1, 2, 3):
                bx = ax | (bit if (b & 1) else 0)
                bz = az | (bit if (b & 2) else 0)
                P = pauli_mat(bx, bz)
                O = U @ P @ Udag
                w_a0bj.append(avg_pauli_weight_of_op(O))

    w_p0 = [avg_pauli_weight_of_op(U @ pauli_mat(1 if (p & 1) else 0, 1 if (p & 2) else 0) @ Udag) for p in (1, 2, 3)]
    w_zj = [avg_pauli_weight_of_op(U @ pauli_mat(0, 1 << j) @ Udag) for j in range(1, n)]
    return {
        "avg_w_P0": float(np.mean(w_p0)),
        "avg_w_Zj": float(np.mean(w_zj)),
        "avg_w_A0Bj": float(np.mean(w_a0bj)),
        "normalized_avg_w_A0Bj": float(np.mean(w_a0bj)) / n,
    }


def self_test() -> None:
    """Verify baseline anchored domain-wall values from Paper 4 Table tab:witness."""
    expected = {
        4: (6, [(3, 3)]),
        5: (7, [(4, 3), (3, 4)]),
        6: (8, [(5, 3), (4, 4), (3, 5)]),
        7: (10, [(6, 4), (5, 5), (4, 6)]),
        8: (11, [(7, 4), (6, 5), (5, 6), (4, 7)]),
    }
    for n, (exp_sum, exp_pairs) in expected.items():
        gb = family_anchored_dw(n, build_matrix=(n <= 6))
        gb.cliff.verify_symplectic()
        # Check pullback formulas from Paper 4 Eq. (eq:masks)
        for i in range(1, n):
            px, pz = gb.cliff.pullback(0, 1 << i)
            assert px == 0 and pz == ((1 << (i - 1)) | (1 << i)), f"Z' pullback mismatch at n={n}, i={i}"
        res = solve_exact_pauli_tradeoff(gb.cliff)
        assert res["max_sum"] == exp_sum, f"n={n}: got {res['max_sum']}, expected {exp_sum}"
        assert res["pareto_pairs"] == exp_pairs, f"n={n}: got {res['pareto_pairs']}, expected {exp_pairs}"
        if n <= 6:
            U = gb.matrix()
            k1_exp, k2_exp = exp_pairs[0]
            w = res["witnesses"][exp_pairs[0]]
            psi = make_stabilizer_state_from_witness(gb.cliff, w, U)
            stats = holevo_pair_sum(psi, U, n, SPHERE_PTS_FINE)
            assert stats["H1"] > 0.9 and stats["H2"] > 0.9, f"Entropy fail: {stats}"
            r0_1 = int(np.sum(stats["chi1"] >= stats["H1"] - 1e-6))
            r0_2 = int(np.sum(stats["chi2"] >= stats["H2"] - 1e-6))
            assert r0_1 == k1_exp and r0_2 == k2_exp, f"R0 mismatch at n={n}: got ({r0_1},{r0_2}), expected ({k1_exp},{k2_exp}), stats={stats}"
    print("SELF-TEST PASSED: anchored_dw matches Paper 4 for n=4..8 (exact Pauli tradeoff + matrix witness verification).")


if __name__ == "__main__":
    self_test()
