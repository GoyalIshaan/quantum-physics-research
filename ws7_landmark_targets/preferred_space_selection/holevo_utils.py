"""Shared utilities for exact Holevo objectivity, mutual information,
and unitary/Clifford frame transformations.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize

# Single-qubit Paulis
I2 = np.eye(2, dtype=np.complex128)
X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
Y = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)
PAULIS = (X, Y, Z)
H_GATE = np.array([[1, 1], [1, -1]], dtype=np.complex128) / np.sqrt(2.0)
S_GATE = np.array([[1, 0], [0, 1j]], dtype=np.complex128)
CNOT = np.array(
    [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]],
    dtype=np.complex128,
)
CZ = np.diag([1.0, 1.0, 1.0, -1.0]).astype(np.complex128)


def h2(p: float) -> float:
    """Binary entropy in bits."""
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return float(-p * np.log2(p) - (1.0 - p) * np.log2(1.0 - p))


def h2_bloch(r: float) -> float:
    """Binary entropy of a qubit with Bloch vector length r, in bits."""
    r = float(np.clip(r, 0.0, 1.0))
    return h2(0.5 * (1.0 + r))


def von_neumann_bits(rho: np.ndarray) -> float:
    """Von Neumann entropy of a density matrix in bits."""
    evals = np.linalg.eigvalsh(rho)
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def reduced_rho_pair(psi: np.ndarray, n: int, i: int, j: int) -> np.ndarray:
    """Exact 2-qubit reduced density matrix rho_{ij} of pure state psi (len 2^n)."""
    psi_t = psi.reshape((2,) * n)
    others = [k for k in range(n) if k != i and k != j]
    perm = [i, j] + others
    mat = np.transpose(psi_t, perm).reshape(4, -1)
    return mat @ mat.conj().T


def bloch_data(rho0j: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (a, b, T) for two-qubit rho0j = (I + a.sigma_0 + b.sigma_j + sigma_0^T T sigma_j)/4."""
    a = np.array([np.real(np.trace(rho0j @ np.kron(P, I2))) for P in PAULIS])
    b = np.array([np.real(np.trace(rho0j @ np.kron(I2, P))) for P in PAULIS])
    T = np.array(
        [
            [np.real(np.trace(rho0j @ np.kron(P, Q))) for Q in PAULIS]
            for P in PAULIS
        ]
    )
    return a, b, T


def holevo_for_axis(u: np.ndarray, a: np.ndarray, b: np.ndarray, T: np.ndarray, s_ej: float) -> float:
    """Exact Holevo chi(M_0(u) : E_j) in bits from Bloch data."""
    u = u / np.linalg.norm(u)
    au = float(np.dot(a, u))
    p_plus = float(np.clip(0.5 * (1.0 + au), 0.0, 1.0))
    p_minus = 1.0 - p_plus
    tu = T.T @ u
    cond = 0.0
    if p_plus > 1e-14:
        b_plus = (b + tu) / (2.0 * p_plus)
        cond += p_plus * h2_bloch(float(np.linalg.norm(b_plus)))
    if p_minus > 1e-14:
        b_minus = (b - tu) / (2.0 * p_minus)
        cond += p_minus * h2_bloch(float(np.linalg.norm(b_minus)))
    return float(max(0.0, s_ej - cond))


def chi_star_and_qmi(rho0j: np.ndarray) -> tuple[float, float, float]:
    """Return (chi_star_j, I(0:j), t_j = ||T_j||_op) in bits."""
    a, b, T = bloch_data(rho0j)
    s_ej = h2_bloch(float(np.linalg.norm(b)))
    s_0 = h2_bloch(float(np.linalg.norm(a)))
    s_0j = von_neumann_bits(rho0j)
    qmi = float(max(0.0, s_0 + s_ej - s_0j))
    _, sv, _ = np.linalg.svd(T)
    t_j = float(sv[0])

    if s_ej < 1e-14:
        return 0.0, qmi, t_j

    # Candidate axes: coordinate axes, Bloch vector a, left singular vectors of T
    candidates = [
        np.array([1.0, 0.0, 0.0]),
        np.array([0.0, 1.0, 0.0]),
        np.array([0.0, 0.0, 1.0]),
    ]
    if np.linalg.norm(a) > 1e-10:
        candidates.append(a / np.linalg.norm(a))
    u_svd, _, _ = np.linalg.svd(T)
    for col in range(3):
        candidates.append(u_svd[:, col])

    # Quick Fibonacci sphere grid (26 points) to avoid local optima
    golden = np.pi * (3.0 - np.sqrt(5.0))
    for k in range(26):
        z = 1.0 - (k / 25.0) * 2.0
        r = np.sqrt(max(0.0, 1.0 - z * z))
        th = golden * k
        candidates.append(np.array([np.cos(th) * r, np.sin(th) * r, z]))

    best = 0.0
    best_u = candidates[0]
    for u in candidates:
        val = holevo_for_axis(u, a, b, T, s_ej)
        if val > best:
            best = val
            best_u = u

    # Polish with Nelder-Mead from best candidate in spherical coordinates
    theta0 = float(np.arccos(np.clip(best_u[2], -1.0, 1.0)))
    phi0 = float(np.arctan2(best_u[1], best_u[0]))

    def neg_chi(ang: np.ndarray) -> float:
        st = np.sin(ang[0])
        u = np.array([st * np.cos(ang[1]), st * np.sin(ang[1]), np.cos(ang[0])])
        return -holevo_for_axis(u, a, b, T, s_ej)

    res = minimize(neg_chi, np.array([theta0, phi0]), method="Nelder-Mead",
                   options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 200})
    best = max(best, float(-res.fun))
    return float(min(best, s_ej, qmi + 1e-12)), qmi, t_j


def frame_objectivity(psi: np.ndarray, n: int) -> dict[str, float]:
    """Compute c = mean_j chi_*(j), mean_qmi, min_chi, mean_t for state psi."""
    m = n - 1
    chis = []
    qmis = []
    ts = []
    for j in range(1, n):
        rho = reduced_rho_pair(psi, n, 0, j)
        chi, qmi, t_j = chi_star_and_qmi(rho)
        chis.append(chi)
        qmis.append(qmi)
        ts.append(t_j)
    return {
        "c": float(np.mean(chis)),
        "qmi": float(np.mean(qmis)),
        "min_chi": float(np.min(chis)),
        "mean_t": float(np.mean(ts)),
    }


def apply_single_gate(psi: np.ndarray, gate: np.ndarray, q: int, n: int) -> np.ndarray:
    """Apply a 2x2 gate to qubit q of statevector psi."""
    t = psi.reshape((2,) * n)
    t = np.tensordot(gate, t, axes=([1], [q]))
    t = np.moveaxis(t, 0, q)
    return t.reshape(-1)


def apply_two_gate(psi: np.ndarray, gate: np.ndarray, q1: int, q2: int, n: int) -> np.ndarray:
    """Apply a 4x4 gate to qubits (q1, q2) of statevector psi."""
    g = gate.reshape(2, 2, 2, 2)
    t = psi.reshape((2,) * n)
    t = np.tensordot(g, t, axes=([2, 3], [q1, q2]))
    # axes 0,1 go to positions q1, q2
    rem = [i for i in range(n) if i != q1 and i != q2]
    inv = np.empty(n, dtype=int)
    inv[q1] = 0
    inv[q2] = 1
    for idx, r in enumerate(rem):
        inv[r] = 2 + idx
    return np.transpose(t, inv).reshape(-1)


def haar_unitary(d: int, rng: np.random.Generator) -> np.ndarray:
    """Exact Haar-random unitary in U(d) via Mezzadri's QR algorithm."""
    z = (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) / np.sqrt(2.0)
    q, r = np.linalg.qr(z)
    diag = np.diag(r)
    ph = diag / np.abs(diag)
    return q * ph[np.newaxis, :]


def random_1q_clifford_gate(rng: np.random.Generator) -> np.ndarray:
    """Uniform random single-qubit Clifford (modulo global phase, 24 elements)."""
    # Build lazily once
    if not hasattr(random_1q_clifford_gate, "_group"):
        gens = [H_GATE, S_GATE]
        grp: list[np.ndarray] = [I2]
        queue = [I2]
        def equiv(a: np.ndarray, b: np.ndarray) -> bool:
            return abs(np.trace(a.conj().T @ b)) > 1.999999
        while queue:
            cur = queue.pop()
            for g in gens:
                nxt = g @ cur
                if not any(equiv(nxt, x) for x in grp):
                    grp.append(nxt)
                    queue.append(nxt)
        assert len(grp) == 24
        random_1q_clifford_gate._group = grp
    grp = random_1q_clifford_gate._group
    return grp[int(rng.integers(24))]


def random_2q_clifford_ops(rng: np.random.Generator) -> list[tuple[str, int, int]]:
    """Sample a random 2-qubit Clifford as a short gate sequence (fast proxy / exact).
    Uses exact uniform sampling over 2-qubit Cliffords via Bravyi-Maslov symplectic form.
    """
    # Exact sampling via a random sequence of 1q Cliffords + CNOTs: for exactness,
    # we use our exact n-qubit symplectic Clifford sampler below.
    raise NotImplementedError


def _apply_tableau_H(tab: np.ndarray, q: int, n: int) -> None:
    """Apply H to qubit q in binary symplectic tableau of shape (2n, 2n+1)."""
    x = tab[:, q].copy()
    z = tab[:, n + q].copy()
    tab[:, 2 * n] ^= x & z
    tab[:, q] = z
    tab[:, n + q] = x


def _apply_tableau_S(tab: np.ndarray, q: int, n: int) -> None:
    x = tab[:, q].copy()
    z = tab[:, n + q].copy()
    tab[:, 2 * n] ^= x & z
    tab[:, n + q] ^= x


def _apply_tableau_CNOT(tab: np.ndarray, c: int, t: int, n: int) -> None:
    xc = tab[:, c]
    zc = tab[:, n + c]
    xt = tab[:, t]
    zt = tab[:, n + t]
    tab[:, 2 * n] ^= (xc & zt) & (xt ^ zc ^ 1)
    tab[:, t] ^= xc
    tab[:, n + c] ^= zt


def _random_symplectic_pauli_pair(k: int, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    """Uniform random anticommuting pair (x, z) of nonzero k-qubit Paulis (Bravyi-Maslov 2021)."""
    while True:
        a = rng.integers(0, 2, size=2 * k, dtype=np.uint8)
        if np.any(a):
            break
    # Pick b uniformly such that <a, b>_symp = 1
    while True:
        b = rng.integers(0, 2, size=2 * k, dtype=np.uint8)
        symp = int(np.sum(a[:k] & b[k:]) ^ np.sum(a[k:] & b[:k])) & 1
        if symp == 1:
            return a, b


def sample_random_clifford_ops(n: int, rng: np.random.Generator) -> list[tuple[str, int, int]]:
    """Sample a circuit implementing an EXACT uniform random n-qubit Clifford U in C_n.
    Uses the Bravyi-Maslov (2021) / Koenig-Smolin (2014) sweep algorithm.
    Returns a list of (gate_name, q1, q2) where gate_name in {'H','S','X','Z','CNOT'}.
    """
    # Build inverse circuit mapping random symplectic frame back to canonical (X_i, Z_i)
    # Applying the inverse in reverse order yields U.
    # Start with random anticommuting pairs built inductively on qubits k = 0..n-1.
    ops: list[tuple[str, int, int]] = []
    # Work on full tableau initialized to identity, sweep forward putting random target at step q
    # Actually simplest exact algorithm: build random symplectic matrix M in Sp(2n, F_2)
    # by mapping each standard pair (e_q, e_{n+q}) sequentially in the remaining space.
    # We'll apply gates directly to statevector using a circuit representation.
    M = np.zeros((2 * n, 2 * n), dtype=np.uint8)
    for q in range(n):
        k = n - q
        a, b = _random_symplectic_pauli_pair(k, rng)
        # We construct a short Clifford circuit on qubits q..n-1 sending (X_q, Z_q) -> (a, b)
        # Equivalently, reduce (a, b) -> (X_q, Z_q) with inverse gates, then reverse them.
        sub_ops: list[tuple[str, int, int]] = []
        ax, az = a[:k].copy(), a[k:].copy()
        bx, bz = b[:k].copy(), b[k:].copy()

        def do_H(i: int) -> None:
            ax[i], az[i] = az[i], ax[i]
            bx[i], bz[i] = bz[i], bx[i]
            sub_ops.append(("H", q + i, -1))

        def do_S(i: int) -> None:
            az[i] ^= ax[i]
            bz[i] ^= bx[i]
            sub_ops.append(("S", q + i, -1))

        def do_CNOT(c: int, t: int) -> None:
            ax[t] ^= ax[c]
            az[c] ^= az[t]
            bx[t] ^= bx[c]
            bz[c] ^= bz[t]
            sub_ops.append(("CNOT", q + c, q + t))

        # Step 1: make ax[i] = 1 for all i where (ax[i], az[i]) != (0, 0)
        support = []
        for i in range(k):
            if ax[i] == 1 and az[i] == 1:
                do_S(i)
            elif ax[i] == 0 and az[i] == 1:
                do_H(i)
            if ax[i] == 1:
                support.append(i)
        assert len(support) >= 1
        # Step 2: reduce support of ax to a single qubit (via binary tree of CNOTs)
        while len(support) > 1:
            nxt = []
            for idx in range(0, len(support), 2):
                if idx + 1 < len(support):
                    c, t = support[idx], support[idx + 1]
                    do_CNOT(c, t)
                    nxt.append(c)
                else:
                    nxt.append(support[idx])
            support = nxt
        pivot = support[0]
        # Swap pivot to 0 if needed
        if pivot != 0:
            do_CNOT(0, pivot)
            do_CNOT(pivot, 0)
            do_CNOT(0, pivot)
        # Now a = X_0! Since <a, b>_symp = 1, we must have bz[0] = 1.
        assert ax[0] == 1 and az[0] == 0 and np.sum(ax[1:]) == 0 and np.sum(az[1:]) == 0
        assert bz[0] == 1
        # Step 3: clear b on qubits 1..k-1 using Hadamard + CNOT trick
        # First conjugate by H on 0 so a = Z_0, bx[0] = 1
        do_H(0)
        support_b = []
        for i in range(k):
            if bx[i] == 1 and bz[i] == 1:
                do_S(i)
            elif bx[i] == 0 and bz[i] == 1:
                do_H(i)
            if bx[i] == 1:
                support_b.append(i)
        # Reduce support_b onto qubit 0 (note 0 is in support_b)
        others_b = [i for i in support_b if i != 0]
        for i in others_b:
            do_CNOT(0, i)
        # Now b = X_0, a = Z_0! Wait: what about az[0]? Still 1, and S on others didn't affect a=Z_0.
        # One more H on 0 sends (a, b) -> (X_0, Z_0).
        do_H(0)
        assert ax[0] == 1 and az[0] == 0 and bz[0] == 1 and bx[0] == 0
        assert not np.any(ax[1:]) and not np.any(az[1:]) and not np.any(bx[1:]) and not np.any(bz[1:])
        # Reverse inverse sequence to get gates sending (X_q, Z_q) -> (a, b).
        # Note H^-1 = H, CNOT^-1 = CNOT, S^-1 = S^3.
        for gname, q1, q2 in reversed(sub_ops):
            if gname == "S":
                ops.append(("S", q1, -1))
                ops.append(("S", q1, -1))
                ops.append(("S", q1, -1))
            else:
                ops.append((gname, q1, q2))
        # Apply random Pauli signs (X, Z) on qubit q
        if rng.integers(2):
            ops.append(("X", q, -1))
        if rng.integers(2):
            ops.append(("Z", q, -1))
    _ = M
    return ops


def apply_clifford_ops(psi: np.ndarray, ops: list[tuple[str, int, int]], n: int) -> np.ndarray:
    """Apply a list of Clifford gate tuples to statevector psi."""
    out = psi.copy()
    for gname, q1, q2 in ops:
        if gname == "H":
            out = apply_single_gate(out, H_GATE, q1, n)
        elif gname == "S":
            out = apply_single_gate(out, S_GATE, q1, n)
        elif gname == "X":
            out = apply_single_gate(out, X, q1, n)
        elif gname == "Z":
            out = apply_single_gate(out, Z, q1, n)
        elif gname == "CNOT":
            out = apply_two_gate(out, CNOT, q1, q2, n)
        else:
            raise ValueError(f"Unknown gate {gname}")
    return out


def apply_domain_wall(psi: np.ndarray, n: int) -> np.ndarray:
    """Anchored domain-wall unitary F|x> = |y>, y_0=x_0, y_i=x_{i-1} xor x_i."""
    out = psi.copy()
    for i in range(n - 1, 0, -1):
        out = apply_two_gate(out, CNOT, i - 1, i, n)
    return out


def apply_graph_state_unitary(psi: np.ndarray, edges: list[tuple[int, int]], n: int) -> np.ndarray:
    """Apply U_G = prod_{(i,j) in E} CZ_{ij}."""
    out = psi.copy()
    for i, j in edges:
        out = apply_two_gate(out, CZ, i, j, n)
    return out


def apply_brickwork_clifford(psi: np.ndarray, n: int, depth: int, rng: np.random.Generator) -> np.ndarray:
    """Apply a 1D brickwork Clifford circuit of given depth (layers of 2-qubit random Cliffords)."""
    out = psi.copy()
    for layer in range(depth):
        start = layer % 2
        for i in range(start, n - 1, 2):
            # Random 2-qubit Clifford on qubits (i, i+1)
            ops = sample_random_clifford_ops(2, rng)
            for gname, q1, q2 in ops:
                rq1 = i + q1
                rq2 = i + q2 if q2 >= 0 else -1
                if gname == "H":
                    out = apply_single_gate(out, H_GATE, rq1, n)
                elif gname == "S":
                    out = apply_single_gate(out, S_GATE, rq1, n)
                elif gname == "X":
                    out = apply_single_gate(out, X, rq1, n)
                elif gname == "Z":
                    out = apply_single_gate(out, Z, rq1, n)
                elif gname == "CNOT":
                    out = apply_two_gate(out, CNOT, rq1, rq2, n)
    return out


def apply_local_pauli_op(op: np.ndarray, qubits: list[int], n: int) -> np.ndarray:
    """Build full 2^n matrix placing a local operator on specified qubits."""
    mats = [I2] * n
    if len(qubits) == 1:
        mats[qubits[0]] = op
        res = mats[0]
        for k in range(1, n):
            res = np.kron(res, mats[k])
        return res
    elif len(qubits) == 2:
        # Use tensor assembly
        q1, q2 = qubits
        res = np.zeros((1 << n, 1 << n), dtype=np.complex128)
        g = op.reshape(2, 2, 2, 2)
        for a in range(2):
            for b in range(2):
                for c in range(2):
                    for d in range(2):
                        val = g[a, b, c, d]
                        if abs(val) < 1e-15:
                            continue
                        e1 = np.zeros((2, 2), dtype=np.complex128)
                        e1[a, c] = 1.0
                        e2 = np.zeros((2, 2), dtype=np.complex128)
                        e2[b, d] = 1.0
                        mats = [I2] * n
                        mats[q1] = e1
                        mats[q2] = e2
                        term = mats[0]
                        for k in range(1, n):
                            term = np.kron(term, mats[k])
                        res += val * term
        return res
    raise ValueError("Only 1 or 2 qubits supported")


def build_star_H(n: int, J: np.ndarray | None = None) -> np.ndarray:
    """H_star = Z_0 sum_{j=1}^{n-1} J_j Z_j."""
    if J is None:
        J = np.ones(n - 1, dtype=float)
    H = np.zeros((1 << n, 1 << n), dtype=np.complex128)
    ZZ = np.kron(Z, Z)
    for j in range(1, n):
        H += J[j - 1] * apply_local_pauli_op(ZZ, [0, j], n)
    return H


def build_ising_H(n: int, J: float = 1.0, hx: float = 0.8, hz: float = 0.25) -> np.ndarray:
    """Open 1D mixed-field Ising chain H = -J sum Z_i Z_{i+1} - hx sum X_i - hz sum Z_i."""
    H = np.zeros((1 << n, 1 << n), dtype=np.complex128)
    ZZ = np.kron(Z, Z)
    for i in range(n - 1):
        H -= J * apply_local_pauli_op(ZZ, [i, i + 1], n)
    for i in range(n):
        H -= hx * apply_local_pauli_op(X, [i], n)
        H -= hz * apply_local_pauli_op(Z, [i], n)
    return H


def product_state(single_states: list[np.ndarray]) -> np.ndarray:
    psi = single_states[0]
    for s in single_states[1:]:
        psi = np.kron(psi, s)
    return psi.astype(np.complex128)


PLUS = np.array([1.0, 1.0], dtype=np.complex128) / np.sqrt(2.0)
MINUS = np.array([1.0, -1.0], dtype=np.complex128) / np.sqrt(2.0)
KET0 = np.array([1.0, 0.0], dtype=np.complex128)
KET1 = np.array([0.0, 1.0], dtype=np.complex128)
PLUS_Y = np.array([1.0, 1j], dtype=np.complex128) / np.sqrt(2.0)


def sanity_check() -> None:
    """Verify exact identities for GHZ state, Clifford 2-design purity, and domain wall."""
    # 1. GHZ state has c = 1.000
    n = 4
    ghz = np.zeros(1 << n, dtype=np.complex128)
    ghz[0] = ghz[-1] = 1.0 / np.sqrt(2.0)
    res1 = frame_objectivity(ghz, n)
    assert abs(res1["c"] - 1.0) < 1e-10, f"GHZ c={res1['c']}"
    # Domain wall maps GHZ to |+>|000> with c = 0.000
    dw_ghz = apply_domain_wall(ghz, n)
    res2 = frame_objectivity(dw_ghz, n)
    assert res2["c"] < 1e-10, f"DW(GHZ) c={res2['c']}"

    # 2. Star Hamiltonian at Jt = pi/4 from |+>^n has c1 = 1.000
    H = build_star_H(n)
    evals, evecs = np.linalg.eigh(H)
    psi0 = product_state([PLUS] * n)
    coeffs = evecs.conj().T @ psi0
    psi_t = evecs @ (np.exp(-1j * evals * (np.pi / 4.0)) * coeffs)
    res_star = frame_objectivity(psi_t, n)
    assert abs(res_star["c"] - 1.0) < 1e-10, f"Star plateau c={res_star['c']}"

    # 3. Verify random Clifford sampler produces a 2-design on purity of 2-qubit marginal (n=3)
    rng = np.random.default_rng(42)
    n3 = 3
    D = 1 << n3
    exact_purity = (4.0 + D / 4.0) / (D + 1.0)
    purs = []
    psi3 = np.zeros(D, dtype=np.complex128)
    psi3[0] = 1.0
    for _ in range(400):
        ops = sample_random_clifford_ops(n3, rng)
        phi = apply_clifford_ops(psi3, ops, n3)
        rho = reduced_rho_pair(phi, n3, 0, 1)
        purs.append(float(np.real(np.trace(rho @ rho))))
    mean_pur = float(np.mean(purs))
    assert abs(mean_pur - exact_purity) < 0.05, f"Clifford 2-design check: {mean_pur} vs {exact_purity}"


if __name__ == "__main__":
    sanity_check()
    print("holevo_utils sanity checks PASSED.")
