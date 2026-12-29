"""Deep-dive checks on:
1. Landmark 3 Theorem 3: U_dw vs U_dw^dag conjugation direction & whether c2(t) == 0 for both!
2. Landmark 1 Theorem 4: High-precision check of I_acc >= g(chi) (no grid error) + mixed/asymmetric edge cases.
"""
import math
import numpy as np

I2 = np.eye(2, dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)

def kron_list(ops):
    out = ops[0]
    for o in ops[1:]:
        out = np.kron(out, o)
    return out

def ptrace(psi, n, keep):
    keep = sorted(keep)
    drop = [i for i in range(n) if i not in keep]
    t = psi.reshape((2,) * n)
    t = np.transpose(t, keep + drop)
    mat = t.reshape(1 << len(keep), 1 << len(drop))
    return mat @ mat.conj().T

print("=== Check Landmark 3 Theorem 3: U_dw vs U_dw^dag ===")
for n in [2, 3, 4, 5]:
    D = 1 << n
    # U_dw |x> = |y> with y_0 = x_0, y_i = x_{i-1} ^ x_i
    U_dw = np.zeros((D, D), dtype=complex)
    for x in range(D):
        bits = [(x >> (n - 1 - i)) & 1 for i in range(n)]
        ybits = [bits[0]] + [bits[i - 1] ^ bits[i] for i in range(1, n)]
        y = 0
        for b in ybits:
            y = (y << 1) | b
        U_dw[y, x] = 1.0

    def Z_on(i):
        return kron_list([SZ if k == i else I2 for k in range(n)])

    H_star = sum(Z_on(0) @ Z_on(j) for j in range(1, n))
    H_expected = Z_on(1) + sum(Z_on(0) @ Z_on(j - 1) @ Z_on(j) for j in range(2, n))

    H_fwd = U_dw @ H_star @ U_dw.conj().T
    H_rev = U_dw.conj().T @ H_star @ U_dw

    match_fwd = np.allclose(H_fwd, H_expected)
    match_rev = np.allclose(H_rev, H_expected)

    psi0 = np.ones(D, dtype=complex) / math.sqrt(D)
    max_err_fwd = 0.0
    max_err_rev = 0.0
    for t in [0.123, math.pi / 4, math.pi / 2, 1.987]:
        # Frame 2 state = U_dw e^{-i H_star t} |+>^n = e^{-i H_fwd t} |+>^n
        psi_fwd = np.exp(-1j * t * np.diag(H_fwd)) * psi0
        psi_rev = np.exp(-1j * t * np.diag(H_rev)) * psi0
        for j in range(1, n):
            r0j = ptrace(psi_fwd, n, [0, j])
            r0 = ptrace(psi_fwd, n, [0])
            rj = ptrace(psi_fwd, n, [j])
            max_err_fwd = max(max_err_fwd, float(np.linalg.norm(r0j - np.kron(r0, rj))))

            r0j = ptrace(psi_rev, n, [0, j])
            r0 = ptrace(psi_rev, n, [0])
            rj = ptrace(psi_rev, n, [j])
            max_err_rev = max(max_err_rev, float(np.linalg.norm(r0j - np.kron(r0, rj))))

    print(f"n={n}: U H U^dag == expected? {match_fwd} (max non-prod={max_err_fwd:.2e}) | "
          f"U^dag H U == expected? {match_rev} (max non-prod={max_err_rev:.2e})")
    if n == 3:
        print("  At n=3, diag terms of U_dw H_star U_dw^dag:")
        # express in Z basis using Walsh-Hadamard
        d = np.real(np.diag(H_fwd))
        for mask in range(D):
            # coeff of Z^mask
            chi = np.array([1.0 if bin(mask & x).count("1") % 2 == 0 else -1.0 for x in range(D)])
            c = np.dot(d, chi) / D
            if abs(c) > 1e-12:
                s = "".join(f"Z_{i}" for i in range(n) if (mask >> (n - 1 - i)) & 1)
                print(f"    {c:+.1f} * {s}")
