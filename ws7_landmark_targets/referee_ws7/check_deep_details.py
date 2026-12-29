"""Check exact c2(t) for H_rev = U_dw^dag H_star U_dw and exact I_acc >= g(chi) via golden-section."""
import math
import numpy as np

I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)

def kron_list(ops):
    out = ops[0]
    for o in ops[1:]:
        out = np.kron(out, o)
    return out

def vn_entropy(rho):
    ev = np.linalg.eigvalsh(rho)
    ev = np.clip(ev, 0.0, 1.0)
    ev = ev[ev > 1e-15]
    return float(-np.sum(ev * np.log2(ev)))

def ptrace(psi, n, keep):
    keep = sorted(keep)
    drop = [i for i in range(n) if i not in keep]
    t = psi.reshape((2,) * n)
    t = np.transpose(t, keep + drop)
    mat = t.reshape(1 << len(keep), 1 << len(drop))
    return mat @ mat.conj().T

def chi_axis(rho_0j, u):
    u = u / np.linalg.norm(u)
    sig = u[0] * SX + u[1] * SY + u[2] * SZ
    P0 = 0.5 * (I2 + sig)
    P1 = 0.5 * (I2 - sig)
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

print("=== Exact c2(t) for H_rev = U_dw^dag H_star U_dw at n=3, Jt=pi/4 ===")
n = 3
D = 1 << n
def Z_on(i):
    return kron_list([SZ if k == i else I2 for k in range(n)])
H_rev = Z_on(1) + Z_on(0) @ Z_on(1) @ Z_on(2)
psi0 = np.ones(D, dtype=complex) / math.sqrt(D)
for t in [math.pi / 4, math.pi / 3, math.pi / 2]:
    psi_t = np.exp(-1j * t * np.diag(H_rev)) * psi0
    # Check both j=1 and j=2
    vals = []
    for j in range(1, n):
        r0j = ptrace(psi_t, n, [0, j])
        best = max(chi_axis(r0j, np.array(u, dtype=float)) for u in [(1,0,0),(0,1,0),(0,0,1)])
        vals.append(best)
    print(f"  Jt={t:.4f}: chi(0:E_1)={vals[0]:.6f}, chi(0:E_2)={vals[1]:.6f}, c2_rev={np.mean(vals):.6f}")
    # Also print quantum mutual info I(0:E_2)
    r02 = ptrace(psi_t, n, [0, 2])
    r0 = ptrace(psi_t, n, [0])
    r2 = ptrace(psi_t, n, [2])
    mi = vn_entropy(r0) + vn_entropy(r2) - vn_entropy(r02)
    print(f"           I(0:E_2)={mi:.6f}")

print("\n=== High-precision check of I_acc >= g(chi) for pure symmetric near phi=pi ===")
def h2(p):
    p = float(np.clip(p, 0.0, 1.0))
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -(p * math.log2(p) + (1.0 - p) * math.log2(1.0 - p))

def h_r(r):
    return h2(0.5 * (1.0 + float(np.clip(r, 0.0, 1.0))))

def h_inv(y):
    y = float(np.clip(y, 0.0, 1.0))
    lo, hi = 0.0, 1.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if h_r(mid) > y:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def g_curve(chi):
    r = h_inv(chi)
    return 1.0 - h_r(math.sqrt(max(0.0, 1.0 - r * r)))

def exact_iacc_symmetric_pure(phi):
    # Optimal measurement for symmetric pure states at angle phi is along bisector-perp:
    # r0 = (cos(phi/2), sin(phi/2)), r1 = (cos(phi/2), -sin(phi/2)), measure along y-axis (0,1).
    # p(0|0) = (1 + sin(phi/2))/2, p(0|1) = (1 - sin(phi/2))/2
    s = math.sin(0.5 * phi)
    c = math.cos(0.5 * phi)
    chi = h_r(c)
    iacc = 1.0 - h_r(s)
    return chi, iacc, g_curve(chi)

max_err = 0.0
for phi in [0.001, 0.01, 0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.1098593944626236, 3.14]:
    chi, iacc, g = exact_iacc_symmetric_pure(phi)
    max_err = max(max_err, abs(iacc - g))
print(f"  Max |I_acc - g(chi)| on exact symmetric pure formula: {max_err:.3e}")

print("\n=== Note on exact Theorem 3 formula for U_dw H_star U_dw^dag (n=3,4,5) ===")
for n in [3, 4, 5]:
    D = 1 << n
    U_dw = np.zeros((D, D), dtype=complex)
    for x in range(D):
        bits = [(x >> (n - 1 - i)) & 1 for i in range(n)]
        ybits = [bits[0]] + [bits[i - 1] ^ bits[i] for i in range(1, n)]
        y = 0
        for b in ybits:
            y = (y << 1) | b
        U_dw[y, x] = 1.0
    def Z_on_n(i):
        return kron_list([SZ if k == i else I2 for k in range(n)])
    H_star = sum(Z_on_n(0) @ Z_on_n(j) for j in range(1, n))
    H_fwd = U_dw @ H_star @ U_dw.conj().T
    H_true = sum(kron_list([SZ if 1 <= k <= j else I2 for k in range(n)]) for j in range(1, n))
    print(f"  n={n}: U_dw H_star U_dw^dag == J * sum_{{j=1}}^{{m}} Z_1...Z_j ? {np.allclose(H_fwd, H_true)}")
