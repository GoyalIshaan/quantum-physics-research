"""Compute the exact lower envelope g(chi) = inf I_acc for single-qubit binary ensembles,
check whether symmetric pure states achieve it, and compute the implied Haar-random
ceiling on c1 + c2 via Maassen-Uffink."""

import math
import numpy as np
from scipy.optimize import minimize


def h_scalar(r: float) -> float:
    r = max(0.0, min(1.0, float(r)))
    if r >= 1.0 - 1e-15:
        return 0.0
    if r <= 1e-15:
        return 1.0
    p = 0.5 * (1.0 + r)
    q = 1.0 - p
    return -(p * math.log2(p) + q * math.log2(q))


def i_acc_binary_qubit(p: float, b1: np.ndarray, b2: np.ndarray, n_angles: int = 360) -> float:
    """Exact projective accessible information I_acc for 2-state qubit ensemble in xz-plane."""
    # Any 2 Bloch vectors lie in a 2D plane -> maximize over circle
    b = p * b1 + (1.0 - p) * b2
    thetas = np.linspace(0.0, math.pi, n_angles, endpoint=False)
    vs = np.stack([np.cos(thetas), np.sin(thetas)], axis=1)
    vb = np.clip(np.abs(vs @ b), 0.0, 1.0)
    vb1 = np.clip(np.abs(vs @ b1), 0.0, 1.0)
    vb2 = np.clip(np.abs(vs @ b2), 0.0, 1.0)
    best = 0.0
    for i in range(n_angles):
        val = h_scalar(vb[i]) - p * h_scalar(vb1[i]) - (1.0 - p) * h_scalar(vb2[i])
        if val > best:
            best = val
    return best


def sym_pure_curve(chi_target: float) -> tuple[float, float]:
    """For symmetric pure qubit states (p=0.5, |b1|=|b2|=1, overlap c=cos(theta/2)):
    chi = h_scalar(c), I_acc = 1 - h_scalar(sqrt(1 - c^2)).
    Returns (c, I_acc)."""
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if h_scalar(mid) > chi_target:
            lo = mid
        else:
            hi = mid
    c = 0.5 * (lo + hi)
    iacc = 1.0 - h_scalar(math.sqrt(max(0.0, 1.0 - c * c)))
    return c, iacc


def main() -> None:
    rng = np.random.default_rng(2026)

    # 1. Compare symmetric pure-state curve against 20,000 random binary qubit ensembles
    # (including asymmetric p in (0, 0.5], mixed states, and nearly pure states).
    bins = np.linspace(0.05, 0.95, 19)
    bin_min_iacc = np.full(len(bins) - 1, 1.0)
    bin_worst_info = [None] * (len(bins) - 1)

    for trial in range(20000):
        if trial < 10000:
            # Emphasize pure states & arbitrary p
            p = float(10.0 ** rng.uniform(-2.0, math.log10(0.5)))
            r1 = 1.0 if trial % 2 == 0 else float(rng.uniform(0.5, 1.0))
            r2 = 1.0 if trial % 2 == 0 else float(rng.uniform(0.5, 1.0))
        else:
            p = float(rng.uniform(0.01, 0.5))
            r1 = float(rng.uniform(0.0, 1.0))
            r2 = float(rng.uniform(0.0, 1.0))
        th = float(rng.uniform(0.0, math.pi))
        b1 = np.array([r1, 0.0])
        b2 = np.array([r2 * math.cos(th), r2 * math.sin(th)])
        b = p * b1 + (1.0 - p) * b2
        chi = h_scalar(np.linalg.norm(b)) - p * h_scalar(r1) - (1.0 - p) * h_scalar(r2)
        if chi < 0.05 or chi >= 0.95:
            continue
        iacc = i_acc_binary_qubit(p, b1, b2, n_angles=180)
        idx = int((chi - 0.05) / 0.05)
        if 0 <= idx < len(bin_min_iacc) and iacc < bin_min_iacc[idx]:
            bin_min_iacc[idx] = iacc
            bin_worst_info[idx] = (p, r1, r2, math.cos(th), chi, iacc)

    print("=== LOWER ENVELOPE g(chi) = inf I_acc(A0:Ej) FOR BINARY QUBIT ENSEMBLES ===")
    print(f"{'chi_bin':>12} {'min_I_acc':>10} {'sym_pure':>10} {'diff(min-sym)':>14} {'worst (p, r1, r2, cos)':>30}")
    for i in range(len(bin_min_iacc)):
        lo, hi = bins[i], bins[i + 1]
        mid = 0.5 * (lo + hi)
        _, sym_val = sym_pure_curve(hi)  # upper end of bin has smallest I_acc
        info = bin_worst_info[i]
        diff = bin_min_iacc[i] - sym_val
        s_info = f"({info[0]:.3f},{info[1]:.2f},{info[2]:.2f},{info[3]:.2f})" if info else "-"
        print(f"[{lo:.2f},{hi:.2f}) {bin_min_iacc[i]:10.4f} {sym_val:10.4f} {diff:14.4f} {s_info:>30}")

    # 2. Check the exact symmetric-pure-state curve max (chi1 + chi2) subject to g(chi1) + g(chi2) <= 1
    chis = np.linspace(0.0, 1.0, 501)
    iaccs = np.array([sym_pure_curve(c)[1] for c in chis])
    best_sum = 0.0
    best_pair = (0.0, 0.0)
    for i, c1 in enumerate(chis):
        rem = 1.0 - iaccs[i]
        # Largest c2 with iacc(c2) <= rem
        j = int(np.searchsorted(iaccs, rem, side="right")) - 1
        if j >= 0:
            c2 = chis[j]
            if c1 + c2 > best_sum:
                best_sum = float(c1 + c2)
                best_pair = (float(c1), float(c2))
    print(f"\nSymmetric pure-state curve: max(chi1+chi2) s.t. g(chi1)+g(chi2)<=1 is {best_sum:.5f} at ({best_pair[0]:.4f}, {best_pair[1]:.4f})")

    # 3. Check exact Levitin-Holevo / Fuchs-van de Graaf comparison:
    # For pure states with overlap c: chi = h((1+c)/2), I_acc = 1 - h((1+sqrt(1-c^2))/2).
    # Notice g(chi) is NOT convex everywhere or IS it convex? Let's check!
    d2 = np.diff(iaccs, 2)
    print(f"Sym-pure g(chi) second diff: min={d2.min():.3e}, max={d2.max():.3e} (convex iff min >= 0)")

    # 4. Also check the convex hull (secant) bound if g is not convex, and test pure asymmetric states!
    print("\n=== TEST ASYMMETRIC PURE STATES AT FIXED chi = 0.50, 0.70, 0.85 ===")
    for chi_t in [0.50, 0.70, 0.85]:
        _, sym_v = sym_pure_curve(chi_t)
        best_asym = sym_v
        best_p = 0.5
        for p in np.linspace(0.05, 0.49, 45):
            # Solve for angle th such that h(|p b1 + (1-p) b2|) = chi_t
            # |p b1 + (1-p) b2|^2 = p^2 + (1-p)^2 + 2p(1-p)cos(th)
            # Maximum possible chi at this p is h_2(p) (when cos(th) = -1)
            r_min = abs(1.0 - 2.0 * p)
            if h_scalar(r_min) < chi_t:
                continue
            lo, hi = -1.0, 1.0
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                r = math.sqrt(max(0.0, p * p + (1 - p) ** 2 + 2 * p * (1 - p) * mid))
                if h_scalar(r) > chi_t:
                    lo = mid
                else:
                    hi = mid
            cos_th = 0.5 * (lo + hi)
            b1 = np.array([1.0, 0.0])
            b2 = np.array([cos_th, math.sqrt(max(0.0, 1.0 - cos_th * cos_th))])
            val = i_acc_binary_qubit(float(p), b1, b2, n_angles=360)
            if val < best_asym:
                best_asym = val
                best_p = float(p)
        print(f"  chi={chi_t:.2f}: sym_pure I_acc={sym_v:.5f}, min_asym_pure I_acc={best_asym:.5f} (at p={best_p:.3f})")


if __name__ == "__main__":
    main()
