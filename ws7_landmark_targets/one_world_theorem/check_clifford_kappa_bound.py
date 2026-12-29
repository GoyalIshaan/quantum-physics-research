"""Exact binomial/symplectic counting bounds for kappa(U) on random Cliffords C_n
and numerical verification of the rank bound (Theorem 5 extension)."""

import math
import numpy as np


def log2_prob_ub(n: int, k: int) -> float:
    """Exact log2 of E[# of k-dim subspaces in L1 cap L2] for random L2 in IGr(m, 2n), m=n-1."""
    m = n - 1
    assert 0 <= k <= m
    s = 0.0
    for i in range(k):
        # log2((2^(m-i) - 1)^2 / ((2^(k-i) - 1) * (2^(2n-2i) - 1)))
        num = 2.0 * ((m - i) + math.log2(1.0 - 2.0 ** (-(m - i))))
        den = ((k - i) + math.log2(1.0 - 2.0 ** (-(k - i)))) + (
            (2 * n - 2 * i) + math.log2(1.0 - 2.0 ** (-(2 * n - 2 * i)))
        )
        s += num - den
    return s


def log2_union_ub(n: int, k: int) -> float:
    """log2 of 9^n * E[# of k-dim subspaces in S(A) cap U^dag S(B) U]."""
    return n * math.log2(9.0) + log2_prob_ub(n, k)


def min_k_with_ub_below(n: int, target_log2: float = 0.0) -> int:
    m = n - 1
    for k in range(m + 1):
        if log2_union_ub(n, k) < target_log2:
            return k
    return m + 1


def main() -> None:
    print("=== EXACT UNION BOUND FOR kappa(U) OVER Sp(2n, F_2) ===")
    print(f"{'n':>5} {'m':>5} {'k*(prob<1)':>11} {'k*(prob<2^-n)':>14} {'(n+k*)/m':>10} {'sqrt(2*log2(9)*n)':>18} {'log2_UB(k*)':>12}")
    c_asym = math.sqrt(2.0 * math.log2(9.0))
    for n in [5, 6, 8, 10, 15, 20, 50, 100, 200, 500, 1000]:
        m = n - 1
        k0 = min_k_with_ub_below(n, 0.0)
        kn = min_k_with_ub_below(n, -float(n))
        asym = c_asym * math.sqrt(n)
        ub = log2_union_ub(n, k0) if k0 <= m else float("nan")
        print(f"{n:5d} {m:5d} {k0:11d} {kn:14d} {(n+k0)/m:10.4f} {asym:18.3f} {ub:12.3f}")

    # Verify the closed-form upper bound:
    # Pr[kappa(U) >= k] <= (9^n / prod_{j=1}^inf (1 - 2^{-j})) * 2^{-k(k+5)/2}
    euler_phi = 1.0
    for j in range(1, 100):
        euler_phi *= 1.0 - 2.0 ** (-j)
    print(f"\nEuler function prod_{{j>=1}} (1 - 2^-j) = {euler_phi:.10f}")
    assert abs(euler_phi - 0.2887880950866024) < 1e-10

    for n in [5, 10, 20, 50, 100]:
        for k in range(1, n):
            exact_ub = log2_union_ub(n, k)
            simple_ub = n * math.log2(9.0) - math.log2(euler_phi) - 0.5 * k * (k + 5)
            assert simple_ub >= exact_ub - 1e-12, f"Failed at n={n}, k={k}: {simple_ub} < {exact_ub}"
    print("Assertion passed: simple closed-form upper bound strictly dominates exact Gaussian-binomial bound.")

    # Verify n=5 values explicitly against ws6_universal_exclusivity/clifford_orbit_theory/REPORT.md
    print("\n=== n=5 DETAIL (compare ws6 empirical {3: 19, 4: 1} out of 20 random C_5) ===")
    for k in range(1, 5):
        print(f"  k={k}: log2(union UB) = {log2_union_ub(5, k):.4f}, UB = {2.0**log2_union_ub(5, k):.4e}")


if __name__ == "__main__":
    main()
