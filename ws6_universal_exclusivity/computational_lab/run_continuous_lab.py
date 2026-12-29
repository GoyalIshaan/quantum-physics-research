"""Fast continuous optimization lab: structured c1+c2 check, Haar-random U, and CRx(theta) ladder."""

from __future__ import annotations

import json
import math
import os
import time
from typing import Dict, List, Optional

import numpy as np
from scipy.optimize import minimize

import lab_core as lc

OUT_DIR = "/Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws6_universal_exclusivity/computational_lab"
SPHERE_OPT = lc.fibonacci_sphere(30)


def save_json(name: str, data) -> None:
    path = os.path.join(OUT_DIR, name)
    with open(path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"Saved {path}")


def fast_optimize_c1_c2(
    U: np.ndarray,
    n: int,
    n_restarts: int = 6,
    maxiter: int = 35,
    seed: int = 0,
    init_states: Optional[List[np.ndarray]] = None,
) -> Dict:
    """Fast multistart optimizer for max_psi [c1(psi) + c2(psi)]."""
    rng = np.random.default_rng(seed)
    dim = 1 << n

    def obj(x: np.ndarray) -> float:
        v = x[:dim] + 1j * x[dim:]
        nrm = np.linalg.norm(v)
        if nrm < 1e-12:
            return 0.0
        v /= nrm
        _, c1, _ = lc.holevo_frame_stats(v, n, SPHERE_OPT)
        _, c2, _ = lc.holevo_frame_stats(U @ v, n, SPHERE_OPT)
        return -(c1 + c2)

    starts: List[np.ndarray] = []
    if init_states:
        starts.extend(init_states)
    for i in range(n_restarts):
        if i < (n_restarts + 1) // 2:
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
        res = minimize(obj, x0, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-5})
        val = -float(res.fun)
        if val > best_val:
            best_val = val
            vr = res.x[:dim] + 1j * res.x[dim:]
            best_v = vr / np.linalg.norm(vr)

    stats = lc.holevo_pair_sum(best_v, U, n, lc.SPHERE_PTS_FINE)
    stats["best_psi"] = best_v
    return stats


def run_structured_continuous() -> List[Dict]:
    print("=== A. STRUCTURED FAMILIES CONTINUOUS c1+c2 (n=4,5) ===")
    families = [
        ("anchored_dw", lambda n: lc.family_anchored_dw(n, True)),
        ("ring_cnot_inv", lambda n: lc.family_ring_cnot_invertible(n, True)),
        ("star_cnot", lambda n: lc.family_star_cnot(n, True)),
        ("rev_star_cnot", lambda n: lc.family_reverse_star_cnot(n, True)),
        ("bidir_star_cnot", lambda n: lc.family_bidirectional_star(n, True)),
        ("ghz_enc_cliff", lambda n: lc.family_ghz_encoding_cliff(n, True)),
        ("graph_P_n", lambda n: lc.family_graph_state(n, lc.edges_path(n), True)),
        ("graph_C_n", lambda n: lc.family_graph_state(n, lc.edges_cycle(n), True)),
        ("graph_star", lambda n: lc.family_graph_state(n, lc.edges_star(n), True)),
        ("graph_K_n", lambda n: lc.family_graph_state(n, lc.edges_complete(n), True)),
        ("graph_K_2m", lambda n: lc.family_graph_state(n, lc.edges_complete_bipartite(n, 2), True)),
    ]
    rows = []
    for name, fn in families:
        for n in (4, 5):
            gb = fn(n)
            U = gb.matrix()
            res = lc.solve_exact_pauli_tradeoff(gb.cliff, require_nondeg=True)
            inits = []
            for pair in res["pareto_pairs"][:2]:
                try:
                    inits.append(lc.make_stabilizer_state_from_witness(gb.cliff, res["witnesses"][pair], U))
                except Exception:
                    pass
            opt = fast_optimize_c1_c2(U, n, n_restarts=6, maxiter=40, seed=10 + n, init_states=inits)
            pauli_c = res["max_sum"] / (n - 1)
            gap = opt["c_sum"] - pauli_c
            row = {
                "family": name, "n": n, "m": n - 1,
                "pauli_R0sum": res["max_sum"],
                "pauli_c_sum": pauli_c,
                "cont_c_sum": float(opt["c_sum"]),
                "cont_c1": float(opt["c1"]),
                "cont_c2": float(opt["c2"]),
                "cont_H1": float(opt["H1"]),
                "cont_H2": float(opt["H2"]),
                "gap_above_pauli": float(gap),
            }
            rows.append(row)
            print(f"  {name:16s} n={n}: pauli={pauli_c:.4f} ({res['max_sum']}/{n-1})  cont={opt['c_sum']:.4f}  gap={gap:+.4f}  (H1={opt['H1']:.3f}, H2={opt['H2']:.3f})")
    save_json("results_structured_cont.json", rows)
    return rows


def run_haar_survey() -> List[Dict]:
    print("\n=== B. HAAR-RANDOM UNITARIES (n=3,4,5) ===")
    configs = [(3, 6, 8, 45), (4, 5, 6, 35), (5, 3, 4, 25)]
    rows = []
    for n, n_samples, n_restarts, maxiter in configs:
        t0 = time.time()
        c_sums = []
        for s in range(n_samples):
            U = lc.family_haar_unitary(n, seed=9000 + 100 * n + s)
            inv = lc.compute_unitary_spread_invariants(U, n)
            opt = fast_optimize_c1_c2(U, n, n_restarts=n_restarts, maxiter=maxiter, seed=700 + 10 * n + s)
            c_sums.append(opt["c_sum"])
            rows.append({
                "n": n, "m": n - 1, "seed": s,
                "cont_c_sum": float(opt["c_sum"]),
                "cont_c1": float(opt["c1"]),
                "cont_c2": float(opt["c2"]),
                "cont_H1": float(opt["H1"]),
                "cont_H2": float(opt["H2"]),
                "invariants": inv,
            })
            print(
                f"  Haar n={n} s={s}: c1+c2={opt['c_sum']:.4f} (c1={opt['c1']:.3f}, c2={opt['c2']:.3f}, "
                f"H1={opt['H1']:.3f}, H2={opt['H2']:.3f}) wA0Bj={inv['avg_w_A0Bj']:.2f}"
            )
        print(f"  -> Haar n={n} ({time.time()-t0:.1f}s): mean={np.mean(c_sums):.4f} min={min(c_sums):.4f} max={max(c_sums):.4f}")
    save_json("results_haar.json", rows)
    return rows


def run_crx_interpolation() -> List[Dict]:
    print("\n=== C. CONTINUOUS CRx(theta) LADDER INTERPOLATION (n=4,5) ===")
    thetas = np.linspace(0.0, math.pi / 2.0, 9)
    rows = []
    for n in (4, 5):
        print(f"  --- n={n} ---")
        dim = 1 << n
        ghz = np.zeros(dim, dtype=np.complex128)
        ghz[0] = 1.0 / math.sqrt(2.0)
        ghz[-1] = 1.0 / math.sqrt(2.0)
        gb_dw = lc.family_anchored_dw(n, build_matrix=True)
        res_dw = lc.solve_exact_pauli_tradeoff(gb_dw.cliff)
        U_dw = gb_dw.matrix()
        wit_dw = lc.make_stabilizer_state_from_witness(gb_dw.cliff, res_dw["witnesses"][res_dw["pareto_pairs"][0]], U_dw)
        prev_best = ghz
        for th in thetas:
            U = lc.family_crx_ladder(n, float(th))
            inv = lc.compute_unitary_spread_invariants(U, n)
            opt = fast_optimize_c1_c2(U, n, n_restarts=5, maxiter=35, seed=300 + n, init_states=[ghz, wit_dw, prev_best])
            prev_best = opt["best_psi"]
            row = {
                "n": n, "m": n - 1,
                "theta": float(th),
                "theta_over_pi": float(th / math.pi),
                "cont_c_sum": float(opt["c_sum"]),
                "cont_c1": float(opt["c1"]),
                "cont_c2": float(opt["c2"]),
                "cont_H1": float(opt["H1"]),
                "cont_H2": float(opt["H2"]),
                "invariants": inv,
            }
            rows.append(row)
            print(
                f"    theta={th/math.pi:.4f}*pi: c1+c2={opt['c_sum']:.4f} "
                f"(H1={opt['H1']:.3f}, H2={opt['H2']:.3f}) wA0Bj={inv['avg_w_A0Bj']:.2f}"
            )
    save_json("results_crx_interp.json", rows)
    return rows


if __name__ == "__main__":
    run_structured_continuous()
    run_haar_survey()
    run_crx_interpolation()
    print("\nCONTINUOUS LAB COMPLETE.")
