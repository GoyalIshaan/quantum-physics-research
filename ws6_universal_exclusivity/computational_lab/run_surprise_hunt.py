"""Surprise hunt:
1. Dressed graph-state unitaries (H^n U_G, H^n U_G H^n) so Z is NOT trivially preserved.
2. Large random Clifford sweep (n=4,5,6,7,8) to test whether anchored DW M(m)=floor(3m/2)+1
   is the global minimum or whether random Cliffords drop BELOW it!
"""

from __future__ import annotations

import json
import os
import time
from typing import Dict, List

import numpy as np
from scipy.stats import pearsonr, spearmanr

import lab_core as lc

OUT_DIR = "/Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws6_universal_exclusivity/computational_lab"


def save_json(name: str, data) -> None:
    path = os.path.join(OUT_DIR, name)
    with open(path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"Saved {path}")


def graph_with_h(n: int, edges, mode: str) -> lc.GateBuilder:
    gb = lc.GateBuilder(n, True, False)
    if mode in ("H_both", "H_in"):
        for q in range(n):
            gb.h(q)
    for a, b in edges:
        gb.cz(a, b)
    if mode in ("H_both", "H_out"):
        for q in range(n):
            gb.h(q)
    return gb


def run_dressed_graphs() -> List[Dict]:
    print("=== 1. DRESSED GRAPH-STATE UNITARIES (U_G H^n, n=4..8) ===")
    graphs = [
        ("P_n", lc.edges_path),
        ("C_n", lc.edges_cycle),
        ("star_K1m", lc.edges_star),
        ("K_n", lc.edges_complete),
        ("K_2m", lambda n: lc.edges_complete_bipartite(n, 2)),
    ]
    rows = []
    # Note: H^n U_G is what turns X_i stabilizers into graph-state stabilizers,
    # and breaks the trivial Z-commutation symmetry of pure CZ!
    for mode in ("H_out", "H_both"):
        print(f"  --- mode: {mode} ---")
        for gname, efn in graphs:
            for n in (4, 5, 6, 7, 8):
                gb = graph_with_h(n, efn(n), mode)
                inv = lc.compute_clifford_invariants(gb.cliff)
                res = lc.solve_exact_pauli_tradeoff(gb.cliff, require_nondeg=True)
                dw_base = 6 if n == 4 else (3 * (n - 1)) // 2 + 1
                row = {
                    "family": f"graph_{gname}_{mode}",
                    "n": n, "m": n - 1,
                    "max_sum": res["max_sum"],
                    "dw_baseline": dw_base,
                    "delta_vs_dw": res["max_sum"] - dw_base,
                    "pareto_pairs": res["pareto_pairs"],
                    "invariants": inv,
                }
                rows.append(row)
                mark = " *** BELOW DW! ***" if res["max_sum"] < dw_base else ""
                print(
                    f"  {gname:9s} {mode:6s} n={n} m={n-1} | R0sum={res['max_sum']:2d} (dw={dw_base:2d}) "
                    f"pareto={str(res['pareto_pairs']):30s} w2f={inv['w2_frac']:.3f} bcomm={inv['best_pair_comm']:.3f}{mark}"
                )
    save_json("results_dressed_graphs.json", rows)
    return rows


def run_large_random_clifford_sweep() -> Dict:
    print("\n=== 2. LARGE RANDOM CLIFFORD SWEEP (n=4,5,6,7,8) ===")
    # Check counts that stay fast
    configs = [(4, 300), (5, 200), (6, 150), (7, 80), (8, 20)]
    summary = {}
    all_rows = []
    for n, count in configs:
        dw_base = 6 if n == 4 else (3 * (n - 1)) // 2 + 1
        t0 = time.time()
        sums = []
        rows_n = []
        for seed in range(count):
            gb = lc.family_random_clifford(n, seed=20000 * n + seed, build_matrix=False)
            inv = lc.compute_clifford_invariants(gb.cliff)
            res = lc.solve_exact_pauli_tradeoff(gb.cliff, require_nondeg=True)
            sums.append(res["max_sum"])
            row = {
                "n": n, "m": n - 1, "seed": seed,
                "max_sum": res["max_sum"],
                "dw_baseline": dw_base,
                "pareto_pairs": res["pareto_pairs"],
                "invariants": inv,
            }
            rows_n.append(row)
            all_rows.append(row)
        dt = time.time() - t0
        vals, freqs = np.unique(sums, return_counts=True)
        dist = {int(v): int(f) for v, f in zip(vals, freqs)}
        below = sum(1 for v in sums if v < dw_base)
        print(
            f"  n={n} m={n-1} ({count} samples, {dt:.1f}s) | dw={dw_base:2d} | "
            f"min={min(sums):2d} max={max(sums):2d} mean={np.mean(sums):.3f} below_dw={below} dist={dist}"
        )
        # Correlations
        inv_keys = ["w2_frac", "best_pair_comm", "comm_frac", "w2_sender_site_frac", "avg_w_A0Bj", "avg_w_P0", "avg_w_Zj"]
        y = np.array(sums, dtype=float)
        cs = {}
        for k in inv_keys:
            x = np.array([r["invariants"][k] for r in rows_n], dtype=float)
            if np.std(x) > 1e-12 and np.std(y) > 1e-12:
                cs[k] = {
                    "pearson": round(float(pearsonr(x, y)[0]), 4),
                    "spearman": round(float(spearmanr(x, y)[0]), 4),
                }
            else:
                cs[k] = {"pearson": 0.0, "spearman": 0.0}
        summary[str(n)] = {
            "count": count, "dw_baseline": dw_base,
            "min": int(min(sums)), "max": int(max(sums)),
            "mean": float(np.mean(sums)), "below_dw": int(below),
            "dist": dist, "correlations": cs,
        }
        if np.std(y) > 1e-12:
            top3 = sorted(cs.items(), key=lambda kv: abs(kv[1]["spearman"]), reverse=True)[:4]
            print("    top corr:", ", ".join(f"{k}:{v['spearman']:+.3f}" for k, v in top3))
    out = {"summary": summary, "min_examples": {}}
    for n in (4, 5, 6, 7, 8):
        rn = [r for r in all_rows if r["n"] == n]
        mn = min(r["max_sum"] for r in rn)
        out["min_examples"][str(n)] = [r for r in rn if r["max_sum"] == mn][:3]
    save_json("results_surprise_hunt.json", out)
    return out


if __name__ == "__main__":
    run_dressed_graphs()
    run_large_random_clifford_sweep()
    print("\nSURPRISE HUNT COMPLETE.")
