"""Fast exact Pauli-check Clifford lab: structured families, random Cliffords, brickwork transition."""

from __future__ import annotations

import json
import os
import time
from typing import Callable, Dict, List

import numpy as np
from scipy.stats import pearsonr, spearmanr

import lab_core as lc

OUT_DIR = "/Users/ishaankundesu/Documents/quantum-physics-research/objectivity-exclusivity/ws6_universal_exclusivity/computational_lab"


def save_json(name: str, data) -> None:
    path = os.path.join(OUT_DIR, name)
    with open(path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"Saved {path}")


def run_structured_families() -> List[Dict]:
    print("=== 1. STRUCTURED CLIFFORD FAMILIES (EXACT PAULI-CHECK ENUMERATION, n=4..8) ===")
    families: List[tuple[str, Callable[[int], lc.GateBuilder]]] = [
        ("anchored_dw", lambda n: lc.family_anchored_dw(n, build_matrix=False)),
        ("ring_cnot_inv", lambda n: lc.family_ring_cnot_invertible(n, build_matrix=False)),
        ("star_cnot", lambda n: lc.family_star_cnot(n, build_matrix=False)),
        ("rev_star_cnot", lambda n: lc.family_reverse_star_cnot(n, build_matrix=False)),
        ("bidir_star_cnot", lambda n: lc.family_bidirectional_star(n, build_matrix=False)),
        ("ghz_enc_cliff", lambda n: lc.family_ghz_encoding_cliff(n, build_matrix=False)),
        ("graph_P_n", lambda n: lc.family_graph_state(n, lc.edges_path(n), build_matrix=False)),
        ("graph_C_n", lambda n: lc.family_graph_state(n, lc.edges_cycle(n), build_matrix=False)),
        ("graph_star", lambda n: lc.family_graph_state(n, lc.edges_star(n), build_matrix=False)),
        ("graph_K_n", lambda n: lc.family_graph_state(n, lc.edges_complete(n), build_matrix=False)),
        ("graph_K_2m", lambda n: lc.family_graph_state(n, lc.edges_complete_bipartite(n, 2), build_matrix=False)),
    ]

    results = []
    for name, fn in families:
        for n in (4, 5, 6, 7, 8):
            t0 = time.time()
            gb = fn(n)
            gb.cliff.verify_symplectic()
            inv = lc.compute_clifford_invariants(gb.cliff)
            res = lc.solve_exact_pauli_tradeoff(gb.cliff, require_nondeg=True)
            dt = time.time() - t0
            dw_base = 6 if n == 4 else (3 * (n - 1)) // 2 + 1
            row = {
                "family": name,
                "n": n,
                "m": n - 1,
                "max_sum": res["max_sum"],
                "max_sum_over_m": res["max_sum"] / (n - 1),
                "dw_baseline": dw_base,
                "pareto_pairs": res["pareto_pairs"],
                "pauli_time_s": round(dt, 4),
                "invariants": inv,
                "witness_sample": res["witnesses"][res["pareto_pairs"][0]] if res["pareto_pairs"] else None,
            }
            results.append(row)
            print(
                f"  {name:16s} n={n} m={n-1} | R0sum={res['max_sum']:2d} (dw={dw_base:2d}) "
                f"pareto={str(res['pareto_pairs']):30s} "
                f"wP0={inv['avg_w_P0']:.2f} wZj={inv['avg_w_Zj']:.2f} wA0Bj={inv['avg_w_A0Bj']:.2f} "
                f"w2ss={inv['w2_sender_site_frac']:.3f} comm={inv['comm_frac']:.3f} ({dt:.2f}s)"
            )
    save_json("results_structured_clifford.json", results)
    return results


def run_random_cliffords() -> Dict:
    print("\n=== 2. RANDOM CLIFFORD ENSEMBLE (n=4,5,6) ===")
    all_rows = []
    corr_summary = {}
    outliers = {}
    counts = {4: 80, 5: 80, 6: 60}
    for n, count in counts.items():
        rows = []
        t0 = time.time()
        for seed in range(count):
            gb = lc.family_random_clifford(n, seed=1000 * n + seed, build_matrix=False)
            inv = lc.compute_clifford_invariants(gb.cliff)
            res = lc.solve_exact_pauli_tradeoff(gb.cliff, require_nondeg=True)
            row = {
                "n": n,
                "m": n - 1,
                "seed": seed,
                "max_sum": res["max_sum"],
                "max_sum_over_m": res["max_sum"] / (n - 1),
                "pareto_pairs": res["pareto_pairs"],
                "invariants": inv,
            }
            rows.append(row)
            all_rows.append(row)
        dt = time.time() - t0
        sums = [r["max_sum"] for r in rows]
        vals, freqs = np.unique(sums, return_counts=True)
        dist = {int(v): int(f) for v, f in zip(vals, freqs)}
        print(f"  n={n} ({count} samples, {dt:.1f}s): min={min(sums)} max={max(sums)} mean={np.mean(sums):.3f} dist={dist}")

        # Outliers
        low_s = min(sums)
        high_s = max(sums)
        outliers[str(n)] = {
            "min_examples": [r for r in rows if r["max_sum"] == low_s][:3],
            "max_examples": [r for r in rows if r["max_sum"] == high_s][:3],
        }

        inv_keys = list(rows[0]["invariants"].keys())
        cs = {}
        y = np.array(sums, dtype=float)
        for k in inv_keys:
            x = np.array([r["invariants"][k] for r in rows], dtype=float)
            if np.std(x) < 1e-12 or np.std(y) < 1e-12:
                cs[k] = {"pearson": 0.0, "spearman": 0.0}
            else:
                cs[k] = {
                    "pearson": round(float(pearsonr(x, y)[0]), 4),
                    "spearman": round(float(spearmanr(x, y)[0]), 4),
                }
        corr_summary[str(n)] = cs
        print(f"  Correlations at n={n} (sorted by |spearman|):")
        for k, v in sorted(cs.items(), key=lambda kv: abs(kv[1]["spearman"]), reverse=True):
            print(f"    {k:26s}: pearson={v['pearson']:+.4f}  spearman={v['spearman']:+.4f}")

    out = {"rows": all_rows, "correlations": corr_summary, "outliers": outliers}
    save_json("results_random_clifford.json", out)
    return out


def run_brickwork_transition() -> List[Dict]:
    print("\n=== 3. BRICKWORK DEPTH PHASE TRANSITION (n=6, D=1..6, 25 seeds each) ===")
    rows = []
    n = 6
    for D in (1, 2, 3, 4, 5, 6):
        sums = []
        w_a0bj = []
        w_p0 = []
        w2_ss = []
        best_comm = []
        t0 = time.time()
        for seed in range(25):
            gb = lc.family_brickwork_clifford(n, depth=D, seed=5000 + 100 * D + seed, build_matrix=False)
            inv = lc.compute_clifford_invariants(gb.cliff)
            res = lc.solve_exact_pauli_tradeoff(gb.cliff, require_nondeg=True)
            sums.append(res["max_sum"])
            w_a0bj.append(inv["avg_w_A0Bj"])
            w_p0.append(inv["avg_w_P0"])
            w2_ss.append(inv["w2_sender_site_frac"])
            best_comm.append(inv["best_pair_comm"])
            rows.append({
                "n": n, "depth": D, "seed": seed,
                "max_sum": res["max_sum"],
                "max_sum_over_m": res["max_sum"] / (n - 1),
                "pareto_pairs": res["pareto_pairs"],
                "invariants": inv,
            })
        dt = time.time() - t0
        vals, freqs = np.unique(sums, return_counts=True)
        dist = {int(v): int(f) for v, f in zip(vals, freqs)}
        print(
            f"  D={D} ({dt:.1f}s): mean_R0sum={np.mean(sums):.3f} min={min(sums)} max={max(sums)} "
            f"wP0={np.mean(w_p0):.2f} wA0Bj={np.mean(w_a0bj):.2f} w2ss={np.mean(w2_ss):.3f} "
            f"bcomm={np.mean(best_comm):.3f} dist={dist}"
        )
    save_json("results_brickwork.json", rows)
    return rows


if __name__ == "__main__":
    run_structured_families()
    run_random_cliffords()
    run_brickwork_transition()
    print("\nCLIFFORD LAB COMPLETE.")
