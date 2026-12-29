"""Main experimental driver for Universal Factorization Exclusivity computational lab."""

from __future__ import annotations

import json
import math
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
    print("=== 1. STRUCTURED FAMILIES SURVEY (n=4..8) ===")
    families: List[tuple[str, Callable[[int, bool], lc.GateBuilder]]] = [
        ("anchored_dw", lc.family_anchored_dw),
        ("ring_cnot_inv", lc.family_ring_cnot_invertible),
        ("star_cnot", lc.family_star_cnot),
        ("rev_star_cnot", lc.family_reverse_star_cnot),
        ("bidir_star_cnot", lc.family_bidirectional_star),
        ("ghz_enc_cliff", lc.family_ghz_encoding_cliff),
        ("graph_P_n", lambda n, bm: lc.family_graph_state(n, lc.edges_path(n), bm)),
        ("graph_C_n", lambda n, bm: lc.family_graph_state(n, lc.edges_cycle(n), bm)),
        ("graph_star", lambda n, bm: lc.family_graph_state(n, lc.edges_star(n), bm)),
        ("graph_K_n", lambda n, bm: lc.family_graph_state(n, lc.edges_complete(n), bm)),
        ("graph_K_2m", lambda n, bm: lc.family_graph_state(n, lc.edges_complete_bipartite(n, 2), bm)),
    ]

    results = []
    for name, fn in families:
        for n in (4, 5, 6, 7, 8):
            t0 = time.time()
            # Build matrix only for n <= 6 (for continuous optimization)
            bm = n <= 6
            gb = fn(n, bm)
            gb.cliff.verify_symplectic()
            inv = lc.compute_clifford_invariants(gb.cliff)
            res = lc.solve_exact_pauli_tradeoff(gb.cliff, require_nondeg=True)
            dt_pauli = time.time() - t0

            row = {
                "family": name,
                "n": n,
                "m": n - 1,
                "max_sum": res["max_sum"],
                "max_sum_over_m": res["max_sum"] / (n - 1),
                "dw_baseline": 6 if n == 4 else (3 * (n - 1)) // 2 + 1,
                "pareto_pairs": res["pareto_pairs"],
                "pauli_time_s": round(dt_pauli, 3),
                "invariants": inv,
            }

            if n <= 6:
                U = gb.matrix()
                inits = []
                # Seed with exact stabilizer witnesses (up to 2)
                for pair in res["pareto_pairs"][:2]:
                    try:
                        psi_w = lc.make_stabilizer_state_from_witness(gb.cliff, res["witnesses"][pair], U)
                        inits.append(psi_w)
                    except Exception as e:
                        print(f"  [warn] witness build failed for {name} n={n} {pair}: {e}")
                opt = lc.optimize_c1_c2(U, n, n_restarts=8, maxiter=80, seed=100 + n, init_states=inits)
                row["cont_c_sum"] = float(opt["c_sum"])
                row["cont_H1"] = float(opt["H1"])
                row["cont_H2"] = float(opt["H2"])
                row["cont_c1"] = float(opt["c1"])
                row["cont_c2"] = float(opt["c2"])
                # Also check witness c_sum explicitly
                if inits:
                    ws = lc.holevo_pair_sum(inits[0], U, n, lc.SPHERE_PTS_FINE)
                    row["wit_c_sum"] = float(ws["c_sum"])
                    row["wit_H1"] = float(ws["H1"])
                    row["wit_H2"] = float(ws["H2"])
            results.append(row)
            c_str = f" cont={row['cont_c_sum']:.4f}" if "cont_c_sum" in row else ""
            print(
                f"  {name:16s} n={n} m={n-1} | R0sum={res['max_sum']:2d} (dw={row['dw_baseline']:2d}) "
                f"pareto={res['pareto_pairs']} wA0Bj={inv['avg_w_A0Bj']:.2f} "
                f"w2ss={inv['w2_sender_site_frac']:.2f}{c_str} ({dt_pauli:.2f}s)"
            )

    save_json("results_structured.json", results)
    return results


def run_random_cliffords() -> Dict:
    print("\n=== 2. RANDOM CLIFFORD ENSEMBLE (n=4,5,6) ===")
    all_rows = []
    corr_summary = {}
    counts = {4: 60, 5: 60, 6: 50}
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

        # Correlations with max_sum
        inv_keys = list(rows[0]["invariants"].keys())
        cs = {}
        y = np.array(sums, dtype=float)
        for k in inv_keys:
            x = np.array([r["invariants"][k] for r in rows], dtype=float)
            if np.std(x) < 1e-12 or np.std(y) < 1e-12:
                cs[k] = {"pearson": 0.0, "spearman": 0.0}
            else:
                pr = float(pearsonr(x, y)[0])
                sr = float(spearmanr(x, y)[0])
                cs[k] = {"pearson": round(pr, 4), "spearman": round(sr, 4)}
        corr_summary[str(n)] = cs
        print(f"  Correlations at n={n} (sorted by |spearman|):")
        for k, v in sorted(cs.items(), key=lambda kv: abs(kv[1]["spearman"]), reverse=True):
            print(f"    {k:26s}: pearson={v['pearson']:+.4f}  spearman={v['spearman']:+.4f}")

    out = {"rows": all_rows, "correlations": corr_summary}
    save_json("results_random_clifford.json", out)
    return out


def run_brickwork_transition() -> List[Dict]:
    print("\n=== 3. BRICKWORK DEPTH PHASE TRANSITION (n=6, D=1..6, 20 seeds each) ===")
    rows = []
    n = 6
    for D in (1, 2, 3, 4, 5, 6):
        sums = []
        w_a0bj = []
        w2_ss = []
        t0 = time.time()
        for seed in range(20):
            gb = lc.family_brickwork_clifford(n, depth=D, seed=5000 + 100 * D + seed, build_matrix=False)
            inv = lc.compute_clifford_invariants(gb.cliff)
            res = lc.solve_exact_pauli_tradeoff(gb.cliff, require_nondeg=True)
            sums.append(res["max_sum"])
            w_a0bj.append(inv["avg_w_A0Bj"])
            w2_ss.append(inv["w2_sender_site_frac"])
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
            f"mean_wA0Bj={np.mean(w_a0bj):.2f} mean_w2ss={np.mean(w2_ss):.3f} dist={dist}"
        )
    save_json("results_brickwork.json", rows)
    return rows


def run_haar_survey() -> List[Dict]:
    print("\n=== 4. HAAR-RANDOM UNITARIES (n=3,4,5,6) ===")
    configs = [(3, 5, 10, 80), (4, 5, 10, 80), (5, 3, 8, 60), (6, 2, 5, 40)]
    rows = []
    for n, n_samples, n_restarts, maxiter in configs:
        t0 = time.time()
        c_sums = []
        for s in range(n_samples):
            U = lc.family_haar_unitary(n, seed=9000 + 100 * n + s)
            inv = lc.compute_unitary_spread_invariants(U, n)
            opt = lc.optimize_c1_c2(U, n, n_restarts=n_restarts, maxiter=maxiter, seed=700 + 10 * n + s)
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
        print(f"  -> Haar n={n} summary ({time.time()-t0:.1f}s): mean={np.mean(c_sums):.4f} min={min(c_sums):.4f} max={max(c_sums):.4f}")
    save_json("results_haar.json", rows)
    return rows


def run_crx_interpolation() -> List[Dict]:
    print("\n=== 5. CONTINUOUS CRx(theta) LADDER INTERPOLATION (n=4,5,6) ===")
    thetas = np.linspace(0.0, math.pi / 2.0, 9)
    rows = []
    for n in (4, 5, 6):
        print(f"  --- n={n} ---")
        # Prepare a GHZ state |0^n> + |1^n> and DW witness for seeding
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
            n_restarts = 6 if n <= 5 else 4
            maxiter = 70 if n <= 5 else 45
            opt = lc.optimize_c1_c2(U, n, n_restarts=n_restarts, maxiter=maxiter, seed=300 + n, init_states=[ghz, wit_dw, prev_best])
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
    run_structured_families()
    run_random_cliffords()
    run_brickwork_transition()
    run_haar_survey()
    run_crx_interpolation()
    print("\nALL SURVEYS COMPLETE.")
