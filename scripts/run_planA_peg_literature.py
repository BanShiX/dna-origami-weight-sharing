"""
Literature-grounded PEG purification benchmark scenarios (Exp E) for Plan A (1-based CRN).
Evaluates:
  1. Multi-cycle PEG residual carry-over (4.0%, 0.6%, 0.02% matching 1/2/3-cycle staple removal
     benchmarks in Stahl et al., Angew. Chem. Int. Ed. 2014) under Protected_L vs Unprotected_Y.
  2. Pure per-wash origami retention p = 97% (Stahl 2014) and multi-cycle step retention
     (p_step = 0.97^2 = 94.09%, 0.97^3 = 91.27%).
  3. Coupled residual + cumulative origami-loss trade-offs across 20 PEG purification steps.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import os
import time
import numpy as np

from run_planA_10rounds import save_dict_csv
from run_planA_sensitivity import _init_worker, run_single_case


def main():
    t0 = time.time()
    root = Path(__file__).resolve().parent.parent
    crn_path = root / "model" / "web_10addr_1based.crn"
    out = root / "results" / "results_sensitivity"
    out.mkdir(parents=True, exist_ok=True)

    tasks = []

    # Part 1: Literature residual carry-over points (no origami loss, p=100%)
    for label, fc in [
        ("1cycle_4.0pct", 0.04),
        ("2cycle_0.6pct", 0.006),
        ("3cycle_0.02pct", 0.0002),
    ]:
        for mode, unprot in [("Protected_L", False), ("Unprotected_Y", True)]:
            tasks.append(dict(
                tag="E_res",
                free_carry=fc,
                origami_retention=1.0,
                use_unprotected_Y=unprot,
                meta=dict(scenario=label, residual_pct=fc * 100.0, per_wash_retention_pct=100.0,
                          cumulative_20wash_retention_pct=100.0, mode=mode),
            ))

    # Part 2: Coupled realistic PEG scenarios (residual + per-step origami retention, Protected_L)
    coupled = [
        ("Pure_p97_0.001pct",      0.00001, 0.97),
        ("1cycle_4.0pct_p97",      0.04,    0.97),
        ("2cycle_0.6pct_p97",      0.006,   0.97),
        ("2cycle_0.6pct_p95",      0.006,   0.95),
        ("2cycle_0.6pct_p94.09",   0.006,   0.97 ** 2),  # two 97%-yield cycles per wash step
        ("3cycle_0.02pct_p97",     0.0002,  0.97),
        ("3cycle_0.02pct_p95",     0.0002,  0.95),
        ("3cycle_0.02pct_p91.27",  0.0002,  0.97 ** 3),  # three 97%-yield cycles per wash step
    ]
    for label, fc, p in coupled:
        tasks.append(dict(
            tag="E_coupled",
            free_carry=fc,
            origami_retention=p,
            use_unprotected_Y=False,
            meta=dict(scenario=label, residual_pct=fc * 100.0, per_wash_retention_pct=p * 100.0,
                      cumulative_20wash_retention_pct=(p ** 20) * 100.0, mode="Protected_L"),
        ))

    n_workers = min(os.cpu_count() or 4, 8)
    print(f"Running {len(tasks)} literature-grounded PEG 10-round simulations on {n_workers} workers...", flush=True)
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(str(crn_path),)) as ex:
        results = list(ex.map(run_single_case, tasks))

    rows = []
    print("\n=== [Exp E] Literature-Grounded PEG Purification Scenarios ===")
    for r in results:
        row = {
            **r["meta"],
            "raw_max_abs_error_nM": r["max_final_error_nM"],
            "norm_max_abs_error_nM": r["norm_max_error_nM"],
            "max_held_drift_nM": r["max_held_drift_nM"],
            "loss_adjusted_drift_nM": r["loss_adjusted_drift_nM"],
            "max_zero_bg_nM": r["max_zero_bg_nM"],
            "min_reload_pct": r["min_reload_fraction"] * 100.0,
            "raw_R1_nM": r["round1_final_nM"],
            "raw_R8_nM": r["round8_final_nM"],
            "raw_R10_nM": r["round10_final_nM"],
            "norm_R1_nM": r["norm_round1_nM"],
            "norm_R8_nM": r["norm_round8_nM"],
            "norm_R10_nM": r["norm_round10_nM"],
        }
        rows.append(row)
        print(
            f"  {row['scenario']:23s} ({row['mode']:13s}) | res={row['residual_pct']:5.3f}% p^20={row['cumulative_20wash_retention_pct']:6.2f}% | "
            f"raw_err={row['raw_max_abs_error_nM']:.5f} norm_err={row['norm_max_abs_error_nM']:.5f} "
            f"drift={row['max_held_drift_nM']:.3e} reload={row['min_reload_pct']:.4f}%"
        )

    save_dict_csv(out / "expE_literature_peg.csv", rows)
    print(f"\nSaved results/results_sensitivity/expE_literature_peg.csv in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()
