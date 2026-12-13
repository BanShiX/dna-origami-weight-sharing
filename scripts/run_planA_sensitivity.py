"""
Plan A (Final v1) Comprehensive Robustness, Sensitivity, and Efficiency Analysis
Uses sparse-Jacobian BDF + multiprocessing for fast, exact execution (<30 s total).
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import os
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy import sparse

from run_planA_10rounds import (
    load_crn, make_ode_and_jac, save_dict_csv, save_csv,
    PATTERNS, LOADS, REPORTER_INIT_NM, INPUT_NM,
)


_WORKER_MODEL = None


def _init_worker(crn_path_str):
    global _WORKER_MODEL
    _WORKER_MODEL = load_crn(Path(crn_path_str))


def run_single_case(kwargs):
    """Run one 10-round simulation case inside a worker process."""
    model = _WORKER_MODEL
    free_carry = kwargs.get("free_carry", 1e-5)
    origami_retention = kwargs.get("origami_retention", 1.0)
    compute_s = kwargs.get("compute_s", 13200.0)
    write_s = kwargs.get("write_s", 3600.0)
    clear_s = kwargs.get("clear_s", 1200.0)
    reload_s = kwargs.get("reload_s", 1200.0)
    k_nM = kwargs.get("k_nM", 50.0)
    translator_nM = kwargs.get("translator_nM", 50.0)
    remover_nM = kwargs.get("remover_nM", 100.0)
    reload_nM = kwargs.get("reload_nM", 1000.0)
    rate_scale = kwargs.get("rate_scale", None)
    use_unprotected_Y = kwargs.get("use_unprotected_Y", False)
    leak_rate_s = kwargs.get("leak_rate_s", 0.0)

    base_rhs, base_jac = make_ode_and_jac(model, rate_scale=rate_scale, sparse_jac=True)
    ids = model["ids"]
    keep = model["keep"]
    load_ids = [ids[f"G{k}load"] for k in range(1, 5)]
    dark_ids = [ids[f"M{i}dark"] for i in range(1, 11)]
    writ_ids = [ids[f"M{i}written"] for i in range(1, 11)]

    if leak_rate_s > 0.0:
        n_sp = model["n_sp"]
        L_rows, L_cols, L_vals = [], [], []
        for md, mw in zip(dark_ids, writ_ids):
            L_rows += [md, mw]
            L_cols += [md, md]
            L_vals += [-leak_rate_s, leak_rate_s]
        J_leak = sparse.csc_matrix((L_vals, (L_rows, L_cols)), shape=(n_sp, n_sp))

        def rhs(t, y):
            dy = base_rhs(t, y)
            for md, mw in zip(dark_ids, writ_ids):
                flux = leak_rate_s * y[md]
                dy[md] -= flux
                dy[mw] += flux
            return dy

        def jac(t, y):
            return base_jac(t, y) + J_leak
    else:
        rhs, jac = base_rhs, base_jac

    state = np.zeros(model["n_sp"], dtype=float)
    state[load_ids] = LOADS
    state[dark_ids] = REPORTER_INIT_NM

    def step(st, dur):
        sol = solve_ivp(rhs, (0.0, dur), st, method="BDF", jac=jac, rtol=1e-8, atol=1e-11)
        assert sol.success, sol.message
        return np.maximum(sol.y[:, -1], 0.0)

    end_writes = []
    min_reload = 1.0
    max_held_drift = 0.0
    max_loss_adj_drift = 0.0
    max_premature = 0.0

    for rnd, bits in enumerate(PATTERNS, start=1):
        st = state.copy()
        st[ids["K"]] += k_nM
        for k, b in enumerate(bits, start=1):
            if b == "1":
                st[ids[f"X{k}"]] += INPUT_NM
        st = step(st, compute_s)

        st[ids[f"T{rnd}"]] += translator_nM
        st = step(st, write_s)
        aw = float(st[writ_ids[rnd - 1]])
        end_writes.append(aw)
        if rnd < 10:
            max_premature = max(max_premature, float(np.max(st[writ_ids[rnd:]])))

        st = np.where(keep, st * origami_retention, st * free_carry)

        for k in range(1, 5):
            st[ids[f"R{k}"]] += remover_nM
        st = step(st, clear_s)

        if use_unprotected_Y:
            st[ids["Ypos"]] += reload_nM
            st[ids["Yneg"]] += reload_nM
        else:
            st[ids["Lpos"]] += reload_nM
            st[ids["Lneg"]] += reload_nM
        st = step(st, reload_s)

        st = np.where(keep, st * origami_retention, st * free_carry)

        exp_loads = LOADS * (origami_retention ** (2 * rnd))
        min_reload = min(min_reload, float(np.min(st[load_ids] / exp_loads)))
        ret_now = origami_retention ** (2 * rnd)
        for p_idx in range(rnd):
            expected_raw = end_writes[p_idx] * (origami_retention ** (2 * (rnd - p_idx)))
            loss_adj = abs(float(st[writ_ids[p_idx]]) - expected_raw)
            max_loss_adj_drift = max(max_loss_adj_drift, loss_adj)
            norm_now = float(st[writ_ids[p_idx]]) / ret_now
            norm_write = end_writes[p_idx] / (origami_retention ** (2 * p_idx))
            max_held_drift = max(max_held_drift, abs(norm_now - norm_write))
        state = st

    theos = [
        max(0.0, float(LOADS[0])*int(b[0]) + float(LOADS[1])*int(b[1])
            - float(LOADS[2])*int(b[2]) - float(LOADS[3])*int(b[3]))
        for b in PATTERNS
    ]
    finals = [float(state[w]) for w in writ_ids]
    zero_bgs = [finals[i] for i, th in enumerate(theos) if th == 0.0]
    raw_errs = [abs(f - th) for f, th in zip(finals, theos)]
    ref_factor = origami_retention ** 20
    norm_finals = [f / ref_factor for f in finals]
    norm_errs = [abs(nf - th) for nf, th in zip(norm_finals, theos)]

    return dict(
        tag=kwargs["tag"],
        meta=kwargs.get("meta", {}),
        finals=finals,
        norm_finals=norm_finals,
        max_final_error_nM=max(raw_errs),
        norm_max_error_nM=max(norm_errs),
        max_zero_bg_nM=max(zero_bgs),
        max_held_drift_nM=max_held_drift,
        loss_adjusted_drift_nM=max_loss_adj_drift,
        max_premature_nM=max_premature,
        min_reload_fraction=min_reload,
        round1_final_nM=finals[0],
        round8_final_nM=finals[7],
        round10_final_nM=finals[9],
        norm_round1_nM=norm_finals[0],
        norm_round8_nM=norm_finals[7],
        norm_round10_nM=norm_finals[9],
    )


def main():
    t0 = time.time()
    root = Path(__file__).resolve().parent.parent
    crn_path = root / "model" / "web_10addr_1based.crn"
    out = root / "results" / "results_sensitivity"
    out.mkdir(parents=True, exist_ok=True)

    # Build ALL tasks across Exp A, B, C1, C2, C3, D1
    tasks = []

    # Exp A
    for fc in [1e-5, 1e-4, 1e-3, 1e-2]:
        for mode, unprot in [("Protected_L", False), ("Unprotected_Y", True)]:
            tasks.append(dict(tag="A", free_carry=fc, use_unprotected_Y=unprot,
                              meta=dict(residual_pct=fc * 100.0, mode=mode)))

    # Exp B
    for p in [1.00, 0.99, 0.98, 0.95]:
        tasks.append(dict(tag="B", origami_retention=p,
                          meta=dict(per_wash_retention_pct=p * 100.0,
                                    cumulative_20wash_retention_pct=(p ** 20) * 100.0)))

    # Exp C1
    for label, rscale in [
        ("bind_0.2x", {"kon": 0.2, "kcapture": 0.2}),
        ("bind_0.5x", {"kon": 0.5, "kcapture": 0.5}),
        ("nominal_1.0x", {}),
        ("bind_2.0x", {"kon": 2.0, "kcapture": 2.0}),
        ("bind_5.0x", {"kon": 5.0, "kcapture": 5.0}),
        ("off_0.5x", {"off_long": 0.5, "off_capture": 0.5}),
        ("off_2.0x", {"off_long": 2.0, "off_capture": 2.0}),
        ("migration_0.2x", {"migration": 0.2, "closure": 0.2}),
    ]:
        tasks.append(dict(tag="C1", rate_scale=rscale, meta=dict(case=label)))

    # Exp C2
    for label, cs, rs, rn, ln in [
        ("time_150s", 150.0, 150.0, 100.0, 1000.0),
        ("time_300s", 300.0, 300.0, 100.0, 1000.0),
        ("time_600s", 600.0, 600.0, 100.0, 1000.0),
        ("time_1200s_nom", 1200.0, 1200.0, 100.0, 1000.0),
        ("R_10nM", 1200.0, 1200.0, 10.0, 1000.0),
        ("R_20nM", 1200.0, 1200.0, 20.0, 1000.0),
        ("R_50nM", 1200.0, 1200.0, 50.0, 1000.0),
        ("L_50nM", 1200.0, 1200.0, 100.0, 50.0),
        ("L_100nM", 1200.0, 1200.0, 100.0, 100.0),
        ("L_250nM", 1200.0, 1200.0, 100.0, 250.0),
        ("L_500nM", 1200.0, 1200.0, 100.0, 500.0),
    ]:
        tasks.append(dict(tag="C2", clear_s=cs, reload_s=rs, remover_nM=rn, reload_nM=ln,
                          meta=dict(case=label, clear_s=cs, reload_s=rs, R_nM=rn, L_nM=ln)))

    # Exp C3
    for proto, (cs, ws, cls, rls, kn, tn) in [
        ("Nominal_53.3h", (13200.0, 3600.0, 1200.0, 1200.0, 50.0, 50.0)),
        ("Fast2x_10.0h", (1800.0, 1200.0, 300.0, 300.0, 100.0, 100.0)),
    ]:
        for lk in [0.0, 1e-8, 5e-8, 1e-7, 5e-7]:
            tasks.append(dict(tag="C3", compute_s=cs, write_s=ws, clear_s=cls, reload_s=rls,
                              k_nM=kn, translator_nM=tn, leak_rate_s=lk,
                              meta=dict(protocol=proto, leak_rate_s=lk)))

    # Exp D1
    for label, comp_s, wr_s, cl_s, rl_s, kn, tn, rn, ln in [
        ("Nominal_53.3h", 13200.0, 3600.0, 1200.0, 1200.0, 50.0, 50.0, 100.0, 1000.0),
        ("Compact_20.0h", 3600.0, 2400.0, 600.0, 600.0, 50.0, 50.0, 100.0, 1000.0),
        ("Fast1x_13.3h", 2400.0, 1800.0, 300.0, 300.0, 50.0, 50.0, 100.0, 1000.0),
        ("Fast2xGates_10.0h", 1800.0, 1200.0, 300.0, 300.0, 100.0, 100.0, 100.0, 1000.0),
        ("UltraFast4x_5.0h", 900.0, 600.0, 150.0, 150.0, 200.0, 200.0, 200.0, 2000.0),
    ]:
        tot_h = 10.0 * (comp_s + wr_s + cl_s + rl_s) / 3600.0
        tasks.append(dict(tag="D1", compute_s=comp_s, write_s=wr_s, clear_s=cl_s, reload_s=rl_s,
                          k_nM=kn, translator_nM=tn, remover_nM=rn, reload_nM=ln,
                          meta=dict(protocol=label, total_hours=tot_h,
                                    compute_s=comp_s, write_s=wr_s, clear_s=cl_s, reload_s=rl_s,
                                    K_T_nM=kn, R_nM=rn, L_nM=ln)))

    n_workers = min(os.cpu_count() or 4, 8)
    print(f"Running {len(tasks)} full 10-round simulations across {n_workers} workers (sparse BDF)...", flush=True)

    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(str(crn_path),)) as ex:
        results = list(ex.map(run_single_case, tasks))

    print(f"All {len(results)} 10-round simulations finished in {time.time() - t0:.1f} s!", flush=True)

    # Save Exp A
    expA = []
    print("\n=== [Exp A] Residual Carry-Over: H-Protected L vs Bare Y ===")
    for r in [x for x in results if x["tag"] == "A"]:
        row = {**r["meta"],
               "max_final_error_nM": r["max_final_error_nM"],
               "max_held_drift_nM": r["max_held_drift_nM"],
               "max_zero_bg_nM": r["max_zero_bg_nM"],
               "min_reload_pct": r["min_reload_fraction"] * 100.0,
               "round1_final_nM": r["round1_final_nM"],
               "round10_final_nM": r["round10_final_nM"]}
        expA.append(row)
        print(f"  fc={row['residual_pct']:6.3f}% {row['mode']:14s}: err={row['max_final_error_nM']:.6f}, "
              f"drift={row['max_held_drift_nM']:.3e}, zero_bg={row['max_zero_bg_nM']:.6f}, reload={row['min_reload_pct']:.4f}%")
    save_dict_csv(out / "expA_residual_and_H_protection.csv", expA)

    # Save Exp B
    expB, expB_addr = [], []
    print("\n=== [Exp B] Cumulative DNA Origami Loss (20 PEG Washes) ===")
    for r in [x for x in results if x["tag"] == "B"]:
        row = {**r["meta"],
               "raw_round1_nM": r["round1_final_nM"],
               "raw_round8_nM": r["round8_final_nM"],
               "raw_round10_nM": r["round10_final_nM"],
               "raw_max_abs_error_nM": r["max_final_error_nM"],
               "norm_round1_nM": r["norm_round1_nM"],
               "norm_round8_nM": r["norm_round8_nM"],
               "norm_round10_nM": r["norm_round10_nM"],
               "norm_max_abs_error_nM": r["norm_max_error_nM"],
               "max_held_drift_nM": r["max_held_drift_nM"],
               "loss_adjusted_drift_nM": r["loss_adjusted_drift_nM"],
               "min_reload_pct": r["min_reload_fraction"] * 100.0}
        expB.append(row)
        for idx in range(10):
            expB_addr.append(dict(per_wash_retention_pct=r["meta"]["per_wash_retention_pct"],
                                  address=idx + 1, raw_nM=r["finals"][idx], norm_nM=r["norm_finals"][idx]))
        print(f"  p={row['per_wash_retention_pct']:5.1f}% (p^20={row['cumulative_20wash_retention_pct']:5.2f}%): "
              f"raw_R8={row['raw_round8_nM']:.4f} (raw_err={row['raw_max_abs_error_nM']:.4f}) | "
              f"norm_R8={row['norm_round8_nM']:.6f} (norm_err={row['norm_max_abs_error_nM']:.6f})")
    save_dict_csv(out / "expB_origami_loss.csv", expB)
    save_dict_csv(out / "expB_origami_loss_by_address.csv", expB_addr)

    # Save Exp C1
    expC1 = []
    print("\n=== [Exp C1] Kinetic Rate Variations ===")
    for r in [x for x in results if x["tag"] == "C1"]:
        row = {**r["meta"],
               "max_final_error_nM": r["max_final_error_nM"],
               "max_held_drift_nM": r["max_held_drift_nM"],
               "max_zero_bg_nM": r["max_zero_bg_nM"],
               "min_reload_pct": r["min_reload_fraction"] * 100.0,
               "round1_final_nM": r["round1_final_nM"],
               "round10_final_nM": r["round10_final_nM"]}
        expC1.append(row)
        print(f"  {row['case']:15s}: err={row['max_final_error_nM']:.6f}, "
              f"drift={row['max_held_drift_nM']:.3e}, reload={row['min_reload_pct']:.6f}%")
    save_dict_csv(out / "expC1_kinetic_rates.csv", expC1)

    # Save Exp C2
    expC2 = []
    print("\n=== [Exp C2] Incomplete Resetting Sensitivity ===")
    for r in [x for x in results if x["tag"] == "C2"]:
        row = {**r["meta"],
               "min_reload_pct": r["min_reload_fraction"] * 100.0,
               "max_final_error_nM": r["max_final_error_nM"],
               "max_held_drift_nM": r["max_held_drift_nM"],
               "round1_final_nM": r["round1_final_nM"],
               "round10_final_nM": r["round10_final_nM"]}
        expC2.append(row)
        print(f"  {row['case']:15s}: reload={row['min_reload_pct']:8.4f}%, "
              f"err={row['max_final_error_nM']:.6f}, R1={row['round1_final_nM']:.4f}, R10={row['round10_final_nM']:.4f}")
    save_dict_csv(out / "expC2_incomplete_reset.csv", expC2)

    # Save Exp C3
    expC3 = []
    print("\n=== [Exp C3] Accumulated Basal Leakage ===")
    for r in [x for x in results if x["tag"] == "C3"]:
        row = {**r["meta"],
               "max_final_error_nM": r["max_final_error_nM"],
               "max_held_drift_nM": r["max_held_drift_nM"],
               "max_zero_bg_nM": r["max_zero_bg_nM"]}
        expC3.append(row)
        print(f"  {row['protocol']:14s} leak={row['leak_rate_s']:.1e}/s: err={row['max_final_error_nM']:.5f}, "
              f"drift={row['max_held_drift_nM']:.5f}, zero_bg={row['max_zero_bg_nM']:.5f}")
    save_dict_csv(out / "expC3_basal_leakage.csv", expC3)

    # Save Exp D1
    expD1 = []
    print("\n=== [Exp D1] Operational Time & Accelerated Protocols ===")
    for r in [x for x in results if x["tag"] == "D1"]:
        row = {**r["meta"],
               "max_final_error_nM": r["max_final_error_nM"],
               "max_held_drift_nM": r["max_held_drift_nM"],
               "min_reload_pct": r["min_reload_fraction"] * 100.0}
        expD1.append(row)
        print(f"  {row['protocol']:18s} ({row['total_hours']:5.1f} h): err={row['max_final_error_nM']:.6f}, "
              f"drift={row['max_held_drift_nM']:.3e}, reload={row['min_reload_pct']:.6f}%")
    save_dict_csv(out / "expD1_timing_and_speedup.csv", expD1)

    # Exp D2: Fig. 2(a) 1-10 nM release curves (fast, single-process)
    model = load_crn(crn_path)
    rhs, jac = make_ode_and_jac(model, sparse_jac=True)
    ids = model["ids"]
    t_eval = np.linspace(0.0, 600.0, 121)
    ypos_curves, yneg_curves = {}, {}
    for conc in range(1, 11):
        y0 = np.zeros(model["n_sp"]); y0[ids["G1load"]] = float(conc); y0[ids["X1"]] = 1000.0
        sol_p = solve_ivp(rhs, (0.0, 600.0), y0, method="BDF", jac=jac, t_eval=t_eval, rtol=1e-9, atol=1e-12)
        ypos_curves[conc] = np.maximum(sol_p.y[ids["Ypos"]], 0.0)
        y0n = np.zeros(model["n_sp"]); y0n[ids["G3load"]] = float(conc); y0n[ids["X3"]] = 1000.0
        sol_n = solve_ivp(rhs, (0.0, 600.0), y0n, method="BDF", jac=jac, t_eval=t_eval, rtol=1e-9, atol=1e-12)
        yneg_curves[conc] = np.maximum(sol_n.y[ids["Yneg"]], 0.0)
    fig2a_rows = [[float(tv)] + [float(ypos_curves[c][ti]) for c in range(1, 11)] +
                  [float(yneg_curves[c][ti]) for c in range(1, 11)] for ti, tv in enumerate(t_eval)]
    save_csv(
        out / "expD2_fig2a_release_kinetics.csv",
        ["time_s"] + [f"Ypos_{c}nM" for c in range(1, 11)] + [f"Yneg_{c}nM" for c in range(1, 11)],
        fig2a_rows,
    )
    print(f"\n[Exp D2] Saved Fig. 2(a) 1-10 nM curves (at 600 s: Ypos_10nM={ypos_curves[10][-1]:.4f}, Yneg_10nM={yneg_curves[10][-1]:.4f}).")
    print(f"\n=== ALL PHASE 1 SENSITIVITY & TIMING EXPERIMENTS COMPLETED IN {time.time() - t0:.1f} s! ===")


if __name__ == "__main__":
    main()
