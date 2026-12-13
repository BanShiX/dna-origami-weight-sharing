"""
Plan A (Direct Strand-Displacement Protected Reloading) - 10-Round Simulation Runner
Directly parses the official Visual DSD Web compiled CRN (`model/web_10addr_1based.crn`),
verifies exact strand-anchor conservation laws, and integrates all 40 kinetic stages
(10 rounds x {compute, write, clear, reload} + 20 PEG washes) using SciPy BDF with
exact analytical Jacobian (cross-checked against LSODA).
"""
from pathlib import Path
import csv
import json
import re
import numpy as np
from scipy.integrate import solve_ivp


PATTERNS = ["1111", "1000", "0000", "0100", "0011", "1010", "0111", "1100", "0001", "1111"]
LOADS = np.array([5.0, 5.0, 1.0, 1.0], dtype=float)

# Default protocol parameters (matching manuscript)
COMPUTE_SECONDS = 13200.0
WRITE_SECONDS = 3600.0
CLEAR_SECONDS = 1200.0
RELOAD_SECONDS = 1200.0
INPUT_NM = 1000.0
K_NM = 50.0
TRANSLATOR_NM = 50.0
REMOVER_NM = 100.0
RELOAD_NM = 1000.0
REPORTER_INIT_NM = 20.0
FREE_CARRY_DEFAULT = 1e-5  # 0.001%


def load_crn(crn_path: Path):
    """Parse official Visual DSD Export->Code CRN file and prove exact anchor partition."""
    txt = crn_path.read_text(encoding="utf-8")

    # Parse parameters
    pm = re.search(r"directive parameters\s*\[([^\]]+)\]", txt, re.S)
    params = {}
    for item in pm.group(1).split(";"):
        item = item.strip()
        if not item:
            continue
        k, v = item.split("=")
        params[k.strip()] = float(v.strip())

    # Parse reactions
    rxns = []
    for line in txt.splitlines():
        s = line.strip()
        if not s.startswith("|"):
            continue
        m = re.match(r"\|\s*(.+?)\s*(<->|->)\{([^}]+)\}(?:\{([^}]+)\})?\s*(.+)", s)
        if not m:
            continue
        lhs, arrow, r1, r2, rhs = m.groups()
        L = [int(x.strip().split("_")[1]) for x in lhs.split("+")]
        R = [int(x.strip().split("_")[1]) for x in rhs.split("+")]
        rxns.append((L, R, r1.strip()))
        if arrow == "<->":
            rxns.append((R, L, r2.strip()))

    n_sp = max(max(L + R) for L, R, _ in rxns) + 1
    n_rx = len(rxns)

    S = np.zeros((n_sp, n_rx), dtype=float)
    r1_idx = np.zeros(n_rx, dtype=int)
    r2_idx = np.full(n_rx, n_sp, dtype=int)
    rate_keys = []
    rates = np.zeros(n_rx, dtype=float)

    for j, (L, R, key) in enumerate(rxns):
        for i in L:
            S[i, j] -= 1.0
        for i in R:
            S[i, j] += 1.0
        assert 1 <= len(L) <= 2
        r1_idx[j] = L[0]
        if len(L) == 2:
            r2_idx[j] = L[1]
        rate_keys.append(key)
        rates[j] = params[key]

    # Exact seed indices matching closure_10_planA.dna (sp_0 .. sp_48)
    ids = {
        "K": 0, "Ypos": 1, "Yneg": 2,
        "G1load": 3, "G2load": 4, "G3load": 5, "G4load": 6,
        "X1": 7, "X2": 8, "X3": 9, "X4": 10,
        "R1": 11, "R2": 12, "R3": 13, "R4": 14,
        "Hpos": 45, "Hneg": 46, "Lpos": 47, "Lneg": 48,
    }
    for i in range(1, 11):
        base = 15 + 3 * (i - 1)
        ids[f"T{i}"] = base
        ids[f"M{i}dark"] = base + 1
        ids[f"M{i}written"] = base + 2

    # Identify G1-X1..G4-X4 species from reactions: G_k_load + X_k -> int1 -> int2 -> G_k_X_k + Ypos/Yneg
    for k, (g_key, x_key, y_key) in enumerate(
        [("G1load", "X1", "Ypos"), ("G2load", "X2", "Ypos"),
         ("G3load", "X3", "Yneg"), ("G4load", "X4", "Yneg")], start=1
    ):
        g_id, x_id, y_id = ids[g_key], ids[x_key], ids[y_key]
        int1 = [R[0] for L, R, _ in rxns if set(L) == {g_id, x_id} and len(R) == 1][0]
        int2 = [R[0] for L, R, _ in rxns if L == [int1] and len(R) == 1][0]
        gx = [sp for L, R, _ in rxns if L == [int2] and y_id in R for sp in R if sp != y_id][0]
        ids[f"G{k}X{k}"] = gx

    # Mathematically prove exact anchored vs free species partition (v @ S == 0 for all 14 anchors)
    free_seeds = {0, 1, 2, 7, 8, 9, 10, 11, 12, 13, 14, 45, 46, 47, 48} | {ids[f"T{i}"] for i in range(1, 11)}
    free_set = set(free_seeds)
    for i in range(1, 11):
        mw = ids[f"M{i}written"]
        for L, R, _ in rxns:
            if mw in R:
                for x in R:
                    if x != mw:
                        free_set.add(x)

    changed = True
    while changed:
        changed = False
        for L, R, _ in rxns:
            if all(x in free_set for x in L):
                for x in R:
                    if x not in free_set:
                        free_set.add(x)
                        changed = True
            if all(x in free_set for x in R):
                for x in L:
                    if x not in free_set:
                        free_set.add(x)
                        changed = True

    anchors = {}
    for i in range(1, 11):
        md, mw = ids[f"M{i}dark"], ids[f"M{i}written"]
        ints = {R[0] for L, R, _ in rxns if md in L and len(R) == 1}
        v = np.zeros(n_sp, dtype=int)
        for sp in [md, mw] + list(ints):
            v[sp] = 1
        assert np.all(v @ S == 0), f"Anchor conservation failed for mem{i}"
        anchors[f"mem{i}"] = v

    for name, seed in [("g1", 3), ("g2", 4), ("g3", 5), ("g4", 6)]:
        gset = {seed}
        changed = True
        while changed:
            changed = False
            for L, R, _ in rxns:
                if any(x in gset for x in L):
                    non_free = [x for x in R if x not in free_set]
                    if len(non_free) == 1 and non_free[0] not in gset:
                        gset.add(non_free[0])
                        changed = True
                if any(x in gset for x in R):
                    non_free = [x for x in L if x not in free_set]
                    if len(non_free) == 1 and non_free[0] not in gset:
                        gset.add(non_free[0])
                        changed = True
        v = np.zeros(n_sp, dtype=int)
        for sp in gset:
            v[sp] = 1
        assert np.all(v @ S == 0), f"Anchor conservation failed for {name}"
        anchors[name] = v

    keep = np.zeros(n_sp, dtype=bool)
    for v in anchors.values():
        keep |= (v == 1)

    return {
        "n_sp": n_sp, "n_rx": n_rx, "S": S,
        "r1": r1_idx, "r2": r2_idx, "rates": rates, "rate_keys": rate_keys,
        "params": params, "ids": ids, "anchors": anchors, "keep": keep, "rxns": rxns,
    }


def make_ode_and_jac(model, rate_scale=None, sparse_jac=False):
    """Build ultra-fast ODE right-hand side and exact sparse-assembled analytical Jacobian."""
    from scipy import sparse
    n_sp = model["n_sp"]
    S_dense = model["S"]
    S_csr = sparse.csr_matrix(S_dense)
    r1 = model["r1"]
    r2 = model["r2"]
    rates = model["rates"].copy()
    if rate_scale is not None:
        for j, k in enumerate(model["rate_keys"]):
            if k in rate_scale:
                rates[j] *= rate_scale[k]

    # Precompute Jacobian nonzero triplets: J[row, col] += coeff * (1 or y[other])
    u_rows, u_cols, u_vals = [], [], []
    b_rows, b_cols, b_other, b_vals = [], [], [], []
    for j in range(model["n_rx"]):
        sp_rows = np.nonzero(S_dense[:, j])[0]
        rj = rates[j]
        a, b = int(r1[j]), int(r2[j])
        if b == n_sp:
            for row in sp_rows:
                u_rows.append(row); u_cols.append(a); u_vals.append(S_dense[row, j] * rj)
        else:
            for row in sp_rows:
                v = S_dense[row, j] * rj
                b_rows.append(row); b_cols.append(a); b_other.append(b); b_vals.append(v)
                b_rows.append(row); b_cols.append(b); b_other.append(a); b_vals.append(v)

    J_const = np.zeros((n_sp, n_sp), dtype=float)
    for r, c, v in zip(u_rows, u_cols, u_vals):
        J_const[r, c] += v
    b_rows = np.array(b_rows, dtype=int)
    b_cols = np.array(b_cols, dtype=int)
    b_other = np.array(b_other, dtype=int)
    b_vals = np.array(b_vals, dtype=float)

    def rhs(t, y):
        ext = np.empty(n_sp + 1)
        ext[:n_sp] = y
        ext[n_sp] = 1.0
        flux = rates * ext[r1] * ext[r2]
        return S_csr.dot(flux)

    if sparse_jac:
        # Pre-index CSC sparsity pattern for instant zero-allocation sparse Jacobian
        pat = (J_const != 0).astype(int)
        pat[b_rows, b_cols] = 1
        J_pat = sparse.csc_matrix(pat, dtype=float)
        # Map (row, col) -> index in J_pat.data
        idx_map = {}
        for col in range(n_sp):
            start, end = J_pat.indptr[col], J_pat.indptr[col + 1]
            for ptr in range(start, end):
                idx_map[(int(J_pat.indices[ptr]), col)] = ptr
        const_data = np.zeros(J_pat.nnz, dtype=float)
        for (r, c), ptr in idx_map.items():
            const_data[ptr] = J_const[r, c]
        b_ptrs = np.array([idx_map[(int(r), int(c))] for r, c in zip(b_rows, b_cols)], dtype=int)
        indptr = J_pat.indptr
        indices = J_pat.indices

        def jac(t, y):
            data = const_data.copy()
            np.add.at(data, b_ptrs, b_vals * y[b_other])
            return sparse.csc_matrix((data, indices, indptr), shape=(n_sp, n_sp))
    else:
        def jac(t, y):
            J = J_const.copy()
            np.add.at(J, (b_rows, b_cols), b_vals * y[b_other])
            return J

    return rhs, jac


def run_ten_rounds(
    model,
    free_carry=FREE_CARRY_DEFAULT,
    origami_retention=1.0,
    compute_s=COMPUTE_SECONDS,
    write_s=WRITE_SECONDS,
    clear_s=CLEAR_SECONDS,
    reload_s=RELOAD_SECONDS,
    remover_nM=REMOVER_NM,
    reload_nM=RELOAD_NM,
    rate_scale=None,
    use_unprotected_Y=False,
    n_points=61,
    crosscheck_lsoda=False,
):
    rhs, jac = make_ode_and_jac(model, rate_scale=rate_scale)
    ids = model["ids"]
    keep = model["keep"]
    load_ids = [ids[f"G{k}load"] for k in range(1, 5)]
    gx_ids = [ids[f"G{k}X{k}"] for k in range(1, 5)]
    dark_ids = [ids[f"M{i}dark"] for i in range(1, 11)]
    writ_ids = [ids[f"M{i}written"] for i in range(1, 11)]

    state = np.zeros(model["n_sp"], dtype=float)
    state[load_ids] = LOADS
    state[dark_ids] = REPORTER_INIT_NM

    audit = []
    round1_reset_rows = []
    ten_round_rows = []
    timing_rows = []
    cum_t = 0.0
    worst_lsoda_err = 0.0
    worst_anchor_err = 0.0

    # Track written-state snapshots across all rounds for drift calculation
    snapshots = []

    def integrate_stage(st, duration, n_pts=n_points):
        nonlocal worst_lsoda_err, worst_anchor_err
        t_eval = np.linspace(0.0, duration, n_pts)
        sol = solve_ivp(rhs, (0.0, duration), st, method="BDF", jac=jac, t_eval=t_eval, rtol=1e-9, atol=1e-12)
        assert sol.success, f"BDF failed: {sol.message}"
        Y = np.maximum(sol.y.T, 0.0)
        # Check exact anchor conservation during kinetic stage
        for name, v in model["anchors"].items():
            init_mass = float(v @ st)
            err = float(np.max(np.abs(Y @ v - init_mass)))
            worst_anchor_err = max(worst_anchor_err, err)
        if crosscheck_lsoda:
            sol2 = solve_ivp(rhs, (0.0, duration), st, method="LSODA", t_eval=[duration], rtol=1e-8, atol=1e-11)
            assert sol2.success
            worst_lsoda_err = max(worst_lsoda_err, float(np.max(np.abs(sol2.y[:, -1] - Y[-1]))))
        return t_eval, Y

    for rnd, bits in enumerate(PATTERNS, start=1):
        begin_snap = len(snapshots)
        before_writ = state[writ_ids].copy()
        theoretical = max(
            0.0,
            float(LOADS[0])*int(bits[0]) + float(LOADS[1])*int(bits[1])
            - float(LOADS[2])*int(bits[2]) - float(LOADS[3])*int(bits[3]),
        )

        # 1. Compute
        state_c = state.copy()
        state_c[ids["K"]] += K_NM
        for k, b in enumerate(bits, start=1):
            if b == "1":
                state_c[ids[f"X{k}"]] += INPUT_NM
        t_c, Y_c = integrate_stage(state_c, compute_s)
        state = Y_c[-1].copy()
        y_before_write = float(state[ids["Ypos"]])
        snapshots.append((rnd, "compute", Y_c[:, writ_ids]))

        for t_loc, row in zip(t_c, Y_c):
            ten_round_rows.append((cum_t + t_loc, rnd, "compute", float(row[load_ids].sum()),
                                   *[float(row[w]) for w in writ_ids]))
        cum_t += compute_s

        # 2. Write
        state_w = state.copy()
        state_w[ids[f"T{rnd}"]] += TRANSLATOR_NM
        t_w, Y_w = integrate_stage(state_w, write_s)
        state = Y_w[-1].copy()
        after_write = float(state[writ_ids[rnd - 1]])
        snapshots.append((rnd, "write", Y_w[:, writ_ids]))

        # Measure time to reach 95%, 99%, 99.9% of write endpoint
        w_curve = Y_w[:, writ_ids[rnd - 1]]
        def reach_time(t_arr, y_arr, target_val, frac):
            if target_val <= 1e-6:
                return 0.0
            idx = np.where(y_arr >= frac * target_val)[0]
            return float(t_arr[idx[0]]) if len(idx) else float(t_arr[-1])

        t_w95 = reach_time(t_w, w_curve, after_write, 0.95)
        t_w99 = reach_time(t_w, w_curve, after_write, 0.99)
        t_w999 = reach_time(t_w, w_curve, after_write, 0.999)

        for t_loc, row in zip(t_w, Y_w):
            ten_round_rows.append((cum_t + t_loc, rnd, "write", float(row[load_ids].sum()),
                                   *[float(row[w]) for w in writ_ids]))
        cum_t += write_s

        # 3. PEG Wash 1
        state = np.where(keep, state * origami_retention, state * free_carry)
        after_wash1_T = float(state[ids[f"T{rnd}"]])
        gx_after_wash1 = float(state[gx_ids].sum())
        snapshots.append((rnd, "wash1", state[writ_ids][None, :]))

        # 4. Clear (add R1..R4)
        state_cl = state.copy()
        for k in range(1, 5):
            state_cl[ids[f"R{k}"]] += remover_nM
        t_cl, Y_cl = integrate_stage(state_cl, clear_s)
        state = Y_cl[-1].copy()
        gx_after_clear = float(state[gx_ids].sum())
        snapshots.append((rnd, "clear", Y_cl[:, writ_ids]))

        if rnd == 1:
            for t_loc, row in zip(t_cl, Y_cl):
                round1_reset_rows.append((
                    float(t_loc), "clear",
                    float(row[gx_ids].sum()), float(row[load_ids].sum()),
                    float(row[ids["Hpos"]] + row[ids["Hneg"]]),
                    float(row[writ_ids[0]]), float(row[writ_ids[1]])
                ))
        for t_loc, row in zip(t_cl, Y_cl):
            ten_round_rows.append((cum_t + t_loc, rnd, "clear", float(row[load_ids].sum()),
                                   *[float(row[w]) for w in writ_ids]))
        cum_t += clear_s

        # 5. Reload (add Lpos, Lneg — or bare Ypos, Yneg for anti-crosstalk control!)
        state_rl = state.copy()
        if use_unprotected_Y:
            state_rl[ids["Ypos"]] += reload_nM
            state_rl[ids["Yneg"]] += reload_nM
        else:
            state_rl[ids["Lpos"]] += reload_nM
            state_rl[ids["Lneg"]] += reload_nM
        t_rl, Y_rl = integrate_stage(state_rl, reload_s)
        state = Y_rl[-1].copy()
        hpos_end = float(state[ids["Hpos"]])
        hneg_end = float(state[ids["Hneg"]])
        gx_after_reload = float(state[gx_ids].sum())
        snapshots.append((rnd, "reload", Y_rl[:, writ_ids]))

        gy_curve = Y_rl[:, load_ids].sum(axis=1)
        t_rl99 = reach_time(t_rl, gy_curve, float(gy_curve[-1]), 0.99)
        t_rl999 = reach_time(t_rl, gy_curve, float(gy_curve[-1]), 0.999)

        if rnd == 1:
            for t_loc, row in zip(t_rl, Y_rl):
                round1_reset_rows.append((
                    float(clear_s + t_loc), "reload",
                    float(row[gx_ids].sum()), float(row[load_ids].sum()),
                    float(row[ids["Hpos"]] + row[ids["Hneg"]]),
                    float(row[writ_ids[0]]), float(row[writ_ids[1]])
                ))
        for t_loc, row in zip(t_rl, Y_rl):
            ten_round_rows.append((cum_t + t_loc, rnd, "reload", float(row[load_ids].sum()),
                                   *[float(row[w]) for w in writ_ids]))
        cum_t += reload_s

        # 6. PEG Wash 2
        state = np.where(keep, state * origami_retention, state * free_carry)
        snapshots.append((rnd, "wash2", state[writ_ids][None, :]))

        # Compute per-round metrics
        block = np.concatenate([arr for _, _, arr in snapshots[begin_snap:]], axis=0)
        prev_drift = float(np.max(np.abs(block[:, :rnd - 1] - before_writ[:rnd - 1]))) if rnd > 1 else 0.0
        post_write_block = np.concatenate([arr[:, rnd - 1] for _, _, arr in snapshots[begin_snap + 2:]])
        reset_drift = float(np.max(np.abs(post_write_block - after_write)))
        premature = float(np.max(block[:, rnd:])) if rnd < 10 else 0.0
        expected_loads = LOADS * (origami_retention ** (2 * rnd))
        min_reload_frac = float(np.min(state[load_ids] / expected_loads))

        audit.append(dict(
            round=rnd, bits=bits, expected_nM=theoretical,
            free_Ypos_before_write_nM=y_before_write,
            after_write_nM=after_write,
            after_reset_nM=float(state[writ_ids[rnd - 1]]),
            abs_write_error_nM=abs(after_write - theoretical),
            after_wash1_T_nM=after_wash1_T,
            gx_after_wash1_nM=gx_after_wash1,
            gx_after_clear_nM=gx_after_clear,
            gx_after_reload_nM=gx_after_reload,
            Hpos_end_reload_nM=hpos_end,
            Hneg_end_reload_nM=hneg_end,
            earlier_max_drift_nM=prev_drift,
            reset_max_drift_nM=reset_drift,
            future_max_written_nM=premature,
            min_reload_fraction=min_reload_frac,
        ))
        timing_rows.append(dict(
            round=rnd, bits=bits,
            write_t95_s=t_w95, write_t99_s=t_w99, write_t999_s=t_w999,
            reload_t99_s=t_rl99, reload_t999_s=t_rl999,
        ))

    # Final Table 1 summary
    final_table = []
    for i in range(1, 11):
        w_id = writ_ids[i - 1]
        after_own = audit[i - 1]["after_write_nM"]
        held_drift = max(
            float(np.max(np.abs(arr[:, i - 1] - after_own)))
            for r, nm, arr in snapshots
            if r > i or (r == i and nm not in ("compute", "write"))
        )
        final_table.append(dict(
            address=i, bits=PATTERNS[i - 1], gate=f"T{i}",
            theoretical_nM=audit[i - 1]["expected_nM"],
            end_of_writing_nM=after_own,
            after_round10_reset_nM=float(state[w_id]),
            abs_final_error_nM=abs(float(state[w_id]) - audit[i - 1]["expected_nM"]),
            max_held_drift_nM=held_drift,
        ))

    summary = dict(
        species=model["n_sp"],
        directed_reactions=model["n_rx"],
        anchored_species=int(keep.sum()),
        free_species=int((~keep).sum()),
        max_write_error_nM=max(r["abs_write_error_nM"] for r in audit),
        max_final_error_nM=max(r["abs_final_error_nM"] for r in final_table),
        max_held_drift_nM=max(r["max_held_drift_nM"] for r in final_table),
        max_premature_nM=max(r["future_max_written_nM"] for r in audit),
        min_reload_fraction=min(r["min_reload_fraction"] for r in audit),
        round1_final_nM=final_table[0]["after_round10_reset_nM"],
        round10_final_nM=final_table[9]["after_round10_reset_nM"],
        round1_Hpos_reload_nM=audit[0]["Hpos_end_reload_nM"],
        round1_Hneg_reload_nM=audit[0]["Hneg_end_reload_nM"],
        worst_anchor_conservation_err_nM=worst_anchor_err,
        worst_bdf_vs_lsoda_err_nM=worst_lsoda_err,
    )
    return summary, audit, final_table, round1_reset_rows, ten_round_rows, timing_rows


def save_csv(path: Path, fieldnames, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(fieldnames)
        w.writerows(rows)


def save_dict_csv(path: Path, dicts):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(dicts[0].keys()))
        w.writeheader()
        w.writerows(dicts)


def main():
    root = Path(__file__).resolve().parent.parent
    out_dir = root / "results" / "results_10rounds"
    out_dir.mkdir(parents=True, exist_ok=True)

    model = load_crn(root / "model" / "web_10addr_1based.crn")
    print(f"Loaded official Visual DSD CRN: {model['n_sp']} species, {model['n_rx']} directed reactions "
          f"({int(model['keep'].sum())} anchored, {int((~model['keep']).sum())} free).")

    summary, audit, final_table, r1_rows, ten_rows, timing_rows = run_ten_rounds(
        model, crosscheck_lsoda=True
    )

    save_dict_csv(out_dir / "round_audit.csv", audit)
    save_dict_csv(out_dir / "final_table1.csv", final_table)
    save_dict_csv(out_dir / "timing_analysis.csv", timing_rows)
    save_csv(
        out_dir / "fig3c_round1_reset.csv",
        ["reset_time_s", "phase", "G_X_total_nM", "G_Y_total_nM", "H_released_nM", "Address1_nM", "Address2_nM"],
        r1_rows,
    )
    save_csv(
        out_dir / "fig4b_ten_rounds.csv",
        ["time_s", "round", "phase", "G_Y_total_nM"] + [f"Address{i}_nM" for i in range(1, 11)],
        ten_rows,
    )
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("\n=== PLAN A 10-ROUND SUMMARY ===")
    for k, v in summary.items():
        print(f"  {k}: {v}")

    print("\n=== TABLE 1 (PLAN A) ===")
    print(f"{'Addr':>4} {'Input':>6} {'Gate':>4} {'Theory':>7} {'EndWrite':>11} {'EndR10':>11} {'Drift':>11}")
    for r in final_table:
        print(f"{r['address']:>4} {r['bits']:>6} {r['gate']:>4} {r['theoretical_nM']:>7.1f} "
              f"{r['end_of_writing_nM']:>11.6f} {r['after_round10_reset_nM']:>11.6f} {r['max_held_drift_nM']:>11.6e}")


if __name__ == "__main__":
    main()
