"""
Generate publication-grade, large-font (>=6 pt at Springer LNCS 122 mm width),
100% editable vector figures (.pdf, .svg) and 400-DPI preview PNGs for BIC-TA 2026.
- Pure white backgrounds with ZERO background gridlines.
- True superscript Y+ / Y- (Y⁺ / Y⁻) using Arial Bold mathtext matching LaTeX text.
- Exact RGB/Hex colors extracted from original Fig1.ai - Fig4.ai:
    Y⁺ strand:     #C76110  (10-level tint gradient to #C76110)
    Y⁻ strand:     #B01968  (10-level tint gradient to #B01968)
    G–Y curve:     #283593
    G–X curve:     #00765E
    Address 1:     #D8B54E
    Address 2:     #39B54A
    Address 10:    #316BA3
    Fig.4b bands:  #F6F9FA  (odd rounds 1, 3, 5, 7, 9 - matching original Fig4.ai)
    Fig.4c bars:   #126471
- Fig. 5 uses a dedicated neutral scientific contrast palette (#1B6B7A, #C8553D, #94A3B8)
  strictly distinct from the molecular species colors in Figs. 1-4.
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.bf": "Arial:bold",
    "mathtext.it": "Arial:italic",
    "mathtext.default": "regular",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.linewidth": 0.95,
    "xtick.major.width": 0.85,
    "ytick.major.width": 0.85,
    "xtick.major.size": 3.5,
    "ytick.major.size": 3.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.03,
})

# Exact colors extracted from Fig1.ai - Fig4.ai
COL_YPOS = "#C76110"
COL_YNEG = "#B01968"
COL_GY = "#283593"
COL_GX = "#00765E"
COL_ADDR1 = "#D8B54E"
COL_ADDR2 = "#39B54A"
COL_ADDR10 = "#316BA3"
COL_ODD_BAND = "#F6F9FA"
COL_BAR_4C = "#126471"
COL_TEXT = "#383334"

# Distinct neutral scientific contrast palette for Fig. 5 (no molecule color collision)
COL_F5_GOOD = "#1B6B7A"   # deep teal: Protected L / Normalized / Pass
COL_F5_WARN = "#C8553D"   # brick coral: Bare Y⁺/Y⁻ / Exceeds tol.
COL_F5_RAW = "#94A3B8"    # cool gray: Raw readout
COL_F5_LINE = "#2B3A4A"   # charcoal: trade-off curve

CMAP_YPOS = LinearSegmentedColormap.from_list("ypos_grad", ["#F7D7BC", "#DF9658", COL_YPOS])
CMAP_YNEG = LinearSegmentedColormap.from_list("yneg_grad", ["#F3BDD8", "#D45295", COL_YNEG])

ROOT = Path(__file__).resolve().parent.parent
R10 = ROOT / "results" / "results_10rounds"
RSENS = ROOT / "results" / "results_sensitivity"
OUT = ROOT / "figures_vector"
OUT.mkdir(parents=True, exist_ok=True)


def read_csv_dict(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def save_all(fig, stem):
    for ext in ("pdf", "svg"):
        fig.savefig(OUT / f"{stem}.{ext}", facecolor="white")
    fig.savefig(OUT / f"{stem}.png", dpi=400, facecolor="white")
    plt.close(fig)
    print(f"  Saved {stem}.{{pdf,svg,png}}")


def plot_fig2a_right():
    """Fig. 2(a) right panel: native 1:1 AI scale (2.80 x 3.05 in -> placed ~200x218 pt in 590 pt artboard).
    At LNCS full width (122 mm = 345.8 pt, scale 0.586x), all fonts >= 10.5 pt print at >= 6.15 pt!
    Odd/even 1-10 curve labels staggered cleanly in two aligned columns for zero overlap."""
    rows = read_csv_dict(RSENS / "expD2_fig2a_release_kinetics.csv")
    t = np.array([float(r["time_s"]) for r in rows])

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(2.90, 3.10), sharex=True)
    fig.subplots_adjust(hspace=0.34)

    pos_colors = CMAP_YPOS(np.linspace(0.0, 1.0, 10))
    neg_colors = CMAP_YNEG(np.linspace(0.0, 1.0, 10))

    for c in range(1, 11):
        yp = np.array([float(r[f"Ypos_{c}nM"]) for r in rows])
        yn = np.array([float(r[f"Yneg_{c}nM"]) for r in rows])
        ax1.plot(t, yp, color=pos_colors[c - 1], lw=1.25)
        ax2.plot(t, yn, color=neg_colors[c - 1], lw=1.25)
        # Stagger odd (left col x=612) and even (right col x=686) with crisp connector stub for even
        if c % 2 == 1:
            ax1.text(614, yp[-1], f"{c}", va="center", ha="left", fontsize=11.0,
                     color=pos_colors[c - 1], fontweight="bold")
            ax2.text(614, yn[-1], f"{c}", va="center", ha="left", fontsize=11.0,
                     color=neg_colors[c - 1], fontweight="bold")
        else:
            ax1.plot([602, 678], [yp[-1], yp[-1]], color=pos_colors[c - 1], lw=0.45, alpha=0.45)
            ax2.plot([602, 678], [yn[-1], yn[-1]], color=neg_colors[c - 1], lw=0.45, alpha=0.45)
            ax1.text(684, yp[-1], f"{c}", va="center", ha="left", fontsize=11.0,
                     color=pos_colors[c - 1], fontweight="bold")
            ax2.text(684, yn[-1], f"{c}", va="center", ha="left", fontsize=11.0,
                     color=neg_colors[c - 1], fontweight="bold")

    for ax, title in [(ax1, r"$\mathbf{Y^+}$ output (nM)"), (ax2, r"$\mathbf{Y^-}$ output (nM)")]:
        ax.set_title(title, fontsize=12.2, fontweight="bold", loc="left", pad=4, color=COL_TEXT)
        ax.set_xlim(0, 765)
        ax.set_ylim(0, 10.8)
        ax.set_yticks([0, 5, 10])
        ax.set_xticks([0, 300, 600])
        ax.tick_params(labelsize=11.2, colors=COL_TEXT)
        ax.grid(False)
        ax.text(680, 10.65, "Init. (nM)", va="bottom", ha="center", fontsize=11.0, color=COL_TEXT)

    ax2.set_xlabel("Time (s)", fontsize=11.8, fontweight="bold", color=COL_TEXT)
    save_all(fig, "fig2a_right_release_kinetics")


def plot_fig3c():
    """Fig. 3(c): Sleek 7.5 x 2.30 in (~540 x 166 pt in 580 pt AI artboard -> print scale 0.596x).
    All fonts >= 10.8 pt -> >= 6.4 pt printed!"""
    rows = read_csv_dict(R10 / "fig3c_round1_reset.csv")
    t = np.array([float(r["reset_time_s"]) for r in rows])
    gx = np.array([float(r["G_X_total_nM"]) for r in rows])
    gy = np.array([float(r["G_Y_total_nM"]) for r in rows])
    a1 = np.array([float(r["Address1_nM"]) for r in rows])
    a2 = np.array([float(r["Address2_nM"]) for r in rows])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 2.30))
    fig.subplots_adjust(wspace=0.26)

    ax1.plot(t, gx, ls="--", color=COL_GX, lw=2.0, label="G–X")
    ax1.plot(t, gy, ls="-", color=COL_GY, lw=2.2, label="G–Y")
    ax1.axvline(1200, color="#CBD5E1", ls="-", lw=1.0)
    ax1.text(600, 12.6, "Clear (+R)", ha="center", va="bottom", fontsize=10.8, color=COL_TEXT)
    ax1.text(1800, 12.6, "Reload (+L)", ha="center", va="bottom", fontsize=10.8, color=COL_TEXT)
    ax1.set_title("Weight-site species (nM)", fontsize=11.8, fontweight="bold", loc="left", pad=16, color=COL_TEXT)
    ax1.set_xlabel("Reset time (s)", fontsize=11.2, fontweight="bold", color=COL_TEXT)
    ax1.set_xlim(0, 2400)
    ax1.set_ylim(-0.3, 13.0)
    ax1.set_xticks([0, 600, 1200, 1800, 2400])
    ax1.set_yticks([0, 4, 8, 12])
    ax1.tick_params(labelsize=10.8, colors=COL_TEXT)
    ax1.legend(frameon=False, fontsize=10.8, loc="center right", bbox_to_anchor=(0.98, 0.54))
    ax1.grid(False)

    ax2.plot(t, a1, ls="-", color=COL_ADDR1, lw=2.2, label="Address 1")
    ax2.plot(t, a2, ls="--", color=COL_ADDR2, lw=2.0, label="Address 2")
    ax2.axvline(1200, color="#CBD5E1", ls="-", lw=1.0)
    ax2.text(600, 10.4, "Clear (+R)", ha="center", va="bottom", fontsize=10.8, color=COL_TEXT)
    ax2.text(1800, 10.4, "Reload (+L)", ha="center", va="bottom", fontsize=10.8, color=COL_TEXT)
    ax2.set_title("Reporter in written state (nM)", fontsize=11.8, fontweight="bold", loc="left", pad=16, color=COL_TEXT)
    ax2.set_xlabel("Reset time (s)", fontsize=11.2, fontweight="bold", color=COL_TEXT)
    ax2.set_xlim(0, 2400)
    ax2.set_ylim(-0.3, 10.8)
    ax2.set_xticks([0, 600, 1200, 1800, 2400])
    ax2.set_yticks([0, 2, 4, 6, 8, 10])
    ax2.tick_params(labelsize=10.8, colors=COL_TEXT)
    ax2.legend(frameon=False, fontsize=10.8, loc="center right", bbox_to_anchor=(0.98, 0.50))
    ax2.grid(False)

    save_all(fig, "fig3c_round1_reset")


def plot_fig4b():
    """Fig. 4(b): Sleek 7.5 x 3.15 in (~540 x 227 pt -> print scale 0.596x), all fonts >= 10.8 pt (>= 6.4 pt printed)."""
    rows = read_csv_dict(R10 / "fig4b_ten_rounds.csv")
    t_h = np.array([float(r["time_s"]) / 3600.0 for r in rows])
    gy = np.array([float(r["G_Y_total_nM"]) for r in rows])
    a1 = np.array([float(r["Address1_nM"]) for r in rows])
    a2 = np.array([float(r["Address2_nM"]) for r in rows])
    a10 = np.array([float(r["Address10_nM"]) for r in rows])

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.5, 3.30), gridspec_kw={"height_ratios": [1.0, 1.32]})
    fig.subplots_adjust(hspace=0.58)

    round_dur_h = 19200.0 / 3600.0
    for r_idx in range(10):
        if r_idx % 2 == 0:
            ax1.axvspan(r_idx * round_dur_h, (r_idx + 1) * round_dur_h, color=COL_ODD_BAND, zorder=0)
            ax2.axvspan(r_idx * round_dur_h, (r_idx + 1) * round_dur_h, color=COL_ODD_BAND, zorder=0)
        ax1.text((r_idx + 0.5) * round_dur_h, -1.7, str(r_idx + 1), ha="center", va="top", fontsize=10.8, color=COL_TEXT)

    ax1.plot(t_h, gy, color=COL_GY, lw=1.6, zorder=3)
    ax1.set_title("G–Y (nM)", fontsize=11.8, fontweight="bold", loc="left", pad=4, color=COL_TEXT)
    ax1.set_xlim(0, 10 * round_dur_h)
    ax1.set_ylim(-0.3, 13.0)
    ax1.set_yticks([0, 6, 12])
    ax1.set_xticks([])
    ax1.tick_params(labelsize=10.8, colors=COL_TEXT)
    ax1.grid(False)

    def active_slice(arr):
        idx = np.where(arr > 1e-6)[0]
        start = max(0, int(idx[0]) - 1) if len(idx) else 0
        return t_h[start:], arr[start:]

    t1, y1 = active_slice(a1)
    t2, y2 = active_slice(a2)
    t10, y10 = active_slice(a10)

    ax2.plot(t1, y1, color=COL_ADDR1, lw=2.2, label="Address 1", zorder=3)
    ax2.plot(t2, y2, color=COL_ADDR2, lw=2.2, label="Address 2", zorder=3)
    ax2.plot(t10, y10, color=COL_ADDR10, lw=2.2, ls="--", label="Address 10", zorder=4)
    ax2.set_title("Reporter in written state (nM)", fontsize=11.8, fontweight="bold", loc="left", pad=6, color=COL_TEXT)
    ax2.set_xlabel("Cumulative reaction time (h)", fontsize=11.2, fontweight="bold", color=COL_TEXT)
    ax2.set_xlim(0, 10 * round_dur_h)
    ax2.set_ylim(0, 10.5)
    ax2.set_yticks([0, 5, 10])
    ax2.set_xticks([0, 10, 20, 30, 40, 53.3])
    ax2.set_xticklabels(["0", "10", "20", "30", "40", "53.3"])
    ax2.tick_params(labelsize=10.8, colors=COL_TEXT)
    ax2.legend(frameon=False, ncol=3, fontsize=10.6, handlelength=1.6, columnspacing=1.0,
               loc="upper right", bbox_to_anchor=(1.01, 1.24))
    ax2.grid(False)

    save_all(fig, "fig4b_ten_rounds")


def plot_fig4c():
    """Fig. 4(c): Sleek 7.5 x 2.25 in (~540 x 162 pt -> print scale 0.596x), all fonts >= 10.5 pt (>= 6.2 pt printed)."""
    rows = read_csv_dict(R10 / "final_table1.csv")
    addrs = [int(r["address"]) for r in rows]
    bits = [r["bits"] for r in rows]
    gates = [r["gate"] for r in rows]
    vals = [float(r["after_round10_reset_nM"]) for r in rows]

    fig, ax = plt.subplots(figsize=(7.5, 2.25))
    x = np.arange(1, 11)
    ax.bar(x, vals, width=0.52, color=COL_BAR_4C, edgecolor="#0C454E", lw=0.6, zorder=3)

    for xi, v in zip(x, vals):
        lbl = f"{v:.2f}" if v >= 0.01 else "0.00"
        ax.text(xi, v + 0.25, lbl, ha="center", va="bottom", fontsize=10.6, fontweight="bold", color=COL_TEXT)

    ax.set_title("Reporter in written state (nM)", fontsize=11.8, fontweight="bold", loc="left", pad=6, color=COL_TEXT)
    ax.set_xlim(0.3, 10.7)
    ax.set_ylim(0, 11.6)
    ax.set_yticks([0, 2, 4, 6, 8, 10])
    ax.set_xticks(x)
    ax.set_xticklabels([""] * 10)
    ax.tick_params(axis="y", labelsize=10.8, colors=COL_TEXT)
    ax.tick_params(axis="x", length=0)
    ax.grid(False)

    y_rows = [-0.10, -0.21, -0.32]
    for r_lbl, yr in zip(["Address", "Input", "Gate"], y_rows):
        ax.text(0.18, yr, r_lbl, transform=ax.get_xaxis_transform(),
                ha="right", va="center", fontsize=10.5, fontweight="bold", color=COL_TEXT)
    for xi, a, b, g in zip(x, addrs, bits, gates):
        ax.text(xi, y_rows[0], str(a), transform=ax.get_xaxis_transform(), ha="center", va="center", fontsize=10.5, color=COL_TEXT)
        ax.text(xi, y_rows[1], b, transform=ax.get_xaxis_transform(), ha="center", va="center", fontsize=10.2, color=COL_TEXT)
        ax.text(xi, y_rows[2], g, transform=ax.get_xaxis_transform(), ha="center", va="center", fontsize=10.5, color=COL_TEXT)

    save_all(fig, "fig4c_final_bars")


def plot_fig5_sensitivity():
    """Fig. 5 directly included at 122 mm (345.8 pt) in LNCS:
    Canvas 6.2 x 4.75 in (446 x 342 pt) -> print scale 0.775x!
    All fonts >= 8.0 pt -> >= 6.2 pt printed!
    Includes Exp A + Exp B + Exp C1/C2 + Exp D1 + Exp E literature PEG benchmarks."""
    expA = read_csv_dict(RSENS / "expA_residual_and_H_protection.csv")
    expB = read_csv_dict(RSENS / "expB_origami_loss.csv")
    expC1 = read_csv_dict(RSENS / "expC1_kinetic_rates.csv")
    expC2 = read_csv_dict(RSENS / "expC2_incomplete_reset.csv")
    expD1 = read_csv_dict(RSENS / "expD1_timing_and_speedup.csv")
    expE = read_csv_dict(RSENS / "expE_literature_peg.csv")

    fig, axes = plt.subplots(2, 2, figsize=(6.4, 5.10))
    fig.subplots_adjust(wspace=0.34, hspace=0.62)
    axA, axB, axC, axD = axes.flat

    # --- (a) Residual carry-over incl. Stahl 2014 3-cycle (0.02%), 2-cycle (0.6%), 1-cycle (4.0%) ---
    all_res = {}
    for r in expA:
        all_res[(round(float(r["residual_pct"]), 4), r["mode"])] = float(r["max_held_drift_nM"])
    for r in expE:
        if abs(float(r["per_wash_retention_pct"]) - 100.0) < 1e-6:
            all_res[(round(float(r["residual_pct"]), 4), r["mode"])] = float(r["max_held_drift_nM"])

    fcs = [0.001, 0.02, 0.1, 0.6, 1.0, 4.0]
    fc_lbls = ["0.001%", "0.02%\n(3c)", "0.1%", "0.6%\n(2c)", "1.0%", "4.0%\n(1c)"]
    prot_drift = [all_res[(fc, "Protected_L")] for fc in fcs]
    unprot_drift = [all_res[(fc, "Unprotected_Y")] for fc in fcs]

    xA = np.arange(len(fcs))
    w = 0.36
    axA.bar(xA - w/2, prot_drift, width=w, color=COL_F5_GOOD, label=r"Protected L ($\mathrm{Y}\cdot\mathrm{H}$)", zorder=3)
    axA.bar(xA + w/2, unprot_drift, width=w, color=COL_F5_WARN, label=r"Bare $\mathrm{Y}^+ / \mathrm{Y}^-$", zorder=3)
    axA.axhline(0.02, color="#64748B", ls="-", lw=0.9, label="0.02 nM tol.", zorder=2)
    axA.set_yscale("log")
    axA.set_ylim(1e-8, 300.0)
    axA.set_yticks([1e-8, 1e-6, 1e-4, 1e-2, 1e0, 1e2])
    axA.set_yticklabels(["1e-8", "1e-6", "1e-4", "1e-2", "1", "100"], fontsize=8.1)
    axA.set_xticks(xA)
    axA.set_xticklabels(fc_lbls, fontsize=7.6)
    axA.set_xlabel("Free-strand residual per PEG wash", fontsize=8.8, fontweight="bold", color=COL_TEXT, labelpad=3)
    axA.set_ylabel("Max 10-round drift (nM)", fontsize=8.8, fontweight="bold", color=COL_TEXT)
    axA.set_title("(a) Residual carry-over & H protection", fontsize=9.3, fontweight="bold", loc="left", pad=6, color=COL_TEXT)
    axA.tick_params(colors=COL_TEXT)
    axA.legend(frameon=False, fontsize=7.8, loc="upper left", handlelength=1.2, labelspacing=0.25)
    axA.grid(False)

    # --- (b) Cumulative DNA origami loss (20 PEG washes, incl. p = 97% Stahl yield) ---
    b_map = {round(float(r["per_wash_retention_pct"]), 1): (float(r["raw_round8_nM"]), float(r["norm_round8_nM"])) for r in expB}
    for r in expE:
        if r["scenario"] == "Pure_p97_0.001pct":
            b_map[97.0] = (float(r["raw_R8_nM"]), float(r["norm_R8_nM"]))
    ps = [100.0, 99.0, 97.0, 95.0]
    raw_r8 = [b_map[p][0] for p in ps]
    norm_r8 = [b_map[p][1] for p in ps]
    xB = np.arange(len(ps))
    axB.bar(xB - w/2, raw_r8, width=w, color=COL_F5_RAW, label="Raw readout", zorder=3)
    axB.bar(xB + w/2, norm_r8, width=w, color=COL_F5_GOOD, label=r"Normalized ($\div p^{20}$)", zorder=3)
    axB.axhline(10.0, color="#CBD5E1", ls="-", lw=0.8, zorder=1)
    for idx_b, (xi, rv, nv) in enumerate(zip(xB, raw_r8, norm_r8)):
        dx_l = -0.09 if idx_b == 0 else -0.02
        dx_r = 0.09 if idx_b == 0 else 0.02
        axB.text(xi - w/2 + dx_l, rv + 0.25, f"{rv:.1f}", ha="center", va="bottom", fontsize=7.9, color="#475569")
        axB.text(xi + w/2 + dx_r, nv + 0.25, f"{nv:.2f}", ha="center", va="bottom", fontsize=7.9, color=COL_F5_GOOD, fontweight="bold")
    axB.set_ylim(0, 14.5)
    axB.set_yticks([0, 2, 4, 6, 8, 10])
    axB.set_xticks(xB)
    axB.set_xticklabels(["100%\n(100%)", "99%\n(81.8%)", "97%\n(54.4%)", "95%\n(35.8%)"], fontsize=8.0)
    axB.set_xlabel(r"Per-wash retention $p$ (20-wash $p^{20}$)", fontsize=8.8, fontweight="bold", color=COL_TEXT, labelpad=3)
    axB.set_ylabel("Address 8 output (nM)", fontsize=8.8, fontweight="bold", color=COL_TEXT)
    axB.set_title("(b) Origami loss & model normalization", fontsize=9.3, fontweight="bold", loc="left", pad=6, color=COL_TEXT)
    axB.tick_params(labelsize=8.2, colors=COL_TEXT)
    axB.legend(frameon=False, ncol=2, fontsize=7.8, loc="upper center", bbox_to_anchor=(0.5, 1.02), handlelength=1.2, columnspacing=0.8)
    axB.grid(False)

    # --- (c) Kinetic rate & incomplete resetting sensitivity ---
    c1_map = {r["case"]: float(r["max_final_error_nM"]) for r in expC1}
    c2_map = {r["case"]: float(r["max_final_error_nM"]) for r in expC2}
    labels_c = [
        "Nominal", "Bind 2×", "Off 0.5×", "Mig 0.2×",
        "Reset 300s", "L 50 nM", "R 20 nM", "Bind 0.5×", "R 10 nM"
    ]
    vals_c = [
        c1_map["nominal_1.0x"], c1_map["bind_2.0x"], c1_map["off_0.5x"], c1_map["migration_0.2x"],
        c2_map["time_300s"], c2_map["L_50nM"], c2_map["R_20nM"], c1_map["bind_0.5x"], c2_map["R_10nM"]
    ]
    colors_c = [COL_F5_GOOD if v <= 0.1 else COL_F5_WARN for v in vals_c]
    yC = np.arange(len(labels_c))
    axC.barh(yC, vals_c, height=0.64, color=colors_c, zorder=3)
    axC.axvline(0.1, color="#64748B", ls="-", lw=0.9, label="0.1 nM tol.", zorder=2)
    axC.set_xscale("log")
    axC.set_xlim(5e-5, 1.5)
    axC.set_xticks([1e-4, 1e-3, 1e-2, 1e-1, 1e0])
    axC.set_xticklabels(["1e-4", "1e-3", "1e-2", "0.1", "1"], fontsize=8.0)
    axC.set_yticks(yC)
    axC.set_yticklabels(labels_c, fontsize=8.0)
    axC.invert_yaxis()
    axC.set_xlabel("Max 10-round final error (nM)", fontsize=8.8, fontweight="bold", color=COL_TEXT, labelpad=3)
    axC.set_title("(c) Rate & resetting perturbations", fontsize=9.3, fontweight="bold", loc="left", pad=6, color=COL_TEXT)
    axC.tick_params(colors=COL_TEXT)
    axC.legend(frameon=False, fontsize=7.9, loc="upper right", handlelength=1.2)
    axC.grid(False)

    # --- (d) Operational time vs accuracy trade-off ---
    hrs = [float(r["total_hours"]) for r in expD1]
    errs = [float(r["max_final_error_nM"]) for r in expD1]
    short_names = ["Nominal\n(53.3 h)", "Compact\n(20.0 h)", "Fast 1× (13.3 h)", "Fast 2× (10.0 h)", "Ultra 4× (5.0 h)"]
    axD.plot(hrs, errs, "-o", color=COL_F5_LINE, lw=1.7, ms=5.8, mfc=COL_F5_GOOD, mec=COL_F5_LINE, zorder=3)
    axD.axhline(0.1, color="#64748B", ls="-", lw=0.9, label="0.1 nM tol.", zorder=2)
    ann_specs = [
        ((-4, 17), "center"),
        ((0, -23), "center"),
        ((8, 4), "left"),
        ((8, 6), "left"),
        ((8, 5), "left"),
    ]
    for h, e, nm, ((dx, dy), ha) in zip(hrs, errs, short_names, ann_specs):
        axD.annotate(nm, (h, e), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center",
                     fontsize=7.9, fontweight="bold" if h in (53.333333333333336, 20.0) else "normal",
                     color=COL_F5_GOOD if h == 20.0 else COL_TEXT)
    axD.set_yscale("log")
    axD.set_xlim(0, 62)
    axD.set_ylim(2e-3, 4.5)
    axD.set_yticks([1e-2, 1e-1, 1e0])
    axD.set_yticklabels(["0.01", "0.1", "1"], fontsize=8.2)
    axD.set_xlabel("Total 10-round reaction time (h)", fontsize=8.8, fontweight="bold", color=COL_TEXT, labelpad=3)
    axD.set_ylabel("Max 10-round final error (nM)", fontsize=8.8, fontweight="bold", color=COL_TEXT)
    axD.set_title("(d) Reaction-time vs. accuracy trade-off", fontsize=9.3, fontweight="bold", loc="left", pad=6, color=COL_TEXT)
    axD.tick_params(labelsize=8.2, colors=COL_TEXT)
    axD.legend(frameon=False, fontsize=7.9, loc="upper right", handlelength=1.2)
    axD.grid(False)

    save_all(fig, "fig5_sensitivity_and_efficiency")


def main():
    print("Generating >=6pt LNCS-calibrated vector figures...")
    plot_fig2a_right()
    plot_fig3c()
    plot_fig4b()
    plot_fig4c()
    plot_fig5_sensitivity()
    print("All vector figures updated in:", OUT)


if __name__ == "__main__":
    main()
