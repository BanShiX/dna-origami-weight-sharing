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
    """Fig. 2(a) right panel: clean 1-10 nM release curves with '1', '10', and a smooth vertical gradient arrow."""
    rows = read_csv_dict(RSENS / "expD2_fig2a_release_kinetics.csv")
    t = np.array([float(r["time_s"]) for r in rows])

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(2.90, 3.10), sharex=True)
    fig.subplots_adjust(hspace=0.34)

    pos_colors = CMAP_YPOS(np.linspace(0.0, 1.0, 10))
    neg_colors = CMAP_YNEG(np.linspace(0.0, 1.0, 10))

    for c in range(1, 11):
        yp = np.array([float(r[f"Ypos_{c}nM"]) for r in rows])
        yn = np.array([float(r[f"Yneg_{c}nM"]) for r in rows])
        ax1.plot(t, yp, color=pos_colors[c - 1], lw=1.3)
        ax2.plot(t, yn, color=neg_colors[c - 1], lw=1.3)

    # Label only '1' and '10', and draw a smooth vertical vector gradient arrow from 1 to 10
    from matplotlib.patches import Polygon
    arrow_x = 648.0
    for ax, cmap, cols, y_bot, y_top in [
        (ax1, CMAP_YPOS, pos_colors, float(rows[-1]["Ypos_1nM"]), float(rows[-1]["Ypos_10nM"])),
        (ax2, CMAP_YNEG, neg_colors, float(rows[-1]["Yneg_1nM"]), float(rows[-1]["Yneg_10nM"])),
    ]:
        ax.text(arrow_x, y_bot, "1", va="center", ha="center", fontsize=11.2,
                color=cols[0], fontweight="bold")
        ax.text(arrow_x, y_top, "10", va="center", ha="center", fontsize=11.2,
                color=cols[-1], fontweight="bold")
        # Smooth vector gradient shaft between '1' and '10'
        y_start = y_bot + 1.05
        y_head_base = y_top - 1.85
        y_head_tip = y_top - 0.95
        n_seg = 48
        ys = np.linspace(y_start, y_head_base, n_seg + 1)
        half_w = 5.5
        for k in range(n_seg):
            frac = (k + 0.5) / n_seg
            rect = Polygon(
                [(arrow_x - half_w, ys[k]), (arrow_x + half_w, ys[k]),
                 (arrow_x + half_w, ys[k + 1] + 0.04), (arrow_x - half_w, ys[k + 1] + 0.04)],
                closed=True, facecolor=cmap(frac), edgecolor="none", zorder=3
            )
            ax.add_patch(rect)
        # Arrowhead pointing up toward '10'
        head = Polygon(
            [(arrow_x - 14.5, y_head_base), (arrow_x + 14.5, y_head_base), (arrow_x, y_head_tip)],
            closed=True, facecolor=cols[-1], edgecolor="none", zorder=4
        )
        ax.add_patch(head)

    for ax, sym in [(ax1, "+"), (ax2, "\u2212")]:
        ax.text(0.0, 1.03, "Y", transform=ax.transAxes, ha="left", va="bottom",
                fontsize=12.2, fontweight="bold", color=COL_TEXT)
        ax.text(0.052, 1.085, sym, transform=ax.transAxes, ha="left", va="bottom",
                fontsize=8.6, fontweight="bold", color=COL_TEXT)
        ax.text(0.105, 1.03, "output (nM)", transform=ax.transAxes, ha="left", va="bottom",
                fontsize=12.2, fontweight="bold", color=COL_TEXT)
        ax.set_xlim(0, 700)
        ax.set_ylim(0, 10.8)
        ax.set_yticks([0, 5, 10])
        ax.set_xticks([0, 300, 600])
        ax.tick_params(labelsize=11.2, colors=COL_TEXT)
        ax.grid(False)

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
    """Fig. 5 (2-panel streamlined version):
    (a) Residual carry-over tolerance (0.001% - 1.0%) comparing Protected L vs Bare Y+/Y-.
    (b) Reaction-time vs accuracy trade-off from 53.3 h down to 20.0 h and faster schedules."""
    expA = read_csv_dict(RSENS / "expA_residual_and_H_protection.csv")
    expD1 = read_csv_dict(RSENS / "expD1_timing_and_speedup.csv")

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(6.4, 2.65))
    fig.subplots_adjust(wspace=0.34)

    # --- (a) Residual carry-over tolerance (pure simulation sweep: 0.001%, 0.01%, 0.1%, 1.0%) ---
    all_res = {}
    for r in expA:
        all_res[(round(float(r["residual_pct"]), 4), r["mode"])] = float(r["max_held_drift_nM"])

    fcs = [0.001, 0.01, 0.1, 1.0]
    fc_lbls = ["0.001%", "0.01%", "0.1%", "1.0%"]
    prot_drift = [all_res[(fc, "Protected_L")] for fc in fcs]
    unprot_drift = [all_res[(fc, "Unprotected_Y")] for fc in fcs]

    xA = np.arange(len(fcs))
    w = 0.34
    axA.bar(xA - w/2, prot_drift, width=w, color=COL_F5_GOOD, label=r"Protected L ($\mathrm{Y}\cdot\mathrm{H}$)", zorder=3)
    axA.bar(xA + w/2, unprot_drift, width=w, color=COL_F5_WARN, label=r"Bare $\mathrm{Y}^+ / \mathrm{Y}^-$", zorder=3)
    axA.axhline(0.02, color="#64748B", ls="--", lw=1.0, label="0.02 nM tol.", zorder=2)
    axA.set_yscale("log")
    axA.set_ylim(1e-8, 30.0)
    axA.set_yticks([1e-8, 1e-6, 1e-4, 1e-2, 1e0])
    axA.set_yticklabels(["1e-8", "1e-6", "1e-4", "1e-2", "1"], fontsize=8.4)
    axA.set_xticks(xA)
    axA.set_xticklabels(fc_lbls, fontsize=8.4)
    axA.set_xlabel("Free-strand residual per wash", fontsize=9.0, fontweight="bold", color=COL_TEXT, labelpad=4)
    axA.set_ylabel("Max 10-round drift (nM)", fontsize=9.0, fontweight="bold", color=COL_TEXT)
    axA.set_title("(a) Residual carry-over & H protection", fontsize=9.5, fontweight="bold", loc="left", pad=7, color=COL_TEXT)
    axA.tick_params(colors=COL_TEXT)
    axA.legend(frameon=False, fontsize=8.0, loc="upper left", handlelength=1.3, labelspacing=0.28)
    axA.grid(False)

    # --- (b) Reaction-time vs accuracy trade-off ---
    hrs = [float(r["total_hours"]) for r in expD1]
    errs = [float(r["max_final_error_nM"]) for r in expD1]
    short_names = ["Nominal\n(53.3 h)", "Compact\n(20.0 h)", "Fast 1× (13.3 h)", "Fast 2× (10.0 h)", "Ultra 4× (5.0 h)"]
    axB.plot(hrs, errs, "-o", color=COL_F5_LINE, lw=1.7, ms=5.8, mfc=COL_F5_GOOD, mec=COL_F5_LINE, zorder=3)
    axB.axhline(0.1, color="#64748B", ls="--", lw=1.0, label="0.1 nM tol.", zorder=2)
    ann_specs = [
        ((-4, 18), "center"),
        ((2, -22), "center"),
        ((8, 4), "left"),
        ((8, 6), "left"),
        ((8, 5), "left"),
    ]
    for h, e, nm, ((dx, dy), ha) in zip(hrs, errs, short_names, ann_specs):
        axB.annotate(nm, (h, e), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center",
                     fontsize=8.0, fontweight="bold" if h in (53.333333333333336, 20.0) else "normal",
                     color=COL_F5_GOOD if h == 20.0 else COL_TEXT)
    axB.set_yscale("log")
    axB.set_xlim(0, 62)
    axB.set_ylim(2e-3, 4.5)
    axB.set_yticks([1e-2, 1e-1, 1e0])
    axB.set_yticklabels(["0.01", "0.1", "1"], fontsize=8.4)
    axB.set_xlabel("Total 10-round reaction time (h)", fontsize=9.0, fontweight="bold", color=COL_TEXT, labelpad=4)
    axB.set_ylabel("Max 10-round final error (nM)", fontsize=9.0, fontweight="bold", color=COL_TEXT)
    axB.set_title("(b) Reaction-time vs. accuracy trade-off", fontsize=9.5, fontweight="bold", loc="left", pad=7, color=COL_TEXT)
    axB.tick_params(labelsize=8.4, colors=COL_TEXT)
    axB.legend(frameon=False, fontsize=8.0, loc="upper right", handlelength=1.3)
    axB.grid(False)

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
