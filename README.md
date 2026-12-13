# DNA Origami-Based Surface-Confined Computing for Information Storage and Weight Sharing

Reproducibility repository for the BIC-TA 2026 conference paper:

> **DNA Origami-Based Surface-Confined Computing for Information Storage and Weight Sharing**  
> Kang Wang, Zhixiang Yin, Shuaiqi Liu, Genglin Chen, and Zhen Tang*  
> School of Mathematics, Physics and Statistics, Shanghai University of Engineering Science, Shanghai 201620, China

This repository provides the official Visual DSD domain-level model, its compiled chemical reaction network (CRN), and standalone Python scripts implementing multi-round reagent addition, 40-stage ODE integration, PEG purification concentration updates, all 60 sensitivity/timing/literature-PEG benchmark simulations, and vector figure generation.

---

## Repository Structure

```text
.
├── model/
│   ├── closure_10_planA_1based.dna    # Official Visual DSD model (1-based domain & address notation)
│   └── web_10addr_1based.crn          # Compiled CRN exported from Visual DSD Web (364 species, 427 records, 680 directed reactions)
├── scripts/
│   ├── run_planA_10rounds.py          # Main 10-round staged ODE simulation (BDF + LSODA cross-check) -> Table 1, Figs. 3c, 4b–c
│   ├── run_planA_sensitivity.py       # 46-case robustness, kinetic perturbation, leakage, timing & Fig. 2a release suite (Exp A–D) -> Figs. 2a, 5
│   ├── run_planA_peg_literature.py    # 14-case literature-grounded PEG & coupled origami-loss suite (Exp E) -> Table 2, Fig. 5a–b
│   └── generate_figures.py            # Generates publication-quality vector plots (PDF/SVG/PNG)
├── results/
│   ├── results_10rounds/              # Pre-computed nominal 10-round trajectories, Table 1 CSV & summary.json
│   └── results_sensitivity/           # Pre-computed 60-case sensitivity & literature PEG CSVs
├── requirements.txt
└── LICENSE
```

---

## Quick Start (Full Reproduction)

### 1. Install Dependencies

Requires Python 3.9+ and standard scientific Python packages:

```bash
pip install -r requirements.txt
```

### 2. Run Main 10-Round Simulation (Table 1 & Figures 3c, 4b–c)

```bash
python scripts/run_planA_10rounds.py
```

This script directly parses `model/web_10addr_1based.crn`, verifies the exact stoichiometric partition into **160 origami-anchored species** and **204 free species**, integrates all 40 kinetic stages (10 rounds × {compute, write, clear, reload} + 20 PEG washes) using SciPy `BDF` with an analytical Jacobian, cross-checks against `LSODA`, and writes outputs to `results/results_10rounds/`.

### 3. Run Sensitivity, Timing, and Literature PEG Suites (60 Full 10-Round Runs)

```bash
python scripts/run_planA_sensitivity.py
python scripts/run_planA_peg_literature.py
```

Outputs are written to `results/results_sensitivity/` (`expA_residual_and_H_protection.csv`, `expB_origami_loss.csv`, `expB_origami_loss_by_address.csv`, `expC1_kinetic_rates.csv`, `expC2_incomplete_reset.csv`, `expC3_basal_leakage.csv`, `expD1_timing_and_speedup.csv`, `expD2_fig2a_release_kinetics.csv`, and `expE_literature_peg.csv`).

### 4. Regenerate Vector Data Plots

```bash
python scripts/generate_figures.py
```

Generates vector PDF/SVG and high-DPI PNG data panels in `figures_vector/`.

---

## Model Overview and Paper-to-Code Mapping

The model is a **well-mixed, domain-level ODE reaction network** compiled in Visual DSD (`model/closure_10_planA_1based.dna` → `model/web_10addr_1based.crn`). Origami attachment is represented via inert anchor tags (`g1`–`g4` for weight substrates $G_1$–$G_4$ and `mem1`–`mem10` for surface reporters $M_1$–$M_{10}$). During each PEG wash, anchored species concentrations are multiplied by the origami retention factor $p$ (nominal $1.0$), while free solution species are multiplied by the carry-over residual fraction $f_c$ (nominal $10^{-5}$).

| Paper Notation | Visual DSD Identifier | Role |
|---|---|---|
| $G_1$–$G_4$ anchors | `g1`–`g4` | Anchored weight-probe substrate tags |
| $M_1$–$M_{10}$ anchors | `mem1`–`mem10` | Anchored addressable reporter tags |
| $t_1$–$t_4$ | `t1^`–`t4^` | Input binding toeholds on $G_1$–$G_4$ |
| $v_1$–$v_4$ | `v1^`–`v4^` | Input removal toeholds on $X_{11}$–$X_{22}$ |
| $b$ | `b` | Shared branch-migration domain |
| $p$ (positive signal block) | `s^ e^ r^` | Positive output signal block on $Y^+$ |
| $q$ (reloading toeholds) | `qp^`, `qn^` | Direct protected reloading toeholds for $L^+ = Y^+ \cdot H^+$ and $L^- = Y^- \cdot H^-$ |
| $a_1$–$a_{10}$ | `ad1^`–`ad10^` | Address-specific reporter toeholds |

---

## Verified Key Results

- **Nominal 10-round baseline** (`p = 1.0`, `f_c = 10^-5`, 53.3 h total simulated reaction time):
  - Minimum weight-probe recovery across 10 resets: **>99.9999999%** (`99.9999999996%`)
  - Maximum absolute final error: **0.005281 nM** (Address 8: `9.994719` vs `10.0 nM`)
  - Maximum held-address drift: **5.76 × 10^-8 nM**
  - Round 1 vs. Round 10 consistency (`1111`): `7.998967 nM` vs. `7.998968 nM`
  - Solver verification (`BDF` vs. `LSODA`): max difference `2.15 × 10^-10 nM`; anchor conservation error `< 7 × 10^-12 nM`
- **Literature-grounded PEG benchmarks** (Table 2):
  - 2-cycle carry-over (`f_c = 0.6%`, full origami retention `p = 100%`): Protected $L = Y\cdot H$ passes (`0.0614 nM` error, `0.00180 nM` drift); bare $Y^{\pm}$ fails (`0.3244 nM` error, `0.2997 nM` drift).
  - Coupled 2-cycle carry-over + 97% per-cycle retention (`p_step = 0.97^2 = 94.09%`, `p^20 = 29.57%`): raw error `7.085 nM`, known-retention-normalized error `0.1432 nM` (>0.1 nM tolerance).
- **Accelerated schedule** (Fig. 5d):
  - `Compact 20.0 h` (3,600 / 2,400 / 600 / 600 s per round) reduces simulated reaction time by **62.5%** while staying within all tolerances (`0.0576 nM` max error, `6.23 × 10^-7 nM` drift, `100.0000%` recovery).
