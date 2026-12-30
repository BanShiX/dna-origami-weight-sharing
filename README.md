# DNA Origami-Based Surface-Confined Computing for Information Storage and Weight Sharing

This repository contains the Visual DSD models, the compiled chemical reaction network (CRN), the Python simulation scripts, and all simulation outputs that reproduce the numerical results, Table 1, and Figures 2-5 of the manuscript.

## Repository Structure

```text
├── model/
│   ├── single_rounds/                 # 10 paired single-round Visual DSD files (runnable in Visual DSD Web)
│   │   ├── round01_1111_compute_write.dsd / round01_1111_reset.dsd
│   │   ├── ...
│   │   └── round10_1111_compute_write.dsd / round10_1111_reset.dsd
│   ├── ten_rounds_model.dsd           # Full 10-address Visual DSD source model used to compile the CRN
│   └── ten_rounds_model.crn           # Compiled CRN (364 species, 427 reaction records, 680 directed reactions)
├── scripts/
│   ├── run_planA_10rounds.py          # Ten-round multi-stage ODE simulation with inter-round PEG washes
│   ├── run_planA_sensitivity.py       # Exp A, B, C1, C2, C3, D1 and Fig. 2(a) release kinetics (Exp D2)
│   ├── run_planA_peg_literature.py    # Exp E: literature-grounded PEG purification scenarios
│   └── generate_figures.py            # Vector data panels for Figs. 2(a), 3(c), 4(b), 4(c) and Fig. 5
├── results/
│   ├── results_10rounds/              # Nominal ten-round simulation outputs
│   │   ├── final_table1.csv           # Table 1
│   │   ├── summary.json               # Overall statistics and solver/conservation checks
│   │   ├── round_audit.csv            # Per-address per-round audit
│   │   ├── fig3c_round1_reset.csv     # Fig. 3(c)
│   │   ├── fig4b_ten_rounds.csv       # Fig. 4(b)
│   │   └── timing_analysis.csv        # Writing/reloading completion times
│   └── results_sensitivity/
│       ├── expA_residual_and_H_protection.csv   # Fig. 5(a) and residual tolerance
│       ├── expB_origami_loss.csv                # Cumulative origami loss
│       ├── expB_origami_loss_by_address.csv     # Per-address values for Exp B
│       ├── expC1_kinetic_rates.csv              # Kinetic-rate variations
│       ├── expC2_incomplete_reset.csv           # Resetting time and reagent-concentration variations
│       ├── expC3_basal_leakage.csv              # Accumulated basal leakage
│       ├── expD1_timing_and_speedup.csv         # Fig. 5(b) and accelerated protocols
│       ├── expD2_fig2a_release_kinetics.csv     # Fig. 2(a) release curves (1-10 nM)
│       └── expE_literature_peg.csv              # Literature-grounded PEG residual scenarios
├── requirements.txt
└── LICENSE
```

## Requirements

```bash
pip install -r requirements.txt
```

The simulations use `numpy`, `scipy`, and `matplotlib` (Python 3.10 was used to generate the released results).

## Reproducing the Results

Run the following commands from the repository root:

```bash
python scripts/run_planA_10rounds.py
python scripts/run_planA_sensitivity.py
python scripts/run_planA_peg_literature.py
python scripts/generate_figures.py
```

- `run_planA_10rounds.py` regenerates `results/results_10rounds/`.
- `run_planA_sensitivity.py` regenerates `results/results_sensitivity/expA-D2` (including `expA`, `expB`, `expC1`, `expC2`, `expC3`, `expD1`, `expD2`).
- `run_planA_peg_literature.py` regenerates `results/results_sensitivity/expE_literature_peg.csv`.
- `generate_figures.py` writes the data panels as PDF/SVG/PNG files into `figures_vector/`. The final composed vector figures are provided with the manuscript.

### Mapping between the manuscript and the repository

| Manuscript item | Source file(s) |
|---|---|
| Table 1; Fig. 4(b); Fig. 4(c) | `results_10rounds/final_table1.csv`, `fig4b_ten_rounds.csv` |
| Solver check (BDF vs LSODA); anchored-strand conservation; maximum error and drift | `results_10rounds/summary.json` |
| Fig. 3(c) single-round resetting analysis | `results_10rounds/fig3c_round1_reset.csv` |
| Fig. 2(a) release kinetics (1-10 nM) | `results_sensitivity/expD2_fig2a_release_kinetics.csv` |
| Fig. 5(a) residual tolerance and protected vs bare reloading | `results_sensitivity/expA_residual_and_H_protection.csv` |
| Fig. 5(b) reaction-time accuracy trade-off | `results_sensitivity/expD1_timing_and_speedup.csv` |
| Section 3.1 kinetic-rate sensitivity | `results_sensitivity/expC1_kinetic_rates.csv` |
| Section 3.3 resetting time and reagent-concentration tolerance | `results_sensitivity/expC2_incomplete_reset.csv` |
| Section 3.3 cumulative origami loss | `results_sensitivity/expB_origami_loss.csv`, `expB_origami_loss_by_address.csv` |
| Section 2.2 and 3.3 literature-grounded PEG residual scenarios | `results_sensitivity/expE_literature_peg.csv` |

## Data Provenance

All values reported in the manuscript are outputs of deterministic ODE simulations; no experimental data are included. Running the scripts above regenerates every CSV used in the text, Table 1, and the numerical panels of Figs. 2-5.

## Model Notes

- The CRN is a well-mixed, domain-level ODE model. It contains 364 species (160 origami-anchored and 204 free), 427 reaction records, and 680 directed reactions.
- Spatial `Tile`, `tether`, and `location` mechanisms of Visual DSD are not used, and no proximity-induced rate acceleration is assumed.
- Anchored strands are modeled as separate species referenced to the reaction volume. At an origami concentration of 1 nM, the initial weight-probe concentrations (5, 5, 1, and 1 nM) correspond to 5, 5, 1, and 1 probe copies per origami (12 sites), and the 20 nM dark-state reporter probes per address correspond to 20 copies per address (200 sites across ten addresses).
- Each PEG purification is represented by an instantaneous operator: anchored species are scaled by the retention factor and free species by the residual fraction.

## Running Single Rounds in Visual DSD Web

Open [Classic Visual DSD](https://classic.dsd.azurewebsites.net/) and paste any file from `model/single_rounds/`:
- `roundXX_<bits>_compute_write.dsd` runs weighted release, subtraction (ReLU), and writing to Address `XX`.
- `roundXX_<bits>_reset.dsd` runs weight clearing (`R1`-`R4`) and protected reloading (`L+`, `L-`) after Round `XX`'s first PEG wash.

The full ten-round source model is `model/ten_rounds_model.dsd`; the compiled network used by the Python scripts is `model/ten_rounds_model.crn`.

## License

MIT License. See `LICENSE`.
