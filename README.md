# ARGUS: Calibrated Multi-Signal Pipeline for H5N1 NA Resistance Risk Assessment

**Authors:** Muhammadjon Tursunbadalov, Mustafojon Tursunbadalov
**Affiliation:** School of Science and Technology, Champions College Prep, 15015 T C Jester Blvd Building One, Houston TX 77068
**Contact:** yaiuftuto@gmail.com · yunmt123@gmail.com

---

## Overview

ARGUS (Affinity- and Representation-Guided Unified Scoring) combines AutoDock Vina molecular docking, ESM-2 protein language model log-likelihood ratios, Perturbation Response Scanning, and all-atom pocket volume analysis into a unified resistance risk framework for H5N1 neuraminidase.

### Key findings
- ARGUS score: Spearman ρ = 0.857, p = 0.007 (n=8 validation mutations)
- ESM-2 LLR has no independent discriminating power at catalytic active-site positions
- Three mechanistic resistance classes identified via all-atom pocket volume
- First dual-drug saturation mutagenesis: 1,102 mutations (551 per drug)
- 166:1 asymmetry: 332 oseltamivir-specific vs 2 zanamivir-specific predicted resistance mutations
- Single dual-resistance mutation: D293R
- All 21 mutations in the 2024 US H5N1 B3.13 outbreak are pocket-distal for both drugs

---

## Repository Structure

```
ARGUS-H5N1-Resistance/
├── README.md
├── requirements.txt
├── LICENSE
├── paper/
│   ├── ARGUS_paper.tex
│   ├── references.bib
│   └── ARGUS_paper.pdf
├── figures/
│   ├── figure1_heatmap.png
│   ├── figure2_correlation.png
│   ├── figure3_position_risk.png
│   ├── figure4_score.png
│   ├── figure5_vulnerability.png
│   ├── figure6_outbreak.png
│   ├── figure7_taxonomy.png
│   └── figure8_crossdrug.png
├── scripts/
│   ├── 01_setup_pipeline.py
│   ├── 03_saturation_batch.py
│   ├── 05_calibrated_argus_score.py
│   ├── zanamivir_saturation.py
│   ├── zanamivir_comparison.py
│   ├── phase1_prs_volume.py
│   ├── phase1_volume_allatom.py
│   ├── phase1_figure.py
│   └── expanded_validation.py
└── results/
    ├── wt_matched_baseline_seeds.json
    ├── wt_zanamivir_baseline.json
    ├── validation_complete_9mut.json
    ├── saturation_mutagenesis.json
    ├── saturation_zanamivir.json
    ├── saturation_argus_scored.json
    ├── cross_drug_comparison.json
    ├── pocket_vulnerability_v2.json
    ├── phase1_combined.json
    └── expanded_validation.json
```

---

## Setup

```bash
pip install -r requirements.txt
```

External tools:
- **AutoDock Vina 1.2.5** — download x86_64 binary, chmod +x, move to /usr/local/bin/vina
- **OpenBabel** — brew install open-babel

---

## Running the Analysis

```bash
python3 scripts/01_setup_pipeline.py      # download structure, WT baseline
python3 scripts/03_saturation_batch.py    # oseltamivir scan (~4 hrs)
python3 scripts/05_calibrated_argus_score.py
python3 scripts/phase1_prs_volume.py
python3 scripts/phase1_volume_allatom.py
python3 scripts/phase1_figure.py
python3 scripts/zanamivir_saturation.py   # zanamivir scan (~4 hrs)
python3 scripts/zanamivir_comparison.py
python3 scripts/expanded_validation.py
```

All scans support checkpoint/resume — safe to interrupt and restart.

---

## Results Summary

| Metric | Value |
|--------|-------|
| ARGUS Spearman rho (n=8) | 0.857, p=0.007 |
| LOO cross-validation rho | 0.643, p=0.086 |
| WT oseltamivir affinity | -6.650 ± 0.112 kcal/mol |
| WT zanamivir affinity | -7.293 ± 0.010 kcal/mol |
| HIGH RISK pocket positions | 16/29 |
| Oseltamivir-specific mutations | 332/551 (60.3%) |
| Zanamivir-specific mutations | 2/551 (0.4%) |
| Dual-resistant mutations | 1/551 (D293R) |
| Outbreak mutations in pocket | 0/21 |

---

## Citation

```
Tursunbadalov M, Tursunbadalov M. ARGUS: A Calibrated Multi-Signal Pipeline
for Systematic Oseltamivir and Zanamivir Resistance Risk Assessment in H5N1
Neuraminidase. 2025.
https://github.com/Muhammadjon-crypto/ARGUS-H5N1-Resistance
```

## License
MIT License. See LICENSE for details.
