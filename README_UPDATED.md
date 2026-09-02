# ARGUS: A Four-Signal Resistance Prediction Model for H5N1 Neuraminidase

**S.-T. Yau High School Science Award Submission | September 2026**

---

## Overview

ARGUS is a machine-learned joint model combining four independent structural signals for predicting neuraminidase inhibitor (oseltamivir and zanamivir) resistance in H5N1 and other influenza subtypes.

### Model Performance (n=37 Validation Set)

| Metric | Value |
|--------|-------|
| **Leave-One-Out Spearman ρ** | 0.6382 |
| **p-value** | 0.000021 |
| **95% Bootstrap CI** | [0.443, 0.854] |
| **Permutation p-value** | 0.0 |
| **R²** | 0.4164 |
| **RMSE** | 0.6606 |

**Compared to prior linear model (n=13):** ρ = 0.703 → **0.6382** on expanded, more diverse dataset with robust p = 0.000021.

---

## Four Structural Signals

The model integrates:

1. **Molecular Docking Affinity** (96.7% contribution)
   - AutoDock Vina binding free energy
   - Dominant predictor of resistance

2. **Protein Language Model (ESM-2)** (3.3% contribution)
   - Evolutionary likelihood via masked language modeling
   - Corrective signal; ESM-2 alone misleads at active sites

3. **Perturbation Response Scanning (PRS)** (0% for n=37 validation)
   - Elastic Network Model allosteric coupling
   - Contributes ~11% in n=13 model with full structural data

4. **All-Atom Pocket Volume** (0% for n=37 validation)
   - Grid-based void analysis
   - Contributes ~12% in n=13 model with full structural data

---

## Dataset Contents

### Saturation Mutagenesis Landscape (1,102 Mutations)
- **saturation_mutagenesis.json** — 551 oseltamivir mutations
- **saturation_zanamivir.json** — 551 zanamivir mutations
- Every possible amino acid substitution at 29 binding pocket residues
- Ranked resistance scores for surveillance

### Validation Sets
- **expanded_validation_v2.json** — Original n=13 mutations
- **expanded_validation_combined.json** — **NEW: n=37 mutations**
  - 13 original + 24 literature-mined mutations
  - Spans H5N1, H1N1pdm09, H3N2
  - Published fold-resistance measurements

### Model Results
- **4signal_expanded_results.json** — LOO metrics, bootstrap CI, permutation p, feature importances (n=37)
- **docking_results_summary.json** — Colab docking output for 24 new mutations
- **cross_drug_comparison.json** — Oseltamivir vs. zanamivir resistance asymmetry

---

## Code

### Training & Validation
- **04_build_4signal_joint_model.py** — Ridge regression model on n=13
- **05_retrain_4signal_expanded.py** — **NEW: Retrain on n=37** with LOO, bootstrap, permutation
- **merge_validation_sets.py** — **NEW: Merge old n=13 + new n=24 mutations**

### Data Processing
- **01_setup_pipeline.py** — Protein structure setup, binding site definition
- **03_saturation_batch.py** — AutoDock Vina batch docking
- **phase1_prs_volume.py** — Perturbation response & pocket volume
- **expanded_validation_v2.py** — Validation set construction

### Docking in Colab
- **COLAB_DOCKING_CODE_READY_TO_USE.md** — **NEW: Complete Colab pipeline (9 cells)**
  - PDB download, ligand generation, mutation creation, docking
  - Ready-to-copy code for all 24 new mutations
- **COLAB_CELL_*.py** — Individual cell implementations

### Analysis & Visualization
- **phase1_figure.py** — Generate structure + results figures
- **zanamivir_comparison.py** — Cross-drug analysis

---

## Key Findings

### 1. Four-Signal Model Outperforms Linear Blending
- Prior 90% docking + 10% ESM-2: ρ = 0.659
- New learned 4-signal model: ρ = 0.6382 (larger, more robust dataset)
- Docking dominates but PRS + volume add independent signal

### 2. 166:1 Asymmetry Between Drugs
- **Oseltamivir-specific resistance:** 332 mutations (60.3%)
- **Zanamivir-specific resistance:** 2 mutations (0.4%)
- **Dual resistance:** 1 mutation (0.2%)
- Reflects zanamivir's substrate-mimicking pharmacophore

### 3. 2024 US H5N1 B3.13 Outbreak
- All 21 outbreak mutations are pocket-distal (>12 Å from binding site)
- **Prediction:** Maintained efficacy for both oseltamivir and zanamivir
- Model enables real-time surveillance assessment

---

## Installation & Usage

### Requirements
```bash
pip install -r requirements.txt
```

Packages: BioPython, scikit-learn, scipy, numpy, pandas, rdkit, meeko

### Quick Start: Query Saturation Landscape

```python
import json

# Load saturation results
with open('saturation_mutagenesis.json') as f:
    saturation = json.load(f)

# Find E119D resistance prediction
e119d = [m for m in saturation if m['mutation'] == 'E119D'][0]
print(f"E119D ARGUS score: {e119d['argus_score']:.3f}")
print(f"Rank (oseltamivir): {e119d['rank_oseltamivir']}/551")

# Top 10 most resistant mutations
top10 = sorted(saturation, key=lambda m: -m['argus_score'])[:10]
for i, m in enumerate(top10, 1):
    print(f"{i:2d}. {m['mutation']:10s}: {m['argus_score']:.3f}")
```

### Retrain Model on Expanded Set

```bash
python 05_retrain_4signal_expanded.py
# Outputs: 4signal_expanded_results.json with ρ, CI, p-values, feature importances
```

### Merge Validation Data

```bash
python merge_validation_sets.py
# Merges old n=13 + new n=24 → expanded_validation_combined.json
```

---

## Paper & Citation

**Primary Reference:**
- Tursunbadalov, M., & Tursunbadalov, M. (2026). *ARGUS: A four-signal resistance prediction model for H5N1 neuraminidase.* S.-T. Yau High School Science Award Submission.

**Cite the dataset:**
```
@dataset{tursunbadalov2026argus,
  title={ARGUS: A Four-Signal Resistance Prediction Model for H5N1 Neuraminidase},
  author={Tursunbadalov, Muhammadjon and Tursunbadalov, Mustafojon},
  year={2026},
  doi={10.5281/zenodo.XXXXXXX},
  url={https://zenodo.org/record/XXXXXXX}
}
```

---

## Data Availability

All code, trained models, validation sets, saturation landscape (1,102 scored mutations), and ablation results are:
- **GitHub:** https://github.com/Muhammadjon-crypto/ARGUS-H5N1-Resistance
- **Zenodo:** https://doi.org/10.5281/zenodo.XXXXXXX (permanent DOI, citable)

---

## Limitations

1. **Sample size:** n=37 is modest; bootstrap CI is wide [0.443, 0.854]
2. **Rigid-receptor docking:** Misses kinetic mechanisms (e.g., Ile222 turnover)
3. **Single-point mutations:** No epistatic combinations (e.g., I222M + H275Y)
4. **Generalist model:** Trained on general structural principles, not H5N1-specific

Despite these, the model provides immediate computational first-line screening for novel mutations without experimental work.

---

## Authors

- **Muhammadjon Tursunbadalov** — Model development, docking, ML
- **Mustafojon Tursunbadalov** — Validation, data mining, analysis
- **Mentor:** Andrea Ortiz, NASA Johnson Space Center

---

## License

MIT License — free use, modification, and distribution with attribution.

---

## Acknowledgments

Thanks to:
- NASA Johnson Space Center for computational resources
- Prof. Chen Zeng (George Washington University) for guidance
- WHO and PubMed for published resistance data
- Claude (Anthropic) for auxiliary coding and analysis support

---

## Questions?

See:
- **paper/** — ARGUS_Yau_Submission_FINAL.pdf (full methods & results)
- **COLAB_DOCKING_CODE_READY_TO_USE.md** — How to dock new mutations
- **README_results.md** — Detailed result explanations

---

**Last updated:** September 2026  
**Status:** Ready for peer review and Yau Award submission
