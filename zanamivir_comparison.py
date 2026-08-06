"""
zanamivir_comparison.py
Compares oseltamivir and zanamivir ARGUS landscapes to identify:
  1. Dual-resistance mutations (high ARGUS for both drugs)
  2. Oseltamivir-specific mutations (high OSE, low ZAN)
  3. Zanamivir-specific mutations (high ZAN, low OSE)
  4. Evolutionary traps (resistant to one, potentially hypersensitive to other)

Run AFTER zanamivir_saturation.py has completed.
"""

import json, os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from collections import defaultdict
from sklearn.preprocessing import MinMaxScaler

BASE        = os.path.expanduser('~/H5N1_local')
RESULTS_DIR = f'{BASE}/results'

# Load both saturation scans
with open(f'{RESULTS_DIR}/saturation_argus_scored.json') as f:
    ose_data = json.load(f)
with open(f'{RESULTS_DIR}/saturation_zanamivir.json') as f:
    zan_raw = json.load(f)

ose = {r['mutation']: r for r in ose_data if 'ddG_kcal_mol' in r}
zan_complete = [r for r in zan_raw if 'ddG_kcal_mol' in r]

# Load zanamivir baseline for scoring
with open(f'{RESULTS_DIR}/wt_zanamivir_baseline.json') as f:
    zan_base = json.load(f)
WT_ZAN = zan_base['WT_ZAN_AFFINITY']
zan_std = zan_base['wt_zan_std']

# Build ARGUS score for zanamivir (same 90/10 weighting, refit scaler on zan data)
zan_ddgs = np.array([r['ddG_kcal_mol'] for r in zan_complete])
zan_llrs = np.array([r['esm_llr']      for r in zan_complete])

scaler_ddg_z = MinMaxScaler().fit(zan_ddgs.reshape(-1,1))
scaler_llr_z = MinMaxScaler().fit((-zan_llrs).reshape(-1,1))

zan_ddg_n = scaler_ddg_z.transform(zan_ddgs.reshape(-1,1)).flatten()
zan_llr_n = scaler_llr_z.transform((-zan_llrs).reshape(-1,1)).flatten()
zan_scores_arr = 0.90 * zan_ddg_n + 0.10 * zan_llr_n

zan = {}
for i, r in enumerate(zan_complete):
    zan[r['mutation']] = dict(r, argus_zan=float(zan_scores_arr[i]))

# Shared mutations (in both scans)
shared = [m for m in ose if m in zan]
print(f"Mutations scored in both scans: {len(shared)}/{len(ose)}")

ose_scores = np.array([ose[m]['argus_score'] for m in shared])
zan_scores = np.array([zan[m]['argus_zan']   for m in shared])

# Classification
THRESHOLD = 0.6
dual_r  = [m for m in shared if ose[m]['argus_score'] > THRESHOLD
                                 and zan[m]['argus_zan'] > THRESHOLD]
ose_only = [m for m in shared if ose[m]['argus_score'] > THRESHOLD
                                  and zan[m]['argus_zan'] <= THRESHOLD]
zan_only = [m for m in shared if zan[m]['argus_zan'] > THRESHOLD
                                  and ose[m]['argus_score'] <= THRESHOLD]
sensitive = [m for m in shared if ose[m]['argus_score'] <= THRESHOLD
                                   and zan[m]['argus_zan'] <= THRESHOLD]

print(f"\nDrug-resistance classification (threshold = {THRESHOLD}):")
print(f"  Dual-resistance           : {len(dual_r)}")
print(f"  Oseltamivir-specific      : {len(ose_only)}")
print(f"  Zanamivir-specific        : {len(zan_only)}")
print(f"  Sensitive to both         : {len(sensitive)}")

# Top dual-resistance mutations
print(f"\nTop 15 dual-resistance mutations (both ARGUS scores highest):")
dual_sorted = sorted(dual_r, key=lambda m: -(ose[m]['argus_score'] + zan[m]['argus_zan']))
print(f"{'Mutation':<12} {'OSE ARGUS':>10} {'ZAN ARGUS':>10}  Position")
print("-" * 45)
for m in dual_sorted[:15]:
    print(f"  {m:<12} {ose[m]['argus_score']:>10.3f} {zan[m]['argus_zan']:>10.3f}  PDB {ose[m]['pdb_pos']}")

# Oseltamivir-specific (potential evolutionary traps for zanamivir)
print(f"\nTop 10 oseltamivir-specific resistance mutations:")
ose_sorted = sorted(ose_only, key=lambda m: -ose[m]['argus_score'])
for m in ose_sorted[:10]:
    print(f"  {m:<12} OSE={ose[m]['argus_score']:.3f}  ZAN={zan[m]['argus_zan']:.3f}  PDB {ose[m]['pdb_pos']}")

print(f"\nTop 10 zanamivir-specific resistance mutations:")
zan_sorted = sorted(zan_only, key=lambda m: -zan[m]['argus_zan'])
for m in zan_sorted[:10]:
    print(f"  {m:<12} OSE={ose[m]['argus_score']:.3f}  ZAN={zan[m]['argus_zan']:.3f}  PDB {ose[m]['pdb_pos']}")

# Position-level dual-drug risk
print(f"\nPosition-level dual-drug risk (mean OSE + ZAN ARGUS):")
by_pos = defaultdict(list)
for m in shared:
    by_pos[ose[m]['pdb_pos']].append(m)

pos_risk = []
for pos, muts in by_pos.items():
    wt_aa = ose[muts[0]]['wt_aa']
    mean_ose = np.mean([ose[m]['argus_score'] for m in muts])
    mean_zan = np.mean([zan[m]['argus_zan']   for m in muts])
    dual_risk = (mean_ose + mean_zan) / 2
    pos_risk.append((pos, wt_aa, mean_ose, mean_zan, dual_risk))

pos_risk.sort(key=lambda x: -x[4])
aa3to1 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E',
           'GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F',
           'PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
print(f"{'Position':<10} {'OSE mean':>10} {'ZAN mean':>10} {'Dual risk':>10}")
print("-" * 45)
for pos, wt_aa, mo, mz, dr in pos_risk[:10]:
    aa1 = aa3to1.get(wt_aa, '?')
    print(f"  {aa1}{pos:<7} {mo:>10.3f} {mz:>10.3f} {dr:>10.3f}")

# ── Figure 8: Cross-drug landscape ───────────────────────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(15, 7))

# Panel 1: OSE vs ZAN ARGUS scatter (all 551 mutations)
ax = axes[0]
colors = []
for m in shared:
    oa = ose[m]['argus_score']
    za = zan[m]['argus_zan']
    if oa > THRESHOLD and za > THRESHOLD:
        colors.append('#c0392b')   # dual
    elif oa > THRESHOLD:
        colors.append('#e67e22')   # OSE only
    elif za > THRESHOLD:
        colors.append('#2980b9')   # ZAN only
    else:
        colors.append('#95a5a6')   # sensitive

ax.scatter(ose_scores, zan_scores, c=colors, s=25, alpha=0.7, zorder=3)
ax.axhline(THRESHOLD, color='black', linewidth=0.8, linestyle='--', alpha=0.5)
ax.axvline(THRESHOLD, color='black', linewidth=0.8, linestyle='--', alpha=0.5)
ax.plot([0,1],[0,1], 'grey', linewidth=0.6, linestyle=':', alpha=0.4)

ax.text(0.65, 0.65, 'DUAL\nRESISTANCE', fontsize=9, color='#c0392b',
        fontweight='bold', ha='center', va='center')
ax.text(0.75, 0.3,  'OSE-SPECIFIC', fontsize=9, color='#e67e22',
        fontweight='bold', ha='center', va='center')
ax.text(0.25, 0.75, 'ZAN-SPECIFIC', fontsize=9, color='#2980b9',
        fontweight='bold', ha='center', va='center')
ax.text(0.2,  0.2,  'Sensitive\nto both',  fontsize=9, color='#7f8c8d',
        ha='center', va='center')

patches = [
    mpatches.Patch(color='#c0392b', label=f'Dual resistance ({len(dual_r)})'),
    mpatches.Patch(color='#e67e22', label=f'Oseltamivir-specific ({len(ose_only)})'),
    mpatches.Patch(color='#2980b9', label=f'Zanamivir-specific ({len(zan_only)})'),
    mpatches.Patch(color='#95a5a6', label=f'Sensitive to both ({len(sensitive)})'),
]
ax.legend(handles=patches, fontsize=9, loc='lower right')
ax.set_xlabel('Oseltamivir ARGUS Score', fontsize=12)
ax.set_ylabel('Zanamivir ARGUS Score', fontsize=12)
ax.set_title('Cross-Drug Resistance Landscape\n551 Pocket Mutations — Oseltamivir vs Zanamivir',
             fontsize=11)
ax.grid(True, alpha=0.2)
ax.set_xlim(-0.05, 1.05)
ax.set_ylim(-0.05, 1.05)

# Panel 2: Position-level dual-drug risk bar chart
ax = axes[1]
pos_labels = [f"{aa3to1.get(wt_aa,'?')}{pos}" for pos,wt_aa,mo,mz,dr in pos_risk]
ose_means  = [mo for pos,wt_aa,mo,mz,dr in pos_risk]
zan_means  = [mz for pos,wt_aa,mo,mz,dr in pos_risk]

x = np.arange(len(pos_labels))
w = 0.4
ax.bar(x - w/2, ose_means, w, label='Oseltamivir', color='#e74c3c', alpha=0.85,
       edgecolor='black', linewidth=0.4)
ax.bar(x + w/2, zan_means, w, label='Zanamivir',   color='#3498db', alpha=0.85,
       edgecolor='black', linewidth=0.4)
ax.axhline(THRESHOLD, color='black', linewidth=0.8, linestyle='--', alpha=0.5,
           label='Risk threshold (0.6)')
ax.set_xticks(x)
ax.set_xticklabels(pos_labels, rotation=60, ha='right', fontsize=8)
ax.set_ylabel('Mean ARGUS Score', fontsize=11)
ax.set_title('Position-Level Dual-Drug Risk\n(sorted by combined oseltamivir + zanamivir risk)',
             fontsize=11)
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3, axis='y')
ax.set_ylim(0, 1.05)

plt.tight_layout()
out = f'{RESULTS_DIR}/ARGUS_figure8_cross_drug.png'
plt.savefig(out, dpi=300, bbox_inches='tight')
print(f"\n✓ Figure 8 saved to {out}")

# Save comparison results
out_json = f'{RESULTS_DIR}/cross_drug_comparison.json'
with open(out_json, 'w') as f:
    json.dump({
        'n_shared': len(shared),
        'threshold': THRESHOLD,
        'dual_resistance': dual_r[:20],
        'ose_specific': ose_sorted[:20],
        'zan_specific': zan_sorted[:20],
        'position_risk': [{'pos':pos,'wt_aa':wt_aa,'ose_mean':float(mo),
                           'zan_mean':float(mz),'dual_risk':float(dr)}
                          for pos,wt_aa,mo,mz,dr in pos_risk],
    }, f, indent=2)
print(f"✓ Comparison data saved to {out_json}")
