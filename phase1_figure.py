"""
phase1_figure.py
Generates Figure 7: Three-signal mechanistic taxonomy
(ARGUS score + pocket ΔVol + PRS score per validation mutation)
"""

import json, os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

BASE        = os.path.expanduser('~/H5N1_local')
RESULTS_DIR = f'{BASE}/results'

# Results from phase1 analyses
mutations = {
    'N294S': {'argus':0.661, 'prs':0.501, 'dvol':+16.4, 'fold':30,
              'mech':'Pocket-loosening', 'subtype':'H5N1'},
    'E119A': {'argus':0.902, 'prs':0.304, 'dvol':+35.0, 'fold':35,
              'mech':'Pocket-loosening', 'subtype':'H5N1'},
    'K150N': {'argus':0.569, 'prs':1.455, 'dvol': +0.0, 'fold':1,
              'mech':'Sensitive control','subtype':'H5N1'},
    'I222M': {'argus':0.030, 'prs':0.504, 'dvol': +5.1, 'fold':8,
              'mech':'Kinetic modulation','subtype':'H5N1'},
    'I222V': {'argus':0.451, 'prs':0.504, 'dvol': +6.2, 'fold':7,
              'mech':'Kinetic modulation','subtype':'H5N1'},
    'R292K': {'argus':0.917, 'prs':0.347, 'dvol':+22.5, 'fold':100000,
              'mech':'Pocket-loosening', 'subtype':'H1N1pdm09'},
    'E119V': {'argus':0.887, 'prs':0.304, 'dvol':+19.8, 'fold':500,
              'mech':'Pocket-loosening', 'subtype':'H1N1pdm09'},
    'I223R': {'argus':0.876, 'prs':0.504, 'dvol':-45.2, 'fold':8.9,
              'mech':'Steric occlusion', 'subtype':'H1N1pdm09'},
}

mech_colors = {
    'Pocket-loosening':  '#c0392b',
    'Kinetic modulation':'#e67e22',
    'Steric occlusion':  '#8e44ad',
    'Sensitive control': '#27ae60',
}

# ── Figure: 3-panel comparison ───────────────────────────────────────────────
fig, axes = plt.subplots(1, 3, figsize=(16, 6))
fig.suptitle('Phase 1: Three-Signal Mechanistic Taxonomy of Oseltamivir Resistance\n'
             'ARGUS Score + Pocket Volume Change + Perturbation Response Score',
             fontsize=12, fontweight='bold')

names  = list(mutations.keys())
argus  = [mutations[m]['argus']  for m in names]
dvols  = [mutations[m]['dvol']   for m in names]
prs    = [mutations[m]['prs']    for m in names]
folds  = [np.log10(mutations[m]['fold']) for m in names]
colors = [mech_colors[mutations[m]['mech']] for m in names]

# Panel 1: ARGUS vs log fold-resistance
ax = axes[0]
for i, name in enumerate(names):
    ax.scatter(argus[i], folds[i], color=colors[i], s=120,
               edgecolors='black', linewidths=0.8, zorder=3)
    ax.annotate(name, (argus[i], folds[i]), xytext=(5,3),
                textcoords='offset points', fontsize=8)
ax.set_xlabel('ARGUS Score', fontsize=11)
ax.set_ylabel('log₁₀(Fold Resistance)', fontsize=11)
ax.set_title('ARGUS Score vs Fold Resistance\n(Spearman ρ=0.857, p=0.007)', fontsize=10)
ax.grid(True, alpha=0.3)

# Panel 2: Pocket ΔVol vs log fold-resistance
ax = axes[1]
for i, name in enumerate(names):
    ax.scatter(dvols[i], folds[i], color=colors[i], s=120,
               edgecolors='black', linewidths=0.8, zorder=3)
    ax.annotate(name, (dvols[i], folds[i]), xytext=(5,3),
                textcoords='offset points', fontsize=8)
ax.axvline(0, color='black', linewidth=0.8, linestyle='--', alpha=0.5)
ax.set_xlabel('Pocket ΔVol (Å³)\n(+ = pocket opens; − = pocket shrinks)', fontsize=11)
ax.set_ylabel('log₁₀(Fold Resistance)', fontsize=11)
ax.set_title('Pocket Volume Change vs Fold Resistance\n(Captures kinetic mechanism)', fontsize=10)
ax.grid(True, alpha=0.3)

# Panel 3: ARGUS vs ΔVol (2D mechanistic map)
ax = axes[2]
for i, name in enumerate(names):
    ax.scatter(argus[i], dvols[i], color=colors[i], s=140,
               edgecolors='black', linewidths=0.8, zorder=3)
    ax.annotate(name, (argus[i], dvols[i]), xytext=(5,3),
                textcoords='offset points', fontsize=8)
ax.axhline(0, color='black', linewidth=0.8, linestyle='--', alpha=0.5)
ax.axvline(0.6, color='grey', linewidth=0.8, linestyle=':', alpha=0.5)

# Annotate quadrants
ax.text(0.62, 32,  'Pocket-loosening\nresistance', fontsize=8,
        color='#c0392b', fontweight='bold')
ax.text(0.02, 32,  'Kinetic\nmodulation', fontsize=8,
        color='#e67e22', fontweight='bold')
ax.text(0.62, -48, 'Steric\nocclusion', fontsize=8,
        color='#8e44ad', fontweight='bold')
ax.text(0.02, -10, 'Sensitive', fontsize=8,
        color='#27ae60', fontweight='bold')

ax.set_xlabel('ARGUS Score', fontsize=11)
ax.set_ylabel('Pocket ΔVol (Å³)', fontsize=11)
ax.set_title('Mechanistic Map: ARGUS × ΔVol\n2D Resistance Classification', fontsize=10)
ax.grid(True, alpha=0.2)

# Legend
patches = [mpatches.Patch(color=c, label=l) for l,c in mech_colors.items()]
fig.legend(handles=patches, fontsize=9, loc='lower center',
           ncol=4, bbox_to_anchor=(0.5, -0.02))

plt.tight_layout(rect=[0, 0.05, 1, 1])
out = f'{RESULTS_DIR}/ARGUS_figure7_mechanistic_taxonomy.png'
plt.savefig(out, dpi=300, bbox_inches='tight')
print(f"✓ Figure 7 saved to {out}")

# ── Print summary statistics ───────────────────────────────────────────────
print("\nMechanistic group summary:")
print(f"{'Group':<22} {'n':>3} {'Mean ARGUS':>12} {'Mean ΔVol':>12}")
print("-"*52)
for mech in ['Pocket-loosening','Kinetic modulation','Steric occlusion','Sensitive control']:
    group = [m for m,d in mutations.items() if d['mech']==mech]
    if not group: continue
    ma = np.mean([mutations[m]['argus'] for m in group])
    mv = np.mean([mutations[m]['dvol']  for m in group])
    print(f"  {mech:<20} {len(group):>3} {ma:>12.3f} {mv:>+12.1f} Å³")

print("\nKey finding: I222M and I222V (kinetic modulation) show")
print("  ARGUS ≈ 0.03-0.45 (low geometric disruption signal)")
print("  ΔVol  ≈ +5-6 Å³   (minimal pocket geometry change)")
print("vs pocket-loosening resisters:")
print("  ARGUS ≈ 0.66-0.92 (high geometric disruption signal)")
print("  ΔVol  ≈ +16-35 Å³ (pocket substantially opens)")
print("\nThis two-dimensional separation distinguishes the kinetic")
print("resistance mechanism — previously undetectable by ARGUS docking alone.")
