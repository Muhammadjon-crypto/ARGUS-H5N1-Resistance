"""
phase1_volume_allatom.py
Pocket volume using ALL heavy atoms (not just Cα).
Sidechain changes between mutants ARE detectable with all-atom coordinates.
Combines with PRS scores already computed.
"""

import numpy as np
import json, os, tempfile
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
from pdbfixer import PDBFixer
from openmm.app import PDBFile

BASE        = os.path.expanduser('~/H5N1_local')
RESULTS_DIR = f'{BASE}/results'
WT_PDB      = f'{BASE}/structures/wildtype/2HU4_chainA.pdb'
BS_CENTER   = np.array([0.383, 81.705, 109.195])

# Van der Waals radii for common heavy atom types (Angstroms)
VDW = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80, 'default': 1.70}


def get_all_heavy_atoms(pdb_path, pocket_center=BS_CENTER, search_radius=12.0):
    """
    Extract ALL heavy atom (non-hydrogen) coordinates within search_radius
    of the pocket center. This captures sidechain geometry.
    """
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure('s', pdb_path)
    coords, elements = [], []
    for res in struct[0]['A']:
        if res.get_id()[0] != ' ':
            continue
        for atom in res:
            if atom.element == 'H' or atom.element is None:
                continue
            coord = atom.get_coord()
            dist = np.linalg.norm(coord - pocket_center)
            if dist <= search_radius:
                coords.append(coord)
                elements.append(atom.element if atom.element else 'C')
    return np.array(coords) if coords else np.zeros((0,3)), elements


def pocket_volume_allatom(pdb_path, center=BS_CENTER,
                           pocket_radius=8.0, grid_step=0.5):
    """
    Grid-based pocket void volume using all heavy atoms.
    Count grid points inside pocket_radius of center that are NOT
    occluded by any heavy atom (using element-specific VdW radii).
    """
    coords, elements = get_all_heavy_atoms(pdb_path,
                                            pocket_center=center,
                                            search_radius=pocket_radius + 4.0)
    if len(coords) == 0:
        return 0.0

    # Build grid inside pocket sphere
    x = np.arange(center[0]-pocket_radius, center[0]+pocket_radius, grid_step)
    y = np.arange(center[1]-pocket_radius, center[1]+pocket_radius, grid_step)
    z = np.arange(center[2]-pocket_radius, center[2]+pocket_radius, grid_step)
    gx, gy, gz = np.meshgrid(x, y, z, indexing='ij')
    grid = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])
    grid = grid[np.linalg.norm(grid - center, axis=1) <= pocket_radius]

    # For each grid point, check if it falls inside any atom's VdW sphere
    D = cdist(grid, coords)  # (n_grid, n_atoms)

    # Build per-atom VdW radii array
    radii = np.array([VDW.get(el, VDW['default']) for el in elements])

    # A grid point is occupied if it's within VdW radius of any atom
    occupied = np.any(D < radii[np.newaxis, :], axis=1)
    n_free = np.sum(~occupied)
    return float(n_free * grid_step**3)


print("=" * 65)
print("Phase 1b (Fixed): All-Atom Pocket Volume")
print("Using sidechain atoms — detects single amino acid changes")
print("=" * 65)

print("\nComputing WT pocket volume (all heavy atoms, 0.5Å grid)...")
print("This takes ~1 minute per structure...")
wt_vol = pocket_volume_allatom(WT_PDB)
print(f"WT pocket volume: {wt_vol:.1f} Å³")

TEST_MUTATIONS = {
    'N294S': (294, 'ASN', 'SER', 30,      'pocket-blocking'),
    'E119A': (119, 'GLU', 'ALA', 35,      'pocket-blocking'),
    'K150N': (150, 'LYS', 'ASN', 1,       'sensitive control'),
    'I222M': (222, 'ILE', 'MET', 8,       'kinetic resister'),
    'I222V': (222, 'ILE', 'VAL', 7,       'kinetic resister'),
    'R292K': (292, 'ARG', 'LYS', 100000,  'pocket-blocking'),
    'E119V': (119, 'GLU', 'VAL', 500,     'pocket-blocking'),
    'I223R': (222, 'ILE', 'ARG', 8.9,     'kinetic/mixed'),
}

print(f"\n{'Mutation':<10} {'Fold-R':>8} {'Vol(Å³)':>10} {'ΔVol':>10}  Mechanism")
print("-" * 65)

results = []
for mut_name, (pos, wt_aa, mut_aa, fold_r, mechanism) in TEST_MUTATIONS.items():
    try:
        fixer = PDBFixer(filename=WT_PDB)
        fixer.applyMutations([f"{wt_aa}-{pos}-{mut_aa}"], 'A')
        fixer.findMissingResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()

        with tempfile.NamedTemporaryFile(
                suffix='.pdb', mode='w', delete=False) as tmp:
            PDBFile.writeFile(fixer.topology, fixer.positions, tmp)
            tp = tmp.name

        mut_vol = pocket_volume_allatom(tp)
        os.unlink(tp)

        delta = mut_vol - wt_vol
        print(f"  {mut_name:<10} {fold_r:>8}x {mut_vol:>10.1f} "
              f"{delta:>+10.1f}  {mechanism}")
        results.append({'mutation': mut_name, 'fold_r': fold_r,
                        'mechanism': mechanism, 'wt_vol': wt_vol,
                        'mut_vol': mut_vol, 'delta_vol': delta})
    except Exception as e:
        print(f"  {mut_name:<10} ERROR: {e}")

# Load PRS scores computed previously
prs_path = f'{RESULTS_DIR}/prs_volume_results.json'
prs_scores = {}
if os.path.exists(prs_path):
    with open(prs_path) as f:
        prs_data = json.load(f)
    prs_scores = prs_data.get('prs_scores', {})

# Combined summary
print("\n\n  Combined ARGUS + PRS + Volume summary for validation mutations:")
print(f"  {'Mutation':<10} {'ARGUS':>8} {'PRS':>8} {'ΔVol':>8}  Mechanism")
print("  " + "-"*55)

# Load ARGUS scores
argus_scores = {
    'N294S': 0.661, 'E119A': 0.902, 'K150N': 0.569,
    'I222M': 0.030, 'I222V': 0.451, 'R292K': 0.917,
    'E119V': 0.887, 'I223R': 0.876,
}
prs_by_site = {
    'N294S': prs_scores.get('N294', 0), 'E119A': prs_scores.get('E119', 0),
    'K150N': prs_scores.get('K150', 0), 'I222M': prs_scores.get('I222', 0),
    'I222V': prs_scores.get('I222', 0), 'R292K': prs_scores.get('R292', 0),
    'E119V': prs_scores.get('E119', 0), 'I223R': prs_scores.get('I222', 0),
}
for r in results:
    argus = argus_scores.get(r['mutation'], 0)
    prs   = prs_by_site.get(r['mutation'], 0)
    print(f"  {r['mutation']:<10} {argus:>8.3f} {prs:>8.3f} "
          f"{r['delta_vol']:>+8.1f}  {r['mechanism']}")

# Save combined results
out = f'{RESULTS_DIR}/phase1_combined.json'
with open(out, 'w') as f:
    json.dump({'wt_pocket_volume': wt_vol,
               'prs_scores': prs_scores,
               'volume_results': results}, f, indent=2)
print(f"\n✓ Saved to {out}")
print("\nNote: If ΔVol is still ~0 for all mutants, the pocket volume")
print("at Cα resolution is too coarse to detect single-residue sidechain changes.")
print("In that case, the PRS scores are the primary novel structural finding.")
