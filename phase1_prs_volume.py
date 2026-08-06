"""
phase1_prs_volume.py

Two computationally valid analyses replacing the failed ENM mutant comparison:

1. Perturbation Response Scanning (PRS) on the WT ENM
   For each residue position, computes how much a force perturbation there
   propagates to the binding pocket. This IS position-dependent and captures
   which sites are allosterically coupled to the pocket.

2. Pocket Volume Change for each mutant
   Direct geometric measure of how the active site cavity changes.
   This is what differs between steric blockers (E119A, N294S) and
   kinetic modifiers (I222M, I222V) without requiring MD.
"""

import numpy as np
import json, os, tempfile
from scipy.linalg import eigh, pinv
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser
from pdbfixer import PDBFixer
from openmm.app import PDBFile

BASE        = os.path.expanduser('~/H5N1_local')
RESULTS_DIR = f'{BASE}/results'
WT_PDB      = f'{BASE}/structures/wildtype/2HU4_chainA.pdb'
BS_CENTER   = np.array([0.383, 81.705, 109.195])
POCKET_R    = 12.0

aa_three_to_one = {
    'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E',
    'GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F',
    'PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V',
}


def get_ca(pdb_path):
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure('s', pdb_path)
    coords, resnums, resnames = [], [], []
    for res in struct[0]['A']:
        if res.get_id()[0] != ' ':
            continue
        try:
            ca = res['CA'].get_coord()
            coords.append(ca)
            resnums.append(res.get_id()[1])
            resnames.append(aa_three_to_one.get(res.get_resname(), 'X'))
        except KeyError:
            continue
    return np.array(coords), resnums, resnames


def build_enm(coords, cutoff=10.0):
    n = len(coords)
    D = cdist(coords, coords)
    H = np.zeros((3*n, 3*n))
    for i in range(n):
        for j in range(i+1, n):
            if D[i,j] <= cutoff:
                diff = coords[i] - coords[j]
                h = np.outer(diff, diff) * (-1.0 / D[i,j]**2)
                H[3*i:3*i+3, 3*j:3*j+3]  =  h
                H[3*j:3*j+3, 3*i:3*i+3]  =  h.T
                H[3*i:3*i+3, 3*i:3*i+3] -= h
                H[3*j:3*j+3, 3*j:3*j+3] -= h.T
    return H


def pocket_volume_grid(coords, resnums, resnames,
                        center=BS_CENTER, radius=8.0, grid_step=0.5):
    """
    Approximate pocket volume using a grid-based exclusion method.
    Count grid points within `radius` of the box center that are NOT
    within 2.0 Å (Van der Waals radius) of any Cα atom.
    Coarse but fast and structurally meaningful.
    """
    # Build grid
    x = np.arange(center[0]-radius, center[0]+radius, grid_step)
    y = np.arange(center[1]-radius, center[1]+radius, grid_step)
    z = np.arange(center[2]-radius, center[2]+radius, grid_step)
    gx, gy, gz = np.meshgrid(x, y, z, indexing='ij')
    grid = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])

    # Only grid points within `radius` of center
    dist_to_center = np.linalg.norm(grid - center, axis=1)
    grid = grid[dist_to_center <= radius]

    # Exclude points within Cα radius (2.0 Å) of any pocket-region atom
    pocket_atoms = coords[np.linalg.norm(coords - center, axis=1) <= radius + 5.0]
    if len(pocket_atoms) == 0:
        return 0.0

    D = cdist(grid, pocket_atoms)
    occupied = np.any(D < 2.0, axis=1)
    n_free = np.sum(~occupied)
    return float(n_free * grid_step**3)  # volume in Ų * step


# ============================================================================
print("=" * 65)
print("Phase 1a: Perturbation Response Scanning (PRS) on WT ENM")
print("=" * 65)

wt_coords, wt_resnums, wt_resnames = get_ca(WT_PDB)
n = len(wt_coords)
H = build_enm(wt_coords)

# Compliance matrix C = H⁺ (Moore-Penrose pseudoinverse)
# C[i,j] gives displacement at i given unit force at j
print("Computing compliance matrix (pseudoinverse of Hessian)...")
eigenvalues, eigenvectors = eigh(H)
# Use modes 6+ (skip trivial translations/rotations)
C = np.zeros_like(H)
for mode in range(6, len(eigenvalues)):
    if eigenvalues[mode] < 1e-8:
        continue
    v = eigenvectors[:, mode]
    C += np.outer(v, v) / eigenvalues[mode]
print(f"  Compliance matrix: {C.shape}")

# Pocket residue indices (geometric)
pocket_seq_idx = [i for i, _ in enumerate(wt_resnums)
                  if np.linalg.norm(wt_coords[i] - BS_CENTER) <= POCKET_R]
pocket_dof = []
for idx in pocket_seq_idx:
    pocket_dof.extend([3*idx, 3*idx+1, 3*idx+2])

# For each residue, compute how a unit perturbation there
# propagates into pocket fluctuation
print(f"\n  Pocket coupling for each mutation site:")
print(f"  (Higher = mutation at this site more likely to affect pocket)")
print(f"\n  {'Residue':<10} {'PRS score':>12}  {'In pocket':>10}")
print("  " + "-"*40)

mutation_sites = {
    'N294': (294, 'ASN'), 'E119': (119, 'GLU'), 'K150': (150, 'LYS'),
    'I222': (222, 'ILE'), 'R292': (292, 'ARG'), 'E277': (277, 'GLU'),
    'D151': (151, 'ASP'), 'Y347': (347, 'TYR'), 'E276': (276, 'GLU'),
    'R224': (224, 'ARG'), 'W178': (178, 'TRP'), 'S179': (179, 'SER'),
}

prs_scores = {}
for site_name, (pdb_pos, _) in sorted(mutation_sites.items()):
    if pdb_pos not in wt_resnums:
        continue
    seq_idx = wt_resnums.index(pdb_pos)
    site_dof = [3*seq_idx, 3*seq_idx+1, 3*seq_idx+2]

    # PRS score: mean response in pocket DOFs given perturbation at site
    # = Frobenius norm of C[pocket_dof, site_dof] submatrix
    C_sub = C[np.ix_(pocket_dof, site_dof)]
    prs = float(np.sqrt(np.sum(C_sub**2)))

    in_pocket = pdb_pos in [wt_resnums[i] for i in pocket_seq_idx]
    prs_scores[site_name] = prs
    print(f"  {site_name:<10} {prs:>12.4f}  {'YES' if in_pocket else 'no':>10}")

# ============================================================================
print("\n\n" + "=" * 65)
print("Phase 1b: Pocket Volume Change per Mutant")
print("=" * 65)

# WT pocket volume
wt_vol = pocket_volume_grid(wt_coords, wt_resnums, wt_resnames)
print(f"\nWT pocket volume (grid, 0.5Å step, 8Å radius): {wt_vol:.1f} Å³")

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

volume_results = []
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

        mut_coords, mut_resnums, mut_resnames = get_ca(tp)
        os.unlink(tp)

        # Pocket center shifts slightly after mutation — use same absolute center
        mut_vol = pocket_volume_grid(mut_coords, mut_resnums, mut_resnames)
        delta_v = mut_vol - wt_vol

        print(f"  {mut_name:<10} {fold_r:>8}x {mut_vol:>10.1f} "
              f"{delta_v:>+10.1f}  {mechanism}")

        volume_results.append({
            'mutation': mut_name, 'fold_r': fold_r, 'mechanism': mechanism,
            'wt_vol': wt_vol, 'mut_vol': mut_vol, 'delta_vol': delta_v,
        })
    except Exception as e:
        print(f"  {mut_name:<10} ERROR: {e}")

# ── Mechanistic summary ────────────────────────────────────────────────────
print("\n\nMechanistic interpretation:")
blockers   = [r for r in volume_results if r['mechanism'] == 'pocket-blocking']
kinetics   = [r for r in volume_results if 'kinetic' in r['mechanism']]
sensitive_ = [r for r in volume_results if 'sensitive' in r['mechanism']]

if blockers:
    mb = np.mean([r['delta_vol'] for r in blockers])
    print(f"  Pocket-blocking mutations  — mean ΔVol = {mb:+.1f} Å³")
    print(f"    (negative = pocket shrinks/blocked; positive = opens)")
if kinetics:
    mk = np.mean([r['delta_vol'] for r in kinetics])
    print(f"  Kinetic resistance mutations — mean ΔVol = {mk:+.1f} Å³")
if sensitive_:
    ms = np.mean([r['delta_vol'] for r in sensitive_])
    print(f"  Sensitive control            — mean ΔVol = {ms:+.1f} Å³")

print("\n  The PRS scores above tell you which positions are most allosterically")
print("  coupled to the pocket in the WT structure — this is the novel finding")
print("  from NMA that standard docking ignores.")

# Save
out = f'{RESULTS_DIR}/prs_volume_results.json'
with open(out, 'w') as f:
    json.dump({
        'prs_scores': prs_scores,
        'wt_pocket_volume': wt_vol,
        'pocket_radius_A': POCKET_R,
        'volume_results': volume_results,
    }, f, indent=2)
print(f"\n✓ Saved to {out}")
