"""
01_setup_pipeline.py
Downloads 2HU4, extracts chain A, prepares matched WT PDBQT,
establishes 5-seed WT docking baseline.
Run this first before any other script.
"""
import subprocess, os, json, numpy as np
from pdbfixer import PDBFixer
from openmm.app import PDBFile
from Bio.PDB import PDBParser, PDBIO, Select

BASE         = os.path.expanduser('~/H5N1_local')
STRUCT_DIR   = f'{BASE}/structures/wildtype'
MUTANT_DIR   = f'{BASE}/structures/mutants'
DOCKING_DIR  = f'{BASE}/docking'
RESULTS_DIR  = f'{BASE}/results'
for d in [STRUCT_DIR, MUTANT_DIR, DOCKING_DIR, RESULTS_DIR]:
    os.makedirs(d, exist_ok=True)

WTP      = f'{STRUCT_DIR}/2HU4_WT_oseltamivir.pdb'
WTC      = f'{STRUCT_DIR}/2HU4_chainA.pdb'
WTM      = f'{STRUCT_DIR}/2HU4_chainA_matched.pdb'
WTPDBQT  = f'{STRUCT_DIR}/2HU4_chainA_matched.pdbqt'
LIGPDB   = f'{DOCKING_DIR}/G39_ligand.pdb'
LIGPDBQT = f'{DOCKING_DIR}/G39_ligand_reference.pdbqt'
BS_JSON  = f'{DOCKING_DIR}/binding_site_tight.json'

BS = {'center_x': 0.383, 'center_y': 81.705, 'center_z': 109.195,
      'size_x': 19.839, 'size_y': 19.328, 'size_z': 16.464}

aa_1to3 = {'A':'ALA','R':'ARG','N':'ASN','D':'ASP','C':'CYS','Q':'GLN','E':'GLU',
            'G':'GLY','H':'HIS','I':'ILE','L':'LEU','K':'LYS','M':'MET','F':'PHE',
            'P':'PRO','S':'SER','T':'THR','W':'TRP','Y':'TYR','V':'VAL'}
aa_three_to_one = {v:k for k,v in aa_1to3.items()}

class ChainAProtein(Select):
    def accept_chain(self, c): return c.id == 'A'
    def accept_residue(self, r): return r.get_id()[0] == ' '

class ChainALigand(Select):
    def accept_chain(self, c): return c.id == 'A'
    def accept_residue(self, r): return r.get_resname() == 'G39'

print("=== ARGUS Setup Pipeline ===")

# Download 2HU4
if not os.path.exists(WTP):
    print("Downloading 2HU4...")
    subprocess.run(['curl','-s','https://files.rcsb.org/download/2HU4.pdb','-o',WTP])
print(f"2HU4: {os.path.getsize(WTP):,} bytes")

# Extract chain A
parser = PDBParser(QUIET=True)
struct = parser.get_structure('wt', WTP)
io = PDBIO(); io.set_structure(struct)
io.save(WTC, ChainAProtein())
io.save(LIGPDB, ChainALigand())

# PDBFixer preparation (matched pipeline for WT)
fixer = PDBFixer(filename=WTC)
fixer.findMissingResidues(); fixer.findMissingAtoms(); fixer.addMissingAtoms()
with open(WTM, 'w') as f: PDBFile.writeFile(fixer.topology, fixer.positions, f)
subprocess.run(['obabel',WTM,'-O',WTPDBQT,'-xr','--partialcharge','gasteiger'],capture_output=True)
subprocess.run(['obabel',LIGPDB,'-O',LIGPDBQT,'-h','--partialcharge','gasteiger'],capture_output=True)
print(f"WT PDBQT: {os.path.getsize(WTPDBQT):,} bytes")

# Save binding site
with open(BS_JSON,'w') as f: json.dump(BS,f,indent=2)
print("Binding site config saved")

# 5-seed WT baseline
def dock_seed(seed):
    out = f'{RESULTS_DIR}/WT_baseline_seed{seed}.pdbqt'
    subprocess.run(['vina','--receptor',WTPDBQT,'--ligand',LIGPDBQT,
        '--center_x',str(BS['center_x']),'--center_y',str(BS['center_y']),
        '--center_z',str(BS['center_z']),'--size_x',str(BS['size_x']),
        '--size_y',str(BS['size_y']),'--size_z',str(BS['size_z']),
        '--out',out,'--exhaustiveness','32','--num_modes','9',
        '--energy_range','3','--verbosity','0','--seed',str(seed)],capture_output=True)
    if os.path.exists(out):
        with open(out) as f:
            for line in f:
                if 'VINA RESULT' in line: return float(line.split()[3])
    return None

print("Computing WT baseline (5 seeds)...")
scores = []
for seed in [1,42,123,2024,9999]:
    s = dock_seed(seed); scores.append(s)
    print(f"  seed={seed}: {s:.3f}" if s else f"  seed={seed}: FAILED")
wt_mean = float(np.mean([s for s in scores if s]))
wt_std  = float(np.std([s for s in scores if s]))
print(f"WT_AFFINITY = {wt_mean:.3f} +/- {wt_std:.3f}")
with open(f'{RESULTS_DIR}/wt_matched_baseline_seeds.json','w') as f:
    json.dump({'WT_AFFINITY':wt_mean,'wt_std':wt_std,'scores':scores},f,indent=2)
print("Setup complete. Run 03_saturation_batch.py next.")
