"""
zanamivir_saturation.py  — clean version (uses curl, not wget)
Runs full 551-mutation saturation scan against zanamivir.
2HTQ already downloaded to structures/wildtype/2HTQ_full.pdb
Checkpoint/resume supported — safe to interrupt and restart.
"""

import subprocess, os, json, numpy as np, torch, esm, tempfile
from pdbfixer import PDBFixer
from openmm.app import PDBFile
from Bio.PDB import PDBParser, PDBIO, Select

BASE        = os.path.expanduser('~/H5N1_local')
STRUCT_DIR  = f'{BASE}/structures/wildtype'
MUTANT_DIR  = f'{BASE}/structures/mutants'
DOCKING_DIR = f'{BASE}/docking'
RESULTS_DIR = f'{BASE}/results'
os.makedirs(MUTANT_DIR, exist_ok=True)

WT_PDB      = f'{STRUCT_DIR}/2HU4_chainA.pdb'
WT_PDBQT    = f'{STRUCT_DIR}/2HU4_chainA_matched.pdbqt'
ZAN_PDB_SRC = f'{STRUCT_DIR}/2HTQ_full.pdb'
ZAN_LIG_PDB = f'{DOCKING_DIR}/zanamivir_ligand.pdb'
ZAN_PDBQT   = f'{DOCKING_DIR}/zanamivir_ligand.pdbqt'
BS_JSON     = f'{DOCKING_DIR}/binding_site_tight.json'
CHECKPOINT  = f'{RESULTS_DIR}/saturation_zanamivir.json'
BASELINE_F  = f'{RESULTS_DIR}/wt_zanamivir_baseline.json'

aa_1to3 = {'A':'ALA','R':'ARG','N':'ASN','D':'ASP','C':'CYS','Q':'GLN','E':'GLU',
            'G':'GLY','H':'HIS','I':'ILE','L':'LEU','K':'LYS','M':'MET','F':'PHE',
            'P':'PRO','S':'SER','T':'THR','W':'TRP','Y':'TYR','V':'VAL'}
aa_three_to_one = {v:k for k,v in aa_1to3.items()}

POCKET_POSITIONS = [
    (151,'ASP'),(277,'GLU'),(246,'SER'),(349,'VAL'),(179,'SER'),(224,'ARG'),
    (276,'GLU'),(152,'ARG'),(350,'LYS'),(119,'GLU'),(294,'ASN'),(178,'TRP'),
    (227,'GLU'),(348,'GLY'),(150,'LYS'),(222,'ILE'),(225,'THR'),(347,'TYR'),
    (118,'ARG'),(406,'TYR'),(292,'ARG'),(149,'VAL'),(226,'GLN'),(223,'LEU'),
    (245,'PRO'),(180,'ALA'),(242,'THR'),(293,'ASP'),(247,'ASN'),
]
ALL_AA = ['ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE',
          'LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL']

with open(BS_JSON) as f:
    bs = json.load(f)


def setup_zanamivir_ligand():
    if os.path.exists(ZAN_PDBQT) and os.path.getsize(ZAN_PDBQT) > 500:
        print(f"  Zanamivir PDBQT already exists ({os.path.getsize(ZAN_PDBQT):,} bytes)")
        return True

    if not os.path.exists(ZAN_PDB_SRC) or os.path.getsize(ZAN_PDB_SRC) < 1000:
        print("  Downloading 2HTQ...")
        subprocess.run(['curl', '-s',
                        'https://files.rcsb.org/download/2HTQ.pdb',
                        '-o', ZAN_PDB_SRC])

    parser = PDBParser(QUIET=True)
    struct = parser.get_structure('src', ZAN_PDB_SRC)

    het_residues = set()
    for res in struct[0].get_residues():
        if res.get_id()[0] != ' ':
            het_residues.add(res.get_resname())
    print(f"  Heteroatom residues in 2HTQ: {het_residues}")

    found_resname = None
    for resname in ('ZMR', 'ZAN', 'SIA', 'GLC', 'NAG', 'FUC'):
        if resname in het_residues:
            found_resname = resname
            break

    if found_resname is None:
        print("  ERROR: Could not find zanamivir ligand.")
        print(f"  All het residues: {het_residues}")
        print("  Please identify the zanamivir residue name and update found_resname.")
        return False

    print(f"  Found zanamivir ligand: {found_resname}")

    class LigandSelect(Select):
        def accept_residue(self, r):
            return r.get_resname() == found_resname

    io = PDBIO()
    io.set_structure(struct)
    io.save(ZAN_LIG_PDB, LigandSelect())
    print(f"  Ligand PDB: {os.path.getsize(ZAN_LIG_PDB)} bytes")

    subprocess.run(['obabel', ZAN_LIG_PDB, '-O', ZAN_PDBQT,
                    '-h', '--partialcharge', 'gasteiger'],
                   capture_output=True)

    if os.path.exists(ZAN_PDBQT) and os.path.getsize(ZAN_PDBQT) > 200:
        print(f"  Zanamivir PDBQT: {os.path.getsize(ZAN_PDBQT):,} bytes")
        return True

    print("  ERROR: PDBQT conversion failed.")
    return False


def dock_zan(mutant_pdbqt, name, seed=42):
    out = f'{RESULTS_DIR}/zan_{name}_s{seed}.pdbqt'
    subprocess.run([
        'vina', '--receptor', mutant_pdbqt, '--ligand', ZAN_PDBQT,
        '--center_x', str(bs['center_x']),
        '--center_y', str(bs['center_y']),
        '--center_z', str(bs['center_z']),
        '--size_x', str(bs['size_x']),
        '--size_y', str(bs['size_y']),
        '--size_z', str(bs['size_z']),
        '--out', out, '--exhaustiveness', '32',
        '--num_modes', '9', '--energy_range', '3',
        '--verbosity', '0', '--seed', str(seed),
    ], capture_output=True)
    if os.path.exists(out):
        with open(out) as f:
            for line in f:
                if 'VINA RESULT' in line:
                    return float(line.split()[3])
    return None


def get_wt_baseline():
    if os.path.exists(BASELINE_F):
        with open(BASELINE_F) as f:
            d = json.load(f)
        print(f"  WT zanamivir baseline: {d['WT_ZAN']:.3f} +/- {d['wt_zan_std']:.3f}")
        return d['WT_ZAN'], d['wt_zan_std']

    print("  Computing WT zanamivir baseline (5 seeds)...")
    scores = []
    for seed in [1, 42, 123, 2024, 9999]:
        s = dock_zan(WT_PDBQT, 'WT_zan', seed)
        scores.append(s)
        status = f"{s:.3f}" if s else "FAILED"
        print(f"    seed={seed}: {status}")
    valid = [s for s in scores if s is not None]
    wt = float(np.mean(valid))
    std = float(np.std(valid))
    print(f"  WT_ZAN = {wt:.3f} +/- {std:.3f}")
    with open(BASELINE_F, 'w') as f:
        json.dump({'WT_ZAN': wt, 'wt_zan_std': std,
                   'scores': scores}, f, indent=2)
    return wt, std


def load_esm():
    print("  Loading ESM-2...")
    model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
    model = model.eval()
    bc = alphabet.get_batch_converter()
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure('wt', WT_PDB)
    res_list = [(r.get_id()[1], aa_three_to_one.get(r.get_resname(), 'X'))
                for r in struct[0]['A'] if r.get_id()[0] == ' ']
    pdb_nums = [r[0] for r in res_list]
    seq      = ''.join(r[1] for r in res_list)
    idx_map  = {p: i for i, p in enumerate(pdb_nums)}
    print(f"  ESM-2 loaded | seq len: {len(seq)}")
    return model, alphabet, bc, seq, idx_map


def esm_score(pos, wt3, mut3, model, alphabet, bc, seq, idx_map):
    if pos not in idx_map:
        return None
    idx = idx_map[pos]
    wt1  = aa_three_to_one.get(wt3, '?')
    mut1 = aa_three_to_one.get(mut3, '?')
    masked = seq[:idx] + '<mask>' + seq[idx+1:]
    _, _, tokens = bc([('na', masked)])
    with torch.no_grad():
        logits = model(tokens, repr_layers=[33])['logits'][0, idx+1]
    lp = torch.log_softmax(logits, dim=-1)
    return (lp[alphabet.get_idx(mut1)] - lp[alphabet.get_idx(wt1)]).item()


# ── Main ──────────────────────────────────────────────────────────────────────
print("=" * 65)
print("ARGUS Zanamivir Saturation Mutagenesis")
print("=" * 65)

print("\nStep 1: Zanamivir ligand...")
if not setup_zanamivir_ligand():
    raise SystemExit("Cannot proceed without zanamivir ligand.")

print("\nStep 2: WT zanamivir baseline...")
WT_ZAN, wt_zan_std = get_wt_baseline()
THRESHOLD = 2 * wt_zan_std
print(f"  Noise threshold: +/-{THRESHOLD:.3f} kcal/mol")

print("\nStep 3: Loading ESM-2...")
model, alphabet, bc, seq, idx_map = load_esm()

saturation_list = []
for pos, wt_res in POCKET_POSITIONS:
    for mut_res in ALL_AA:
        if mut_res == wt_res:
            continue
        name = f"{aa_three_to_one[wt_res]}{pos}{aa_three_to_one[mut_res]}"
        saturation_list.append((name, pos, wt_res, mut_res))
print(f"\nTotal mutations: {len(saturation_list)}")

if os.path.exists(CHECKPOINT):
    with open(CHECKPOINT) as f:
        results = json.load(f)
    done = {r['mutation'] for r in results}
    print(f"Resuming from {len(done)}/{len(saturation_list)}")
else:
    results = []
    done = set()

remaining = [m for m in saturation_list if m[0] not in done]
print(f"Remaining: {len(remaining)}\n")

for i, (name, pos, wt_res, mut_res) in enumerate(remaining):
    if i % 10 == 0:
        print(f"Progress: {len(done)+i}/{len(saturation_list)}  ({name})")

    fixer = PDBFixer(filename=WT_PDB)
    try:
        fixer.applyMutations([f"{wt_res}-{pos}-{mut_res}"], 'A')
        fixer.findMissingResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
    except Exception as e:
        results.append({'mutation': name, 'pdb_pos': pos, 'error': str(e)})
        with open(CHECKPOINT, 'w') as f:
            json.dump(results, f, indent=2)
        continue

    mut_pdb   = f'{MUTANT_DIR}/{name}_zan.pdb'
    mut_pdbqt = f'{MUTANT_DIR}/{name}_zan.pdbqt'
    with open(mut_pdb, 'w') as f:
        PDBFile.writeFile(fixer.topology, fixer.positions, f)
    subprocess.run(['obabel', mut_pdb, '-O', mut_pdbqt,
                    '-xr', '--partialcharge', 'gasteiger'],
                   capture_output=True)

    aff = dock_zan(mut_pdbqt, name)
    if aff is None:
        results.append({'mutation': name, 'pdb_pos': pos, 'error': 'docking_failed'})
        with open(CHECKPOINT, 'w') as f:
            json.dump(results, f, indent=2)
        for p in [mut_pdb, mut_pdbqt]:
            if os.path.exists(p):
                os.remove(p)
        continue

    ddG = aff - WT_ZAN
    llr = esm_score(pos, wt_res, mut_res, model, alphabet, bc, seq, idx_map)
    dock_pred = 'R' if ddG > THRESHOLD else 'S'
    esm_pred  = 'R' if (llr is not None and llr < -0.5) else 'S'
    combined  = 'R' if (dock_pred == 'R' or esm_pred == 'R') else 'S'

    results.append({
        'mutation': name, 'pdb_pos': pos,
        'wt_aa': wt_res, 'mut_aa': mut_res,
        'ddG_kcal_mol': ddG, 'esm_llr': llr,
        'dock_pred': dock_pred, 'esm_pred': esm_pred,
        'combined_pred': combined,
    })
    with open(CHECKPOINT, 'w') as f:
        json.dump(results, f, indent=2)
    for p in [mut_pdb, mut_pdbqt]:
        if os.path.exists(p):
            os.remove(p)

complete = [r for r in results if 'ddG_kcal_mol' in r]
errored  = [r for r in results if 'error' in r]
print(f"\n{'='*65}")
print(f"COMPLETE: {len(complete)}/{len(saturation_list)} scored | {len(errored)} errors")
print(f"Saved to {CHECKPOINT}")
print("Now run: python3 zanamivir_comparison.py")
