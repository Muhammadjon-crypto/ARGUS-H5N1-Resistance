"""
03_saturation_batch.py
Full 551-mutation oseltamivir saturation scan of the H5N1 NA binding pocket.
Checkpoint/resume: saves after every mutation. Safe to interrupt and restart.
Runtime: ~4 hours on Apple Silicon CPU.
"""
import subprocess, os, json, numpy as np, torch, esm
from pdbfixer import PDBFixer
from openmm.app import PDBFile
from Bio.PDB import PDBParser

BASE        = os.path.expanduser('~/H5N1_local')
STRUCT_DIR  = f'{BASE}/structures/wildtype'
MUTANT_DIR  = f'{BASE}/structures/mutants'
DOCKING_DIR = f'{BASE}/docking'
RESULTS_DIR = f'{BASE}/results'
os.makedirs(MUTANT_DIR, exist_ok=True)

WTC        = f'{STRUCT_DIR}/2HU4_chainA.pdb'
WTPDBQT    = f'{STRUCT_DIR}/2HU4_chainA_matched.pdbqt'
LIGPDBQT   = f'{DOCKING_DIR}/G39_ligand_reference.pdbqt'
BS_JSON    = f'{DOCKING_DIR}/binding_site_tight.json'
BASELINE   = f'{RESULTS_DIR}/wt_matched_baseline_seeds.json'
CHECKPOINT = f'{RESULTS_DIR}/saturation_mutagenesis.json'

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

with open(BS_JSON) as f: bs = json.load(f)
with open(BASELINE) as f: base = json.load(f)
WT_AFFINITY = base['WT_AFFINITY']
DOCK_THRESHOLD = 2 * base['wt_std']

parser = PDBParser(QUIET=True)
struct = parser.get_structure('wt', WTC)
res_list = [(r.get_id()[1], aa_three_to_one.get(r.get_resname(),'X'))
            for r in struct[0]['A'] if r.get_id()[0]==' ']
pdb_numbers = [r[0] for r in res_list]
wt_sequence = ''.join(r[1] for r in res_list)
pdb_to_seqidx = {p:i for i,p in enumerate(pdb_numbers)}

print("Loading ESM-2...")
model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
model = model.eval()
batch_converter = alphabet.get_batch_converter()

def dock(mutant_pdbqt, name, seed=42):
    out = f'{RESULTS_DIR}/{name}_s{seed}.pdbqt'
    subprocess.run(['vina','--receptor',mutant_pdbqt,'--ligand',LIGPDBQT,
        '--center_x',str(bs['center_x']),'--center_y',str(bs['center_y']),
        '--center_z',str(bs['center_z']),'--size_x',str(bs['size_x']),
        '--size_y',str(bs['size_y']),'--size_z',str(bs['size_z']),
        '--out',out,'--exhaustiveness','32','--num_modes','9',
        '--energy_range','3','--verbosity','0','--seed',str(seed)],capture_output=True)
    if os.path.exists(out):
        with open(out) as f:
            for line in f:
                if 'VINA RESULT' in line: return float(line.split()[3])
    return None

def esm_score(pos, wt3, mut3):
    if pos not in pdb_to_seqidx: return None
    idx = pdb_to_seqidx[pos]
    wt1, mut1 = aa_three_to_one.get(wt3,'?'), aa_three_to_one.get(mut3,'?')
    masked = wt_sequence[:idx]+'<mask>'+wt_sequence[idx+1:]
    _,_,tokens = batch_converter([('na',masked)])
    with torch.no_grad():
        logits = model(tokens,repr_layers=[33])['logits'][0,idx+1]
    lp = torch.log_softmax(logits,dim=-1)
    return (lp[alphabet.get_idx(mut1)]-lp[alphabet.get_idx(wt1)]).item()

muts = [(f"{aa_three_to_one[wr]}{p}{aa_three_to_one[mr]}",p,wr,mr)
        for p,wr in POCKET_POSITIONS for mr in ALL_AA if mr!=wr]
print(f"Total mutations: {len(muts)}")

results = []
done = set()
if os.path.exists(CHECKPOINT):
    with open(CHECKPOINT) as f: results = json.load(f)
    done = {r['mutation'] for r in results}
    print(f"Resuming from {len(done)}/{len(muts)}")

for i,(name,pos,wr,mr) in enumerate([m for m in muts if m[0] not in done]):
    if i%10==0: print(f"Progress: {len(done)+i}/{len(muts)}  ({name})")
    fixer = PDBFixer(filename=WTC)
    try:
        fixer.applyMutations([f"{wr}-{pos}-{mr}"],'A')
        fixer.findMissingResidues(); fixer.findMissingAtoms(); fixer.addMissingAtoms()
    except Exception as e:
        results.append({'mutation':name,'pdb_pos':pos,'error':str(e)})
        with open(CHECKPOINT,'w') as f: json.dump(results,f,indent=2)
        continue
    mpdb=f'{MUTANT_DIR}/{name}_sat.pdb'; mpdbqt=f'{MUTANT_DIR}/{name}_sat.pdbqt'
    with open(mpdb,'w') as f: PDBFile.writeFile(fixer.topology,fixer.positions,f)
    subprocess.run(['obabel',mpdb,'-O',mpdbqt,'-xr','--partialcharge','gasteiger'],capture_output=True)
    aff = dock(mpdbqt,name)
    if aff is None:
        results.append({'mutation':name,'pdb_pos':pos,'error':'docking_failed'})
        with open(CHECKPOINT,'w') as f: json.dump(results,f,indent=2)
        for p in [mpdb,mpdbqt]:
            if os.path.exists(p): os.remove(p)
        continue
    ddG=aff-WT_AFFINITY; llr=esm_score(pos,wr,mr)
    dp='R' if ddG>DOCK_THRESHOLD else 'S'
    ep='R' if (llr is not None and llr<-0.5) else 'S'
    cp='R' if (dp=='R' or ep=='R') else 'S'
    results.append({'mutation':name,'pdb_pos':pos,'wt_aa':wr,'mut_aa':mr,
                    'ddG_kcal_mol':ddG,'esm_llr':llr,
                    'dock_pred':dp,'esm_pred':ep,'combined_pred':cp})
    with open(CHECKPOINT,'w') as f: json.dump(results,f,indent=2)
    for p in [mpdb,mpdbqt]:
        if os.path.exists(p): os.remove(p)

complete=[r for r in results if 'ddG_kcal_mol' in r]
print(f"\nCOMPLETE: {len(complete)}/{len(muts)} | Saved to {CHECKPOINT}")
