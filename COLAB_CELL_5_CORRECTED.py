# ============================================================================
# CORRECTED CELL 5: Extract Neuraminidase Chain from 2HU4
# ============================================================================

import subprocess
from Bio import PDB
import os

# Parse PDB structure
parser = PDB.PDBParser(QUIET=True)
structure = parser.get_structure('2HU4', '2HU4.pdb')

# List all chains
model = structure[0]
print("Chains in 2HU4 structure:")
chain_info = []
for chain in model:
    residue_count = len(chain)
    chain_info.append((chain.id, residue_count))
    print(f"  - Chain {chain.id}: {residue_count} residues")

# 2HU4 is a hexamer complex (6 neuraminidase monomers)
# Each monomer has ~386 residues
# Use chain A (first neuraminidase monomer)
chain_id = 'A'  # Neuraminidase is in chain A
print(f"\n→ Using chain {chain_id} as neuraminidase")

# Extract neuraminidase chain
na_chain = model[chain_id]

# Save to PDB file for docking
out_structure = PDB.Structure.Structure('NA')
out_model = PDB.Model.Model(0)
out_structure.add(out_model)
out_model.add(na_chain)

pdbio = PDB.PDBIO()
pdbio.set_structure(out_structure)
pdbio.save('input_structures/2HU4_NA_WT.pdb')

print(f"✓ Saved wild-type NA: input_structures/2HU4_NA_WT.pdb")
print(f"  - Chain: {chain_id}")
print(f"  - Residues: {len(na_chain)}")
print(f"  - File size: {os.path.getsize('input_structures/2HU4_NA_WT.pdb')} bytes")

# Verify file was created
if os.path.exists('input_structures/2HU4_NA_WT.pdb'):
    print("\n✓ Verified: input_structures/2HU4_NA_WT.pdb exists")
else:
    print("\n✗ ERROR: File was not created")
