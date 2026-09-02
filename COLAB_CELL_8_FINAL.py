# ============================================================================
# CELL 8: Merge Docking Results with Existing Validation Set (FINAL FIX)
# ============================================================================

import json

# Load existing validation set
try:
    with open('expanded_validation_v2.json') as f:
        existing_val = json.load(f)
    print(f"✓ Loaded existing validation set: n={existing_val['n']}")
except FileNotFoundError:
    print("✗ expanded_validation_v2.json not found")
    existing_val = {'n': 0, 'mutations': []}

# Load docking results (from Cell 7)
with open('docked_results/docking_results_summary.json') as f:
    new_docking = json.load(f)

print(f"✓ Loaded docking results: {len(new_docking['mutation_docking_results'])} mutations")

# Load literature data (with fold-resistance values)
with open('mutations_data/new_mutations.json') as f:
    literature_data = json.load(f)

print(f"✓ Loaded literature data: {len(literature_data)} mutations")

# Start with existing mutations
merged_mutations = existing_val.get('mutations', []).copy()

# Merge: For each literature mutation, combine with docking results
for lit_mut in literature_data:
    # Find corresponding docking result
    matching_dock = None
    for dock_result in new_docking['mutation_docking_results']:
        if dock_result['name'] == lit_mut['name']:
            matching_dock = dock_result
            break

    # Create merged record
    combined = {
        'name': lit_mut['name'],
        'pdb_pos': lit_mut['pdb_pos'],
        'wt': lit_mut['wt'],
        'mut': lit_mut['mut'],
        'ddG': lit_mut['ddG'],  # ← Use literature ddG directly (docking results don't have this)
        'llr': lit_mut.get('llr', -0.25),  # ESM-2 log-likelihood ratio
        'fold_ose': lit_mut['fold_ose'],   # Published fold-resistance (oseltamivir)
        'fold_zan': lit_mut['fold_zan'],   # Published fold-resistance (zanamivir)
        'subtype': lit_mut['subtype'],
        'source': lit_mut['source']
    }

    # Add docking affinities if available (for reference)
    if matching_dock:
        combined['affinity_ose'] = matching_dock.get('affinity_oseltamivir')
        combined['affinity_zan'] = matching_dock.get('affinity_zanamivir')

    merged_mutations.append(combined)

# Save merged validation set
merged_data = {
    'n': len(merged_mutations),
    'mutations': merged_mutations,
    'metadata': {
        'existing_n': existing_val.get('n', 0),
        'new_literature_n': len(literature_data),
        'total_n': len(merged_mutations),
        'note': f'Merged: {existing_val.get("n", 0)} existing + {len(literature_data)} new literature mutations'
    }
}

with open('expanded_validation_docking_complete.json', 'w') as f:
    json.dump(merged_data, f, indent=2)

print(f"\n✓ Merged validation set saved: expanded_validation_docking_complete.json")
print(f"  Existing: {existing_val.get('n', 0)} mutations")
print(f"  New literature: {len(literature_data)} mutations")
print(f"  Total: n={merged_data['n']}")

print(f"\nFirst 3 mutations in merged set:")
for i, m in enumerate(merged_mutations[:3], 1):
    print(f"  {i}. {m['name']:15s} | fold_OSE: {m['fold_ose']:8.1f} | ddG: {m['ddG']:.3f}")

print(f"\nReady for Cell 9 download ✓")
