#!/usr/bin/env python3
"""
merge_validation_sets.py

Merge existing n=13 validation set with new mutations from literature mining.
Input:
  - expanded_validation_v2.json (existing n=13)
  - new_mutations.json (YOUR new findings from literature)
Output:
  - expanded_validation_combined.json (n=13+new)

NEW MUTATIONS FORMAT:
[
  {
    "name": "E119H",
    "pdb_pos": 119,
    "wt": "GLU",
    "mut": "HIS",
    "ddG": +0.42,  # (affinity_mutant - affinity_wt)
    "llr": -0.15,  # ESM-2 LLR
    "fold_ose": 60.0,
    "fold_zan": 1500.0,
    "subtype": "H1N1pdm09",
    "source": "Author Year Journal",
    "prs": 0.35,  # optional: from phase1 if you have it
    "vol": 18.0   # optional: from phase1 if you have it
  },
  ...
]
"""

import json
import sys

# Load existing n=13
with open('expanded_validation_v2.json') as f:
    existing = json.load(f)

print(f"Existing validation set: n={existing['n']}")
print(f"Mutations: {existing['mutations'][0]['name']}, ..., {existing['mutations'][-1]['name']}")

# Load new mutations (you need to create this JSON from literature)
try:
    with open('new_mutations.json') as f:
        new_mutations_list = json.load(f)
except FileNotFoundError:
    print("\n✗ new_mutations.json not found!")
    print("You need to create this file with your literature-mined mutations.")
    print("See format above. Then run this script again.")
    sys.exit(1)

print(f"\nNew mutations to add: {len(new_mutations_list)}")
for m in new_mutations_list:
    print(f"  - {m['name']} ({m['pdb_pos']}, {m['subtype']})")

# Combine
combined_mutations = existing['mutations'] + new_mutations_list
combined_n = len(combined_mutations)

# Recompute log_folds for combined set
log_folds = [m for m in combined_mutations]  # keep original fold values

# Output
combined = {
    'n': combined_n,
    'mutations': combined_mutations,
}

with open('expanded_validation_combined.json', 'w') as f:
    json.dump(combined, f, indent=2)

print(f"\n✓ Combined validation set saved: n={combined_n}")
print(f"  File: expanded_validation_combined.json")
print(f"  Ready for: python 05_retrain_4signal_expanded.py")
