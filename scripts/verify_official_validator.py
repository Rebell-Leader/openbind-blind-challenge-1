"""Run the organisers' own submission validator over one or more package zips.

Usage: python3 scripts/verify_official_validator.py SMILES_CSV package.zip [package.zip ...]

SMILES_CSV is the challenge test set (Molecule_Name, SMILES). The organisers'
validation/structure_validation.py must be importable: either install the challenge
tutorial repository on PYTHONPATH, or point PBCHECK_DIR at the directory holding it.
"""
import os, sys, csv, warnings
warnings.filterwarnings("ignore")

pbcheck = os.environ.get("PBCHECK_DIR")
if pbcheck:
    sys.path.insert(0, pbcheck)
from structure_validation import validate_structure_submission

if len(sys.argv) < 3:
    sys.exit(__doc__)
smiles_csv, packages = sys.argv[1], sys.argv[2:]
smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(open(smiles_csv))}

for z in packages:
    ok, errs = validate_structure_submission(z, expected_ids=set(smiles),
                                             expected_ligand_smiles=smiles,
                                             require_lig_resname=True)
    print(f"\n=== {z} ===")
    print(f"  official validator PASS: {ok}   errors: {len(errs)}")
    for e in errs[:10]:
        print("   -", e[:160])
