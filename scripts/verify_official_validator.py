import sys, os; sys.path.insert(0, "$PROJECT_ROOT/pbcheck")
import csv, sys, warnings
warnings.filterwarnings("ignore")
from structure_validation import validate_structure_submission
smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
    open('/mnt/user-data/uploads/blind_challenge_zika/data/raw/TEST_BLINDED_400.csv'))}
for z in sys.argv[1:]:
    ok, errs = validate_structure_submission(z, expected_ids=set(smiles),
                                             expected_ligand_smiles=smiles,
                                             require_lig_resname=True)
    print(f"\n=== {z} ===")
    print(f"  official validator PASS: {ok}   errors: {len(errs)}")
    for e in errs[:10]:
        print("   -", e[:160])
