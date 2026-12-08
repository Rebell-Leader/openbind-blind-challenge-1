"""Package a directory of predicted complexes into a challenge-ready zip and validate it.

Runs the organisers' own validator (refs/tutorial_repo/validation/structure_validation.py).

Usage:
  python scripts/package_submission.py PRED_DIR OUT_ZIP
"""
import sys, zipfile
from pathlib import Path
import pandas as pd
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "refs" / "tutorial_repo"))
from validation.structure_validation import validate_structure_submission  # noqa: E402

pred_dir, out_zip = Path(sys.argv[1]), Path(sys.argv[2])
if not pred_dir.is_absolute(): pred_dir = ROOT / pred_dir
if not out_zip.is_absolute(): out_zip = ROOT / out_zip
out_zip.parent.mkdir(parents=True, exist_ok=True)

blind = pd.read_csv(ROOT / "data/raw/TEST_BLINDED_400.csv")
expected = set(blind.Molecule_Name.astype(str))
smiles = dict(zip(blind.Molecule_Name.astype(str), blind.SMILES.astype(str)))

pdbs = sorted(pred_dir.glob("*.pdb"))
with zipfile.ZipFile(out_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
    for p in pdbs:
        zf.write(p, arcname=p.name)
print(f"packaged {len(pdbs)} PDB files -> {out_zip}  ({out_zip.stat().st_size/1e6:.1f} MB)")

ok, errors = validate_structure_submission(out_zip, expected_ids=expected,
                                          expected_ligand_smiles=smiles,
                                          require_lig_resname=True)
print("VALID" if ok else "INVALID")
for e in errors[:40]:
    print("  -", e)
if not ok:
    print(f"  ... {len(errors)} errors total")
sys.exit(0 if ok else 1)
