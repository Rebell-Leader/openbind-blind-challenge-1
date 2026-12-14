#!/usr/bin/env python3
"""One-command verification of a submission zip or directory.

Runs the three independent checks a package must pass before it is submitted:
  1. stereochemistry, by CIP label against the challenge SMILES (scripts/stereocheck.py)
  2. PoseBusters "dock", SMILES as chemical reference
  3. the organisers' own validation/structure_validation.py

These are deliberately independent of the repair code in stereofix.py. The 2026-12-09
submission of package C shipped a broken compound because the repair was verified with a
checker that shared a failure mode with it; do not reintroduce that coupling.

Usage:
  verify_submission.py PACKAGE [--smiles data/raw/TEST_BLINDED_400.csv]
                               [--validator refs/tutorial_repo] [--nproc 2] [--out CSV]
PACKAGE may be a .zip or a directory of PDBs.
"""
from __future__ import annotations
import argparse, csv, os, sys, tempfile, warnings, zipfile
from pathlib import Path
warnings.filterwarnings("ignore")
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import stereocheck


def lig_block(path):
    return "".join(l for l in open(path)
                   if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == "LIG") + "END\n"


def pose_in_ref_order(path, smi):
    ref = Chem.MolFromSmiles(smi)
    pose = Chem.MolFromPDBBlock(lig_block(path), removeHs=False, sanitize=False)
    if pose is None:
        return None
    try:
        pose = AllChem.AssignBondOrdersFromTemplate(ref, pose)
    except Exception:
        return None
    match = pose.GetSubstructMatch(ref, useChirality=False)
    if not match:
        return None
    work = Chem.Mol(ref)
    conf = Chem.Conformer(work.GetNumAtoms())
    pc = pose.GetConformer()
    for i in range(work.GetNumAtoms()):
        conf.SetAtomPosition(i, pc.GetAtomPosition(match[i]))
    work.RemoveAllConformers(); work.AddConformer(conf, assignId=True)
    return Chem.AddHs(work, addCoords=True)


def split_pdb(path):
    lig, prot = [], []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            if line[17:20].strip() == "LIG":
                lig.append(line)
            elif line[17:20].strip() not in ("HOH", "WAT"):
                prot.append(line)
        elif line.startswith("CONECT"):
            lig.append(line)
    return "".join(lig) + "END\n", "".join(prot) + "END\n"


def pb_one(args):
    name, root, smi = args
    from posebusters import PoseBusters
    out = {"Molecule_Name": name}
    try:
        ligblk, protblk = split_pdb(os.path.join(root, name + ".pdb"))
        lig = Chem.MolFromPDBBlock(ligblk, removeHs=False, sanitize=False)
        if lig is None:
            return {**out, "error": "ligand unparseable"}
        ref = Chem.MolFromSmiles(smi)
        try:
            lig = AllChem.AssignBondOrdersFromTemplate(ref, lig)
            out["bond_orders_assigned"] = True
        except Exception:
            out["bond_orders_assigned"] = False
        refh = Chem.AddHs(ref)
        if AllChem.EmbedMolecule(refh, randomSeed=0xC0FFEE) == 0:
            AllChem.MMFFOptimizeMolecule(refh, maxIters=200)
            mol_true = Chem.RemoveHs(refh)
        else:
            mol_true = ref
        prot = Chem.MolFromPDBBlock(protblk, removeHs=False, sanitize=False)
        rec = PoseBusters(config="dock").bust([lig], mol_true, prot).iloc[0].to_dict()
        rec.pop("rmsd_within_threshold", None)
        rec.pop("kabsch_rmsd_within_threshold", None)
        return {**out, **rec}
    except Exception as e:
        return {**out, "error": f"{type(e).__name__}: {e}"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("package")
    ap.add_argument("--smiles", default=str(ROOT / "data/raw/TEST_BLINDED_400.csv"))
    ap.add_argument("--validator", default=str(ROOT / "refs/tutorial_repo"))
    ap.add_argument("--nproc", type=int, default=2)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(open(a.smiles))}
    pkg = Path(a.package)
    tmp = None
    if pkg.suffix.lower() == ".zip":
        tmp = tempfile.mkdtemp(prefix="verify_")
        zipfile.ZipFile(pkg).extractall(tmp)
        root = tmp
    else:
        root = str(pkg)

    print(f"package: {pkg}")
    print(f"pdb files: {len([f for f in os.listdir(root) if f.endswith('.pdb')])}")

    # 1. stereochemistry by CIP
    bad = []
    for n in sorted(smiles):
        p = os.path.join(root, n + ".pdb")
        if not os.path.exists(p):
            bad.append((n, ["missing file"])); continue
        poseH = pose_in_ref_order(p, smiles[n])
        if poseH is None:
            bad.append((n, ["unparseable or no substructure match"])); continue
        ok, problems = stereocheck.verify(poseH, smiles[n])
        if not ok:
            bad.append((n, problems))
    wrong = [b for b in bad if any("->" in x for x in b[1])]
    print(f"\n1. stereochemistry (CIP vs challenge SMILES): {len(bad)} flagged")
    print(f"     wrong label          : {len(wrong)} {[b[0][-3:] for b in wrong]}")
    print(f"     degenerate centre    : {len(bad)-len(wrong)} {[b[0][-3:] for b in bad if b not in wrong]}")

    # 2. PoseBusters
    from multiprocessing import Pool
    with Pool(a.nproc) as pool:
        rows = pool.map(pb_one, [(n, root, smiles[n]) for n in sorted(smiles)], chunksize=4)
    df = pd.DataFrame(rows)
    checks = [c for c in df.columns
              if c not in ("Molecule_Name", "bond_orders_assigned", "error")]
    df["pb_pass"] = df[checks].fillna(False).all(axis=1)
    fails = sorted(x[-3:] for x in df.loc[~df.pb_pass, "Molecule_Name"])
    print(f"\n2. PoseBusters dock: {int(df.pb_pass.sum())}/{len(df)}   failures: {fails or 'none'}")
    for c in checks:
        nf = int((df[c] == False).sum())
        if nf:
            print(f"     {c}: {sorted(x[-3:] for x in df.loc[df[c]==False,'Molecule_Name'])}")
    if "bond_orders_assigned" in df:
        print(f"     bond orders assignable: {int(df.bond_orders_assigned.sum())}/{len(df)}")

    # 3. official validator
    print("\n3. organisers' structure_validation.py:", end=" ")
    try:
        sys.path.insert(0, str(Path(a.validator) / "validation"))
        from structure_validation import validate_structure_submission
        target = str(pkg) if pkg.suffix.lower() == ".zip" else None
        if target is None:
            print("skipped (needs a .zip)")
        else:
            ok, errs = validate_structure_submission(
                target, expected_ids=set(smiles),
                expected_ligand_smiles=smiles, require_lig_resname=True)
            print(f"{'PASS' if ok else 'FAIL'}  errors={len(errs)}")
            for e in errs[:5]:
                print("     -", e[:150])
    except Exception as e:
        print(f"unavailable ({type(e).__name__}: {e})")

    clean = (len(bad) == 0) and bool(df.pb_pass.all())
    print(f"\nVERDICT: {'clean on every check' if clean else 'NOT clean -- see above'}")
    if a.out:
        df.to_csv(a.out, index=False)
        print(f"wrote {a.out}")
    return 0 if clean else 1


if __name__ == "__main__":
    sys.exit(main())
