"""DEPRECATED 2026-12-09 -- use scripts/stereocheck.py (and scripts/verify_submission.py).

This script has two defects that caused real errors:

  1. verdict() compares stereocentre indices from the reference SMILES directly against
     indices from the pose. AssignBondOrdersFromTemplate returns the TARGET molecule in the
     target's own atom order, so this is only correct when the two happen to coincide. The
     rebuilt check maps indices through an explicit substructure match.

  2. Double-bond stereochemistry is never examined: a compound whose only stereo element is a
     double bond returns "no_stereo" and is skipped entirely. Compound 381 was missed this
     way. Comparing the RDKit enums directly does not work either -- SMILES parsing yields
     STEREOE/Z while AssignStereochemistryFrom3D yields STEREOCIS/TRANS, and AddHs can
     reassign which neighbours count as the stereo atoms, flipping the label.

It also assigns chirality without explicit hydrogens, which made 10 compounds look
"undetermined" when they were not; adding explicit H with coordinates collapses that
category to zero.

Kept only so the 2026-12-08 audit outputs remain reproducible. Do not use it for new work.
"""

"""Stereochemistry audit: submitted poses, and every Protenix sample, vs the challenge SMILES.

Usage:
  stereo_audit.py submitted  <subzip>  <smiles_csv> <out_csv>
  stereo_audit.py samples    <pred_dir> <smiles_csv> <out_csv> <names_csv>
"""
import os, sys, csv, glob, zipfile, warnings
warnings.filterwarnings("ignore")
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")

PDBFMT = ("HETATM{ser:5d} {name:<4s} LIG A   1    "
          "{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2s}")


def load_smiles(p):
    return {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(open(p))}


def cif_ligand_pdb(path, comp="l01"):
    """Pull the ligand atom_site rows out of a Protenix CIF as a PDB block."""
    cols, inloop, rows = {}, False, []
    for line in open(path):
        s = line.strip()
        if s.startswith("_atom_site."):
            cols[s.split(".", 1)[1]] = len(cols); inloop = True; continue
        if inloop and (s.startswith(("ATOM", "HETATM"))):
            f = s.split()
            if len(f) < len(cols):
                continue
            if f[cols.get("label_comp_id", 5)] != comp:
                continue
            rows.append(f)
        elif inloop and s.startswith("#"):
            if rows:
                break
    out = []
    for i, f in enumerate(rows, 1):
        out.append(PDBFMT.format(ser=i, name=f[cols["label_atom_id"]][:4],
                                 x=float(f[cols["Cartn_x"]]), y=float(f[cols["Cartn_y"]]),
                                 z=float(f[cols["Cartn_z"]]), el=f[cols["type_symbol"]]))
    return "\n".join(out) + "\nEND\n"


def verdict(pdbblock, ref):
    """Compare 3D-derived stereocentres with the reference SMILES."""
    tet = Chem.FindMolChiralCenters(ref, includeUnassigned=False, useLegacyImplementation=False)
    if not tet:
        return "no_stereo", ""
    mol = Chem.MolFromPDBBlock(pdbblock, removeHs=False, sanitize=False)
    if mol is None:
        return "unparseable", ""
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(ref, mol)
    except Exception:
        return "no_match", ""
    Chem.AssignStereochemistryFrom3D(mol)
    got = dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False))
    bad = []
    for idx, code in tet:
        g = got.get(idx, "?")
        if g in ("?", None):
            bad.append(f"{idx}:{code}->undet")
        elif g != code:
            bad.append(f"{idx}:{code}->{g}")
    if not bad:
        return "correct", ""
    return ("undetermined" if all("undet" in b for b in bad) else "inverted"), ";".join(bad)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "submitted":
        zp, smip, outp = sys.argv[2], sys.argv[3], sys.argv[4]
        smiles = load_smiles(smip)
        z = zipfile.ZipFile(zp)
        rows = []
        for n in sorted(smiles):
            ref = Chem.MolFromSmiles(smiles[n])
            blk = "".join(l for l in z.read(n + ".pdb").decode().splitlines(True)
                          if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == "LIG") + "END\n"
            v, d = verdict(blk, ref)
            rows.append({"Molecule_Name": n, "verdict": v, "detail": d})
        with open(outp, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["Molecule_Name", "verdict", "detail"]); w.writeheader(); w.writerows(rows)
        from collections import Counter
        print(Counter(r["verdict"] for r in rows))
        print("wrote", outp)

    elif mode == "samples":
        preddir, smip, outp, namesp = sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
        smiles = load_smiles(smip)
        names = [l.strip() for l in open(namesp) if l.strip()]
        rows = []
        for n in names:
            ref = Chem.MolFromSmiles(smiles[n])
            for cif in sorted(glob.glob(os.path.join(preddir, n, "seed_*", "predictions", f"{n}_sample_*.cif"))):
                seed = cif.split("/seed_")[1].split("/")[0]
                samp = cif.rsplit("_sample_", 1)[1].split(".")[0]
                try:
                    v, d = verdict(cif_ligand_pdb(cif), ref)
                except Exception as e:
                    v, d = "error", type(e).__name__
                rows.append({"Molecule_Name": n, "seed": seed, "sample": samp, "verdict": v, "detail": d, "path": cif})
        with open(outp, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["Molecule_Name", "seed", "sample", "verdict", "detail", "path"]); w.writeheader(); w.writerows(rows)
        print("rows:", len(rows), "-> ", outp)
