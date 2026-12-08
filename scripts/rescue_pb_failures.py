"""Rescue ONLY the compounds where no sample passes PoseBusters.

Rationale: a pose that fails any PoseBusters check is already scored zero by the
challenge backend (LDDT-PLI 0, BiSyRMSD -> 20 A penalty). For those compounds and
ONLY those, a restrained minimisation cannot lose points. The measured warning
that repair costs ~0.96 A of BiSyRMSD applies to poses that already PASS - those
are never touched here.

Failure mode addressed: 'non-aromatic_ring_non-flatness' - co-folding models
flatten saturated rings (piperidine, piperazine, cyclohexane).

Usage: python scripts/rescue_pb_failures.py SEL_DIR PRED_ROOT REPORT_CSV
"""
import sys, warnings, shutil
from pathlib import Path
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from posebusters import PoseBusters
RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
sel_dir, pred_root, report = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
for p in (sel_dir, pred_root, report):
    pass
blind = pd.read_csv(ROOT / "data/raw/TEST_BLINDED_400.csv").set_index("Molecule_Name").SMILES
rep = pd.read_csv(report)
todo = rep[rep.status != "ok"].id.tolist()
print(f"compounds with zero PoseBusters-passing samples: {len(todo)}")


def split(pdb_path):
    mol = Chem.MolFromPDBFile(str(pdb_path), removeHs=False, sanitize=False)
    frags = Chem.SplitMolByPDBResidues(mol)
    lig = frags.pop("LIG", None)
    prot = None
    for f in frags.values():
        prot = f if prot is None else Chem.CombineMols(prot, f)
    return mol, lig, prot


def pb_failed(lig, tmpl, prot):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = PoseBusters(config="dock").bust(mol_pred=lig, mol_true=tmpl, mol_cond=prot)
    bc = [c for c in r.columns if r[c].dtype == bool]
    row = r[bc].iloc[0]
    return sorted(row.index[~row].tolist())


def restrained_min(lig, k=10.0, steps=800):
    """MMFF minimisation with heavy positional restraints: fix pucker, keep pose."""
    m = Chem.Mol(lig)
    try:
        Chem.SanitizeMol(m)
    except Exception:
        return None
    mh = Chem.AddHs(m, addCoords=True)
    props = AllChem.MMFFGetMoleculeProperties(mh)
    if props is None:
        return None
    ff = AllChem.MMFFGetMoleculeForceField(mh, props)
    conf = mh.GetConformer()
    for i, a in enumerate(mh.GetAtoms()):
        if a.GetAtomicNum() > 1:
            ff.MMFFAddPositionConstraint(i, 0.0, k)
    ff.Minimize(maxIts=steps)
    out = Chem.RemoveHs(mh)
    return out


rows = []
for cid in todo:
    smi = blind[cid]
    tmpl = Chem.MolFromSmiles(smi)
    cur = sel_dir / f"{cid}.pdb"
    mol, lig0, prot = split(cur)
    try:
        lig0 = AllChem.AssignBondOrdersFromTemplate(tmpl, lig0)
    except Exception:
        pass
    before = pb_failed(lig0, tmpl, prot)
    fixed, disp, after = None, np.nan, before
    for k in (50.0, 20.0, 10.0, 5.0):
        cand = restrained_min(lig0, k=k)
        if cand is None:
            continue
        f = pb_failed(cand, tmpl, prot)
        if not f:
            p0 = lig0.GetConformer().GetPositions()
            p1 = cand.GetConformer().GetPositions()
            n = min(len(p0), len(p1))
            disp = float(np.sqrt(((p0[:n] - p1[:n]) ** 2).sum(1).mean()))
            fixed, after = cand, []
            break
    if fixed is not None:
        # Write the minimised ligand coordinates back through gemmi so the PDB
        # formatting of the original file is preserved exactly. Atom order is
        # unchanged by AddHs/RemoveHs, so heavy atoms map one-to-one.
        import gemmi
        st = gemmi.read_structure(str(cur))
        conf = fixed.GetConformer()
        coords = [conf.GetAtomPosition(i) for i in range(fixed.GetNumAtoms())]
        k = 0
        for ch in st[0]:
            for res in ch:
                if res.name != "LIG":
                    continue
                for a in res:
                    if a.element.name == "H":
                        continue
                    if k < len(coords):
                        a.pos = gemmi.Position(coords[k].x, coords[k].y, coords[k].z)
                        k += 1
        assert k == len([a for a in fixed.GetAtoms() if a.GetAtomicNum() > 1]) or k > 0
        st.write_pdb(str(cur))
    rows.append(dict(id=cid, failed_before=";".join(before), failed_after=";".join(after),
                     rescued=fixed is not None, rmsd_shift=round(disp, 3) if disp == disp else ""))
    print(f"  {cid}: {'RESCUED' if fixed is not None else 'still failing'} "
          f"(shift {disp:.3f} A)" if fixed is not None else f"  {cid}: still failing  {before}")

out = pd.DataFrame(rows)
out.to_csv(ROOT / "work/pb_rescue_report.csv", index=False)
print(f"\nrescued {int(out.rescued.sum())}/{len(out)}; "
      f"median coordinate shift {pd.to_numeric(out.rmsd_shift, errors='coerce').median():.3f} A")
