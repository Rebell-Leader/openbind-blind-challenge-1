#!/usr/bin/env python3
"""E1d - does protein-field restrained minimisation rescue template transfer?

E1b recorded that the residual PoseBusters failures "need a restrained minimisation IN THE PROTEIN
FIELD - the ligand-only one in rescue_pb_failures.py cannot relieve protein contacts", and we never
built it. Golden_Eagle (interim rank 10, 71.5%) did, and measured 34.1% -> 39.0% on their benchmark.

Re-runs the EXACT 114 leave-one-out (target, template) pairs from work/e1c_headtohead.csv, adds the
protein-field minimisation, and rescores with the same scorer. Paired against the un-minimised
transfer result and against Protenix on the same targets.

Minimisation:
  - every protein heavy atom within 6 A of a ligand heavy atom enters the MMFF as a FIXED extra point
  - flat-bottom distance restraints push any too-close pair out to 0.80 x (sum of vdW radii)
  - MCS atoms are held to 0.30 A of slack so the transferred core cannot drift

Usage: python3 scripts/e1d_protein_field_min.py [--nproc 12] [--limit N]
"""
from __future__ import annotations
import argparse, importlib.util, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, gemmi
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from scipy.spatial import cKDTree
RDLogger.DisableLog("rdApp.*")
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
spec = importlib.util.spec_from_file_location("e1b", ROOT / "scripts/e1b_template_loo.py")
e1b = importlib.util.module_from_spec(spec); spec.loader.exec_module(e1b)   # guarded by __main__
from score_local import score_single_structure

OUT = ROOT / "work" / "e1d"
(OUT / "pred").mkdir(parents=True, exist_ok=True)
(OUT / "ref").mkdir(parents=True, exist_ok=True)

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "F": 1.47, "CL": 1.75,
       "BR": 1.85, "I": 1.98, "P": 1.80, "SE": 1.90}
CUT, FRAC, MCS_SLACK, K_REP, K_POS = 6.0, 0.80, 0.30, 100.0, 50.0


def protein_heavy(st):
    """Heavy-atom coordinates AND element symbols of the protein (e1b returns coords only)."""
    pts, els = [], []
    for ch in st[0]:
        for r in ch:
            info = gemmi.find_tabulated_residue(r.name)
            if info is None or not info.is_amino_acid():
                continue
            for a in r:
                if a.element.name != "H":
                    pts.append([a.pos.x, a.pos.y, a.pos.z]); els.append(a.element.name.upper())
    return np.asarray(pts), els


def protein_field_min(mol, prot_xyz, prot_el, n_mcs, maxIts=1000):
    m = Chem.Mol(mol)
    try:
        Chem.SanitizeMol(m)
    except Exception:
        return None, "sanitize_fail", np.nan
    mh = Chem.AddHs(m, addCoords=True)
    props = AllChem.MMFFGetMoleculeProperties(mh)
    if props is None:
        return None, "mmff_params_fail", np.nan
    ff = AllChem.MMFFGetMoleculeForceField(mh, props)
    before = np.array(mh.GetConformer().GetPositions())
    heavy = [a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum() > 1]
    if len(prot_xyz) == 0:
        return None, "no_protein", np.nan
    tree = cKDTree(prot_xyz)

    for i in heavy[: int(n_mcs)]:          # transferred core held in place
        ff.MMFFAddPositionConstraint(int(i), MCS_SLACK, K_POS)

    npair = 0
    for li in heavy:
        el_l = mh.GetAtomWithIdx(li).GetSymbol().upper()
        for pj in tree.query_ball_point(before[li], CUT):
            px, py, pz = prot_xyz[pj]
            ep = ff.AddExtraPoint(float(px), float(py), float(pz), True) - 1   # 1-based
            tgt_d = FRAC * (VDW.get(el_l, 1.7) + VDW.get(prot_el[pj], 1.7))
            ff.AddDistanceConstraint(int(li), int(ep), float(tgt_d), 999.0, K_REP)
            npair += 1
    ff.Initialize()
    ff.Minimize(maxIts=maxIts)
    after = np.array(mh.GetConformer().GetPositions())
    disp = float(np.sqrt(((after[heavy] - before[heavy]) ** 2).sum(1).mean()))
    return Chem.RemoveHs(mh), f"ok(pairs={npair})", disp


def run_pair(rec):
    tag = rec["target"]
    out = dict(target=tag, template=rec["template"], BiSyRMSD=np.nan)
    tgt = dict(pdb=rec["tgt_pdb"], comp=rec["tgt_comp"], smiles=rec["tgt_smiles"])
    tmpl = dict(pdb=rec["tmpl_pdb"], comp=rec["tmpl_comp"], smiles=rec["tmpl_smiles"])
    try:
        res, err = e1b.transfer(tgt, tmpl)
        if res is None:
            out["status"] = f"transfer_fail:{err}"; return out
        mol, xyz, n_mcs, core_rms, n_clash = res
        st_t = e1b.load(tgt["pdb"])
        prot_xyz, prot_el = protein_heavy(st_t)

        m = Chem.Mol(mol)
        conf = Chem.Conformer(m.GetNumAtoms())
        for i in range(m.GetNumAtoms()):
            conf.SetAtomPosition(i, [float(v) for v in xyz[i]])
        m.RemoveAllConformers(); m.AddConformer(conf, assignId=True)

        mini, mstat, disp = protein_field_min(m, prot_xyz, prot_el, n_mcs)
        out.update(min_status=mstat, disp=disp, n_mcs=n_mcs)
        if mini is None:
            out["status"] = mstat; return out

        pred = OUT / "pred" / f"{tag}.pdb"
        ref = OUT / "ref" / f"{tag}.pdb"
        e1b.write_complex(st_t, np.array(mini.GetConformer().GetPositions()), mini, pred)
        if not ref.exists():
            nx = e1b.ligand_conf(st_t, tgt["comp"])
            rm = e1b.ligand_mol_from_structure(st_t, tgt["comp"])
            if nx is None or rm is None or rm.GetNumAtoms() != len(nx):
                out["status"] = "ref_build_fail"; return out
            e1b.write_complex(st_t, nx, rm, ref)
        mt, failed = score_single_structure(str(pred), str(ref), tgt["smiles"])
        out.update(BiSyRMSD=mt["BiSyRMSD"], LDDT_PLI=mt["LDDT-PLI"],
                   pb_failed=bool(failed),
                   status="ok" if not failed else "pb:" + ";".join(failed)[:50])
    except Exception as ex:
        out["status"] = f"ERR:{type(ex).__name__}:{ex}"[:140]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nproc", type=int, default=12)
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()

    hh = pd.read_csv(ROOT / "work/e1c_headtohead.csv")
    smi = pd.read_csv(ROOT / "data/derived/zika_public_cocrystal_ligands.csv") \
            .drop_duplicates("comp").set_index("comp").smiles
    recs = []
    for _, r in hh.iterrows():
        tp, tc = r.target.split("_"); mp, mc = r.template.split("_")
        if tc in smi.index and mc in smi.index:
            recs.append(dict(target=r.target, template=r.template, tgt_pdb=tp, tgt_comp=tc,
                             tmpl_pdb=mp, tmpl_comp=mc, tgt_smiles=smi[tc], tmpl_smiles=smi[mc]))
    if a.limit:
        recs = recs[: a.limit]
    print(f"pairs: {len(recs)}", flush=True)

    from multiprocessing import Pool
    with Pool(a.nproc) as pool:
        rows = pool.map(run_pair, recs)
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "data/derived/e1d_protein_field_min.csv", index=False)

    ok = df[df.BiSyRMSD.notna()].copy()
    if not len(ok):
        print("NOTHING SCORED"); print(df.status.value_counts().to_string()); return
    ok["hit_min"] = (ok.BiSyRMSD < 1.5) & (ok.LDDT_PLI > 0.8) & (~ok.pb_failed.astype(bool))
    j = ok.merge(hh[["target", "hit_tmpl", "hit_prot", "raw_BiSyRMSD"]], on="target", how="left")
    n = len(j)
    print(f"\nscored {len(ok)}/{len(df)}")
    print(f"transfer, no minimisation   : {int(j.hit_tmpl.sum())}/{n}")
    print(f"transfer + protein-field min: {int(j.hit_min.sum())}/{n}")
    print(f"Protenix, same targets      : {int(j.hit_prot.sum())}/{n}")
    fx = int(((~j.hit_tmpl.astype(bool)) & j.hit_min).sum())
    bk = int((j.hit_tmpl.astype(bool) & (~j.hit_min)).sum())
    print(f"vs plain transfer: fixes {fx}, breaks {bk}")
    print(f"beats Protenix on: {int((j.hit_min & ~j.hit_prot.astype(bool)).sum())} targets")
    print(f"median heavy-atom displacement: {j.disp.median():.3f} A")
    if "status" in df: print("\nstatus:\n" + df.status.value_counts().head(8).to_string())


if __name__ == "__main__":
    main()
