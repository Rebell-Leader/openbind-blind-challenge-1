"""Rescore every Protenix sample with smina (AutoDock Vina function).

Protenix confidence and the analogue-template prior both failed to find the
correct-but-minority pose inside an ensemble. A physics score is the one
remaining signal that is independent of the generator.

Each sample is scored in its OWN predicted receptor conformation, which is the
complex as we would ship it.
"""
import sys, glob, re, subprocess, tempfile, os, argparse
sys.path.insert(0, 'scripts')
import pandas as pd, numpy as np, gemmi
from pathlib import Path
from multiprocessing import Pool
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")

ap = argparse.ArgumentParser()
ap.add_argument('--samples', required=True)   # per-sample csv with target,cif
ap.add_argument('--out', required=True)
ap.add_argument('--nproc', type=int, default=12)
A = ap.parse_args()

LIG = pd.read_csv('data/derived/zika_public_cocrystal_ligands.csv').drop_duplicates('comp').set_index('comp').smiles

def split(cif, tmpd, smiles):
    st = gemmi.read_structure(cif); st.setup_entities()
    st.remove_alternative_conformations(); st.remove_waters(); st.remove_hydrogens()
    rec = gemmi.Structure(); rec.add_model(gemmi.Model("1")); rec.spacegroup_hm = "P 1"
    ligatoms = []
    for ch in st[0]:
        nc = gemmi.Chain(ch.name); keep = False
        for res in ch:
            info = gemmi.find_tabulated_residue(res.name)
            if info is not None and info.is_amino_acid():
                nc.add_residue(res); keep = True
            else:
                for a in res:
                    if a.element.atomic_number > 1:
                        ligatoms.append((a.element.name, a.pos.x, a.pos.y, a.pos.z))
        if keep: rec[0].add_chain(nc)
    if not ligatoms or not len(rec[0]): return None, None
    rp = os.path.join(tmpd, "rec.pdb"); rec.write_pdb(rp)
    # Ligand: proximity bonding from coordinates, then bond ORDERS from the
    # reference SMILES. Building atom-by-atom leaves the molecule disconnected,
    # which silently turns every Vina term into noise.
    lines = ["HETATM%5d %-4s LIG L9999    %8.3f%8.3f%8.3f  1.00 20.00          %2s"
             % (i + 1, (el.capitalize() + str(i + 1))[:4], x, y, z, el.capitalize())
             for i, (el, x, y, z) in enumerate(ligatoms)]
    m = Chem.MolFromPDBBlock("\n".join(lines) + "\nEND\n", sanitize=False,
                             removeHs=False, proximityBonding=True)
    if m is None: return None, None
    Chem.FastFindRings(m)
    ref = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else None
    if ref is not None:
        try:
            m = AllChem.AssignBondOrdersFromTemplate(ref, m)
        except Exception:
            pass
    try:
        Chem.SanitizeMol(m)
        m = Chem.AddHs(m, addCoords=True)
    except Exception:
        pass
    if len(Chem.GetMolFrags(m)) > 1:      # still disconnected -> unusable
        return None, None
    lp = os.path.join(tmpd, "lig.sdf")
    w = Chem.SDWriter(lp); w.write(m); w.close()
    return rp, lp

def job(args):
    tgt, cif = args
    smi = LIG.get(tgt.split('_')[1])
    with tempfile.TemporaryDirectory() as td:
        try:
            rp, lp = split(cif, td, smi)
        except Exception:
            return dict(cif=cif, smina=np.nan)
        if rp is None: return dict(cif=cif, smina=np.nan)
        try:
            r = subprocess.run(["smina", "--score_only", "-r", rp, "-l", lp],
                               capture_output=True, text=True, timeout=180)
        except Exception:
            return dict(cif=cif, smina=np.nan)
        aff = np.nan
        for ln in r.stdout.splitlines():
            if ln.startswith("Affinity:"):
                aff = float(ln.split()[1]); break
    return dict(cif=cif, smina=aff)

if __name__ == "__main__":
    d = pd.read_csv(A.samples)
    jobs = list(zip(d.target, d.cif))
    print(f"{len(jobs)} samples", flush=True)
    with Pool(A.nproc) as pool:
        rows = pool.map(job, jobs)
    s = pd.DataFrame(rows)
    out = d.merge(s, on='cif', how='left')
    out.to_csv(A.out, index=False)
    print("scored %d, nan %d -> %s" % (out.smina.notna().sum(), out.smina.isna().sum(), A.out))
