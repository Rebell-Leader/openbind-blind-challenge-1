"""Per-compound ensemble spread of the Protenix samples.

For each compound: superpose every sample's CA atoms onto a common reference, apply the
transform to its ligand, and compute the mean pairwise symmetry-corrected ligand RMSD.
A tight ensemble means the model is confident in one pose; a diffuse or multi-modal one
means the medoid is being picked out of disagreement, and those are the compounds worth
spending extra generation on.
"""
import itertools, sys
from pathlib import Path
import numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, "scripts")
from select_poses import cif_to_pdb, ca_and_ligand, kabsch
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign
RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parent.parent
TMP = ROOT / "work" / "_spread_tmp"; TMP.mkdir(parents=True, exist_ok=True)


def job(args):
    cid, cifs = args
    d = TMP / cid; d.mkdir(exist_ok=True)
    paths = []
    for k, c in enumerate(sorted(cifs)):
        p = d / f"s{k:03d}.pdb"
        if not p.exists():
            if cif_to_pdb(Path(c), p) is None:
                continue
        paths.append(str(p))
    if len(paths) < 3:
        return dict(id=cid, n=len(paths))
    geom = {p: ca_and_ligand(p) for p in paths}
    ref_ca, _ = geom[paths[0]]
    mols = {}
    for p in paths:
        ca, lig = geom[p]
        n = min(len(ca), len(ref_ca))
        if n == 0 or len(lig) == 0:
            continue
        cm, rm = ca[:n].mean(0), ref_ca[:n].mean(0)
        R = kabsch(ca[:n] - cm, ref_ca[:n] - rm)
        aligned = (lig - cm) @ R.T + rm
        m = Chem.MolFromPDBFile(p, removeHs=True, sanitize=False)
        lm = Chem.SplitMolByPDBResidues(m).get("LIG") if m else None
        if lm is None or lm.GetConformer().GetNumAtoms() != len(aligned):
            continue
        conf = lm.GetConformer()
        for i, xyz in enumerate(aligned):
            conf.SetAtomPosition(i, xyz.tolist())
        mols[p] = lm
    keys = list(mols)
    if len(keys) < 3:
        return dict(id=cid, n=len(keys))
    vals = []
    for i, j in itertools.combinations(range(len(keys)), 2):
        try:
            vals.append(float(rdMolAlign.CalcRMS(mols[keys[i]], mols[keys[j]])))
        except Exception:
            pass
    if not vals:
        return dict(id=cid, n=len(keys))
    v = np.array(vals)
    return dict(id=cid, n=len(keys), mean_pair_rmsd=float(v.mean()),
                median_pair_rmsd=float(np.median(v)), p90_pair_rmsd=float(np.percentile(v, 90)),
                frac_pairs_gt2=float((v > 2.0).mean()))


if __name__ == "__main__":
    root = ROOT / "work" / "pred_400"
    groups = {}
    for cif in root.rglob("*_sample_*.cif"):
        groups.setdefault(cif.parts[len(root.parts)], []).append(str(cif))
    jobs = sorted(groups.items())
    with Pool(14) as pool:
        rows = pool.map(job, jobs)
    df = pd.DataFrame(rows)
    pr = pd.read_csv(ROOT / "data/derived/extended_templates_400.csv")[["Molecule_Name", "HAC", "ext_tmpl"]]
    df = df.merge(pr, left_on="id", right_on="Molecule_Name", how="left").drop(columns="Molecule_Name")
    df["frag"] = df.HAC <= 17
    df["template_less"] = df.ext_tmpl < 0.5
    df.to_csv(ROOT / "data/derived/ensemble_spread_400.csv", index=False)
    ok = df[df.mean_pair_rmsd.notna()]
    print(f"compounds with spread computed: {len(ok)}/400")
    print(f"median mean-pairwise ligand RMSD: {ok.mean_pair_rmsd.median():.2f} A")
    for t in (1, 2, 3, 5):
        print(f"  compounds with mean pairwise RMSD > {t} A: {(ok.mean_pair_rmsd > t).sum()}")
    print("\nspread by subset:")
    print(ok.groupby(["template_less", "frag"]).agg(
        n=("mean_pair_rmsd", "size"), median_spread=("mean_pair_rmsd", "median"),
        diffuse_gt2=("mean_pair_rmsd", lambda s: int((s > 2).sum()))).to_string())
