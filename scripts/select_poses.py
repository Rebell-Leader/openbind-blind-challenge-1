"""Select one pose per compound from a Protenix sample ensemble and write PDBs.

Method (as measured in the prior campaign):
  1. Keep only samples that already PASS PoseBusters — never repair geometry,
     because repair costs BiSyRMSD without improving the pass rate.
  2. Superpose every kept sample's CA atoms onto a common reference, apply that
     transform to the ligand, and take the sample whose ligand is closest on
     average to all the others (the ensemble medoid / mode).
  3. Write the chosen sample verbatim as {id}.pdb with ligand residue LIG.

Comparing ligand coordinates WITHOUT superposing the protein first measures the
global frame, not the pose - diffusion samples each come out in their own frame.

Usage:
  python scripts/select_poses.py PRED_ROOT OUT_DIR [--smiles-csv FILE]
         [--id-col Molecule_Name] [--smiles-col SMILES] [--nproc 8]
"""
from __future__ import annotations
import argparse, itertools, os, re, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd


def cif_to_pdb(src: Path, dst: Path, lig_names=("LIG", "LIG1", "UNL")) -> Path | None:
    """Write a PDB with the ligand residue renamed to LIG, chains single-letter."""
    import gemmi
    st = gemmi.read_structure(str(src))
    st.setup_entities(); st.remove_alternative_conformations()
    st.remove_waters(); st.remove_hydrogens()
    out = gemmi.Structure(); out.add_model(gemmi.Model("1")); out.spacegroup_hm = "P 1"
    letters = iter("ABCDEFGHIJKLMNOPQRSTUVWXYZ")
    found = False
    for ch in st[0]:
        nc = gemmi.Chain(next(letters))
        for res in ch:
            info = gemmi.find_tabulated_residue(res.name)
            is_aa = info is not None and info.is_amino_acid()
            if is_aa:
                nc.add_residue(res)
            elif res.name in lig_names or (not is_aa and res.het_flag == "H"):
                nres = gemmi.Residue(); nres.name = "LIG"
                nres.seqid = gemmi.SeqId(9999, " "); nres.het_flag = "H"
                for a in res: nres.add_atom(a)
                nc.add_residue(nres); found = True
        if len(nc): out[0].add_chain(nc)
    if not found:
        return None
    out.setup_entities()
    out.write_pdb(str(dst))
    return dst


def ca_and_ligand(path: str):
    import gemmi
    st = gemmi.read_structure(path); st.remove_hydrogens()
    ca, lig = [], []
    for chain in st[0]:
        for res in chain:
            for atom in res:
                if res.name == "LIG":
                    lig.append([atom.pos.x, atom.pos.y, atom.pos.z])
                elif atom.name == "CA":
                    ca.append([atom.pos.x, atom.pos.y, atom.pos.z])
    return np.array(ca), np.array(lig)


def kabsch(P, Q):
    U, _, Vt = np.linalg.svd(P.T @ Q)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T


def posebusters_pass(pdb_path: str, smiles: str | None) -> bool:
    from posebusters import PoseBusters
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromPDBFile(pdb_path, removeHs=False, sanitize=False)
    if mol is None:
        return False
    frags = Chem.SplitMolByPDBResidues(mol)
    lig = frags.pop("LIG", None)
    if lig is None:
        return False
    prot = None
    for f in frags.values():
        prot = f if prot is None else Chem.CombineMols(prot, f)
    tmpl = None
    if smiles:
        tmpl = Chem.MolFromSmiles(smiles)
        if tmpl is not None:
            try:
                lig = AllChem.AssignBondOrdersFromTemplate(tmpl, lig)
            except Exception:
                tmpl = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = PoseBusters(config="dock").bust(mol_pred=lig, mol_true=tmpl, mol_cond=prot)
    bool_cols = [c for c in res.columns if res[c].dtype == bool]
    return bool(res[bool_cols].iloc[0].all())


def medoid(paths: list[str]) -> str | None:
    """Path of the medoid sample, compared after protein superposition."""
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign
    if len(paths) == 1:
        return paths[0]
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
    if not keys:
        return paths[0]
    if len(keys) == 1:
        return keys[0]
    D = np.full((len(keys), len(keys)), np.nan)
    for i, j in itertools.combinations(range(len(keys)), 2):
        try:
            v = float(rdMolAlign.CalcRMS(mols[keys[i]], mols[keys[j]]))
        except Exception:
            v = np.nan
        D[i, j] = D[j, i] = v
    np.fill_diagonal(D, 0.0)
    mean_d = np.nanmean(D, axis=1)
    if np.all(np.isnan(mean_d)):
        return keys[0]
    return keys[int(np.nanargmin(mean_d))]


def _one(args):
    cid, cifs, smiles, tmpdir, outdir = args
    tmp = Path(tmpdir) / cid; tmp.mkdir(parents=True, exist_ok=True)
    converted = []
    for k, c in enumerate(cifs):
        d = cif_to_pdb(Path(c), tmp / f"s{k:03d}.pdb")
        if d is not None:
            converted.append(str(d))
    if not converted:
        return dict(id=cid, n_samples=0, n_pass=0, chosen="", status="no-convertible-sample")
    passing = [p for p in converted if posebusters_pass(p, smiles)]
    pool = passing if passing else converted
    pick = medoid(pool)
    import shutil
    shutil.copy(pick, Path(outdir) / f"{cid}.pdb")
    return dict(id=cid, n_samples=len(converted), n_pass=len(passing),
                chosen=Path(pick).name,
                status="ok" if passing else "no-sample-passes-posebusters")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pred_root"); ap.add_argument("out_dir")
    ap.add_argument("--smiles-csv", default=None)
    ap.add_argument("--id-col", default="Molecule_Name")
    ap.add_argument("--smiles-col", default="SMILES")
    ap.add_argument("--nproc", type=int, default=max(1, (os.cpu_count() or 4) // 2))
    ap.add_argument("--tmp", default="work/_select_tmp")
    a = ap.parse_args()

    root = Path(a.pred_root); out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    Path(a.tmp).mkdir(parents=True, exist_ok=True)

    smiles = {}
    if a.smiles_csv:
        df = pd.read_csv(a.smiles_csv)
        smiles = dict(zip(df[a.id_col].astype(str), df[a.smiles_col].astype(str)))

    # Protenix writes <root>/<name>/seed_<s>/predictions/<name>_..._sample_<k>.cif
    groups: dict[str, list[str]] = {}
    for cif in root.rglob("*.cif"):
        # Protenix writes <name>/seed_<s>/predictions/<name>_sample_<k>.cif;
        # OpenFold3 writes <name>/seed_<s>/<name>_seed_<s>_sample_<k>_model.cif.
        if "predictions" not in cif.parts and not cif.name.endswith("_model.cif"):
            continue
        cid = None
        for part in cif.parts:
            if part in smiles:
                cid = part; break
        if cid is None:
            m = re.match(r"([A-Za-z0-9_]+?)_seed", cif.name)
        if cid is None and m is None:
            for part in cif.parts[len(root.parts):]:
                if part in smiles:
                    cid = part; break
            cid = m.group(1) if m else cif.parts[len(root.parts)] if len(cif.parts) > len(root.parts) else cif.stem
        groups.setdefault(cid, []).append(str(cif))

    jobs = [(cid, sorted(c), smiles.get(cid), a.tmp, str(out)) for cid, c in sorted(groups.items())]
    print(f"compounds found: {len(jobs)}  samples total: {sum(len(j[1]) for j in jobs)}")
    from multiprocessing import Pool
    with Pool(a.nproc) as pool:
        rows = pool.map(_one, jobs)
    rep = pd.DataFrame(rows)
    rep_path = out.parent / f"{out.name}_selection_report.csv"
    rep.to_csv(rep_path, index=False)
    print(f"wrote {len(list(out.glob('*.pdb')))} PDBs -> {out}")
    print(f"selection report -> {rep_path}")
    print(rep.status.value_counts().to_dict())
    if len(rep):
        print(f"median samples/compound {rep.n_samples.median():.0f}, median PoseBusters-passing {rep.n_pass.median():.0f}")


if __name__ == "__main__":
    main()
