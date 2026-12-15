"""Exploratory two-family agreement test on 28 archived public ensembles.

Take the closest eligible cross-family pair at <= 1.2 A. Report both fixed
choices of which member to use. When there is no pair, keep the incumbent.
Do not use reference coordinates or scores to select the pair.
"""
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
from tempfile import TemporaryDirectory

from rdkit import Chem
from rdkit.Chem import rdMolAlign

from endgame_audit import ROOT, OUT, read, save, measure, pose_in_ref_order, stereocheck
from select_poses import ca_and_ligand, cif_to_pdb, kabsch, posebusters_pass


def aligned(path, smiles, anchor):
    with path.open() as stream:
        order = [line[17:26] for line in stream if line.startswith("ATOM") and line[12:16].strip() == "CA"]
    if order != anchor[0]:
        raise ValueError(f"Unmatched protein residues in {path}")
    pose = pose_in_ref_order(path, smiles)
    if pose is None or not stereocheck.verify(pose, smiles)[0]:
        return None
    mol = Chem.RemoveHs(pose)
    conf = mol.GetConformer()
    ca, _ = ca_and_ligand(str(path))
    center, origin = ca.mean(0), anchor[1].mean(0)
    rot = kabsch(ca - center, anchor[1] - origin)
    for i, xyz in enumerate((conf.GetPositions() - center) @ rot.T + origin):
        conf.SetAtomPosition(i, xyz.tolist())
    return mol


def choose(name, smiles, folder):
    incumbent = ROOT / "work/sel_bench" / (name + ".pdb")
    with incumbent.open() as stream:
        order = [line[17:26] for line in stream if line.startswith("ATOM") and line[12:16].strip() == "CA"]
    anchor = order, ca_and_ligand(str(incumbent))[0]
    pools = []
    for label, source, pattern in [("P", "pred_bench", "seed_*/predictions/*_sample_*.cif"),
                                    ("O", "ob0_bench", "seed_*/*_model.cif")]:
        paths = sorted((ROOT / "work" / source / name).glob(pattern))
        if len(paths) != 25:
            raise ValueError(f"Incomplete pool for {name}")
        pool = {}
        for i, src in enumerate(paths):
            dst = Path(folder) / f"{label}_{i:02}.pdb"
            if cif_to_pdb(src, dst) is None:
                raise ValueError(f"Cannot read {src}")
            mol = aligned(dst, smiles, anchor)
            if mol is not None:
                pool[dst] = mol
        pools.append(pool)
    distances = sorted((rdMolAlign.CalcRMS(left, right), p, q)
                       for p, left in pools[0].items() for q, right in pools[1].items())

    @lru_cache(None)
    def valid(p):
        return posebusters_pass(str(p), smiles)

    for d, p, q in distances:
        if d > 1.2:
            break
        if valid(p) and valid(q):
            return d, p, q
    return None


def evaluate(row):
    name = row["id"]
    with TemporaryDirectory() as folder:
        pair = choose(name, row["smiles"], folder)
        if pair is None:
            return name, None
        d, p, q = pair
        t = dict(target=name, ref=str(ROOT / row["ref"]), smiles=row["smiles"])
        hits = [measure(t, path, True, "")["current"] for path in (p, q)]
        return name, (d, p.stem, q.stem, *hits)


if __name__ == "__main__":
    with Pool(6) as pool:
        choices = dict(pool.map(evaluate, read(ROOT / "data/benchmark/benchmark.csv")))
    rows = read(OUT / "strategy_postcutoff_pools_2026-12-14.csv")
    for row in rows:
        pair = choices[row["target"]]
        base = int(row["base_current"])
        d, p, q, ph, qh = pair or ("", "", "", base, base)
        row.update(agreement_rmsd=d, p_index=p, o_index=q, choose_protenix=ph, choose_ob0=qh)
    save("agreement", rows)
    for group in [rows, [r for r in rows if r["overlap"] == "0"]]:
        print(len(group), "targets", sum(bool(r["p_index"]) for r in group), "eligible pairs")
        for k in ("choose_protenix", "choose_ob0"):
            print(k, sum(r[k] for r in group),
                  "changes", [(r["target"], r[k]) for r in group if int(r["base_current"]) != r[k]])
