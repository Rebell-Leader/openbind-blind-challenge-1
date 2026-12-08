"""Assemble DiffDock ligand poses into complexes and score them.

DiffDock writes ligand-only SDFs ranked by its confidence head. The receptor used
here is the Protenix-predicted protein for that compound, so a DiffDock ligand is a
drop-in replacement for the Protenix ligand and the comparison isolates placement.

Reports three things per compound:
  rank1  - what we would actually ship (DiffDock's own top pick)
  best   - the best of its samples (an oracle: upper bound on any reranking)
  conf   - rank1 confidence, to see whether it separates right from wrong
"""
import sys, re
from pathlib import Path
import numpy as np, pandas as pd, gemmi
from multiprocessing import Pool
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from score_local import score_single_structure

DD = ROOT / "work" / "dd_bench"
REC = ROOT / "work" / "diffdock_in"
OUT = ROOT / "work" / "dd_complex"; OUT.mkdir(parents=True, exist_ok=True)


def build(cid, sdf, tag):
    mol = Chem.MolFromMolFile(str(sdf), sanitize=False, removeHs=True)
    if mol is None or mol.GetNumConformers() == 0:
        return None
    st = gemmi.read_structure(str(REC / f"{cid}_rec.pdb")); st.setup_entities()
    ch = gemmi.Chain("L"); res = gemmi.Residue()
    res.name = "LIG"; res.seqid = gemmi.SeqId(9999, " "); res.het_flag = "H"
    conf = mol.GetConformer()
    for i, a in enumerate(mol.GetAtoms()):
        if a.GetAtomicNum() <= 1:
            continue
        p = conf.GetAtomPosition(i)
        at = gemmi.Atom(); at.name = (a.GetSymbol() + str(i + 1))[:4]
        at.element = gemmi.Element(a.GetSymbol()); at.occ = 1.0; at.b_iso = 20.0
        at.pos = gemmi.Position(p.x, p.y, p.z); res.add_atom(at)
    if not len(res):
        return None
    ch.add_residue(res); st[0].add_chain(ch); st.setup_entities()
    out = OUT / f"{cid}_{tag}.pdb"; st.write_pdb(str(out))
    return out


def job(args):
    cid, smiles, ref = args
    d = DD / cid
    if not d.is_dir():
        return dict(id=cid, status="no_output")
    samples = sorted(d.glob("rank*_confidence*.sdf"),
                     key=lambda p: int(re.search(r"rank(\d+)", p.name).group(1)))
    if not samples:
        return dict(id=cid, status="no_samples")
    conf1 = float(re.search(r"confidence(-?\d+(?:\.\d+)?)", samples[0].name).group(1))
    rows = []
    for k, s in enumerate(samples):
        p = build(cid, s, f"r{k+1}")
        if p is None:
            continue
        m, failed = score_single_structure(str(p), str(ref), smiles)
        rows.append((k + 1, m["BiSyRMSD"], m["LDDT-PLI"], len(failed) == 0))
    if not rows:
        return dict(id=cid, status="build_fail")
    r1 = rows[0]
    best = min(rows, key=lambda r: r[1])
    ok = lambda r: bool(r[1] < 1.5 and r[2] > 0.8 and r[3])
    return dict(id=cid, status="ok", n_samples=len(rows), conf_rank1=conf1,
                dd_rank1_rmsd=r1[1], dd_rank1_ok=int(ok(r1)),
                dd_best_rmsd=best[1], dd_best_ok=int(ok(best)), dd_best_rank=best[0])


if __name__ == "__main__":
    b = pd.read_csv(ROOT / "data/benchmark/benchmark.csv")
    jobs = [(r.id, r.smiles, str(ROOT / r.ref)) for _, r in b.iterrows()]
    with Pool(10) as pool:
        rows = pool.map(job, jobs)
    dd = pd.DataFrame(rows)
    p = pd.read_csv(ROOT / "work/scores_bench_protenix.csv").rename(columns={"Molecule Name": "id"})
    m = dd.merge(b[["id", "site2", "nat"]], on="id").merge(
        p[["id", "BiSyRMSD", "success"]].rename(columns={"BiSyRMSD": "prot_rmsd", "success": "prot_ok"}), on="id")
    m.to_csv(ROOT / "work/diffdock_vs_protenix.csv", index=False)
    g = m[m.status == "ok"]
    print(f"scored {len(g)}/{len(m)}")
    print(f"  Protenix          : {int(g.prot_ok.sum())}/{len(g)}")
    print(f"  DiffDock rank1    : {int(g.dd_rank1_ok.sum())}/{len(g)}")
    print(f"  DiffDock best-of-N: {int(g.dd_best_ok.sum())}/{len(g)}  (oracle upper bound)")
    print("\nby corrected site:")
    print(g.groupby("site2").agg(n=("id", "size"), protenix=("prot_ok", "sum"),
                                 dd_rank1=("dd_rank1_ok", "sum"), dd_best=("dd_best_ok", "sum"),
                                 dd_rank1_med=("dd_rank1_rmsd", "median")).to_string())
    un = int(((g.prot_ok == 1) | (g.dd_rank1_ok == 1)).sum())
    print(f"\nunion Protenix OR DiffDock-rank1: {un}/{len(g)}   "
          f"DiffDock-only wins: {int(((g.dd_rank1_ok==1)&(g.prot_ok==0)).sum())}")
    rem = g[g.site2 == "remote"]
    if len(rem):
        print(f"\nsecondary-site subset (n={len(rem)}): Protenix {int(rem.prot_ok.sum())}, "
              f"DiffDock rank1 {int(rem.dd_rank1_ok.sum())}, DiffDock best {int(rem.dd_best_ok.sum())}, "
              f"median rank1 BiSyRMSD {rem.dd_rank1_rmsd.median():.2f}")
