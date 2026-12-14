"""Shared harness for the LOO-114 instrument.

The 114 leave-one-out targets are the only paired instrument this project has that is
keyed to the pre-committed decision rule (replace the standing submission only on exact
McNemar p < 0.05 against the 84/114 Protenix baseline). Everything that wants to change
the submission is measured here first.

Inputs already on disk:
  work/sel_e1c/<target>.pdb        Protenix medoid pose, as shipped (protein + LIG)
  work/e1d/ref/<target>.pdb        crystal reference for the same target
  data/derived/zika_public_cocrystal_ligands.csv   comp -> SMILES

Target ids are <PDB>_<COMP>.  Requires OpenStructure 2.12.0 on the path: activate the
conda environment that carries it before running anything that imports score().
"""
from __future__ import annotations
import csv, sys, warnings
from pathlib import Path
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

POSE_DIR = ROOT / "work" / "sel_e1c"
REF_DIR  = ROOT / "work" / "e1d" / "ref"
LIG_CSV  = ROOT / "data" / "derived" / "zika_public_cocrystal_ligands.csv"

SUCCESS_BISYRMSD, SUCCESS_LDDTPLI = 1.5, 0.8


def check_ost() -> str:
    """Fail loudly and early rather than silently scoring everything as NaN."""
    try:
        import ost
    except ImportError:
        sys.exit("OpenStructure not importable. Activate the conda env with OST 2.12.0 first.")
    v = getattr(ost, "__version__", "unknown")
    if not str(v).startswith("2.12"):
        print(f"WARNING: OST {v}, not 2.12.0 — the 84/114 baseline was measured on 2.12.0", file=sys.stderr)
    return str(v)


def smiles_map() -> dict[str, str]:
    out = {}
    with open(LIG_CSV) as fh:
        for r in csv.DictReader(fh):
            comp = (r.get("comp") or "").strip()
            smi = (r.get("smiles") or "").strip()
            if comp and smi:
                out[comp] = smi
    return out


def targets() -> list[dict]:
    """Every target that has both a shipped pose and a reference on disk."""
    smi = smiles_map()
    out, missing = [], []
    for p in sorted(POSE_DIR.glob("*.pdb")):
        t = p.stem
        ref = REF_DIR / f"{t}.pdb"
        comp = t.split("_", 1)[1] if "_" in t else t
        if not ref.exists() or comp not in smi:
            missing.append(t)
            continue
        out.append(dict(target=t, comp=comp, pose=str(p), ref=str(ref), smiles=smi[comp]))
    if missing:
        print(f"skipped {len(missing)} target(s) with no reference or no SMILES: "
              f"{', '.join(missing[:6])}{'...' if len(missing) > 6 else ''}", file=sys.stderr)
    return out


def is_hit(row: dict) -> bool:
    b, l = row.get("BiSyRMSD"), row.get("LDDT-PLI")
    try:
        return (b == b) and (l == l) and b < SUCCESS_BISYRMSD and l > SUCCESS_LDDTPLI
    except TypeError:
        return False


def mcnemar_exact(base_hits: dict[str, bool], new_hits: dict[str, bool]):
    """Two-sided exact (binomial) McNemar over the targets present in both."""
    from math import comb
    shared = sorted(set(base_hits) & set(new_hits))
    fixes = sum(1 for t in shared if new_hits[t] and not base_hits[t])
    breaks = sum(1 for t in shared if base_hits[t] and not new_hits[t])
    n = fixes + breaks
    if n == 0:
        return fixes, breaks, 1.0, len(shared)
    k = min(fixes, breaks)
    tail = sum(comb(n, i) for i in range(0, k + 1)) / (2 ** n)
    return fixes, breaks, min(1.0, 2 * tail), len(shared)


def score_many(jobs, nproc: int = 8):
    """jobs: list of (id, model_pdb, ref_pdb, smiles). Returns {id: scorerow}."""
    from multiprocessing import Pool
    import ostscore
    with Pool(nproc) as pool:
        rows = pool.map(ostscore.job, jobs)
    return {r["id"]: r for r in rows}
