"""Reproduce the disjoint post-cutoff check and ensemble spread diagnostic."""
from multiprocessing import Pool
from tempfile import TemporaryDirectory
from pathlib import Path

import ensemble_spread as spread
import loo_common
import ostscore
from select_poses import cif_to_pdb, posebusters_pass
from endgame_audit import ROOT, OUT, read, save, baseline, evaluate, tier1b, summary, stereo


def sample_hit(job):
    t, src, tmp = job
    dst = Path(tmp) / (src.parent.parent.name + "_" + src.stem + ".pdb")
    if cif_to_pdb(src, dst) is None:
        raise ValueError(f"Conversion failed for {src}")
    raw = ostscore.job((t["target"], str(dst), t["ref"], t["smiles"]))
    if raw["err"] not in ("", "no_assignment"):
        raise ValueError(raw["err"])
    hit = (loo_common.is_hit(raw) and not stereo(dst, t["smiles"])
           and posebusters_pass(str(dst), t["smiles"]))
    return t["target"], int(hit), int(bool(raw["err"]))


def later_panel():
    items = read(ROOT / "data/benchmark/benchmark.csv")
    targets = [dict(target=r["id"], pose=str(ROOT / "work/sel_bench" / (r["id"]+".pdb")),
                    ref=str(ROOT / r["ref"]), smiles=r["smiles"]) for r in items]
    seen = {r["target"] for r in read(OUT / "e1d_coverage_strat.csv")}
    with TemporaryDirectory() as folder, Pool(5) as pool:
        base = pool.map(baseline, targets)
        pairs = pool.map(evaluate, [(t, r, tier1b.PRIMARY, folder) for t, r in zip(targets, base)])
        jobs = [(t, path, folder) for t in targets for path in
                (ROOT / "work/pred_bench" / t["target"]).glob("seed_*/predictions/*_sample_*.cif")]
        samples = pool.map(sample_hit, jobs, chunksize=4)
    for row, old, info in zip(pairs, base, items):
        row.update(site=info["site2"], overlap=int(info["id"]+"_"+info["comp"] in seen),
                   base_rmsd=old["rmsd"], base_pli=old["pli"], base_stereo=old["stereo_issue"])
        group = [s for s in samples if s[0] == row["target"]]
        if len(group) != 25:
            raise ValueError(f"Incomplete ensemble for {row['target']}")
        row.update(heavy_atoms=info["nat"], valid_hits=sum(s[1] for s in group),
                   unassigned_samples=sum(s[2] for s in group))
    save("postcutoff", pairs)
    for group in [pairs, [r for r in pairs if not r["overlap"]],
                  [r for r in pairs if not r["overlap"] and r["base_valid"]]]:
        print(summary(tier1b.PRIMARY, group, "current", "current"))


def compare_pools():
    rows = read(OUT / "strategy_postcutoff_2026-12-14.csv")
    items = read(ROOT / "data/benchmark/benchmark.csv")
    targets = [dict(target=r["id"], ref=str(ROOT / r["ref"]), smiles=r["smiles"]) for r in items]
    with TemporaryDirectory() as folder, Pool(6) as pool:
        jobs = [(t, path, folder) for t in targets for path in
                (ROOT / "work/ob0_bench" / t["target"]).glob("seed_*/*_model.cif")]
        samples = pool.map(sample_hit, jobs, chunksize=4)
    for row in rows:
        group = [s for s in samples if s[0] == row["target"]]
        if len(group) != 25:
            raise ValueError(f"Incomplete OpenBind-0 ensemble for {row['target']}")
        row.update(ob0_valid_hits=sum(s[1] for s in group),
                   ob0_unassigned_samples=sum(s[2] for s in group))
    save("postcutoff_pools", rows)


def spread_categories():
    rows = read(OUT / "strategy_pool_2026-12-14.csv")
    cover = {r["target"]: r for r in read(OUT / "e1d_coverage_strat.csv")}
    jobs = [(r["target"], list((ROOT / "work/pred_e1c" / r["target"]).glob(
        "seed_*/predictions/*_sample_*.cif"))) for r in rows]
    with TemporaryDirectory() as folder:
        spread.TMP = Path(folder)
        with Pool(6) as pool:
            results = pool.map(spread.job, jobs)
    out = []
    for r, d in zip(rows, results):
        t = r["target"]
        if d["id"] != t or d["n"] != 25:
            raise ValueError(f"Ensemble mismatch for {t}")
        if not int(r["valid"]):
            label = "invalid"
        elif int(r["current"]):
            label = "success"
        else:
            label = "selectable" if int(r["base_valid_hits"]) else "absent"
        out.append({**d, "sim": cover[t]["sim"], "hac": cover[t]["hac"], "category": label})
    save("spread", out)


if __name__ == "__main__":
    later_panel()
    compare_pools()
    spread_categories()
