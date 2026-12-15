"""Re-evaluate the *archived* LOO sample pools without new model runs.

Use the archived OST/PoseBusters results, add a CIP check, and replay the
production medoid (not the centroid approximation used in the original HQ test).
An oracle may inspect success labels. The medoid never sees them.
"""
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path
from tempfile import TemporaryDirectory

from endgame_audit import ROOT, OUT, read, save, stereo
import loo_common
from select_poses import cif_to_pdb, medoid, posebusters_pass


def inspect_pool(job):
    t, smiles, tag, rows = job
    with TemporaryDirectory() as tmp:
        passing, eligible = {}, {}
        for r in sorted(rows, key=lambda x: x["cif"]):
            if r["pb_ok"] != "1":
                continue
            src = ROOT / r["cif"]
            path = Path(tmp) / (r["seed"] + "_" + r["sample"] + ".pdb")
            if cif_to_pdb(src, path) is None:
                raise ValueError(f"Conversion failed for {src}")
            # The old scorer returns before checking PB on unassigned samples.
            # They remain misses, but the selector still needs a genuine PB flag.
            if not r["BiSyRMSD"] and not posebusters_pass(str(path), smiles):
                continue
            passing[str(path)] = int(r["ok"])
            if not stereo(path, smiles):
                eligible[str(path)] = int(r["ok"])
        def result(pool):
            return pool[medoid(list(pool))] if pool else 0
        return t, tag, dict(legacy_medoid=result(passing), legacy_hits=sum(passing.values()),
                            valid_samples=len(eligible), valid_hits=sum(eligible.values()),
                            filtered_medoid=result(eligible))


def main():
    base = read(OUT / "strategy_loo114_baseline_2026-12-14.csv")
    targets = {t["target"]: t for t in loo_common.targets()}
    profiles = {r["target"]: r for r in base}
    if len(targets) != 114 or set(profiles) != set(targets):
        raise ValueError("Check baseline cohort")
    jobs = []
    for tag, filename in [("base", "e1c_per_sample"), ("hq", "e1c_hq_all_per_sample")]:
        grouped = defaultdict(list)
        for r in read(OUT / (filename + ".csv")):
            grouped[r["target"]].append(r)
        if set(grouped) != set(targets):
            raise ValueError("Missing or unexpected target")
        for t, rows in grouped.items():
            if len(rows) != 25 or len({(r["seed"], r["sample"]) for r in rows}) != 25:
                raise ValueError(f"Sample mismatch for {t}")
            jobs.append((t, targets[t]["smiles"], tag, rows))
    with Pool(6) as pool:
        for t, tag, scores in pool.imap(inspect_pool, jobs):
            profiles[t].update({tag + "_" + k: v for k, v in scores.items()})

    template = {r["target"]: r for r in read(OUT / "e1d_protein_field_min_joined.csv")}
    for t, r in profiles.items():
        r["template_legacy"] = int(template[t]["hit_min"] == "True")
        r["template_valid"] = int(r["template_legacy"] and not stereo(
            ROOT / "work/e1d/pred" / (t + ".pdb"), targets[t]["smiles"]))
    save("pool", list(profiles.values()))
    for subset in [list(profiles.values()), [r for r in base if int(r["valid"])]]:
        print("Targets", len(subset))
        for c in ["legacy", "current", "base_legacy_medoid", "hq_legacy_medoid",
                  "base_filtered_medoid", "hq_filtered_medoid"]:
            print(c, sum(int(r[c]) for r in subset))
        for stage in ["legacy", "valid"]:
            for sources in [["base"], ["base", "hq"], ["base", "hq", "template"]]:
                any_hit = sum(any(r["template_" + stage] if s == "template" else
                                  r[s + "_" + stage + "_hits"] for s in sources)
                              for r in subset)
                print(stage, "+".join(sources), any_hit)
    print("Medoid replay mismatches", [
        r["target"] for r in base if int(r["legacy"]) != r["base_legacy_medoid"]])


if __name__ == "__main__":
    main()
