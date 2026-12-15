"""Reconcile LOO-114 and audit the six existing Tier 1b arms on public data only.

Run in the project's OST 2.12 environment. The historical endpoint includes
PoseBusters. The current proxy also checks the serialized stereochemistry.
The clean subgroup isolates accuracy changes from repairs of invalid inputs.
No blind predictions, public files or submissions are modified.
"""
import argparse
import csv
from multiprocessing import Pool
from pathlib import Path
from tempfile import TemporaryDirectory

import loo_common as common
import ostscore
import stereocheck
import tier1b_refine_protenix as tier1b
from select_poses import posebusters_pass
from verify_submission import pose_in_ref_order


ROOT = common.ROOT
OUT = ROOT / "data/derived"


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(name, rows):
    with (OUT / f"strategy_{name}_2026-12-14.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def stereo(path, smiles):
    pose = pose_in_ref_order(path, smiles)
    if pose is None:
        return "mapping_failed"
    return "|".join(stereocheck.verify(pose, smiles)[1])


def measure(t, path, pb, issues):
    raw = ostscore.job((t["target"], str(path), t["ref"], t["smiles"]))
    if raw["err"] not in ("", "no_assignment"):
        raise ValueError(raw["err"])
    geom = common.is_hit(raw)
    return dict(target=t["target"], rmsd=raw["BiSyRMSD"], pli=raw["LDDT-PLI"],
                err=raw["err"], geometry=int(geom), pb=int(pb), stereo_issue=issues,
                valid=int(pb and not issues), legacy=int(pb and geom),
                current=int(pb and geom and not issues))


def baseline(t):
    p, s = t["pose"], t["smiles"]
    return measure(t, p, posebusters_pass(p, s), stereo(p, s))


def evaluate(job):
    t, base, arm, folder = job
    dst = Path(folder) / (t["target"] + ".pdb")
    status, shift = tier1b.refine_one(t["pose"], t["smiles"], *tier1b.ARMS[arm], dst)
    row = base
    if status == "ok":  # refine_one has already required PoseBusters on the output PDB
        issues = stereo(dst, t["smiles"])
        if issues:
            status = "reject_serialized:" + issues
        else:
            row = measure(t, dst, True, "")
    return dict(**row, arm=arm, status=status, attempted_shift=shift,
                base_valid=base["valid"], base_legacy=base["legacy"],
                base_current=base["current"], base_geometry=base["geometry"])


def summary(arm, pairs, endpoint, label):
    old = {r["target"]: bool(r["base_" + endpoint]) for r in pairs}
    new = {r["target"]: bool(r[endpoint]) for r in pairs}
    fixes, breaks, p, n = common.mcnemar_exact(old, new)
    return dict(arm=arm, endpoint=label, n=n, base=sum(old.values()), hits=sum(new.values()),
                fixes=fixes, breaks=breaks, net=fixes-breaks, p=p,
                accepted=sum(r["status"] == "ok" for r in pairs),
                unscored=sum(bool(r["err"]) for r in pairs))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nproc", type=int, default=8)
    args = parser.parse_args()
    print("OST", common.check_ost())
    targets = common.targets()
    historical = read(OUT / "e1d_coverage_strat.csv")
    known = {r["target"]: r for r in historical}
    if (len(known) != 114 or len(historical) != 114 or len(targets) != 114
            or set(known) != {t["target"] for t in targets}):
        raise ValueError("LOO cohort mismatch")
    arms = [tier1b.PRIMARY] + [k for k in tier1b.ARMS if k != tier1b.PRIMARY]
    with TemporaryDirectory() as folder, Pool(args.nproc) as pool:
        base = pool.map(baseline, targets)
        for key in ["geometry", "pb", "valid", "legacy", "current"]:
            print(key, sum(r[key] for r in base))
        bad = [r["target"] for r in base if
               (bool(r["legacy"]) != (known[r["target"]]["hit_prot"] == "True")
                or bool(r["pb"]) == bool(known[r["target"]]["prot_pb"]))]
        errors = [(r["target"], r["err"]) for r in base if r["err"]]
        if bad or sum(r["legacy"] for r in base) != 84 or errors != [("7I1Y_A1BXP", "no_assignment")]:
            raise ValueError(f"Historical baseline mismatch: {bad}, errors: {errors}")
        common.checked_baseline([dict(target=r["target"], BiSyRMSD=r["rmsd"],
                                    **{"LDDT-PLI": r["pli"]}, pb=r["pb"], err=r["err"],
                                    stereo_issue=r["stereo_issue"], hit=r["legacy"],
                                    current_hit=r["current"]) for r in base], list(known))
        details, results = [], []
        for arm in arms:
            pairs = pool.map(evaluate, [(t, r, arm, folder) for t, r in zip(targets, base)])
            details.extend(pairs)
            for label, key, group in [
                ("historical", "legacy", pairs), ("current_proxy", "current", pairs),
                ("valid_inputs", "current", [r for r in pairs if r["base_valid"]]),
            ]:
                row = summary(arm, group, key, label)
                print(row, flush=True)
                results.append(row)
    save("loo114_pairs", details)
    save("loo114_summary", results)


if __name__ == "__main__":
    main()
