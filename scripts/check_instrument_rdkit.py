"""Validate the RDKit/PoseBusters half of the instrument against archived labels.

The project's OST 2.12 environment is not present on this machine, so the geometry
metrics (BiSyRMSD, lDDT-PLI) can only be reused from the archived per-sample scores.
Before trusting any experiment built on those archives, the *locally recomputable*
half of the success definition - PoseBusters on the serialized file and the CIP
stereo check - must still reproduce the labels recorded on 2026-12-14.

Compares, for all 114 LOO targets' shipped poses:
    pb            strategy_loo114_baseline_2026-12-14.csv
    stereo_issue  same file

Exit 2 on any mismatch: downstream work is not interpretable if this drifts.
"""
from __future__ import annotations

import csv
import sys
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import loo_common as common  # noqa: E402
import stereocheck  # noqa: E402
from select_poses import posebusters_pass  # noqa: E402
from verify_submission import pose_in_ref_order  # noqa: E402

BASELINE = ROOT / "data/derived/strategy_loo114_baseline_2026-12-14.csv"


def stereo(path, smiles):
    pose = pose_in_ref_order(path, smiles)
    if pose is None:
        return "mapping_failed"
    return "|".join(stereocheck.verify(pose, smiles)[1])


def one(t):
    return dict(target=t["target"],
                pb=int(posebusters_pass(t["pose"], t["smiles"])),
                stereo_issue=stereo(t["pose"], t["smiles"]))


def main(nproc: int = 8) -> int:
    targets = common.targets()
    if len(targets) != 114:
        sys.exit(f"expected 114 LOO targets, found {len(targets)}")
    with BASELINE.open(newline="") as fh:
        expected = {r["target"]: r for r in csv.DictReader(fh)}

    with Pool(nproc) as pool:
        rows = pool.map(one, targets)

    bad = []
    for r in rows:
        e = expected[r["target"]]
        if str(r["pb"]) != e["pb"] or r["stereo_issue"] != e["stereo_issue"]:
            bad.append((r["target"], e["pb"], r["pb"], e["stereo_issue"], r["stereo_issue"]))

    pb_n = sum(r["pb"] for r in rows)
    clean = sum(1 for r in rows if r["pb"] and not r["stereo_issue"])
    print(f"targets                 {len(rows)}")
    print(f"PoseBusters passes      {pb_n}        (archived {sum(int(e['pb']) for e in expected.values())})")
    print(f"PB + stereo clean       {clean}        (archived {sum(int(e['valid']) for e in expected.values())})")
    if bad:
        print(f"\nMISMATCHES {len(bad)}")
        for t, pe, pa, se, sa in bad[:20]:
            print(f"  {t}: pb {pe}->{pa}  stereo {se!r}->{sa!r}")
        return 2
    print("\nAll 114 PoseBusters and stereo labels reproduce the 2026-12-14 archive.")
    return 0


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    raise SystemExit(main(n))
