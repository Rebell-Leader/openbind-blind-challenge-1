#!/usr/bin/env python3
"""Tier 1a - rescore the shipped Protenix poses on LOO-114 under this OST build.

Why this exists: every later comparison is paired against "the Protenix baseline", and
that baseline (84/114) was measured in November on OST 2.12.0. Before anything is allowed
to claim an improvement it has to be measured against a baseline produced by the SAME
scorer in the SAME environment, or the difference being tested is partly a scorer change.

Writes data/derived/loo114_baseline_ost.csv and prints the hit count. If that count is not
84, STOP: the instrument disagrees with the recorded baseline and nothing downstream is
interpretable until that is explained.

Usage:  conda activate <ost-env> && python3 scripts/tier1a_loo_baseline.py [--nproc 8]
"""
from __future__ import annotations
import argparse, csv, sys
from pathlib import Path
import loo_common as C

EXPECTED_HITS = 84


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--nproc", type=int, default=8)
    ap.add_argument("--out", default="data/derived/loo114_baseline_ost.csv")
    a = ap.parse_args()

    print(f"OpenStructure {C.check_ost()}")
    tg = C.targets()
    print(f"scoring {len(tg)} targets")

    jobs = [(t["target"], t["pose"], t["ref"], t["smiles"]) for t in tg]
    scored = C.score_many(jobs, a.nproc)

    out = Path(C.ROOT) / a.out
    out.parent.mkdir(parents=True, exist_ok=True)
    hits, errs = 0, 0
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, ["target", "comp", "BiSyRMSD", "LDDT-PLI", "LDDT-LP", "hit", "err"])
        w.writeheader()
        for t in tg:
            r = scored.get(t["target"], {})
            h = C.is_hit(r)
            hits += h
            errs += bool(r.get("err"))
            w.writerow(dict(target=t["target"], comp=t["comp"],
                            BiSyRMSD=r.get("BiSyRMSD"), **{"LDDT-PLI": r.get("LDDT-PLI")},
                            **{"LDDT-LP": r.get("LDDT-LP")}, hit=int(h), err=r.get("err", "")))

    print(f"\nbaseline: {hits}/{len(tg)} hits   ({hits/len(tg)*100:.1f}%)   scoring errors: {errs}")
    print(f"written: {out.relative_to(C.ROOT)}")
    if hits != EXPECTED_HITS:
        print(f"\n*** STOP: expected {EXPECTED_HITS}/114, measured {hits}. The instrument does not "
              f"reproduce the recorded baseline. Do not run Tier 1b until this is explained. ***")
        sys.exit(2)
    print("\nBaseline reproduces 84/114. Tier 1b is safe to run.")


if __name__ == "__main__":
    main()
