#!/usr/bin/env python3
"""Tier 2 - can deeper sampling find a correct pose where the medoid fails? (CUDA)

METHODS_REPORT.md section 5 measured per-target correctness as BIMODAL: where the medoid
succeeds ~94% of samples are correct; where it fails, 0% are. If that holds, more sampling
cannot help and every remaining failure needs a different generator or a different mode.
That claim carries a lot of weight in this project's conclusions, so it is worth half a day
of 4080 time to try to falsify it cheaply.

Runs on LOO-114 targets, not on the blinded 400, because only here is there a crystal
reference to score against. Picks targets that the baseline MISSES and samples them far
deeper than the shipped 5 seeds x 5 samples.

KILL CRITERION, fixed before running: if fewer than 2 of the probed targets produce at
least one sample that is BOTH stereochemically correct AND a scoring hit (BiSyRMSD < 1.5,
lDDT-PLI > 0.8), abandon the resampling line and do not spend further GPU time on it.

Read the asymmetry honestly. The default --pick nearest takes the misses with the SMALLEST
baseline BiSyRMSD, i.e. the cases most likely to flip. Failing there is strong evidence the
line is dead. Passing there is weak evidence it generalises, because these are the easiest
failures in the set - follow up with --pick spread before believing anything.

Two phases, because generation and scoring need different conda environments:

  conda activate <protenix-env>
  python3 scripts/tier2_resample_probe.py --phase generate --n 5 --samples 100

  conda activate <ost-env>
  python3 scripts/tier2_resample_probe.py --phase score
"""
from __future__ import annotations
import argparse, csv, json, subprocess, sys, warnings
from pathlib import Path
warnings.filterwarnings("ignore")

import loo_common as C

WORK = Path(C.ROOT) / "work" / "tier2_probe"
QUERY = WORK / "probe_queries.json"
PICKED = WORK / "picked.csv"
PRED = WORK / "pred"
MODEL = "protenix_base_20250630_v1.0.0"   # NOT the default checkpoint - see docs
KILL_MIN = 2


def pick_targets(n: int, how: str) -> list[dict]:
    base = Path(C.ROOT) / "data/derived/loo114_baseline_ost.csv"
    if not base.exists():
        sys.exit("run scripts/tier1a_loo_baseline.py first")
    rows = [r for r in csv.DictReader(open(base)) if r["hit"] == "0"]
    def key(r):
        try: return float(r["BiSyRMSD"])
        except (TypeError, ValueError): return float("inf")
    rows.sort(key=key)
    if how == "nearest":
        sel = rows[:n]
    elif how == "spread":
        step = max(1, len(rows) // n)
        sel = rows[::step][:n]
    else:
        sys.exit("--pick must be nearest or spread")
    print(f"{len(rows)} baseline misses; probing {len(sel)} ({how})")
    for r in sel:
        print(f"   {r['target']:<16} baseline BiSyRMSD {r['BiSyRMSD']}")
    return sel


def generate(n: int, how: str, samples: int, seeds: int) -> None:
    WORK.mkdir(parents=True, exist_ok=True)
    sel = pick_targets(n, how)
    with open(PICKED, "w", newline="") as fh:
        w = csv.DictWriter(fh, ["target", "BiSyRMSD"]); w.writeheader()
        w.writerows([{"target": r["target"], "BiSyRMSD": r["BiSyRMSD"]} for r in sel])
    want = {r["target"] for r in sel}

    allq = json.load(open(Path(C.ROOT) / "work/queries/e1c_loo.json"))
    q = [e for e in allq if e["name"] in want]
    if len(q) != len(want):
        sys.exit(f"query json covers only {len(q)} of {len(want)} picked targets")
    QUERY.write_text(json.dumps(q, indent=1))
    print(f"\nwrote {QUERY.relative_to(C.ROOT)}  ({len(q)} targets)")

    PRED.mkdir(parents=True, exist_ok=True)
    seed_list = ",".join(str(100 + i) for i in range(seeds))
    cmd = ["protenix", "pred", "-i", str(QUERY), "-o", str(PRED),
           "-n", MODEL, "--sample", str(samples), "--seeds", seed_list]
    print("running:", " ".join(cmd), flush=True)
    rc = subprocess.call(cmd)
    if rc != 0:
        sys.exit(f"protenix exited {rc}")
    print(f"\ngeneration done -> {PRED.relative_to(C.ROOT)}")
    print("now: conda activate <ost-env> && python3 scripts/tier2_resample_probe.py --phase score")


def score(nproc: int) -> None:
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    import stereocheck, stereofix
    from select_poses import cif_to_pdb
    print(f"OpenStructure {C.check_ost()}")

    if not PICKED.exists():
        sys.exit("no picked.csv - run --phase generate first")
    picked = {r["target"]: r["BiSyRMSD"] for r in csv.DictReader(open(PICKED))}
    byname = {t["target"]: t for t in C.targets()}
    unknown = [t for t in picked if t not in byname]
    if unknown:
        sys.exit(f"picked target(s) missing a reference or SMILES: {', '.join(unknown)}")

    tmp = WORK / "pdb"; tmp.mkdir(parents=True, exist_ok=True)
    jobs, meta = [], {}
    for tname in picked:
        cifs = [p for p in (PRED / tname).rglob("*.cif")
                if "predictions" in p.parts or p.name.endswith("_model.cif")]
        for k, c in enumerate(sorted(cifs)):
            pdb = cif_to_pdb(c, tmp / f"{tname}__{k:04d}.pdb")
            if pdb is None:
                continue
            sid = f"{tname}__{k:04d}"
            jobs.append((sid, str(pdb), byname[tname]["ref"], byname[tname]["smiles"]))
            meta[sid] = (tname, str(pdb))
        print(f"{tname}: {len(cifs)} samples")

    if not jobs:
        sys.exit("no samples found - did generation run?")
    print(f"\nscoring {len(jobs)} samples")
    scored = C.score_many(jobs, nproc)

    rows, per = [], {t: dict(n=0, hits=0, stereo_hits=0, best=float("inf")) for t in picked}
    for sid, (tname, pdb) in meta.items():
        r = scored.get(sid, {})
        hit = C.is_hit(r)
        ok = False
        if hit:   # only pay for the stereo check on candidates that would count
            smi = byname[tname]["smiles"]
            block, *_ = stereofix.read_complex(pdb)
            work, ref, _ = stereofix.pose_mol(block, smi)
            if work is not None:
                ok, _bad = stereocheck.verify(Chem.AddHs(work, addCoords=True), smi)
        p = per[tname]
        p["n"] += 1
        p["hits"] += hit
        p["stereo_hits"] += (hit and ok)
        b = r.get("BiSyRMSD")
        if b == b and b is not None:
            p["best"] = min(p["best"], float(b))
        rows.append(dict(sample=sid, target=tname, BiSyRMSD=r.get("BiSyRMSD"),
                         **{"LDDT-PLI": r.get("LDDT-PLI")},
                         hit=int(hit), stereo_ok=int(ok)))

    out = Path(C.ROOT) / "data/derived/loo114_tier2_probe.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, ["sample", "target", "BiSyRMSD", "LDDT-PLI", "hit", "stereo_ok"])
        w.writeheader(); w.writerows(rows)

    print("\n================ PROBE RESULT ================")
    n_recovered = 0
    for t, p in per.items():
        rec = p["stereo_hits"] > 0
        n_recovered += rec
        best = "n/a" if p["best"] == float("inf") else f"{p['best']:.3f}"
        print(f"{t:<16} samples {p['n']:>4}  hits {p['hits']:>3}  "
              f"stereo-correct hits {p['stereo_hits']:>3}  best BiSyRMSD {best}  "
              f"(baseline {picked[t]}) -> {'RECOVERED' if rec else 'no'}")
    print(f"\nrecovered {n_recovered}/{len(per)}; kill criterion is < {KILL_MIN}")
    if n_recovered < KILL_MIN:
        print("ABANDON the resampling line. This is consistent with the bimodality result: "
              "where the medoid fails, the correct pose is not in the ensemble at all.")
    else:
        print("Line survives its kill criterion. Before believing it generalises, re-run with "
              "--pick spread: these were the easiest failures in the set.")
    print(f"written: {out.relative_to(C.ROOT)}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=["generate", "score"], required=True)
    ap.add_argument("--n", type=int, default=5)
    ap.add_argument("--pick", default="nearest", choices=["nearest", "spread"])
    ap.add_argument("--samples", type=int, default=100, help="diffusion samples per seed")
    ap.add_argument("--seeds", type=int, default=1)
    ap.add_argument("--nproc", type=int, default=8)
    a = ap.parse_args()
    if a.phase == "generate":
        generate(a.n, a.pick, a.samples, a.seeds)
    else:
        score(a.nproc)


if __name__ == "__main__":
    main()
