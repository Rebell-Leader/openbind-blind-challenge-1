#!/usr/bin/env python3
"""Tier 1b - does protein-field restrained minimisation improve our OWN Protenix poses?

E1d built this machinery and ran it only on TEMPLATE-TRANSFER poses (38.6% -> 42.1%,
McNemar p=0.22). It was never once applied to the poses we actually ship. That is the
single untested cheap lever left, and three independent 2026 results point the same way:
physics refinement of Boltz poses (Zhang, s44386-026-00066-1), MMFF94 energy guidance
cutting strain without retraining (Lai, s13321-026-01198-2), and a sampling-time variant
for diffusion predictors (Kim, 2026.11.26.769546).

The target is specific: on the live board 153 of 200 compounds clear lDDT-PLI and only 140
clear BiSyRMSD. Those 13 are right-site, right-contacts, slightly-off-geometry - exactly
what a sub-angstrom restrained relaxation can move.

Design decisions that keep this honest:

  * The ligand is relaxed inside a FIXED protein field. The protein never moves, so a gain
    cannot come from quietly rebuilding the receptor around the ligand.
  * Two guards, both hard. A refined pose is rejected outright if it breaks CIP
    stereochemistry (we spent the last week repairing exactly that) or if it fails
    PoseBusters. A rejected pose falls back to the shipped pose, so an arm can never score
    below baseline through its own side effects.
  * ONE arm is pre-registered as confirmatory (--primary). The others are exploratory and
    are reported with a Bonferroni-corrected threshold. Picking the best of six arms after
    the fact and quoting its raw p-value is how the failure-enriched-subset mistake in
    docs/METHODS_REPORT happened; do not repeat it.

Decision rule, fixed before running: adopt an arm only if it beats the baseline on LOO-114
at exact McNemar p < 0.05 (confirmatory arm) or p < 0.05/k (exploratory arms).

Usage:
  conda activate <ost-env>
  python3 scripts/tier1a_loo_baseline.py --nproc 8        # must print 84/114 first
  python3 scripts/tier1b_refine_protenix.py --nproc 8
  python3 scripts/tier1b_refine_protenix.py --nproc 8 --arm slack0.50_frac0.85   # one arm
"""
from __future__ import annotations
import argparse, csv, sys, warnings
from pathlib import Path
warnings.filterwarnings("ignore")

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from scipy.spatial import cKDTree
RDLogger.DisableLog("rdApp.*")

import loo_common as C
import stereofix as S
import stereocheck
from select_poses import posebusters_pass

# (slack A, vdW fraction). slack = how far a heavy atom may stray under its position
# restraint; frac = target separation as a fraction of summed vdW radii.
ARMS = {
    "slack0.25_frac0.85": (0.25, 0.85),
    "slack0.50_frac0.85": (0.50, 0.85),   # PRIMARY
    "slack1.00_frac0.85": (1.00, 0.85),
    "slack0.50_frac0.80": (0.50, 0.80),
    "slack0.50_frac0.90": (0.50, 0.90),
    "slack0.25_frac0.90": (0.25, 0.90),
}
PRIMARY = "slack0.50_frac0.85"
K_POS, K_REP, CUT, MAXITS = 25.0, 200.0, 6.0, 2000


def refine_one(pose_pdb: str, smiles: str, slack: float, frac: float, out_pdb: Path):
    """Relax the ligand in a fixed protein field. Returns (status, displacement)."""
    ligblock, prot_xyz, prot_el, _ = S.read_complex(pose_pdb)
    work, ref, match = S.pose_mol(ligblock, smiles)
    if work is None:
        return "no_match", np.nan
    nheavy = work.GetNumAtoms()
    mh = Chem.AddHs(work, addCoords=True)
    before = np.array([mh.GetConformer().GetAtomPosition(i) for i in range(nheavy)])

    ok, _ = stereocheck.verify(mh, smiles)
    stereo_was_ok = ok

    props = AllChem.MMFFGetMoleculeProperties(mh)
    if props is None:
        return "mmff_params_fail", np.nan
    ff = AllChem.MMFFGetMoleculeForceField(mh, props)
    pos = np.array(mh.GetConformer().GetPositions())
    heavy = [a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum() > 1]
    for i in heavy:
        ff.MMFFAddPositionConstraint(int(i), slack, K_POS)
    if len(prot_xyz):
        tree = cKDTree(prot_xyz)
        for li in heavy:
            el_l = mh.GetAtomWithIdx(li).GetSymbol().upper()
            for pj in tree.query_ball_point(pos[li], CUT):
                px, py, pz = prot_xyz[pj]
                ep = ff.AddExtraPoint(float(px), float(py), float(pz), True) - 1  # 1-based
                tgt = frac * (S.VDW.get(el_l, 1.7) + S.VDW.get(prot_el[pj], 1.7))
                ff.AddDistanceConstraint(int(li), int(ep), float(tgt), 999.0, K_REP)
    ff.Initialize()
    ff.Minimize(maxIts=MAXITS)

    after = np.array([mh.GetConformer().GetAtomPosition(i) for i in range(nheavy)])
    disp = float(np.sqrt(((after - before) ** 2).sum(1).mean()))

    # Guard 1: never trade chirality for geometry.
    ok_after, bad = stereocheck.verify(mh, smiles)
    if stereo_was_ok and not ok_after:
        return f"reject_stereo({bad[0] if bad else '?'})", disp

    S.rewrite_pdb(pose_pdb, str(out_pdb), after, match)

    # Guard 2: never ship a pose that stops passing PoseBusters.
    if not posebusters_pass(str(out_pdb), smiles):
        return "reject_posebusters", disp
    return "ok", disp


def run_arm(name, slack, frac, tg, base_hits, nproc, outdir):
    print(f"\n=== arm {name}  (slack {slack} A, frac {frac}) ===")
    pred = outdir / name
    pred.mkdir(parents=True, exist_ok=True)
    stat, disps, used = {}, {}, {}
    for t in tg:
        dst = pred / f"{t['target']}.pdb"
        st, d = refine_one(t["pose"], t["smiles"], slack, frac, dst)
        stat[t["target"]], disps[t["target"]] = st, d
        # Anything not cleanly refined falls back to the pose we already ship.
        used[t["target"]] = str(dst) if st == "ok" and dst.exists() else t["pose"]

    n_ok = sum(1 for v in stat.values() if v == "ok")
    n_rej = sum(1 for v in stat.values() if v.startswith("reject"))
    good_d = [d for t, d in disps.items() if stat[t] == "ok" and d == d]
    msg = f"refined {n_ok}/{len(tg)}   rejected {n_rej}"
    if good_d:
        msg += f"   median displacement {np.median(good_d):.3f} A   max {np.max(good_d):.3f} A"
    print(msg)
    for why in sorted({v for v in stat.values() if v.startswith("reject")}):
        print(f"   {sum(1 for v in stat.values() if v == why):>3} x {why}")

    jobs = [(t["target"], used[t["target"]], t["ref"], t["smiles"]) for t in tg]
    scored = C.score_many(jobs, nproc)
    new_hits = {t["target"]: C.is_hit(scored.get(t["target"], {})) for t in tg}

    fixes, breaks, p, n = C.mcnemar_exact(base_hits, new_hits)
    tot = sum(new_hits.values())
    print(f"hits {tot}/{n}  (baseline {sum(base_hits.values())})   "
          f"fixes {fixes}  breaks {breaks}  exact McNemar p={p:.4f}")
    return dict(arm=name, slack=slack, frac=frac, hits=tot, baseline=sum(base_hits.values()),
                fixes=fixes, breaks=breaks, p=p, refined=n_ok, rejected=n_rej,
                median_disp=float(np.median(good_d)) if good_d else float("nan")), scored, stat


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--nproc", type=int, default=8)
    ap.add_argument("--arm", default=None, help="run a single arm by name")
    ap.add_argument("--baseline", default="data/derived/loo114_baseline_ost.csv")
    a = ap.parse_args()

    print(f"OpenStructure {C.check_ost()}")
    base_csv = Path(C.ROOT) / a.baseline
    if not base_csv.exists():
        sys.exit(f"no baseline at {a.baseline} - run scripts/tier1a_loo_baseline.py first")
    base_hits = {r["target"]: r["hit"] == "1" for r in csv.DictReader(open(base_csv))}
    print(f"baseline loaded: {sum(base_hits.values())}/{len(base_hits)} hits")

    tg = [t for t in C.targets() if t["target"] in base_hits]
    arms = {a.arm: ARMS[a.arm]} if a.arm else ARMS
    if a.arm and a.arm not in ARMS:
        sys.exit(f"unknown arm {a.arm}; choose from {', '.join(ARMS)}")

    outdir = Path(C.ROOT) / "work" / "tier1b"
    outdir.mkdir(parents=True, exist_ok=True)
    results = []
    for name, (slack, frac) in arms.items():
        res, scored, stat = run_arm(name, slack, frac, tg, base_hits, a.nproc, outdir)
        results.append(res)
        with open(Path(C.ROOT) / f"data/derived/loo114_tier1b_{name}.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, ["target", "status", "BiSyRMSD", "LDDT-PLI", "hit", "base_hit"])
            w.writeheader()
            for t in tg:
                r = scored.get(t["target"], {})
                w.writerow(dict(target=t["target"], status=stat[t["target"]],
                                BiSyRMSD=r.get("BiSyRMSD"),
                                **{"LDDT-PLI": r.get("LDDT-PLI")},
                                hit=int(C.is_hit(r)), base_hit=int(base_hits[t["target"]])))

    summary = Path(C.ROOT) / "data/derived/loo114_tier1b_summary.csv"
    with open(summary, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(results[0].keys()))
        w.writeheader()
        w.writerows(results)

    k = len(results)
    thr_expl = 0.05 / k if k > 1 else 0.05
    print("\n================ VERDICT ================")
    for r in sorted(results, key=lambda x: x["p"]):
        tag = "PRIMARY" if r["arm"] == PRIMARY else "exploratory"
        thr = 0.05 if r["arm"] == PRIMARY else thr_expl
        gain = r["hits"] - r["baseline"]
        verdict = "ADOPT" if (r["p"] < thr and gain > 0) else "reject"
        print(f"{r['arm']:<22} {tag:<12} {r['hits']:>3}/{len(tg)} "
              f"({gain:+d})  fixes {r['fixes']:>2} breaks {r['breaks']:>2}  "
              f"p={r['p']:.4f}  thr={thr:.4f}  -> {verdict}")
    print(f"\nConfirmatory threshold 0.05 on {PRIMARY}; "
          f"Bonferroni {thr_expl:.4f} on the other {k-1} arm(s).")
    print("An exploratory arm that clears only the uncorrected 0.05 is a lead, not a result.")
    print(f"written: {summary.relative_to(C.ROOT)}")


if __name__ == "__main__":
    main()
