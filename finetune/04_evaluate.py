#!/usr/bin/env python3
"""04 - evaluate a fine-tuned checkpoint against stock Protenix on the held-out folds.

Reuses the established pipeline unchanged so the comparison is like-for-like:
  scripts/select_poses.py  - medoid over PoseBusters-passing samples
  scripts/score_local.py   - backend-faithful BiSyRMSD / lDDT-PLI / PoseBusters scorer

Protocol: for each fold, run inference on that fold's held-out targets with the checkpoint trained
WITHOUT them, select and score, then pool both folds to 114 targets and test against the stock
baseline (84/114) with an exact McNemar test on the paired outcomes.

DECISION RULE (fixed in advance): adopt only if pooled hits > 84 at exact McNemar p < 0.05.

Usage: python3 04_evaluate.py --ckpt-fold0 <path> --ckpt-fold1 <path> [--seeds 5 --samples 5]
"""
import argparse, subprocess, sys
from pathlib import Path
import pandas as pd
from scipy.stats import binomtest

ROOT = Path(__file__).resolve().parent.parent
FT   = ROOT / "finetune"
sys.path.insert(0, str(ROOT / "scripts"))

ap = argparse.ArgumentParser()
ap.add_argument("--ckpt-fold0", required=True)
ap.add_argument("--ckpt-fold1", required=True)
ap.add_argument("--seeds", type=int, default=5)
ap.add_argument("--samples", type=int, default=5)
ap.add_argument("--outdir", default=str(FT / "eval"))
a = ap.parse_args()
out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)

rows = []
for fold, ckpt in [(0, a.ckpt_fold0), (1, a.ckpt_fold1)]:
    ev = pd.read_csv(FT / f"fold{fold}_eval_targets.csv")
    qj = out / f"fold{fold}_queries.json"
    # build the query JSON for this fold's targets from the existing LOO query set
    subprocess.run([sys.executable, str(ROOT / "scripts/make_queries.py"),
                    "--targets", ",".join(ev.target), "--out", str(qj)], check=True)
    pred = out / f"fold{fold}_pred"
    subprocess.run(["protenix", "pred", "-i", str(qj), "-o", str(pred),
                    "-n", "protenix_base_20250630_v1.0.0",
                    "--load_checkpoint_path", ckpt,
                    "--sample", str(a.samples),
                    "--seeds", ",".join(str(101 + i) for i in range(a.seeds)),
                    "--cycle", "10", "--step", "200"], check=True)
    sel = out / f"fold{fold}_sel"
    subprocess.run([sys.executable, str(ROOT / "scripts/select_poses.py"),
                    "--pred-dir", str(pred), "--out-dir", str(sel)], check=True)
    sc = subprocess.run([sys.executable, str(ROOT / "scripts/score_local.py"),
                         "--pred-dir", str(sel), "--out", str(out / f"fold{fold}_scores.csv")],
                        check=True)
    s = pd.read_csv(out / f"fold{fold}_scores.csv")
    s["fold"] = fold
    rows.append(ev.merge(s, on="target", how="left"))

res = pd.concat(rows, ignore_index=True)
res["hit_ft"] = (res.BiSyRMSD < 1.5) & (res.LDDT_PLI > 0.8) & (~res.pb_failed.astype(bool))
res.to_csv(out / "finetune_vs_stock_114.csv", index=False)

fixes  = int(((~res.hit_prot.astype(bool)) & res.hit_ft).sum())   # stock wrong -> fine-tune right
breaks = int((res.hit_prot.astype(bool) & (~res.hit_ft)).sum())   # stock right -> fine-tune wrong
n_ft, n_stock = int(res.hit_ft.sum()), int(res.hit_prot.sum())
p = binomtest(fixes, fixes + breaks, 0.5).pvalue if fixes + breaks else 1.0

print(f"stock      {n_stock}/{len(res)} = {100*n_stock/len(res):.1f}%")
print(f"fine-tuned {n_ft}/{len(res)} = {100*n_ft/len(res):.1f}%   (net {n_ft-n_stock:+d})")
print(f"fixes {fixes}  breaks {breaks}  exact McNemar p = {p:.4f}")
print("ADOPT" if (n_ft > n_stock and p < 0.05) else "DO NOT ADOPT - decision rule not met")
