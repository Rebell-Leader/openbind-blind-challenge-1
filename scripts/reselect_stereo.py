"""Re-select a pose for compounds whose shipped pose has wrong stereochemistry.

Identical selection rule to select_poses.py (PoseBusters filter, then ensemble medoid
after CA superposition) but the candidate pool is restricted to samples whose
3D-derived stereocentres match the challenge SMILES.

Only compounds that have at least one stereo-correct sample are touched; everything
else keeps the originally shipped pose.

Usage: reselect_stereo.py PRED_ROOT SAMPLE_AUDIT_CSV SMILES_CSV OUT_DIR
"""
from __future__ import annotations
import sys, csv, collections, shutil, warnings
from pathlib import Path
warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from select_poses import cif_to_pdb, posebusters_pass, medoid   # identical rule

PRED, AUDIT, SMI, OUT = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
Path(OUT).mkdir(parents=True, exist_ok=True)
tmp = Path("work/_reselect_tmp"); tmp.mkdir(parents=True, exist_ok=True)

smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(open(SMI))}
good = collections.defaultdict(list)
for r in csv.DictReader(open(AUDIT)):
    if r["verdict"] == "correct":
        good[r["Molecule_Name"]].append(r["path"])

print(f"compounds with >=1 stereo-correct sample: {len(good)}")
rows = []
for cid in sorted(good):
    d = tmp / cid; d.mkdir(parents=True, exist_ok=True)
    conv = []
    for k, c in enumerate(sorted(good[cid])):
        p = cif_to_pdb(Path(c), d / f"s{k:03d}.pdb")
        if p is not None:
            conv.append(str(p))
    if not conv:
        rows.append(dict(id=cid, n_correct=len(good[cid]), n_conv=0, n_pb=0, chosen="", status="no-convertible"))
        continue
    pb = [p for p in conv if posebusters_pass(p, smiles.get(cid))]
    pool = pb if pb else conv
    pick = medoid(pool)
    shutil.copy(pick, Path(OUT) / f"{cid}.pdb")
    rows.append(dict(id=cid, n_correct=len(good[cid]), n_conv=len(conv), n_pb=len(pb),
                     chosen=Path(pick).name,
                     status="ok" if pb else "no-stereo-correct-sample-passes-posebusters"))

with open("data/derived/reselect_report.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print(f"{'compound':<24}{'correct':>8}{'PB-pass':>9}  status")
for r in rows:
    print(f"{r['id']:<24}{r['n_correct']:>8}{r['n_pb']:>9}  {r['status']}")
print(f"\nwrote {len(list(Path(OUT).glob('*.pdb')))} replacement PDBs -> {OUT}")
