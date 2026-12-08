#!/usr/bin/env python3
"""01 - rebuild the ZIKV fine-tuning corpus and the leakage-safe evaluation folds.

Corpus  : ZIKV NS2B-NS3 protease entries carrying a bound ligand (incl. remote-site binders).
Folds   : K=2 over the 114-target LOO evaluation set, split by InChIKey FIRST BLOCK so that no
          exact copy of a held-out ligand survives in training. Analogues are left in on purpose -
          that is the deployment condition for the blinded 400.
Outputs : zikv_protease_corpus.csv, fold{k}_train_pdbs.txt, fold{k}_eval_targets.csv,
          eval_folds.csv, fold_summary.csv
"""
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT  = ROOT / "finetune"
K, SEED = 2, 0

sites = pd.read_csv(ROOT / "data/derived/public_ligand_sites.csv")
ligs  = pd.read_csv(ROOT / "data/derived/zika_public_cocrystal_ligands.csv")
hh    = pd.read_csv(ROOT / "work/e1c_headtohead.csv")           # 114-target LOO head-to-head

ik = ligs.drop_duplicates("comp").set_index("comp")
lg = sites[sites.is_ligand].copy()
lg["inchikey"] = lg.comp.map(ik.inchikey)
lg["hac"]      = lg.comp.map(ik.hac)
lg["smiles"]   = lg.comp.map(ik.smiles)
lg["ik1"]      = lg.inchikey.str.split("-").str[0]
assert lg.inchikey.notna().all(), "component without an InChIKey"

hh["comp"] = hh.target.str.split("_").str[-1]
ev = hh[["target", "comp", "hit_prot", "hit_tmpl"]].copy()
ev["ik1"] = ev.comp.map(lg.drop_duplicates("comp").set_index("comp").ik1)
assert ev.ik1.notna().all(), "evaluation target missing from the liganded corpus"

uniq = sorted(ev.ik1.unique())
np.random.default_rng(SEED).shuffle(uniq)
ev["fold"] = ev.ik1.map({k: i % K for i, k in enumerate(uniq)})

# one row per (entry, component): an entry may hold more than one distinct ligand, and EVERY
# component it contains must be checked against the held-out set, not just the first.
corpus = lg[["pdb", "comp", "ik1", "hac", "site_class", "released", "smiles"]] \
           .drop_duplicates(["pdb", "comp"]).reset_index(drop=True)
entry_ik1 = corpus.groupby("pdb").ik1.apply(set)        # pdb -> {all ik1 blocks it contains}

rows = []
for f in range(K):
    held = set(ev.loc[ev.fold == f, "ik1"])
    keep = [p for p, s in entry_ik1.items() if not (s & held)]
    train = corpus[corpus.pdb.isin(keep)]
    leaked = {p for p, s in entry_ik1.items() if p in keep and (s & held)}
    assert not leaked, f"LEAK: {leaked}"
    (OUT / f"fold{f}_train_pdbs.txt").write_text("\n".join(sorted(pd.Series(keep).str.lower())) + "\n")
    ev[ev.fold == f].to_csv(OUT / f"fold{f}_eval_targets.csv", index=False)
    rows.append(dict(fold=f, train_entries=len(keep), train_ik1=train.ik1.nunique(),
                     eval_targets=int((ev.fold == f).sum()),
                     stock_hits=int(ev.loc[ev.fold == f, "hit_prot"].sum())))

corpus.to_csv(OUT / "zikv_protease_corpus.csv", index=False)
ev.to_csv(OUT / "eval_folds.csv", index=False)
pd.DataFrame(rows).to_csv(OUT / "fold_summary.csv", index=False)
print(pd.DataFrame(rows).to_string(index=False))
print(f"corpus: {corpus.pdb.nunique()} entries / {len(corpus)} (entry,component) rows, "
      f"{corpus.ik1.nunique()} unique InChIKey blocks")
print(f"stock Protenix over both folds: {int(ev.hit_prot.sum())}/{len(ev)}")
