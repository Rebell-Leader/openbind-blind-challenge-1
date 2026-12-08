"""Local re-implementation of the OpenBind Challenge 1 scoring rule.

Mirrors the challenge backend (refs/scoring_backend/evaluate_predictions.py):
OpenStructure SCRMSDScorer (BiSyRMSD + LDDT-LP) and LDDTPLIScorer (LDDT-PLI),
then PoseBusters in "dock" config on the predicted complex. A pose failing ANY
PoseBusters check is zeroed (POSEBUSTERS_MAX_FAILURES = 0), BiSyRMSD is set to
the 20 Å NaN penalty, and the compound counts as a failure.

Success (challenge definition): BiSyRMSD < 1.5 AND LDDT-PLI > 0.8 AND PoseBusters clean.

Usage:
    python scripts/score_local.py PRED_DIR [--bench data/benchmark/benchmark.csv]
                                           [--out  work/scores.csv] [--nproc 8]
"""
from __future__ import annotations
import argparse, os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd

BISYRMSD_NAN_PENALTY = 20.0
POSEBUSTERS_MAX_FAILURES = 0
SUCCESS_BISYRMSD = 1.5
SUCCESS_LDDTPLI = 0.8
_NAN = {"LDDT-PLI": float("nan"), "BiSyRMSD": float("nan"), "LDDT-LP": float("nan")}


def score_single_structure(model_path: str, ref_path: str, smiles: str | None = None):
    """Return (metrics dict, list of failed PoseBusters checks)."""
    try:
        from ost import LogLevel, PushVerbosityLevel
        PushVerbosityLevel(LogLevel.Error)
        from ost.mol.alg.ligand_scoring_scrmsd import SCRMSDScorer
        from ost.mol.alg.ligand_scoring_lddtpli import LDDTPLIScorer
        from ost.mol.alg.scoring_base import PDBPrep

        model = PDBPrep(model_path, fault_tolerant=True)
        ref = PDBPrep(ref_path, fault_tolerant=True)
        model_lig = model.Select("rname=LIG")
        ref_lig = ref.Select("rname=LIG")

        scrmsd_sc = SCRMSDScorer(model=model, target=ref,
                                 model_ligands=[model_lig], target_ligands=[ref_lig])
        pli_sc = LDDTPLIScorer(model=model, target=ref,
                               model_ligands=[model_lig], target_ligands=[ref_lig])
        results = []
        for i, j in scrmsd_sc.assignment:
            aux = scrmsd_sc.aux_matrix[i, j]
            results.append({"LDDT-PLI": pli_sc.score_matrix[i, j],
                            "BiSyRMSD": scrmsd_sc.score_matrix[i, j],
                            "LDDT-LP": aux["lddt_lp"]})
        if not results:
            return dict(_NAN), []
        results.sort(key=lambda r: (-r["LDDT-PLI"], r["BiSyRMSD"]))
        best = results[0]

        from posebusters import PoseBusters
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem
        RDLogger.DisableLog("rdApp.*")
        pred_mol = Chem.MolFromPDBFile(model_path, removeHs=False, sanitize=False)
        if pred_mol is None:
            return best, []
        frags = Chem.SplitMolByPDBResidues(pred_mol)
        pb_ligand = frags.pop("LIG", None)
        if pb_ligand is None:
            return best, []
        pb_protein = None
        for f in frags.values():
            pb_protein = f if pb_protein is None else Chem.CombineMols(pb_protein, f)
        pb_template = None
        if smiles:
            pb_template = Chem.MolFromSmiles(smiles)
            if pb_template is not None:
                try:
                    pb_ligand = AllChem.AssignBondOrdersFromTemplate(pb_template, pb_ligand)
                except Exception:
                    pb_template = None
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            pb = PoseBusters(config="dock").bust(mol_pred=pb_ligand, mol_true=pb_template,
                                                mol_cond=pb_protein)
        bool_cols = [c for c in pb.columns if pb[c].dtype == bool]
        row = pb[bool_cols].iloc[0]
        failed = sorted(row.index[~row].tolist())
        if len(failed) > POSEBUSTERS_MAX_FAILURES:
            return {"LDDT-PLI": 0.0, "BiSyRMSD": BISYRMSD_NAN_PENALTY, "LDDT-LP": 0.0}, failed
        return best, []
    except Exception as e:  # noqa: BLE001
        return dict(_NAN), [f"ERROR:{type(e).__name__}:{e}"[:200]]


def _job(args):
    mol_id, model_path, ref_path, smiles = args
    m, failed = score_single_structure(model_path, ref_path, smiles)
    return {"Molecule Name": mol_id, **m, "pb_failures": ";".join(failed)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("pred_dir")
    ap.add_argument("--bench", default="data/benchmark/benchmark.csv")
    ap.add_argument("--out", default="work/scores.csv")
    ap.add_argument("--nproc", type=int, default=max(1, (os.cpu_count() or 4) // 2))
    a = ap.parse_args()

    root = Path(__file__).resolve().parent.parent
    bench = pd.read_csv(root / a.bench)
    pred_dir = Path(a.pred_dir)
    if not pred_dir.is_absolute():
        pred_dir = root / pred_dir

    jobs, missing = [], []
    for _, r in bench.iterrows():
        p = pred_dir / f"{r.id}.pdb"
        if p.exists():
            jobs.append((r.id, str(p), str(root / r.ref), r.smiles if isinstance(r.smiles, str) else None))
        else:
            missing.append(r.id)

    from multiprocessing import Pool
    with Pool(a.nproc) as pool:
        rows = pool.map(_job, jobs)
    for m in missing:  # missing predictions count as failures
        rows.append({"Molecule Name": m, "LDDT-PLI": 0.0, "BiSyRMSD": BISYRMSD_NAN_PENALTY,
                     "LDDT-LP": 0.0, "pb_failures": "MISSING"})

    df = pd.DataFrame(rows).merge(bench[["id", "site", "nat", "comp"]],
                                  left_on="Molecule Name", right_on="id", how="left").drop(columns="id")
    df["coverage"] = (~df["LDDT-PLI"].isna()).astype(float)
    df["LDDT-PLI"] = df["LDDT-PLI"].fillna(0.0)
    df["LDDT-LP"] = df["LDDT-LP"].fillna(0.0)
    df["BiSyRMSD"] = df["BiSyRMSD"].fillna(BISYRMSD_NAN_PENALTY)
    df["success"] = ((df["BiSyRMSD"] < SUCCESS_BISYRMSD) & (df["LDDT-PLI"] > SUCCESS_LDDTPLI)
                     & (df["pb_failures"] == "")).astype(int)
    out = root / a.out
    out.parent.mkdir(parents=True, exist_ok=True)
    df.sort_values("Molecule Name").to_csv(out, index=False)

    n = len(df)
    print(f"scored {n} compounds ({len(missing)} missing)  ->  {out}")
    print(f"SUCCESS RATE          {df.success.mean()*100:.1f}%  ({df.success.sum()}/{n})")
    print(f"mean BiSyRMSD         {df.BiSyRMSD.mean():.4f}")
    print(f"mean LDDT-PLI         {df['LDDT-PLI'].mean():.4f}")
    print(f"BiSyRMSD < 1.5        {(df.BiSyRMSD < SUCCESS_BISYRMSD).sum()}/{n}")
    print(f"LDDT-PLI  > 0.8       {(df['LDDT-PLI'] > SUCCESS_LDDTPLI).sum()}/{n}")
    print(f"PoseBusters clean     {(df.pb_failures == '').sum()}/{n}")
    if "site" in df:
        print("\nby reference site:")
        print(df.groupby("site").agg(n=("success", "size"), success=("success", "sum"),
                                     med_BiSyRMSD=("BiSyRMSD", "median")).to_string())


if __name__ == "__main__":
    main()
