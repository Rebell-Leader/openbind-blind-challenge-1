"""Doc 26: does public-series support beat the Protenix medoid on fragments?

Pre-registered in docs/26_series_protocol_2026-12-15.md. Development experiment on
previously inspected public targets. It cannot authorise a competition submission.

Two phases, deliberately separated so the selection cannot see the answer:

  prep   Build the analogue sets, recompute validity for all 2850 archived samples,
         place every candidate in the shared 29HN frame, score series support and
         write the frozen choices. Touches no reference structure and no scorer
         output (no BiSyRMSD, no lDDT-PLI, no `ok` column).

  score  Join the frozen choices to the archived geometry, apply the identical
         validity checks to both sides, and report paired outcomes with a
         scaffold-group bootstrap.

Frozen rule (docs/26, restated):
  * eligible targets: <=17 heavy atoms AND a valid incumbent pose
  * analogues: <=3 most similar public ligands, Tanimoto >=0.30 (Morgan r2, 2048 bit),
    released by 2025-06-30, excluding the target PDB, the target's own connectivity
    and its non-empty Murcko scaffold, excluding ligands mapped from a different
    protein copy, de-duplicated by connectivity; abstain below 2 analogues
  * series support = share of those analogue centroids within 2.0 A of the candidate
    ligand centroid in the shared 29HN frame
  * switch only on an absolute support gain >= 0.20 over the incumbent; first
    eligible proposal in descending support, ties by smaller symmetry-aware
    displacement from the incumbent, then file order; incumbent keeps ties
  * every proposed switch must pass PoseBusters and the CIP check on its own
    serialized file

Usage:
  python scripts/series_support_experiment.py --phase prep  [--nproc 16]
  python scripts/series_support_experiment.py --phase score
"""
from __future__ import annotations

import argparse
import csv
import itertools
import random
import sys
import warnings
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path
from tempfile import TemporaryDirectory

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
OUT = ROOT / "data/derived"
DATE = "2026-12-15"

# Frozen constants (docs/26).
FRAGMENT_HAC = 17
TANIMOTO_MIN = 0.30
ANALOGUE_MAX = 3
ANALOGUE_MIN = 2
SERIES_RADIUS = 2.0
SUPPORT_GAIN = 0.20
COPY_TOLERANCE = 1.0          # A; mapped ligand sits at a different protein copy
ANALOGUE_CUTOFF = "2025-06-30"
SEED = 20261215
BOOTSTRAP = 10000

PER_SAMPLE = OUT / "e1c_per_sample.csv"
BASELINE = OUT / "strategy_loo114_baseline_2026-12-14.csv"
SITES = OUT / "public_ligand_sites.csv"
LIGANDS = OUT / "zika_public_cocrystal_ligands.csv"
FRAME = ROOT / "work/pdb/29HN.cif"

CAND_CSV = OUT / f"series26_candidates_{DATE}.csv"
CHOICE_CSV = OUT / f"series26_choices_{DATE}.csv"
SCORE_CSV = OUT / f"series26_outcomes_{DATE}.csv"


def read(path: Path) -> list[dict]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def save(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


# --------------------------------------------------------------------------
# shared reference frame
# --------------------------------------------------------------------------

def _chain_ca(chain):
    import gemmi
    import numpy as np
    seq, ca = [], []
    for res in chain:
        atom = res.find_atom("CA", "*")
        if atom is None:
            continue
        info = gemmi.find_tabulated_residue(res.name)
        if info is None or not info.is_amino_acid():
            continue
        seq.append(info.one_letter_code.upper())
        ca.append([atom.pos.x, atom.pos.y, atom.pos.z])
    return "".join(seq), np.array(ca)


_FRAME_CACHE: dict[str, object] = {}


def frame_reference():
    """29HN chain B CA trace - the single shared frame for every comparison."""
    import gemmi
    if "ref" not in _FRAME_CACHE:
        st = gemmi.read_structure(str(FRAME))
        st.setup_entities()
        st.remove_alternative_conformations()
        st.remove_waters()
        chain = [c for c in st[0] if c.name == "B"][0]
        _FRAME_CACHE["ref"] = _chain_ca(chain)
    return _FRAME_CACHE["ref"]


def _kabsch(P, Q):
    import numpy as np
    U, _, Vt = np.linalg.svd(P.T @ Q)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T


def to_frame(pdb_path: str):
    """Ligand heavy-atom coordinates of `pdb_path`, expressed in the 29HN frame.

    The protease chain is matched to 29HN chain B by local sequence alignment, so
    every prediction and every public analogue lands in one comparable frame.
    """
    import gemmi
    import numpy as np
    from Bio import Align

    refseq, refca = frame_reference()
    st = gemmi.read_structure(pdb_path)
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_waters()
    st.remove_hydrogens()

    lig = []
    for chain in st[0]:
        for res in chain:
            if res.name == "LIG":
                lig += [[a.pos.x, a.pos.y, a.pos.z] for a in res
                        if a.element.name != "H"]
    if not lig:
        return None
    lig = np.array(lig)

    aligner = Align.PairwiseAligner(mode="local", open_gap_score=-11,
                                   extend_gap_score=-1)
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    best = None
    for chain in st[0]:
        seq, ca = _chain_ca(chain)
        if len(seq) < 60:
            continue
        aln = aligner.align(refseq, seq)[0]
        pairs = []
        for (r0, r1), (q0, q1) in zip(aln.aligned[0], aln.aligned[1]):
            pairs += [(r, q) for r, q in zip(range(r0, r1), range(q0, q1))]
        if len(pairs) < 60:
            continue
        P = ca[[q for _, q in pairs]]
        Q = refca[[r for r, _ in pairs]]
        pc, qc = P.mean(0), Q.mean(0)
        R = _kabsch(P - pc, Q - qc)
        rmsd = float(np.sqrt((((P - pc) @ R.T + qc - Q) ** 2).sum(1).mean()))
        if best is None or rmsd < best[0]:
            best = (rmsd, R, pc, qc, len(pairs))
    if best is None or best[0] > 3.5:
        return None
    _, R, pc, qc, nalign = best
    return dict(lig=(lig - pc) @ R.T + qc, ca_rmsd=best[0], nalign=nalign)


# --------------------------------------------------------------------------
# analogue sets
# --------------------------------------------------------------------------

def _connectivity(smiles: str) -> str | None:
    from rdkit import Chem
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(m)


def _scaffold(smiles: str) -> str:
    from rdkit import Chem
    from rdkit.Chem.Scaffolds import MurckoScaffold
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return ""
    try:
        return Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m))
    except Exception:
        return ""


def _fp(smiles: str):
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return gen.GetFingerprint(m)


def analogue_pool() -> list[dict]:
    """Public liganded copies usable as series evidence, already in the 29HN frame."""
    ligands = {(r["pdb"], r["comp"]): r for r in read(LIGANDS)}
    pool = []
    for r in read(SITES):
        if r.get("is_ligand") not in ("True", "true", "1"):
            continue
        released = (r.get("released") or "").strip()
        if not released or released > ANALOGUE_CUTOFF:
            continue
        meta = ligands.get((r["pdb"], r["comp"]))
        if meta is None or not meta.get("smiles"):
            continue
        try:
            d_sup = float(r["d_ser135"])
            d_own = float(r["d_nearest_copy"])
        except (TypeError, ValueError):
            continue
        # The superposed position is only meaningful if the ligand really sits at
        # the site of the chain that was aligned.
        if d_sup - d_own > COPY_TOLERANCE:
            continue
        pool.append(dict(pdb=r["pdb"], comp=r["comp"], smiles=meta["smiles"],
                         x=float(r["x"]), y=float(r["y"]), z=float(r["z"]),
                         released=released, site=r.get("site_class", "")))
    return pool


def analogues_for(target_pdb: str, smiles: str, pool: list[dict]) -> list[dict]:
    from rdkit import DataStructs
    tgt_fp = _fp(smiles)
    tgt_conn = _connectivity(smiles)
    tgt_scaf = _scaffold(smiles)
    if tgt_fp is None:
        return []
    seen, scored = set(), []
    for cand in pool:
        if cand["pdb"] == target_pdb:
            continue
        conn = _connectivity(cand["smiles"])
        if conn is None or conn == tgt_conn or conn in seen:
            continue
        if tgt_scaf and _scaffold(cand["smiles"]) == tgt_scaf:
            continue
        fp = _fp(cand["smiles"])
        if fp is None:
            continue
        sim = DataStructs.TanimotoSimilarity(tgt_fp, fp)
        if sim < TANIMOTO_MIN:
            continue
        scored.append((sim, conn, cand))
    scored.sort(key=lambda s: (-s[0], s[2]["pdb"], s[2]["comp"]))
    out = []
    for sim, conn, cand in scored:
        if conn in seen:
            continue
        seen.add(conn)
        out.append(dict(cand, similarity=sim))
        if len(out) == ANALOGUE_MAX:
            break
    return out


# --------------------------------------------------------------------------
# phase: prep
# --------------------------------------------------------------------------

def _validity(job):
    """PoseBusters + CIP on a serialized sample, recomputed locally. No scorer."""
    import stereocheck
    from select_poses import cif_to_pdb, posebusters_pass
    from verify_submission import pose_in_ref_order

    target, seed, sample, cif, smiles = job
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / f"{seed}_{sample}.pdb"
        if cif_to_pdb(ROOT / cif, path) is None:
            return dict(target=target, seed=seed, sample=sample, cif=cif,
                        pb=0, stereo_issue="convert_failed", cx="", cy="", cz="",
                        ca_rmsd="", nalign="")
        pb = int(posebusters_pass(str(path), smiles))
        pose = pose_in_ref_order(str(path), smiles)
        issue = ("mapping_failed" if pose is None
                 else "|".join(stereocheck.verify(pose, smiles)[1]))
        placed = to_frame(str(path))
        if placed is None:
            return dict(target=target, seed=seed, sample=sample, cif=cif, pb=pb,
                        stereo_issue=issue or "", cx="", cy="", cz="",
                        ca_rmsd="", nalign="")
        cen = placed["lig"].mean(0)
        return dict(target=target, seed=seed, sample=sample, cif=cif, pb=pb,
                    stereo_issue=issue or "", cx=float(cen[0]), cy=float(cen[1]),
                    cz=float(cen[2]), ca_rmsd=round(placed["ca_rmsd"], 3),
                    nalign=placed["nalign"])


def _incumbent_row(t):
    placed = to_frame(t["pose"])
    if placed is None:
        return dict(target=t["target"], cx="", cy="", cz="")
    cen = placed["lig"].mean(0)
    return dict(target=t["target"], cx=float(cen[0]), cy=float(cen[1]),
                cz=float(cen[2]))


def _support(cx, cy, cz, analogues) -> float | None:
    import numpy as np
    if not analogues or cx == "":
        return None
    cen = np.array([float(cx), float(cy), float(cz)])
    near = sum(1 for a in analogues
               if np.linalg.norm(cen - np.array([a["x"], a["y"], a["z"]])) <= SERIES_RADIUS)
    return near / len(analogues)


def _displacement(pdb_a: str, pdb_b: str, smiles: str) -> float:
    """Symmetry-aware ligand RMSD between two poses, both put in the 29HN frame.

    Both arguments must already be serialized PDBs with the ligand named LIG;
    candidate CIFs are converted by the caller.
    """
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign
    from verify_submission import pose_in_ref_order

    mols = []
    for p in (pdb_a, pdb_b):
        placed = to_frame(p)
        pose = pose_in_ref_order(p, smiles)
        if placed is None or pose is None:
            return float("inf")
        m = Chem.RemoveHs(pose)
        conf = m.GetConformer()
        if conf.GetNumAtoms() != len(placed["lig"]):
            return float("inf")
        for i, xyz in enumerate(placed["lig"]):
            conf.SetAtomPosition(i, xyz.tolist())
        mols.append(m)
    try:
        return float(rdMolAlign.CalcRMS(mols[0], mols[1]))
    except Exception:
        return float("inf")


def prep(nproc: int) -> None:
    import loo_common as common

    targets = {t["target"]: t for t in common.targets()}
    if len(targets) != 114:
        sys.exit(f"expected 114 LOO targets, found {len(targets)}")
    base = {r["target"]: r for r in read(BASELINE)}
    hac = {(r["pdb"], r["comp"]): int(float(r["hac"])) for r in read(LIGANDS)
           if r.get("hac")}

    samples = defaultdict(list)
    for r in read(PER_SAMPLE):
        samples[r["target"]].append(r)
    if set(samples) != set(targets):
        sys.exit("per-sample archive does not match the LOO cohort")

    jobs = []
    for t, rows in samples.items():
        if len(rows) != 25:
            sys.exit(f"{t}: expected 25 samples, found {len(rows)}")
        for r in sorted(rows, key=lambda x: x["cif"]):
            jobs.append((t, r["seed"], r["sample"], r["cif"], targets[t]["smiles"]))

    print(f"recomputing validity and frame placement for {len(jobs)} samples "
          f"on {nproc} processes ...", flush=True)
    with Pool(nproc) as pool:
        cand = pool.map(_validity, jobs, chunksize=4)
    with Pool(min(nproc, 8)) as pool:
        incumbents = {r["target"]: r
                      for r in pool.map(_incumbent_row, list(targets.values()))}

    pool_rows = analogue_pool()
    print(f"analogue pool: {len(pool_rows)} public ligand copies "
          f"released by {ANALOGUE_CUTOFF}", flush=True)

    analogue_sets, notes = {}, {}
    for t, meta in targets.items():
        pdb = t.split("_")[0]
        found = analogues_for(pdb, meta["smiles"], pool_rows)
        if len(found) < ANALOGUE_MIN:
            notes[t] = f"abstain_{len(found)}_analogues"
            analogue_sets[t] = []
        else:
            analogue_sets[t] = found
            notes[t] = ";".join(f"{a['pdb']}:{a['comp']}:{a['similarity']:.2f}"
                                for a in found)

    for r in cand:
        r["support"] = _support(r["cx"], r["cy"], r["cz"], analogue_sets[r["target"]])
    save(CAND_CSV, cand)

    by_target = defaultdict(list)
    for r in cand:
        by_target[r["target"]].append(r)

    choices = []
    for t, meta in sorted(targets.items()):
        comp = meta["comp"]
        heavy = hac.get((t.split("_")[0], comp))
        inc = incumbents[t]
        inc_support = _support(inc["cx"], inc["cy"], inc["cz"], analogue_sets[t])
        row = dict(target=t, comp=comp, heavy_atoms=heavy if heavy is not None else "",
                   incumbent_valid=base[t]["valid"], n_analogues=len(analogue_sets[t]),
                   analogues=notes[t],
                   incumbent_support="" if inc_support is None else round(inc_support, 4),
                   decision="keep", chosen_cif="", chosen_support="",
                   displacement="", n_eligible=0, reason="")

        if heavy is None:
            row["reason"] = "no_heavy_atom_count"
        elif heavy > FRAGMENT_HAC:
            row["reason"] = "not_a_fragment"
        elif base[t]["valid"] != "1":
            row["reason"] = "incumbent_invalid"
        elif not analogue_sets[t]:
            row["reason"] = notes[t]
        elif inc_support is None:
            row["reason"] = "incumbent_unplaceable"
        else:
            proposals = [r for r in by_target[t]
                         if r["pb"] == 1 and not r["stereo_issue"]
                         and r["support"] is not None
                         and r["support"] >= inc_support + SUPPORT_GAIN]
            row["n_eligible"] = len(proposals)
            if not proposals:
                row["reason"] = "no_proposal_clears_gain"
            else:
                from select_poses import cif_to_pdb
                with TemporaryDirectory() as tmp:
                    for k, p in enumerate(proposals):
                        serialized = cif_to_pdb(ROOT / p["cif"], Path(tmp) / f"p{k}.pdb")
                        p["_disp"] = (float("inf") if serialized is None else
                                      _displacement(meta["pose"], str(serialized),
                                                    meta["smiles"]))
                    proposals.sort(key=lambda p: (-p["support"], p["_disp"], p["cif"]))
                pick = proposals[0]
                row.update(decision="switch", chosen_cif=pick["cif"],
                           chosen_support=round(pick["support"], 4),
                           displacement=round(pick["_disp"], 3),
                           reason="series_support")
        choices.append(row)

    save(CHOICE_CSV, choices)
    n_frag = sum(1 for r in choices if r["heavy_atoms"] != "" and
                 int(r["heavy_atoms"]) <= FRAGMENT_HAC)
    print(f"\nfragments (<= {FRAGMENT_HAC} heavy atoms)      {n_frag}")
    print(f"eligible, analogues available        "
          f"{sum(1 for r in choices if r['n_analogues'] >= ANALOGUE_MIN and r['reason'] not in ('not_a_fragment', 'incumbent_invalid', 'no_heavy_atom_count'))}")
    print(f"switches proposed                    "
          f"{sum(1 for r in choices if r['decision'] == 'switch')}")
    print(f"\nwrote {CAND_CSV.name} and {CHOICE_CSV.name}")


# --------------------------------------------------------------------------
# phase: score
# --------------------------------------------------------------------------

def _hit(rmsd, pli, pb, stereo_issue) -> int:
    """Same success definition as the audit: geometry AND PoseBusters AND CIP.

    `pb` arrives as a string when it is read back from the candidate CSV, so it is
    normalised here rather than compared to an int.
    """
    try:
        r, p = float(rmsd), float(pli)
    except (TypeError, ValueError):
        return 0
    if r != r or p != p:
        return 0
    return int(int(pb) == 1 and not stereo_issue and 0 <= r < 1.5 and 0.8 < p <= 1)


def score() -> None:
    import loo_common as common

    choices = read(CHOICE_CSV)
    cand = {(r["target"], r["cif"]): r for r in read(CAND_CSV)}
    base = {r["target"]: r for r in read(BASELINE)}
    arch = {(r["target"], r["cif"]): r for r in read(PER_SAMPLE)}
    targets = {t["target"]: t for t in common.targets()}

    # Guard the join: the success definition used here must reproduce the archive's
    # own label on every incumbent, or the two sides are not comparable.
    wrong = [t for t, b in base.items()
             if _hit(b["rmsd"], b["pli"], b["pb"], b["stereo_issue"]) != int(b["current"])]
    if wrong:
        sys.exit(f"success definition disagrees with the archive on {len(wrong)} "
                 f"incumbents: {wrong[:5]}")

    rows = []
    for c in choices:
        t = c["target"]
        b = base[t]
        before = int(b["current"])
        if c["decision"] == "switch":
            a = arch[(t, c["chosen_cif"])]
            v = cand[(t, c["chosen_cif"])]
            after = _hit(a["BiSyRMSD"], a["LDDT_PLI"], v["pb"], v["stereo_issue"])
            after_rmsd, after_pli = a["BiSyRMSD"], a["LDDT_PLI"]
        else:
            after, after_rmsd, after_pli = before, b["rmsd"], b["pli"]
        rows.append(dict(c, scaffold=_scaffold(targets[t]["smiles"]),
                         before=before, after=after,
                         before_rmsd=b["rmsd"], after_rmsd=after_rmsd,
                         before_pli=b["pli"], after_pli=after_pli,
                         outcome=("fix" if after > before else
                                  "loss" if after < before else
                                  "neutral_switch" if c["decision"] == "switch"
                                  else "unchanged")))
    save(SCORE_CSV, rows)

    switches = [r for r in rows if r["decision"] == "switch"]
    fixes = [r for r in rows if r["outcome"] == "fix"]
    losses = [r for r in rows if r["outcome"] == "loss"]
    before_n = sum(r["before"] for r in rows)
    after_n = sum(r["after"] for r in rows)

    print(f"cohort                       {len(rows)}")
    print(f"incumbent successes          {before_n}/{len(rows)}")
    print(f"after series-support rule    {after_n}/{len(rows)}")
    print(f"switches                     {len(switches)}")
    print(f"  fixes                      {len(fixes)}  "
          f"{[r['target'] for r in fixes]}")
    print(f"  losses                     {len(losses)}  "
          f"{[r['target'] for r in losses]}")
    print(f"  neutral                    "
          f"{sum(1 for r in switches if r['outcome'] == 'neutral_switch')}")

    frag = [r for r in rows if r["heavy_atoms"] != ""
            and int(r["heavy_atoms"]) <= FRAGMENT_HAC]
    print(f"\nfragment subset              {len(frag)}: "
          f"{sum(r['before'] for r in frag)} -> {sum(r['after'] for r in frag)}")

    f, b_, p, n = common.mcnemar_exact({r["target"]: bool(r["before"]) for r in rows},
                                       {r["target"]: bool(r["after"]) for r in rows})
    print(f"\nexact McNemar                fixes {f}, losses {b_}, p = {p:.4f}, n = {n}")

    groups = defaultdict(list)
    for r in rows:
        groups[r["scaffold"] or "_acyclic"].append(r)
    keys = sorted(groups)
    rng = random.Random(SEED)
    deltas = []
    for _ in range(BOOTSTRAP):
        picked = [groups[rng.choice(keys)] for _ in keys]
        flat = [r for g in picked for r in g]
        if not flat:
            continue
        deltas.append(100.0 * (sum(r["after"] for r in flat)
                               - sum(r["before"] for r in flat)) / len(flat))
    deltas.sort()
    lo = deltas[int(0.025 * len(deltas))]
    hi = deltas[int(0.975 * len(deltas)) - 1]
    point = 100.0 * (after_n - before_n) / len(rows)
    print(f"scaffold groups              {len(keys)}")
    print(f"net change                   {point:+.2f} pp "
          f"[95% {lo:+.2f}, {hi:+.2f}] from {BOOTSTRAP} resamples, seed {SEED}")
    print(f"\nwrote {SCORE_CSV.name}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=["prep", "score"], required=True)
    ap.add_argument("--nproc", type=int, default=16)
    a = ap.parse_args()
    if a.phase == "prep":
        prep(a.nproc)
    else:
        score()


if __name__ == "__main__":
    main()
