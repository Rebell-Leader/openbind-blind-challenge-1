# Local scorer and first measured pipeline baseline

Date 2026-11-04. Interim deadline 2026-11-11, final close 2026-12-16.

## 1. The scorer is up and exact

`scripts/score_local.py` reproduces the challenge backend rule
(`refs/scoring_backend/evaluate_predictions.py`):

- OpenStructure 2.12.0 `SCRMSDScorer` (BiSyRMSD + LDDT-LP) and `LDDTPLIScorer` (LDDT-PLI),
  same ligand-assignment and tie-break order as the backend.
- PoseBusters 0.6.5 in `dock` config, `mol_pred` = ligand, `mol_true` = SMILES template,
  `mol_cond` = protein. `POSEBUSTERS_MAX_FAILURES = 0`: any failed check zeroes the scores
  and sets BiSyRMSD to the 20 Å penalty.
- Success = BiSyRMSD < 1.5 **and** LDDT-PLI > 0.8 **and** PoseBusters clean.

Environment: conda env **`obscore`** (openstructure 2.12.0, posebusters 0.6.5, rdkit, gemmi,
MDAnalysis for the organisers' validator).

**Self-control**: scoring each benchmark reference against itself gives success 28/28,
mean BiSyRMSD 0.0000, mean LDDT-PLI 1.0000, PoseBusters clean 28/28. The harness measures zero
when the answer is exact, and the crystal ligands themselves all pass PoseBusters.

## 2. The held-out benchmark

`scripts/build_benchmark.py` → `data/benchmark/` : 28 liganded ZIKV NS2B-NS3 protease entries
released **after the 2025-06-30 model cutoff**, each written as protein + one ligand renamed `LIG`.

Composition — **deliberately hard, and not representative of the 400**: 21 remote-site,
2 peripheral, 5 active-site references; 21 of 28 ligands are fragments (≤17 atoms).
Any number from this set is a stress test of the failure mode that decides the challenge,
**not** an estimate of the 400-compound score.

## 3. The generator

Protenix 2.0.0, checkpoint `protenix_base_20250630_v1.0.0` (shares OpenBind-0's data cutoff),
5 seeds × 5 samples = 25 poses per compound.

Two setup notes worth keeping:

- Protenix JIT-builds a fused layer-norm CUDA kernel and there is no `nvcc` on this machine.
  Setting **`LAYERNORM_TYPE=native`** selects the OpenFold layer norm instead — supported,
  no toolkit needed. Also prepend torch's bundled NVIDIA libs to `LD_LIBRARY_PATH`.
- The two protein chains are identical for all 400 compounds, so the MSA is searched **once**
  and cached in `data/msa/{NS2B,NS3}/{pairing,non_pairing}.a3m` (NS3 2,269 sequences,
  NS2B 166), then referenced per chain via `pairedMsaPath`/`unpairedMsaPath`.
  Without this Protenix runs one MSA search per compound — the search dominated the
  first run at ~20 min against ~11 s of model forward time.

Throughput on the local RTX 4080: 28 compounds × 25 poses in 30 min → the 400-compound
run is about **7 hours**.

## 4. What the pipeline scores, and where it loses

Selection: medoid over PoseBusters-passing samples, computed after CA superposition
(`scripts/select_poses.py`). No geometry repair. Median 23 of 25 samples pass PoseBusters.

**Overall on the benchmark: 25.0% (7/28), mean BiSyRMSD 9.90, PoseBusters 28/28 clean.**

Site labels below use the distance to the **nearest** catalytic Ser135 in the reference file
(see §6 — the first version of this table used a single chain and was wrong).

| reference site | n | successes | rate | median BiSyRMSD |
|---|---|---|---|---|
| active (≤8 Å) | 14 | 7 | 50% | 1.39 |
| peripheral (8–12 Å) | 3 | 0 | 0% | 9.80 |
| **genuine secondary (>12 Å)** | **11** | **0** | **0%** | **20.89** |

The split is absolute. The generator succeeds only where the ligand is in an active site, and
**never** on a genuine secondary-site reference — 0 of 11, median BiSyRMSD 20.9 Å, i.e. the ligand is
not merely misplaced, it is in the wrong pocket entirely.

**LDDT-PLI > 0.8 holds on exactly the 7 successes** and PoseBusters is clean on all 28. Neither the
interface gate nor validity costs anything — BiSyRMSD is the whole loss, as on the live leaderboard.

## 5. The ceiling is in the generator, not the selector

Across **all 10,000 samples** of the 400-compound run (`work/sample_sites_400.csv`):

- **14 of 10,000 samples** are placed beyond 12 Å (9,961 within 8 Å, 25 in between);
- those 14 fall in just **3 of 400** compounds (`blind_challenge_054`, `_103`, `_160`),
  each of which still has 20–21 of its 25 samples in the active site;
- **none of the 73 fragments** has a single remote sample;
- remote is never the majority mode for any compound.

And in the delivered submission, **399 of 400 selected poses sit within 8 Å of the catalytic serine**
(1 peripheral, 0 remote).

So the secondary-site mode is **absent from the ensemble**, not merely out-voted by the medoid. No
amount of resampling or smarter selection recovers it — this is a generation-side limitation.
Recovering those compounds requires explicitly proposing poses in the known secondary sites (the
public PanDDA structures give their coordinates) plus a rule for when to prefer them.

Expected size of the prize: 19% of public fragments bind genuine secondary sites, so of the 73 blinded
fragments roughly **14** are unreachable by this pipeline (~7 on the live 200). The 327 non-fragment
compounds are not at risk — 0 of 116 public non-fragment ligands binds away from the active site.

## 6. A correction that changed the conclusion

The first version of this analysis measured every ligand against the catalytic Ser135 of the single
chain used for superposition. 22 of the public structures hold more than one protein copy, and
**14 of 30 apparently remote ligand copies are bound in a second copy's active site**.

This matters because BiSyRMSD superposes the binding site before measuring: a prediction in copy A's
active site scores correctly against a reference in copy B's. It explains what first looked like the
model "finding the ~19–20 Å site" in 4 benchmark cases — those references were active-site binders all
along, and with correct labels the model's genuine secondary-site record is 0 of 11.

Corrected public statistics (`data/derived/public_ligand_sites.csv`, column `d_nearest_copy`):

| | before | after |
|---|---|---|
| active (≤8 Å) | 80% | **88%** |
| remote (>12 Å) | 15% | **8%** |
| fragments remote | 33% | **19%** |
| larger ligands remote | 2.5% | **0%** |

Two benchmark references (8RS6, 9IBY) carry no residue numbered Ser135 and are left unlabelled.

## 7. Submission package

`work/submission_protenix25_2026-11-05.zip` — 400 PDBs, 13.0 MB, ligand residue `LIG`,
**VALID** under the organisers' own validator (`validation/structure_validation.py`).

PoseBusters status of the delivered poses: **397/400 clean**. Ten compounds had no passing sample
among their 25; a restrained MMFF minimisation applied *only* to those (where the backend already
scores zero, so repair cannot lose points) rescued 7 at a median coordinate shift of **0.128 Å** —
an order of magnitude below the 0.96 Å that made blanket repair harmful. The 3 still failing all fail
`minimum_distance_to_protein` — a genuine clash with the protein, which restrained minimisation
cannot fix because the ligand is in the wrong place rather than the wrong conformation. Two of them
(`blind_challenge_025`, `_111`) additionally still fail `non-aromatic_ring_non-flatness`;
`blind_challenge_161` fails the distance check alone. Script: `scripts/rescue_pb_failures.py`; pre-rescue poses kept in
`work/sel_400_pre_rescue/`.

## 8. What this licenses next

1. **Do not** spend effort on PoseBusters, lDDT-PLI or pose refinement.
2. **Do not** spend effort on better selection over Protenix samples — the needed mode is not there.
3. The remaining tractable work is explicit secondary-site pose proposal for fragments only
   (73 compounds, ~14 expected to need it), using the public PanDDA coordinates as the site definitions.
4. Any change is testable in ~35 minutes on the 28-compound benchmark instead of a 12-hour slot.

## Reproduce

```bash
# scorer
python scripts/build_benchmark.py                       # env: boltz2 or obscore
python scripts/score_local.py work/sel_bench --out work/scores_bench_protenix.csv   # env: obscore

# generation (env: protenix; LAYERNORM_TYPE=native, torch libs on LD_LIBRARY_PATH)
python scripts/make_queries.py
protenix pred -i work/queries/benchmark_28.json -o work/pred_bench \
  -n protenix_base_20250630_v1.0.0 -s 101,102,103,104,105 -e 5

# selection + rescue + packaging (env: obscore)
python scripts/select_poses.py work/pred_400 work/sel_400 \
  --smiles-csv data/raw/TEST_BLINDED_400.csv
python scripts/rescue_pb_failures.py work/sel_400 work/pred_400 work/sel_400_selection_report.csv
python scripts/package_submission.py work/sel_400 work/submission_protenix25_2026-11-05.zip
```
