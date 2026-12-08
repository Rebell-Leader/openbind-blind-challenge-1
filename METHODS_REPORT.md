# OpenBind Blind Challenge 1 — Method Report

**Team / username:** `Blind_Protein_Master`
**Target:** Zika virus NS2B-NS3 protease (closed conformation), 400 blinded compounds
**Track:** Structure prediction (BiSyRMSD < 1.5 Å AND lDDT-PLI > 0.8 AND PoseBusters pass)
**Proprietary data:** No   **Open code:** scripts listed below
**Version:** 2026-12-08b (supersedes 2026-11-07; adds E1d, independent corroboration, stereochemistry, and the resubmission note)

## 1. Summary

A single co-folding generator with cached MSAs and geometric mode selection. No template
transfer, no docking, no geometry repair — each of those was tried and measured to be
neutral or harmful, and is reported here as a negative result.

Pipeline: Protenix `protenix_base_20250630_v1.0.0` → 5 seeds × 5 diffusion samples per
compound (25 poses) → discard samples failing PoseBusters → select the ensemble **medoid**
after CA superposition → ship verbatim.

## 2. Inputs

- Protein: the bicistronic NS2B(46 aa)/NS3(168 aa) construct sequences, identical for all
  400 compounds.
- MSA: searched **once** and cached (`NS3` 2,269 sequences, `NS2B` 166), supplied to every
  job via `pairedMsaPath`/`unpairedMsaPath`. This turns a ~20-minute per-compound MSA search
  into an ~11-second model forward and is the single biggest throughput decision —
  400 compounds × 25 samples completes in 8 h 12 m on one GPU.
- Ligands: the released SMILES, unmodified.
- No structure of the target with any challenge ligand was used. Diamond/Fragalysis was
  deliberately **not** consulted, because the challenge's own withheld structures were
  collected there; every external source was screened by first-block InChIKey against the
  400 before use (PDB: 0 matches).

## 3. Pose selection

Diffusion samples each emerge in their own global frame, so ligand coordinates are compared
only after superposing the protein CA atoms onto a common reference. Among samples that pass
PoseBusters, we take the one whose ligand is closest on average to all the others.

Restrained minimisation is applied **only** to poses that already fail PoseBusters, where the
score is zero regardless; it rescued 7 of 10 at a median 0.128 Å shift. Applying it more
broadly was measured to cost ~0.96 Å of BiSyRMSD and is not used.

## 4. What we measured and rejected

All numbers from a 114-target leave-one-out set built on the same protein with public
co-crystal ligands, or from a 28-structure post-cutoff held-out benchmark. Both are stated
where used; they measure different regimes.

| lever | result | verdict |
|---|---|---|
| Template transfer from analogue co-crystals | 38.6% vs Protenix 73.7% on the same 114 targets; Protenix wins every similarity band | rejected |
| Template transfer + protein-field restrained minimisation | 42.1% vs 38.6% plain (p = 0.22); still 48/114 vs Protenix 84/114, p < 0.0001 | rejected |
| Extending the template pool (357 corpus entries + 276 RCSB hits) | pool 172→178 components, **zero** change at every threshold | rejected |
| OpenBind-0 as a second generator | 3/28 vs Protenix 7/28; compounds only it solves: **0** (strict subset) | rejected |
| DiffDock-L blind docking | rank1 0/28; best-of-25 **oracle** 2/28, below Protenix | rejected |
| Sampling depth (25 → 100) | correct pose is a minority in 12/12 recoverable cases; medoid tracks the majority | rejected on mechanism |
| Six selector families (see §5) | none beats the medoid | rejected |
| PoseBusters repair as an end | our successes already equal our BiSyRMSD passes | not a lever |
| Inference settings (recycles 10→20, diffusion steps 200→400) | 84/114 vs 82/114; fixes 5, breaks 3, McNemar p = 0.73 | rejected |
| Pooling both inference settings (50 samples) | 83/114 — better than neither arm | rejected |

## 5. The selection ceiling (our main negative result)

Scoring **every** sample rather than only the selected one shows the shipped medoid reaches
84/114 (73.7%) while a perfect selector over the identical samples reaches 96/114 (84.2%).
**12 of 30 failures already contain a sample that would pass all three gates.**

None of the following recovers it: Protenix `ranking_score` (84), `iptm` (83), smina/Vina
affinity (82), ligand burial (82), ligand pLDDT (80), analogue-template proximity (78), or an
18-feature gradient-boosted combination of all of them evaluated out-of-fold with GroupKFold
by target (81, identical to centrality alone).

Within-target rank correlation with BiSyRMSD is ~0.14 for Protenix confidence and **−0.02**
for the Vina score. smina appears informative across targets (mean affinity −7.10 kcal/mol for
correct poses vs −4.42 for incorrect) purely because larger ligands both score better and are
easier — within a single ligand's ensemble it carries no signal.

Per target, correctness is bimodal: where the medoid succeeds, a median 94% of samples are
correct; where it fails, 0%. The model is confidently right or confidently wrong, and the
remaining headroom is not reachable by re-ranking or by drawing more samples.

## 5b. Inference settings move the mode but do not pay

Doubling pairformer recycles and diffusion steps genuinely changes where the ligand is
placed — 15.6% of previously failing targets flip to success — but it also breaks 3.7% of
previously succeeding ones. Because no available signal identifies which compounds are
failing (§5), the change can only be applied blanket, and the two rates nearly cancel:
net +2 of 114, p = 0.73. We kept the baseline setting.

## 6. Secondary binding sites

Roughly 14 of the 400 compounds (all fragments) are expected at genuine secondary sites, from
site-mapping 199 public ZIKV protease entries: 19% of fragment ligands sit >12 Å from the
nearest Ser135-OG, versus 0% of larger ligands. Three independent generators score **0/11** on
the secondary-site references — Protenix, OpenBind-0, and DiffDock-L even with an oracle over
its samples. Across all 10,000 samples of the 400-compound run, no fragment produced a single
pose beyond 12 Å. We treat this as a permanent ~3.5% loss rather than an addressable gap.

## 6b. Independent corroboration

Three findings reported here as negatives have since been reproduced by others.

- **Boltz-2 zero-shot is not competitive on this target.** Golden_Eagle measured 24.4% rank-0
  on a 41-complex benchmark, KR LAB Bio 10.7% on a fragment probe, and the organisers' own
  baseline-boltz2 sits at the bottom of the live board. zhangzhan394340606 evaluated and
  discarded it.
- **Selection is a dead end.** Across seven co-folding models, confidence-based selection was
  found to give little improvement over random choice, with about three-quarters of structures
  either always correct or always incorrect (arXiv:2611.27058) - the same bimodality reported
  in section 5.
- **Local gains do not transfer.** KR LAB Bio report +5.2 points in backtest against +0.5 on
  the live set, which is why the standing submission here is held unless a candidate clears
  exact McNemar p < 0.05 on the 114-target set.

Conversely, template transfer with protein-aware minimisation is the basis of Golden_Eagle's
entry and of KR LAB Bio's pipeline A; both sit at 72.5%. Our measurement that it loses to
Protenix co-folding on post-cutoff compounds (48/114 vs 84/114) is consistent with KR LAB Bio's
own head-to-head, where co-folding beat their pipeline A 9 to 5 on 24 post-cutoff structures.

## 6c. Stereochemistry — the largest single defect we found

Protenix gets stereocentres wrong often enough to matter, and PoseBusters `dock` mode does not
catch it. On this challenge set:

| | count | of 400 |
|---|---|---|
| compounds with a defined tetrahedral stereocentre | 84 | 21.0% |
| with defined double-bond stereo | 1 | 0.3% |
| submitted pose stereochemically correct | 38 | 9.5% |
| submitted pose **inverted** | 36 | 9.0% |
| centre too near-planar for a CIP code to be assigned from 3D | 10 | 2.5% |

**36 of the 85 stereocentres the model was given came out inverted — 42%.** It is a mode error
rather than sampling noise: across 25 samples per compound, 30 of the 46 affected compounds
contain no stereochemically correct sample at all. This is consistent with the bimodality in §5
— the model is confidently right or confidently wrong — and it is the one failure mode that a
geometric success criterion can miss entirely, since an inverted centre need not move the ligand
centroid far.

Re-selecting the pose from the stereochemically correct subset of the existing samples, using the
identical rule as the production pipeline (PoseBusters filter, then ensemble medoid after CA
superposition), recovers 14 compounds:

| | original | stereo-corrected |
|---|---|---|
| correct | 38 | 52 |
| inverted | 36 | 25 |
| undetermined | 10 | 7 |

Median ligand centroid shift for a swapped pose is 0.15 Å, so in almost every case this is the
same pose with the stereocentre fixed rather than a different binding mode. The remaining 32
compounds cannot be repaired from the sample pool.

## 6d. Submitted packages

| package | md5 | contents |
|---|---|---|
| `submission_protenix25_2026-11-05.zip` | `d63a65995717fdabb7656f48ebc1e873` | the originally scored entry |
| `submission_protenix25_stereo_2026-12-08.zip` | `1a16829c33c709b6c7aa5984d39e7c3a` | 14 stereo-corrected poses, plus bond-order CONECT throughout |

All 400 PDBs in both: chain A = NS2B (46 res), chain B = NS3 (168 res), chain C = ligand as
residue `LIG`. Both pass the challenge's `validation/structure_validation.py` with zero errors
and PoseBusters at 397/400.

The CONECT addition is separate from the stereochemistry fix and changes no coordinates. A PDB
carries no bond orders, so a ligand written straight from a co-folding model leaves its chemistry
to whatever reads it. Read with no SMILES template, our original ligands perceive as fully
saturated — aromatic rings become aliphatic, the amide carbonyl an alcohol:

| ligand read from the PDB with no SMILES template | original | with bond-order CONECT |
|---|---|---|
| reproduces the challenge SMILES exactly | 0 / 400 | 350 / 400 |
| recovers the correct aromaticity | 1 / 400 | 400 / 400 |
| PoseBusters `dock` pass (100 sampled) | 49 / 100 | 99 / 100 |

Connectivity-only CONECT records change none of this; the bond orders are what matter. We
recommend anyone submitting co-folded complexes in PDB format write them.

## 7. Reproducibility notes

- Protenix 2.0.0: the subcommand is `pred`, the depth flag is `--sample`, and `-n/--model_name`
  must be given explicitly — the default resolves to a *different* checkpoint
  (`protenix_base_default_v1.0.0`) than the one used here.
- `LAYERNORM_TYPE=native` is required without a CUDA toolchain.
- Scoring uses OpenStructure 2.12.0 and PoseBusters 0.6.5; a self-control of reference
  structures against themselves gives 28/28 success, mean BiSyRMSD 0.0000, lDDT-PLI 1.0000.

## 8. Code

`select_poses.py`, `score_local.py`, `package_submission.py`, `rescue_pb_failures.py`,
`per_sample_table.py`, `smina_rescore.py`, `score_diffdock.py`, `e1_template_loo.py`,
`e1b_template_loo.py`, `build_benchmark.py`, `make_queries.py`.
