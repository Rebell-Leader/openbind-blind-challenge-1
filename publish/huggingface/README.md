---
license: cc-by-4.0
tags:
  - structural-biology
  - drug-discovery
  - protein-ligand
  - co-folding
  - protenix
  - zika
  - openbind
language:
  - en
---

# OpenBind Blind Challenge 1 — Method Report

**Leaderboard alias:** `Blind_Protein_Master`
**Target:** Zika virus NS2B-NS3 protease, closed conformation (apo reference 29HN), 400 blinded compounds
**Track:** Structure prediction — success requires BiSyRMSD < 1.5 Å **and** lDDT-PLI > 0.8 **and** a full PoseBusters pass
**Proprietary data:** No
**Version:** 2026-12-08b

---

## 1. Summary

One co-folding generator, cached MSAs, geometric mode selection. No template transfer, no
docking, no geometry repair. Each of those was built, measured, and dropped; they are reported
below as negative results, which is most of what this report is for.

```
Protenix 2.0.0, checkpoint protenix_base_20250630_v1.0.0
  → 5 seeds × 5 diffusion samples per compound (25 poses)
  → discard samples failing PoseBusters
  → select the ensemble medoid after CA superposition
  → ship verbatim
```

Two benchmarks are used throughout and are not interchangeable:

- **LOO-114** — 114 leave-one-out targets on the same protein, built from public co-crystal
  ligands. Large enough for paired significance testing.
- **PC-28** — 28 structures released after the model's 2025-06-30 training cutoff. Small, but
  the only honest read on generalisation.

## 2. Inputs and data hygiene

- **Protein:** the bicistronic NS2B (46 aa) / NS3 (168 aa) construct, identical for all 400.
- **MSA:** searched **once** and cached (NS3 2,269 sequences, NS2B 166), supplied to every job
  via `pairedMsaPath` / `unpairedMsaPath`. This turns a ~20-minute per-compound MSA search into
  an ~11-second model forward, and was the single biggest throughput decision: 400 compounds ×
  25 samples finishes in 8 h 12 m on one GPU.
- **Ligands:** the released SMILES, unmodified.
- **Leakage control:** no structure of the target with any challenge ligand was used.
  Diamond/Fragalysis was deliberately not consulted, because the challenge's own withheld
  structures were collected there. Every external source was screened by first-block InChIKey
  against the 400 before use (PDB: 0 matches).

## 3. Pose selection

Diffusion samples each emerge in their own global frame, so ligand coordinates are only
comparable after superposing protein CA atoms onto a common reference. Among samples passing
PoseBusters, we take the one whose ligand is closest on average to all the others — the medoid.

Restrained minimisation is applied **only** to poses that already fail PoseBusters, where the
score is zero regardless. It rescued 7 of 10 at a median 0.128 Å shift. Applying it more broadly
cost ~0.96 Å of BiSyRMSD and is not used.

## 4. What we measured and rejected

| lever | result | verdict |
|---|---|---|
| Template transfer from analogue co-crystals | 38.6% vs Protenix 73.7% on the same LOO-114 targets; Protenix wins in every similarity band | rejected |
| Template transfer + protein-field restrained minimisation | 42.1% vs 38.6% plain (p = 0.22); still 48/114 vs Protenix 84/114, p < 0.0001 | rejected |
| Extending the template pool (357 corpus entries + 276 RCSB hits) | pool 172 → 178 components, **zero** change at every threshold | rejected |
| OpenBind-0 as a second generator | 3/28 vs Protenix 7/28 on PC-28; compounds only it solves: **0** (strict subset) | rejected |
| DiffDock-L blind docking | rank-1 0/28; best-of-25 **oracle** 2/28, still below Protenix | rejected |
| Sampling depth 25 → 100 | the correct pose is a minority in 12/12 recoverable cases; the medoid tracks the majority | rejected on mechanism |
| Six selector families (§5) | none beats the medoid | rejected |
| PoseBusters repair as an end in itself | our successes already equal our BiSyRMSD passes | not a lever |
| Inference settings (recycles 10 → 20, diffusion steps 200 → 400) | 84/114 vs 82/114; fixes 5, breaks 3, exact McNemar p = 0.73 | rejected |
| Pooling both inference settings (50 samples) | 83/114 — worse than either arm alone | rejected |

## 5. The selection ceiling — our main negative result

Scoring **every** sample rather than only the selected one: the shipped medoid reaches 84/114
(73.7%), while a perfect selector over the identical samples reaches 96/114 (84.2%).
**12 of 30 failures already contain a sample that would pass all three gates.**

Nothing we tried recovers that headroom:

| selector | LOO-114 |
|---|---|
| medoid (shipped) | 84 |
| Protenix `ranking_score` | 84 |
| Protenix `iptm` | 83 |
| smina / Vina affinity | 82 |
| ligand burial | 82 |
| ligand pLDDT | 80 |
| analogue-template proximity | 78 |
| 18-feature GBM over all of the above, out-of-fold, GroupKFold by target | 81 |

Within-target rank correlation with BiSyRMSD is ~0.14 for Protenix confidence and **−0.02** for
the Vina score. smina looks informative *across* targets (mean affinity −7.10 kcal/mol for
correct poses vs −4.42 for incorrect) purely because larger ligands both score better and are
easier; within a single ligand's own ensemble it carries no signal at all.

Per target, correctness is bimodal: where the medoid succeeds, a median 94% of samples are
correct; where it fails, 0%. The model is confidently right or confidently wrong. The remaining
headroom is not reachable by re-ranking, and not by drawing more samples.

## 6. Inference settings move the mode but do not pay

Doubling pairformer recycles and diffusion steps genuinely changes where the ligand is placed:
15.6% of previously failing targets flip to success. It also breaks 3.7% of previously
succeeding ones. Because no available signal identifies which compounds are failing (§5), the
change can only be applied blanket, and the two rates nearly cancel — net +2 of 114, p = 0.73.
We kept the baseline setting.

## 7. Secondary binding sites — a floor we did not clear

Site-mapping 199 public ZIKV protease entries: 19% of fragment ligands sit more than 12 Å from
the nearest Ser135-OG, versus 0% of larger ligands. Extrapolated, roughly 14 of the 400
compounds — all fragments — are expected at genuine secondary sites.

Three independent generators score **0/11** on the secondary-site references: Protenix,
OpenBind-0, and DiffDock-L even with an oracle over its samples. Across all 10,000 samples of
the 400-compound production run, no fragment produced a single pose beyond 12 Å. We treat this
as a permanent ~3.5% loss rather than an addressable gap, and we think it is the most
interesting failure mode in this challenge.

## 8. Independent corroboration

Three of the negatives above have since been reproduced by others, which we note because a
single group's negative result is weak evidence.

- **Boltz-2 zero-shot is not competitive on this target.**
  [Golden_Eagle](https://huggingface.co/John-Burden/Open_Fold_Challenge) measured 24.4% rank-0
  on a 41-complex benchmark; [KR LAB Bio](https://huggingface.co/krho/openbind-bc1-method-report)
  measured 10.7% on a fragment probe; zhangzhan394340606 evaluated and discarded it; the
  organisers' own `baseline-boltz2` sits near the bottom of the live board.
- **Selection is a dead end.** Across seven co-folding models, confidence-based selection was
  found to give little improvement over choosing a sample at random, with about three-quarters
  of structures either always correct or always incorrect
  ([arXiv:2611.27058](https://arxiv.org/abs/2611.27058)) — the same bimodality reported in §5.
- **Local gains need not transfer.** KR LAB Bio report +5.2 points in backtest against +0.5 on
  the live set. That is why our standing submission is only replaced by a candidate clearing
  exact McNemar p < 0.05 on LOO-114, and why we did not chase small backtest wins.

Conversely: template transfer with protein-aware minimisation underpins Golden_Eagle's entry and
KR LAB Bio's pipeline A. Our finding that it loses to Protenix co-folding on post-cutoff
compounds (48/114 vs 84/114) is consistent with KR LAB Bio's own head-to-head, where co-folding
beat their pipeline A 9 to 5 on 24 post-cutoff structures. The disagreement is about weighting,
not direction.

## 9. Stereochemistry — the largest single defect we found

PoseBusters `dock` mode does not compare stereochemistry against the reference, and a co-folding
model will happily invert a stereocentre without moving the ligand centroid far enough for an
RMSD criterion to notice. On this challenge set that is not a corner case:

| | count | of 400 |
|---|---|---|
| compounds with a defined tetrahedral stereocentre | 84 | 21.0% |
| with defined double-bond stereo | 1 | 0.3% |
| our submitted pose stereochemically correct | 38 | 9.5% |
| our submitted pose **inverted** | 36 | 9.0% |
| centre too near-planar for a CIP code to be assigned from 3D | 10 | 2.5% |

**36 of the 85 stereocentres the model was given came out inverted — 42%.**

It is a mode error, not sampling noise. Across 25 samples per compound, 30 of the 46 affected
compounds contain no stereochemically correct sample at all, which is the same confidently-right
or confidently-wrong behaviour reported in §5.

Re-selecting the pose from the stereochemically correct subset of the existing samples — same
rule as production, PoseBusters filter then ensemble medoid after CA superposition — recovers 14
compounds:

| | original | stereo-corrected |
|---|---|---|
| correct | 38 | 52 |
| inverted | 36 | 25 |
| undetermined | 10 | 7 |

Median ligand centroid shift for a swapped pose is 0.15 Å, so in nearly every case this is the
same binding mode with the chirality fixed. The remaining 32 compounds cannot be repaired from
the sample pool and would need either chirality-restrained minimisation or a different generator.

Anyone benchmarking co-folding for pose prediction should measure this separately. A geometric
success criterion plus PoseBusters `dock` will score an inverted stereocentre as a success.

## 10. Submission packages

| package | md5 | contents |
|---|---|---|
| `submission_protenix25_2026-11-05.zip` | `d63a65995717fdabb7656f48ebc1e873` | the originally scored entry |
| `submission_protenix25_stereo_2026-12-08.zip` | `1a16829c33c709b6c7aa5984d39e7c3a` | 14 stereo-corrected poses, plus bond-order CONECT throughout |

All 400 PDBs in both: chain A = NS2B (46 residues), chain B = NS3 (168 residues), chain C =
ligand as residue `LIG`. Both pass the challenge's `validation/structure_validation.py` with
zero errors and PoseBusters at 397/400.

The CONECT addition is independent of the stereochemistry fix and changes no coordinates. A PDB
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

## 11. Reproducibility notes

- **Protenix 2.0.0 CLI:** the subcommand is `pred`, the sampling-depth flag is `--sample`, and
  `-n/--model_name` must be given explicitly — the default resolves to a *different* checkpoint
  (`protenix_base_default_v1.0.0`) than the one used here.
- `LAYERNORM_TYPE=native` is required when building without a CUDA toolchain.
- **Local scoring** used OpenStructure 2.12.0 and PoseBusters 0.6.5. A self-control of reference
  structures against themselves gives 28/28 success, mean BiSyRMSD 0.0000, lDDT-PLI 1.0000.
- Code is not public, but the pipeline is a dozen short scripts (query generation, pose
  selection, local scoring, submission packaging, and one script per rejected lever). Available
  on request.

## 12. Limitations

- One generator. We rejected the alternatives on measurement rather than principle, but a
  consensus of two good generators was never available to us, since every second generator we
  tried was a strict subset of Protenix on the same targets.
- The LOO-114 benchmark is built from public co-crystals and therefore sits inside the model's
  training distribution. PC-28 corrects for that but is small; most of our significance testing
  rests on the easier benchmark, and §8 is a reminder that such gains can fail to transfer.
- Fragments remain the weak class, both at the active site and entirely at secondary sites (§7).
- Target-specific fine-tuning is the one lever we did not finish. We judged it the only
  remaining untested direction, and we cannot report on it.
- Stereochemistry (§9) was found late. Had we filtered samples on chirality from the start,
  the production run would have selected differently for 46 compounds rather than 14, and we
  would have known to weight the sample pool towards correct centres.
