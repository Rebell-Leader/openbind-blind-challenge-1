# OpenBind Blind Challenge 1 — Method Report

**Team / username:** `avaliev` (formerly `Blind_Protein_Master`)
**Target:** Zika virus NS2B-NS3 protease (closed conformation), 400 blinded compounds
**Track:** Structure prediction (BiSyRMSD < 1.5 Å AND lDDT-PLI > 0.8 AND PoseBusters pass)
**Proprietary data:** No   **Open code:** scripts listed below
**Version:** 2026-12-15 (supersedes 2026-12-14; rewrites §9 with four rejected experiments
— protein-field refinement, higher-compute inference, cross-family consensus and fragment
selection from public-series support — plus a scoring error found in our own benchmark harness
and a correction to §5. None of it changed the submitted package.)

## 1. Summary

A single co-folding generator with cached MSAs and geometric mode selection, followed by a
chemistry repair stage. No template transfer and no docking — both were tried and measured to
be neutral or harmful, and are reported here as negative results.

Pipeline: Protenix `protenix_base_20250630_v1.0.0` → 5 seeds × 5 diffusion samples per
compound (25 poses) → discard samples failing PoseBusters → select the ensemble **medoid**
after CA superposition → **chirality-constrained re-embedding of every defective stereocentre,
restrained to the selected pose** → protein-field declash of any remaining clash → verify and
ship.

The repair stage is the substantive result. Protenix places ligands in the right site
(lDDT-LP 0.968) but gets stereochemistry wrong at roughly half the centres it is given, and no
selection rule can fix a defect present in every sample. Rebuilding the centre rather than
choosing a different sample took the live score from 63.0% to 70.0% — seven points, at zero GPU
cost, from a stage that is pure RDKit.

As of 2026-12-14 the entry stands at **70.5%** (141/200) with package E, rank 25, and the
submission bot reports no rejected compounds. Successes equal BiSyRMSD passes exactly, so ligand
geometry — not chemistry and not the interface — is the only remaining gate.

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
score is zero regardless; it rescued 7 of 10 at a median 0.128 Å shift. Applying the same
ligand-only minimisation to poses that already **pass** was measured to cost ~0.96 Å of
BiSyRMSD for no benefit, so blanket geometry repair is not used. That measurement is about the
ligand-only variant; a tighter protein-field variant with bounded position restraints is
untested and is the open question in §9.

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
| Blanket ligand-only geometry repair of passing poses | costs ~0.96 Å of BiSyRMSD for no benefit | rejected |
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

A third, independent measurement now agrees. Muj-Yousufi (73.0%, Boltz-2 with pocket
conditioning plus a holo MCS tether) report a leave-one-out benchmark of 14 2025 RCSB crystals
in which the tether arm alone reaches **3/14 (21.4%)** under 1.5 Å with a PoseBusters pass,
median 2.31 Å. That is below our 38.6% for the same class of method, on a different
implementation and a different benchmark. Template transplantation is now the most-replicated
negative result in this challenge, and it is still in the pipelines of three entrants above us.

**On what can be learned from the leaderboard.** Of the entrants above us on 2026-12-14, only
four have published anything: zhangzhan394340606 (77.5%), Muj-Yousufi (73.0%), KR LAB Bio
(72.5%) and Golden_Eagle (72.5%). The top seven, from 83.0% down to 77.5%, have disclosed no
method at all. Any claim about "what the winners did" in this challenge is, at the time of
writing, unfalsifiable.

The one idea in those reports we could not test and would want to: zhangzhan report that
agreement of **at least three independent model families within about 1.2 Å** is a strong
predictor of a correct pose, with OpenBind-0 supplying roughly a third of their final poses.
Every selector we tested (§5) was intra-Protenix, so cross-family agreement is a genuinely
different signal and the only untested one we are aware of. It needs a second and third
generator across all 400 compounds, which we did not have time to produce. Our own
28-compound head-to-head argues against it — OpenBind-0's successes were a strict subset of
Protenix's, so it is wrong where Protenix is wrong — but that test rests on only 14
active-site compounds and is too small to settle the question.

## 6c. Stereochemistry — the largest single defect we found

Protenix gets stereocentres wrong often enough to dominate our score, and PoseBusters `dock`
mode does not catch it. The organisers announced a separate stereochemistry check on 2026-12-08
and rescored every submission; a failure zeroes the whole compound. We had measured the defect
independently, from the outside, before that announcement.

Of the 400 challenge compounds, 84 have a defined tetrahedral stereocentre and 1 has defined
double-bond stereochemistry. The geometry the model produces is sharply bimodal:

| flattest centre, \|chiral volume\| | compounds |
|---|---|
| **flat (< 0.25)** — planar, CIP code not determined by the geometry | 16 |
| 0.25 – 2.0 | 0 |
| **proper sp3 (> 2)** | 68 |

Nothing lies in between. The model either builds a proper tetrahedron or collapses it to
planar, so the failures are two distinct defects of comparable size: genuine inversions, where
the centre is well formed but the wrong hand, and flattened centres, which are not stereocentres
at all and resolve arbitrarily.

This is a mode error, not sampling noise: across 25 samples per compound, 30 of the 46 affected
compounds contain no stereochemically correct sample. It is consistent with the bimodality in
§5 — the model is confidently right or confidently wrong — and it is the one failure mode a
geometric success criterion misses entirely, since an inverted centre need not move the ligand
centroid far.

**Agreement with the organisers' check.** Our audit of the 2026-12-08 package flagged 29
compounds; the organisers' submission bot reported 29. Split by how well formed the centre is,
the residual disagreement disappears:

| centre quality | compounds | agreed failures | ours only | theirs only |
|---|---|---|---|---|
| proper sp3 (\|vol\| > 2) | 68 | 21 | 0 | 0 |
| near-planar (\|vol\| < 0.25) | 16 | 5 | 2 | 2 |

On every compound whose stereocentre is actually tetrahedral the two checks agree without
exception. All disagreements sit on degenerate centres, where neither answer is determined by
the coordinates. That also means a further 9 compounds were passing on a centre that could
resolve either way on any rescore — unearned passes, and part of the exposure.

**A correction to how those nine were described.** They were first called "passing on a coin
flip", which implies the CIP label was right and only the geometry shaky. Re-read with the
stricter checker of §6e, two of them (`blind_challenge_267`, `_340`) have a label that reads
*wrong*, not merely undetermined:

| compound | \|chiral volume\| | CIP from 3D | repair displacement |
|---|---|---|---|
| 183 | 0.1312 | correct label, degenerate | 0.593 Å |
| 210 | 0.1311 | correct label, degenerate | 0.354 Å |
| 225 | 0.1067 | correct label, degenerate | 0.444 Å |
| 267 | 0.0579 | **R → S** | 0.810 Å |
| 340 | 0.0030 | **R → S** | 0.464 Å |

The caveat cuts both ways: at \|volume\| 0.003–0.13 the CIP call is numerically arbitrary, so
these are undetermined rather than wrong, and RDKit happens to resolve two of them against us.
The organisers' scorer could land either way on any rescore. The submission bot reported only
`blind_challenge_381`, so nothing else failed among the ~200 compounds actually scored; 267 and
340 may simply not be in the scored half. Package E removes the ambiguity rather than betting
on it.

## 6d. Repair by chirality-constrained re-embedding

Re-selecting a stereochemically correct pose from the existing sample pool recovers only what
the generator happened to produce, and on a compound whose samples are all degenerate it
produces a pose that looks correct to RDKit and still scores zero. We therefore build the
centre rather than choose it.

For each defective compound: construct the reference topology from the challenge SMILES, which
carries the correct stereochemistry, and transplant the submitted pose coordinates onto it;
free only the atoms within two bonds of the defective centre and pin every other heavy atom to
its submitted position; re-embed with ETKDGv3 and `enforceChirality=True` over 96 seeds; then
minimise under MMFF with tight position restraints on the pinned atoms and fixed extra points
for every protein heavy atom within 6 Å, so the repair cannot push the ligand into the protein.
Keep the candidate with the lowest heavy-atom RMSD to the original pose that comes out both
correct and properly tetrahedral. Widen the free shell to three then four bonds only if that
fails.

The same machinery, with every heavy atom free under a soft restraint and the target separation
ramped until the clash clears, repairs the three remaining `minimum_distance_to_protein`
failures.

All 38 exposed compounds were repaired. Displacement is small and its floor is structural
rather than a search limit — raising the seed count from 24 to 96 changed almost nothing:

| defect | n | median displacement | max |
|---|---|---|---|
| genuine inversion | 21 | 0.366 Å | 1.03 Å |
| flattened centre | 16 | 0.371 Å | 1.03 Å |
| twisted double bond | 1 | — | 0.90 Å |

Because the protein is untouched, ligand displacement is a hard upper bound on the induced
change in BiSyRMSD.

**Measured effect.** Live success rate went from 63.0% to 70.0% (successes 126 → 140 of 200,
PoseBusters successes 181 → 199, lDDT-PLI successes 139 → 153). A ceiling of 69.6% had been
derived beforehand from the published per-entry counts, by assuming repaired compounds convert
at the rate observed among compounds that were not PoseBusters failures; the realised 70.0% is
within half a point of it.

Rank moved 39 → 22 on landing (2026-12-09). By 2026-12-14 the same score sits at rank 29 and the
leader has gone 81.0% → 83.0%: the field resubmitted heavily in the final week, so the rank is a
moving target in a way the success rate is not.

## 6e. An error worth recording

Our first repair of the one double-bond compound (`blind_challenge_381`) made it worse. The
bond was twisted 32.5° out of plane, so RDKit would not assign it at all; the repair set it
planar but on the wrong side, and the organisers' check went from "unassignable" to "assigned,
and wrong" (`stereo_dbond`).

The cause was not the repair but the test that accepted it. Acceptance compared a torsion
against a hand-rolled trans/cis rule that shared assumptions with the repair code, so the
defect passed straight through into a submitted package. Comparing RDKit's bond-stereo enums
directly does not work either: SMILES parsing yields `STEREOE`/`STEREOZ` while
`AssignStereochemistryFrom3D` yields `STEREOCIS`/`STEREOTRANS`, and `AddHs` can reassign which
neighbours count as the stereo atoms, flipping the label.

The replacement (`scripts/stereocheck.py`) asks RDKit to assign CIP labels from the pose's own
3D coordinates and requires every label to match the reference built from the challenge SMILES.
It is independent of the repair path and was calibrated in both directions before use: it
rejects the broken pose and accepts a clean embedding of the same SMILES.

Two further defects in our original audit are documented in `scripts/stereo_audit.py`, now
deprecated: it compared atom indices across molecules whose atom orders need not correspond,
and it never examined double-bond stereochemistry at all. Assigning chirality without explicit
hydrogens also made 10 compounds look "undetermined" when they were not; adding explicit H with
coordinates collapses that category to zero.

## 6f. Submitted packages

| package | contents |
|---|---|
| `submission_protenix25_2026-11-05.zip` | the originally scored entry |
| `submission_protenix25_stereo_2026-12-08.zip` | 14 re-selected poses, bond-order CONECT throughout |
| `submission_stereofix_C_recommended_2026-12-09.zip` | 29 re-embedded + 3 declashed + 4 low-cost degenerate centres — the 70.0% entry |
| `submission_stereofix_D_381fixed_2026-12-09.zip` | C with `blind_challenge_381` corrected; 5 CIP defects, PoseBusters 400/400 |
| `submission_stereofix_E_all43_2026-12-09.zip` | all 38 stereo repairs + 3 declashed; **0 CIP defects**, PoseBusters 400/400 — the final package |

Package E was submitted on 2026-12-14 and scored **70.5%** (141/200), rank 25, with no
compound rejected by the submission bot — `blind_challenge_381` is no longer zeroed as
`stereo_dbond`, confirming that the CIP checker of §6e agrees with the organisers' check on the
one compound where it previously did not. Against the 70.0% entry (package C), package E
changes exactly **six** compounds —
`blind_challenge_183`, `_210`, `_225`, `_267`, `_340` and `_381` — and only their ligand
coordinates; the protein is byte-identical in all 400 files. Five are the degenerate centres of
§6c and the sixth is the double-bond compound the submission bot was zeroing. Verified by direct
comparison of the two archives.

Because only about half the set is scored live, the net +1 cannot be attributed between the two
groups. It is consistent with 381 recovering and the five degenerate centres being
score-neutral. Their value is insurance rather than score: they were passing on a CIP call that
is numerically arbitrary at |chiral volume| 0.003–0.13, and the final leaderboard rescores the
full 400. See docs/24.

All 400 PDBs in every package: chain A = NS2B (46 res), chain B = NS3 (168 res), chain C =
ligand as residue `LIG`. All pass the challenge's `validation/structure_validation.py` with
zero errors.

The CONECT addition is separate from the stereochemistry fix and changes no coordinates. A PDB
carries no bond orders, so a ligand written straight from a co-folding model leaves its
chemistry to whatever reads it. Read with no SMILES template, our original ligands perceive as
fully saturated — aromatic rings become aliphatic, the amide carbonyl an alcohol:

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
- Scoring uses OpenStructure 2.12.0 and PoseBusters 0.6.5 / RDKit 2026.09.3; a self-control of
  reference structures against themselves gives 28/28 success, mean BiSyRMSD 0.0000,
  lDDT-PLI 1.0000.
- The 28-structure post-cutoff benchmark is dominated by remote-site ligands (21 of 28 bind
  away from the active site), so its whole-set success rate is not a proxy for challenge
  performance; read it per site.
- Every package must pass `scripts/verify_submission.py`, which runs the CIP stereo check,
  PoseBusters and the organisers' validator, before it is submitted. These checks are
  deliberately independent of the repair code; see §6e for why that matters.

## 8. Code

Pipeline: `select_poses.py`, `package_submission.py`, `make_queries.py`, `build_benchmark.py`,
`add_ligand_conect.py`.
Scoring: `score_local.py`, `ostscore.py`, `per_sample_table.py`, `smina_rescore.py`,
`score_diffdock.py`.
Stereochemistry and repair: `stereocheck.py` (verification), `stereofix.py` /
`stereofix2.py` (chirality-constrained re-embedding), `clashfix.py` (protein-field declash),
`verify_submission.py` (pre-submission gate), `reselect_stereo.py`.
Measurement harness: `loo_common.py` (the LOO-114 instrument and an exact McNemar test),
`tier1a_loo_baseline.py` (baseline rescore), `tier1b_refine_protenix.py` (protein-field
refinement sweep), `tier2_resample_probe.py` (resampling falsification probe).
Template-transfer experiments: `e1_template_loo.py`, `e1b_template_loo.py`,
`e1d_protein_field_min.py`, `build_flavi_templates.py`.
Second generator: `run_openfold_fork.py`.
December audit (§9): `endgame_audit.py` (reconciles the LOO-114 endpoints and the six
refinement arms), `endgame_pool_audit.py` (replays the production selector over the archived
sample pools), `endgame_diagnostics.py`, `endgame_agreement.py` (the cross-family rule),
`series_support_experiment.py` (the pre-registered fragment rule of §9, split into a `prep`
phase that never reads a reference and a `score` phase that does),
`check_instrument_rdkit.py` (reproduces the archived PoseBusters and CIP labels before any
archived score is reused).
Deprecated: `stereo_audit.py` (see §6e).

## 9. What we tried after the first version of this report

The previous version of §9 listed four open questions. Two of them were run on 14–15 December,
together with two experiments that were not on the list. All were rejected on their own
pre-registered rules, and none changed the submitted package. They are recorded here because
the measurements are the useful part.

One of them qualifies §5. That section argues that where the medoid fails, no sample in the
ensemble is correct. On the 101 valid, numerically scored public examples that is wrong in ten
cases: an archived sample passes every check. The ceiling §5 describes is real, but it is a
ceiling on *selection*, not on what the ensemble contains. The rest of this section is mostly
the record of failing to reach it.

**A scoring error in our own harness, found first.** The Tier 1a baseline script checked only
the two accuracy criteria and reported **89/114** on the public leave-one-out panel. Restoring
the PoseBusters gate reproduces the historical **84/114** on the same IDs. Applying the newer
CIP stereo check as well leaves **80/114**. The earlier 89 should be disregarded wherever it
appears. Three endpoints are therefore in play below, and each result names the one it uses:
the historical 84/114, the stereo-checked 80/114, and 80/102 over initially valid poses only.

**Protein-field refinement of our own poses — rejected.** Six arms over (position-restraint
slack, van der Waals fraction). The pre-registered confirmatory arm (0.50 Å, 0.85) gave **two
fixes and zero losses against the historical 84/114, exact McNemar p = 0.50** — and a single
fix once the comparison is restricted to the 102 poses that were already valid. Four further
arms reproduced the same two cases. The aggressive arm (1.00 Å, 0.85) **lost five existing successes**, which disproves the
earlier claim that the validity guards make regression impossible. Decisively: **zero of the
21 valid, numerically scored misses became hits in any arm.** Both fixes were cases that were
already geometrically correct and failing on validity or assignment, not pose corrections.

**Higher-compute inference — rejected.** Replaying the *production* selector over 2,850
standard and 2,850 higher-compute archived samples gives **84 → 81** (two fixes, five losses).
An earlier 82 → 84 reading came from comparing ligand centroids after fitting one chain; the
selector we actually ship compares ligand atoms with symmetry handling after fitting both.
Filtering archived samples for stereochemistry before selection gives 83 → 77. The deeper
fresh-sampling probe the previous §9 proposed was not run: its own pre-registered criterion
turned out to be satisfiable from the archive, because four of the five nearest scored misses
already contain a valid hit among the samples we had.

**Cross-family consensus — rejected as a simple rule.** Choosing the closer member of a
cross-family pair agreeing within 1.2 Å gave **4/23 → 2/23 with no fixes** on the later
targets. In the two recoverable cases the two families agreed within 0.32 Å and 0.24 Å and
*both were wrong*. With 625 possible pairs per case, coincidental agreement is easy to mistake
for corroboration. Measuring unique coverage first would have been the cheaper order: across
both 25-sample pools the best achievable result on the nine later active-site fragments rises
from four to six, and in the 14 remote or peripheral cases neither family has a hit anywhere.

**Fragment selection from public-series support — rejected.** Our best diagnosis is that the
opportunity is concentrated in small compounds: among 101 valid, scored public examples there
are ten misses for which at least one archived sample passes every check, and **nine of the ten
are fragments**. We pre-registered a rule to exploit that: prefer a minority prediction whose
ligand centroid sits within 2 Å of the centroids of the three most similar public analogues,
in a shared 29HN frame, on an absolute support gain of 0.20. Result on 114 targets: **zero
fixes, one loss, three neutral switches, 80 → 79**, net −0.88 pp with a scaffold-group
bootstrap interval of [−2.83, 0.00]. On one target the incumbent was correct at 1.29 Å with
support 0.00 and the rule moved 6.1 Å to a pose with *perfect* support that is 6.25 Å wrong.
Two structural limits matter as much as the outcome: excluding the target's own Murcko
scaffold removes exactly the nearest neighbours of a fragment, so only **8 of 30** fragments
had enough analogues to decide at all, and only three of the ten recoverable misses were
reachable. The ceiling was three fixes where roughly thirteen per hundred would be needed to
contend.

**Fine-tuning — still not run, and still our judgement that it is the wrong lever.** The
qualitative defect that justified it (§6c) turned out to be repairable post-hoc for zero GPU
cost, KR LAB Bio measured a +5.2 backtest gain decaying to +0.5 live on this exact target, and
the one disclosed pure Protenix fine-tune on the board scores 69.5%, below this entry. The
offline package also proposes early stopping on the same folds used to judge success, which
would need a separate inner validation split before the result could be believed.

**What we would do with a fresh panel.** Measure unique coverage from each candidate source
before spending compute on it; compare *interaction patterns* rather than ligand centroids for
series evidence; group related compounds across folds; and require a positive lower bound on
untouched data, counting losses on previously successful predictions, before adopting anything.
