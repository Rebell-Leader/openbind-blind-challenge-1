# OpenBind final decision and strategy | 14 December 2026 UTC

**Keep Package E. Correct the public report now.** None of the six planned refinements cleared the team's decision rule. No tested change supports a credible forecast of first place. The most useful next experiment is to test whether an independent source can identify correct minority predictions for fragments and supply genuinely new answers elsewhere.

| What matters | Result |
|---|---|
| Current score | 141/200, 25th of 95, highest entry marked Open Code |
| Needed to pass the live leader | 26 net additional hits |
| Already valid, scored misses rescued by the six refinements | 0 of 21 on the main public benchmark |
| Where correct alternatives were hiding | 9 of 10 recoverable scored misses were fragments |
| Choosing the closest pair from two model families | 0 fixes, 2 losses on the 23 later cases outside the main benchmark |

## What to do before close

1. **Bring the existing report URL up to date.** The [live row](../data/derived/live_leaderboard_2026-12-14_2248UTC.csv) has the right link, but [GitHub main](https://github.com/Rebell-Leader/openbind-blind-challenge-1/blob/main/METHODS_REPORT.md) still served version 2026-12-08b under the old alias, describing a pipeline without the final repair stage. The local public checkout was four commits ahead. Review and publish the repair code and an accurate report at the same path. A [short replacement draft](PACKAGE_E_METHODS_DRAFT.md) is ready. Ensure the README and any linked model card agree. Check the URL signed out. Updating the linked page requires no change to the leaderboard submission.
2. **Preserve E as the last valid submission.** Its [archive](../work/submission_stereofix_E_all43_2026-12-09.zip) contains exactly the expected 400 IDs. The new [verification run](../data/derived/strategy_package_E_checks_2026-12-14.csv) found 400/400 PoseBusters passes and 400/400 assignable bond orders. The separate CIP check found zero issues, and the [organizers’ validator](https://github.com/OpenADMET/OpenBind-Challenge-1-Tutorial/blob/main/validation/structure_validation.py) returned PASS with zero errors. The local validator matched the public GitHub version. These tests establish file validity. Accuracy requires the withheld references.
3. **Reserve a replacement for a documented problem.** The [official rules](https://openbind.uk/news/halfway-through-the-first-openbind-blind-challenge-zika-ns2b-ns3-interim-leaderboard/) set the deadline at **16 December 2026, 23:59 UTC** (17 December, 00:59 Berlin), require a report, count the latest submission and impose 12 hours between submissions. From E's listed time the first opening is around 15 December 10:23 UTC. Keeping the team's [24-hour buffer](23_endgame_runbook_2026-12-14.md) means a trial and rollback need to fit by 15 December 23:59 UTC. A trial later than 11:59 UTC on the 15th cannot fit both. The buffer is voluntary. A tie on 200 does not protect the other 200.

The [challenge Space](https://huggingface.co/spaces/openadmet/openbind-blind-challenge-1) initially served a stale table showing C. Its refresh returned E. At that snapshot, **avaliev was the highest of the entries marked Open Code = Yes**, two live successes ahead of sardism and Scigantic. This is a self-reported flag, with no assurance of a separate prize, continued lead or final rank. The seven highest-ranked entries had no linked methods. Do not budget for their exclusion.

## What participation has taught us

| Stage | Successes | Displayed rank | Interpretation |
|---|---:|---:|---|
| [5 November submission](../data/derived/live_leaderboard_2026-11-06b.csv) | 141/200 | 7 | Original scoring |
| [11 November interim](../data/derived/interim_leaderboard_2026-11-17.csv) | 285/400 | 11 | Same file, 144/200 on the hidden half. Leader 325/400 |
| [8 December rescore](../data/derived/live_leaderboard_2026-12-08_detail.csv) | 123/200 | 40 | Unchanged November file, stricter scoring |
| [Reselection and connectivity](19_stereo_verification_2026-12-09.md) | 126/200 | 39 | 14 predictions exchanged |
| [Package C](21_package_C_result_and_381_2026-12-09.md) | 140/200 | 22 on arrival | Repair and clash handling recovered 14 live hits together |
| [Package E](../data/derived/live_leaderboard_2026-12-14_2248UTC.csv) | **141/200** | **25 of 95** | Tied on score across rows 25–28. Six ligand changes from C, same proteins |

The repair campaign restored the original live count under stricter rules. Comparing November with E as if the scorer stayed fixed would misstate the gain. The six C-to-E changes produced a net +1. The board cannot tell us which change scored or whether gains offset losses. The earlier claims that one particular fix won the point or that the other five cost nothing exceed the evidence.

## The gap in compounds

| Live metric | E | stardust |
|---|---:|---:|
| Successes | 141 | 166 |
| PoseBusters passes | 200 | 200 |
| BiSyRMSD passes | 141 | 166 |
| lDDT-PLI passes | 154 | 172 |
| Mean BiSyRMSD, Å | 1.663 | 1.143 |

All 141 E poses under the RMSD cutoff succeeded. Of the 59 misses, **13 passed the contact criterion and 46 failed both accuracy criteria**. Passing the contact test gives no distance to the RMSD threshold. We do not know which blind compounds are in either group.

An intervention that fixes all 13 contact passes and breaks nothing reaches **154/200 (77%)**, level with the ninth row. To pass 166 requires at least **13 more** from the other 46. The live milestones at this snapshot are +4 to match the 20th row, +11 to match 10th, +25 to tie first and +26 to lead outright. On all 400, repeating both live rates would mean 282 versus 332 and **51 net extra successes** to lead. That is a scale estimate only. With entries unchanged, E would need to beat stardust by at least 26 on the hidden half to overtake it overall. The [organizers’ interim comparison](https://openbind.uk/news/halfway-through-the-first-openbind-blind-challenge-zika-ns2b-ns3-interim-leaderboard/) found a maximum six-point difference between halves among the top 20 at that time.

## Rechecking the proposed experiments

### Refinement fails its own adoption rule

The [original Tier 1a run](../data/derived/strategy_loo114_geometry_2026-12-14.csv) stopped at **89/114**. Its [hit function](../scripts/loo_common.py) checks only the two accuracy metrics. Five geometry passes fail PoseBusters. Restoring that gate reproduced the historical **84/114 on the same IDs**, with one unassigned prediction counted as a failure. The [new local stereo check](../data/derived/strategy_loo114_baseline_2026-12-14.csv) removes another four historical hits, leaving **80/114**. Of 114 original medoids, 102 pass both validity checks. These are archived predictions before Package E's repairs. Neither 80/114 nor 80/102 estimates E's final score.

The [paired audit](../scripts/endgame_audit.py) applied the existing six settings to public benchmark poses only. It also checked the serialized output against the reference chemistry, reverting rejected changes. The extra guard is stricter than the original script, which can accept a still-invalid pose if it started invalid. It did not exclude any initially valid pose. The deployment-relevant comparison is on already valid inputs, with the full historical comparison retained for the team's rule.

| Settings (slack in Å, radius fraction) | Historical | Current proxy | Initially valid | Fixes / losses on valid inputs |
|---|---:|---:|---:|---:|
| No refinement | 84/114 | 80/114 | 80/102 | — |
| **Primary (0.50, 0.85)** | 86/114 | 82/114 | 81/102 | 1 / 0 |
| (0.25, 0.85), (0.50, 0.80), (0.50, 0.90), (0.25, 0.90) | 86/114 each | 82/114 each | 81/102 each | 1 / 0 each |
| (1.00, 0.85) | 80/114 | 76/114 | 75/102 | 0 / 5 |

The [primary comparison](../data/derived/strategy_loo114_summary_2026-12-14.csv) is two fixes, zero losses, exact two-sided McNemar p = 0.50. The [same two cases](../data/derived/strategy_loo114_pairs_2026-12-14.csv) explain all five positive rows. One already passed the geometry criteria and failed PoseBusters. The other had no initial scorer assignment. **Zero of 21 valid, numerically scored misses became hits in any arm.** Five repeats of the same fixes are one piece of evidence. On the [23 later examples outside LOO](../data/derived/strategy_postcutoff_2026-12-14.csv), the primary arm held at 4/23 with no flips. This cohort is small and includes 11 remote and three peripheral cases.

The old claim that validity guards prevent regression is disproved by the five losses. For the primary arm even five wins and no losses would give p = 0.0625. Six clean wins are needed for p < 0.05. Keep the original exploratory threshold 0.05/6 even when running one arm alone. The code currently divides by the number executed. Treat exploratory results as leads for replication.

### The main opportunity is concentrated in fragments

I [replayed the production selector](../scripts/endgame_pool_audit.py) over 2,850 standard and 2,850 higher-compute samples. The standard run matched all 114 historical hit labels. The [old settings comparison](../work/_hq_compare.py) used ligand centroids after fitting one chain. The [submitted selector](../scripts/select_poses.py) compares ligand atoms with symmetry handling after fitting both chains. Under the historical rules the centroid comparison was 82 → 84. The actual medoid comparison was **84 → 81** (two fixes, five losses). Filtering archived samples for stereochemistry before selection gave **83 → 77** (zero fixes, six losses). Neither comparison supports regeneration. These filtering experiments exclude invalid samples without attempting E's reconstruction step.

For the [pool analysis](../data/derived/strategy_pool_2026-12-14.csv), I separated the 12 invalid starting poses and one unassigned starting pose. This leaves 101 chemically valid, scored examples. A “recoverable” miss means at least one of the original 25 predictions passes all local checks against the known answer. Finding it in a blind problem is a separate task.

| Group by heavy atoms | Scored | Already correct | Recoverable miss | No passing sample |
|---|---:|---:|---:|---:|
| Fragment, ≤17 | 26 | 11 | **9** | 6 |
| Larger, ≥18 | 75 | 69 | **1** | 5 |
| Total | 101 | 80 | 10 | 11 |

This **post hoc diagnosis** needs an independent test. Nine of ten recoverable misses are fragments. The [mean ensemble spread above 2 Å](../data/derived/strategy_spread_2026-12-14.csv) flags only three of those ten recoverable misses, together with three already correct and three unsolved cases. Do not equate disagreement with a correct alternative. Among these 101, adding the higher-compute pool and the minimized template prediction to every standard ensemble added **zero** cases with a passing sample. A perfect selector could reach 90/101, a 9.9-point gain on this panel. That is an optimistic bound on these stored options only.

### A second family adds one real opportunity

The [old comparison](10_submission_and_second_generator.md) showed no unique OpenBind-0 wins **among selected poses**. I rescored [all 700 stored predictions from each family](../data/derived/strategy_postcutoff_pools_2026-12-14.csv) on the later 28, including stereochemistry. Of the 23 structures outside the 114, nine are active-site fragments. Protenix selected four hits. Five had at least one valid Protenix hit. Combining both 25-sample pools raised the best possible result to **six of nine**. Neither family had a hit anywhere in the 14 remote or peripheral cases.

Two of the nine active-site fragments account for the difference between four and six. One had exactly one passing Protenix sample and none from OpenBind-0. The other had exactly one passing OpenBind-0 sample and none from Protenix. A rule requiring both families to supply a correct prediction would miss both.

I also [tested agreement directly](../scripts/endgame_agreement.py). Among chemically valid pairs from different families, choose the closest after protein alignment if their symmetry-aware RMSD is at most 1.2 Å. Otherwise keep the original medoid. Reference coordinates are used only to score the decision. [Fifteen of the 23 cases](../data/derived/strategy_agreement_2026-12-14.csv) had an eligible pair. Always choosing the Protenix member or always choosing the OpenBind-0 member gave the same result, **4/23 → 2/23**, with no fixes. For the two recoverable misses, the closest pair agreed within 0.32 Å and 0.24 Å respectively and both predictions were wrong. With 625 possible pairs per case, even coincidental close agreement can look convincing. This exploratory result concerns one two-family rule. A third independent source or consistent support across an entire series could behave differently.

## What would justify a different decision

**Before the deadline**, spend the remaining time on report accuracy and reproducibility. Skip a speculative live test, the five-case deep-sampling probe and the training run. If a truly different candidate set is already available, run the following process offline. Otherwise start it when fresh evaluation data are available. Do not use the 400 for tuning and later call them blind validation.

1. **Measure unique coverage before spending on selection.** On a fixed public panel that includes known successes, require each candidate source to show how many previously unsolved cases it can solve at least once. Count each case once across all sources. Report how many original misses are recoverable with an ideal selector and how many still have no passing candidate. Stop scaling a new source if it adds no coverage and fails to improve selection. For a first-place-sized effect at the current gap, even a perfect rule would need at least 13 net gains per 101 comparable cases. The existing ten leave a shortfall of at least three, and ordinary selection errors increase it.
2. **Test a specific selection hypothesis.** Use the ≤17-heavy-atom definition fixed in the original analysis. Ask whether independent evidence from related public compounds can favor a minority prediction over the incumbent. Compare the incumbent, family agreement alone, public series support alone and the combination. Give each family one vote regardless of sample count. Retain the incumbent when evidence is weak. Test whether the evidence favors the alternative *over the incumbent* on disagreements. Reporting how often the families agree when both are right cannot answer that question. [zhangzhan's November report](https://huggingface.co/zhangzhan394340606/openbind-bc1-method-report) motivates the comparison but does not explain the later 77.5% entry.
3. **Run a separate test for larger compounds.** On the 75 larger valid, scored examples there was just one recoverable miss among the original samples. Prioritize a genuinely independent source for the difficult cases and require new coverage there. A 51-hit improvement from fragments alone would require a net gain on 51 of 73, even before any losses elsewhere. Avoid extrapolating the small retrospective fragment panel to the whole leaderboard.
4. **Freeze the rule before testing it.** Evaluate against a baseline with E's actual repair policy on both sides. Group related compounds together across folds, keep a separate time-based test, and select thresholds only inside training folds. Use only inputs available in the blind task. Report paired fixes, losses, neutral changes, missing outputs and uncertainty across chemical series. Include the same full validity checks on serialized files. A suggested minimum for a future change is positive net gain on an untouched panel, a positive lower bound from a paired series bootstrap and no unresolved validation errors. The already inspected panels are development data. [KR LAB Bio](https://huggingface.co/krho/openbind-bc1-method-report) reported a 5.2-point local advantage translating to 0.5 live, a warning against simple conversion of local gains.
5. **Keep the winning arithmetic visible.** With 100 predictions changed on the full set, a 51-hit net gain would require at least 51 fixes if nothing breaks, or 61 fixes if ten break. Count fixes minus losses across every changed and unchanged compound. A statistically promising small gain may justify future development while still being too small to close this gap.

### Other traps to avoid

- **Benchmark selection.** Only five of the 114 public targets were released after the model cutoff. They also appear in the 28-structure panel. Count them once. The 114 were selected through successful template evaluation with similarity ≥0.30. In the [blind set](../data/derived/ensemble_spread_400.csv), 44/400 are below 0.30 even with the extended template set. There are 73 fragments and 327 larger ligands. The benchmark cannot establish the mixture or causes of the 59 live failures.
- **Template transfer.** The [historical script](../work/_e1c_score.py) omitted the lDDT-PLI threshold from the plain template flag. Applying it to the [stored rows](../data/derived/e1d_coverage_strat.csv) changes 44 to **43/114**. The [minimized result](../data/derived/e1d_protein_field_min_joined.csv) remains 48, now five fixes and zero losses (p = 0.0625). Both arms used the target's [own crystal protein](../scripts/e1b_template_loo.py), an advantage unavailable in deployment. Leave them out of the final package.
- **Tier 2.** A median of zero correct samples does not mean every failed ensemble is empty. The nearest five scored misses among the 101 already contain a valid hit in **four** cases. The proposed two-of-five criterion can be satisfied before buying more samples. The [old probe](../scripts/tier2_resample_probe.py) also omits PoseBusters from its success condition. Test new coverage on previously empty ensembles and measure the final selected poses across successes and failures.
- **Fine-tuning.** The [plan](../finetune/README.md) holds out exact ligand identities but proposes early stopping on the same folds used to judge success. Reserve a separate inner validation split for checkpoint choice. The pretrained model may have already seen the examples. The direction of that bias is unknown. A competitor's rank cannot isolate the effect of training.
- **Automation.** The [package checker](../scripts/verify_submission.py) prints the official validator outcome but excludes it from its exit code. The baseline writes a CSV before failing, and [Tier 1b](../scripts/tier1b_refine_protenix.py) accepts a file by existence without enforcing the cohort or count. Do not automate a release from those exit conditions. Require explicit validator success, exact IDs, per-row agreement, known errors accounted for and a recheck of the final archive.

## Reproduction

Use the local `obscore` environment from the project root (OpenStructure 2.12.0, RDKit 2026.09.1, PoseBusters 0.6.5). The [audit](../scripts/endgame_audit.py), [pool replay](../scripts/endgame_pool_audit.py) and [diagnostics](../scripts/endgame_diagnostics.py) use local public benchmark files under `work/` and write dated CSVs under `data/derived/`. The pool replay reuses archived scores, checks missing-score PoseBusters flags separately and adds CIP verification. No compounds were generated for the blind set, submitted or published.

```bash
python scripts/endgame_audit.py --nproc 10
python scripts/endgame_pool_audit.py
python scripts/endgame_diagnostics.py
python scripts/endgame_agreement.py
python scripts/verify_submission.py work/submission_stereofix_E_all43_2026-12-09.zip --nproc 6 --out data/derived/strategy_package_E_checks_2026-12-14.csv
```

Package E SHA-256 is `e1d6347a6d3c47444d2dfa12ace9a261551a50410908ac2e42900491c783d801`.
