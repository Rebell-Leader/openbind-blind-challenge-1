# Participation strategy

Written 2026-11-02. Interim deadline **2026-11-11** (9 days), final close **2026-12-16** (44 days).
Leaderboard snapshot: `data/derived/live_leaderboard_2026-11-02.csv`.

## Where the contest actually stands

26 entries. Live scoring is on 200 compounds, so one compound = 0.5 points.

| rank | entry | success | successes/200 | mean BiSyRMSD | PoseBusters |
|---|---|---|---|---|---|
| 1 | zhangzhan394340606 | 74.0% | 148 | 1.6414 | 200 |
| 2 | wgaussian | 73.5% | 147 | 1.6164 | 200 |
| 3 | emsciage | 73.5% | 147 | 1.5569 | 200 |
| 4 | AmadeusBio | 73.0% | 146 | 1.5963 | 200 |
| **5** | **Scigantic** | **71.0%** | **142** | **1.8526** | **197** |
| 12 | baseline OpenBind-0 | 64.5% | 129 | 2.0222 | 200 |
| 19 | baseline AlphaFold3 | 52.5% | 105 | 2.7108 | 199 |
| 22 | baseline Boltz-2 | 30.5% | 61 | 4.8821 | 192 |

Four facts that set the strategy:

1. **The top five are separated by 6 compounds.** This is a tie, not a ranking. Anything that converts
   three compounds moves you to the front; anything that loses three drops you to sixth.
2. **BiSyRMSD < 1.5 Å is the only gate that binds.** For 16 of 26 entries `Successes` equals
   `BiSyRMSD Successes` exactly, and the median entry passes lDDT-PLI on 12 *more* compounds than it
   succeeds on. Work spent on interface quality or on validity is largely wasted; work spent on getting
   the ligand within 1.5 Å is the whole game.
3. **PoseBusters is close to free** — 17 of 26 entries sit at 200/200, including the 64.5% baseline.
   Any PoseBusters failure is a self-inflicted loss.
4. **Mean BiSyRMSD does not determine rank** (Spearman −0.90 against success rate across the top 12,
   and rank 3 has the best mean of the leaders while sitting third). It is driven by the far tail. Do
   not optimise it.

## Immediate action, before anything else

The current live entry (71.0%, 2026-11-01 19:09 UTC) is **worse on every axis** than the entry recorded
in the notebook post-mortem (72.5%, mean BiSyRMSD 1.5559, 145 BiSyRMSD passes, 156 lDDT-PLI passes,
PoseBusters 200/200). It has also newly broken PoseBusters on 3 compounds — 1.5 points given away for nothing.

**Restore the better submission.** Because only the latest valid submission counts and the one-off
interim leaderboard is computed on the full 400 shortly after 11 November, the pipeline standing on
11 November is the one that gets a full-set read-out. Re-upload the known-good 72.5% package, verify
PoseBusters is back to 200/200, and treat that as the floor that nothing is allowed to go below.

Operational rule for the rest of the challenge: **never leave an unverified package as the latest
submission**, and in particular not in the 12 hours before either deadline.

## The one structural insight worth building on

Measured here from 199 public ZIKV NS2B-NS3 protease structures superposed onto 29HN
(`data/derived/public_ligand_sites.csv`, figure `figs/intersection_and_sites.png`):

- 88% of public ligand copies bind within 8 Å of the nearest catalytic Ser135; 8% beyond 12 Å.
- **19% of fragments (≤17 heavy atoms) bind beyond 12 Å (16 of 84); 0 of 116 larger ligands do.**
  (Corrected 2026-11-05 for multi-copy crystal forms — see `05_pipeline_baseline.md` §6.)

The blinded set has **73 fragments**. The arithmetic says roughly **14 of the 400** (~7 of the live 200)
sit at a genuine secondary site that an active-site-centric co-folding model will never propose — still
more than the 3-compound gap to first place, and the risk is confined entirely to fragments.

This also reframes the failure the post-mortem could not explain: "on small, un-anchored fragments the
model places the ligand 20 to 23 Å away in a different pocket, fully buried, with the protein correct".
That is not noise. Genuine secondary sites exist on this protein (16 public fragment copies beyond
12 Å) alongside a documented allosteric pocket (IRBM-Z-2, doi `10.1021/acs.jmedchem.6c00476`).
**Site assignment, not pose refinement, is the open problem** — and as of 2026-11-05 it is measured:
of 10,000 generated samples only **14** were placed beyond 12 Å (9,961 within 8 Å, 25 in between),
those 14 spread over just 3 of the 400 compounds and none of the 73 fragments, and the pipeline
scored **0 of 11** genuine secondary-site references.

## Build the local scorer first — this is the highest-value investment

You cannot currently measure a change without spending a 12-hour submission slot, which caps you at
~18 experiments before the interim deadline and ~88 before the close. That is the real constraint.

Two assets make a local benchmark possible:

1. **The organisers' own evaluator** ships in the tutorial repo:
   `refs/tutorial_repo/evaluation/evaluate_predictions.py` — SCRMSDScorer (BiSyRMSD + lDDT-LP),
   LDDTPLIScorer, PoseBusters in dock config, with the same NaN penalties the backend uses.
2. **A model-unseen, target-matched held-out set**: 28 liganded ZIKV protease entries released
   **after the 2025-06-30 cutoff** shared by the co-folding checkpoints in use. 21 of their 28
   components are fragments.

Running the current pipeline against those 28 structures, scored with the organisers' code at the
challenge's own thresholds, gives a same-day read on any change.

**State the bias when you use it:** that set is enriched for remote-site fragments (21 of its 28 ligand
copies sit beyond 12 Å, and 21 of its 28 components are fragments). It is a stress test for the failure mode that decides the challenge, not an
unbiased estimate of the 400-compound score. Report both the held-out number and which subset it came from.

## Plan

### Phase 0 — by 2026-11-04 (restore and instrument)
1. Re-upload the known-good package; confirm PoseBusters 200/200 and success back to ~72.5%.
2. Diff the 2026-11-01 package against it and find which 3 compounds broke PoseBusters and which ~6
   lost BiSyRMSD. One of those is a reproducible bug, not a modelling question.
3. Stand up the local scorer on the 28 post-cutoff structures. Record the baseline number.

### Phase 1 — by 2026-11-11 (protect the interim read-out)
4. Fix only what the local scorer confirms. Do not ship a speculative change into the interim deadline.
5. Ensure the submission standing on 11 November is the best-measured one, with the methods report
   link attached (required for final-leaderboard inclusion).

### Phase 2 — 2026-11-11 to 2026-12-09 (attack site assignment)
6. **Site classifier.** For each compound, decide *where* it binds before deciding *how*. Train or
   calibrate on the 135 public PanDDA fragment entries, which give labelled site assignments for this
   exact crystal form and chemotype space. Features that are available blind: heavy-atom count,
   chemotype, and nearest-public-analogue site class. The starting list is in
   `data/derived/secondary_site_risk_list.csv` — 5 compounds whose closest site-mapped public analogue
   (Tanimoto ≥0.35) is **not** at the active site, plus 12 fragments whose nearest mapped analogue is
   remote at lower similarity.
7. **Template transfer for the 245 compounds with an analogue at Tanimoto ≥0.5** (133 at ≥0.6, 40 at
   ≥0.7). For these, an experimentally determined binding mode exists for a close relative. Constrained
   placement onto that template is a different error distribution from free co-folding, and the gate is
   tight enough (1.5 Å) that it may win on the subset where the analogue is closest. Test on the local
   scorer before shipping.
8. **Exploit the post-cutoff structures as information, not just validation.** 30 public components —
   and the best analogue for 51 of the 400 blinded compounds — were deposited after the models' training
   cutoff. Those are binding modes the models provably did not memorise, and the *Runs N' Poses*
   stratification says that is where co-folding accuracy drops most. Templates there are worth more
   than templates the model already knows.
9. Keep sampling broad and selection by superposition-aware medoid over PoseBusters-passing samples.
   The post-mortem's negative results — confidence scores, cross-model agreement, pocket conditioning,
   paired MSAs, apo templates, inference-time steering, geometry repair — were each measured; do not re-test them.

### Phase 3 — 2026-12-09 to 2026-12-16 (land it)
10. Freeze the pipeline a week out. Final week is for a full 400-compound regeneration, the validation
    script, and the report.
11. Submit the final package **at least 24 hours early**, verify the receipt in the Discord
    `#openbind-challenge-submissions` channel, and confirm the report link is attached to that last submission.

## What not to spend time on

- Optimising mean BiSyRMSD, or lDDT-PLI, or PoseBusters repair. The gate is BiSyRMSD < 1.5 Å and
  geometry repair was measured to cost ~0.96 Å of BiSyRMSD for no benefit.
- Free-energy or affinity machinery from unrelated earlier work. It does not enter this endpoint.
- Chasing the leader's mean BiSyRMSD. Rank 3 has the best mean among the leaders and is not first.

## Risk register

| risk | mitigation |
|---|---|
| A late regression overwrites a good entry (already happened once) | Never leave an unmeasured package as latest; freeze 24 h before each deadline |
| Local held-out set is biased toward remote-site fragments | Report subset composition with every number; do not quote it as a 400-compound estimate |
| Live board is 200 compounds; interim and final are 400 | Treat <2-point live differences as noise; do not tune on live feedback |
| Team submits from more than one account | One account per lab is an explicit rule; keep all entries under the one account |
| Report missing at the close | Report link is required on the **last** submission for final-leaderboard inclusion |
