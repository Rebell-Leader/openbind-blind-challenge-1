# Endgame runbook — 2026-12-14, ~50 hours to close

Close 2026-12-16 23:59 UTC. One submission per 12 h; only the latest counts.
Live entry `avaliev` **70.0%** (140/200), rank **29**, report link attached.
Leader `stardust` **83.0%**. Field is actively resubmitting: DaBa 81% and Cheminfo 77%
both landed on 2026-12-14.

Doc 22's step 1 was never executed. Nothing in the repo moved between 2026-12-09 22:42
and today.

## 0. Submit package E — do this first, it needs no compute

`work/submission_stereofix_E_all43_2026-12-09.zip`, md5 `7c6a742f7191da23720841751888630d`.
0 CIP defects, PoseBusters 400/400, official validator clean. Keep the report link attached.
Expected +0.5 points, risk ≈ 0. The 12 h window has been open for five days.

Verified against the live package C by direct archive comparison: E changes exactly six
compounds — 183, 210, 225, 267, 340, 381 — and only their ligand coordinates, with the protein
byte-identical across all 400 files. 381 is a certain zero today (`stereo_dbond`), so that one
is free; the other five are the degenerate centres that currently pass on an arbitrary CIP
call and could flip on any rescore.

## 1. Competitor scan — what the reports actually support

Of everyone above us, only four have published: zhangzhan394340606 (77.5%),
Muj-Yousufi (73%), KR LAB Bio (72.5%), Golden_Eagle (72.5%). **The top seven — 83% down to
77.5% — have disclosed nothing.** There is no winning method to copy.

Sourcing caveat: zhangzhan's HF page was served as a cached copy dated 2026-11-10, and the
raw README as the 2026-11-22 revision. Neither covers their 73.5% → 77.5% move.

Taken:

- **Cross-family consensus.** zhangzhan report agreement of ≥3 independent model families
  within ~1.2 Å as a strong predictor of a correct pose. All six selectors we tested were
  intra-Protenix, so this is genuinely untested here. Not actionable in 50 h: we have one
  family across the 400, and a second costs 15–25 h of 4080 time.
- **Pre-registered live A/B.** They probe the leaderboard with registered keep/revert rules.
  We have ~3 windows left; §4 below spends them that way.

Refused, on our own measurements:

- **MCS / template transplantation.** Muj-Yousufi's own LOPO benchmark: 3/14 (21.4%) under
  1.5 Å, median 2.31 Å — worse than our 38.6%, and our n=114 test beat it in every coverage
  band. Two independent measurements now agree.
- **Side-chain relief.** Helps PoseBusters and lDDT-PLI. We are at 199/200 PoseBusters, and
  lDDT-PLI is not our gate — successes (140) equal BiSyRMSD passes (140) while 153 clear
  lDDT-PLI. It buys us nothing.
- **Fine-tuning.** Scigantic, the one disclosed pure Protenix fine-tune, sits at 69.5% —
  below us.

## 2. Tier 1a — restore the instrument (CPU, ~1–2 h)

```
conda activate <ost-env>            # OpenStructure 2.12.0
python3 scripts/tier1a_loo_baseline.py --nproc 8
```

Rescores the 114 shipped Protenix poses (`work/sel_e1c/`) against `work/e1d/ref/`.
Writes `data/derived/loo114_baseline_ost.csv`.

**It must print 84/114.** If it does not, stop — the scorer no longer reproduces the
baseline the pre-committed rule is keyed to, and nothing downstream is interpretable.
The script exits 2 in that case.

## 3. Tier 1b — protein-field refinement of our own poses (CPU, ~4–8 h)

```
python3 scripts/tier1b_refine_protenix.py --nproc 8
```

E1d built this and only ever ran it on template-transfer poses (38.6% → 42.1%, p = 0.22).
It has never been applied to the poses we ship. Target: the 13 compounds that clear
lDDT-PLI and miss BiSyRMSD.

**Correction to an earlier claim: this is not a virgin lever.** docs/04 and docs/06 record
that blanket geometry repair was measured to cost ~0.96 Å of BiSyRMSD for no benefit, and
docs/05 confirms that warning applies to poses which already PASS. That measurement was of
the *ligand-only* restrained minimisation in `rescue_pb_failures.py`. Tier 1b differs in three
ways — a fixed protein field, bounded position restraints (slack 0.25–1.0 Å rather than free
relaxation), and hard stereo/PoseBusters guards with fallback to the shipped pose — but the
prior is against it. Treat the kill criterion as the likely outcome, not a formality.

Six arms over (position-restraint slack, vdW fraction). `slack0.50_frac0.85` is
**pre-registered as confirmatory at p < 0.05**; the other five are exploratory and judged
at Bonferroni 0.05/6 = 0.0083. Two hard guards: a refined pose is rejected if it breaks CIP
stereochemistry or stops passing PoseBusters, and rejects fall back to the shipped pose, so
an arm cannot score below baseline through its own side effects.

Adopt only on the pre-committed rule. An exploratory arm that clears the uncorrected 0.05
is a lead, not a result — the failure-enriched-subset error in METHODS_REPORT §"lesson" is
exactly this mistake.

## 4. Spending the remaining submission windows

Three windows at most. Registered in advance:

| window | content | keep if |
|---|---|---|
| 1 (now) | package E | always — strictly fewer defects than C |
| 2 | Tier 1b winner, if any arm is adopted | live successes ≥ E's |
| 3 | revert to the better of E / window 2 | — |

Window 3 exists to undo window 2. Do not leave an unreverted experiment standing at close.

## 5. Tier 2 — resampling probe (CUDA, ~2–4 h, optional)

```
conda activate <protenix-env>
python3 scripts/tier2_resample_probe.py --phase generate --n 5 --samples 100
conda activate <ost-env>
python3 scripts/tier2_resample_probe.py --phase score --nproc 8
```

Falsification test for the bimodality claim in METHODS_REPORT §5. Kill criterion: fewer
than 2 of 5 targets yielding a sample that is both stereo-correct and a scoring hit →
abandon the line. Note the asymmetry the script prints: `--pick nearest` takes the easiest
failures, so failure there is strong evidence and success is weak.

Run this only if Tier 1b finishes early. It cannot produce a submission by itself — it
tests a claim.

## 6. Not doing

The fine-tune. Four unverified integration points, a published warning that backtest gains
decay to ~nothing on this challenge (KR LAB Bio: +5.2 → +0.5), the defect that justified it
already repaired, and the one disclosed fine-tune on the board scoring below us.

## 7. Honest expectation

70.0% + ~0.5 (package E) + 0–2 (refinement, if it survives its test) ≈ **70.5–72.5%**,
somewhere around rank 20–26 given how the field has moved this week. The leader at 83% is
not reachable from here by any lever measured in this repo.

What is worth the write-up regardless: the stereochemistry failure was measured
independently, from the outside, before the organisers announced the check; the bimodal
split between proper and collapsed centres was quantified; and chirality-constrained
re-embedding recovered 7 points of live score where re-selection could not.
