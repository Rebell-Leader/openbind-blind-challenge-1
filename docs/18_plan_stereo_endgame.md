# Endgame plan — stereochemistry, 2026-12-08 to 2026-12-16

Eight days. Deadline 2026-12-16 23:59 UTC, one submission per 12 h, only the latest counts.

## The strategic fact

A stereochemistry check penalises co-folding and spares template transfer and docking. A
template-transferred ligand is built by MCS-constrained embedding from a real crystal ligand, so
its stereocentres are correct by construction. A diffusion sample's are not — ours are wrong 42%
of the time.

That inverts the verdict of docs 08, 09 and 15. Template transfer was rejected because 38.6%
beats nothing when Protenix gets 73.7% on the same targets. But on a compound where Protenix now
scores a **guaranteed zero**, a method that hits 42% is not a worse option, it is the only
option. We already built, validated and benchmarked that arm. It is sitting there.

## Where we stand

| | |
|---|---|
| interim, full 400, pre-stereo-check | 71.2% |
| estimated once stereo is enforced | ~63% (live board fell 70.5 → 61.5 on the same submission) |
| after the 14 re-selected poses | ~65-66% |
| remaining stereo exposure | 32 compounds, 8.0% of the set |

## Sequencing

**Step 0 — read the rescore first (tonight, after 22:00 UTC).** The organisers rescore every
submission today. That single read tells us what nothing else can: which of the leaders are
co-folding and took the same hit, and therefore how much headroom actually exists. Do not spend
a day of effort before seeing it. Snapshot the board and diff against
`data/derived/live_leaderboard_2026-12-08.csv`.

**Step 1 — Lever A, hybrid substitution (the main lever).** For the 30 compounds with no
stereochemically correct sample anywhere in their 25, substitute a template-transferred pose:
MCS-constrained embedding from the nearest public ZIKV co-crystal, then protein-field restrained
minimisation. Stereo correct by construction.

- Code exists: `e1_template_loo.py`, `e1b_template_loo.py`, `e1d_protein_field_min.py`,
  `build_flavi_templates.py`.
- Validate on the chiral subset of LOO-114 under **stereo-checked** scoring, not the old
  criterion — the old numbers answer a different question.
- Expected 30 × ~42% ≈ 12-13 compounds, about +3 points.
- Risk: low. These compounds score zero as they stand, so any stereo-correct replacement is
  weakly better. The only way to lose is to substitute on a compound that was not actually
  broken, so the substitution set must come from `stereo_final.csv`, not from a re-derivation.

**Step 2 — Lever B, chirality-restrained minimisation for the 7 undetermined.** These are
near-planar centres rather than clean inversions. A short restrained minimisation that enforces
tetrahedral geometry at the centre with the correct handedness should fix them while barely
moving the pose. Reuses the E1d machinery. Expected +3 to +5, cheap, small displacement.
Blocked on one unknown: whether the organisers' check treats an unassignable centre as a
failure. If it passes, skip this entirely.

**Step 3 — Lever E, stereo as a selection signal.** We applied the stereo filter only to chiral
compounds. Test on LOO-114 whether restricting the medoid pool to stereo-correct samples also
improves BiSyRMSD where stereochemistry was never at risk — i.e. whether getting chirality right
proxies for a better-formed sample. Half a day, possible +0 to +1, and it is the kind of thing
that is free to check once and never again.

**Step 4 — Lever C, resampling, only as a timeboxed probe.** Generate 100 extra samples for 5 of
the 30 unrescuable compounds. If no stereochemically correct sample appears for at least two of
them, abandon immediately; the bimodality result in METHODS_REPORT §5 predicts exactly that.
Half a day of GPU, and a clean kill criterion.

**Step 5 — Lever D, the fine-tune.** My earlier assessment that fine-tuning was a weak bet was
wrong, and the stereo finding is why. The argument against was that Protenix already places
ligands in the right site at 0.968 lDDT-LP, so there was no qualitative error to fix and
published fine-tuning results came from models that were qualitatively wrong. A 42% stereocentre
inversion rate *is* a qualitative mode error, and it is the regime where LoRA fine-tuning on ten
structures was shown to work. Training on ~199 ZIKV co-crystals, every one with correct
chirality, is a direct attack on our largest defect.

Against it: the offline SLURM package is not on disk, jobs are submitted by hand, and eight days
is thin. Start it only if Steps 1 and 2 are finished and submitted. It is the right lever for
the next challenge even if it does not land in this one.

## Submission discipline

- One submission per 12 h, only the latest counts. Every submission must pass
  `validation/structure_validation.py` and the stereo audit before it goes.
- Pre-committed swap rule stays: replace the standing entry only on exact McNemar p < 0.05 on
  the 114-target benchmark, measured under stereo-checked scoring.
- The substitution levers are exempt from that rule in one specific sense: a compound that
  scores a certain zero cannot be made worse. Those swaps need only a check that the
  replacement is stereo-correct, PoseBusters-passing and validator-clean.
- Attach the report link on the final submission. Without it the entry may not count at all.
- Leave 24 h of buffer. Do not plan anything for 16 December.

## Can we win?

Probably not, and the plan should not be sold as if we can. Realistic arithmetic: ~65-66% after
the re-selection, plus ~3 from Lever A, plus ~1 from Lever B, plus ~0-1 from Lever E, lands
around 70-71% under stereo-checked scoring. The leader was at 81% before the rescore. If they
are co-folding they take the same hit we did and the gap closes to single digits; if they are
template-based they barely move and 81% stays out of reach in eight days.

What is achievable is a large rank recovery — from 40th back into the top ten or better — and a
genuinely novel result to report. We measured the stereochemistry failure independently, from
the outside, before it was announced, and we have the only quantification of it we have seen:
42% of stereocentres inverted, 30 of 46 compounds with no correct sample in 25. That is worth
more than a leaderboard place.

Step 0 decides everything else. Read the rescore first.
