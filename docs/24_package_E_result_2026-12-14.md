# Package E result — 2026-12-14

Submitted 2026-12-14 22:23 UTC. Read from the live leaderboard the same hour.

| | package C | package E |
|---|---|---|
| Success rate | 70.0% | **70.5%** |
| Rank | 29 | **25** |
| Successes (of 200) | 140 | 141 |
| Submitted | 2026-12-09 21:49 UTC | 2026-12-14 22:23 UTC |
| Bot feedback | `blind_challenge_381: stereo_dbond` | **none — all accepted** |

Predicted +0.5; realised +0.5. Four places, on one compound.

## What the +1 does and does not tell us

E changed exactly six compounds against C: `381` plus the five degenerate centres `183`,
`210`, `225`, `267`, `340`. The live board scores roughly half the set, so only about three of
those six are even in the scored half. A net +1 is therefore consistent with the simplest
reading — **381 recovered, and the degenerate centres were score-neutral** — but it does not
prove it, and the arithmetic cannot separate the two groups.

The bot now reports nothing. That is the stronger signal: `381` was being explicitly zeroed as
`stereo_dbond` and no longer is, which confirms the CIP checker in `scripts/stereocheck.py`
agrees with the organisers' check on the one compound where we previously disagreed with it.

## The degenerate-centre trade, resolved

Docs 20 and 21 framed repairing the five latent centres as a real gamble: they were passing on
a CIP call that is numerically arbitrary at |chiral volume| 0.003–0.13, and repairing `267`
moves it 0.81 Å. The measured answer is that it cost nothing.

So their value is not score, it is **insurance**. They were passing on a coin flip that the
organisers' scorer could land either way on any rescore, and two of them (`267`, `340`) read
R→S under the stricter checker. The final leaderboard rescores the full 400. Removing six
arbitrary calls before that happens is worth more than the 0.5 points it showed on the live
half.

## Position

25th of ~90. 70.5% is a four-way tie (ranks 25–28); one more compound is 24th, two is about
22nd. Leader `stardust` unchanged at 83.0%.

A new disclosed entrant appeared level with us: `Boltz1`, 70.5%, rank 26, with a report link.
Worth a look only because it is level, not ahead.

## Next

Submission windows left: one opens ~10:23 UTC on 2026-12-15, a second ~22:23 UTC. Doc 18's rule
stands — leave 24 h of buffer, plan nothing for the 16th. So realistically **one** window is
usable for a measured change, and the second is a revert path.

Tier 1a then 1b, per docs/23. If no arm clears its pre-registered threshold, 70.5% stands.
