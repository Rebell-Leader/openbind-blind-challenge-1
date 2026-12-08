# Inference settings — the last open lever (CLOSED, negative)

## Question
Re-ranking and re-sampling were both closed (docs/12). The only remaining class of
intervention is one that **moves the sampled distribution itself**. Test: double the
pairformer recycles (10 → 20) and the diffusion steps (200 → 400), keeping the 25-sample
depth and the selection code identical, on the 114-target LOO set.

## Staged result — and why the first stage was misleading

**Stage 1 (60 targets: all 30 current failures + 30 random current successes).**

| | n | base | high |
|---|---|---|---|
| current successes | 30 | 29 | 30 |
| current failures | 30 | 1 | 4 |
| total | 60 | 30 | **34** |

Fixes 4, breaks 0, p = 0.125. Encouraging, and the zero regressions looked like a safety
guarantee. On this I projected roughly +3 points on the live board.

**Stage 2 (the remaining 54 targets — all current successes).**
Fixes 1, **breaks 3**. The "breaks 0" of stage 1 was a small-sample artefact: with only 30
successes exposed, a ~4% break rate is more likely than not to show zero.

**Combined, 114 targets:**

| | hits / 114 | % |
|---|---|---|
| base (cycle 10 / step 200) | 82 | 71.9 |
| high (cycle 20 / step 400) | 84 | 73.7 |

fixes 5, breaks 3, **net +2, exact McNemar p = 0.727**.

Pooling both ensembles (50 samples spanning the two settings, same selector) gives
**83/114** — between the two arms, better than neither (p = 1.000 against each).

## Structure of the effect
The change is not inert; it reshuffles:

- flip rate among base-**failures**: 5/32 = **15.6%**
- flip rate among base-**successes**: 3/82 = **3.7%**

It genuinely moves the mode, and moves it right more often than wrong. But on the live 400
we cannot tell failures from successes — every selector that might have told us was closed in
docs/12 — so the change must be applied blanket, and blanket the two rates nearly cancel:
on ~200 scored compounds, ~59 failures × 15.6% ≈ +9, ~141 successes × 3.7% ≈ −5, net ≈ +4
compounds (+2 points) with a confidence interval comfortably spanning zero.

## Decision
**Do not regenerate the 400.** A ~16 h regeneration that replaces a known-good live entry
(only the latest submission counts) on evidence of p = 0.727 is a bad trade. The 70.5%
submission of 2026-11-05 stands.

Note the methodological trap for the record: the stage-1 design deliberately enriched for
failures to gain power on the upside, which inflated the apparent benefit and starved the
downside of exposure. A failure-enriched subset can measure the *fix* rate honestly; it
cannot measure the *net* effect. Only the full paired set could.
