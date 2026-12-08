# Step 4 — where the remaining points actually are (and why we cannot reach them yet)

## Why this was worth doing
The live board decomposes our 10-compound gap to the leader cleanly:

| | us | emsciage (1st) |
|---|---|---|
| lDDT-PLI passes (contacts right) | 155 | 159 |
| near-misses (contacts right, BiSyRMSD ≥ 1.5) | **14** | **8** |
| successes | 141 | 151 |

So ~6 of the 10 are compounds where we already put the ligand in the right pocket.
Also worth recording: our `Successes` equals our `BiSyRMSD Successes` exactly (141 = 141),
so the single PoseBusters failure costs nothing — it lands on a compound that fails
BiSyRMSD anyway. **PoseBusters repair is not a lever for us.**

## The selection ceiling is large and real
Every one of the 2,850 Protenix samples behind the 114-target LOO set was scored
(`data/derived/e1c_per_sample.csv`), not just the selected pose.

- shipped medoid selection: **84/114 = 73.7%**
- perfect selector over the same samples: **96/114 = 84.2%**

Of the 30 failures, **12 contain at least one sample that would have passed all three
gates**. The right answer is generated and then thrown away. That is +10.5 points lying
inside ensembles we have already computed.

## Six independent selector families, none of which reaches it

| selector | hits / 114 | % |
|---|---|---|
| ORACLE (best sample) | 96 | 84.2 |
| **medoid (shipped)** | **84** | **73.7** |
| max Protenix `ranking_score` | 84 | 73.7 |
| max `iptm` | 83 | 72.8 |
| min smina affinity (Vina) | 82 | 71.9 |
| max ligand burial fraction | 82 | 71.9 |
| min most-exposed-atom distance | 82 | 71.9 |
| max total contacts | 81 | 71.1 |
| max ligand pLDDT | 80 | 70.2 |
| template-guided (nearest LOO analogue pose) | 78 | 68.4 |

**A learned combination of all of them does not help either.** An 18-feature gradient-boosted
classifier (every confidence field, smina, all five burial features, plus `centrality` — the
medoid statistic itself), scored out-of-fold under GroupKFold by target so no target's samples
cross the train/test split, selects **81/114**. Centrality alone on the identical subset also
selects **81/114**. The model extracts nothing beyond the geometric centrality the shipped
rule already uses. The signals are not merely weak; they are not complementary.

Within-target rank correlations are the real story — between-target correlations are a
confound (bigger ligands both score better and are easier):

- Protenix `ranking_score` vs −BiSyRMSD: median Spearman **0.142**
- smina affinity vs BiSyRMSD: median Spearman **−0.019** (no signal at all)

smina *looks* informative across targets (mean affinity −7.10 for correct poses vs −4.42
for wrong ones) and is worthless within one. Template-guided selection rises steeply with
analogue similarity (50% → 93% across the similarity bands) but never beats the medoid in
any band; head-to-head it wins 2 and loses 8. This is the same lesson E1c taught: the
analogue prior is informative exactly where Protenix is already right.

## Why more sampling cannot fix it either
Per target, the fraction of samples that are correct is bimodal — the model is
confidently right or confidently wrong:

| shipped medoid | 25th pct | median | 75th pct |
|---|---|---|---|
| succeeded (n=84) | 0.72 | **0.94** | 1.00 |
| failed (n=30) | 0.00 | **0.00** | 0.07 |

For the 12 recoverable failures the correct pose is a strict minority — median **12%** of
samples, maximum 44%, and **0 of 12** have it as the majority. The medoid is a majority-mode
estimator, so drawing 100 samples instead of 25 leaves the same mode on top. The 100-sample
depth run (E4) was stopped at 2% once this was measured: it could not have changed an answer.

## What this means
The ceiling is not generation and it is not sampling depth — it is that **no signal
available to us ranks a correct minority pose above a confident wrong majority**. Protenix's
own confidence, a physics score, and the analogue prior are all blind to it.

Consequently the only interventions with headroom left are ones that **move the mode**
rather than re-rank or re-draw samples: inference-time settings that change the sampled
distribution itself. That is what is being tested now (doubled pairformer recycles and
diffusion steps, same 25-sample depth, same LOO set, directly comparable to 73.7%).

## Status of levers
Closed by measurement: template transfer (E1), clash-aware transfer (E1b), head-to-head
(E1c), template-pool extension, OpenBind-0, DiffDock-L (docs/11_diffdock.md), PoseBusters
repair, sampling depth, and all six selection families above including their learned
combination.

Still open, and the only thing left with headroom: inference settings that change the
sampled distribution. Under test — doubled pairformer recycles (10→20) and diffusion steps
(200→400) at the same 25-sample depth, on a paired 60-target subset (all 30 current failures,
where change is possible, plus 30 randomly chosen current successes to detect degradation).
