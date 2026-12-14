# Endgame plan — 2026-12-09, six usable days

Close 2026-12-16 23:59 UTC. Doc 18's rule stands: leave 24 h of buffer, plan nothing for the 16th.
Live entry `avaliev` 70.0%, rank 22 of 87. Leader `stardust` 81.0%.

## 1. What changed today

**OpenStructure runs locally again.** A separate conda environment gives OST 2.12.0 — the version
the stack was validated against — and it reproduces the stored 28-structure benchmark
bit-for-bit (28/28 identical to <1e-3 on BiSyRMSD, lDDT-PLI and lDDT-LP). Every measurement
below is now possible without the workstation. This was the gate on everything.

**The repair is safer than its displacement bound suggested.** Forcing the chirality-constrained
re-embedding onto benchmark poses that were already stereochemically correct moves BiSyRMSD far
less than it moves atoms:

| | displacement | change in BiSyRMSD |
|---|---|---|
| median | 0.26 Å | +0.019 Å |
| max | 0.45 Å | 0.068 Å |

Worst observed ratio of BiSyRMSD change to displacement is about 22%. No pass became a failure.
The one active-site compound improved slightly (0.810 → 0.786) and stayed a success. Caveat: only
9 of 28 benchmark compounds carry a stereocentre and 8 of those bind at a remote site, so this
bounds the damage well but says little about gains.

Consequence: the objection to package E — that repairing 267 (0.81 Å) and 183 (0.59 Å) risks
losing a pass — is weaker than stated. At the observed worst ratio, 0.81 Å of displacement
implies roughly 0.18 Å of BiSyRMSD movement.

## 2. Where the remaining gap actually is

Per 200 scored compounds, against the leader:

| | us | leader | gap |
|---|---|---|---|
| PoseBusters successes | 199 | 200 | +1 |
| lDDT-PLI successes | 153 | 171 | +18 |
| BiSyRMSD successes | 140 | 162 | +22 |
| **Successes** | **140** | **162** | **+22** |
| BiSyRMSD (mean) | 1.760 | 1.156 | |
| lDDT-LP (mean) | 0.973 | 0.985 | |

Our successes equal our BiSyRMSD successes exactly: **BiSyRMSD is the binding constraint.**
13 compounds clear lDDT-PLI and fail BiSyRMSD; closing only those is worth 6.5 points.

42 of 87 entrants now sit at PoseBusters ≥ 199/200, median success rate 69.2%. Chemistry is
table stakes. The field separates on pose accuracy, and that is where any further work must go.

**This retires the main argument for the fine-tune.** Doc 18 §5 justified it on the 42%
stereocentre inversion rate being a qualitative mode error of the kind LoRA fine-tuning is known
to fix. That defect is now repaired post-hoc for zero GPU cost. What remains is a quantitative
pose-accuracy gap, which is exactly the regime where KR LAB Bio measured +5.2 in backtest decay
to +0.5 live on this challenge.

## 3. Tier 1 — free, CPU, measurable now. Do these first.

**1a. Rebuild the LOO-114 scoring loop under OST.** The 28-structure benchmark is dominated by
remote-site binders and is a poor proxy; LOO-114 is the instrument the 84/114 Protenix baseline
and the pre-committed McNemar rule are keyed to. Needs `work/pred_e1c*` staged from the
workstation backup. Half a day. Everything below depends on it.

**1b. Protein-field refinement of the Protenix poses — the one untested cheap lever.**
E1d applied restrained minimisation to *template-transfer* poses (38.6% → 42.1%, McNemar
p = 0.22) and never to our own. Three independent 2026 results support the direction: physics
refinement of Boltz poses recovering near-experimental accuracy
([Zhang 2026](https://doi.org/10.1038/s44386-026-00066-1)), MMFF94 energy guidance improving
strain by up to 75% without retraining ([Lai 2026](https://doi.org/10.1186/s13321-026-01198-2)),
and a sampling-time variant for diffusion predictors
([Kim 2026](https://doi.org/10.64898/2026.11.26.769546)). The machinery already exists in
`clashfix.py` and `e1d_protein_field_min.py`.
Kill criterion: no improvement on LOO-114 at exact McNemar p < 0.05. One day.
Realistic upside: the 13 lDDT-PLI-clearing near-misses are the target; even a third of them is
+2 points.

**1c. Re-derive the per-compound failure decomposition** on LOO-114 under stereo-corrected
scoring, so any later bet is aimed rather than hoped. Half a day, falls out of 1a.

## 4. Tier 2 — small GPU, cheap, clear kill criterion

**2. Resampling probe.** 100 extra diffusion samples for 5 compounds that currently fail.
Abandon immediately if fewer than 2 of 5 produce a sample that is both stereo-correct and under
1.5 Å. The bimodality result (METHODS_REPORT §5: where the medoid fails, 0% of samples are
correct) predicts failure, which is exactly why it is worth half a day to falsify cheaply.
Hardware: the RTX 4080 (16 GB, Ada, bf16 fine) or ~2 h on a rented A100.

## 5. Tier 3 — the fine-tune. Honest assessment: probably not this challenge.

The offline package is built and validated (`zikv_hpc_pkg.tar.gz`, 30.8 MB, 229 files, stages
00–05; bash -n and py_compile clean, 199 CIFs, folds 140/142 train and 57/57 eval).

Cost, from the 2026-11-17 estimate: ~4.8 s/step on A100-40GB, peak ~20 GB, 4000 steps × 2 folds
≈ 11 GPU-hours ≈ $23 at Modal's $2.10/h, less on RunPod. One fold alone is ~$8–12, inside the
€20/month cap.

Hardware notes that matter:
- **A100 / L4 / RTX 4080**: documented settings (bf16, cuequivariance, diffusion_batch_size 48).
  The 4080's 16 GB is below the ~20 GB peak, so drop dbs to ~24–32.
- **Kaggle T4 and Colab free T4**: SM75, no bf16 and no TF32, and the cuequivariance triangle
  kernels want SM80+. Needs `--dtype fp32 --triangle_attention torch
  --triangle_multiplicative torch` and dbs ~16, which roughly doubles step time. With Kaggle's
  12 h session cap and 30 GPU-h/week, one fold is a tight single session with no restart room.
  Workable but the worst option of the three.
- **RunPod A100-40GB**: the cleanest paid path and now reachable via MCP from this session.

Four engineering gaps remain unresolved and are the real risk, not the money: the custom dataset
registration in the Protenix data config (the main unverified glue), the training MSA layout,
templates disabled to match inference, and CCD cache regeneration. The smoke test
(`03_smoke.sbatch`, 50 steps) exists to replace the estimates with measurements before anything
is committed.

**Recommendation: do not start the fine-tune for this challenge.** Six days, four unverified
integration points, a published warning that backtest gains do not transfer here, and the
defect that justified it already fixed. It remains the right lever for the next challenge, and
the package is ready to run whenever the cluster is.

## 6. Order of work

1. Submit package E when the 12 h window opens (0 CIP defects, PoseBusters 400/400,
   validator clean). Keep the report link attached.
2. Tier 1a + 1c — restore the real benchmark. Half a day.
3. Tier 1b — refinement sweep with its kill criterion. One day.
4. If 1b pays, build a package, verify with `verify_submission.py`, submit.
5. Tier 2 probe only if time remains after 1b.
6. Push the updated `METHODS_REPORT.md` to the public repo. The leaderboard link currently
   serves the stale 2026-12-08b version.

## 7. What to expect

Realistic: 70.0% plus 0.5 from package E, plus 0 to 2 from refinement. Call it 70.5–72.5%,
rank somewhere in the mid-teens. The leader at 81.0% is not reachable in six days by any lever
measured here.

What is genuinely novel and worth the write-up regardless of placing: the stereochemistry
failure was measured independently, from the outside, before it was announced; the bimodal
split between proper and collapsed centres was quantified; and chirality-constrained
re-embedding was shown to recover 7 points of live score where re-selection could not.
