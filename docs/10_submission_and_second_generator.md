# First submission, ensemble spread, and the second-generator test

2026-11-06.

## 1. We are on the board: #7, 70.5%

`Blind_Protein_Master`, submitted 2026-11-05 11:07 UTC, **70.5% (141/200)**, rank 7 of 34.
Leader `emsciage` 75.5% (151/200) — a **10-compound** gap.

| | ours | leader |
|---|---|---|
| success | 70.5% (141) | 75.5% (151) |
| mean BiSyRMSD | **1.7115** | 1.5492 |
| mean lDDT-PLI | 0.8420 | 0.8500 |
| PoseBusters | 199/200 | 200/200 |
| lDDT-PLI passes | 155 | 159 |
| BiSyRMSD passes | 141 | 151 |

Two things the live result confirms from the local work: **BiSyRMSD is the only binding
gate** (155 compounds clear lDDT-PLI, 141 clear BiSyRMSD, and success = 141), and our
**mean BiSyRMSD is the worst in the top seven**, i.e. we lose on a fat tail rather than a
uniform deficit. One PoseBusters failure on the live half matches the 3/400 known full-set
failures.

## 2. Ensemble spread predicts failure

Mean pairwise symmetry-corrected ligand RMSD across each compound's 25 samples, after
protein superposition (`scripts/ensemble_spread.py`).

On the 28-compound benchmark, where the answers are known:

| | n | median spread |
|---|---|---|
| successes | 7 | **0.62 Å** |
| failures | 21 | **2.63 Å** |

Spearman(spread, BiSyRMSD) = **0.483**, p = 0.009. Thresholded: 0/8 succeed above 3 Å;
4/6 succeed below 1 Å; only 2 of 21 failures were confidently predicted.

This is a genuine within-model signal, and it is *not* the same thing as the model
confidence heads that the prior art measured at or below chance — it is ensemble
self-consistency.

On the real 400 the ensembles are much tighter (median spread 0.45 Å) and only **33
compounds exceed 2 Å**, 27 of them in the template-less subset:

| subset | n | median spread | diffuse >2 Å |
|---|---|---|---|
| template-rich, non-fragment | 229 | 0.34 | 4 |
| template-rich, fragment | 13 | 0.95 | 2 |
| template-less, non-fragment | 98 | 0.52 | 16 |
| template-less, fragment | 60 | 0.93 | 11 |

So spread is a usable **router** for sending hard compounds elsewhere, but it flags only
~33 of the ~118 compounds we are getting wrong. Most of our failures are confidently wrong.

## 3. OpenBind-0 as a second generator — redundant, not just worse

Getting it running took three sandbox-specific fixes, all now in
`scripts/run_openfold_fork.py`: the dataloader's `forkserver` start method needs AF_UNIX
sockets (forbidden here), falling back to `fork` kills the worker because forking after
CUDA init is unsafe, so the data pipeline runs in-process with `num_workers=0`; and the
MSA parser rejects Protenix-format a3m, so MSAs come from the ColabFold server instead.
It fits in 12 GB and runs at ~50 s per 5 samples.

Head-to-head on the 28-compound benchmark, **both at 5 seeds × 5 samples**, same
references, same scorer:

| | success | mean BiSyRMSD |
|---|---|---|
| Protenix | **7/28 (25.0%)** | 9.90 |
| OpenBind-0 | 3/28 (10.7%) | 10.30 |

By corrected site: active 7 vs 3 (of 14), peripheral 0 vs 0 (of 3), remote **0 vs 0** (of 11).

The decisive number is not the headline but the overlap:

- compounds **only** OpenBind-0 gets: **0**
- compounds only Protenix gets: 4
- both: 3
- **union / oracle pick: 7/28 — exactly Protenix alone.**

OpenBind-0's successes are a strict **subset** of Protenix's. There is no complementarity
to exploit, so neither switching to it nor ensembling the two can gain anything here. That
forecloses the whole second-generator line, not merely this checkpoint — and it is
consistent with the Scigantic measurement that Protenix beats OpenBind-0 by 8.8 points per
sample on the consortium's own benchmark.

**Step 2 is closed.** Caveat: n = 28 and the benchmark is deliberately hard; OpenBind-0
might fare better on the easy bulk of the 400. But a zero-unique-win subset relationship is
strong evidence against the thing we wanted it for.

## 4. Where that leaves the plan

Three of the five candidate levers are now closed by measurement: template transfer (E1c),
the template-pool extension, and the second generator. Both generators score **0/11** on
genuine secondary-site references, so that gap is untouched by anything tried so far.

1. **DiffDock (step 3) is now the only untested lever with a clear target.** It is blind —
   it samples the whole protein rather than conditioning on the active site — and the test
   set exists: the 11 genuine secondary-site references where Protenix *and* OpenBind-0
   both score 0. Any score above zero there is a strict improvement, with the guard that it
   must not degrade the 14 active-site compounds where Protenix gets 7.
2. **Targeted resampling (step 4)** is now evidence-backed but small: the 33 diffuse
   compounds on the 400. Worth one bounded run, not a uniform re-generation.
3. **The fat tail.** Our mean BiSyRMSD 1.71 against the leaders' 1.52–1.65 says the losses
   are concentrated. Spread identifies only part of that tail; what distinguishes the
   confidently-wrong remainder is still unknown and is the most valuable open question.
