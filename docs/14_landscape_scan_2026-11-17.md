# Landscape scan — OpenBind Blind Challenge 1 (ZIKV NS2B-NS3)

**Date:** 2026-11-17 · **Window reviewed:** since the 2026-11-07 close of the inference-settings line
**Status at scan:** interim rank 11/50 (71.2%, 285/400); live rank 10/57 (70.5%, 141/200)

---

## 1. Competition progress

The interim leaderboard (full 400, scored at the 2026-11-11 deadline) is now published, with a
compact-letter-display significance column.

| Rank | User | Success % | CLD | BiSyRMSD mean | lDDT-PLI mean | Successes | PB | lDDT-PLI pass | BiSyRMSD pass |
|---|---|---|---|---|---|---|---|---|---|
| 1 | stardust | 81.2 | a | 1.1818 | 0.9014 | 325 | 400 | 344 | 325 |
| 2 | zap! | 77.0 | b | 1.4564 | 0.8724 | 308 | 400 | 330 | 309 |
| 3 | emsciage | 76.0 | b | 1.5475 | 0.8544 | 304 | 400 | 322 | 305 |
| 4 | Scigantic | 74.2 | b,c | 1.5221 | 0.8666 | 297 | 400 | 327 | 297 |
| 5 | AmadeusBio | 74.2 | b,c | 1.5431 | 0.8623 | 297 | 400 | 322 | 297 |
| 6 | zhangzhan394340606 | 73.5 | b,c,d | 1.5172 | 0.8618 | 294 | 400 | 322 | 294 |
| 7 | ryanlinhvu | 72.5 | b,c,d | 1.6007 | 0.8507 | 290 | 400 | 313 | 290 |
| 8 | GiantWizard | 71.5 | d | 1.5742 | 0.8523 | 286 | 400 | 314 | 286 |
| 9 | ruebenkadosh | 71.5 | c,d | 1.6935 | 0.8464 | 286 | 399 | 313 | 286 |
| 10 | Golden_Eagle | 71.5 | d | 1.9627 | 0.8345 | 286 | 392 | 306 | 286 |
| **11** | **Blind_Protein_Master** | **71.2** | **d,e** | **1.7859** | **0.8438** | **285** | **396** | **314** | **285** |

Facts that matter:

- **A new entrant, `stardust`, is alone in significance group `a`** — statistically separated from the
  entire field, 4.2 points clear of second. Mean BiSyRMSD 1.18 Å against our 1.79 Å.
- **Gap to the leader is 40 compounds** on the full 400. Gap to rank 2 is 23; gap to the 74.2% tier is 12.
- Our diagnosis is unchanged and confirmed at 400-compound scale: **successes (285) = BiSyRMSD passes (285)**,
  so geometry is the sole binding gate. 29 compounds pass lDDT-PLI but miss the 1.5 Å gate (leader: 19).
  PoseBusters costs us nothing that BiSyRMSD does not already cost.
- Our row still reads **Model Report Link: Not submitted**. Per `docs/01_challenge_terms.md`, a method
  report or repo link must be attached for final-leaderboard inclusion. `docs/METHODS_REPORT.md` is
  written but unpublished — this is an administrative risk, not a scientific one, and it is free to fix.

## 2. What the disclosed competitor methods say

Three entries at or above our rank publish method reports. Two of them converge on the same lever.

- **Scigantic (rank 4, 74.2%)** — states plainly that their submission is a **Protenix fine-tune**,
  against the 64.5% OpenBind-0 baseline.
- **zhangzhan394340606 (rank 6, 73.5%)** — primary pose source is **Protenix v1.0.0 fine-tuned on public
  Zika NS2B-NS3 complexes** (~294 entries / ~264 unique ligands), fused by consensus with the OpenBind-0
  baseline and MCS template transplantation. They report that on held-out public Zika complexes the
  fine-tuned model recovered more complexes than the OpenFold3 fine-tune baseline. They evaluated
  **Boltz-2 zero-shot and did not use it**. Their stated dominant failure modes are fragments (<=18 heavy
  atoms) and low-MCS-coverage compounds — identical to ours.
- **Golden_Eagle (rank 10, 71.5%)** — no GPU, no co-folding: **MCS-guided template transfer plus
  protein-aware constrained minimisation**. Their 41-complex benchmark: template transfer 34.1%,
  +protein-aware minimisation **39.0%**, Boltz-2 rank-0 24.4%, Boltz-2 oracle-over-5 34.1%, Boltz-2 with
  pocket restraints 19.5% (restraints *degrade* it). Boltz-2 confidence is anti-correlated with RMSD
  (Spearman -0.59). They report MCS coverage (matched atoms / query heavy atoms) as a strong a-priori
  predictor (Spearman -0.80 vs BiSyRMSD), with 220 of the 400 compounds at coverage >= 0.8 where their
  benchmark pass rate is 88%, and 0% below 0.6.

Bearing on our own closed lines: **three independent parties now report Boltz-2 as a weak generator on
this target** (organisers' 30.5% baseline, Golden_Eagle's 24.4%, zhangzhan's discard). That arm can stay
closed. Conversely, Golden_Eagle implemented exactly the step our E1b left open — restrained minimisation
*in the protein field* — and gained 34.1% -> 39.0% from it.

## 3. New models and repositories

| Thing | Date | Open weights | Assessment for this challenge |
|---|---|---|---|
| **OpenDDE** (`aurekaresearch/OpenDDE`, v1.2.0) | Oct 2026 | Yes, Apache-2.0, HF | 655.8M params, Protenix-style CLI (`opendde pred -i ... --sample --step --cycle`) so it is near drop-in for our pipeline. **But `data_cutoff` is 2021-09-30** (per `model_manifest.json`) — on a target whose accuracy tracks training coverage, that is a severe handicap versus our 2025-06-30 Protenix checkpoint. Interesting as a *fine-tuning base*, not as a zero-shot swap. |
| OpenDDE v1.2.0 constraint-guided inference | Oct 2026 | — | Antibody-antigen interface steering. Not applicable. |
| **OpenFold3 0.5.1** | Oct 2026 | Same weights | Memory/determinism engineering only; checkpoint unchanged from the `of3-ob-2025-06-30-174k.pt` we already measured. No reason to revisit. |
| AlphaFold3 v3.0.5 | Oct 2026 | Restricted | Licence precludes use; organisers' own AF3 baseline is 52.5%. |
| Boltz | last push May 2026, v2.2.1 | Yes | Three independent negatives on this target (above). Closed. |
| **SoupFold** (`hsjang0/soupfold`) | Nov 2026 | Code | Fuses pair representations across AF3/Protenix/ESMFold2/OpenDDE. Requires running several backbones plus learning transfer maps — too heavy for a four-week window. |
| **BridgeDock** (arXiv 2611.00795) | Oct 2026 | No code found | Apo->holo diffusion bridge over a pretrained co-folding backbone. Premise is a large conformational search space; our receptor is one rigid crystal form (29HN), so the premise largely does not apply. |
| **Pyrite** (arXiv 2611.14511) | Nov 2026 | Benchmark | Pose-*ranking* benchmark: expert chemists score near chance; LLM-guided feature discovery reaches 74% pairwise. Our selection ceiling is the largest theoretical headroom (73.7% medoid -> 84.2% perfect selector on the 114-target LOO set), but we have closed six selector families, and where the medoid fails the correct pose is a strict minority (median 12% of samples). A 74%-pairwise ranker would be swamped. |
| **Vilya-2** (arXiv 2607.25156) | Jul 2026 | No | Claims SOTA small-molecule docking; no public code or weights located. Not actionable. |
| **Pearl / DeCAF** (arXiv 2606.08375) | Jun 2026 | Distillation code only | Teacher model is proprietary (Genesis). Distillation buys inference speed, not accuracy. |
| **Inference-Time Projection** (arXiv 2610.07037), **AtomSteer** (arXiv 2610.38517) | Oct 2026 | — | Physical validity / stereochemistry. We are at 396/400 PoseBusters and every PB failure lands on a compound that fails BiSyRMSD anyway. Zero value here. |

## 4. New data

**None.** An RCSB sequence search at 90% identity against the 202-residue NS3 protease construct returns
**0 entries released since 2026-06-01**. The only Zika deposition since October is **9VWM**, a cryo-EM
whole-virion/Fab 1C11 complex — irrelevant to protease ligand posing. PubMed Aug-Nov 2026 on Zika
protease returns MD, docking and natural-product work; no new co-crystals, no new datasets. The public
structural prior this challenge rests on is static, and our template pool is already complete against it.

## 5. Levers, ranked

**A. Target-specific fine-tuning of the co-folding model — the one genuinely new lever.**
Never tested by us. Independently used by two disclosed entries above us. It is the only intervention in
the "moves the mode" class, which our own analysis identified as the sole remaining source of headroom
(the medoid is a majority-mode estimator, so deeper sampling and better selection provably cannot help on
the compounds we get wrong). Protenix ships the machinery: `finetune_demo.sh`, `runner/train.py`,
`scripts/prepare_training_data.py`, `docs/prepare_training_data.md`.

Two caveats to design around:
  1. Our inference checkpoint `protenix_base_20250630_v1.0.0` has **already trained on public ZIKV
     structures through June 2025**. Fine-tuning it on that same corpus re-weights information it has
     seen rather than adding any — the gain may be smaller than for a 2021-cutoff base. zhangzhan
     fine-tuned Protenix *v1.0.0*, and the demo script fine-tunes `protenix_base_default_v1.0.0` from a
     `before2109` dataset, i.e. a base for which the ZIKV corpus *is* new information. Worth running both
     arms, and OpenDDE (2021-09-30 cutoff) is a third such base.
  2. Compute: the documented profile is ~34 GB peak at `train_crop_size 384` / `diffusion_batch_size 48`
     on an A100-80G. Our complex is ~218 residues plus ligand, so crop 256 and a smaller diffusion batch
     should cut that substantially, but 12 GB locally is tight. **Modal is available** as a BYOC target
     for an A100/H100.

Evaluation is already built: the 114-target LOO set, the 28-compound post-cutoff benchmark, and the
organisers' own evaluator. **The leave-one-out protocol becomes mandatory here** — a model fine-tuned on
public ZIKV complexes and then scored on those same complexes will report a meaningless number.

**B. Protein-field restrained minimisation, routed by MCS coverage — cheap, uses existing tables.**
Our E1b explicitly recorded that the residual PoseBusters failures "need a restrained minimisation IN THE
PROTEIN FIELD", and we never built it. Golden_Eagle did, and measured +4.9 points from it. Separately,
MCS coverage is a better stratifier than the ECFP4 Tanimoto bands we used. Honest counter-evidence: our
E1c head-to-head put Protenix ahead of transfer in *every* ECFP4 band including >= 0.7 (90% vs 63%), and
Golden_Eagle's own top-coverage pass rate is 88% — below our Protenix's 90% in its top band. So a
coverage-routed hybrid is unlikely to gain much. Low expected value, but the per-compound tables already
exist, so the test is hours not days.

**C. Administrative — publish the method report.** Free, and required for final-leaderboard inclusion.

**Not worth pursuing:** Boltz-2 (three independent negatives), OpenDDE zero-shot (2021 cutoff),
OpenFold3 0.5.1 (same weights), physical-validity projection methods (no PB headroom), pocket restraints
(measured to *degrade* co-folding on this target), SoupFold / BridgeDock / Vilya-2 / Pearl (no usable
artefacts within the window).
