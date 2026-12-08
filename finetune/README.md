# Protenix target-specific fine-tune — preparation package

Prepared 2026-11-17. **Nothing here has been executed yet.** Scripts are written against the
Protenix 2.0.0 documentation (mirrored in `../refs/protenix_docs/`) and are marked where a step
needs verification during the smoke test.

## Why this lever

Our own analysis closed every other route: per-target correctness is bimodal, the medoid is a
majority-mode estimator, and wherever it fails the correct pose is a strict minority (median 12% of
samples). Deeper sampling therefore cannot help, and six selector families failed to beat the medoid.
Only an intervention that **moves the mode** has headroom. Target-specific fine-tuning is the one such
intervention we have never tested.

Independent corroboration from the interim leaderboard (2026-11-17): **Scigantic (rank 4, 74.2%)
states their submission is a Protenix fine-tune**, and **zhangzhan394340606 (rank 6, 73.5%) fine-tuned
Protenix v1.0.0 on public Zika NS2B-NS3 structures**. Both sit above our 71.2%.

## The corpus

From `data/derived/public_ligand_sites.csv`, restricted to ZIKV NS2B-NS3 protease entries carrying a
bound ligand:

- **199 liganded protease entries** / 204 (entry, component) rows, **198 unique InChIKey first blocks**
- site classes: 175 active, 16 remote, 9 peripheral, 4 unknown

An entry can hold more than one distinct ligand, so the leakage guard excludes a training entry if
**any** component it contains falls in the held-out set — not just its first. Verified: 0 leaking
entries in either fold.

The 16 remote-site entries are deliberately **kept in**. Our 400-compound run showed the secondary-site
mode is effectively absent from the Protenix ensemble (only 14 of 10,000 samples placed beyond 12 A) —
a generation-side limitation. Fine-tuning is the only mechanism that could introduce that mode, so
removing those entries would forfeit the one chance at the ~14 secondary-site compounds.

## Evaluation design — this is the part that is easy to get wrong

A model fine-tuned on public ZIKV complexes and then scored on those same complexes reports nothing.
The split is therefore **by InChIKey first block**, not by entry: the same component appears in several
entries, so an entry-level split would leave an exact copy of the test ligand in training.

Analogues are deliberately **left in** training. At deployment the blinded 400 have 0 exact matches but
245 analogues at Tanimoto >= 0.5 among public ligands, so a split that stripped analogues would measure
a harder problem than the real one and understate the benefit.

K = 2 folds over the 114-target LOO set:

| fold | train entries | train ik1 | eval targets | stock Protenix hits |
|---|---|---|---|---|
| 0 | 140 | 141 | 57 | 42 |
| 1 | 142 | 141 | 57 | 42 |

Two training runs cover all 114 targets, and the stock hits sum to **84/114 = 73.7%**, exactly our
established baseline — so the fine-tuned result is directly comparable to it on the same targets with
the same scorer.

The stock baseline is *inflated* here: `protenix_base_20250630_v1.0.0` has already trained on these
pre-cutoff structures. That biases against the fine-tune, which makes any positive result conservative.

**Decision rule, fixed in advance.** Adopt only if the fine-tune beats 84/114 on the pooled 114 targets
at exact McNemar p < 0.05. Our own methodological lesson applies: a failure-enriched subset measures the
fix rate honestly but starves the downside of exposure, so the *full* paired set decides, not a subset.

## Compute estimate

Our complex is small: NS2B 46 + NS3 168 = 214 residue tokens, plus one token per ligand heavy atom
(median 18, p90 34) => **N_token ~ 232-248, N_atom ~ 1750**. `train_crop_size 384` therefore never
crops, and the documented reference profile (crop 384, `diffusion_batch_size` 48: 12 s/step, 34 GB peak
on A100-80G) scales down.

Assuming triangle ops O(N^3) and the diffusion module linear in atoms, weighted 60/40:

- speed factor **0.40** => **~4.8 s/step on A100-80G**, ~2.7 s/step on H100
- peak memory **~20 GB** (10 GB fixed for weights + fp32 master + Adam + EMA, ~10 GB activations)
  => **fits A100-40GB**, comfortable on A100-80GB

At 4,000 steps x 2 folds (Modal rates, Nov 2026):

| GPU | $/h | GPU-hours | cost | band on the scaling assumption |
|---|---|---|---|---|
| A100-40GB | 2.10 | 10.7 | $23 | $18-34 |
| A100-80GB | 2.50 | 10.7 | $27 | $21-40 |
| H100-80GB | 3.95 | 6.0 | $24 | $19-35 |

Evaluation inference is negligible (114 targets x 5 seeds ~ 0.7 GPU-h, ~$2). Data prep is CPU-only,
minutes. **Budget $60-100 including one smoke test and one failed or restarted run.**

The memory and throughput figures are extrapolations, not measurements. Step 0 of the run is a
50-step smoke test that reports actual s/step and peak memory; if they land outside the band above,
re-cost before committing the full schedule.

## Training schedule

Deliberately more conservative than `finetune_demo.sh`, which uses lr 1e-3 — appropriate for a large
general corpus, too hot for 140 near-identical complexes.

- `lr` 2e-4, `warmup_steps` 100, `max_steps` 4000
- `diffusion_batch_size` 48, `train_crop_size` 384 (no-op at our size), `dtype bf16`
- `ema_decay` 0.999, checkpoint + held-out eval every 250 steps
- base checkpoint `protenix_base_20250630_v1.0.0` (the one we run at inference)

**Overfitting is the main risk**: 140 complexes of one pocket, and no general-PDB background data to mix
in (the full wwPDB training set is ~1.5 TB and is not worth downloading for this). Mitigation is the
short schedule, the low LR, EMA, and early stopping on the held-out fold — the eval every 250 steps is
the real control, not the step cap.

**Second arm, if the first disappoints.** Our checkpoint has already trained on public ZIKV structures
through June 2025, so fine-tuning it re-weights information it has already seen rather than adding any.
`protenix_base_default_v1.0.0` is trained on a `before2109` dataset, for which the post-2021 ZIKV corpus
*is* new information — and that is the base zhangzhan used. If arm 1 is flat, arm 2 is the more
informative experiment, not a retry.

## Files

| file | purpose |
|---|---|
| `01_build_corpus.py` | rebuilds the corpus and folds from the derived tables (reproducible) |
| `02_prepare_data.sh` | CIF collection, CCD cache refresh, `prepare_training_data.py`, MSA layout |
| `03_modal_finetune.py` | Modal app: image, volume, smoke test, training function |
| `04_evaluate.py` | inference with the fine-tuned checkpoint, medoid selection, scoring, McNemar |
| `zikv_protease_corpus.csv` | 199 entries with component, InChIKey block, site class, release date |
| `fold{0,1}_train_pdbs.txt` | PDB id lists for `--data.<set>.base_info.pdb_list` |
| `fold{0,1}_eval_targets.csv` | held-out targets with their stock-Protenix outcome |

## Known gaps to resolve during the smoke test

1. **Custom dataset registration.** `finetune_demo.sh` restricts an existing named dataset
   (`weightedPDB_before2109_wopb_nometalc_0925`) via `base_info.pdb_list`. We are supplying our own
   bioassembly directory and indices CSV, so a dataset entry must be registered in the Protenix data
   config. This is the main piece of glue code and it is unverified.
2. **MSA layout.** Training expects `mmcif_msa_template/<idx>/{pairing,non_pairing}.a3m` plus
   `common/seq_to_pdb_index.json`. We already have MSAs for the two construct chains at
   `data/msa/{NS2B,NS3}/`, but entries differ in construct boundaries and some are single-chain linked
   constructs, so `scripts/msa/step1-get_prot_seq.py` will find more than two unique sequences. Any
   extras need an MSA from the Protenix server (allowlisted).
3. **Templates.** `hmmsearch.a3m` is absent; training must run with templates disabled, matching our
   inference configuration.
4. **CCD cache** must be regenerated for components newer than 2024-06-08 (`scripts/gen_ccd_cache.py`).
