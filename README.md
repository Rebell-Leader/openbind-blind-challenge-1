# OpenBind Blind Challenge 1 — Zika NS2B-NS3 protease

Method, code and working record for the structure-prediction track of the
[first OpenBind Blind Challenge](https://openbind.uk/news/now-live-announcing-the-first-openbind-blind-challenge-zika-virus-ns2b-ns3-protease/):
predict the bound complex for 400 blinded compounds against the Zika virus NS2B-NS3 protease.

Leaderboard alias **`avaliev`** (formerly `Blind_Protein_Master`). Full write-up in
[`METHODS_REPORT.md`](METHODS_REPORT.md).

Live score **70.5%** (141/200), rank 25, as of 2026-12-14.

## Method in one box

```
Protenix 2.0.0, checkpoint protenix_base_20250630_v1.0.0
  → cached MSA (searched once, reused for all 400)
  → 5 seeds × 5 diffusion samples per compound (25 poses)
  → discard samples failing PoseBusters
  → ensemble medoid after CA superposition
  → chirality-constrained re-embedding of every defective stereocentre,
    restrained to the selected pose
  → protein-field declash of any remaining clash
  → verify (CIP stereo + PoseBusters + organisers' validator) and ship
```

One generator. No template transfer and no docking — both were built, measured and dropped.
Those negative results are most of what this repository is for. The chemistry repair stage at
the end was added late and is the single largest gain we made.

## Headline findings

**Repairing stereochemistry was worth seven points of live score, at zero GPU cost.** Rebuilding
the defective centre — rather than selecting a different sample, which cannot work when every
sample shares the defect — took the entry from 63.0% to 70.0%, successes 126 → 140 of 200 and
PoseBusters successes 181 → 199. The whole stage is RDKit.

**Stereochemistry is the largest single defect in co-folding output, and a geometric success
criterion will not catch it.** 84 of the 400 challenge compounds have a defined tetrahedral
stereocentre. Our submitted poses got 38 right, **36 inverted**, and 10 so near-planar that no
CIP code can be assigned from the coordinates — a 42% inversion rate. PoseBusters `dock` mode
does not compare stereochemistry against the reference, so these scored as successes until the
organisers added a stereo check. Across 25 samples per compound, 30 of the 46 affected compounds
contain *no* stereochemically correct sample, so it is a mode error rather than sampling noise.

**Pose selection is a dead end on this target.** The shipped medoid reaches 84/114 on our
leave-one-out benchmark; a perfect selector over the identical samples reaches 96/114. Nothing
recovers the gap — not model confidence, ipTM, Vina/smina affinity, ligand burial, pLDDT, or an
18-feature gradient-boosted combination evaluated out-of-fold. Per target, correctness is
close to bimodal: where the medoid succeeds a median 94% of samples are correct, and where it
fails usually none are. December's audit qualifies the "none" — in ten of 101 valid scored
public examples a correct sample is present and we do not pick it, nine of them fragments, and
a pre-registered rule aimed at exactly those ten made the benchmark worse. See report §9.

**Template transfer loses to co-folding here.** 38.6% against 73.7% on the same 114 targets,
and adding protein-field restrained minimisation only brings it to 42.1%.

**A PDB carries no bond orders.** Read without a SMILES template, our original ligands perceive
as fully saturated — aromatic rings aliphatic, the amide carbonyl an alcohol. 0 of 400 reproduce
the challenge SMILES. With bond-order CONECT records, 350 of 400 do and all 400 recover
aromaticity. Anyone submitting co-folded complexes as PDB should write them.

## Layout

| path | contents |
|---|---|
| `METHODS_REPORT.md` | the method report submitted to the challenge |
| `publish/huggingface/` | the same report as a Hugging Face model card |
| `scripts/` | every script referenced in the report |
| `docs/` | the working record, numbered in the order the work happened |
| `data/derived/` | result tables backing every number in the report |
| `finetune/` | target-specific fine-tuning preparation (not completed — see report §11) |

Key scripts:

- `select_poses.py` — the production selector: PoseBusters filter, then ensemble medoid after CA superposition
- `stereocheck.py` — CIP-label stereo verification from the pose's own 3D coordinates (replaces `stereo_audit.py`, which is kept only as the record of a bug; see report §6e)
- `stereofix.py`, `stereofix2.py` — chirality-constrained re-embedding restrained to the shipped pose
- `clashfix.py` — protein-field declash that cannot undo a chirality fix
- `verify_submission.py` — the pre-submission gate: CIP stereo, PoseBusters, organisers' validator
- `loo_common.py`, `tier1a_loo_baseline.py`, `tier1b_refine_protenix.py`, `tier2_resample_probe.py` — the LOO-114 measurement harness, with an exact McNemar test and pre-registered kill criteria
- `stereo_audit.py` — deprecated, superseded by `stereocheck.py`
- `reselect_stereo.py` — re-selects from the stereochemically correct subset, importing the selector above rather than reimplementing it
- `add_ligand_conect.py` — adds bond-order CONECT records without touching coordinates
- `score_local.py`, `build_benchmark.py` — local scoring and the leave-one-out benchmark
- `e1_template_loo.py`, `e1b_template_loo.py`, `e1d_protein_field_min.py` — the template-transfer arm
- `smina_rescore.py`, `score_diffdock.py`, `run_openfold_fork.py` — the rejected second generators and selectors

## Not included

- **Predicted structures.** The challenge is open until 16 December 2026; the poses are not
  published while it runs.
- **Challenge inputs.** The 400 SMILES and the NS2B-NS3 sequence belong to the organisers and
  are available from
  [their dataset](https://huggingface.co/datasets/openadmet/openbind-blind-challenge-1):
  `hf download openadmet/openbind-blind-challenge-1 --repo-type dataset --local-dir data/raw`
- **Third-party code and documentation** (Protenix, DiffDock, OpenFold3, the organisers'
  tutorial repository). Install from upstream.
- Intermediate prediction output, which runs to a few GB.

## Reproducing

Scripts expect the challenge CSV at `data/raw/TEST_BLINDED_400.csv` and Protenix output under
`work/pred_400/<compound>/seed_<n>/predictions/`. Core dependencies: `protenix==2.0.0`,
`rdkit`, `posebusters==0.6.5`, `gemmi`, `openstructure==2.12.0` for local scoring.

Two paths are configurable by environment variable rather than hard-coded:
`CHALLENGE_SMILES_CSV` (default `data/raw/TEST_BLINDED_400.csv`) and `PBCHECK_DIR`, which
should point at the directory containing the organisers' `structure_validation.py`.

```bash
python scripts/select_poses.py work/pred_400 work/sel_400 --smiles-csv data/raw/TEST_BLINDED_400.csv
python scripts/add_ligand_conect.py in_dir out_dir data/raw/TEST_BLINDED_400.csv
python scripts/verify_submission.py submission.zip data/raw/TEST_BLINDED_400.csv
```

The measurement harness needs OpenStructure on the path and the leave-one-out poses under
`work/sel_e1c/` with references under `work/e1d/ref/`:

```bash
python scripts/tier1a_loo_baseline.py --nproc 8      # must reproduce 84/114 before anything else
python scripts/tier1b_refine_protenix.py --nproc 8
```

Protenix 2.0.0 gotchas that cost us time: the subcommand is `pred` not `predict`, the depth flag
is `--sample`, and `-n/--model_name` must be given explicitly or the default silently resolves to
a different checkpoint.

## License

Code under [MIT](LICENSE). Documentation and the method report under CC-BY-4.0.
