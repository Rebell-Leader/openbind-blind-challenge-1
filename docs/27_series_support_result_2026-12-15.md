# Fragment selection by public-series support — result | 15 December 2026

**Retain Package E.** The pre-registered rule in [docs/26](26_series_protocol_2026-12-15.md) produced
**zero fixes, one loss and three neutral switches** on the 114-target development panel. It fails its
own exit condition — no new wins, no net gain, no positive lower bound — on the first and most
promising of the three research priorities in the [strategy audit](25_strategy_audit_2026-12-14.md).

Nothing was submitted, published or changed externally. The live entry is unchanged.

## Standing, verified live

Read from the challenge Space at 2026-12-15 00:00 UTC: `avaliev`, **rank 25, 70.5%**, submitted
2026-12-14 22:23 UTC, report link present, Open Code = Yes. Package E is intact.

The leader is unchanged at 83.0%. The field moved overnight: `DaBa` 81.0, `emsciage` 81.0,
`zap!` 77.0 and `Cheminfo` 77.0 all carry 2026-12-14 timestamps, and `zhangzhan394340606`
resubmitted at 22:52 UTC without changing its 77.5%.

Note for doc 25: the Space served **two** leaderboard tables in the DOM at that moment. The stale
one showed `zhangzhan394340606` at 79.5% with Open Code = Yes; the live one, carrying the later
submission timestamp, shows 77.5% with Open Code = No. Read the table with the newer timestamp.

## Two corrections to the audit's premises

**1. The report is already published.** Doc 25 lists "bring the existing report URL up to date" as
the immediate priority and states that GitHub still served the 2026-12-08 version. It does not.
`main` is at `9d92ed7`, the working tree is clean, local and remote agree, and the file served at
[raw.githubusercontent.com](https://raw.githubusercontent.com/Rebell-Leader/openbind-blind-challenge-1/main/METHODS_REPORT.md)
is byte-identical to the local `public_repo/METHODS_REPORT.md`, version 2026-12-14. The four-commit
gap was closed before this session. No action is outstanding.

**2. The `obscore` environment does not exist on this machine.** Neither `obscore` nor `boltz2` is
present; the only conda environments are `base` and `public-omegamp`, and no Python on the machine
can import `ost`, `rdkit` or `posebusters`. Every command in the audit's Reproduction block fails as
written. OpenStructure is not on conda-forge, so OST 2.12 cannot be restored without the upstream
container.

What was rebuilt instead: a conda environment `obchem` (RDKit 2026.09.3, PoseBusters 0.6.5,
gemmi 0.7.5, Biopython 1.88). That covers validity, chemistry and superposition but **not** the
geometry metrics. BiSyRMSD and lDDT-PLI in this document are therefore **read from the archived
per-sample scores**, not recomputed. No new OST measurement was made.

### The instrument still reads true

Before reusing those archives, the locally recomputable half of the success definition was checked
against the 2026-12-14 labels for all 114 shipped poses ([`check_instrument_rdkit.py`](../scripts/check_instrument_rdkit.py)):

| | recomputed | archived |
|---|---:|---:|
| PoseBusters passes | 108 | 108 |
| PoseBusters + CIP clean | 102 | 102 |

Every per-target `pb` and `stereo_issue` label reproduces exactly. The minor RDKit version
difference (2026.09.3 against 2026.09.1) changes nothing here.

The join to the archived geometry was checked separately: for **108 of 114** targets an archived
sample reproduces the shipped pose's BiSyRMSD to within 0.05 Å. The six that do not are exactly the
six whose incumbent fails PoseBusters, whose shipped poses came from the repair path rather than
from the sample pool. The rule left all six alone, so no decision rests on an unmatched join.

## The rule abstains exactly where the opportunity is

Under the frozen analogue definition — three most similar public ligands, Tanimoto ≥ 0.30, released
by 2025-06-30, excluding the target's own PDB, its connectivity and its Murcko scaffold, de-duplicated
by connectivity, two analogues minimum:

| group | targets | with ≥2 analogues |
|---|---:|---:|
| Fragments, ≤17 heavy atoms | 30 | **8** |
| Larger, ≥18 heavy atoms | 84 | 80 |

The evidence is plentiful for the compounds that are already solved and scarce for the ones that are
not. The cause is structural, not accidental: the scaffold exclusion removes precisely the nearest
neighbours of a fragment, because similar fragments usually *are* the same scaffold.

It gets narrower. Of the **10 recoverable misses** identified in doc 25 — cases where at least one
archived sample passes every check — only four have two or more analogues, and one of those
(`7I9M_A1B86`, 30 heavy atoms) is not a fragment. The arm's arithmetic ceiling on this panel was
**three fixes**, against the ≥13 per 101 that doc 25 computes as first-place pace.

## Result

Four targets cleared the +0.20 support-gain threshold. All four switches are below.

| target | heavy atoms | support | moved | BiSyRMSD | lDDT-PLI | outcome |
|---|---:|---|---:|---|---|---|
| `7H1J_JOV` | 15 | 0.00 → **1.00** | 6.08 Å | 1.29 → **6.25** | 0.89 → 0.46 | **loss** |
| `7H1P_US7` | 16 | 0.00 → 0.50 | 0.33 Å | 1.38 → 1.49 | 0.86 → 0.85 | neutral |
| `7H23_WKY` | 11 | 0.33 → 0.67 | 0.39 Å | 1.02 → 1.31 | 0.87 → 0.82 | neutral |
| `7H2N_A1AJ9` | 14 | 0.00 → 0.33 | 0.88 Å | 2.36 → 2.42 | 0.67 → 0.68 | neutral |

| | |
|---|---|
| Cohort | 114 |
| Incumbent | **80**/114 |
| After the rule | **79**/114 |
| Fixes / losses / neutral switches | **0 / 1 / 3** |
| Fragment subset | 11/30 → 10/30 |
| Exact McNemar | p = 1.0000 |
| Net change, scaffold-group bootstrap | **−0.88 pp, 95% [−2.83, 0.00]**, 10,000 resamples, seed 20261215 |

`7H1J_JOV` is the sharpest reading available. The incumbent was **correct** at 1.29 Å and scored
support 0.00. The rule found an alternative with **perfect** support, 1.00, six ångström away, and
that alternative is 6.25 Å wrong. Here the signal is not weak, it is pointing the wrong way.

The direction is the same in every case: all four switches moved to a worse BiSyRMSD, three of them
too slightly to cross the threshold. Four decisions cannot carry a p-value, but there is no case in
this panel where series support preferred the better pose.

`7H2N_A1AJ9` was one of the ten recoverable misses — the rule did reach it, and chose a different
wrong pose.

## What this settles, and what it does not

It settles the operationalisation. Centroid proximity to public analogues, as doc 26 defines it, does
not identify correct minority fragment predictions, and the coverage ceiling means that even a rule
that worked could not have closed a 26-success gap.

It does not settle the underlying idea. The test is thin — four decisions on eight eligible
fragments — and the exclusions that make it honest are also what starve it. A sharper version would
compare the *interaction pattern* rather than the ligand centroid, and would need analogues that the
scaffold filter currently discards for a reason that protects against leakage rather than against
error. That is post-deadline work with a fresh panel, not a change to this submission.

Priorities 2 and 3 of the audit are untouched by this result. Priority 2 (unique coverage from a
second family) already measured at one genuinely new case; priority 3 (larger compounds) had one
recoverable miss in 75.

## Reproduction

```bash
conda activate obchem   # RDKit 2026.09.3, PoseBusters 0.6.5, gemmi, Biopython. No OST.
python scripts/check_instrument_rdkit.py 10
python scripts/series_support_experiment.py --phase prep --nproc 20
python scripts/series_support_experiment.py --phase score
```

`prep` writes [`series26_candidates_2026-12-15.csv`](../data/derived/series26_candidates_2026-12-15.csv)
and the frozen [`series26_choices_2026-12-15.csv`](../data/derived/series26_choices_2026-12-15.csv)
without reading any reference structure or scorer output. `score` writes
[`series26_outcomes_2026-12-15.csv`](../data/derived/series26_outcomes_2026-12-15.csv) and refuses to
run if the success definition fails to reproduce the archive's own label on all 114 incumbents.

Two defects were found and fixed in the harness during the run, both before any result was read:
the tie-break displacement was computed against unconverted CIF paths and always returned infinity,
and the success test compared a CSV-loaded `pb` string to an integer, which scored every switch as a
failure. The guard in `score` exists so the second class of error cannot recur silently.
