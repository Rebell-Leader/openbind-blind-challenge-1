# Improvement plan — resources, levers, and what to test

Written 2026-11-05. Interim deadline 2026-11-11, final close 2026-12-16.

## 0. Correction to the record

Earlier documents in this folder treated the leaderboard entry **`Scigantic`** as ours. It is not.
The inference came from the mounted tutorial's `SCIGANTIC_MOUNT_PATH` and the `scigantic.com` report
link on that leaderboard row; Scigantic is the platform vendor hosting the tutorial, and the
"what actually placed 2nd" section in `getting-started.ipynb` is **their** write-up — third-party
prior art, not our results.

Consequence: **we have no standing entry**, so the "do not regress" argument that gated the upload
does not apply. Everything in `04_strategy.md` about protecting a 74.0% entry should be read as
applying to a hypothetical future entry of ours, not a current one.

## 1. Submit now — the first submission is free information

- `work/_pkgtest_submission.zip` is the organisers' bundled Boltz-2 example. That is the
  `baseline-boltz2` row on the live board at **30.5%**. Submitting it reproduces a published
  baseline and tells us nothing.
- `work/submission_protenix25_2026-11-05.zip` is ours: Protenix `protenix_base_20250630_v1.0.0`,
  5 seeds × 5 samples, medoid over PoseBusters-passing samples, 397/400 PoseBusters clean,
  VALID under the organisers' validator.

With nothing to lose, submit ours. It converts an unknown into a 200-compound measurement, which is
the single most informative thing available and is the input every experiment below needs.

**Expected range is genuinely uncertain.** Our 28-compound benchmark scored 25%, but that set is
deliberately fragment- and secondary-site-heavy. The blinded 400 is 82% non-fragment, and public
non-fragment ligands bind the active site 116 times out of 116. The same generator and selection
recipe is what Scigantic's write-up credits for ~74%. Treat anything in the 60–75% band as
consistent with expectation and let the board settle it.

## 2. Where the points actually are — a re-sizing

The leader is at 151/200, so **49 compounds fail**. Of the live half, roughly 36 are fragments and
about 19% of public fragments bind a genuine secondary site → **~7** secondary-site failures.

**So ~42 of the leader's 49 failures are active-site misses, and ~7 are wrong-pocket.**
Active-site geometry at the strict 1.5 Å gate is worth about six times the secondary-site problem.

My earlier framing over-weighted the secondary-site finding. It is real, it is the cleanest
*structural* limitation, and it caps the ceiling — but it is not where most of the points are.
Our own benchmark says the same thing from the other side: active-site success was 7/14 (50%) on
hard post-cutoff fragments, i.e. there is a great deal of room *inside* the active site.

## 3. Resource assessment

### Models and tools actually available
| resource | status | relevance |
|---|---|---|
| **Protenix** 2.0.0 (`protenix_base_20250630_v1.0.0`) | installed, working, ~7 h per 400×25 | current generator |
| **DiffDock-L** (`diffdock` skill) | available | **blind** docking — samples the whole protein, the one tool that can propose a secondary-site pose |
| **Boltz-2** (`boltz` skill, installed in env `boltz2`) | available | second generator; organisers' 1-sample baseline was 30.5% |
| **OpenFold3** (`openfold3` skill) | available | open-weights AF3 reproduction; AF3 baseline 52.5% |
| **NVIDIA BioNeMo NIM** | connected, Local mode, RTX 4080 12 GB | can stand up local model containers via `managed-model-endpoints` |
| `rfd4-proteina-service` | registered, stopped | protein backbone generation — **not** applicable to ligand posing |

### Public data
| source | status | verdict |
|---|---|---|
| **RCSB/PDB** | mined: 375 ZIKV entries, 281 liganded, 265 components, 199 protease structures site-mapped | the primary asset; re-poll for new depositions weekly |
| **PDBe API** | reachable | useful for validation/metadata |
| `matteoferla/Zika-NS2B-NS3-elaborations` | fetched: 3,693 molecules, all with 3D coordinates, in `refs/ferla_elaborations/` | **low value** — 0 exact matches, only 28 of 400 at Tanimoto ≥0.5, 4 at ≥0.6, and they are computational poses, weaker than the crystal templates we already hold |
| `asapdiscovery/ASAP_data` | checked | empty (README only) |
| ASAP Zika hit-to-lead preprint | cited by the organisers themselves | legitimate and expected prior art; worth reading for site/SAR context |
| ChEMBL / BindingDB / PubChem | available | affinity data, not poses — not a lever here |
| **Fragalysis**, **diamond.ac.uk** | blocked; **deliberately not requested** | the challenge's own 400 structures were collected at Diamond under proposal lb42888 and processed in XChemExplorer. That portal is where the withheld answers would live. Mining it risks answer leakage rather than prior art, and the PDB already supplies 135 PanDDA entries for the same crystal system. Revisit only on an explicit decision. |
| PLINDER | blocked | general-purpose benchmark; little value for this single target |

### Leakage guard (apply to every new source)
Compare InChIKey first blocks against the 400 before using anything. Done so far:
**PDB 265 components → 0 matches. Ferla elaborations 3,693 molecules → 0 matches.** Both clean.

## 4. Ranked experiments

### E1 — Template-restrained pose transfer *(the main lever)*
242 of 400 blinded compounds have a **public active-site crystal ligand** at Tanimoto ≥0.5
(229 of 327 non-fragments; 133 at ≥0.6; 40 at ≥0.7) — `data/derived/active_site_templates_400.csv`.
For these an experimentally determined binding mode of a close relative exists. Constrained
placement onto that scaffold has a different error distribution from free co-folding, and at a
1.5 Å gate that difference is the whole game.

**How to test it honestly:** leave-one-out over the public active-site ligands themselves.
**96 of 172** have another public active-site ligand at ≥0.5, so we can transfer a pose and measure
the real BiSyRMSD against the real answer, n=96. Template transfer is not a learned model, so
training-set contamination does not apply — unlike co-folding, this evaluation is clean on
pre-cutoff structures too.

Decision rule: adopt template transfer **per compound**, only in the similarity band where LOO shows
it beats Protenix at the 1.5 Å gate. Expect a crossover — transfer should win at high similarity and
lose at low.

### E2 — Secondary-site proposal for fragments
73 fragments, ~14 expected at genuine secondary sites, 0 of which the current pipeline can reach
(measured: 14 of 10,000 samples beyond 12 Å, none from a fragment). Use **DiffDock-L** blind docking,
which samples the whole protein rather than conditioning on the active site, and a rule for when to
prefer its pose over Protenix's.

**Test set already exists:** the 11 genuine secondary-site references in the benchmark, where
Protenix scores 0/11. Any method that scores >0 there is a strict improvement. Guard: the rule must
not degrade the 14 active-site benchmark compounds where Protenix already gets 7.

### E3 — Second generator for active-site diversity *(only if E1 underdelivers)*
OpenFold3 or Boltz-2 at depth, as an alternative generator for compounds where Protenix's ensemble is
diffuse. Note the prior art's negative result: cross-model *agreement* as a selector was inverted
(rho −0.293). Using a second model as a generator is a different proposition and is untested.

### E4 — Sampling depth
More seeds for compounds whose 25-sample ensemble is multi-modal or wide. Cheapest of the four;
likely the smallest effect.

### Explicitly not worth doing
PoseBusters work (397/400 already clean, and 17+ of 27 entries sit at 200/200), lDDT-PLI work
(it passes on exactly the compounds BiSyRMSD passes), blanket geometry repair (measured to cost
~0.96 Å), and smarter selection over the existing Protenix samples (the needed mode is absent from
the ensemble, not out-voted).

## 5. Measurement discipline

- Two local test sets: the 28-compound post-cutoff benchmark (hard, secondary-site-enriched) and the
  new 96-compound LOO active-site set for E1. Report which set any number came from — they measure
  different regimes and the 28-set is not a 400-compound estimate.
- Submission budget: one upload per 12 h → about **12 before the 11 Nov interim deadline** and
  **~80 before the 16 Dec close**. Change one thing per upload so the board attributes cleanly.
- The last submission before each deadline is the one that counts, and it must carry the methods
  report link to appear on the final leaderboard.

## 6. Immediate sequence

1. Upload `work/submission_protenix25_2026-11-05.zip`; record the live score.
2. Run the E1 leave-one-out study (CPU only, no GPU contention with any generation).
3. If E1 shows a crossover, rebuild the 242 eligible compounds with template restraints and submit.
4. In parallel on GPU, run E2 on the 11 secondary-site references.
