# Literature and public-data assessment

371 records screened (291 PubMed via E-utilities, 80 arXiv), 164 shortlisted.
Raw and screened tables: `data/derived/literature_all_screened.csv`, `literature_shortlist.csv`,
`literature_pubmed_raw.csv`, `literature_arxiv_raw.csv`.


## 1. The evaluation framework the challenge inherits

The organisers state they follow *Runs N' Poses* and prior OpenBind evaluations.

- **"Have protein-ligand cofolding methods moved beyond memorisation?"** — doi `10.1101/2025.02.03.636309`
  (also `10.21203/rs.3.rs-7311192/v1`). The source of the evaluation design: BiSyRMSD plus lDDT-PLI
  plus physical-validity gating, and the training-similarity stratification that shows co-folding
  accuracy falls as similarity to training data falls.
- **"Benchmarking Protein-Ligand Cofolding Models: Correct Ligand Placement Is Decoupled From Accurate
  Protein Structure"** — J. Chem. Inf. Model. 2026, doi `10.1021/acs.jcim.6c02169`. Directly relevant:
  a correct protein model does not imply a correct ligand placement. This is exactly the failure
  signature recorded in the notebook post-mortem (lDDT-LP ≈ 0.97 while the ligand sits in the wrong pocket).
- **PoseBusters** — arXiv `2308.05777`, "AI-based docking methods fail to generate physically valid
  poses or generalise to novel sequences". Defines the validity gate used verbatim here.
- **"From memorization to generalization: why physics will improve machine-learning-based prediction of
  protein complexes"** — Curr. Opin. Struct. Biol. 2026, doi `10.1016/j.sbi.2026.103288`.

## 2. The target: where ligands bind on ZIKV NS2B-NS3

The active site is not the only site, and this is the single most consequential fact for the challenge.

- **"Discovery and Optimization of IRBM-Z-2, an Allosteric Zika Virus NS2B-NS3 Protease Inhibitor
  Exhibiting In Vivo Efficacy"** — J. Med. Chem. 2026, doi `10.1021/acs.jmedchem.6c00476`.
- **"An inactive Zika NS2B-NS3pro protease construct for investigating allosteric inhibitors"** —
  J. Struct. Biol. 2026, doi `10.1016/j.jsb.2026.108314`.
- **"Inhibition of Zika Virus Protease by Modulating NS2B-NS3 Interactions"** — Biochemistry 2026,
  doi `10.1021/acs.biochem.5c00644`.
- Earlier allosteric-pocket characterisation: *Characterization of an Allosteric Pocket in Zika Virus
  NS2B-NS3 Protease*, J. Chem. Inf. Model. (DOI via Crossref `10.1021/acs.jcim.1c01326`).

A documented, druggable, non-active site exists on this protein and has been the subject of a
hit-to-lead campaign. Fragment soaks of the kind used to build this challenge set find such sites.

## 3. Method literature worth acting on

From the arXiv screen (`literature_arxiv_raw.csv`): a dense 2025–2026 body on co-folding efficiency and
sampling (Protenix-Mini and Protenix-Mini+, `2507.11839`, `2510.12842`; few-step cofolding flow maps,
`2606.08375`; Blitz diffusion acceleration, `2610.23703`), and on physical validity at inference time
(**"Inference-Time Projection for Physically Valid Biomolecular Diffusion Models"**, `2610.07037`;
MLIPDiff, `2610.33315`). The validity work is of limited value here — PoseBusters is already nearly
free for the field (17 of 26 live entries sit at 200/200).

There is comparatively little published on **pose selection among samples of a co-folding model**, which
is where this challenge is actually decided. The notebook post-mortem's finding that model confidence
(pLDDT, PAE, ranking_score) ranks at or below chance within a compound is consistent with that gap, and
is not contradicted by anything retrieved.

## 4. Public structural data — the real asset

This is more valuable than the papers. Rebuilt from RCSB on 2026-11-02 (`work/zika_pdb_entries.json`):

- **375** Zika-taxon entries carrying an NS3-protease-like chain; **281** with a drug-like ligand
  (≥8 heavy atoms, crystallisation additives removed); **265** unique chemical components.
- Of these, **199 entries / 204 ligand copies** superpose onto 29HN as the protease
  (`data/derived/public_ligand_sites.csv`). One further het residue (`CAF`, a modified cysteine) was removed as a polymer modification rather than a ligand. The rest are NS3 **helicase**, NS5 polymerase and
  methyltransferase — correctly excluded (verified: the 39 rejected PanDDA entries are the 5RH* helicase series).
- Composition: **135 PanDDA fragment-screening group-deposition entries** plus **43 inhibitor
  group-deposition entries** for the protease. 121 liganded entries were released in 2025 alone.
- **28 liganded protease entries were released after 2025-06-30**, the data cutoff shared by the
  co-folding checkpoints in use. 21 of their 28 components are fragments.

### Analogue coverage of the blinded set

ECFP4 nearest neighbour of each blinded compound against the 265 public components:

| threshold | compounds (of 400) |
|---|---|
| ≥0.3 | 362 |
| ≥0.5 | 245 |
| ≥0.6 | 133 |
| ≥0.7 | 40 |
| ≥0.8 | 5 |
| exact connectivity match | **0** |

Median 0.538. No blinded compound is already deposited — the blinding is clean.

Coverage is strongly size-dependent: for **fragments (≤17 heavy atoms) the median is 0.378 and only
16 of 73 reach 0.5**, against 82 of 107 for lead-like compounds. The compounds hardest to model are
the ones with no experimental template.

### Where ligands actually bind

> **Correction (2026-11-05).** These distances were originally measured against the catalytic Ser135 of the single chain used for superposition. 22 of the structures contain more than one protein copy, and 14 ligand copies that looked remote are in fact bound in a *second copy's* active site. All figures below use the distance to the **nearest** catalytic Ser135 in the file. BiSyRMSD superposes the binding site, so such a ligand is scored as an active-site binder — which is why the correction matters for strategy, not just bookkeeping.

Distance from ligand centroid to the catalytic Ser135 OG, after superposition onto 29HN:

- **88%** of public protease-ligand copies sit within 8 Å — the active site.
- **8%** (16 of 200) sit beyond 12 Å — genuine secondary sites.
- Split by size: **19% of fragments (≤17 heavy atoms) bind beyond 12 Å (16 of 84), against 0% of larger ligands (0 of 116).**

The blinded set contains **73 fragments**. If they behave like the public ones, of order **14 compounds**
(~3.5% of the set, ~7 live-leaderboard successes) sit at genuine secondary sites. Larger compounds are
not at risk at all — every one of the 116 public non-fragment ligands binds the active site.
