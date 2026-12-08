# OpenBind Blind Challenge 1 — terms, as enforced

Sources: the challenge Space source (`refs/challenge_portal/space_config.py`, `space_submission.py`,
downloaded 2026-11-02 from `openadmet/openbind-blind-challenge-1`, Space last modified 2026-10-27),
the openbind.uk announcement (`refs/challenge_portal/openbind_news_2026.txt`, published 2026-10-14),
and the official tutorial repository (`refs/tutorial_repo`, OpenADMET/OpenBind-Challenge-1-Tutorial).
Where the web copy and the Space code differ, the Space code is what the backend actually enforces.

## The task

Predict the 3D protein-ligand complex for **400 compounds** against **Zika virus NS2B-NS3 protease**,
closed conformation, bicistronic co-expression construct, P4(3)22, one complex per asymmetric unit,
deposited as **PDB 29HN**. The dataset card additionally names **8PN6** as a representative apo
structure; the news page calls 29HN the representative apo structure. Both are public and both are
in the corpus analysed here — treat 29HN as the construct of record.

All 400 compounds were soaked into ZIKV NS2B-NS3 crystals and the structures determined by X-ray
crystallography at Diamond Light Source beamlines I03 and I04-1 (proposal lb42888), processed with
autoPanDDA and Pipedream, refined in XChemExplorer. The reference structures are withheld.

Compound provenance: EUbOpen DSiP extension and Enamine Essential Fragments libraries; ASAP Discovery
Consortium hit-to-lead follow-ups; OpenBind fragment analogues and follow-ups.

## Scoring — one gate, three conditions

A prediction counts as **successful** only if it satisfies **all three**:

| criterion | threshold |
|---|---|
| ligand BiSyRMSD (binding-site superposed, symmetry-corrected) | **< 1.5 Å** |
| lDDT-PLI (local protein-ligand interaction distances) | **> 0.8** |
| PoseBusters | **all checks pass** |

The challenge score is the **fraction of compounds successful**. Missing or unevaluable predictions
count as failures. Mean BiSyRMSD, mean lDDT-PLI and PoseBusters pass rate are reported alongside but
do **not** determine rank. Significance between methods is assessed by pairwise bootstrap.

The 1.5 Å cutoff is deliberately tighter than the customary 2 Å, justified by the organisers on the
grounds that 2 Å is a large displacement for a fragment.

## Leaderboards and what is scored on what

- **Live leaderboard**: ~half the compounds (200 in practice — every entry's `Successes` column is out of 200).
- **Interim leaderboard**: a one-off, scored on the **full 400**, released shortly after the interim deadline.
- **Final leaderboard**: the **full 400**, including the compounds held out of live scoring.

Consequence: live standings are a 200-compound estimate of a 400-compound result. A 1-compound
difference on the live board is 0.5 points and well inside sampling noise.

## Dates (all 23:59 UTC)

| date | event |
|---|---|
| 2026-09-30 | announced |
| 2026-10-14 | submissions open |
| **2026-11-11** | interim-leaderboard submission deadline |
| **2026-12-16** | submissions close |
| after 2026-12-16 | final leaderboard, webinars, wrap-up |

The Space is currently at `CURRENT_PHASE = 1` (live leaderboard only).

## Submission mechanics

- A single `.zip` containing **exactly 400 `.pdb` files**, named `{Molecule_Name}.pdb`
  (`blind_challenge_001.pdb` … `blind_challenge_400.pdb`).
- Each file is a full protein-ligand complex; the ligand residue must be named exactly **`LIG`**.
  Boltz-2 writes `LIG1` — rename before packaging.
- **Rate limit: one submission per 12 hours.** Between now and the 2026-12-16 close that is a hard
  ceiling of roughly 88 submissions, and about 18 before the interim deadline.
- **Only your latest valid submission counts.** A late regression overwrites a better earlier entry;
  there is no "best-of" protection.
- Validation script: `refs/tutorial_repo/validation/structure_validation.py` — run it before every upload.

## Rules

- **One account per team or lab.** Multiple accounts from people who cooperate on entries are not permitted.
- External data and pretrained models are **fully permitted**; use of proprietary training data must be
  declared with a checkbox and is displayed publicly on the leaderboard.
- Open-sourcing code is not required for ranking but is required for "novel ML recognition" and is
  shown as a leaderboard flag.
- **A methods report (or public repo link) is required to appear on the final leaderboard**, and it
  must be attached to the last submission before the deadline.
- Prior public ZIKV NS2B-NS3 structures may be used freely. The organisers state this explicitly:
  the challenge is a blind test on a target that already has public structural information.
