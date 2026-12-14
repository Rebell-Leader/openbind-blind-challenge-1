# Verification of the stereo resubmission and the geometry failures — 2026-12-09

Checked against the workdir backup copied from the GPU workstation, the submission bot's log,
and the live leaderboard read today. Supersedes the open questions left in docs/16 §12 and
docs/18.

## 1. Where we stand on the board

Read from the live leaderboard, 2026-12-09.

| | 2026-12-08 (Blind_Protein_Master) | today (avaliev) |
|---|---|---|
| Rank | 40 | 39 |
| Success rate | 61.5% | 63.0% |
| Successes | 123 | 126 |
| PoseBusters successes | 178 | 181 |
| lDDT-PLI successes | 136 | 139 |
| BiSyRMSD successes | 123 | 126 |
| Submitted | 2026-11-05 11:07 UTC | 2026-12-08 16:06 UTC |
| Model report link | Not submitted | **link** |

`Blind_Protein_Master` no longer returns a row; `avaliev` carries the entry. Leader today is
stardust at 81.0%. The field moved up: the same 61.5% that was rank 40 yesterday would sit
lower today.

Two consequences. The report-link admin risk recorded in docs/16 §6 is **closed** — our row
carries a link. And the standing entry is no longer the 2026-11-05 package: it is the
stereo-corrected one.

## 2. The package on the board is the stereo package

| file / event | time |
|---|---|
| `submission_protenix25_conect_2026-12-08.zip` built | 2026-12-08 14:03 UTC |
| `work/sel_stereo/blind_challenge_337.pdb` written | 2026-12-08 14:14 UTC |
| `submission_protenix25_stereo_2026-12-08.zip` built | 2026-12-08 14:16 UTC |
| submission recorded on the leaderboard | 2026-12-08 16:06 UTC |

So the bot log describes the stereo package, not the 2026-11-05 one. That settles which
artefact the 29 reported failures belong to.

## 3. Our stereo check and theirs agree exactly, where the centre is well formed

The audit was rebuilt with two corrections (§7). On the submitted package it flags 29
compounds; the bot flags 29; 27 are the same compounds. Splitting by how well formed the
centre is makes the residual disagreement disappear:

| centre quality | compounds | agreed failures | bot only | ours only |
|---|---|---|---|---|
| proper sp3, \|chiral volume\| > 2 | 68 | 21 | 0 | 0 |
| near-planar, \|chiral volume\| < 0.25 | 16 | 5 | 2 | 2 |

**On every compound whose stereocentre is actually tetrahedral, the two checks agree without
exception.** All five disagreements (158, 337, 368, 381, 383) sit on degenerate centres, where
a CIP code is not determined by the geometry and either answer is defensible.

The geometry is sharply bimodal, as before: 68 compounds at \|volume\| > 2, 16 below 0.25,
nothing in between. Protenix either builds a proper tetrahedron or collapses it flat.

## 4. 337 did not fail to take — it was never a fix

| | old package | stereo package |
|---|---|---|
| \|chiral volume\| at the centre | 0.027 | 0.131 |
| band | flat | flat |
| our verdict | inverted | correct |
| bot | fail | fail |

The replacement reached the zip and the swap was conservative, but it exchanged one degenerate
centre for another. Re-selection can only choose among samples Protenix produced, and on this
compound every stereo-correct sample is also planar. Nothing about the packaging or the
selection rule is broken; the operation simply cannot fix this class of defect.

## 5. What the 14 replacements actually bought

| | compounds |
|---|---|
| already stereo-correct before the swap (225, 241) | 2 |
| inverted → correct | 12 |
| …of those, with a well-formed centre afterwards | **10** |
| …of those, still at a degenerate centre (183, 337) | 2 |

The 10 are real: 019, 110, 132, 134, 186, 189, 211, 302, 385, 388. Swaps were conservative —
median ligand centroid shift 0.150 Å after protein superposition, one exception at 5.58 Å (019),
which scored zero before. This reproduces docs/16's figure exactly. The 12–23 Å raw coordinate
shifts are Protenix's own output frame, not a displacement: protein and ligand move together and
ligand–protein contact is preserved (2.4–3.0 Å minimum distance in every case).

Board movement is consistent: +3 successes, +3 PoseBusters successes, +1.5 points.

## 6. Latent risk: nine compounds pass on a coin flip

Of the 16 near-planar compounds, 7 fail with the bot and 9 pass: 183, 210, 225, 251, 267, 269,
340, 368, 383. The two groups are geometrically indistinguishable, so those 9 passes are not
earned and can flip on any rescore. 183 and 225 are there because we put them there in the
re-selection.

Total exposure is therefore **29 failing now + 9 at risk = 38 compounds**, not 29.

## 7. Two bugs in `scripts/stereo_audit.py`

Both are in the repo copy and should be fixed before it is used again.

1. **Index assumption.** `verdict()` compares stereocentre indices from the reference SMILES
   directly against indices from the pose. `AssignBondOrdersFromTemplate` returns the target
   molecule in the target's own atom order, so this is only correct when the two happen to
   coincide. The rebuilt check maps indices through an explicit substructure match.
2. **Double-bond stereo.** The script never examines it — a compound whose only stereo is a
   double bond returns `no_stereo` and is skipped. That is how 381 was missed. Comparing the
   RDKit enums directly does not work either: SMILES parsing yields `STEREOE/Z` while
   `AssignStereochemistryFrom3D` yields `STEREOCIS/TRANS`, and `AddHs` can reassign which
   neighbours count as the stereo atoms, which flips the label. The reliable test is the
   geometric torsion. For 381 it is −32.5°, i.e. twisted well off planarity and nearer cis,
   where the SMILES specifies E. PoseBusters' own `double_bond_flatness` check passes it.

Adding explicit hydrogens with coordinates before assignment removes the "undetermined"
category entirely: it drops from 10 to 0. Those centres were never unassignable, only
unassignable without hydrogens.

## 8. Geometry failures reproduce exactly

PoseBusters 0.6.5 / RDKit 2026.9.3, `dock` config, SMILES as chemical reference, run on all 400
poses of the submitted package: **397/400 pass**.

| compound | failing check(s) |
|---|---|
| 025 | `non-aromatic_ring_non-flatness`, `minimum_distance_to_protein` |
| 111 | `non-aromatic_ring_non-flatness`, `minimum_distance_to_protein` |
| 161 | `minimum_distance_to_protein` |

Same three compounds the bot reports, same checks. Our local PoseBusters setup matches theirs
on everything other than stereochemistry. Bond orders are assignable from the challenge SMILES
for all 400.

025 is doubly affected: it is also stereo-broken and was deliberately left alone in the
re-selection because its only stereo-correct sample fails PoseBusters.

## 9. What this changes about the plan

Re-selection is exhausted. It fixed what it could — 10 compounds — and 337 shows its failure
mode: on a compound whose samples are all degenerate it produces a pose that looks correct to
RDKit and still scores zero.

The remaining 38 compounds need a centre built, not chosen. Chirality-constrained re-embedding
restrained to the existing pose addresses both defects with one operation: for an inversion it
flips the centre, for a flat centre it builds proper tetrahedral geometry, and in both cases the
binding mode is preserved. Applying it to the 9 latent compounds as well removes the degeneracy
rather than gambling on it.

Validate on the chiral subset of LOO-114 under stereo-checked scoring before it goes anywhere
near a submission.

**Ceiling, from the board's own numbers.** Among the 181 compounds not failing PoseBusters,
69.6% are successes. If all 19 PoseBusters failures in the scored half were repaired and
converted at that same rate, the result is 139/200 = 69.6%. That is an optimistic bound — the
affected compounds are the chiral, generally larger ones and will convert worse than average —
and it is 11 points short of today's leader.

## 10. Still open

- Three geometry failures go through the existing repair path; 025 needs the stereo fix first,
  or it scores zero regardless.
- The account consolidation is clean on the board (one row, report attached). The FAQ requires a
  single Hugging Face account per lab, and only `avaliev` now appears.
- No answer yet from the organisers on how an unassignable centre is treated. It matters less
  than it did: if we stop producing flat centres the question does not arise, and the 9 latent
  compounds are a reason to fix them whatever the answer.
