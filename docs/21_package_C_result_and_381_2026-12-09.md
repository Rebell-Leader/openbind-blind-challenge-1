# Package C result, the 381 error, and packages D/E — 2026-12-09

## 1. Package C landed

| | before (2026-12-08 16:06) | package C (2026-12-09 21:49) |
|---|---|---|
| Success rate | 63.0% | **70.0%** |
| Rank | 39 | **22** |
| Successes | 126 | 140 |
| PoseBusters successes | 181 | 199 |
| lDDT-PLI successes | 139 | 153 |
| BiSyRMSD successes | 126 | 140 |
| BiSyRMSD mean | — | 1.7603 |

Leader is stardust at 81.0%. The ceiling derived from the board's own numbers before
submitting was 69.6%; the result was 70.0%.

Bot feedback on package C: one compound zeroed, `blind_challenge_381: stereo_dbond`.

## 2. The 381 error was mine, and it made that compound worse

The repair set the C=C planar but on the wrong side: torsion -1.9 deg, i.e. cis, where the
SMILES specifies E. Before the repair the bond was twisted 32.5 deg off planar and RDKit would
not assign it at all; after it, RDKit assigns it cleanly as Z. The check went from
"unassignable" to "assigned, and wrong".

Cause: the acceptance test in `scripts/stereofix.py::defects` compared a torsion against a
hand-rolled trans/cis rule. Called through the module it returned clean on a bond it flags
correctly when the same logic runs inline. The repair was therefore verified against a checker
that shared a failure mode with it.

Fix: `scripts/stereocheck.py` replaces the heuristic. It asks RDKit to assign CIP labels from
the pose's own 3D coordinates and requires every label to match the reference built from the
challenge SMILES. It rejects the shipped 381 with `bond(18,19):E->Z` and accepts a clean
embedding of the same SMILES, so it is calibrated in both directions.

Blast radius: 381 only. It is the single compound of the 400 with defined double-bond
stereochemistry, and the tetrahedral path was unaffected — consistent with the bot accepting
all 37 other repairs.

Corrected 381: torsion -176.7 deg, CIP verified E, displacement 0.897 A, minimum
ligand-protein distance 2.82 A.

## 3. A correction about the latent compounds

The CIP checker is stricter than the one used before it. Of the five latent compounds left
untouched in package C:

| compound | \|chiral volume\| | CIP from 3D | repair cost |
|---|---|---|---|
| 183 | 0.1312 | correct label, degenerate | 0.593 A |
| 210 | 0.1311 | correct label, degenerate | 0.354 A |
| 225 | 0.1067 | correct label, degenerate | 0.444 A |
| 267 | 0.0579 | **R -> S** | 0.810 A |
| 340 | 0.0030 | **R -> S** | 0.464 A |

Earlier these nine were described as "passing on a coin flip", which implied the label was
right and only the geometry shaky. For 267 and 340 the label itself reads wrong.

The caveat that cuts the other way: at \|volume\| 0.003 to 0.13 the CIP call is numerically
arbitrary. These are undetermined rather than wrong, and RDKit happens to resolve two of them
against us. The organisers' scorer could land either way on any rescore. The bot reported only
381, so among the roughly 200 compounds actually scored nothing else failed; 267 and 340 may
not be in the scored half.

## 4. Packages

| | CIP defects | PoseBusters | validator |
|---|---|---|---|
| C (live, 70.0%) | 6 | 399/400 | pass |
| **D** = C + 381 corrected | 5 | **400/400** | pass, 0 errors |
| **E** = D + the five latent repaired | **0** | **400/400** | pass, 0 errors |

## 5. What is still not verified

BiSyRMSD and lDDT-PLI remain uncomputable locally: `score_local.py` needs OpenStructure, which
this environment will not take. Both packages are verified on stereochemistry (by CIP),
PoseBusters, bond orders and the official validator only.

For 381 that is a free bet — it scores zero as it stands. For the five latent compounds it is a
real trade: they may already be passing, and repairing moves 267 by 0.81 A and 183 by 0.59 A.

## 6. Submission discipline

One per 12 h, only the latest counts, close 2026-12-16 23:59 UTC. The live entry carries a
report link; any replacement must keep one attached.
