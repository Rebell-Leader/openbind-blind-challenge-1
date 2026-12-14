# Chirality-constrained re-embedding: three candidate packages — 2026-12-09

Prepared on CPU (RDKit + MMFF). No GPU, no Modal. Nothing submitted.

## The operation

For each defective compound: build the reference topology from the challenge SMILES, transplant
the submitted pose onto it, free only the atoms within 2 bonds of the bad centre, re-embed with
ETKDGv3 and `enforceChirality=True` over 96 seeds, then MMFF-minimise with tight position
restraints on every pinned heavy atom and fixed extra points for each protein heavy atom within
6 A. Keep the candidate with the lowest heavy-atom RMSD to the original pose that comes out both
correct and properly tetrahedral. Widen the free shell to 3 then 4 bonds only if that fails.

Separately, three compounds fail PoseBusters on `minimum_distance_to_protein`. Those get the same
protein field with every heavy atom free under a soft restraint, target separation ramped until
the clash clears, and the stereocentre re-checked afterwards so a clash fix cannot undo a
chirality fix.

Code: `scripts/stereofix.py`, `scripts/stereofix2.py`, `scripts/clashfix.py`.

## Results

38 compounds carried a wrong or degenerate centre. All 38 repaired, 381 included.

| defect | n | median displacement | max |
|---|---|---|---|
| genuine inversion | 21 | 0.366 A | 1.028 A |
| flattened centre | 16 | 0.371 A | 1.030 A |
| twisted double bond (381) | 1 | 1.307 A | — |

The displacement floor is structural, not a search failure: 96 seeds per compound changed almost
nothing against 24. Inverting a well-formed centre has to move substituents.

Declash, all three verified individually against PoseBusters:

| compound | min ligand-protein distance | displacement |
|---|---|---|
| 025 | 2.07 -> 2.66 A | 0.473 A |
| 111 | 2.00 -> 2.56 A | 0.435 A |
| 161 | 2.06 -> 2.51 A | 0.447 A |

111 and 161 carry no stereo defect. They have been failing this clash since the November package.

## The three packages

| | stereo defects | PoseBusters | validator | bond orders |
|---|---|---|---|---|
| submitted (live, 63.0%) | 38 | 397/400 | pass | 400/400 |
| **A conservative** | 9 | **400/400** | pass, 0 errors | 400/400 |
| **C recommended** | 5 | **400/400** | pass, 0 errors | 400/400 |
| **B complete** | 0 | **400/400** | pass, 0 errors | 400/400 |

- A: the 29 currently failing, plus the 3 declashed. Touches nothing that currently passes.
- C: A plus the four latent compounds under 0.25 A (368, 383, 251, 269).
- B: all 38 plus the 3 declashed.

md5: A `18c7c3c549225d0a0c80ffa89c18eee6`, C `e9c164dc83e2f2939774dbfb9d61e8f2`,
B `fa8285d014b51afb19cda0fffb695d98`. Each 400 PDBs, 12.9 MB.

## The latent nine, and what repairing each costs

All nine currently pass with the submission bot on a centre that is geometrically degenerate, so
those passes are not earned.

| compound | displacement | in C? | in B? |
|---|---|---|---|
| 368 | 0.100 A | yes | yes |
| 383 | 0.185 A | yes | yes |
| 251 | 0.220 A | yes | yes |
| 269 | 0.243 A | yes | yes |
| 210 | 0.354 A | no | yes |
| 225 | 0.444 A | no | yes |
| 340 | 0.464 A | no | yes |
| 183 | 0.593 A | no | yes |
| 267 | 0.810 A | no | yes |

The protein is untouched in every repair, so each figure is a hard upper bound on how far that
compound's BiSyRMSD can move.

## What is not verified

BiSyRMSD and lDDT-PLI cannot be computed here: `score_local.py` needs OpenStructure, which this
environment will not take. So these packages are verified on stereochemistry, PoseBusters, bond
orders and the official validator — not on whether a repaired compound then clears BiSyRMSD < 1.5
and lDDT-PLI > 0.8.

For the 29 that score a certain zero today that is a free bet. For the latent nine it is a real
trade, which is why they are split across the three packages rather than folded in.

The same applies to 111 and 161: they are certain zeros, so declashing them cannot lose anything,
but their underlying pose quality is unknown and the move is not a guaranteed gain.

## Submission discipline

One submission per 12 h, only the latest counts, close 2026-12-16 23:59 UTC. The live entry is
`avaliev` at 63.0%, rank 39, submitted 2026-12-08 16:06 UTC with a report link attached. Any
replacement must keep a report link attached.
