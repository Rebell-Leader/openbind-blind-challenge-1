# E1d - protein-field restrained minimisation of template-transferred poses

Run 2026-11-17 on the exact 114 leave-one-out (target, template) pairs of work/e1c_headtohead.csv,
same scorer, same references.

## Method
Protein heavy atoms within 6 A of a ligand heavy atom enter the MMFF as FIXED extra points;
flat-bottom distance restraints push any too-close pair out to 0.80 x (sum of vdW radii); MCS core
atoms held to 0.30 A of slack. This is the step E1b identified as missing ("needs a restrained
minimisation IN THE PROTEIN FIELD") and never built.

## Result

| method | hits / 114 | rate |
|---|---|---|
| template transfer, plain | 44 | 38.6% |
| transfer + protein-field minimisation | 48 | 42.1% |
| Protenix, same targets | 84 | 73.7% |

- vs plain transfer: fixes 5, breaks 1, net +4, exact McNemar p = 0.2188
- vs Protenix: fixes 4, breaks 40, net -36, exact McNemar p < 0.0001
- median heavy-atom displacement 0.185 A (Golden_Eagle report: 0.32 A)

The minimisation works and reproduces the published direction (+4.9 points there, +3.5 here, both
individually non-significant). It does not change the verdict.

## Why the line is closed

Targets where transfer+minimisation succeeds AND Protenix fails: **4** (7H29_Z2F, 7HOJ_A1BG6,
7HPF_A1BG9, 7I1Y_A1BXP) - against the ceiling of 5 projected from raw placements in
data/derived/e1d_coverage_strat.csv, so that projection was accurate.

17 PoseBusters failures remain. **5 of them are geometrically correct** and would clear both accuracy
gates if the PoseBusters failure were repaired at no cost to the pose (7HOY_A1BGJ 0.834 A / 0.917,
7I1S_A1BXL 0.931 / 0.861, 7I21_A1BXS 0.926 / 0.911, 7I9O_A1B9O 1.411 / 0.826, 7IA4_A1B8H 1.288 /
0.835; re-scored ungated in data/derived/e1d_pbfail_raw_rescore.csv). The remaining 12 are 1.59 A or
worse: 7 lie between 1.59 and 4 A, and 5 exceed 4 A (6L4Z_E5X 43.03, 7H1I_VWJ 13.96, 7HP9_A1BGP
8.32, 7HOK_O2J 6.26, 7H2O_UWD 4.64).

So the honest ceiling for this line is **53/114 = 46.5%**, not the 43.9% stated in the first version
of this report - still **31 compounds behind Protenix**. Of those 5 recoverable poses Protenix
already succeeds on 4, so an idealised free PoseBusters repair would lift "wins where Protenix
fails" only from 4 to 5.

CORRECTION (2026-11-17, after review): the first version of this report claimed none of the 17 PB
failures placed under 1.5 A, and put the ceiling at 50/114. Both were wrong. The test used the
SCORED BiSyRMSD column, which score_local.py forces to 20.0 whenever PoseBusters fails, so the
comparison `BiSyRMSD < 1.5` was vacuous for exactly the rows being asked about; and 50 was the count
of rows with scored BiSyRMSD < 1.5 (which by construction excludes every PB failure), 2 of which
fail lDDT-PLI - so it was neither the current 48 nor any real ceiling. The corrected figures above
come from re-scoring the 17 minimised poses with the OpenStructure scorers and no PoseBusters gate.
A second review pass also corrected the count of remaining failures beyond 4 A from 3 to 5. The
direction of the conclusion is unchanged.

Combined with the coverage stratification (Protenix wins in every MCS-coverage band, including
>=0.8 where it is 80.2% against transfer's 51.9%), the template-transfer line is closed by
measurement, not by argument.
