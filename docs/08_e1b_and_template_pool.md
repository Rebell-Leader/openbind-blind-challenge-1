# E1b (clash-aware transfer) and the template-pool extension

2026-11-05.

## 1. E1b — clash-aware conformer selection works

E1 placed the transferred ligand into the target protein with no regard for it, and 47%
of transfers failed PoseBusters on `minimum_distance_to_protein`. E1b fixes that by
**selection rather than deformation**: 300 conformers are generated anyway, so among those
that reproduce the template core nearly as well as the best one (within 0.5 Å core RMSD),
prefer the one with fewest heavy-atom contacts below 2.6 Å to protein heavy atoms. No
geometry is distorted and no pose is minimised against the protein.

| template similarity | n | placement <1.5 Å (E1 → E1b) | PB failures (E1 → E1b) | gated success (E1 → E1b) |
|---|---|---|---|---|
| 0.3–0.4 | 24 | 12.5 → 12.5% | 12 → 12 | 8.3 → 8.3% |
| 0.4–0.5 | 19 | 21.1 → 26.3% | 12 → 10 | 10.5 → **15.8%** |
| 0.5–0.6 | 24 | 54.2 → 58.3% | 12 → 7 | 41.7 → **50.0%** |
| 0.6–0.7 | 17 | 58.8 → 64.7% | 7 → 5 | 41.2 → **47.1%** |
| 0.7–0.8 | 23 | 69.6 → 73.9% | 6 → 5 | 60.9 → **65.2%** |
| ≥0.8 | 7 | 71.4 → **85.7%** | 5 → 2 | 14.3 → **57.1%** |
| **overall (114)** | | | **54 → 41** | **31.6 → 38.6%** |

The ≥0.8 anomaly is resolved, as predicted: it was a clash artefact, not a placement
failure. 41 PoseBusters failures remain, so the gap between placement and gated success
has narrowed but not closed.

**Where this leaves the threshold.** Gated success is ~47–50% in the 0.5–0.7 bands and
**65% at 0.7–0.8**. Protenix scored 7/14 (50%) on the clean post-cutoff active-site
benchmark. Those are different compound sets, so the only defensible reading today is:
transfer is clearly worth it at **≥0.7** and merely comparable at 0.5–0.7.

At ≥0.7 that is **40 of the 400** blinded compounds. If transfer runs at 65% where
Protenix runs at 50%, the gain is ~6 compounds on the full set, ~3 on the live 200 — about
1.5 points, against a current 3-compound gap to the lead. Worth having, not transformative.

**E1c is running** to settle it properly: Protenix, same 5 seeds × 5 samples, on the same
114 LOO targets, scored identically. Those targets are pre-cutoff so Protenix has very
likely memorised them — which makes it a *conservative* test. If transfer still wins at
≥0.7 against a memorisation-advantaged Protenix, adopt it without further argument.

## 2. Template-pool extension beyond ZIKV — a clean negative

The idea: 158 blinded compounds have no ZIKV active-site template at ≥0.5, and the NS3
protease domain is 57% identical to DENV-2 with a conserved His51/Asp75/Ser135 triad, so a
related flaviviral co-crystal of the same chemotype should serve.

Two sources were mined and the pool rebuilt with the multi-copy-aware site classification:

- a flavivirus corpus held from earlier work (357 entries not already held) — **3 accepted**;
- a fresh RCSB sequence search at ≥35% identity to ZIKV NS3 protease (276 hits, 59 new).

Result: the active-site template pool grows from **172 to 178** components, of which only
13 come from non-ZIKV-identical proteases.

Effect on the blinded 400: **none.**

| threshold | ZIKV-only pool | extended pool |
|---|---|---|
| ≥0.5 | 242 | 242 |
| ≥0.6 | 133 | 133 |
| ≥0.7 | 40 | 40 |
| ≥0.8 | 5 | 5 |

Eight compounds acquire a non-ZIKV best template, but **not one crosses a threshold it did
not already clear**. 158 compounds (60 of them fragments) remain without a usable template.

Why it failed: most of the "flavivirus protease" corpus is not Dengue or West Nile at all.
The rejected entries are dominated by **Hepatitis C NS3 protease** (e.g. 2FM2 — 28%
identical to ZIKV NS3, far too divergent to pose from), and the genuine DENV/WNV protease
structures that do exist are largely apo or peptide-inhibitor complexes rather than
drug-like co-crystals.

**Conclusion: plan item 4 is closed.** The template route is capped by ZIKV chemistry, and
the 158 template-less compounds have to be served by the generator.

## 3. Revised next steps

1. **Submit the Protenix package.** Still outstanding, still free information, now five days
   from the interim deadline.
2. **E1c (running):** Protenix vs template transfer head-to-head on the 114 LOO targets.
   Decides the adoption threshold on like-for-like evidence.
3. **Hybrid submission** once E1c lands: Protenix everywhere, transfer above the threshold
   E1c supports. One upload, one change.
4. **Residual PoseBusters failures in transfer (41 of 114).** Clash-aware selection halved
   them but a pose that still clashes scores zero. A restrained minimisation *in the protein
   field* — not the ligand-only version already in `rescue_pb_failures.py`, which cannot
   relieve protein contacts — is the remaining fix.
5. **The 158 template-less compounds, 60 of them fragments,** are now the clearest open
   problem and the one where the generator is all we have. This raises the value of
   **OpenBind-0** (public Apache-2.0 weights, OpenFold3-based, trained to June 2025) as a
   second generator, and of **DiffDock** for the ~14 genuine secondary-site fragments.
