# Step 3 — DiffDock-L as a secondary-site rescuer (CLOSED, negative)

## Question
Protenix and OpenBind-0 both score **0/11** on the genuine secondary-site references.
Both are co-folding models trained on holo complexes, so they share a prior that puts
ligands in the orthosteric pocket. A *blind physical docker* has no such prior. Does
DiffDock-L find the secondary sites, without degrading the 14 active-site compounds
where Protenix scores 7?

## Setup
- 28-compound post-cutoff benchmark, corrected site labels (`active` 14, `peripheral` 3, `remote` 11).
- Receptor = the **Protenix-predicted protein with the ligand stripped**, so a DiffDock
  ligand is a drop-in replacement and the comparison isolates *placement* only. Receptors
  verified identical in size across all 28 (214 residues, 1626 atoms).
- 25 samples per complex (`samples_per_complex: 25`, `batch_size: 25`), DiffDock-L v1.1 weights.
- Scored with the same local scorer used for every other arm.

## Result

| | n | Protenix | DiffDock rank1 | DiffDock best-of-25 (oracle) |
|---|---|---|---|---|
| active | 14 | **7** | 0 | 2 |
| peripheral | 3 | 0 | 0 | 0 |
| remote (secondary site) | 11 | **0** | **0** | **0** |
| **total** | 28 | **7 (25.0%)** | **0 (0.0%)** | **2 (7.1%)** |

Union of Protenix OR DiffDock-rank1 = 7/28 — **DiffDock-only wins: 0**.

The decisive line is the oracle. Even allowing a perfect reranker to pick the best of
all 25 samples, DiffDock reaches 2/28, **below Protenix's 7/28**. There is no selection
rule over these samples that beats what we already ship, so the arm cannot help even in
principle. And on the 11 secondary-site compounds the oracle is still **0** — blind
docking does not recover that mode either.

## The informative part: sampling is fine, ranking is not
Measured in the shared receptor frame (DiffDock ligand centroid vs the Protenix ligand centroid):

- **27/28** complexes contain at least one DiffDock sample within **5 Å** of the Protenix pose.
- But DiffDock's own rank-1 pick sits a median **7.8 Å** away.
- The best sample is rank 1 in only **3/28** cases; its median position in the ranking is **8**.

So DiffDock's diffusion samples do cover the right region of the protein; its confidence
head mis-ranks them badly. This is a known failure mode of the confidence model on targets
unlike its training distribution — and it means the 0/28 is a *ranking* result, not evidence
that the sampler cannot reach the pocket. It still does not make the arm usable: the oracle
ceiling (2/28) is below Protenix, so even fixing the ranking perfectly would lose ground.

## Verdict
**Closed.** DiffDock-L is not a secondary-site rescuer and is not a useful ensemble member.
No hybrid submission is built from it.

Three independent generators — Protenix (0/11), OpenBind-0 (0/11), DiffDock-L (0/11 even
with an oracle) — now agree that the genuine secondary-site compounds are unreachable with
the tools in hand. Combined with the earlier finding that *no fragment in the 10,000-sample
400-compound run produced a single pose beyond 12 Å*, the secondary-site mode is treated as
a permanent ~14-compound (~3.5%) loss, not an addressable gap.

## Pitfalls recorded
- `batch_size` must equal (or divide) `samples_per_complex`; the default 10 against 25
  samples fails every complex with a tensor-size mismatch that DiffDock swallows into a
  per-complex "Failed on" log line and still exits 0. Always check `Failed for N / N`.
- Confidence is in the filename (`rank3_confidence-0.74.sdf`); a greedy `[\d.]+` regex
  swallows the trailing dot before `.sdf`.
