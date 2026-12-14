
"""repair2: same operation, but minimise DISPLACEMENT.

Changes from v1:
  - generate many cheap embeddings, rank them by heavy-atom RMSD to the submitted pose
    BEFORE paying for the protein-field minimisation, then minimise only the best few;
  - for a defective double bond, add a candidate built by setting the torsion directly;
  - never early-exit on the first acceptable answer - keep the lowest-RMSD valid one.
"""
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolTransforms as rmt, rdDistGeom
RDLogger.DisableLog("rdApp.*")
import stereofix as S
RDLogger.DisableLog("rdApp.*")

def _rms(a, b): return float(np.sqrt(((a-b)**2).sum(1).mean()))

def repair2(ligblock, smi, prot_xyz, prot_el, n_seeds=96, radii=(2,3,4), n_min=6):
    work, ref, match = S.pose_mol(ligblock, smi)
    if work is None: return None, "no_match", np.nan, None
    workH = Chem.AddHs(work, addCoords=True)
    nheavy = work.GetNumAtoms()
    bad_t, bad_d = S.defects(workH, ref)
    if not bad_t and not bad_d: return None, "already_clean", 0.0, match
    heavy0 = np.array([workH.GetConformer().GetAtomPosition(i) for i in range(nheavy)])
    seeds = list(bad_t) + [a for (i,j,sa,st) in bad_d for a in (i,j)]

    best = (None, np.inf, "no_candidate")
    for radius in radii:
        free   = S.free_set(workH, seeds, radius)
        pinned = [i for i in range(nheavy) if i not in free]
        cmap   = {i: Chem.rdGeometry.Point3D(*heavy0[i]) for i in pinned}
        cands  = []

        # candidate 0: set each bad double-bond torsion to its target, keep everything else
        if bad_d:
            m0 = Chem.Mol(workH); c0 = m0.GetConformer()
            try:
                for (i,j,sa,st) in bad_d:
                    rmt.SetDihedralDeg(c0, sa[0], i, j, sa[1], 180.0 if st=="STEREOE" else 0.0)
                cands.append((_rms(np.array([c0.GetAtomPosition(k) for k in range(nheavy)]),
                                   heavy0), m0))
            except Exception: pass

        for seed in range(n_seeds):
            m2 = Chem.Mol(workH)
            ps = rdDistGeom.ETKDGv3()
            ps.randomSeed = seed + 1; ps.useRandomCoords = True
            ps.enforceChirality = True; ps.SetCoordMap(cmap)
            if rdDistGeom.EmbedMolecule(m2, ps) != 0: continue
            xyz = np.array([m2.GetConformer().GetAtomPosition(k) for k in range(nheavy)])
            cands.append((_rms(xyz, heavy0), m2))

        cands.sort(key=lambda t: t[0])
        for raw_rms, m2 in cands[:n_min]:
            m3, st = S.minimise(Chem.Mol(m2), pinned, prot_xyz, prot_el)
            if m3 is None: continue
            bt, bd = S.defects(m3, ref)
            if bt or bd: continue
            new = np.array([m3.GetConformer().GetAtomPosition(k) for k in range(nheavy)])
            r = _rms(new, heavy0)
            if r < best[1]:
                best = (new, r, f"ok(r={radius},raw={raw_rms:.2f})")
        if best[0] is not None and best[1] < 0.30: break
    if best[0] is None: return None, best[2], np.nan, match
    return best[0], best[2], best[1], match
