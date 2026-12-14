
"""Push a ligand out of a protein clash with the least displacement that passes.

Same MMFF + fixed-protein-extra-point field as the stereo repair, but every heavy atom
is free under a soft position restraint and the target separation is ramped up until
PoseBusters' minimum_distance_to_protein is satisfied. Stereochemistry is re-checked
afterwards so a clash fix cannot silently undo a chirality fix.
"""
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from scipy.spatial import cKDTree
RDLogger.DisableLog("rdApp.*")
import stereofix as S

def declash(ligblock, smi, prot_xyz, prot_el, fracs=(0.85,0.90,0.95,1.00,1.05),
            slacks=(0.50,0.75,1.00)):
    work, ref, match = S.pose_mol(ligblock, smi)
    if work is None: return None, "no_match", np.nan, None, []
    nheavy = work.GetNumAtoms()
    mh0 = Chem.AddHs(work, addCoords=True)
    base = np.array([mh0.GetConformer().GetAtomPosition(i) for i in range(nheavy)])
    tree = cKDTree(prot_xyz)
    out = []
    for slack in slacks:
        for frac in fracs:
            mh = Chem.Mol(mh0)
            props = AllChem.MMFFGetMoleculeProperties(mh)
            if props is None: return None, "mmff_params_fail", np.nan, match, []
            ff = AllChem.MMFFGetMoleculeForceField(mh, props)
            pos = np.array(mh.GetConformer().GetPositions())
            heavy = [a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum() > 1]
            for i in heavy:
                ff.MMFFAddPositionConstraint(int(i), slack, 25.0)
            for li in heavy:
                el_l = mh.GetAtomWithIdx(li).GetSymbol().upper()
                for pj in tree.query_ball_point(pos[li], 6.0):
                    px, py, pz = prot_xyz[pj]
                    ep = ff.AddExtraPoint(float(px), float(py), float(pz), True) - 1
                    tgt = frac * (S.VDW.get(el_l,1.7) + S.VDW.get(prot_el[pj],1.7))
                    ff.AddDistanceConstraint(int(li), int(ep), float(tgt), 999.0, 200.0)
            ff.Initialize(); ff.Minimize(maxIts=2000)
            bt, bd = S.defects(mh, ref)
            if bt or bd: continue                      # never trade stereo for clearance
            new = np.array([mh.GetConformer().GetAtomPosition(i) for i in range(nheavy)])
            rms = float(np.sqrt(((new-base)**2).sum(1).mean()))
            d, _ = tree.query(new)
            out.append((float(d.min()), rms, frac, slack, new))
    if not out: return None, "no_candidate", np.nan, match, []
    return out, "ok", np.nan, match, out
