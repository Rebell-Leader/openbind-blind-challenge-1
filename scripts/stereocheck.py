
"""Stereo verification by CIP label, compared against the challenge SMILES.

Replaces the torsion heuristic. For every defined stereo element in the reference we
require RDKit, reading the pose's own 3D coordinates, to assign the SAME CIP label.
That is the strictest available local proxy for the organisers' check and it cannot
pass a bond that is planar on the wrong side.
"""
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")

def _cip(mol, from3d):
    m = Chem.Mol(mol)
    if from3d:
        Chem.AssignStereochemistryFrom3D(m)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    try: Chem.AssignCIPLabels(m)
    except Exception: pass
    at = {a.GetIdx(): a.GetPropsAsDict().get("_CIPCode")
          for a in m.GetAtoms() if a.HasProp("_CIPCode")}
    bd = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))):
          b.GetPropsAsDict().get("_CIPCode")
          for b in m.GetBonds() if b.HasProp("_CIPCode")}
    return at, bd

def chiral_volume(mol, idx):
    conf = mol.GetConformer()
    nb = [n.GetIdx() for n in mol.GetAtomWithIdx(idx).GetNeighbors()]
    if len(nb) < 3: return float("nan")
    p0 = np.array(conf.GetAtomPosition(idx))
    v = [np.array(conf.GetAtomPosition(k)) - p0 for k in nb[:3]]
    return float(np.dot(np.cross(v[0], v[1]), v[2]))

def verify(poseH, smi):
    """Return (ok, problems). poseH: reference-ordered mol with Hs and coordinates."""
    ref = Chem.MolFromSmiles(smi)
    ra, rb = _cip(ref, from3d=False)
    pa, pb = _cip(poseH, from3d=True)
    bad = []
    for idx, want in ra.items():
        got = pa.get(idx)
        if got != want:
            bad.append(f"atom{idx}:{want}->{got or 'unassigned'}")
        else:
            v = chiral_volume(poseH, idx)
            if abs(v) < 1.0:
                bad.append(f"atom{idx}:degenerate(|vol|={abs(v):.3f})")
    for key, want in rb.items():
        got = pb.get(key)
        if got != want:
            bad.append(f"bond{key}:{want}->{got or 'unassigned'}")
    return (len(bad) == 0), bad
