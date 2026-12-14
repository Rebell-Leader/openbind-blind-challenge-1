
"""Chirality-constrained re-embedding restrained to an existing pose.

For each compound: build the reference topology from the challenge SMILES (which carries
the correct stereochemistry), transplant the submitted pose coordinates onto it, free only
the atoms near the defective centre, re-embed with chirality enforced, then minimise under
MMFF with (a) tight position restraints on every pinned heavy atom and (b) fixed extra
points for nearby protein atoms so the repair cannot push the ligand into the protein.
"""
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolTransforms as rmt
from rdkit.Chem import rdDistGeom
from scipy.spatial import cKDTree
RDLogger.DisableLog("rdApp.*")

VDW = {"C":1.70,"N":1.55,"O":1.52,"S":1.80,"F":1.47,"CL":1.75,"BR":1.85,"I":1.98,
       "P":1.80,"SE":1.90}
CUT, FRAC, K_REP, K_POS, PIN_SLACK = 6.0, 0.80, 100.0, 200.0, 0.02

def read_complex(path):
    lig, prot_xyz, prot_el, lig_lines = [], [], [], []
    for line in open(path):
        if line.startswith(("ATOM","HETATM")):
            x,y,z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            if line[17:20].strip()=="LIG":
                lig.append(line); lig_lines.append(line)
            else:
                el = (line[76:78].strip() or line[12:16].strip()[:1]).upper()
                if el != "H": prot_xyz.append([x,y,z]); prot_el.append(el)
    return "".join(lig)+"END\n", np.asarray(prot_xyz), prot_el, lig_lines

def pose_mol(ligblock, smi):
    """Reference topology + pose coordinates, in REFERENCE atom order."""
    ref  = Chem.MolFromSmiles(smi)
    pose = Chem.MolFromPDBBlock(ligblock, removeHs=False, sanitize=False)
    if pose is None: return None, None, None
    try: pose = AllChem.AssignBondOrdersFromTemplate(ref, pose)
    except Exception: return None, None, None
    match = pose.GetSubstructMatch(ref, useChirality=False)
    if not match: return None, None, None
    pc = pose.GetConformer()
    work = Chem.Mol(ref)
    conf = Chem.Conformer(work.GetNumAtoms())
    for i in range(work.GetNumAtoms()):
        p = pc.GetAtomPosition(match[i]); conf.SetAtomPosition(i, p)
    work.RemoveAllConformers(); work.AddConformer(conf, assignId=True)
    return work, ref, match

def chiral_volume(mol, idx):
    conf = mol.GetConformer()
    nb = [n.GetIdx() for n in mol.GetAtomWithIdx(idx).GetNeighbors()]
    if len(nb) < 3: return float("nan")
    p0 = np.array(conf.GetAtomPosition(idx))
    v = [np.array(conf.GetAtomPosition(j)) - p0 for j in nb[:3]]
    return float(np.dot(np.cross(v[0], v[1]), v[2]))

def defects(workH, ref):
    """Return (bad_tet_ref_indices, bad_double_bonds) measured on workH.

    Acceptance is delegated to stereocheck.verify, which compares CIP labels assigned from
    the pose's own 3D coordinates against the reference. The torsion heuristic this replaced
    passed a double bond that was planar on the WRONG side (compound 381, submitted
    2026-12-09 and zeroed by the organisers as stereo_dbond). Do not reintroduce it: the
    repair must never be accepted by a test that shares its assumptions.
    """
    import stereocheck
    smi = Chem.MolToSmiles(ref)
    ok, problems = stereocheck.verify(workH, smi)
    want_tet = Chem.FindMolChiralCenters(ref, includeUnassigned=False,
                                         useLegacyImplementation=False)
    want_db  = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), list(b.GetStereoAtoms()),
                 str(b.GetStereo())) for b in ref.GetBonds()
                if b.GetStereo() != Chem.BondStereo.STEREONONE]
    if ok:
        return [], []
    bad_t, bad_d = [], []
    for prob in problems:
        if prob.startswith("atom"):
            idx = int(prob[4:].split(":")[0])
            bad_t.append(idx)
        elif prob.startswith("bond"):
            pair = prob[4:].split(":")[0].strip("()")
            i, j = (int(x) for x in pair.split(","))
            for wi, wj, sa, st in want_db:
                if {wi, wj} == {i, j}:
                    bad_d.append((wi, wj, sa, st))
    return bad_t, bad_d


def free_set(mol, seeds, radius):
    free = set()
    for s in seeds:
        shell = {s}
        for _ in range(radius):
            nxt = set()
            for a in shell:
                nxt |= {n.GetIdx() for n in mol.GetAtomWithIdx(a).GetNeighbors()}
            shell |= nxt
        free |= shell
    return free

def minimise(mh, pinned, prot_xyz, prot_el, maxIts=800):
    props = AllChem.MMFFGetMoleculeProperties(mh)
    if props is None: return None, "mmff_params_fail"
    ff = AllChem.MMFFGetMoleculeForceField(mh, props)
    pos = np.array(mh.GetConformer().GetPositions())
    for i in pinned:
        ff.MMFFAddPositionConstraint(int(i), PIN_SLACK, K_POS)
    if len(prot_xyz):
        tree = cKDTree(prot_xyz)
        heavy = [a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum() > 1]
        for li in heavy:
            el_l = mh.GetAtomWithIdx(li).GetSymbol().upper()
            for pj in tree.query_ball_point(pos[li], CUT):
                px, py, pz = prot_xyz[pj]
                ep = ff.AddExtraPoint(float(px), float(py), float(pz), True) - 1
                tgt = FRAC * (VDW.get(el_l,1.7) + VDW.get(prot_el[pj],1.7))
                ff.AddDistanceConstraint(int(li), int(ep), float(tgt), 999.0, K_REP)
    ff.Initialize(); ff.Minimize(maxIts=maxIts)
    return mh, "ok"

def repair(ligblock, smi, prot_xyz, prot_el, n_seeds=24, radii=(2,3,4)):
    work, ref, match = pose_mol(ligblock, smi)
    if work is None: return None, "no_match", np.nan, None
    workH = Chem.AddHs(work, addCoords=True)
    bad_t, bad_d = defects(workH, ref)
    if not bad_t and not bad_d:
        return None, "already_clean", 0.0, match
    heavy0 = np.array([workH.GetConformer().GetAtomPosition(i)
                       for i in range(work.GetNumAtoms())])
    seeds = list(bad_t) + [a for (i,j,sa,st) in bad_d for a in (i,j)]
    best = (None, np.inf, "no_candidate")
    for radius in radii:
        free = free_set(workH, seeds, radius)
        cmap = {i: Chem.rdGeometry.Point3D(*heavy0[i])
                for i in range(work.GetNumAtoms()) if i not in free}
        pinned = [i for i in range(work.GetNumAtoms()) if i not in free]
        for seed in range(n_seeds):
            m2 = Chem.Mol(workH)
            ps = rdDistGeom.ETKDGv3()
            ps.randomSeed = seed + 1; ps.useRandomCoords = True
            ps.enforceChirality = True; ps.SetCoordMap(cmap)
            if rdDistGeom.EmbedMolecule(m2, ps) != 0: continue
            m3, st = minimise(m2, pinned, prot_xyz, prot_el)
            if m3 is None: continue
            bt, bd = defects(m3, ref)
            if bt or bd: continue
            new = np.array([m3.GetConformer().GetAtomPosition(i)
                            for i in range(work.GetNumAtoms())])
            rms = float(np.sqrt(((new - heavy0)**2).sum(1).mean()))
            if rms < best[1]:
                best = (new, rms, f"ok(r={radius},seed={seed})")
        if best[0] is not None and best[1] < 0.5: break
    if best[0] is None: return None, best[2], np.nan, match
    return best[0], best[2], best[1], match

def rewrite_pdb(src, dst, new_xyz_ref_order, match):
    """Replace only the LIG coordinate columns; every other byte is preserved."""
    inv = {match[i]: i for i in range(len(match))}
    out, k = [], 0
    for line in open(src):
        if line.startswith(("ATOM","HETATM")) and line[17:20].strip()=="LIG":
            if k in inv:
                x,y,z = new_xyz_ref_order[inv[k]]
                line = line[:30] + f"{x:8.3f}{y:8.3f}{z:8.3f}" + line[54:]
            k += 1
        out.append(line)
    open(dst,"w").writelines(out)
