"""E1b — leave-one-out template transfer WITH clash-aware conformer selection.

E1 showed placement accuracy rising monotonically with template similarity, but 47% of
transfers failed PoseBusters on minimum_distance_to_protein because the ligand was
dropped into the crystal protein with no regard for it. E1b fixes that by SELECTION,
not deformation: 300 conformers are already generated, so choose one that both matches
the template MCS and does not clash with the protein. Geometry is never distorted.


Question: for a blinded compound with a close public ACTIVE-SITE crystal analogue,
is transferring that analogue's experimental binding mode more accurate at the
challenge's 1.5 A gate than free co-folding?

Design. Over the public active-site ligands, for each target T take its most similar
OTHER public active-site ligand N (different PDB entry) as template:
  1. superpose N's protein onto T's protein (sequence-aligned CA Kabsch);
  2. map N's crystal ligand coordinates into T's frame;
  3. MCS(T, N) -> constrained embed of T onto that transferred core;
  4. write T's own crystal protein + the transferred ligand as the "prediction";
  5. score with the challenge scorer (scripts/score_local.score_single_structure).

Because template transfer is not a learned model, pre-cutoff structures are NOT
contaminated - unlike co-folding this LOO evaluation is clean on the whole corpus.

CAVEAT: the prediction keeps T's own crystal protein, so this isolates LIGAND
placement. BiSyRMSD superposes the binding site so it is the honest metric here;
LDDT-PLI is optimistic by construction and is not the decision metric.

Usage: python scripts/e1_template_loo.py [--min-sim 0.3] [--nproc 12]
"""
from __future__ import annotations
import argparse, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, gemmi
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, rdFMCS, rdFingerprintGenerator, rdMolAlign
from Bio import Align
RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from score_local import score_single_structure          # noqa: E402

CIF = ROOT / "work" / "pdb"
OUT = ROOT / "work" / "e1b"
(OUT / "pred").mkdir(parents=True, exist_ok=True)
(OUT / "ref").mkdir(parents=True, exist_ok=True)
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
aln = Align.PairwiseAligner(mode="local", open_gap_score=-11, extend_gap_score=-1,
                            substitution_matrix=Align.substitution_matrices.load("BLOSUM62"))


def chain_ca(ch):
    seq, ca = [], []
    for r in ch:
        a = r.find_atom("CA", "*")
        if a is None:
            continue
        info = gemmi.find_tabulated_residue(r.name)
        if info is None or not info.is_amino_acid():
            continue
        seq.append(info.one_letter_code.upper()); ca.append([a.pos.x, a.pos.y, a.pos.z])
    return "".join(seq), np.array(ca)


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T, pc, qc


def load(pdb):
    st = gemmi.read_structure(str(CIF / f"{pdb}.cif")); st.setup_entities()
    st.remove_alternative_conformations(); st.remove_waters(); st.remove_hydrogens()
    return st


def best_align(st_from, st_to):
    """Transform mapping st_from's frame onto st_to's frame."""
    cand_to = [chain_ca(ch) for ch in st_to[0]]
    cand_to = [(s, c) for s, c in cand_to if len(s) >= 80]
    if not cand_to:
        return None
    best = None
    for ch in st_from[0]:
        s1, c1 = chain_ca(ch)
        if len(s1) < 80:
            continue
        for s2, c2 in cand_to:
            A = aln.align(s2, s1)[0]
            iT, iF = [], []
            for (r0, r1), (m0, m1) in zip(A.aligned[0], A.aligned[1]):
                for k in range(r1 - r0):
                    if s2[r0 + k] == s1[m0 + k]:
                        iT.append(r0 + k); iF.append(m0 + k)
            if len(iT) < 60:
                continue
            R, pc, qc = kabsch(c1[iF], c2[iT])
            rms = float(np.sqrt((((c1[iF] - pc) @ R.T + qc - c2[iT]) ** 2).sum(1).mean()))
            if best is None or rms < best[0]:
                best = (rms, R, pc, qc)
    return best


def protein_heavy_xyz(st):
    pts = []
    for ch in st[0]:
        for r in ch:
            info = gemmi.find_tabulated_residue(r.name)
            if info is None or not info.is_amino_acid():
                continue
            for a in r:
                if a.element.name != "H":
                    pts.append([a.pos.x, a.pos.y, a.pos.z])
    return np.asarray(pts)


def ligand_conf(st, comp):
    """Heavy-atom coordinates of the first copy of `comp`."""
    for ch in st[0]:
        for r in ch:
            if r.name == comp and r.het_flag == "H":
                xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r if a.element.name != "H"])
                if len(xyz) >= 6:
                    return xyz
    return None


def ligand_mol_from_structure(st, comp):
    """RDKit mol of the ligand built from its deposited coordinates.

    Bonds are inferred by RDKit from geometry. This deliberately avoids requiring the
    SMILES and the deposited coordinates to have identical atom counts - crystal
    ligands are frequently modelled with atoms missing.
    """
    for ch in st[0]:
        for r in ch:
            if r.name == comp and r.het_flag == "H":
                heavy = [a for a in r if a.element.name != "H"]
                if len(heavy) < 6:
                    continue
                lines = []
                for i, a in enumerate(heavy):
                    lines.append(
                        "HETATM%5d %-4s %3s L9999    %8.3f%8.3f%8.3f  1.00 20.00          %2s"
                        % (i + 1, (a.element.name + str(i + 1))[:4], "LIG",
                           a.pos.x, a.pos.y, a.pos.z, a.element.name))
                block = "\n".join(lines) + "\nEND\n"
                m = Chem.MolFromPDBBlock(block, sanitize=False, removeHs=True,
                                         proximityBonding=True)
                if m is not None:
                    # sanitize=False leaves ring info uninitialised, which silently
                    # defeats any ring-aware substructure matching downstream.
                    Chem.FastFindRings(m)
                return m
    return None


def write_complex(st, lig_xyz, lig_mol, path):
    """T's crystal protein + the transferred ligand, residue LIG."""
    out = gemmi.Structure(); out.add_model(gemmi.Model("1")); out.spacegroup_hm = "P 1"
    letters = iter("ABCDEFGHIJKLMNOPQRSTUVWXYZ")
    for ch in st[0]:
        nc = gemmi.Chain(next(letters))
        for res in ch:
            info = gemmi.find_tabulated_residue(res.name)
            if info is not None and info.is_amino_acid():
                nc.add_residue(res)
        if len(nc):
            out[0].add_chain(nc)
    nc = gemmi.Chain("L"); res = gemmi.Residue()
    res.name = "LIG"; res.seqid = gemmi.SeqId(9999, " "); res.het_flag = "H"
    heavy = [a for a in lig_mol.GetAtoms() if a.GetAtomicNum() > 1]
    for i, a in enumerate(heavy):
        at = gemmi.Atom(); at.name = (a.GetSymbol() + str(i + 1))[:4]
        at.element = gemmi.Element(a.GetSymbol()); at.occ = 1.0; at.b_iso = 20.0
        at.pos = gemmi.Position(*lig_xyz[i])
        res.add_atom(at)
    nc.add_residue(res); out[0].add_chain(nc)
    out.setup_entities(); out.write_pdb(str(path))


def transfer(tgt, tmpl):
    """Build target ligand pose from template crystal pose. Returns (mol, coords) or None."""
    st_t, st_n = load(tgt["pdb"]), load(tmpl["pdb"])
    al = best_align(st_n, st_t)
    if al is None or al[0] > 3.5:
        return None, f"align_fail({al[0] if al else 'none'})"
    _, R, pc, qc = al
    n_xyz = ligand_conf(st_n, tmpl["comp"])
    if n_xyz is None:
        return None, "template_ligand_missing"
    n_xyz = (n_xyz - pc) @ R.T + qc                      # template pose in target frame

    tm = Chem.MolFromSmiles(tgt["smiles"])
    if tm is None:
        return None, "smiles_fail"
    nm_h = ligand_mol_from_structure(st_n, tmpl["comp"])
    if nm_h is None or nm_h.GetNumAtoms() < 6:
        return None, "template_mol_fail"
    if nm_h.GetNumAtoms() != len(n_xyz):
        return None, f"template_atom_mismatch({nm_h.GetNumAtoms()}!={len(n_xyz)})"
    conf = Chem.Conformer(nm_h.GetNumAtoms())
    for i, p in enumerate(n_xyz):
        conf.SetAtomPosition(i, p.tolist())
    nm_h.RemoveAllConformers(); nm_h.AddConformer(conf, assignId=True)

    # Bond orders are unknown on the coordinate-derived template, so compare bonds
    # permissively; element identity and ring membership carry the mapping.
    mcs = rdFMCS.FindMCS([tm, nm_h], timeout=20,
                         atomCompare=rdFMCS.AtomCompare.CompareElements,
                         bondCompare=rdFMCS.BondCompare.CompareAny,
                         ringMatchesRingOnly=False, completeRingsOnly=False)
    if mcs.canceled or mcs.numAtoms < 6:
        return None, f"mcs_too_small({mcs.numAtoms})"
    patt = Chem.MolFromSmarts(mcs.smartsString)
    t_match = tm.GetSubstructMatch(patt)
    n_match = nm_h.GetSubstructMatch(patt)
    if not t_match or not n_match:
        return None, "mcs_match_fail"

    # Generate conformers freely, then rigid-align the MCS atoms onto the template
    # pose and keep the conformer that matches it best. Far more robust than
    # embedding against a coordMap, which fails on most drug-sized ligands.
    tm_h = Chem.AddHs(tm)
    params = AllChem.ETKDGv3(); params.randomSeed = 0xf00d; params.pruneRmsThresh = 0.4
    cids = list(AllChem.EmbedMultipleConfs(tm_h, numConfs=300, params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(tm_h, numConfs=300, params=params))
    if not cids:
        return None, "embed_fail"
    try:
        AllChem.MMFFOptimizeMoleculeConfs(tm_h, maxIters=200)
    except Exception:
        pass
    amap = [(int(t_match[i]), int(n_match[i])) for i in range(len(t_match))]
    prot = protein_heavy_xyz(st_t)
    try:
        from scipy.spatial import cKDTree
        tree = cKDTree(prot) if len(prot) else None
    except Exception:
        tree = None
    CLASH = 2.6   # ~0.75 x (vdW C + vdW C); the PoseBusters minimum_distance_to_protein regime

    scored = []
    heavy_idx = [a.GetIdx() for a in tm_h.GetAtoms() if a.GetAtomicNum() > 1]
    for cid in cids:
        try:
            rms = rdMolAlign.AlignMol(tm_h, nm_h, prbCid=cid, atomMap=amap)
        except Exception:
            continue
        nclash = 0
        if tree is not None:
            conf_i = tm_h.GetConformer(cid)
            xyz = np.array([list(conf_i.GetAtomPosition(i)) for i in heavy_idx])
            nclash = int((np.array(tree.query(xyz, k=1)[0]) < CLASH).sum())
        scored.append((rms, nclash, cid))
    if not scored:
        return None, "align_conf_fail"
    # Among conformers that reproduce the template core nearly as well as the best one,
    # prefer the one that does not clash. Core fidelity is the primary signal; a pose that
    # clashes is scored zero by the backend regardless of how well it matches.
    best_rms = min(s[0] for s in scored)
    pool = [s for s in scored if s[0] <= best_rms + 0.5] or scored
    pool.sort(key=lambda s: (s[1], s[0]))
    core_rms, n_clash, cid = pool[0]
    keep = Chem.Mol(tm_h); keep.RemoveAllConformers()
    keep.AddConformer(tm_h.GetConformer(cid), assignId=True)
    try:
        ff = AllChem.MMFFGetMoleculeForceField(keep, AllChem.MMFFGetMoleculeProperties(keep))
        for ti, _ in amap:
            ff.MMFFAddPositionConstraint(ti, 0.0, 100.0)
        ff.Minimize(maxIts=400)
    except Exception:
        pass
    tm_out = Chem.RemoveHs(keep)
    allxyz = np.array([list(tm_out.GetConformer().GetAtomPosition(i))
                       for i in range(tm_out.GetNumAtoms())])
    return (tm_out, allxyz, mcs.numAtoms, core_rms, n_clash), None


def job(args):
    tgt, tmpl = args
    tag = f"{tgt['pdb']}_{tgt['comp']}"
    try:
        res, err = transfer(tgt, tmpl)
        if res is None:
            return dict(target=tag, template=f"{tmpl['pdb']}_{tmpl['comp']}", sim=tmpl["sim"],
                        status=err, BiSyRMSD=np.nan)
        mol, xyz, n_mcs, core_rms, n_clash = res
        st_t = load(tgt["pdb"])
        pred = OUT / "pred" / f"{tag}.pdb"
        write_complex(st_t, xyz, mol, pred)
        ref = OUT / "ref" / f"{tag}.pdb"
        if not ref.exists():
            # reference ligand straight from the deposited coordinates
            nx = ligand_conf(st_t, tgt["comp"])
            rm = ligand_mol_from_structure(st_t, tgt["comp"])
            if nx is None or rm is None or rm.GetNumAtoms() != len(nx):
                return dict(target=tag, template=f"{tmpl['pdb']}_{tmpl['comp']}", sim=tmpl["sim"],
                            status="ref_build_fail", BiSyRMSD=np.nan)
            write_complex(st_t, nx, rm, ref)
        m, failed = score_single_structure(str(pred), str(ref), tgt["smiles"])
        return dict(target=tag, template=f"{tmpl['pdb']}_{tmpl['comp']}", sim=tmpl["sim"],
                    n_mcs=n_mcs, core_rms=round(float(core_rms), 3), n_clash=n_clash, status="ok" if not failed else "pb:" + ";".join(failed)[:60],
                    BiSyRMSD=m["BiSyRMSD"], LDDT_PLI=m["LDDT-PLI"])
    except Exception as e:
        return dict(target=tag, template=f"{tmpl['pdb']}_{tmpl['comp']}", sim=tmpl["sim"],
                    status=f"ERR:{type(e).__name__}:{e}"[:90], BiSyRMSD=np.nan)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-sim", type=float, default=0.3)
    ap.add_argument("--nproc", type=int, default=12)
    a = ap.parse_args()

    S = pd.read_csv(ROOT / "data/derived/public_ligand_sites.csv")
    lig = pd.read_csv(ROOT / "data/derived/zika_public_cocrystal_ligands.csv")
    smi = lig.drop_duplicates("comp").set_index("comp").smiles
    act = S[(S.is_ligand) & (S.d_nearest_copy <= 8)].drop_duplicates("comp").copy()
    act = act[act.comp.isin(smi.index)]
    act["smiles"] = smi.loc[act.comp].values
    mols = [Chem.MolFromSmiles(s) for s in act.smiles]
    keep = [i for i, m in enumerate(mols) if m is not None]
    act = act.iloc[keep].reset_index(drop=True)
    fps = [gen.GetFingerprint(mols[i]) for i in keep]
    M = np.array([[DataStructs.TanimotoSimilarity(x, y) for y in fps] for x in fps])
    np.fill_diagonal(M, -1)
    # a template from the SAME entry would be a different copy of the same site - exclude
    same = np.array([[1 if act.pdb[i] == act.pdb[j] else 0 for j in range(len(act))]
                     for i in range(len(act))])
    M[same == 1] = -1

    pairs = []
    for i in range(len(act)):
        j = int(M[i].argmax())
        if M[i, j] < a.min_sim:
            continue
        tgt = dict(pdb=act.pdb[i], comp=act.comp[i], smiles=act.smiles[i])
        tmpl = dict(pdb=act.pdb[j], comp=act.comp[j], smiles=act.smiles[j], sim=float(M[i, j]))
        pairs.append((tgt, tmpl))
    print(f"active-site ligands: {len(act)}   LOO pairs at sim>={a.min_sim}: {len(pairs)}")

    from multiprocessing import Pool
    with Pool(a.nproc) as pool:
        rows = pool.map(job, pairs)
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "work/e1b_template_loo.csv", index=False)
    ok = df[df.BiSyRMSD.notna()]
    print(f"scored {len(ok)}/{len(df)}  (failures: {df.status.str.startswith(('mcs','embed','align','template','ref','ERR','smiles')).sum()})")
    if len(ok):
        ok = ok.copy(); ok["hit"] = ok.BiSyRMSD < 1.5
        bins = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.01]
        ok["band"] = pd.cut(ok.sim, bins, right=False)
        print("\ntemplate transfer accuracy vs template similarity:")
        print(ok.groupby("band", observed=True).agg(
            n=("hit", "size"), hit_rate=("hit", lambda s: round(100 * s.mean(), 1)),
            med_BiSyRMSD=("BiSyRMSD", "median")).to_string())


if __name__ == "__main__":
    main()
