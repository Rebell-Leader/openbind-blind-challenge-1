"""Extend the pose-template pool from ZIKV only to the whole flavivirus protease corpus.

158 of the 400 blinded compounds have no ZIKV active-site template at Tanimoto >=0.5.
The NS3 protease domain is 57% identical between ZIKV and DENV-2 with a conserved
catalytic triad (His51/Asp75/Ser135), so a co-crystal of the same chemotype bound to a
related flaviviral protease is a legitimate template where no ZIKV one exists.

For every candidate entry: align its best chain onto 29HN chain B by sequence, keep it
only if it is really a protease (>=60 matched residues, CA RMSD <= 3.5 A), then classify
each drug-like ligand by distance to the NEAREST catalytic Ser135 OG in that file
(multi-copy aware, as established in docs/05).
"""
from pathlib import Path
import numpy as np, pandas as pd, gemmi, json
from multiprocessing import Pool
from Bio import Align
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "work" / "pdb"
ADD = set("GOL ZN SO4 EDO DMS PEG PG4 ACT CL NA MG CA IOD TRS MPD FMT NO3 PO4 K BR ACY 1PE "
          "P6G CIT EPE IMD SIN MES BME GLC UNX DTT TLA NH4 XE CD NI CU MN FE SCN AZI BCT CO3 "
          "B3P SR HOH".split())
ref = gemmi.read_structure(str(D / "29HN.cif")); ref.setup_entities()
ref.remove_alternative_conformations(); ref.remove_waters()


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


REFSEQ, REFCA = chain_ca([c for c in ref[0] if c.name == "B"][0])


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T, pc, qc


def job(pdb):
    aln = Align.PairwiseAligner(mode="local", open_gap_score=-11, extend_gap_score=-1,
                                substitution_matrix=Align.substitution_matrices.load("BLOSUM62"))
    out = []
    try:
        st = gemmi.read_structure(str(D / f"{pdb}.cif")); st.setup_entities()
        st.remove_alternative_conformations(); st.remove_waters()
        best = None
        for ch in st[0]:
            s, c = chain_ca(ch)
            if len(s) < 80:
                continue
            A = aln.align(REFSEQ, s)[0]
            iR, iM = [], []
            for (r0, r1), (m0, m1) in zip(A.aligned[0], A.aligned[1]):
                for k in range(r1 - r0):
                    if REFSEQ[r0 + k] == s[m0 + k]:
                        iR.append(r0 + k); iM.append(m0 + k)
            if len(iR) < 60:
                continue
            R, pc, qc = kabsch(c[iM], REFCA[iR])
            rms = float(np.sqrt((((c[iM] - pc) @ R.T + qc - REFCA[iR]) ** 2).sum(1).mean()))
            if best is None or rms < best[0]:
                best = (rms, len(iR))
        if best is None or best[0] > 3.5:
            return out
        sup_rmsd, n_ident = best
        ogs = [[a.pos.x, a.pos.y, a.pos.z] for ch in st[0] for r in ch
               if r.name == "SER" and r.seqid.num == 135 for a in r if a.name == "OG"]
        if not ogs:
            return out
        ogs = np.asarray(ogs)
        for ch in st[0]:
            for r in ch:
                if r.het_flag != "H" or r.name in ADD:
                    continue
                xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r if a.element.name != "H"])
                if len(xyz) < 8:
                    continue
                d = float(np.linalg.norm(ogs - xyz.mean(0), axis=1).min())
                out.append(dict(pdb=pdb, comp=r.name, nat=len(xyz), d_nearest_copy=round(d, 2),
                                sup_rmsd=round(sup_rmsd, 2), n_ident=n_ident,
                                pct_ident=round(100 * n_ident / len(REFSEQ), 1)))
    except Exception:
        pass
    return out


if __name__ == "__main__":
    ids = sorted(p.stem for p in D.glob("*.cif"))
    with Pool(14) as pool:
        res = pool.map(job, ids)
    rows = [r for sub in res for r in sub]
    df = pd.DataFrame(rows).drop_duplicates(["pdb", "comp"])
    df["site"] = np.where(df.d_nearest_copy <= 8, "active",
                   np.where(df.d_nearest_copy <= 12, "peripheral", "remote"))
    df.to_csv(ROOT / "data/derived/flavi_template_sites.csv", index=False)
    print(f"protease entries accepted: {df.pdb.nunique()}  ligand copies: {len(df)}")
    print(f"unique components: {df.comp.nunique()}")
    print("\nby sequence identity to ZIKV NS3 protease:")
    bins = [0, 60, 80, 95, 101]
    df["idband"] = pd.cut(df.pct_ident, bins, right=False, labels=["<60", "60-80", "80-95", ">=95"])
    print(df.drop_duplicates("pdb").groupby("idband", observed=True).size().to_string())
    print("\nsite split:", df.site.value_counts().to_dict())
    print("active-site unique components:", df[df.site == "active"].comp.nunique())
