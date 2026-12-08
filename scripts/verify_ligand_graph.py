"""Emulate OpenStructure's distance-based connectivity for the LIG residue and test
whether the perceived graph is isomorphic to the challenge-SMILES graph.

OST has no CCD entry for residue name 'LIG', so it perceives bonds from interatomic
distances. Its ligand scorers then match model ligand to target ligand by graph
isomorphism; no isomorphism => no assignment => NaN => BISYRMSD_NAN_PENALTY (20 A).
"""
import os, csv, sys, warnings
warnings.filterwarnings("ignore")
import networkx as nx
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

# Covalent radii (Angstrom), Cordero et al. - the usual basis for distance-based perception
RCOV = {"H":0.31,"C":0.76,"N":0.71,"O":0.66,"F":0.57,"S":1.05,"CL":1.02,"BR":1.20,"I":1.39,"P":1.07}

SUB = "sub"
smiles = {r["Molecule_Name"]: r["SMILES"]
          for r in csv.DictReader(open('/mnt/user-data/uploads/blind_challenge_zika/data/raw/TEST_BLINDED_400.csv'))}


def lig_atoms(path):
    out = []
    for l in open(path):
        if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == "LIG":
            el = l[76:78].strip().upper()
            out.append((el, float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return out


def perceived_graph(atoms, tol):
    g = nx.Graph()
    for i, (el, *_) in enumerate(atoms):
        g.add_node(i, el=el)
    for i in range(len(atoms)):
        ei, xi, yi, zi = atoms[i]
        for j in range(i + 1, len(atoms)):
            ej, xj, yj, zj = atoms[j]
            d2 = (xi-xj)**2 + (yi-yj)**2 + (zi-zj)**2
            lim = RCOV.get(ei, 0.8) + RCOV.get(ej, 0.8) + tol
            if d2 < lim * lim:
                g.add_edge(i, j)
    return g


def ref_graph(smi):
    m = Chem.RemoveHs(Chem.MolFromSmiles(smi))
    g = nx.Graph()
    for a in m.GetAtoms():
        g.add_node(a.GetIdx(), el=a.GetSymbol().upper())
    for b in m.GetBonds():
        g.add_edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
    return g


nm = nx.algorithms.isomorphism.categorical_node_match("el", None)

if __name__ == "__main__":
    names = sorted(smiles)
    for tol in (0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.56, 0.60):
        bad = []
        for n in names:
            atoms = lig_atoms(os.path.join(SUB, n + ".pdb"))
            g = perceived_graph(atoms, tol)
            r = ref_graph(smiles[n])
            if g.number_of_nodes() != r.number_of_nodes() or not nx.is_isomorphic(g, r, node_match=nm):
                bad.append(n)
        print(f"  tol={tol:.2f} A   graph mismatch: {len(bad):3d}/400   ({100*len(bad)/400:.1f}%)")
        if tol == 0.45:
            open("ost_mismatch_tol045.txt", "w").write("\n".join(bad))
