"""Add explicit ligand CONECT records to the submitted complexes.

Coordinates, atom records, chain IDs, serial numbers and ordering are untouched.
The only change is a block of CONECT records for the LIG residue, so that a reader
does not have to infer ligand connectivity from interatomic distances.
Bond perception comes from the challenge SMILES via AssignBondOrdersFromTemplate,
the same route the challenge's own validation/structure_validation.py uses.
"""
import os, csv, sys, warnings
warnings.filterwarnings("ignore")
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")

SRC, DST, SMI = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(DST, exist_ok=True)
smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(open(SMI))}


def conect_lines(bonds):
    """PDB CONECT with bond-order multiplicity: a partner is repeated once per bond order."""
    adj = {}
    for a, b in bonds:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    out = []
    for a in sorted(adj):
        ps = sorted(adj[a])
        for i in range(0, len(ps), 4):
            out.append("CONECT" + f"{a:5d}" + "".join(f"{p:5d}" for p in ps[i:i + 4]) + "\n")
    return out


report = []
for name in sorted(smiles):
    lines = open(os.path.join(SRC, name + ".pdb")).readlines()
    ligblk = "".join(l for l in lines
                     if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == "LIG")
    mol = Chem.MolFromPDBBlock(ligblk + "END\n", removeHs=False, sanitize=False)
    if mol is None:
        report.append((name, "SKIP: ligand unparseable", 0)); 
        open(os.path.join(DST, name + ".pdb"), "w").writelines(lines); continue
    ref = Chem.MolFromSmiles(smiles[name])
    try:
        bo = AllChem.AssignBondOrdersFromTemplate(ref, mol)
        try:
            Chem.Kekulize(bo, clearAromaticFlags=True)
        except Exception:
            pass
        src_mol, how = bo, "template"
    except Exception:
        src_mol, how = mol, "proximity-fallback"
    serial = {}
    for at in src_mol.GetAtoms():
        ri = at.GetPDBResidueInfo()
        if ri is not None:
            serial[at.GetIdx()] = ri.GetSerialNumber()
    bonds = []
    for b in src_mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in serial and j in serial:
            bt = b.GetBondType()
            mult = {Chem.BondType.SINGLE: 1, Chem.BondType.DOUBLE: 2,
                    Chem.BondType.TRIPLE: 3, Chem.BondType.AROMATIC: 1}.get(bt, 1)
            for _ in range(mult):
                bonds.append((serial[i], serial[j]))
    cl = conect_lines(bonds)
    # insert CONECT after the last coordinate record, before END/MASTER
    out, placed = [], False
    for l in lines:
        if not placed and l.startswith(("END", "MASTER", "CONECT")):
            out.extend(cl); placed = True
        if l.startswith("CONECT"):
            continue  # drop any pre-existing (there are none)
        out.append(l)
    if not placed:
        out.extend(cl); out.append("END\n")
    open(os.path.join(DST, name + ".pdb"), "w").writelines(out)
    report.append((name, how, len(bonds)))

ok = sum(1 for _, h, _ in report if h == "template")
fb = sum(1 for _, h, _ in report if h == "proximity-fallback")
sk = sum(1 for _, h, _ in report if h.startswith("SKIP"))
print(f"files written: {len(report)}")
print(f"  bonds from SMILES template : {ok}")
print(f"  proximity fallback         : {fb}")
print(f"  skipped (no CONECT added)  : {sk}")
print(f"  total bonds written        : {sum(n for _,_,n in report)}")
