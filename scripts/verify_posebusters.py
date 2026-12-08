"""PoseBusters canonical 'dock' verdict on the submitted 400, SMILES as chemical reference."""
import sys, os, csv, warnings
from multiprocessing import Pool
warnings.filterwarnings("ignore")
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")
from posebusters import PoseBusters

SUB, SMI, OUT = sys.argv[1], sys.argv[2], sys.argv[3]

smiles = {}
with open(SMI) as f:
    for row in csv.DictReader(f):
        smiles[row["Molecule_Name"]] = row["SMILES"]


def split_pdb(path):
    lig, prot = [], []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            if line[17:20].strip() == "LIG":
                lig.append(line)
            elif line[17:20].strip() not in ("HOH", "WAT"):
                prot.append(line)
        elif line.startswith("CONECT"):
            lig.append(line)
    return "".join(lig) + "END\n", "".join(prot) + "END\n"


def one(name):
    out = {"Molecule_Name": name}
    try:
        ligblk, protblk = split_pdb(path := os.path.join(SUB, name + ".pdb"))
        lig = Chem.MolFromPDBBlock(ligblk, removeHs=False, sanitize=False)
        if lig is None:
            return {**out, "error": "ligand unparseable"}
        ref = Chem.MolFromSmiles(smiles[name])
        try:
            lig = AllChem.AssignBondOrdersFromTemplate(ref, lig)
            out["bond_orders_assigned"] = True
        except Exception as e:
            out["bond_orders_assigned"] = False
            out["bo_error"] = type(e).__name__
        # 3D reference so PoseBusters' chemistry comparisons have a real mol
        refh = Chem.AddHs(ref)
        if AllChem.EmbedMolecule(refh, randomSeed=0xC0FFEE) == 0:
            AllChem.MMFFOptimizeMolecule(refh, maxIters=200)
            mol_true = Chem.RemoveHs(refh)
        else:
            mol_true = ref
        prot = Chem.MolFromPDBBlock(protblk, removeHs=False, sanitize=False)
        df = PoseBusters(config="dock").bust([lig], mol_true, prot)
        rec = df.iloc[0].to_dict()
        # drop RMSD-based checks: mol_true is a generated conformer, not the crystal pose
        rec.pop("rmsd_within_threshold", None)
        rec.pop("kabsch_rmsd_within_threshold", None)
        return {**out, **rec}
    except Exception as e:
        return {**out, "error": f"{type(e).__name__}: {e}"}


if __name__ == "__main__":
    names = sorted(smiles)
    with Pool(int(os.environ.get("NPROC", "2"))) as p:
        rows = p.map(one, names, chunksize=4)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print("wrote", OUT, len(rows))
