"""PoseBusters verdict when the ligand is read from the PDB WITHOUT a SMILES template,
old package vs CONECT-hardened package."""
import os, csv, warnings, sys
from multiprocessing import Pool
warnings.filterwarnings("ignore")
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
from posebusters import PoseBusters
smiles={r["Molecule_Name"]:r["SMILES"] for r in csv.DictReader(open('/mnt/user-data/uploads/blind_challenge_zika/data/raw/TEST_BLINDED_400.csv'))}
NAMES=sorted(smiles)[:100]
def parts(p):
    lig,prot,con=[],[],[]
    for l in open(p):
        if l.startswith(("ATOM","HETATM")):
            (lig if l[17:20].strip()=="LIG" else prot).append(l)
        elif l.startswith("CONECT"): con.append(l)
    return "".join(lig)+"".join(con)+"END\n", "".join(prot)+"END\n"
def one(args):
    d,n=args
    try:
        lb,pb_=parts(os.path.join(d,n+".pdb"))
        lig=Chem.MolFromPDBBlock(lb,removeHs=False,sanitize=True)   # NO template
        if lig is None: return (n,False,"unparseable")
        prot=Chem.MolFromPDBBlock(pb_,removeHs=False,sanitize=False)
        df=PoseBusters(config="dock").bust([lig],None,prot)
        r=df.iloc[0].to_dict()
        cols=[c for c in r if c not in ("mol_true_loaded",)]
        bad=[c for c in cols if r[c] is False]
        return (n, len(bad)==0, ",".join(bad[:4]))
    except Exception as e:
        return (n,False,type(e).__name__)
if __name__=="__main__":
    for d,tag in (("sub","OLD (no CONECT)"),("sub_conect_bo","NEW (+CONECT+order)")):
        with Pool(2) as p: res=p.map(one,[(d,n) for n in NAMES],chunksize=4)
        npass=sum(1 for _,ok,_ in res if ok)
        print(f"{tag:22} template-free PoseBusters pass: {npass}/{len(NAMES)}")
        from collections import Counter
        c=Counter(x for _,ok,r in res if not ok for x in r.split(",") if x)
        for k,v in c.most_common(5): print(f"     {v:4d}  {k}")
