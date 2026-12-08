"""Build the post-cutoff held-out benchmark for OpenBind Challenge 1.

Takes the liganded ZIKV NS2B-NS3 protease entries released after the co-folding
models' 2025-06-30 data cutoff and writes one reference complex per entry:
protein chains + the single ligand of interest, renamed to residue LIG, as PDB.
"""
from pathlib import Path
import pandas as pd, numpy as np, gemmi

ROOT = Path(__file__).resolve().parent.parent
CIF = ROOT / "work" / "pdb"
OUT = ROOT / "data" / "benchmark"
(OUT / "refs").mkdir(parents=True, exist_ok=True)
CUTOFF = "2025-06-30"

sites = pd.read_csv(ROOT / "data/derived/public_ligand_sites.csv")
sites = sites[sites.is_ligand]
lig = pd.read_csv(ROOT / "data/derived/zika_public_cocrystal_ligands.csv")

post = sites[sites.released > CUTOFF].sort_values(["pdb", "nat"], ascending=[True, False])
smi = lig.drop_duplicates(["pdb", "comp"]).set_index(["pdb", "comp"]).smiles

rows = []
for pdb, grp in post.groupby("pdb"):
    r = grp.iloc[0]                      # largest ligand copy in the entry
    st = gemmi.read_structure(str(CIF / f"{pdb}.cif"))
    st.setup_entities(); st.remove_alternative_conformations()
    st.remove_waters(); st.remove_hydrogens()
    out = gemmi.Structure(); out.add_model(gemmi.Model("1")); out.spacegroup_hm = "P 1"
    kept_lig = 0
    letters = iter("ABCDEFGHIJKLMNOPQRSTUVWXYZ")
    for ch in st[0]:
        poly = ch.get_polymer()
        nc = gemmi.Chain(next(letters))
        for res in ch:
            if res.het_flag == "H":
                if res.name == r.comp and kept_lig == 0:
                    nres = gemmi.Residue(); nres.name = "LIG"
                    nres.seqid = gemmi.SeqId(9999, " "); nres.het_flag = "H"
                    for a in res: nres.add_atom(a)
                    nc.add_residue(nres); kept_lig = 1
            elif len(poly):
                info = gemmi.find_tabulated_residue(res.name)
                if info is not None and info.is_amino_acid():
                    nc.add_residue(res)
        if len(nc): out[0].add_chain(nc)
    if not kept_lig:
        print(f"  !! {pdb}: ligand {r.comp} not written"); continue
    out.setup_entities()
    path = OUT / "refs" / f"{pdb}.pdb"
    out.write_pdb(str(path))
    rows.append(dict(id=pdb, comp=r.comp, smiles=smi.get((pdb, r.comp), ""),
                     nat=int(r.nat), d_ser135=round(float(r.d_ser135), 2),
                     site="active" if r.d_ser135 <= 8 else ("peripheral" if r.d_ser135 <= 12 else "remote"),
                     released=r.released, ref=str(path.relative_to(ROOT))))

bench = pd.DataFrame(rows)
bench.to_csv(OUT / "benchmark.csv", index=False)
print(f"benchmark entries written: {len(bench)}")
print(bench.site.value_counts().to_dict())
print("missing SMILES:", int((bench.smiles == "").sum()), "| fragments<=17 atoms:", int((bench.nat <= 17).sum()))
