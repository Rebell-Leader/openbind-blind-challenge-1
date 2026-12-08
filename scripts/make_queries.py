"""Write Protenix query JSON for the benchmark (28) and the blinded set (400).

The two protein chains are identical for every compound, so the MSA is searched
once (data/msa/{NS2B,NS3}) and referenced by path - otherwise Protenix would run
one MSA search per compound.
"""
import json, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
MSA = ROOT / "data" / "msa"

fasta = (ROOT / "data/raw/NS2B-NS3_protein_sequence.fasta").read_text()
chains = {}
for block in fasta.split(">"):
    if not block.strip():
        continue
    header, *lines = block.splitlines()
    chains[header.split("|")[1].strip()] = "".join(l.strip() for l in lines)
NS2B, NS3 = chains["Chain A"], chains["Chain B"]
assert len(NS2B) == 46 and len(NS3) == 168

for tag in ("NS2B", "NS3"):
    for f in ("pairing.a3m", "non_pairing.a3m"):
        assert (MSA / tag / f).exists(), f"missing cached MSA {tag}/{f}"


def query(name, smiles):
    def ch(seq, tag):
        return {"proteinChain": {"count": 1, "sequence": seq,
                                 "pairedMsaPath": str(MSA / tag / "pairing.a3m"),
                                 "unpairedMsaPath": str(MSA / tag / "non_pairing.a3m")}}
    return {"name": name, "covalent_bonds": [],
            "sequences": [ch(NS2B, "NS2B"), ch(NS3, "NS3"),
                          {"ligand": {"count": 1, "ligand": smiles}}]}


out = ROOT / "work/queries"; out.mkdir(parents=True, exist_ok=True)
bench = pd.read_csv(ROOT / "data/benchmark/benchmark.csv")
json.dump([query(r.id, r.smiles) for _, r in bench.iterrows()],
          open(out / "benchmark_28.json", "w"), indent=1)
blind = pd.read_csv(ROOT / "data/raw/TEST_BLINDED_400.csv")
json.dump([query(r.Molecule_Name, r.SMILES) for _, r in blind.iterrows()],
          open(out / "blinded_400.json", "w"), indent=1)
print(f"benchmark_28.json: {len(bench)} | blinded_400.json: {len(blind)} (MSA paths wired)")
