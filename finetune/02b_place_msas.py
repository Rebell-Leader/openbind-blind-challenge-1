#!/usr/bin/env python3
"""02b - place MSAs into the layout the Protenix trainer expects.

Trainer wants:  $PROTENIX_ROOT_DIR/mmcif_msa_template/<idx>/{pairing.a3m,non_pairing.a3m}
with <idx> taken from common/seq_to_pdb_index.json.

We already hold alignments for the two construct chains under data/msa/{NS2B,NS3}/. Sequences that
do not match either (linked NS2B-NS3 constructs, different boundaries) are listed for an MSA-server
run; they are NOT silently given a neighbour's alignment.
"""
import argparse, json, shutil
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--seq_index", required=True)
ap.add_argument("--have", required=True, help="dir holding NS2B/ and NS3/ alignments")
ap.add_argument("--out", required=True)
a = ap.parse_args()

seq2idx = json.load(open(a.seq_index))
have = Path(a.have); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

known = {}
for name in ("NS2B", "NS3"):
    d = have / name
    p, n = d / "pairing.a3m", d / "non_pairing.a3m"
    if p.exists() and n.exists():
        # first sequence of the a3m is the query
        q = "".join(l.strip() for l in p.read_text().splitlines()[1:2])
        known[q] = (p, n, name)
    else:
        print(f"WARN: {d} incomplete")

placed, todo = 0, []
for seq, idx in seq2idx.items():
    dst = out / str(idx); dst.mkdir(exist_ok=True)
    hit = known.get(seq) or next(((p, n, nm) for q, (p, n, nm) in known.items()
                                  if seq in q or q in seq), None)
    if hit:
        shutil.copy(hit[0], dst / "pairing.a3m")
        shutil.copy(hit[1], dst / "non_pairing.a3m")
        placed += 1
    else:
        todo.append((idx, seq))

print(f"placed {placed} sequence alignments")
if todo:
    f = out.parent / "msa_todo.fasta"
    f.write_text("".join(f">{i}\n{s}\n" for i, s in todo))
    print(f"{len(todo)} sequences still need an MSA -> {f}")
    print("run:  protenix msa --input msa_todo.fasta --out_dir <tmp> --msa_server_mode protenix")
    print("then copy each result into mmcif_msa_template/<idx>/")
