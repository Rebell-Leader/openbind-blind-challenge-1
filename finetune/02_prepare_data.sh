#!/usr/bin/env bash
# 02 - prepare Protenix training data for the ZIKV protease corpus.
# Run from a Protenix source checkout. UNVERIFIED: see README "Known gaps".
set -euo pipefail

: "${PROTENIX_SRC:?set PROTENIX_SRC to a Protenix 2.0.0 source checkout}"
: "${PROTENIX_ROOT_DIR:?set PROTENIX_ROOT_DIR to the data root}"
ZIKA="${ZIKA:-$PROJECT_ROOT/blind_challenge_zika}"
FT="$ZIKA/finetune"
WORK="$FT/data"
mkdir -p "$WORK"/{cif,bioassembly,msa_src}

# ---- 1. collect the CIFs named in the corpus (local cache first, RCSB otherwise)
python3 - <<'PY'
import csv, shutil, pathlib, urllib.request, os
zika = pathlib.Path(os.environ["ZIKA"]); work = zika/"finetune/data"
cache = zika/"work/pdb"
need = [r["pdb"].upper() for r in csv.DictReader(open(zika/"finetune/zikv_protease_corpus.csv"))]
got = miss = 0
for p in need:
    dst = work/"cif"/f"{p.lower()}.cif"
    if dst.exists(): got += 1; continue
    src = next((c for c in [cache/f"{p}.cif", cache/f"{p.lower()}.cif"] if c.exists()), None)
    if src: shutil.copy(src, dst); got += 1
    else:
        try:
            urllib.request.urlretrieve(f"https://files.rcsb.org/download/{p}.cif", dst); got += 1
        except Exception as e:
            print("MISS", p, e); miss += 1
print(f"cif collected {got}, missing {miss}")
PY

# ---- 2. refresh the CCD cache (entries newer than the bundled 2024-06-08 cutoff)
python3 "$PROTENIX_SRC/scripts/gen_ccd_cache.py" -c "$PROTENIX_ROOT_DIR/common" -n 8

# ---- 3. protein clusters (RCSB 40% identity)
[ -f "$PROTENIX_ROOT_DIR/common/clusters-by-entity-40.txt" ] || \
  wget -q -P "$PROTENIX_ROOT_DIR/common" https://cdn.rcsb.org/resources/sequence/clusters/clusters-by-entity-40.txt

# ---- 4. unique sequences + seq_to_pdb_index.json
python3 "$PROTENIX_SRC/scripts/msa/step1-get_prot_seq.py" \
  --cif_dir "$WORK/cif" --out_dir "$WORK/pdb_seqs"
cp "$WORK/pdb_seqs/seq_to_pdb_index.json" "$PROTENIX_ROOT_DIR/common/"

# ---- 5. MSAs. We already hold alignments for the two construct chains; any additional unique
#         sequence (linked constructs, different boundaries) needs one from the Protenix server.
#         Layout required by the trainer: mmcif_msa_template/<idx>/{pairing,non_pairing}.a3m
python3 "$FT/02b_place_msas.py" \
  --seq_index "$WORK/pdb_seqs/seq_to_pdb_index.json" \
  --have "$ZIKA/data/msa" \
  --out "$PROTENIX_ROOT_DIR/mmcif_msa_template"

# ---- 6. preprocess structures into bioassembly pickles + the indices CSV
python3 "$PROTENIX_SRC/scripts/prepare_training_data.py" \
  -i "$WORK/cif" \
  -o "$FT/data/zikv_indices.csv" \
  -b "$PROTENIX_ROOT_DIR/zikv_bioassembly" \
  -c "$PROTENIX_ROOT_DIR/common/clusters-by-entity-40.txt" \
  -n 8

echo "done. indices: $FT/data/zikv_indices.csv"
echo "NEXT: register a dataset entry pointing at zikv_bioassembly + zikv_indices.csv (README gap 1)."
