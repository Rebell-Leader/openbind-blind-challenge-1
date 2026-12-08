"""Score EVERY Protenix sample and join it to that sample's confidence JSON.

Produces one row per (target, seed, sample) so that candidate selection rules can
be compared against the medoid rule we currently ship, on identical ensembles.
"""
import sys, glob, json, re, argparse
import pandas as pd
from pathlib import Path
from multiprocessing import Pool
sys.path.insert(0, 'scripts')
from score_local import score_single_structure
from select_poses import cif_to_pdb

ap = argparse.ArgumentParser()
ap.add_argument('--pred', required=True)
ap.add_argument('--ref', required=True)
ap.add_argument('--targets', required=True, help='csv with a target column')
ap.add_argument('--out', required=True)
ap.add_argument('--nproc', type=int, default=12)
A = ap.parse_args()

LIG = pd.read_csv('data/derived/zika_public_cocrystal_ligands.csv').drop_duplicates('comp').set_index('comp').smiles
TMP = Path('work/_ps_tmp'); TMP.mkdir(exist_ok=True)

def conf_of(cif):
    j = re.sub(r'_sample_(\d+)\.cif$', r'_summary_confidence_sample_\1.json', cif)
    if not Path(j).exists(): return {}
    d = json.load(open(j))
    li = len(d.get('chain_plddt', [])) - 1          # ligand is the last chain
    out = dict(plddt=d.get('plddt'), ptm=d.get('ptm'), iptm=d.get('iptm'),
               gpde=d.get('gpde'), ranking_score=d.get('ranking_score'),
               has_clash=int(bool(d.get('has_clash'))), disorder=d.get('disorder'))
    if li >= 0:
        out['lig_plddt'] = d['chain_plddt'][li]
        out['lig_iptm']  = d['chain_iptm'][li]
        out['lig_gpde']  = d['chain_gpde'][li]
        out['lig_ptm']   = d['chain_ptm'][li]
        # best protein-ligand pairwise ipTM
        pp = d.get('chain_pair_iptm') or []
        if pp and li < len(pp):
            out['lig_pair_iptm'] = max(v for k, v in enumerate(pp[li]) if k != li)
    return out

def job(t):
    ref = Path(A.ref) / f"{t}.pdb"
    smi = LIG.get(t.split('_')[1])
    rows = []
    for c in sorted(glob.glob(f"{A.pred}/{t}/seed_*/predictions/*_sample_*.cif")):
        seed = int(re.search(r'seed_(\d+)', c).group(1))
        sidx = int(re.search(r'_sample_(\d+)\.cif', c).group(1))
        p = TMP / f"{t}_{seed}_{sidx}.pdb"
        if cif_to_pdb(Path(c), p) is None: continue
        try:
            m, failed = score_single_structure(str(p), str(ref), smi)
        except Exception:
            p.unlink(missing_ok=True); continue
        p.unlink(missing_ok=True)
        r = dict(target=t, seed=seed, sample=sidx, cif=c,
                 BiSyRMSD=m['BiSyRMSD'], LDDT_PLI=m['LDDT-PLI'], pb_ok=int(len(failed) == 0))
        r.update(conf_of(c)); rows.append(r)
    return rows

if __name__ == "__main__":
    tg = pd.read_csv(A.targets).target.tolist()
    print(f"{len(tg)} targets", flush=True)
    with Pool(A.nproc) as pool:
        out = pool.map(job, tg)
    df = pd.DataFrame([r for rs in out for r in rs])
    df['ok'] = ((df.BiSyRMSD < 1.5) & (df.LDDT_PLI > 0.8) & (df.pb_ok == 1)).astype(int)
    df.to_csv(A.out, index=False)
    print("rows", len(df), "targets", df.target.nunique(), "-> ", A.out)
