
import warnings, os
warnings.filterwarnings("ignore")
BISYRMSD_NAN_PENALTY = 20.0
SUCCESS_BISYRMSD, SUCCESS_LDDTPLI = 1.5, 0.8
_NAN = {"LDDT-PLI": float("nan"), "BiSyRMSD": float("nan"), "LDDT-LP": float("nan")}

def score_single(model_path, ref_path, smiles=None):
    try:
        from ost import LogLevel, PushVerbosityLevel
        PushVerbosityLevel(LogLevel.Error)
        from ost.mol.alg.ligand_scoring_scrmsd import SCRMSDScorer
        from ost.mol.alg.ligand_scoring_lddtpli import LDDTPLIScorer
        from ost.mol.alg.scoring_base import PDBPrep
        model = PDBPrep(model_path, fault_tolerant=True)
        ref   = PDBPrep(ref_path,   fault_tolerant=True)
        ml, rl = model.Select("rname=LIG"), ref.Select("rname=LIG")
        s = SCRMSDScorer(model=model, target=ref, model_ligands=[ml], target_ligands=[rl])
        p = LDDTPLIScorer(model=model, target=ref, model_ligands=[ml], target_ligands=[rl])
        out=[]
        for i,j in s.assignment:
            aux=s.aux_matrix[i,j]
            out.append({"LDDT-PLI":p.score_matrix[i,j],"BiSyRMSD":s.score_matrix[i,j],
                        "LDDT-LP":aux["lddt_lp"]})
        if not out: return dict(_NAN), ["no_assignment"]
        out.sort(key=lambda r:(-r["LDDT-PLI"], r["BiSyRMSD"]))
        return out[0], []
    except Exception as e:
        return dict(_NAN), [f"ERROR:{type(e).__name__}:{e}"[:160]]

def job(a):
    mid, mp, rp, smi = a
    m, f = score_single(mp, rp, smi)
    return {"id": mid, **m, "err": ";".join(f)}
