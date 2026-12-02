"""Screen the frozen second ChEMBL 37 hash cohort with the primary models.

Run from the repository root with the properties environment. No docking is performed.
"""
import argparse
import hashlib
import json
import shutil
import tempfile
from collections import Counter
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import torch
from admet_ai import ADMETModel
from admet_ai.constants import DEFAULT_MODELS_DIR
from chemprop import models
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

import activity_model
import properties_predict
from library_prepare import canonical_parent

ROOT = Path(__file__).resolve().parents[1]
E = ROOT / "experiment"
OUT = E / "expansion"
WORK = ROOT / ".work/expansion"
RULES_SHA256 = "db4a8c5e341f325086e784ee375711914b11c2e302b8443820cad09b0cd39639"
ADMET_ENDPOINTS = properties_predict.ENDPOINTS


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(sample, primary, known):
    primary_ids, primary_parents = set(primary.id), set(primary.smiles)
    known_ids, known_parents = set(known.id), set(known.smiles)
    seen = set()
    audit = []
    for rec in sample.itertuples(index=False):
        row = {"id":rec.id, "hash_rank":rec.hash_rank, "raw_smiles":rec.smiles, "smiles":"",
               "scaffold":"", "status":"included"}
        try:
            mol = canonical_parent(rec.smiles)
            parent = Chem.MolToSmiles(mol)
            row["smiles"] = parent
            row["scaffold"] = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "(acyclic)"
            if rec.id in primary_ids or parent in primary_parents:
                row["status"] = "overlap_primary_id_or_parent"
            elif rec.id in known_ids or parent in known_parents:
                row["status"] = "known_activity_id_or_parent"
            elif parent in seen:
                row["status"] = "duplicate_extension_parent"
            else:
                seen.add(parent)
        except (RuntimeError, ValueError) as error:
            row.update(status="standardization_failure", error=str(error))
        audit.append(row)
    audit = pd.DataFrame(audit)
    library = audit.loc[audit.status.eq("included"),["id","hash_rank","smiles","scaffold"]].reset_index(drop=True)
    assert library.id.is_unique and library.smiles.is_unique
    assert set(library.id).isdisjoint(primary_ids | known_ids)
    assert set(library.smiles).isdisjoint(primary_parents | known_parents)
    return audit, library


def primary_models():
    """Regenerate the small W13 MLP without touching primary output paths."""
    card = json.loads((E / "activity/model_card.json").read_text(encoding="utf-8"))
    for name in ["rf.joblib","dmpnn.pt"]:
        assert digest(E/"activity"/name) == card["sha256"][name]
    assert card["test_activity_gate_pass"]
    learners = {"rf":joblib.load(E/"activity/rf.joblib"), "dmpnn":models.load_model(E/"activity/dmpnn.pt")}
    train = activity_model.dataset()["train"]
    fp = activity_model.fingerprints(train.smiles)
    endpoints = json.loads((E/"properties/endpoints.json").read_text(encoding="utf-8"))
    for rel,sha in endpoints["admet_checkpoints_sha256"].items():
        assert digest(Path(DEFAULT_MODELS_DIR)/rel) == sha
    WORK.mkdir(parents=True,exist_ok=True)
    old = properties_predict.OUT
    with tempfile.TemporaryDirectory(dir=WORK) as temp:
        try:
            properties_predict.OUT = Path(temp)
            shutil.copyfile(old/"delaney-processed.csv", Path(temp)/"delaney-processed.csv")
            solubility, _ = properties_predict.train_solubility()
        finally:
            properties_predict.OUT = old
    original = pd.read_csv(E/"properties/predictions.csv")
    np.testing.assert_allclose(solubility.predict(original[properties_predict.FEATURES].to_numpy()),
                               original.pred_logS, atol=1e-7,rtol=1e-6)
    admet = ADMETModel(include_physchem=False, drugbank_path=None, num_workers=0)
    control = original.head(8)
    observed = admet.predict(control.smiles.tolist())
    assert observed.index.tolist() == control.smiles.tolist()
    np.testing.assert_allclose(observed[ADMET_ENDPOINTS],control[ADMET_ENDPOINTS],atol=1e-6,rtol=1e-5)
    return learners, fp, train.id.tolist(), card, solubility, admet


def score_batch(frame, bundle):
    learners, fp, ids, card, solubility, admet = bundle
    desc = np.array([properties_predict.descriptors(Chem.MolFromSmiles(s)) for s in frame.smiles])
    out = frame.reset_index(drop=True).copy()
    out[properties_predict.FEATURES] = desc
    out["ro5_violations"] = (desc[:,:4] > [500,5,5,10]).sum(axis=1)
    out["pred_logS"] = solubility.predict(desc)
    out["property_pass"] = (out.ro5_violations <= 1) & (out.pred_logS >= -4)
    activity = activity_model.score(out,learners,card["median_train"],fp,ids)
    out = out.merge(activity,on=["id","smiles"],validate="1:1")
    out["selected_model"] = card["model_chosen_by_validation_MAE"]
    out["pred_pIC50"] = out[out.selected_model.iloc[0]+"_pIC50"]
    smiles = out.smiles.tolist()
    padded = smiles + [smiles[-1]] if len(smiles) % 64 == 1 else smiles
    estimates = admet.predict(padded).iloc[:len(smiles)]
    assert estimates.index.tolist() == smiles
    estimates = estimates.reset_index(drop=True)
    out[ADMET_ENDPOINTS] = estimates[ADMET_ENDPOINTS]
    assert np.isfinite(out.select_dtypes("number").to_numpy()).all()
    assert np.isfinite(estimates.to_numpy()).all()
    assert (out[ADMET_ENDPOINTS].ge(0) & out[ADMET_ENDPOINTS].le(1)).all().all()
    out["low_absorption_flag"] = out.HIA_Hou < .5
    out["herg_risk_flag"] = out.hERG >= .5
    out["cyp3a4_inhibition_flag"] = out.CYP3A4_Veith >= .5
    return out, estimates.assign(id=out.id)


def score_library(library,bundle):
    batches, admet_rows, failures = [], [], []
    def run(part):
        try:
            main, admet = score_batch(part,bundle)
        except (ValueError,RuntimeError,AssertionError,IndexError) as exc:
            if len(part)>1:
                cut = len(part)//2
                run(part.iloc[:cut])
                run(part.iloc[cut:])
            else:
                failures.append({"id":part.id.iloc[0],"error":type(exc).__name__+": "+str(exc)})
            return
        batches.append(main)
        admet_rows.append(admet)
    for start in range(0,len(library),256):
        run(library.iloc[start:start+256])
        print(f"Evaluated {min(start+256,len(library))}/{len(library)} structures",flush=True)
    if not batches:
        raise RuntimeError(f"All {len(library)} computations failed. First failures: {failures[:3]}")
    preds = pd.concat(batches,ignore_index=True)
    admet = pd.concat(admet_rows,ignore_index=True)
    errors = pd.DataFrame(failures,columns=["id","error"])
    assert preds.id.is_unique and list(preds.id)==list(admet.id) and errors.id.is_unique
    assert len(preds)+len(errors)==len(library) and set(preds.id)|set(errors.id)==set(library.id)
    return preds,admet,errors


def shortlist(pred,primary,rules):
    pool = pred.loc[pred.property_pass & ~pred.scaffold.isin(primary.scaffold)].copy()
    supported = pool[pool.train_max_tanimoto >= rules["minimum_training_similarity_for_priority"]]
    ordered = supported.sort_values(["pred_pIC50","id"],ascending=[False,True])
    priority = ordered.drop_duplicates("scaffold").head(rules["priority_slots"])
    rest = pool[~pool.scaffold.isin(priority.scaffold)].copy()
    rest["explore_key"] = rest.id.map(lambda x:hashlib.sha256(("IIH-expansion-explore-v1:"+x).encode()).hexdigest())
    explore = rest.sort_values(["explore_key","id"]).drop_duplicates("scaffold").head(rules["exploration_slots"])
    selected = pd.concat([priority.assign(arm="priority"),explore.drop(columns="explore_key").assign(arm="exploration")],
                         ignore_index=True)
    assert selected.id.is_unique and selected.scaffold.is_unique and set(selected.scaffold).isdisjoint(primary.scaffold)
    selected["docking_status"] = "not_docked"
    return selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke-test",action="store_true",
                        help="Replay 16 primary predictions into .work/expansion only; no next-cohort output")
    args = parser.parse_args()
    if digest(OUT/"rules.json")!=RULES_SHA256:
        raise RuntimeError("Frozen supplemental rules changed")
    rules = json.loads((OUT/"rules.json").read_text(encoding="utf-8"))
    primary = pd.read_csv(E/"data/library.csv")
    known = pd.read_csv(E/"data/activity_known_structures.csv")
    torch.set_num_threads(2)
    if args.smoke_test:
        raw = pd.read_csv(E/"data/library_sample.csv").head(16).assign(hash_rank=range(1,17))
        _,check = prepare(raw,primary.iloc[:0],known)
        preds, _, errors = score_library(check,primary_models())
        old = pd.read_csv(E/"selection/screening_audit.csv").set_index("id").loc[preds.id]
        for col in ["pred_pIC50","train_max_tanimoto","pred_logS",*ADMET_ENDPOINTS]:
            np.testing.assert_allclose(old[col],preds[col],rtol=1e-5,atol=1e-6)
        assert errors.empty
        shortlist(preds,primary.iloc[:0],rules)
        print("Primary replay passed on 16 controls; production output untouched.")
        return

    source = OUT/"library_sample.csv"
    sample = pd.read_csv(source)
    assert list(sample.hash_rank)==list(range(513,4097)) and sample.id.is_unique
    keys = sample.id.map(lambda s:hashlib.sha256(("w13:"+s).encode()).hexdigest())
    assert keys.tolist()==sorted(keys) and (keys==sample.sha256_w13_id).all()
    proof = E/"data/library_release_verification.json"
    release = json.loads(proof.read_text(encoding="utf-8"))
    assert release["n_exact_id_smiles_match"]==release["n_sample"]==512
    audit,library=prepare(sample,primary,known)
    audit.to_csv(OUT/"preprocessing.csv",index=False)
    library.to_csv(OUT/"library.csv",index=False)
    pred,endpoints,errors=score_library(library,primary_models())
    selected=shortlist(pred,primary,rules)
    pred.to_csv(OUT/"predictions.csv",index=False)
    endpoints.to_csv(OUT/"admet_all.csv",index=False)
    errors.to_csv(OUT/"prediction_failures.csv",index=False)
    selected.to_csv(OUT/"proposed_batch.csv",index=False)
    eligible=pred[pred.property_pass]
    summary={"rules_sha256":RULES_SHA256, "rank_range":[513,4096], "sample_sha256":digest(source),
             "release_sha256":release["official_sha256"], "sampled_ids":len(sample),
             "preprocessing_counts":dict(Counter(audit.status)), "valid_parents":len(library),
             "primary_scaffolds":int(primary.scaffold.nunique()),"cohort_scaffolds":int(library.scaffold.nunique()),
             "new_scaffolds_vs_primary":len(set(library.scaffold)-set(primary.scaffold)),
             "union_scaffolds":len(set(library.scaffold)|set(primary.scaffold)),
             "with_predictions":len(pred),"failed_predictions":len(errors),
             "ro5_pass":int((pred.ro5_violations<=1).sum()),"ro5_and_logS_pass":len(eligible),
             "similarity_at_least_0_30":int((~pred.low_similarity_flag).sum()),
             "similarity_at_least_0_30_and_property_pass":int((~eligible.low_similarity_flag).sum()),
             "eligible_novel_scaffolds":len(set(eligible.scaffold)-set(primary.scaffold)),
             "shortlist_counts":dict(Counter(selected.arm)),"docked":0,"primary_finalists_changed":False,
             "shared_inputs_sha256":{p.as_posix():digest(E/p) for p in map(Path,[
                 "data/library.csv","data/activity_known_structures.csv","activity/model_card.json",
                 "properties/endpoints.json","selection/pilot.csv"])},
             "outputs_sha256":{name:digest(OUT/name) for name in
                               ["preprocessing.csv","library.csv","predictions.csv","admet_all.csv",
                                "prediction_failures.csv","proposed_batch.csv"]}}
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({k:v for k,v in summary.items() if not k.endswith("sha256")},indent=2))


if __name__ == "__main__":
    main()
