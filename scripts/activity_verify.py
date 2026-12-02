"""Independently reconcile the assay audit, split, held-out metrics and screening outputs."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

DATA = Path("experiment/data")
OUT = Path("experiment/activity")


def main():
    clean = pd.read_csv(DATA / "activity_clean.csv")
    audit = pd.read_csv(DATA / "activity_audit.csv")
    split = pd.read_csv(DATA / "splits.csv")
    known = pd.read_csv(DATA / "activity_known_structures.csv")
    library = pd.read_csv(DATA / "library.csv")
    pred = pd.read_csv(OUT / "library_predictions.csv")
    metrics = pd.read_csv(OUT / "metrics.csv").set_index(["split", "model"])
    card = json.loads((OUT / "model_card.json").read_text())
    included = audit.query("status == 'included'")
    reference = included.groupby("smiles").pIC50.median()
    observed = clean.set_index("smiles").pIC50.sort_index()
    assert audit.activity_id.is_unique and clean.id.is_unique and clean.smiles.is_unique
    assert reference.index.equals(observed.index)
    np.testing.assert_allclose(reference, observed)
    assert included.shape[0] == clean.n_measurements.sum()
    assert split.id.is_unique and set(split.id) == set(clean.id)
    assert split.groupby("scaffold").split.nunique().max() == 1
    assert set(split.split) == {"train","val","test"}
    for group in ("val","test"):
        part = pd.read_csv(OUT / (group + "_predictions.csv")).set_index("id")
        assert part.index.is_unique and set(part.index) == set(split.loc[split.split==group,"id"])
        np.testing.assert_allclose(part.observed_pIC50,clean.set_index("id").loc[part.index,"pIC50"])
        for model in ("median","rf","dmpnn"):
            x = part[model + "_pIC50"]
            diff = part.observed_pIC50 - x
            expected = metrics.loc[(group,model)]
            np.testing.assert_allclose([len(x), diff.abs().mean(), np.sqrt(np.square(diff).mean())],
                                       [expected["n"],expected.MAE,expected.RMSE],rtol=1e-6)
            if model != "median":
                np.testing.assert_allclose(spearmanr(part.observed_pIC50,x).statistic,
                                           expected.spearman_rho,rtol=1e-6)
    assert set(library.id).isdisjoint(known.id) and set(library.smiles).isdisjoint(known.smiles)
    assert set(pred.id) == set(library.id) and pred.id.is_unique
    assert pred.set_index("id").smiles.sort_index().equals(library.set_index("id").smiles.sort_index())
    numeric = pred[["rf_pIC50","dmpnn_pIC50","pred_pIC50","train_max_tanimoto"]]
    assert np.isfinite(numeric.to_numpy()).all()
    assert pred.train_max_tanimoto.between(0,1).all()
    assert (pred.low_similarity_flag == (pred.train_max_tanimoto < .30)).all()
    selected = metrics.loc["val"].loc[["rf","dmpnn"],"MAE"].idxmin()
    assert selected == card["model_chosen_by_validation_MAE"]
    assert pred.selected_model.eq(selected).all()
    np.testing.assert_allclose(pred.pred_pIC50, pred[selected + "_pIC50"])
    paths = [DATA/"activity_clean.csv", DATA/"splits.csv", DATA/"library.csv", OUT/"metrics.csv",
             OUT/"test_predictions.csv", OUT/"library_predictions.csv", OUT/"dmpnn.pt", OUT/"rf.joblib"]
    receipt = {"checks":"passed", "raw_activity_ids":len(audit), "included_assays":included.assay.nunique(),
               "included_documents":included.document.nunique(), "included_rows":len(included),
               "activity_structures":len(clean), "activity_scaffolds":split.scaffold.nunique(),
               "cross_split_scaffolds":0, "library_known_overlap_id":0, "library_known_overlap_structure":0,
               "predictions":len(pred), "low_similarity_count":int(pred.low_similarity_flag.sum()),
               "sha256":{p.as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}}
    (OUT/"verification.json").write_text(json.dumps(receipt,indent=2),encoding="utf-8")
    print(json.dumps({k:v for k,v in receipt.items() if k != "sha256"}))


if __name__ == "__main__":
    main()
