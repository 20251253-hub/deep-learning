"""Run the W13 solubility MLP and local ADMET-AI ensemble on library.csv."""
import hashlib
import json
import platform
import sys
import zipfile
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from admet_ai import ADMETModel
from admet_ai.constants import DEFAULT_MODELS_DIR
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.metrics import mean_absolute_error
from sklearn.model_selection import GroupShuffleSplit
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "experiment/properties"
LIBRARY = ROOT / "experiment/data/library.csv"
FEATURES = ["MW", "cLogP", "HBD", "HBA", "TPSA", "rotatable_bonds"]
ENDPOINTS = ["HIA_Hou", "hERG", "CYP3A4_Veith"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def descriptors(mol):
    return [Descriptors.MolWt(mol), Crippen.MolLogP(mol), Lipinski.NumHDonors(mol),
            Lipinski.NumHAcceptors(mol), Descriptors.TPSA(mol), Lipinski.NumRotatableBonds(mol)]


def train_solubility():
    training = OUT / "delaney-processed.csv"
    if not training.exists():
        with zipfile.ZipFile(next(ROOT.glob("*/W13*.zip"))) as bundle:
            training.write_bytes(bundle.read(training.name))
    train = pd.read_csv(training)
    mols = [Chem.MolFromSmiles(s) for s in train["smiles"]]
    observed = train["measured log solubility in mols per litre"].to_numpy()
    groups = [MurckoScaffold.MurckoScaffoldSmiles(mol=mol) for mol in mols]
    x = np.array([descriptors(mol) for mol in mols])
    split = GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=13)
    train_idx, test_idx = next(split.split(x, observed, groups))
    assert not (set(np.array(groups)[train_idx]) & set(np.array(groups)[test_idx]))
    model = make_pipeline(StandardScaler(), MLPRegressor(hidden_layer_sizes=(32, 16),
                          early_stopping=True, max_iter=1000, random_state=13))
    with threadpool_limits(limits=1):
        model.fit(x[train_idx], observed[train_idx])
    pred = model.predict(x[test_idx])
    audit = train.iloc[test_idx][["Compound ID", "smiles"]].copy()
    audit["observed_logS"] = observed[test_idx]
    audit["pred_logS"] = pred
    audit["scaffold"] = [groups[i] or "(acyclic)" for i in test_idx]
    audit.to_csv(OUT / "solubility_test.csv", index=False)
    return model, {"source": "W13 predict.py, Delaney ESOL", "training_data_sha256": digest(training),
                   "train_n": len(train_idx), "test_n": len(test_idx), "test_mae_log10_mol_l": mean_absolute_error(observed[test_idx], pred),
                   "split_seed": 13, "scaffold_overlap": 0, "features": FEATURES,
                   "hidden_sizes": [32, 16], "n_iter": int(model[-1].n_iter_)}


def predict_admet(smiles):
    model = ADMETModel(include_physchem=False, drugbank_path=None, num_workers=0)
    # Chemprop's default data loader drops a final batch of one. Padding with
    # a second copy preserves the entire set and is removed by position.
    padded = smiles + [smiles[-1]] if len(smiles) % 64 == 1 else smiles
    all_scores = model.predict(padded).iloc[:len(smiles)]
    assert all_scores.index.tolist() == smiles
    assert all_scores[ENDPOINTS].apply(lambda s: s.between(0, 1).all()).all()
    assert np.isfinite(all_scores.to_numpy()).all()
    return all_scores.reset_index(drop=True), model.device


def main():
    for stream in [sys.stdout, sys.stderr]:
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8")
    torch.set_num_threads(2)
    OUT.mkdir(parents=True, exist_ok=True)
    library = pd.read_csv(LIBRARY)
    assert library["id"].is_unique and library["smiles"].is_unique
    rows = library.copy()
    desc = np.array([descriptors(Chem.MolFromSmiles(s)) for s in rows["smiles"]])
    rows[FEATURES] = desc
    rows["ro5_violations"] = (desc[:, :4] > [500, 5, 5, 10]).sum(axis=1)
    solubility, metadata = train_solubility()
    rows["pred_logS"] = solubility.predict(desc)
    rows["keep_logS_ge_neg4"] = (rows["pred_logS"] >= -4).astype(int)
    scores, device = predict_admet(rows["smiles"].tolist())
    scores.assign(id=rows["id"]).to_csv(OUT / "admet_all.csv", index=False)
    rows[ENDPOINTS] = scores[ENDPOINTS]
    rows.to_csv(OUT / "predictions.csv", index=False)
    decisions = rows[["id", "smiles", "ro5_violations", "pred_logS", "keep_logS_ge_neg4", *ENDPOINTS]].copy()
    ro5, log_s = rows["ro5_violations"] <= 1, rows["keep_logS_ge_neg4"].astype(bool)
    decisions["ro5_pass"] = ro5.astype(int)
    decisions["property_pass"] = (ro5 & log_s).astype(int)
    decisions["reason"] = np.select([~ro5 & ~log_s, ~ro5, ~log_s], ["Ro5_and_logS", "Ro5", "logS"], default="pass")
    decisions["low_absorption_flag"] = (scores["HIA_Hou"] < 0.5).astype(int)
    decisions["herg_risk_flag"] = (scores["hERG"] >= 0.5).astype(int)
    decisions["cyp3a4_inhibition_flag"] = (scores["CYP3A4_Veith"] >= 0.5).astype(int)
    decisions.to_csv(OUT / "decisions.csv", index=False)
    model_dir = Path(DEFAULT_MODELS_DIR)
    metadata.update({
        "library_sha256": digest(LIBRARY), "n_scored": len(rows), "n_ro5": int(ro5.sum()), "n_pass": int((ro5 & log_s).sum()),
        "n_ro5_pass_by_logS_threshold": {str(v): int((ro5 & (rows["pred_logS"] >= v)).sum()) for v in [-4.5, -4.0, -3.5]},
        "n_pass_within_one_test_mae_of_logS_threshold": int((ro5 & log_s & ((rows["pred_logS"] + 4).abs() <= metadata["test_mae_log10_mol_l"])).sum()),
        "software": {k: version(k) for k in ["admet-ai", "chemprop", "torch", "rdkit", "scikit-learn", "numpy", "pandas", "lightning"]},
        "python": platform.python_version(), "admet_device": device, "admet_inference_threads": torch.get_num_threads(),
        "admet_checkpoints_sha256": {str(p.relative_to(model_dir).as_posix()): digest(p) for p in sorted(model_dir.rglob("*.pt"))},
        "endpoints": {
            "pred_logS": "ESOL MLP predicted log10(mol/L); higher is more soluble. Keep >= -4.0.",
            "HIA_Hou": "ADMET-AI classification score, 0-1; higher indicates greater probability of human intestinal absorption. Low absorption flag if <0.5.",
            "hERG": "ADMET-AI classification score, 0-1; higher indicates greater probability of hERG blockage. Review flag if >=0.5.",
            "CYP3A4_Veith": "ADMET-AI classification score, 0-1; higher indicates greater probability of CYP3A4 inhibition. Review flag if >=0.5.",
            "property_pass": "Requires <=1 Lipinski violation and pred_logS >= -4. ADMET flags inform risk review; they are not independently calibrated clinical cutoffs.",
        },
        "sources": ["https://github.com/swansonk14/admet_ai", "https://tdcommons.ai/single_pred_tasks/adme/",
                    "https://tdcommons.ai/single_pred_tasks/tox/", "https://doi.org/10.1021/ci034243x"],
    })
    (OUT / "endpoints.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"{len(rows)} scored; {ro5.sum()} Ro5; {(ro5 & log_s).sum()} combined property passes; solubility test MAE {metadata['test_mae_log10_mol_l']:.4f}")


if __name__ == "__main__":
    main()
